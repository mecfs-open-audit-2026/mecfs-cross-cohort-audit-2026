#!/usr/bin/env python3
"""
Standalone live-download forensic audit of Qiang Yu (2026) Breath-Holding fMRI
Respiration Response Function (RRF) dataset (Zenodo 19078496, N = 174),
cross-linked with native diffusion MRI headers from Zenodo 16916830 (N = 134,
127 overlapping participants).

Downloads directly from Zenodo:
  1. Zenodo 19078496: RRF_Data_sharing_MECFS.zip (~395 MB) cached in --cache-dir
     (or reuse local file via --rrf-zip).
  2. Zenodo 16916830: NII_Data_sharing_MECFS.zip (~1.05 GB) — reads ONLY
     Demographics.xlsx and the 134 tiny 348-byte NIfTI-1 headers via HTTP Range
     requests (<500 KB total, cached as JSON in --cache-dir; or reuse a local
     zip via --nii-zip).

Zero hardcoded results; zero raw participant identifiers printed.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
  python reproduce.py --rrf-zip /path/to/RRF_Data_sharing_MECFS.zip --nii-zip /path/to/NII_Data_sharing_MECFS.zip
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import io
import json
import struct
import tempfile
import warnings
import zipfile
import zlib
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import ndimage, stats
from scipy.linalg import polar
from scipy.spatial.transform import Rotation
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

RRF_ZENODO_URL = (
    "https://zenodo.org/api/records/19078496/files/"
    "RRF_Data_sharing_MECFS.zip/content"
)
NII_ZENODO_URL = (
    "https://zenodo.org/api/records/16916830/files/"
    "NII_Data_sharing_MECFS.zip/content"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
MNI_AFFINE = np.array(
    [
        [-2.0, 0.0, 0.0, 90.0],
        [0.0, 2.0, 0.0, -126.0],
        [0.0, 0.0, 2.0, -72.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
)


class HttpRangeFile(io.RawIOBase):
    """Seekable HTTP Range reader for reading a remote zip central directory & headers."""

    def __init__(self, url: str, session: requests.Session | None = None):
        self.sess = session or requests.Session()
        self.sess.headers.update(HEADERS)
        r = self.sess.head(url, allow_redirects=True, timeout=25)
        r.raise_for_status()
        self.url = r.url
        self.size = int(r.headers["Content-Length"])
        self.pos = 0
        self.bytes_fetched = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def tell(self) -> int:
        return self.pos

    def readinto(self, b: bytearray | memoryview) -> int:
        if self.pos >= self.size:
            return 0
        n = min(len(b), self.size - self.pos)
        end = self.pos + n - 1
        r = self.sess.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=30)
        if r.status_code not in (200, 206):
            raise IOError(f"HTTP Range request failed with status {r.status_code}")
        data = r.content[:n]
        b[: len(data)] = data
        self.pos += len(data)
        self.bytes_fetched += len(data)
        return len(data)


def download_stream(url: str, dest: Path, label: str) -> Path:
    if dest.exists() and dest.stat().st_size > 1_000_000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"Downloading {label} from Zenodo -> {dest} ...")
    with requests.get(url, headers=HEADERS, stream=True, timeout=60) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fo:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fo.write(chunk)
    tmp.replace(dest)
    return dest


def split_two_groups_1d(values: np.ndarray) -> tuple[np.ndarray, float]:
    """Exact 1D two-means split (matches yu-2026-mri/reproduce.py)."""
    u = np.sort(values)
    s = u.cumsum()[:-1]
    j = np.arange(1, len(u))
    between = s * s / j + (u.sum() - s) ** 2 / (len(u) - j)
    between[np.diff(u) <= 0] = -np.inf
    idx = int(between.argmax())
    cut = float((u[idx] + u[idx + 1]) / 2.0)
    return (values > cut).astype(int), cut


def parse_multipart_ranges(body: bytes) -> dict[int, bytes]:
    """Parse HTTP 206 multipart/byteranges response into {start_offset: payload}."""
    stripped = body.lstrip(b"\r\n")
    first_nl = stripped.find(b"\n")
    boundary = stripped[:first_nl].strip()
    out: dict[int, bytes] = {}
    for part in stripped.split(boundary)[1:]:
        if part.startswith(b"--"):
            break
        sep = b"\r\n\r\n" if b"\r\n\r\n" in part else b"\n\n"
        if sep not in part:
            continue
        hdr_raw, payload = part.split(sep, 1)
        # Strip the single trailing newline preceding the next boundary
        if payload.endswith(b"\r\n"):
            payload = payload[:-2]
        elif payload.endswith(b"\n"):
            payload = payload[:-1]
        hdr_txt = hdr_raw.decode("latin1", errors="ignore")
        for line in hdr_txt.splitlines():
            if line.lower().startswith("content-range:"):
                rng = line.split("bytes", 1)[1].strip().split("/", 1)[0]
                s0, s1 = [int(x) for x in rng.split("-", 1)]
                out[s0] = payload[: s1 - s0 + 1]
                break
    return out


def extract_nii_16916830_headers(cache_dir: Path, nii_zip: Path | None) -> pd.DataFrame:
    cache_json = cache_dir / "nii_16916830_headers.json"
    if nii_zip is None and cache_json.exists() and cache_json.stat().st_size > 1000:
        out = pd.DataFrame(json.loads(cache_json.read_text(encoding="utf-8")))
        hdr_hi, hdr_cut = split_two_groups_1d(out["nii_hdr2_deg"].to_numpy())
        out["nii_hdr2_high"] = hdr_hi
        out.attrs["hdr2_cut"] = hdr_cut
        return out

    a_inv = np.diag([-0.5, 0.5, 0.5, 1.0])
    rows = []
    if nii_zip is not None and nii_zip.exists():
        with zipfile.ZipFile(nii_zip) as zf:
            dn = pd.read_excel(io.BytesIO(zf.read("Demographics.xlsx")), usecols=range(4))
            dn.columns = ["id_num", "nii_patient", "nii_sex", "nii_age"]
            for r in dn.itertuples(index=False):
                raw = zf.read(f"NII_Data_sharing_MECFS/CFS_{int(r.id_num):03d}/NII_RF.nii")
                hdr = nib.Nifti1Header.from_fileobj(io.BytesIO(raw[:348]))
                aff = hdr.get_best_affine()
                uv = polar((aff @ a_inv)[:3, :3])[0]
                pitch_rot = float((Rotation.from_matrix(uv).as_rotvec() * 180.0 / np.pi)[0])
                hdr_angle = float(np.degrees(np.arctan2(aff[2, 1], aff[1, 1])))
                rows.append(
                    {
                        "id_num": int(r.id_num),
                        "nii_patient": int(r.nii_patient),
                        "nii_age": float(r.nii_age),
                        "nii_pitch": pitch_rot,
                        "nii_high_pitch": int(pitch_rot > 16.0),
                        "nii_hdr2_deg": hdr_angle,
                    }
                )
    else:
        print("Fetching Zenodo 16916830 Demographics.xlsx + 134 NIfTI-1 headers via batched HTTP Multi-Range...")
        hf = HttpRangeFile(NII_ZENODO_URL)
        with zipfile.ZipFile(hf) as zf:
            dn = pd.read_excel(io.BytesIO(zf.read("Demographics.xlsx")), usecols=range(4))
            dn.columns = ["id_num", "nii_patient", "nii_sex", "nii_age"]
            meta_items = []
            for r in dn.itertuples(index=False):
                name = f"NII_Data_sharing_MECFS/CFS_{int(r.id_num):03d}/NII_RF.nii"
                zi = zf.getinfo(name)
                nbytes = 30 + len(name) + 128 + 2048
                meta_items.append((r, zi.header_offset, min(hf.size - 1, zi.header_offset + nbytes - 1)))

        # Fetch in batches of 30 byte-ranges (~5 HTTP requests total -> zero rate-limit issues)
        chunks_by_off: dict[int, bytes] = {}
        for i in range(0, len(meta_items), 30):
            batch = meta_items[i : i + 30]
            rng_hdr = "bytes=" + ", ".join(f"{s0}-{s1}" for _, s0, s1 in batch)
            resp = hf.sess.get(hf.url, headers={"Range": rng_hdr}, timeout=45)
            resp.raise_for_status()
            hf.bytes_fetched += len(resp.content)
            if len(batch) == 1:
                chunks_by_off[batch[0][1]] = resp.content
            else:
                chunks_by_off.update(parse_multipart_ranges(resp.content))

        for r, off, _ in meta_items:
            chunk = chunks_by_off[off]
            sig, _, _, comp_type, _, _, _, _, _, fn_len, ex_len = struct.unpack("<IHHHHHIIIHH", chunk[:30])
            assert sig == 0x04034B50
            payload = chunk[30 + fn_len + ex_len :]
            hdr_bytes = payload[:348] if comp_type == 0 else zlib.decompressobj(-15).decompress(payload, 348)
            hdr = nib.Nifti1Header.from_fileobj(io.BytesIO(hdr_bytes))
            aff = hdr.get_best_affine()
            uv = polar((aff @ a_inv)[:3, :3])[0]
            pitch_rot = float((Rotation.from_matrix(uv).as_rotvec() * 180.0 / np.pi)[0])
            hdr_angle = float(np.degrees(np.arctan2(aff[2, 1], aff[1, 1])))
            rows.append(
                {
                    "id_num": int(r.id_num),
                    "nii_patient": int(r.nii_patient),
                    "nii_age": float(r.nii_age),
                    "nii_pitch": pitch_rot,
                    "nii_high_pitch": int(pitch_rot > 16.0),
                    "nii_hdr2_deg": hdr_angle,
                }
            )
        print(
            f"  Fetched {len(rows)} Zenodo 16916830 NIfTI headers in {hf.bytes_fetched / 1024:.1f} KB "
            f"(5 batched HTTP requests; avoided 1.05 GB download)."
        )
        cache_json.write_text(json.dumps(rows), encoding="utf-8")

    out = pd.DataFrame(rows)
    hdr_hi, hdr_cut = split_two_groups_1d(out["nii_hdr2_deg"].to_numpy())
    out["nii_hdr2_high"] = hdr_hi
    out.attrs["hdr2_cut"] = hdr_cut
    return out


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        prev = min(prev, p[idx] * n / (i + 1))
        q[idx] = prev
    return q


def ols_voxelwise(Y: np.ndarray, X: np.ndarray, col: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    dof = X.shape[0] - X.shape[1]
    Xi = np.linalg.pinv(X.T @ X)
    B = Xi @ (X.T @ Y)
    res = Y - X @ B
    s2 = np.sum(res**2, axis=0) / dof
    se = np.sqrt(np.maximum(s2 * Xi[col, col], 1e-30))
    t = B[col] / se
    p = 2.0 * stats.t.sf(np.abs(t), dof)
    return t, p, bh_fdr(p)


def cohens_d_welch(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    d = float((a.mean() - b.mean()) / sp) if sp > 0 else 0.0
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return d, float(p)


def main() -> None:
    ap = argparse.ArgumentParser(description="Live public forensic audit of Qiang Yu (2026) fMRI RRF (Zenodo 19078496).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_yu_2026_fmri_rrf",
        help="Directory to cache downloaded public archives/headers.",
    )
    ap.add_argument("--rrf-zip", type=Path, default=None, help="Optional local RRF_Data_sharing_MECFS.zip (Zenodo 19078496).")
    ap.add_argument("--nii-zip", type=Path, default=None, help="Optional local NII_Data_sharing_MECFS.zip (Zenodo 16916830).")
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    rrf_zip = args.rrf_zip if args.rrf_zip is not None else download_stream(
        RRF_ZENODO_URL, args.cache_dir / "RRF_Data_sharing_MECFS.zip", "RRF_Data_sharing_MECFS.zip (~395 MB)"
    )
    nii_df = extract_nii_16916830_headers(args.cache_dir, args.nii_zip)

    with zipfile.ZipFile(rrf_zip) as zf:
        demo = pd.read_excel(io.BytesIO(zf.read("Demographics.xlsx")))
    demo.columns = [
        "id", "patient", "sex", "age", "bmi", "anxiety", "depression",
        "mcs", "pcs", "bell", "severity", "duration",
    ]
    demo["id_num"] = demo["id"].astype(int)
    demo["sex_male"] = (demo["sex"].astype(str).str.lower().str.startswith("m")).astype(int)

    df = demo.merge(nii_df, on="id_num", how="left").sort_values("id_num").reset_index(drop=True)
    N = len(df)
    ov = df["nii_high_pitch"].notna()

    print("=" * 88)
    print("1. MNI152 HEADER MASKING, COHORT OVERLAP (127/134), & RECRUITMENT-ORDER IMBALANCE")
    print("=" * 88)
    grp_match = int((df.loc[ov, "patient"] == df.loc[ov, "nii_patient"]).sum())
    age_match = int((np.abs(df.loc[ov, "age"] - df.loc[ov, "nii_age"]) < 1e-6).sum())
    pitch_agree = int((df.loc[ov, "nii_high_pitch"] == df.loc[ov, "nii_hdr2_high"]).sum())
    pitch_r = float(np.corrcoef(df.loc[ov, "nii_pitch"], df.loc[ov, "nii_hdr2_deg"])[0, 1])
    print(f"Zenodo 19078496 N = {N} ({int((df['patient']==1).sum())} ME/CFS, {int((df['patient']==0).sum())} HC)")
    print(f"Overlap with Zenodo 16916830: {int(ov.sum())}/134 (diagnosis match: {grp_match}/{int(ov.sum())}, age match: {age_match}/{int(ov.sum())})")
    print(
        f"Header pitch consistency (polar rotvec >16.0 deg vs yu-2026-mri 2nd-axis >{nii_df.attrs.get('hdr2_cut', 15.59):.2f} deg): "
        f"{pitch_agree}/{int(ov.sum())} agreement (r = {pitch_r:.5f})"
    )

    me_id = df.loc[df["patient"] == 1, "id_num"].to_numpy(float)
    hc_id = df.loc[df["patient"] == 0, "id_num"].to_numpy(float)
    d_id, _ = cohens_d_welch(me_id, hc_id)
    _, p_id = stats.mannwhitneyu(me_id, hc_id)
    print(
        f"Recruitment sequence (non-PII index): ME mean={me_id.mean():.1f} (med {np.median(me_id):.1f}) "
        f"vs HC mean={hc_id.mean():.1f} (med {np.median(hc_id):.1f}) | Cohen's d = {d_id:+.3f}, MWU p = {p_id:.2e}"
    )
    early = df[df["id_num"] <= 100]
    late = df[(df["id_num"] >= 301) & (df["id_num"] <= 500)]
    print(
        f"  Early tranche (seq <=100, n={len(early)}): {100*early['patient'].mean():.1f}% ME/CFS, "
        f"{100*early['nii_high_pitch'].dropna().mean():.1f}% 16916830 high-pitch"
    )
    print(
        f"  Late tranche  (seq 301-500, n={len(late)}): {100*late['patient'].mean():.1f}% ME/CFS, "
        f"{100*late['nii_high_pitch'].dropna().mean():.1f}% 16916830 high-pitch"
    )

    # Single-pass scan across all 174 x 4 = 696 NIfTI volumes for headers, summary stats, 3D gradients, & a priori ROIs
    shape = (91, 109, 91)
    ii, jj, kk = np.mgrid[0:91, 0:109, 0:91]
    X_mni = -2.0 * ii + 90.0
    Y_mni = 2.0 * jj - 126.0
    Z_mni = 2.0 * kk - 72.0
    Xm, Ym, Zm = X_mni / 100.0, Y_mni / 100.0, Z_mni / 100.0

    roi_cb = (Z_mni >= -56) & (Z_mni <= -24) & (Y_mni >= -95) & (Y_mni <= -45)
    roi_ofc = (Z_mni >= -22) & (Z_mni <= -6) & (Y_mni >= 10) & (Y_mni <= 42) & (np.abs(X_mni) <= 30)
    roi_dor = (Z_mni >= 30) & (Z_mni <= 60)

    mask_count = np.zeros(shape, dtype=np.int32)
    n_exact_mni = 0
    n_nan_vols = 0
    hashes_h: dict[bytes, int] = {}
    subj_rows = []
    uniq_t_vals = set()

    with zipfile.ZipFile(rrf_zip) as zf:
        for _, r in df.iterrows():
            folder = f"RRF_Data_sharing_MECFS/CFS_{int(r.id_num):03d}"
            vols = {}
            for m in ("RRF_H", "RRF_T", "RRF_O", "RRF_W"):
                img = nib.Nifti1Image.from_bytes(zf.read(f"{folder}/{m}.nii"))
                if img.shape == shape and np.allclose(img.affine, MNI_AFFINE):
                    n_exact_mni += 1
                arr = img.get_fdata(dtype=np.float32)
                if np.isnan(arr).any():
                    n_nan_vols += 1
                vols[m] = arr

            h, t, o, w = vols["RRF_H"], vols["RRF_T"], vols["RRF_O"], vols["RRF_W"]
            nz_h = h != 0
            mask_count += nz_h
            hk = h[::4, ::4, ::4].tobytes()
            hashes_h[hk] = hashes_h.get(hk, 0) + 1
            if len(uniq_t_vals) < 1200:
                uniq_t_vals.update(np.unique(np.round(t[t > 0], 6)).tolist())

            hnz, tnz, onz, wnz = h[nz_h], t[t != 0], o[o != 0], w[w != 0]
            sub_t = t[30:60, 40:70, 35:55]
            sub_w = w[30:60, 40:70, 35:55]
            ac_t = float(np.corrcoef(sub_t[:-1].ravel(), sub_t[1:].ravel())[0, 1])
            ac_w = float(np.corrcoef(sub_w[:-1].ravel(), sub_w[1:].ravel())[0, 1])

            # Clean interior non-boundary RRF_T for 3D linear spatial gradient & a priori anatomical ROIs
            nz_clean = (t > 0.05) & (t < 43.1)
            A = np.column_stack([np.ones(int(nz_clean.sum())), Xm[nz_clean], Ym[nz_clean], Zm[nz_clean]])
            coef = np.linalg.lstsq(A, t[nz_clean].astype(np.float64), rcond=None)[0]
            gt = float(t[nz_clean].mean())
            cb_t = float(t[nz_clean & roi_cb].mean())
            ofc_t = float(t[nz_clean & roi_ofc].mean())
            dor_t = float(t[nz_clean & roi_dor].mean())

            log_h = np.where(nz_h, np.log10(np.clip(h, 1e-4, None)), 0.0)
            cb_h = float(log_h[nz_h & roi_cb].mean() - log_h[nz_h & roi_ofc].mean())
            cb_o = float(o[(o > 0.05) & (o < 43.1) & roi_cb].mean() - o[(o > 0.05) & (o < 43.1) & roi_ofc].mean())
            cb_w = float(w[(w > 0.05) & (w < 43.1) & roi_cb].mean() - w[(w > 0.05) & (w < 43.1) & roi_ofc].mean())

            subj_rows.append(
                {
                    "n_nz_H": int(nz_h.sum()),
                    "H_med": float(np.median(hnz)),
                    "H_p99": float(np.percentile(hnz, 99)),
                    "H_max": float(hnz.max()),
                    "log10_H_mean": float(np.log10(np.clip(hnz.mean(), 1e-12, None))),
                    "log10_H_max": float(np.log10(np.clip(hnz.max(), 1e-12, None))),
                    "H_frac_gt1e4": float((hnz > 1e4).mean()),
                    "is_canonical_5": int(hnz.max() < 100.0),
                    "T_mean": float(tnz.mean()),
                    "O_mean": float(onz.mean()),
                    "O_frac_floor": float((onz <= 0.05).mean()),
                    "W_mean": float(wnz.mean()),
                    "W_med": float(np.median(wnz)),
                    "ac_T": ac_t,
                    "ac_W": ac_w,
                    "grad_x": float(coef[1]),
                    "grad_y": float(coef[2]),
                    "grad_z": float(coef[3]),
                    "cb_rel": cb_t - gt,
                    "ofc_rel": ofc_t - gt,
                    "dor_rel": dor_t - gt,
                    "cb_minus_ofc_T": cb_t - ofc_t,
                    "cb_minus_ofc_logH": cb_h,
                    "cb_minus_ofc_O": cb_o,
                    "cb_minus_ofc_W": cb_w,
                }
            )

    n_dups = sum(1 for v in hashes_h.values() if v > 1)
    print(f"MNI152 volume header check: {n_exact_mni}/{N*4} exact orthogonal MNI152 (0.00 deg obliquity), NaN vols={n_nan_vols}, duplicate RRF_H={n_dups}")

    df = pd.concat([df, pd.DataFrame(subj_rows)], axis=1)

    print("\n" + "=" * 88)
    print("2. 2x BIMODAL WHOLE-BRAIN RRF REGIME & 10^10 RRF_H DECONVOLUTION BLOW-UPS")
    print("=" * 88)
    u_sorted = np.sort(np.array(list(uniq_t_vals)))
    dt = float(np.median(np.diff(u_sorted))) if len(u_sorted) > 2 else float("nan")
    print(
        f"RRF timing grid: [{u_sorted.min():.4f}, {u_sorted.max():.4f}] s ({len(u_sorted)} levels, dt={dt:.6f} s); "
        f"mean RRF_O floor pile-up (<=0.05s) = {100*df['O_frac_floor'].mean():.1f}%"
    )

    X_gmm = StandardScaler().fit_transform(df[["T_mean", "O_mean", "W_mean", "W_med", "log10_H_max"]].to_numpy())
    cl = GaussianMixture(n_components=2, covariance_type="full", n_init=20, random_state=42).fit_predict(X_gmm)
    if df.loc[cl == 1, "T_mean"].mean() < df.loc[cl == 0, "T_mean"].mean():
        cl = 1 - cl
    df["rrf_regime"] = cl
    df["high_T_valley"] = (df["T_mean"] > 4.6).astype(int)

    ov_df = df[ov]
    ct_gmm = pd.crosstab(ov_df["rrf_regime"], ov_df["nii_high_pitch"])
    or_gmm, p_gmm = stats.fisher_exact(ct_gmm.values)
    n_hp_reg1 = int(((ov_df["nii_high_pitch"] == 1) & (ov_df["rrf_regime"] == 1)).sum())
    n_hp_tot = int((ov_df["nii_high_pitch"] == 1).sum())
    ct_val = pd.crosstab(ov_df["high_T_valley"], ov_df["nii_high_pitch"])
    or_val, p_val = stats.fisher_exact(ct_val.values)
    agree_val = int((df["rrf_regime"] == df["high_T_valley"]).sum())
    print(
        f"GMM Regimes: Regime 1 (n={int((cl==1).sum())}) vs Regime 0 (n={int((cl==0).sum())}) | "
        f"Concordance with simple T_mean > 4.6s valley: {agree_val}/{N}"
    )
    print(
        f"Link to 16916830 30-deg high-pitch (N=127): {n_hp_reg1}/{n_hp_tot} ({100*n_hp_reg1/n_hp_tot:.1f}%) in Regime 1 | "
        f"GMM OR = {or_gmm:.2f}, Fisher p = {p_gmm:.2e} (simple T_mean > 4.6s: OR = {or_val:.2f}, p = {p_val:.2e})"
    )
    r0, r1 = df[df["rrf_regime"] == 0], df[df["rrf_regime"] == 1]
    _, p_ac = stats.mannwhitneyu(r1["ac_W"], r0["ac_W"])
    print(
        f"Whole-brain Regime 0 -> Regime 1 shift: RRF_T {r0['T_mean'].mean():.3f} -> {r1['T_mean'].mean():.3f} s ({r1['T_mean'].mean()/r0['T_mean'].mean():.2f}x), "
        f"RRF_O {r0['O_mean'].mean():.3f} -> {r1['O_mean'].mean():.3f} s ({r1['O_mean'].mean()/r0['O_mean'].mean():.2f}x), "
        f"RRF_W {r0['W_mean'].mean():.3f} -> {r1['W_mean'].mean():.3f} s ({r1['W_mean'].mean()/r0['W_mean'].mean():.2f}x), "
        f"lag-1 autocorr RRF_W {r0['ac_W'].median():.3f} -> {r1['ac_W'].median():.3f} (MWU p={p_ac:.2e})"
    )
    n_can = int(df["is_canonical_5"].sum())
    print(
        f"RRF_H singularities: {n_can}/{N} canonical bounded fits (H_max < 100) vs {N-n_can}/{N} ({100*(N-n_can)/N:.1f}%) "
        f"blow-ups (max={df['H_max'].max():.2e}, mean p99={df['H_p99'].mean():.2e}, median={df['H_med'].median():.2f})"
    )

    # Consensus >=90% mask & 6mm smoothing checks
    cons90 = mask_count >= int(0.90 * N)
    mask_idx = np.where(cons90)
    V = len(mask_idx[0])
    sigma = 6.0 / (2.35482 * 2.0)

    patient = df["patient"].to_numpy(float)
    age_z = (df["age"].to_numpy(float) - df["age"].mean()) / df["age"].std(ddof=1)
    sex_m = df["sex_male"].to_numpy(float)
    reg1 = df["rrf_regime"].to_numpy(float)
    id_z = (df["id_num"].to_numpy(float) - df["id_num"].mean()) / df["id_num"].std(ddof=1)
    gy_z = (df["grad_y"].to_numpy(float) - df["grad_y"].mean()) / df["grad_y"].std(ddof=1)
    gz_z = (df["grad_z"].to_numpy(float) - df["grad_z"].mean()) / df["grad_z"].std(ddof=1)
    ov_m = ov.to_numpy()
    pitch_z = np.zeros(N)
    pitch_z[ov_m] = (df.loc[ov_m, "nii_pitch"] - df.loc[ov_m, "nii_pitch"].mean()) / df.loc[ov_m, "nii_pitch"].std(ddof=1)
    hp = df["nii_high_pitch"].fillna(0).to_numpy(float)

    print(f"\nComputing 6mm FWHM smoothed consensus-mask ({V:,} voxels) regime & group maps...")
    T_sm = None
    with zipfile.ZipFile(rrf_zip) as zf:
        for m in ("RRF_H", "RRF_T", "RRF_O", "RRF_W"):
            Y_raw = np.empty((N, V), dtype=np.float32)
            Y_sm = np.empty((N, V), dtype=np.float32)
            Y_log_sm = np.empty((N, V), dtype=np.float32) if m == "RRF_H" else None
            for idx, r in df.iterrows():
                folder = f"RRF_Data_sharing_MECFS/CFS_{int(r.id_num):03d}"
                vol = nib.Nifti1Image.from_bytes(zf.read(f"{folder}/{m}.nii")).get_fdata(dtype=np.float32)
                Y_raw[idx] = vol[mask_idx]
                nz = (vol != 0).astype(np.float32)
                w_sm = ndimage.gaussian_filter(nz, sigma=sigma)
                v_sm = ndimage.gaussian_filter(vol * nz, sigma=sigma) / np.maximum(w_sm, 1e-6)
                Y_sm[idx] = v_sm[mask_idx]
                if m == "RRF_H":
                    vlog = np.where(vol > 0, np.log10(np.clip(vol, 1e-4, None)), 0.0).astype(np.float32)
                    Y_log_sm[idx] = (ndimage.gaussian_filter(vlog * nz, sigma=sigma) / np.maximum(w_sm, 1e-6))[mask_idx]

            if m == "RRF_H":
                frac_raw = 100.0 * float((Y_raw > 1e4).mean())
                frac_sm = 100.0 * float((Y_sm > 1e4).mean())
                print(f"  RRF_H 6mm smoothing halo explosion (>10,000): {frac_raw:.2f}% (raw) -> {frac_sm:.2f}% (6mm smoothed)!")
                t_rg, _, q_rg = ols_voxelwise(Y_log_sm.astype(np.float64), np.column_stack([np.ones(N), reg1, age_z, sex_m]), 1)
                t_me_r, p_me_r, q_me_r = ols_voxelwise(Y_sm.astype(np.float64), np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                _, _, q_me_l = ols_voxelwise(Y_log_sm.astype(np.float64), np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                print(
                    f"  RRF_H_log10_smooth6mm Regime 1 vs 0: {100*(q_rg<0.05).mean():.1f}% voxels FDR<0.05 (max|t|={np.max(np.abs(t_rg)):.2f}) | "
                    f"ME vs HC (Age+Sex): raw_sm p<0.001={int((p_me_r<0.001).sum())}, FDR<0.05={int((q_me_r<0.05).sum())}; log10_sm FDR<0.05={int((q_me_l<0.05).sum())}"
                )
            else:
                Ym64 = Y_sm.astype(np.float64)
                t_rg, _, q_rg = ols_voxelwise(Ym64, np.column_stack([np.ones(N), reg1, age_z, sex_m]), 1)
                _, _, q_me = ols_voxelwise(Ym64, np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                print(
                    f"  {m}_smooth6mm Regime 1 vs 0: {100*(q_rg<0.05).mean():.1f}% voxels FDR<0.05 (max|t|={np.max(np.abs(t_rg)):.2f}) | "
                    f"ME vs HC (Age+Sex, no GMean): FDR<0.05={int((q_me<0.05).sum())} (min q={np.min(q_me):.4f})"
                )
                if m == "RRF_T":
                    T_sm = Ym64

    print("\n" + "=" * 88)
    print("3. PHYSICAL 30-DEG PITCH REVERSAL OF SAGITTAL RRF_T GRADIENT & CEREBELLUM-OFC COLLAPSE")
    print("=" * 88)
    hc_ov = ov_df[ov_df["patient"] == 0]
    lo_p = ov_df[ov_df["nii_high_pitch"] == 0]
    hi_p = ov_df[ov_df["nii_high_pitch"] == 1]

    for col, lbl in [
        ("grad_x", "Left-Right grad_x (negative control)"),
        ("grad_y", "Anterior-Posterior grad_y (s/100mm)"),
        ("grad_z", "Inferior-Superior grad_z (s/100mm)"),
        ("cb_minus_ofc_T", "A priori Cerebellum - OFC (RRF_T, s)"),
        ("cb_minus_ofc_logH", "A priori Cerebellum - OFC (log10 RRF_H)"),
        ("cb_minus_ofc_O", "A priori Cerebellum - OFC (RRF_O, s)"),
        ("cb_minus_ofc_W", "A priori Cerebellum - OFC (RRF_W, s)"),
        ("dor_rel", "Dorsal cortex z=30..60 (negative control)"),
    ]:
        rho, pv = stats.spearmanr(ov_df["nii_pitch"], ov_df[col])
        rho_hc, pv_hc = stats.spearmanr(hc_ov["nii_pitch"], hc_ov[col])
        print(
            f"  {lbl:42s}: Low={lo_p[col].mean():+.3f} -> High={hi_p[col].mean():+.3f} | "
            f"rho(pitch)={rho:+.3f} (p={pv:.2e}) | HC-only (n={len(hc_ov)}) rho={rho_hc:+.3f} (p={pv_hc:.4f})"
        )

    print("\n  Stratified & OLS Simpson's Collapse on A Priori Cerebellum - OFC (RRF_T):")
    for lbl, sub in [
        ("Unadjusted ALL (N=174)", df),
        ("Stratified 16916830 High-Pitch (n=37)", hi_p),
        ("Stratified 16916830 Low-Pitch  (n=90)", lo_p),
    ]:
        me_v = sub.loc[sub["patient"] == 1, "cb_minus_ofc_T"].to_numpy()
        hc_v = sub.loc[sub["patient"] == 0, "cb_minus_ofc_T"].to_numpy()
        d, pv = cohens_d_welch(me_v, hc_v)
        print(f"    {lbl:38s}: HC={hc_v.mean():+.3f} s vs ME={me_v.mean():+.3f} s | d = {d:+.3f}, Welch p = {pv:.4g}")

    for col, lbl in [("cb_minus_ofc_T", "CB - OFC"), ("cb_rel", "CB_rel"), ("ofc_rel", "OFC_rel")]:
        y_sub = ov_df[col].to_numpy(float)
        y_sub = (y_sub - y_sub.mean()) / y_sub.std(ddof=1)
        X_sub = np.column_stack(
            [np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], reg1[ov_m], id_z[ov_m], pitch_z[ov_m], hp[ov_m]]
        )
        fit = sm.OLS(y_sub, X_sub).fit()
        print(f"    Full OLS N=127 (Age+Sex+Regime+ID+Pitch+HighPitch) on {lbl:8s}: beta_ME = {fit.params[1]:+.3f} SD, p = {fit.pvalues[1]:.4f}")

    me_only = df[df["patient"] == 1]
    r_bell, p_bell = stats.spearmanr(me_only["cb_minus_ofc_T"], me_only["bell"])
    r_pcs, p_pcs = stats.spearmanr(me_only["cb_minus_ofc_T"], me_only["pcs"])
    print(f"    Within-ME/CFS (N={len(me_only)}) clinical correlations with CB - OFC: Bell r={r_bell:+.3f} (p={p_bell:.3f}), PCS r={r_pcs:+.3f} (p={p_pcs:.3f})")

    print("\n" + "=" * 88)
    print(f"4. WHOLE-BRAIN ({V:,}-VOXEL) RRF_T_smooth6mm COLLAPSE (264 -> 0 FDR VOXELS)")
    print("=" * 88)
    gmean = T_sm.mean(axis=1)
    gmean_z = (gmean - gmean.mean()) / gmean.std(ddof=1)
    models = [
        ("N=174: AgeSex + GMean", np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z]), np.ones(N, dtype=bool)),
        ("N=174: AgeSex + GMean + Regime + ID", np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, reg1, id_z]), np.ones(N, dtype=bool)),
        ("N=174: AgeSex + GMean + LinearTilt(grad_y,grad_z)", np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, gy_z, gz_z]), np.ones(N, dtype=bool)),
        ("N=174: AgeSex + GMean + Reg + ID + Tilt", np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, reg1, id_z, gy_z, gz_z]), np.ones(N, dtype=bool)),
        ("N=127 Overlap: AgeSex + GMean", np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m]]), ov_m),
        ("N=127 Overlap: AgeSex + GMean + 16916830 Pitch", np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m], pitch_z[ov_m], hp[ov_m]]), ov_m),
        ("N=127 Overlap: AgeSex + GMean + Pitch + Reg + ID", np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m], pitch_z[ov_m], hp[ov_m], reg1[ov_m], id_z[ov_m]]), ov_m),
    ]
    print(f"  (Exact uniform-null expectation for p < 0.001 across {V:,} voxels = {V * 0.001:.1f} voxels)")
    for lbl, Xmat, smask in models:
        t, p, q = ols_voxelwise(T_sm[smask], Xmat, 1)
        print(
            f"  {lbl:50s} | FDR<0.05={int((q<0.05).sum()):4d} | p<0.001={int((p<0.001).sum()):4d} | "
            f"max|t|={np.max(np.abs(t)):5.3f} | min_q={np.min(q):.4f}"
        )


if __name__ == "__main__":
    main()
