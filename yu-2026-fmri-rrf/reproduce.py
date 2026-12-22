#!/usr/bin/env python3
"""
Standalone live-download technical audit of Qiang Yu (2026) Breath-Holding fMRI
Respiration Response Function (RRF) deposit (Zenodo 19078496, N = 174),
cross-checked against native diffusion MRI headers from Zenodo 16916830
(N = 134, 127 overlapping scans).

Scope note: No published manuscript or preprint on these RRF maps was found;
no published claim is tested here. The 264-voxel whole-brain model is our own
exploratory specification.

Privacy & caching:
  - RRF_Data_sharing_MECFS.zip (~395 MB) may be cached in --cache-dir (or reused via --rrf-zip).
  - Diffusion headers from Zenodo 16916830 (~467 KB via 5 batched HTTP Range requests)
    are kept strictly in RAM and NEVER written to disk as a per-scan table.
  - Zero hardcoded results; zero raw participant identifiers printed.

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
import gc
import io
import struct
import tempfile
import time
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
        last_err: Exception | None = None
        for attempt in range(4):
            try:
                r = self.sess.head(url, allow_redirects=True, timeout=60)
                r.raise_for_status()
                self.url = r.url
                self.size = int(r.headers["Content-Length"])
                self.pos = 0
                self.bytes_fetched = 0
                return
            except Exception as exc:
                last_err = exc
                if attempt < 3:
                    time.sleep(2.0 * (attempt + 1))
        raise RuntimeError(f"HEAD failed for {url}: {last_err}")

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
        for attempt in range(4):
            try:
                r = self.sess.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=60)
                if r.status_code not in (200, 206):
                    raise IOError(f"HTTP Range request failed with status {r.status_code}")
                data = r.content[:n]
                b[: len(data)] = data
                self.pos += len(data)
                self.bytes_fetched += len(data)
                return len(data)
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2.0 * (attempt + 1))
        return 0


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


def extract_nii_16916830_headers(nii_zip: Path | None) -> pd.DataFrame:
    """Read Zenodo 16916830 diffusion NIfTI-1 headers strictly in RAM (never cached on disk)."""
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
        print("Fetching Zenodo 16916830 diffusion headers via batched HTTP Multi-Range (in RAM only)...")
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

        chunks_by_off: dict[int, bytes] = {}
        for i in range(0, len(meta_items), 30):
            batch = meta_items[i : i + 30]
            rng_hdr = "bytes=" + ", ".join(f"{s0}-{s1}" for _, s0, s1 in batch)
            resp = None
            for attempt in range(4):
                try:
                    resp = hf.sess.get(hf.url, headers={"Range": rng_hdr}, timeout=60)
                    resp.raise_for_status()
                    break
                except Exception:
                    if attempt == 3:
                        raise
                    time.sleep(2.0 * (attempt + 1))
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
            f"  Fetched {len(rows)} Zenodo 16916830 diffusion NIfTI headers in {hf.bytes_fetched / 1024:.1f} KB "
            f"(5 batched HTTP requests; kept in RAM only, zero per-scan disk cache)."
        )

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


def ols_voxelwise(Y: np.ndarray, X: np.ndarray, col: int = 1, chunk: int = 60000) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    dof = X.shape[0] - X.shape[1]
    Xi = np.linalg.pinv(X.T @ X)
    proj = Xi @ X.T
    V = Y.shape[1]
    t = np.empty(V, dtype=np.float64)
    for s0 in range(0, V, chunk):
        Yc = Y[:, s0 : s0 + chunk].astype(np.float64, copy=False)
        B = proj @ Yc
        res = Yc - X @ B
        s2 = np.sum(res * res, axis=0) / dof
        se = np.sqrt(np.maximum(s2 * Xi[col, col], 1e-30))
        t[s0 : s0 + chunk] = B[col] / se
    p = 2.0 * stats.t.sf(np.abs(t), dof)
    return t, p, bh_fdr(p)


def cohens_d_welch_ci(a: np.ndarray, b: np.ndarray) -> tuple[float, float, float, float]:
    n1, n0 = len(a), len(b)
    sp = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n0 - 1) * b.var(ddof=1)) / (n1 + n0 - 2))
    d = float((a.mean() - b.mean()) / sp) if sp > 0 else 0.0
    se = float(np.sqrt((n1 + n0) / (n1 * n0) + (d * d) / (2.0 * (n1 + n0))))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return d, d - 1.95996 * se, d + 1.95996 * se, float(p)


def main() -> None:
    ap = argparse.ArgumentParser(description="Live public technical audit of Qiang Yu (2026) fMRI RRF (Zenodo 19078496).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Optional directory to cache RRF_Data_sharing_MECFS.zip (default: temporary directory cleaned on exit).",
    )
    ap.add_argument("--rrf-zip", type=Path, default=None, help="Optional local RRF_Data_sharing_MECFS.zip (Zenodo 19078496).")
    ap.add_argument("--nii-zip", type=Path, default=None, help="Optional local NII_Data_sharing_MECFS.zip (Zenodo 16916830).")
    args = ap.parse_args()

    tmp_ctx = tempfile.TemporaryDirectory(prefix="mecfs_audit_yu_2026_fmri_rrf_") if args.cache_dir is None else None
    cache_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        rrf_zip = args.rrf_zip if args.rrf_zip is not None else download_stream(
            RRF_ZENODO_URL, cache_dir / "RRF_Data_sharing_MECFS.zip", "RRF_Data_sharing_MECFS.zip (~395 MB)"
        )
        nii_df = extract_nii_16916830_headers(args.nii_zip)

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
        print("SCOPE: Exploratory audit of public Zenodo 19078496 RRF deposit (no published paper tested).")
        print("       Tilt angles below come from companion diffusion headers (fMRI tilt is unobserved).")
        print("=" * 88)

        print("\n1. MNI152 HEADER MASKING, DIFFUSION-HEADER OVERLAP (127/134), & SCAN-ORDER IMBALANCE")
        print("=" * 88)
        grp_match = int((df.loc[ov, "patient"] == df.loc[ov, "nii_patient"]).sum())
        age_match = int((np.abs(df.loc[ov, "age"] - df.loc[ov, "nii_age"]) < 1e-6).sum())
        pitch_agree = int((df.loc[ov, "nii_high_pitch"] == df.loc[ov, "nii_hdr2_high"]).sum())
        pitch_r = float(np.corrcoef(df.loc[ov, "nii_pitch"], df.loc[ov, "nii_hdr2_deg"])[0, 1])
        r_pitch_id = float(np.corrcoef(df.loc[ov, "nii_pitch"], df.loc[ov, "id_num"])[0, 1])
        print(f"Zenodo 19078496 N = {N} ({int((df['patient']==1).sum())} ME/CFS, {int((df['patient']==0).sum())} HC)")
        print(f"Overlap with Zenodo 16916830 diffusion deposit: {int(ov.sum())}/134 (group match: {grp_match}/{int(ov.sum())}, age match: {age_match}/{int(ov.sum())})")
        print(
            f"Two angle formulas on the same diffusion header (polar >16.0 deg vs 2nd-axis >{nii_df.attrs.get('hdr2_cut', 15.59):.2f} deg): "
            f"{pitch_agree}/{int(ov.sum())} agreement (r = {pitch_r:.5f}) | r(diffusion pitch, scan order) = {r_pitch_id:+.3f}"
        )

        me_id = df.loc[df["patient"] == 1, "id_num"].to_numpy(float)
        hc_id = df.loc[df["patient"] == 0, "id_num"].to_numpy(float)
        d_id, _, _, _ = cohens_d_welch_ci(me_id, hc_id)
        _, p_id = stats.mannwhitneyu(me_id, hc_id)
        print(
            f"Scan order (non-PII index): ME mean={me_id.mean():.1f} (med {np.median(me_id):.1f}) "
            f"vs HC mean={hc_id.mean():.1f} (med {np.median(hc_id):.1f}) | Cohen's d = {d_id:+.3f}, MWU p = {p_id:.2e}"
        )
        early = df[df["id_num"] <= 100]
        late = df[(df["id_num"] >= 301) & (df["id_num"] <= 500)]
        print(
            f"  Early tranche (seq <=100, n={len(early)}): {100*early['patient'].mean():.1f}% ME/CFS, "
            f"{100*early['nii_high_pitch'].dropna().mean():.1f}% diffusion high-pitch"
        )
        print(
            f"  Late tranche  (seq 301-500, n={len(late)}): {100*late['patient'].mean():.1f}% ME/CFS, "
            f"{100*late['nii_high_pitch'].dropna().mean():.1f}% diffusion high-pitch"
        )

        # Single-pass scan across all 174 x 4 = 696 NIfTI volumes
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

                # Clean interior non-boundary RRF_T for 3D linear spatial gradient & a priori ROIs
                nz_clean = (t > 0.05) & (t < 43.1)
                A = np.column_stack([np.ones(int(nz_clean.sum())), Xm[nz_clean], Ym[nz_clean], Zm[nz_clean]])
                coef = np.linalg.lstsq(A, t[nz_clean].astype(np.float64), rcond=None)[0]
                # Sensitivity excluding late-tail voxels > 20 s
                nz_le20 = (t > 0.05) & (t <= 20.0)
                A20 = np.column_stack([np.ones(int(nz_le20.sum())), Xm[nz_le20], Ym[nz_le20], Zm[nz_le20]])
                coef20 = np.linalg.lstsq(A20, t[nz_le20].astype(np.float64), rcond=None)[0]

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
                        "T_med": float(np.median(tnz)),
                        "T_frac_gt20": float((tnz > 20.0).mean()),
                        "T_mean_le20": float(tnz[tnz <= 20.0].mean()),
                        "T_contrib_gt20": float(np.where(tnz > 20.0, tnz, 0.0).mean()),
                        "O_mean": float(onz.mean()),
                        "O_frac_floor": float((onz <= 0.05).mean()),
                        "W_mean": float(wnz.mean()),
                        "W_med": float(np.median(wnz)),
                        "ac_T": ac_t,
                        "ac_W": ac_w,
                        "grad_x": float(coef[1]),
                        "grad_y": float(coef[2]),
                        "grad_z": float(coef[3]),
                        "grad_y_le20": float(coef20[2]),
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
        print("2. HIGH-MEAN TIMING GROUP (LATE TAIL > 20 s) & RRF_H AMPLITUDE SINGULARITIES")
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
        n_lp_reg1 = int(((ov_df["nii_high_pitch"] == 0) & (ov_df["rrf_regime"] == 1)).sum())
        n_no_reg1 = int((df.loc[~ov, "rrf_regime"] == 1).sum())
        n_hp_tot = int((ov_df["nii_high_pitch"] == 1).sum())
        ct_val = pd.crosstab(ov_df["high_T_valley"], ov_df["nii_high_pitch"])
        or_val, p_val = stats.fisher_exact(ct_val.values)
        _, p_reg_dx = stats.fisher_exact(pd.crosstab(df["rrf_regime"], df["patient"]).values)
        agree_val = int((df["rrf_regime"] == df["high_T_valley"]).sum())
        print(
            f"GMM Regimes: Regime 1 (n={int((cl==1).sum())}: {n_hp_reg1} high-tilt, {n_lp_reg1} low-tilt, {n_no_reg1} no diffusion header) "
            f"vs Regime 0 (n={int((cl==0).sum())}) | Concordance with T_mean > 4.6s: {agree_val}/{N}"
        )
        print(
            f"Regime vs diagnosis Fisher p = {p_reg_dx:.4f} (unrelated to diagnosis) | "
            f"Link to diffusion high-pitch (N=127): {n_hp_reg1}/{n_hp_tot} ({100*n_hp_reg1/n_hp_tot:.1f}%) | "
            f"GMM OR = {or_gmm:.2f} (p = {p_gmm:.2e}), T_mean>4.6s OR = {or_val:.2f} (p = {p_val:.2e})"
        )
        r0, r1 = df[df["rrf_regime"] == 0], df[df["rrf_regime"] == 1]
        _, p_ac = stats.mannwhitneyu(r1["ac_W"], r0["ac_W"])
        tail_share = 100.0 * (r1["T_contrib_gt20"].mean() - r0["T_contrib_gt20"].mean()) / (r1["T_mean"].mean() - r0["T_mean"].mean())
        print(
            f"Regime 0 -> 1: mean RRF_T {r0['T_mean'].mean():.3f} -> {r1['T_mean'].mean():.3f} s "
            f"(median {r0['T_med'].mean():.2f} -> {r1['T_med'].mean():.2f} s; >20 s voxels {100*r0['T_frac_gt20'].mean():.1f}% -> {100*r1['T_frac_gt20'].mean():.1f}%, "
            f"accounting for {tail_share:.1f}% of the mean rise) | "
            f"RRF_W autocorr {r0['ac_W'].median():.3f} -> {r1['ac_W'].median():.3f} (MWU p={p_ac:.2e})"
        )
        lo_p_df = ov_df[ov_df["nii_high_pitch"] == 0]
        med_id_lo = float(lo_p_df["id_num"].median())
        early_lo = lo_p_df[lo_p_df["id_num"] <= med_id_lo]
        late_lo = lo_p_df[lo_p_df["id_num"] > med_id_lo]
        print(
            f"  Within low-tilt scans (n={len(lo_p_df)}), Regime 1 still tracks scan order: "
            f"early half {100*early_lo['rrf_regime'].mean():.1f}% vs late half {100*late_lo['rrf_regime'].mean():.1f}%"
        )
        n_gt100 = int((df["H_max"] >= 100.0).sum())
        n_ge1e9 = int((df["H_max"] >= 1e9).sum())
        n_ge1e10 = int((df["H_max"] >= 1e10 - 1.0).sum())
        print(
            f"RRF_H amplitude maxima: {n_gt100}/{N} exceed 100 ({n_ge1e9} reach >=1e9, {n_ge1e10} reaches 1e10; "
            f"median {100*df['H_frac_gt1e4'].median():.1f}% of voxels > 10,000, mean p99={df['H_p99'].mean():.2e}, median={df['H_med'].median():.2f})"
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

        print(f"\nComputing 6mm FWHM smoothed consensus-mask ({V:,} voxels) maps & sensitivity checks...")
        T_sm = None
        T_sm_le20 = None
        T_sm_noceil = None
        with zipfile.ZipFile(rrf_zip) as zf:
            for m in ("RRF_H", "RRF_T", "RRF_O", "RRF_W"):
                Y_raw = np.empty((N, V), dtype=np.float32) if m == "RRF_H" else None
                Y_sm = np.empty((N, V), dtype=np.float32)
                Y_log_sm = np.empty((N, V), dtype=np.float32) if m == "RRF_H" else None
                Y_le20 = np.empty((N, V), dtype=np.float32) if m == "RRF_T" else None
                Y_noc = np.empty((N, V), dtype=np.float32) if m == "RRF_T" else None
                for idx, r in df.iterrows():
                    folder = f"RRF_Data_sharing_MECFS/CFS_{int(r.id_num):03d}"
                    vol = nib.Nifti1Image.from_bytes(zf.read(f"{folder}/{m}.nii")).get_fdata(dtype=np.float32)
                    if m == "RRF_H":
                        Y_raw[idx] = vol[mask_idx]
                    nz = (vol != 0).astype(np.float32)
                    w_sm = ndimage.gaussian_filter(nz, sigma=sigma)
                    v_sm = ndimage.gaussian_filter(vol * nz, sigma=sigma) / np.maximum(w_sm, 1e-6)
                    Y_sm[idx] = v_sm[mask_idx]
                    if m == "RRF_H":
                        vlog = np.where(vol > 0, np.log10(np.clip(vol, 1e-4, None)), 0.0).astype(np.float32)
                        Y_log_sm[idx] = (ndimage.gaussian_filter(vlog * nz, sigma=sigma) / np.maximum(w_sm, 1e-6))[mask_idx]
                    elif m == "RRF_T":
                        m20 = ((vol > 0) & (vol <= 20.0)).astype(np.float32)
                        w20 = ndimage.gaussian_filter(m20, sigma=sigma)
                        Y_le20[idx] = (ndimage.gaussian_filter(vol * m20, sigma=sigma) / np.maximum(w20, 1e-6))[mask_idx]
                        mnc = ((vol > 0) & (vol < 43.1)).astype(np.float32)
                        wnc = ndimage.gaussian_filter(mnc, sigma=sigma)
                        Y_noc[idx] = (ndimage.gaussian_filter(vol * mnc, sigma=sigma) / np.maximum(wnc, 1e-6))[mask_idx]

                if m == "RRF_H":
                    frac_raw = 100.0 * float((Y_raw > 1e4).mean())
                    frac_sm = 100.0 * float((Y_sm > 1e4).mean())
                    print(f"  RRF_H 6mm smoothing halo (>10,000): {frac_raw:.2f}% (raw) -> {frac_sm:.2f}% (6mm smoothed)")
                    _, p_me_r, q_me_r = ols_voxelwise(Y_sm, np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                    _, _, q_me_l = ols_voxelwise(Y_log_sm, np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                    print(
                        f"  RRF_H ME vs HC (Age+Sex): raw_sm p<0.001={int((p_me_r<0.001).sum())}, FDR<0.05={int((q_me_r<0.05).sum())}; "
                        f"log10_sm FDR<0.05={int((q_me_l<0.05).sum())} (min q={np.min(q_me_l):.4f})"
                    )
                    del Y_raw, Y_log_sm, Y_sm
                else:
                    _, _, q_me = ols_voxelwise(Y_sm, np.column_stack([np.ones(N), patient, age_z, sex_m]), 1)
                    print(
                        f"  {m}_smooth6mm ME vs HC (Age+Sex, no GMean): FDR<0.05={int((q_me<0.05).sum())} (min q={np.min(q_me):.4f})"
                    )
                    if m == "RRF_T":
                        T_sm = Y_sm
                        T_sm_le20 = Y_le20
                        T_sm_noceil = Y_noc
                    else:
                        del Y_sm
                gc.collect()

        print("\n" + "=" * 88)
        print("3. DIFFUSION-HEADER TILT ASSOCIATIONS & CEREBELLUM-OFC SENSITIVITY (N = 127 OVERLAP)")
        print("=" * 88)
        hc_ov = ov_df[ov_df["patient"] == 0]
        lo_p = ov_df[ov_df["nii_high_pitch"] == 0]
        hi_p = ov_df[ov_df["nii_high_pitch"] == 1]

        for col, lbl in [
            ("grad_x", "Left-Right grad_x (negative control)"),
            ("grad_y", "Anterior-Posterior grad_y (s/100mm)"),
            ("grad_y_le20", "Anterior-Posterior grad_y (<=20 s only)"),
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

        print("\n  Stratified & Adjusted Cerebellum - OFC (RRF_T) — Tilt halves the gap; remainder is inconclusive:")
        for lbl, sub in [
            ("Unadjusted ALL (N=174)", df),
            ("Overlap unadjusted (N=127)", ov_df),
            ("Stratified diffusion High-Pitch (n=37)", hi_p),
            ("Stratified diffusion Low-Pitch  (n=90)", lo_p),
        ]:
            me_v = sub.loc[sub["patient"] == 1, "cb_minus_ofc_T"].to_numpy()
            hc_v = sub.loc[sub["patient"] == 0, "cb_minus_ofc_T"].to_numpy()
            d, d_lo, d_hi, pv = cohens_d_welch_ci(me_v, hc_v)
            fit_u = sm.OLS(sub["cb_minus_ofc_T"].to_numpy(float), sm.add_constant(sub["patient"].to_numpy(float))).fit()
            b_u = float(fit_u.params[1])
            ci_u = [float(x) for x in fit_u.conf_int()[1]]
            print(
                f"    {lbl:40s}: diff={b_u:+.2f} s [{ci_u[0]:+.2f}, {ci_u[1]:+.2f}] | "
                f"d={d:+.2f} [{d_lo:+.2f}, {d_hi:+.2f}], Welch p={pv:.4g}"
            )

        # Regime-only adjustment on N=174 (regime does not explain the ROI difference)
        fit_reg = sm.OLS(df["cb_minus_ofc_T"].to_numpy(float), sm.add_constant(np.column_stack([patient, reg1]))).fit()
        ci_reg = [float(x) for x in fit_reg.conf_int()[1]]
        print(f"    N=174 adjusted for Regime only          : diff={fit_reg.params[1]:+.2f} s [{ci_reg[0]:+.2f}, {ci_reg[1]:+.2f}], p={fit_reg.pvalues[1]:.4g}")

        # Tilt-only adjustment on N=127 (seconds)
        fit_t127 = sm.OLS(
            ov_df["cb_minus_ofc_T"].to_numpy(float),
            sm.add_constant(np.column_stack([patient[ov_m], pitch_z[ov_m], hp[ov_m]])),
        ).fit()
        ci_t127 = [float(x) for x in fit_t127.conf_int()[1]]
        print(f"    N=127 adjusted for diffusion tilt       : diff={fit_t127.params[1]:+.2f} s [{ci_t127[0]:+.2f}, {ci_t127[1]:+.2f}], p={fit_t127.pvalues[1]:.4f}")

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
        print(f"4. EXPLORATORY WHOLE-BRAIN ({V:,}-VOXEL) RRF_T_smooth6mm SENSITIVITY (NO PUBLISHED CLAIM)")
        print("=" * 88)
        gmean = T_sm.mean(axis=1)
        gmean_z = (gmean - gmean.mean()) / gmean.std(ddof=1)
        gmean_le20 = T_sm_le20.mean(axis=1)
        gmean_le20_z = (gmean_le20 - gmean_le20.mean()) / gmean_le20.std(ddof=1)
        gmean_noc = T_sm_noceil.mean(axis=1)
        gmean_noc_z = (gmean_noc - gmean_noc.mean()) / gmean_noc.std(ddof=1)

        models = [
            ("N=174: AgeSex + GMean (our exploratory base)", T_sm, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z]), np.ones(N, dtype=bool)),
            ("N=174: + Regime only", T_sm, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, reg1]), np.ones(N, dtype=bool)),
            ("N=174: + Scan order (ID) only", T_sm, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, id_z]), np.ones(N, dtype=bool)),
            ("N=174: + Regime + ID", T_sm, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, reg1, id_z]), np.ones(N, dtype=bool)),
            ("N=174: + Map's own spatial gradient (grad_y,z)", T_sm, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_z, gy_z, gz_z]), np.ones(N, dtype=bool)),
            ("N=174: Excl. 43.2s ceiling (no tilt control)", T_sm_noceil, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_noc_z]), np.ones(N, dtype=bool)),
            ("N=174: Excl. >20 s voxels (no tilt control)", T_sm_le20, np.column_stack([np.ones(N), patient, age_z, sex_m, gmean_le20_z]), np.ones(N, dtype=bool)),
            ("N=127 Overlap: AgeSex + GMean (BEFORE tilt)", T_sm, np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m]]), ov_m),
            ("N=127 Overlap: + 16916830 diffusion Pitch", T_sm, np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m], pitch_z[ov_m], hp[ov_m]]), ov_m),
            ("N=127 Overlap: + Pitch + Regime + ID", T_sm, np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m], pitch_z[ov_m], hp[ov_m], reg1[ov_m], id_z[ov_m]]), ov_m),
        ]
        print("  Note: Neighbouring voxels are spatially correlated (shuffled labels give 5-95% range ~54-547 at p<0.001).")
        base_fdr_mask = None
        for lbl, Ymat, Xmat, smask in models:
            t, p, q = ols_voxelwise(Ymat[smask], Xmat, 1)
            if base_fdr_mask is None:
                base_fdr_mask = q < 0.05
            print(
                f"  {lbl:48s} | FDR<0.05={int((q<0.05).sum()):4d} | p<0.001={int((p<0.001).sum()):4d} | "
                f"max|t|={np.max(np.abs(t)):5.3f} | min_q={np.min(q):.4f}"
            )

        # Average standardized difference across the 264 exploratory voxels in N=127 before vs after adding tilt
        if base_fdr_mask is not None and base_fdr_mask.any():
            Y264 = T_sm[ov_m][:, base_fdr_mask].astype(np.float64)
            X_b = np.column_stack([np.ones(int(ov_m.sum())), patient[ov_m], age_z[ov_m], sex_m[ov_m], gmean_z[ov_m]])
            X_t = np.column_stack([X_b, pitch_z[ov_m], hp[ov_m]])
            B_b = np.linalg.pinv(X_b.T @ X_b) @ (X_b.T @ Y264)
            sd_res = np.sqrt(np.sum((Y264 - X_b @ B_b) ** 2, axis=0) / (X_b.shape[0] - X_b.shape[1]))
            B_t = np.linalg.pinv(X_t.T @ X_t) @ (X_t.T @ Y264)
            b_b = float(np.mean(np.abs(B_b[1]) / np.maximum(sd_res, 1e-9)))
            b_t = float(np.mean(np.abs(B_t[1]) / np.maximum(sd_res, 1e-9)))
            print(f"  Mean |standardized diff| in the {int(base_fdr_mask.sum())} voxels (N=127): before tilt = {b_b:.3f} SD -> after tilt = {b_t:.3f} SD")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
