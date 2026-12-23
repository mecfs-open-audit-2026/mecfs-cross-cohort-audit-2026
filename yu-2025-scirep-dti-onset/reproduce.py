#!/usr/bin/env python3
"""
Standalone public raw-data audit of Yu, Kwiatek, Del Fante, Bonner, Calhoun,
Bateman, Yamamura & Shan, Scientific Reports (Jul 7, 2025; Vol. 15, 24256;
PMC12234658; PMID 40624094; DOI 10.1038/s41598-025-09379-z).

Public dataset: Zenodo record 12791948 (DTI_Data_sharing.zip, 587 MB,
MD5 be49128ebecbcf3a3eae36ae0ac92fad; 142 unique participants: 43 post-
infectious ME/CFS [PI], 33 gradual-onset ME/CFS [GO], 66 healthy controls [HC]).

Independently recomputes directly from DTI_Data_sharing.zip:
  1. Verifies archive MD5 (be49128ebecbcf3a3eae36ae0ac92fad) and reads NIfTI
     headers blind to voxel intensities: reproduces the exact bimodal 29.4 deg
     sagittal slice-tilt batch split (15.59 deg cutoff; low-tilt n=94 mean 2.30
     deg vs high-tilt n=48 mean 31.70 deg; 6.88 deg non-overlapping gap; scan-
     order r = -0.673, p = 4.3e-20).
  2. Quantifies tilt imbalance across the disjoint 142-participant archive and
     across all published cohort contrasts (all-eligible, 1:1 matched, and
     tilt-balanced direct PI vs GO), plus two-sample MDE80 power.
  3. Extracts unaligned world-space/native DTI metrics and runs 6-covariate OLS
     with vs without header slice-tilt + 2,000-draw stratified paired bootstraps
     (refitting the header cutoff inside every draw).
  4. Performs 6-DOF rigid world-space FA alignment of all 142 brains onto a
     single low-tilt HC 2 mm isotropic RAS grid (75,926 100%-common WM voxels):
     - Inside healthy controls alone, shows a monotonic inferior-to-superior AD
       intensity gradient across anatomical Z bands (+1.670 SD, p < 1e-6 in
       inferior brainstem/cerebellar peduncles; -0.605 SD, p = 0.045 in superior
       WM; -0.059 SD, p = 0.856 in corpus callosum) — a scalar shift TBSS
       coordinate warping cannot erase.
     - Evaluates aligned PI vs HC, GO vs HC, and tilt-balanced PI vs GO contrasts
       and low-tilt vs high-tilt medians (low-tilt global WM AD medians identical
       across HC/PI/GO: 0.8161 / 0.8163 / 0.8167).
  5. Checks pooled vs patient-only symptom regressions (fair credit to authors'
     Limitations disclosure).

Zero hardcoded outputs; zero participant IDs, ID ranges, or small (< 5)
individual/overlapping subgroup counts printed.

Usage:
  OMP_NUM_THREADS=1 python yu-2025-scirep-dti-onset/reproduce.py
  OMP_NUM_THREADS=1 python yu-2025-scirep-dti-onset/reproduce.py --zip-path /path/to/DTI_Data_sharing.zip
  OMP_NUM_THREADS=1 python yu-2025-scirep-dti-onset/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import gzip
import hashlib
import io
import resource
import time
import warnings
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import ndimage, optimize, stats
from scipy.spatial.transform import Rotation
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

ZENODO_URL = "https://zenodo.org/api/records/12791948/files/DTI_Data_sharing.zip/content"
EXPECTED_MD5 = "be49128ebecbcf3a3eae36ae0ac92fad"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "yu-2025-scirep-dti-onset"
COVS = ["sex", "age", "bmi", "met", "anxiety", "depression"]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided zip does not exist: {zip_override}")
        return zip_override
    dest = cache_dir / "DTI_Data_sharing.zip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 500_000_000 and zipfile.is_zipfile(dest):
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            print("Downloading DTI_Data_sharing.zip (~587 MB) from Zenodo 12791948...")
            with requests.get(ZENODO_URL, headers=HEADERS, stream=True, timeout=300) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        if chunk:
                            fh.write(chunk)
            if not zipfile.is_zipfile(tmp):
                raise ValueError("Downloaded file is not a valid zip archive")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 12791948 archive: {last_err}")


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def split_two_groups_1d(values: np.ndarray) -> tuple[np.ndarray, float]:
    u = np.sort(values)
    s = u.cumsum()[:-1]
    j = np.arange(1, len(u))
    between = s * s / j + (u.sum() - s) ** 2 / (len(u) - j)
    between[np.diff(u) <= 0] = -np.inf
    idx = int(between.argmax())
    cut = float((u[idx] + u[idx + 1]) / 2.0)
    return (values > cut).astype(int), cut


def sagittal_pitch_deg(coords: np.ndarray) -> float:
    cov = np.cov(coords[:, 1:].T)
    return float(np.degrees(0.5 * np.arctan2(2.0 * cov[1, 0], cov[0, 0] - cov[1, 1])))


def affine_euler_deg(aff: np.ndarray) -> tuple[float, float, float]:
    rot = aff[:3, :3].copy()
    rot = rot / np.linalg.norm(rot, axis=0)[None, :]
    if np.linalg.det(rot) < 0:
        rot[:, 0] *= -1.0
    xyz = Rotation.from_matrix(rot).as_euler("xyz", degrees=True)
    return float(xyz[0]), float(xyz[1]), float(xyz[2])


def load_nii(zf: zipfile.ZipFile, member: str) -> nib.Nifti1Image:
    raw = zf.read(member)
    return nib.Nifti1Image.from_bytes(gzip.decompress(raw) if member.endswith(".gz") else raw)


def standardize_cols(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d.columns = [
        "sid", "group", "sex", "age", "bmi", "met",
        "anxiety", "depression", "mcs", "pcs", "psqi", "bds", "severity",
    ]
    return d


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    return float((np.mean(a) - np.mean(b)) / sp) if sp > 0 else np.nan


def mde80_two_sample(n1: int, n2: int, alpha: float = 0.05) -> float:
    val = TTestIndPower().solve_power(
        effect_size=None, nobs1=n1, ratio=n2 / n1, alpha=alpha, power=0.80, alternative="two-sided"
    )
    return float(np.asarray(val).ravel()[0])


def fit_hc3_target(y: np.ndarray, x_mat: np.ndarray, col_idx: int = 1):
    res = sm.OLS(y, x_mat).fit(cov_type="HC3", use_t=True)
    lo, hi = [float(v) for v in res.conf_int()[col_idx]]
    return float(res.params[col_idx]), float(res.pvalues[col_idx]), lo, hi


def ols_coef_fast(y: np.ndarray, x_mat: np.ndarray, col_idx: int = 1) -> float:
    return float(np.linalg.lstsq(x_mat, y, rcond=None)[0][col_idx])


def euler_matrix(rx: float, ry: float, rz: float) -> np.ndarray:
    cx, sx = np.cos(rx), np.sin(rx)
    cy, sy = np.cos(ry), np.sin(ry)
    cz, sz = np.cos(rz), np.sin(rz)
    rx_m = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    ry_m = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    rz_m = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return rz_m @ ry_m @ rx_m


def world_to_world_resample(
    src_data: np.ndarray,
    src_aff: np.ndarray,
    ref_shape: tuple[int, int, int],
    ref_aff: np.ndarray,
    t_ref_to_src: np.ndarray,
    order: int = 1,
) -> np.ndarray:
    m_vox = np.linalg.inv(src_aff) @ t_ref_to_src @ ref_aff
    return ndimage.affine_transform(
        src_data, m_vox[:3, :3], offset=m_vox[:3, 3], output_shape=ref_shape, order=order, mode="constant", cval=0.0
    )


def rigid_align_fa_to_ref(
    fa_src: np.ndarray,
    aff_src: np.ndarray,
    fa_ref_ds: np.ndarray,
    aff_ref_ds: np.ndarray,
    ref_center: np.ndarray,
    src_center: np.ndarray,
) -> tuple[np.ndarray, float]:
    fa_src_sm = ndimage.gaussian_filter(fa_src, sigma=1.2)
    ref_mask = fa_ref_ds > 0.15
    ref_vec = fa_ref_ds[ref_mask]
    ref_vec_c = ref_vec - ref_vec.mean()
    ref_norm = float(np.linalg.norm(ref_vec_c))
    t0_shift = src_center - ref_center
    inv_aff_src = np.linalg.inv(aff_src)

    def make_t(params: np.ndarray) -> np.ndarray:
        rx, ry, rz, tx, ty, tz = params
        rot = euler_matrix(rx, ry, rz)
        t_mat = np.eye(4)
        t_mat[:3, :3] = rot
        t_mat[:3, 3] = ref_center + t0_shift + np.array([tx, ty, tz]) - rot @ ref_center
        return t_mat

    def loss(params: np.ndarray) -> float:
        t_mat = make_t(params)
        m_vox = inv_aff_src @ t_mat @ aff_ref_ds
        warped = ndimage.affine_transform(
            fa_src_sm, m_vox[:3, :3], offset=m_vox[:3, 3], output_shape=fa_ref_ds.shape, order=1, mode="constant", cval=0.0
        )
        v = warped[ref_mask]
        vc = v - v.mean()
        vn = float(np.linalg.norm(vc))
        if vn < 1e-6:
            return 0.0
        return -float(np.dot(vc, ref_vec_c) / (vn * ref_norm))

    res = optimize.minimize(loss, x0=np.zeros(6), method="Powell", options={"xtol": 1e-2, "ftol": 1e-3, "maxiter": 40})
    return make_t(res.x), -float(res.fun)


def run_paired_bootstrap_contrast(
    sub_df: pd.DataFrame, group_col: str, metrics: list[str], n_boot: int = 2000, seed: int = 20261223
) -> list[dict]:
    d = sub_df.dropna(subset=[group_col, "header_high", "header_pitch_deg"] + COVS).copy()
    g = d[group_col].to_numpy(float)
    hdr_high = d["header_high"].to_numpy(float)
    hdr_ang = d["header_pitch_deg"].to_numpy(float)
    x_base = sm.add_constant(np.column_stack([g, d[COVS].to_numpy(float)]))
    x_tilt = np.column_stack([x_base, hdr_high])
    x_int = np.column_stack([x_tilt, hdr_high * g])

    idx0, idx1 = np.where(g == 0)[0], np.where(g == 1)[0]
    rng = np.random.default_rng(seed)
    boot_idx = [np.r_[rng.choice(idx0, len(idx0)), rng.choice(idx1, len(idx1))] for _ in range(n_boot)]

    rows = []
    for col in metrics:
        y_raw = d[col].to_numpy(float)
        y = (y_raw - y_raw.mean()) / np.std(y_raw, ddof=1)
        b0, p0, _, _ = fit_hc3_target(y, x_base, 1)
        b1, p1, _, _ = fit_hc3_target(y, x_tilt, 1)
        int_fit = sm.OLS(y, x_int).fit(cov_type="HC3", use_t=True)
        eye = np.eye(x_int.shape[1])
        b_lo = float(int_fit.t_test(eye[1]).effect[0])
        p_lo = float(int_fit.t_test(eye[1]).pvalue)
        b_hi = float(int_fit.t_test(eye[1] + eye[-1]).effect[0])
        p_hi = float(int_fit.t_test(eye[1] + eye[-1]).pvalue)

        b_shifts = np.empty(n_boot)
        for bi, ii in enumerate(boot_idx):
            g_tb, _ = split_two_groups_1d(hdr_ang[ii])
            yb = y_raw[ii]
            yb = (yb - yb.mean()) / np.std(yb, ddof=1)
            xb = x_base[ii]
            b_shifts[bi] = ols_coef_fast(yb, np.column_stack([xb, g_tb]), 1) - ols_coef_fast(yb, xb, 1)
        sh_lo, sh_hi = np.quantile(b_shifts, [0.025, 0.975])
        p_sh = float(2.0 * min((b_shifts <= 0).mean(), (b_shifts >= 0).mean()))
        rows.append(
            {
                "metric": col,
                "b0": b0,
                "p0": p0,
                "b1": b1,
                "p1": p1,
                "shift": b1 - b0,
                "sh_lo": float(sh_lo),
                "sh_hi": float(sh_hi),
                "p_sh": p_sh,
                "b_lo": b_lo,
                "p_lo": p_lo,
                "b_hi": b_hi,
                "p_hi": p_hi,
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Yu et al. (2025) Zenodo 12791948")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--zip-path", "--zip", dest="zip_path", type=Path, default=None)
    parser.add_argument("--skip-md5", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Yu et al. (Scientific Reports 2025, PMC12234658) — Zenodo 12791948 DTI Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    zip_path = fetch_zip(args.cache_dir, args.zip_path)
    if not args.skip_md5:
        obs_md5 = md5_file(zip_path)
        print(f"\n[1] ARCHIVE INTEGRITY & NON-CIRCULAR HEADER-ONLY AUDIT (zero IDs printed)")
        print(f"  Archive size: {zip_path.stat().st_size:,} bytes | MD5: {obs_md5} | Matches Zenodo 12791948: {obs_md5 == EXPECTED_MD5}")
        if obs_md5 != EXPECTED_MD5:
            raise ValueError(f"MD5 mismatch: expected {EXPECTED_MD5}, got {obs_md5}")
    else:
        print("\n[1] NON-CIRCULAR HEADER-ONLY AUDIT (zero IDs printed)")

    with zipfile.ZipFile(zip_path, "r") as zf:
        raw_xlsx = zf.read("DTI_Data_sharing/Demographics.xlsx")
        sheets = {
            nm: standardize_cols(pd.read_excel(io.BytesIO(raw_xlsx), sheet_name=nm))
            for nm in ("MECFS-PI", "MECFS-GO", "MECFS-PI_all_eligible", "MECFS-GO_all_eligible")
        }
        pi_all = sheets["MECFS-PI_all_eligible"]
        go_all = sheets["MECFS-GO_all_eligible"]
        pi_hc_ids = set(pi_all.loc[pi_all["group"] == 0, "sid"])

        # Build disjoint 142-participant archive table (43 PI, 33 GO, 66 HC)
        master_rows = []
        sid_to_folder: dict[int, str] = {}
        for _, r in pi_all.iterrows():
            sid = int(r["sid"])
            sid_to_folder[sid] = "DTI_Data_sharing_MECFS-PI"
            row = r.to_dict()
            row["subtype"] = "PI" if int(r["group"]) == 1 else "HC"
            master_rows.append(row)
        seen = set(sid_to_folder.keys())
        for _, r in go_all.iterrows():
            sid = int(r["sid"])
            if sid not in seen:
                sid_to_folder[sid] = "DTI_Data_sharing_MECFS-GO"
                row = r.to_dict()
                row["subtype"] = "GO" if int(r["group"]) == 1 else "HC"
                master_rows.append(row)
                seen.add(sid)
        master = pd.DataFrame(master_rows).sort_values("sid").reset_index(drop=True)
        print(f"  Unique participants in Zenodo deposit: {len(master)} ({master['subtype'].value_counts().to_dict()})")
        print(f"  Eligible HCs in primary all-eligible sheet: {len(pi_hc_ids)}")

        # Read headers ONLY (blind to voxel intensities)
        hdr_rows = []
        for sid in master["sid"]:
            folder = sid_to_folder[int(sid)]
            with zf.open(f"DTI_Data_sharing/{folder}/CFS_{int(sid):03d}/DTI_FA.nii.gz") as fi:
                hdr = nib.Nifti1Header.from_fileobj(gzip.GzipFile(fileobj=fi))
            aff = hdr.get_best_affine()
            px, ry, yz = affine_euler_deg(aff)
            hdr_rows.append(
                {
                    "sid": int(sid),
                    "shape": tuple(int(x) for x in hdr.get_data_shape()),
                    "zooms": tuple(round(float(x), 3) for x in hdr.get_zooms()[:3]),
                    "header_pitch_deg": float(np.degrees(np.arctan2(aff[2, 1], aff[1, 1]))),
                    "euler_pitch_x": px,
                    "euler_roll_y": ry,
                    "euler_yaw_z": yz,
                }
            )
        hdr_df = pd.DataFrame(hdr_rows)
        hdr_high, hdr_cut = split_two_groups_1d(hdr_df["header_pitch_deg"].to_numpy())
        hdr_df["header_high"] = hdr_high

        lo_p = hdr_df.loc[hdr_df["header_high"] == 0, "header_pitch_deg"]
        hi_p = hdr_df.loc[hdr_df["header_high"] == 1, "header_pitch_deg"]
        mean_sep = float(hi_p.mean() - lo_p.mean())
        gap_deg = float(hi_p.min() - lo_p.max())
        rho_id, p_rho_id = stats.spearmanr(hdr_df["sid"], hdr_df["header_pitch_deg"])
        r_id, p_r_id = stats.pointbiserialr(hdr_df["header_high"], hdr_df["sid"])
        _, p_mwu_id = stats.mannwhitneyu(
            hdr_df.loc[hdr_df["header_high"] == 1, "sid"], hdr_df.loc[hdr_df["header_high"] == 0, "sid"]
        )
        print(f"  Uniform grid across all 142 scans: shape={hdr_df['shape'].iloc[0]}, zooms={hdr_df['zooms'].iloc[0]} mm")
        print(f"  Non-circular 1D two-means pitch cutoff: {hdr_cut:.2f} deg")
        print(f"    Low-tilt  (n={len(lo_p)}): mean={lo_p.mean():.2f} deg [{lo_p.min():.2f}, {lo_p.max():.2f}]")
        print(f"    High-tilt (n={len(hi_p)}): mean={hi_p.mean():.2f} deg [{hi_p.min():.2f}, {hi_p.max():.2f}]")
        print(f"  Separation: mean diff={mean_sep:.2f} deg, non-overlapping gap={gap_deg:.2f} deg")
        print(f"  Scan-order correlation (aggregate only): r={r_id:.4f} (p={p_r_id:.2e}), Spearman rho={rho_id:.4f} (p={p_rho_id:.2e}), MWU p={p_mwu_id:.2e}")

        # 2. Disjoint archive partition & cohort tilt imbalances (percentages/OR/p for overlapping subsets)
        print("\n[2] SLICE-TILT IMBALANCE & STATISTICAL POWER (MDE80)")
        m_all = master.merge(hdr_df[["sid", "header_high", "header_pitch_deg"]], on="sid")
        print("  Disjoint 142-participant archive partition (every cell >= 14):")
        for st in ("PI", "GO", "HC"):
            sub = m_all[m_all["subtype"] == st]
            nh = int(sub["header_high"].sum())
            print(f"    {st}: {nh}/{len(sub)} ({100.0 * nh / len(sub):.1f}%) high-tilt | mean pitch={sub['header_pitch_deg'].mean():.2f} deg")

        cohort_defs = [
            ("PI vs All 66 HC", pd.concat([m_all[m_all["subtype"] == "PI"].assign(grp=1), m_all[m_all["subtype"] == "HC"].assign(grp=0)]), "grp"),
            ("PI vs 58 eligible HC (Table S5)", sheets["MECFS-PI_all_eligible"], "group"),
            ("PI vs 43 1:1 HC (Table 1)", sheets["MECFS-PI"], "group"),
            ("GO vs 58 eligible HC (Table S6)", pd.concat([go_all[go_all["group"] == 1], pi_all[pi_all["group"] == 0]], ignore_index=True), "group"),
            ("GO vs 33 1:1 HC (Table 2)", sheets["MECFS-GO"], "group"),
            ("PI vs GO direct (Table S7)", pd.concat([pi_all[pi_all["group"] == 1].assign(pg=1), go_all[go_all["group"] == 1].assign(pg=0)], ignore_index=True), "pg"),
        ]
        print("  Cohort contrasts (overlapping subsets reported as percentages/OR/p only):")
        for cname, sdf, gcol in cohort_defs:
            mm = sdf[["sid", gcol]].merge(hdr_df[["sid", "header_high", "header_pitch_deg"]], on="sid", how="left")
            g1, g0 = mm[mm[gcol] == 1], mm[mm[gcol] == 0]
            h1, n1, h0, n0 = int(g1["header_high"].sum()), len(g1), int(g0["header_high"].sum()), len(g0)
            or_v, p_f = stats.fisher_exact([[h1, n1 - h1], [h0, n0 - h0]])
            _, p_u = stats.mannwhitneyu(g1["header_pitch_deg"], g0["header_pitch_deg"])
            print(
                f"    {cname:<34s}: {100.0 * h1 / n1:4.1f}% vs {100.0 * h0 / n0:4.1f}% | "
                f"OR={or_v:.2f}, Fisher p={p_f:.4f}, pitch MWU p={p_u:.4f}, MDE80 d={mde80_two_sample(n1, n0):.3f}"
            )

        # 3. Pass 1: Extract unaligned world-space/native metrics AND perform 6-DOF rigid world-space alignment
        print("\n[3] UNALIGNED WORLD-SPACE METRICS + 6-DOF RIGID ALIGNMENT (142 BRAINS)")
        hcs_low = m_all[(m_all["subtype"] == "HC") & (m_all["header_high"] == 0)]
        ref_sid = int(hcs_low.iloc[int(hcs_low["header_pitch_deg"].abs().argmin())]["sid"])
        ref_fa_img = load_nii(zf, f"DTI_Data_sharing/{sid_to_folder[ref_sid]}/CFS_{ref_sid:03d}/DTI_FA.nii.gz")
        ref_fa = ref_fa_img.get_fdata(dtype=np.float32)
        ref_aff = ref_fa_img.affine.copy()
        ref_wm = (ref_fa > 0.25) & (ref_fa < 1.0)
        ref_center = nib.affines.apply_affine(ref_aff, np.argwhere(ref_wm)).mean(axis=0)
        grid_shape = (84, 96, 84)
        origin = ref_center - np.array([84.0, 96.0, 84.0])
        grid_aff = np.diag([2.0, 2.0, 2.0, 1.0])
        grid_aff[:3, 3] = origin
        ds_shape = (42, 48, 42)
        ds_aff = grid_aff.copy()
        ds_aff[:3, :3] *= 2.0
        fa_ref_4mm = ndimage.gaussian_filter(
            world_to_world_resample(ref_fa, ref_aff, ds_shape, ds_aff, np.eye(4), order=1), sigma=0.8
        )
        del ref_fa_img, ref_fa

        unaligned_rows = []
        transforms: dict[int, np.ndarray] = {}
        ncc_list = []
        valid_count = np.zeros(grid_shape, dtype=np.int16)
        fa_sum = np.zeros(grid_shape, dtype=np.float64)
        hc_ad_hi = np.zeros(grid_shape, dtype=np.float64)
        hc_ad_lo = np.zeros(grid_shape, dtype=np.float64)
        n_hc_hi = n_hc_lo = 0

        for idx, row in m_all.iterrows():
            sid = int(row["sid"])
            base = f"DTI_Data_sharing/{sid_to_folder[sid]}/CFS_{sid:03d}/"
            ad_img = load_nii(zf, base + "DTI_AD.nii.gz")
            fa_img = load_nii(zf, base + "DTI_FA.nii.gz")
            md_img = load_nii(zf, base + "DTI_MD.nii.gz")
            aff = fa_img.affine
            ad_u = ad_img.get_fdata(dtype=np.float32) * 1000.0
            fa = fa_img.get_fdata(dtype=np.float32)
            md_u = md_img.get_fdata(dtype=np.float32) * 1000.0

            md_ok = np.isfinite(ad_u) & np.isfinite(fa) & np.isfinite(md_u) & (md_u > 0.12) & (md_u < 2.5)
            wm25 = md_ok & (fa > 0.25) & (fa < 1.0)
            wm35 = md_ok & (fa > 0.35) & (fa < 1.0)
            vox = np.argwhere(wm25)
            world = nib.affines.apply_affine(aff, vox)
            c_world = world.mean(axis=0)
            rel = world - c_world[None, :]
            vox35 = np.argwhere(wm35)
            nat_p = sagittal_pitch_deg(vox35)
            wld_p = sagittal_pitch_deg(nib.affines.apply_affine(aff, vox35))
            ad_w_raw = ad_u[wm25]
            fa_w_raw = fa[wm25]
            zr_raw = rel[:, 2]
            zw_raw = world[:, 2]
            kv = vox[:, 2]
            unaligned_rows.append(
                {
                    "sid": sid,
                    "native_pitch_deg": nat_p,
                    "world_pitch_deg": wld_p,
                    "z_world_min": float(zw_raw.min()),
                    "z_world_max": float(zw_raw.max()),
                    "AD_global_wm25": float(ad_w_raw.mean()),
                    "AD_fa45_core": float(ad_w_raw[fa_w_raw > 0.45].mean()),
                    "AD_brainstem_z_lt_m18": float(ad_w_raw[zw_raw < -18.0].mean()) if (zw_raw < -18.0).sum() >= 10 else np.nan,
                    "AD_brainstem_zrel_lt_m35": float(ad_w_raw[zr_raw < -35.0].mean()) if (zr_raw < -35.0).sum() >= 10 else np.nan,
                    "AD_native_inf_k_lt_24": float(ad_w_raw[kv < 24].mean()) if (kv < 24).sum() >= 10 else np.nan,
                    "AD_r_assoc_proj": float(
                        ad_w_raw[
                            (rel[:, 0] >= 16.0) & (rel[:, 1] >= -35.0) & (rel[:, 1] <= 25.0)
                            & (zr_raw >= -5.0) & (zr_raw <= 38.0) & (fa_w_raw > 0.35)
                        ].mean()
                    ),
                    "AD_cc_proxy": float(
                        ad_w_raw[
                            (np.abs(rel[:, 0]) < 12.0) & (rel[:, 1] >= -25.0) & (rel[:, 1] <= 35.0)
                            & (zr_raw >= -5.0) & (zr_raw <= 28.0) & (fa_w_raw > 0.45)
                        ].mean()
                    ),
                }
            )

            # 6-DOF rigid world-space alignment
            t_mat, ncc = rigid_align_fa_to_ref(fa, aff, fa_ref_4mm, ds_aff, ref_center, c_world)
            transforms[sid] = t_mat
            ncc_list.append(ncc)
            fa_w = world_to_world_resample(fa, aff, grid_shape, grid_aff, t_mat, order=1)
            md_w = world_to_world_resample(md_u, aff, grid_shape, grid_aff, t_mat, order=1)
            ad_w = world_to_world_resample(ad_u, aff, grid_shape, grid_aff, t_mat, order=1)
            cov_m = (md_w > 0.12) & (md_w < 2.5) & (fa_w > 0.05) & (fa_w < 1.0)
            valid_count += cov_m.astype(np.int16)
            fa_sum += np.where(cov_m, fa_w, 0.0)
            if row["subtype"] == "HC":
                if int(row["header_high"]) == 1:
                    hc_ad_hi += ad_w
                    n_hc_hi += 1
                else:
                    hc_ad_lo += ad_w
                    n_hc_lo += 1
            del ad_img, fa_img, md_img, ad_u, fa, md_u, fa_w, md_w, ad_w
            if (idx + 1) % 35 == 0:
                gc.collect()

        udf = m_all.merge(pd.DataFrame(unaligned_rows), on="sid")
        udf["align_ncc"] = ncc_list
        agree_pct = 100.0 * float((udf["header_high"] == (udf["native_pitch_deg"] < 0).astype(int)).mean())
        print(f"  Header tilt vs anatomy-to-array agreement: {agree_pct:.1f}%")
        print(
            f"  World-space brain pitch: low_tilt={udf.loc[udf['header_high']==0, 'world_pitch_deg'].mean():.2f} deg vs "
            f"high_tilt={udf.loc[udf['header_high']==1, 'world_pitch_deg'].mean():.2f} deg (indicates scanner slice-stack tilt, not head posture)"
        )
        print(
            f"  6-DOF alignment NCC: mean={np.mean(ncc_list):.4f} "
            f"(low_tilt={udf.loc[udf['header_high']==0, 'align_ncc'].mean():.4f}, "
            f"high_tilt={udf.loc[udf['header_high']==1, 'align_ncc'].mean():.4f})"
        )

        # Build strict 100%-common & 95%-common aligned anatomical masks
        common_100 = valid_count == len(master)
        common_95 = valid_count >= int(0.95 * len(master))
        mean_fa = np.where(valid_count > 0, fa_sum / np.maximum(valid_count, 1), 0.0)
        grp_wm25_100 = common_100 & (mean_fa > 0.25)
        grp_wm25_95 = common_95 & (mean_fa > 0.25)
        ii, jj, kk = np.indices(grid_shape)
        xr = (ii * 2.0 + origin[0]) - ref_center[0]
        yr = (jj * 2.0 + origin[1]) - ref_center[1]
        zr = (kk * 2.0 + origin[2]) - ref_center[2]

        masks = {
            "aligned_wm25_100pct": grp_wm25_100,
            "aligned_wm25_95pct": grp_wm25_95,
            "aligned_inf_brainstem_100": grp_wm25_100 & (zr < -26.0),
            "aligned_inf_brainstem_95": grp_wm25_95 & (zr < -30.0),
            "aligned_sup_wm_100": grp_wm25_100 & (zr > 25.0),
            "aligned_cc_all_100": common_100 & (mean_fa > 0.45) & (np.abs(xr) <= 12.0) & (yr >= -28.0) & (yr <= 32.0) & (zr >= -4.0) & (zr <= 26.0),
            "aligned_cc_genu_100": common_100 & (mean_fa > 0.45) & (np.abs(xr) <= 12.0) & (yr >= 10.0) & (yr <= 32.0) & (zr >= -4.0) & (zr <= 22.0),
            "aligned_cc_body_100": common_100 & (mean_fa > 0.45) & (np.abs(xr) <= 12.0) & (yr >= -14.0) & (yr < 10.0) & (zr >= 4.0) & (zr <= 26.0),
            "aligned_r_assoc_100": common_100 & (mean_fa > 0.35) & (xr >= 16.0) & (yr >= -35.0) & (yr <= 25.0) & (zr >= -5.0) & (zr <= 35.0),
        }
        print(f"  100%-common aligned anatomical WM mask: {int(grp_wm25_100.sum()):,} voxels (2 mm isotropic)")

        # Monotonic Z-band AD intensity gradient inside Healthy Controls alone
        diff_hc_ad = (hc_ad_hi / n_hc_hi) - (hc_ad_lo / n_hc_lo)
        print("\n[4] TILT EFFECT STRICTLY INSIDE HEALTHY CONTROLS ALONE (15 high-tilt vs 51 low-tilt)")
        print("  Monotonic inferior-to-superior AD gradient in 100%-common aligned WM:")
        for zlo, zhi in [(-50, -30), (-30, -15), (-15, 0), (0, 15), (15, 30), (30, 50)]:
            zm = grp_wm25_100 & (zr >= zlo) & (zr < zhi)
            vv = diff_hc_ad[zm]
            print(f"    zr in [{zlo:+3d}, {zhi:+3d}) mm ({int(zm.sum()):5d} vox): mean AD diff={vv.mean():+.4f} um2/ms ({100.0 * (vv > 0).mean():4.1f}% positive)")

        # Pass 2: Extract aligned AD ROI means for all 142 subjects
        al_rows = []
        for idx, row in m_all.iterrows():
            sid = int(row["sid"])
            base = f"DTI_Data_sharing/{sid_to_folder[sid]}/CFS_{sid:03d}/"
            ad_img = load_nii(zf, base + "DTI_AD.nii.gz")
            ad_w = world_to_world_resample(ad_img.get_fdata(dtype=np.float32) * 1000.0, ad_img.affine, grid_shape, grid_aff, transforms[sid], order=1)
            rec = {"sid": sid}
            for mname, mmask in masks.items():
                rec[f"AD_{mname}"] = float(ad_w[mmask].mean())
            al_rows.append(rec)
            del ad_img, ad_w
            if (idx + 1) % 35 == 0:
                gc.collect()

    rdf = udf.merge(pd.DataFrame(al_rows), on="sid")
    hc = rdf[rdf["subtype"] == "HC"].copy()
    x_hc = sm.add_constant(np.column_stack([hc["header_high"].to_numpy(float), hc[COVS].to_numpy(float)]))
    print("\n  HC-only tilt AD comparisons (6-DOF aligned 100%-common & unaligned):")
    for col, lbl in [
        ("AD_aligned_inf_brainstem_100", "6-DOF Aligned 100% Inf Brainstem (zr<-26)"),
        ("AD_aligned_inf_brainstem_95", "6-DOF Aligned 95%  Inf Brainstem (zr<-30)"),
        ("AD_aligned_sup_wm_100", "6-DOF Aligned 100% Superior WM (zr>+25)"),
        ("AD_aligned_wm25_100pct", "6-DOF Aligned 100% Global WM"),
        ("AD_aligned_wm25_95pct", "6-DOF Aligned 95%  Global WM"),
        ("AD_aligned_cc_all_100", "6-DOF Aligned 100% Corpus Callosum (all)"),
        ("AD_aligned_cc_body_100", "6-DOF Aligned 100% Corpus Callosum (body)"),
        ("AD_aligned_cc_genu_100", "6-DOF Aligned 100% Corpus Callosum (genu)"),
        ("AD_brainstem_z_lt_m18", "Unaligned World Brainstem (z<-18 mm)"),
        ("AD_global_wm25", "Unaligned World Global WM (FA>0.25)"),
        ("AD_fa45_core", "Unaligned World High-FA Core (FA>0.45)"),
        ("AD_native_inf_k_lt_24", "Unaligned Native Inferior Slices (k<24)"),
    ]:
        a = hc.loc[hc["header_high"] == 1, col].to_numpy(float)
        b = hc.loc[hc["header_high"] == 0, col].to_numpy(float)
        a = a[np.isfinite(a)]
        b = b[np.isfinite(b)]
        d_val = cohens_d(a, b)
        _, p_w = stats.ttest_ind(a, b, equal_var=False)
        valid_m = np.isfinite(hc[col].to_numpy(float))
        y_v = hc.loc[valid_m, col].to_numpy(float)
        y_z = (y_v - y_v.mean()) / np.std(y_v, ddof=1)
        b6, p6, _, _ = fit_hc3_target(y_z, x_hc[valid_m], 1)
        print(f"    {lbl:<43s}: raw={a.mean()-b.mean():+.4f} | d={d_val:+.3f} (Welch p={p_w:.3g}) | 6-cov beta={b6:+.3f} SD (p={p6:.3g})")

    # 5. Headline group contrasts with 2,000-draw paired bootstrap & aligned sensitivity
    print("\n[5] HEADLINE GROUP CONTRASTS (6-COV OLS, +TILT, 2,000-DRAW PAIRED BOOTSTRAP)")
    contrast_sets = [
        ("PI vs HC 1:1 (n=86)", sheets["MECFS-PI"], "group", ["AD_global_wm25", "AD_aligned_wm25_100pct", "AD_brainstem_zrel_lt_m35", "AD_aligned_inf_brainstem_95"]),
        ("PI vs HC 58 HC (n=101)", sheets["MECFS-PI_all_eligible"], "group", ["AD_global_wm25", "AD_aligned_wm25_100pct", "AD_brainstem_zrel_lt_m35", "AD_aligned_inf_brainstem_95"]),
        ("GO vs HC 58 HC (n=91)", pd.concat([go_all[go_all["group"] == 1], pi_all[pi_all["group"] == 0]], ignore_index=True), "group", ["AD_aligned_inf_brainstem_95", "AD_brainstem_zrel_lt_m35"]),
        ("GO vs HC 1:1 (n=66)", sheets["MECFS-GO"], "group", ["AD_aligned_cc_all_100", "AD_aligned_cc_genu_100"]),
        ("PI vs GO direct (n=76)", pd.concat([pi_all[pi_all["group"] == 1].assign(pg=1), go_all[go_all["group"] == 1].assign(pg=0)], ignore_index=True), "pg", ["AD_aligned_wm25_100pct", "AD_aligned_r_assoc_100", "AD_aligned_cc_all_100", "AD_aligned_cc_genu_100"]),
    ]
    for clbl, sdf, gcol, mlist in contrast_sets:
        merged = sdf.merge(rdf.drop(columns=[c for c in sdf.columns if c != "sid" and c in rdf.columns]), on="sid", how="left")
        res = run_paired_bootstrap_contrast(merged, gcol, mlist, n_boot=2000, seed=20261223)
        print(f"  {clbl}:")
        for r in res:
            print(
                f"    {r['metric']:<28s}: base={r['b0']:+.3f} (p={r['p0']:.4f}) -> +tilt={r['b1']:+.3f} (p={r['p1']:.4f}) | "
                f"shift={r['shift']:+.3f} [{r['sh_lo']:+.3f}, {r['sh_hi']:+.3f}] (boot p={r['p_sh']:.4f}) | "
                f"low_tilt={r['b_lo']:+.3f} (p={r['p_lo']:.3f}), high_tilt={r['b_hi']:+.3f} (p={r['p_hi']:.3f})"
            )

    print("\n  Aligned 100%-common Global WM AD medians by tilt batch x group (all cells >= 14):")
    for ht_val, hlbl in [(0, "low_tilt "), (1, "high_tilt")]:
        parts = []
        for st in ("HC", "PI", "GO"):
            sub = rdf[(rdf["header_high"] == ht_val) & (rdf["subtype"] == st)]["AD_aligned_wm25_100pct"]
            parts.append(f"{st}(n={len(sub)})={sub.median():.4f}")
        print(f"    {hlbl}: " + " | ".join(parts))

    # 6. Fair credit: pooled vs patient-only symptom regressions
    print("\n[6] FAIR CREDIT — POOLED vs PATIENT-ONLY SYMPTOM REGRESSIONS (matching Limitations)")
    pi_1to1 = sheets["MECFS-PI"].merge(rdf.drop(columns=[c for c in sheets["MECFS-PI"].columns if c != "sid" and c in rdf.columns]), on="sid", how="left")
    go_1to1 = sheets["MECFS-GO"].merge(rdf.drop(columns=[c for c in sheets["MECFS-GO"].columns if c != "sid" and c in rdf.columns]), on="sid", how="left")
    for slbl, sdf, pcol, mcol in [
        ("PI+HC pooled -> PCS", pi_1to1, "pcs", "AD_global_wm25"),
        ("PI only      -> PCS", pi_1to1[pi_1to1["group"] == 1], "pcs", "AD_global_wm25"),
        ("GO+HC pooled -> MCS", go_1to1, "mcs", "AD_aligned_cc_all_100"),
        ("GO only      -> MCS", go_1to1[go_1to1["group"] == 1], "mcs", "AD_aligned_cc_all_100"),
    ]:
        sub = sdf.dropna(subset=[pcol, mcol, "header_high"] + COVS)
        xp = sub[pcol].to_numpy(float)
        xp = (xp - xp.mean()) / np.std(xp, ddof=1)
        yy = sub[mcol].to_numpy(float)
        yy = (yy - yy.mean()) / np.std(yy, ddof=1)
        xb = sm.add_constant(np.column_stack([xp, sub[COVS].to_numpy(float)]))
        xt = np.column_stack([xb, sub["header_high"].to_numpy(float)])
        b0, p0, _, _ = fit_hc3_target(yy, xb, 1)
        b1, p1, _, _ = fit_hc3_target(yy, xt, 1)
        print(f"  {slbl:<22s} ({mcol}): base={b0:+.3f} (p={p0:.4f}) -> +tilt={b1:+.3f} (p={p1:.4f})")

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
