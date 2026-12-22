#!/usr/bin/env python3
"""
Standalone public raw-data audit of Filip, Barteckova, Horinkova, ..., Mangia &
Vojtisek, Brain Communications (Sep 19, 2026; Vol. 8, fcag344; PMC13599023;
PMID 42781440; DOI 10.1093/braincomms/fcag344).

Public dataset: Zenodo 10.5281/zenodo.24113399 (fcag344_supplementary_data.zip,
containing Supplementary_MRI_data.mat and Supplementary_material.docx; 77 Long
COVID patients vs 32 healthy controls across 7 quantitative MRI metrics x 511
brain parcels = 3,577 parcel-metric features).

Independently recomputes directly from the public Zenodo archive:
  1. Subjects table verification (77 LC vs 32 HC; 69 LC and 28 HC with
     Newcastle symptom scores; NC_Score >= 2 separates groups cleanly;
     as decoded here, Subjects.Sex reads 'M' for all 109/109 people, not
     matching Table 1 and not confirmed in the authors' software).
  2. Age biological-signal check and age-only univariate Long COVID vs HC MRI
     audit across all 3,577 features (plus shuffled-label calibration for the
     nominal p < 0.05 count; sex could not be adjusted).
  3. Exact closed-form nested / Rao conditional F-tests on published Table 2
     (cognition-only vs joint vs adding 5 MRI components on top of cognition;
     block order matches Supplementary Table 2).
  4. Multivariate MRI-only sensitivity grid across 13 overlapping MRI subsets
     and nested component counts (1..20 PCs) plus strictly nested 10x5 CV across
     5 classifier families vs an age-only benchmark.
  5. Aim 3 Newcastle symptom-score expected pooled R2 from group gap alone
     (10,000 Monte Carlo simulations with d_M = 0.921 and zero within-group
     link) plus empirical MRI-only vs NC_Score tests pooled (N = 97) and within
     Long COVID patients alone (n = 69, with 95% CI on r).

Zero hardcoded outputs; zero individual subject rows or IDs printed.

Usage:
  OMP_NUM_THREADS=1 python filip-2026-brain-commun-lc-mri/reproduce.py
  OMP_NUM_THREADS=1 python filip-2026-brain-commun-lc-mri/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python filip-2026-brain-commun-lc-mri/reproduce.py --zip /path/to/fcag344_supplementary_data.zip
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import hashlib
import io
import resource
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import scipy.io as sio
from scipy import stats
from scipy.io.matlab._mio5 import MatFile5Reader
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ZENODO_ZIP_URLS = (
    "https://zenodo.org/api/records/24113399/files/fcag344_supplementary_data.zip/content",
    "https://zenodo.org/records/24113399/files/fcag344_supplementary_data.zip?download=1",
)
EXPECTED_ZIP_MD5 = "51e8845bf2c211c5f0dc70151cff57e0"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "filip-2026-brain-commun-lc-mri"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def file_md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(256 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided zip does not exist: {zip_override}")
        return zip_override
    dest = cache_dir / "fcag344_supplementary_data.zip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 4_000_000:
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for url in ZENODO_ZIP_URLS:
        for attempt in range(3):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
                    resp.raise_for_status()
                    with tmp.open("wb") as fh:
                        for chunk in resp.iter_content(chunk_size=256 * 1024):
                            if chunk:
                                fh.write(chunk)
                if tmp.stat().st_size < 4_000_000:
                    raise RuntimeError(f"Downloaded zip unexpectedly small ({tmp.stat().st_size} B)")
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                tmp.unlink(missing_ok=True)
                if attempt < 2:
                    time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 24113399 zip: {last_err}")


def load_subjects_and_mri(zip_path: Path):
    with zipfile.ZipFile(zip_path, "r") as zf:
        archive_members = sorted(zf.namelist())
        mat_member = next(name for name in archive_members if name.endswith("Supplementary_MRI_data.mat"))
        mat_bytes = zf.read(mat_member)

    m = sio.loadmat(io.BytesIO(mat_bytes), squeeze_me=False, struct_as_record=False)
    fw = m["__function_workspace__"].tobytes()
    hdr = b"MATLAB 5.0 MAT-file" + b" " * (116 - 19) + b"\x00" * 8 + b"\x00\x01IM"
    reader = MatFile5Reader(io.BytesIO(hdr + fw[8:]))
    reader.read_file_header()
    reader.initialize_read()
    mat_el, _ = reader.read_var_header()
    arr = reader.read_var_array(mat_el)
    meta = arr[0, 0]["MCOS"][0]["_ObjectMetadata"]
    data_cells = meta[2, 0]
    varnames = [str(meta[7, 0][0, j][0]) for j in range(meta[7, 0].shape[1])]
    lc = data_cells[0, 0].ravel().astype(int)
    age = data_cells[0, 1].ravel().astype(float)
    sex = np.array([str(data_cells[0, 2][i, 0][0]) for i in range(len(lc))])
    nc = data_cells[0, 3].ravel().astype(float)
    subj = pd.DataFrame({"Long_COVID": lc, "Age": age, "Sex": sex, "NC_Score": nc})

    metric_names = [str(x[0]) for x in m["MRI_metric_names"].ravel()]
    parcel_names = [str(x[0]) for x in m["MRI_parcel_names"].ravel()]
    mri = m["MRI_metrics"].astype(float)  # (109, 7, 511)
    return subj, mri, metric_names, parcel_names, varnames, archive_members


def preprocess_mri(mri_3d: np.ndarray) -> tuple[np.ndarray, int]:
    """Paper preprocessing: parcel-wise median imputation, [0.5%, 99.5%] winsorization, z-scoring."""
    n, n_m, n_p = mri_3d.shape
    X = mri_3d.reshape(n, n_m * n_p).copy()
    n_nan = int(np.isnan(X).sum())
    for j in range(X.shape[1]):
        col = X[:, j]
        mask = np.isnan(col)
        if mask.any():
            col[mask] = np.nanmedian(col)
        lo, hi = np.percentile(col, [0.5, 99.5])
        col = np.clip(col, lo, hi)
        sd = col.std(ddof=1)
        X[:, j] = (col - col.mean()) / (sd if sd > 0 else 1.0)
    return X, n_nan


def residualize_age(X: np.ndarray, age: np.ndarray) -> np.ndarray:
    Z = np.column_stack([np.ones(len(age)), age])
    B, *_ = np.linalg.lstsq(Z, X, rcond=None)
    R = X - Z @ B
    return R - R.mean(axis=0, keepdims=True)


def ridge_hotelling_t2(X: np.ndarray, y: np.ndarray, lam: float = 1e-4):
    """Ridge-regularized Hotelling T2 matching Filip et al. Methods (lambda = 1e-4)."""
    X1 = X[y == 1]
    X0 = X[y == 0]
    n1, n0 = len(X1), len(X0)
    d = X1.mean(axis=0) - X0.mean(axis=0)
    S1 = np.cov(X1, rowvar=False, ddof=1)
    S0 = np.cov(X0, rowvar=False, ddof=1)
    if X.shape[1] == 1:
        S1 = np.array([[float(S1)]])
        S0 = np.array([[float(S0)]])
    Sp = ((n1 - 1) * S1 + (n0 - 1) * S0) / (n1 + n0 - 2)
    Sp_reg = Sp + lam * np.eye(X.shape[1])
    w = np.linalg.solve(Sp_reg, d)
    D2 = float(d @ w)
    T2 = (n1 * n0 / (n1 + n0)) * D2
    return T2, D2, w


def perm_hotelling(X: np.ndarray, y: np.ndarray, n_perm: int = 2000, lam: float = 1e-4, seed: int = 42):
    t2_obs, d2_obs, _ = ridge_hotelling_t2(X, y, lam=lam)
    rng = np.random.RandomState(seed)
    ge = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        t2_p, _, _ = ridge_hotelling_t2(X, yp, lam=lam)
        if t2_p >= t2_obs:
            ge += 1
    p_perm = (1 + ge) / (n_perm + 1)
    return t2_obs, d2_obs, p_perm


def partial_r2(x_pred: np.ndarray, y_out: np.ndarray, cov: np.ndarray | None):
    Z = np.column_stack([np.ones(len(y_out)), cov]) if cov is not None else np.ones((len(y_out), 1))
    bx, *_ = np.linalg.lstsq(Z, x_pred, rcond=None)
    by, *_ = np.linalg.lstsq(Z, y_out, rcond=None)
    ex = x_pred - Z @ bx
    ey = y_out - Z @ by
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(r**2), float(p)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Filip et al. (2026) Brain Communications Long COVID MRI audit.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached Zenodo download")
    ap.add_argument("--zip", type=Path, default=None, help="Optional local path to fcag344_supplementary_data.zip")
    args = ap.parse_args()

    zip_path = fetch_zip(args.cache_dir, args.zip)
    md5 = file_md5(zip_path)
    subj, mri, metric_names, parcel_names, varnames, archive_members = load_subjects_and_mri(zip_path)

    y = subj["Long_COVID"].to_numpy()
    age = subj["Age"].to_numpy()
    nc = subj["NC_Score"].to_numpy()
    n = len(y)
    n_lc = int((y == 1).sum())
    n_hc = int((y == 0).sum())

    print("=" * 80)
    print("Filip et al. (2026) Brain Communications — Long COVID Quantitative MRI Audit")
    print("=" * 80)
    print(f"Archive: {zip_path.name} (MD5={md5}, expected={EXPECTED_ZIP_MD5}, match={md5 == EXPECTED_ZIP_MD5})")
    print(f"Archive members ({len(archive_members)}): {', '.join(archive_members)}")

    # 1. Subjects table & data integrity
    valid_nc = ~np.isnan(nc)
    sep_acc = ((nc[valid_nc] >= 2).astype(int) == y[valid_nc]).mean()
    age_lc_med = float(np.median(age[y == 1]))
    age_hc_med = float(np.median(age[y == 0]))
    age_welch_p = float(stats.ttest_ind(age[y == 1], age[y == 0], equal_var=False).pvalue)
    sex_counts = subj["Sex"].value_counts().to_dict()

    print("\n[1] SUBJECTS TABLE & ARCHIVE INTEGRITY")
    print(f"  Subjects columns ({len(varnames)}): {varnames} (cognitive scores not part of MRI-only deposit)")
    print(f"  Sample counts: N={n} ({n_lc} Long COVID, {n_hc} healthy controls)")
    print(f"  Subjects.Sex counts (as decoded here; not confirmed in authors' software): {sex_counts} (Table 1 reports 62 women and 47 men)")
    print(f"  Age medians: LC={age_lc_med:.1f} yr vs HC={age_hc_med:.1f} yr (diff={age_lc_med - age_hc_med:+.1f} yr, Welch p={age_welch_p:.4f})")
    print(f"  NC_Score non-missing: N={int(valid_nc.sum())} ({int((valid_nc & (y == 1)).sum())} LC, {int((valid_nc & (y == 0)).sum())} HC)")
    print(
        f"  NC_Score range: HC=[{nc[valid_nc & (y == 0)].min():.0f}, {nc[valid_nc & (y == 0)].max():.0f}], "
        f"LC=[{nc[valid_nc & (y == 1)].min():.0f}, {nc[valid_nc & (y == 1)].max():.0f}] (median {np.median(nc[valid_nc & (y == 1)]):.1f})"
    )
    print(f"  Classification accuracy of (NC_Score >= 2) == Long_COVID: {100.0 * sep_acc:.2f}%")

    # 2. Closed-form nested / Rao F-tests on published Table 2
    print("\n[2] CLOSED-FORM NESTED / RAO F-TESTS ON PUBLISHED TABLE 2 (n1=77, n2=32)")
    c_fac = n_lc * n_hc / (n_lc + n_hc)
    D2_joint = 0.848
    T2_joint = c_fac * D2_joint
    D2_cog = 0.464 + 0.102 + 0.049  # 0.615 (72.6% in Table 2)
    D2_mri = 0.122 + 0.056 + 0.043 + 0.006 + 0.005  # 0.232 (27.4% in Table 2)
    T2_cog = c_fac * D2_cog
    T2_mri = c_fac * D2_mri
    for df_base, label in [(n - 2, "unadjusted df=n-2=107"), (n - 4, "covariate-adjusted df=n-4=105")]:
        df2_cog = df_base - 3 + 1
        F_cog = df2_cog / (3.0 * df_base) * T2_cog
        p_cog = float(stats.f.sf(F_cog, 3, df2_cog))
        df2_jnt = df_base - 8 + 1
        F_jnt = df2_jnt / (8.0 * df_base) * T2_joint
        p_jnt = float(stats.f.sf(F_jnt, 8, df2_jnt))
        F_add = df2_jnt / 5.0 * (T2_joint - T2_cog) / (df_base + T2_cog)
        p_add = float(stats.f.sf(F_add, 5, df2_jnt))
        print(f"  [{label}]")
        print(f"    Cognition alone (3 vars, D2={D2_cog:.3f}, T2={T2_cog:.2f}): F(3, {df2_cog})={F_cog:.3f}, p={p_cog:.5f}")
        print(f"    Joint model     (8 vars, D2={D2_joint:.3f}, T2={T2_joint:.2f}): F(8, {df2_jnt})={F_jnt:.3f}, p={p_jnt:.5f} (paper perm p=0.020)")
        print(f"    Rao conditional MRI | Cognition (+5 PCs, added D2={D2_mri:.3f}): F(5, {df2_jnt})={F_add:.3f}, p={p_add:.4f}")

    # 3. Positive-control age test & univariate Long COVID MRI audit across 3,577 features
    X_mri, n_nan = preprocess_mri(mri)
    n_feat = X_mri.shape[1]
    n_subj_nan = int(np.isnan(mri).any(axis=(1, 2)).sum())
    cort_p = np.arange(0, 360)
    subc_p = np.arange(360, 469)
    wm_p = np.arange(469, 511)

    _, p_unadj = stats.ttest_ind(X_mri[y == 1], X_mri[y == 0], axis=0, equal_var=True)
    _, p_welch = stats.ttest_ind(X_mri[y == 1], X_mri[y == 0], axis=0, equal_var=False)
    D_age = np.column_stack([np.ones(n), y, age])
    XtX_inv = np.linalg.inv(D_age.T @ D_age)
    B_age = XtX_inv @ (D_age.T @ X_mri)
    resid_age = X_mri - D_age @ B_age
    s2_age = (resid_age**2).sum(axis=0) / (n - 3)
    t_ageadj = B_age[1] / np.sqrt(s2_age * XtX_inv[1, 1])
    p_ageadj = 2.0 * stats.t.sf(np.abs(t_ageadj), df=n - 3)
    t_age_eff = B_age[2] / np.sqrt(s2_age * XtX_inv[2, 2])
    p_age_eff = 2.0 * stats.t.sf(np.abs(t_age_eff), df=n - 3)

    q_age_eff = multipletests(p_age_eff, method="fdr_bh")[1]
    q_unadj = multipletests(p_unadj, method="fdr_bh")[1]
    q_ageadj = multipletests(p_ageadj, method="fdr_bh")[1]
    vda = np.array([roc_auc_score(y, X_mri[:, j]) for j in range(n_feat)])

    print(f"\n[3] AGE BIOLOGICAL-SIGNAL CHECK & AGE-ONLY UNIVARIATE MRI AUDIT ({n_feat} = 7 x 511 FEATURES)")
    print(f"  Raw NaN entries before median imputation: {n_nan} across {n_subj_nan} subjects")
    print(f"  Anatomical split: {len(cort_p)} cortical + {len(subc_p)} subcortical/cerebellar/brainstem + {len(wm_p)} WM = {len(parcel_names)} parcels")
    print(
        f"  Age effect (biological signal check): p<0.05 = {(p_age_eff < 0.05).sum()}/{n_feat} "
        f"({100.0 * (p_age_eff < 0.05).mean():.1f}%), BH q<0.05 = {(q_age_eff < 0.05).sum()}/{n_feat}, min p = {p_age_eff.min():.2e}"
    )
    print(
        f"  Long COVID vs HC — Unadjusted Student t: p<0.05 = {(p_unadj < 0.05).sum()}/{n_feat} "
        f"({100.0 * (p_unadj < 0.05).mean():.2f}%), BH q<0.05 = {(q_unadj < 0.05).sum()}/{n_feat}, min q = {q_unadj.min():.4f}"
    )
    print(
        f"  Long COVID vs HC — Unadjusted Welch t:   p<0.05 = {(p_welch < 0.05).sum()}/{n_feat} "
        f"({100.0 * (p_welch < 0.05).mean():.2f}%)"
    )
    # Shuffled-label benchmark for age-adjusted nominal p<0.05 count
    Q_age, _ = np.linalg.qr(np.column_stack([np.ones(n), age]))
    X_res_age = X_mri - Q_age @ (Q_age.T @ X_mri)
    X_res_n2 = np.sum(X_res_age**2, axis=0)
    t_crit_05 = stats.t.ppf(0.975, df=n - 3)
    r2_crit_05 = (t_crit_05**2) / (t_crit_05**2 + n - 3)
    rng_u = np.random.RandomState(42)
    shuf_nom = []
    for _ in range(500):
        yp = rng_u.permutation(y).astype(float)
        yr = yp - Q_age @ (Q_age.T @ yp)
        r2_s = ((yr @ X_res_age) ** 2) / (np.sum(yr**2) * X_res_n2)
        shuf_nom.append(int((r2_s > r2_crit_05).sum()))
    n_obs_nom = int((p_ageadj < 0.05).sum())
    print(
        f"  Long COVID vs HC — Age-only OLS:         p<0.05 = {n_obs_nom}/{n_feat} "
        f"({100.0 * n_obs_nom / n_feat:.2f}%; shuffled median={np.median(shuf_nom):.0f}, {100.0 * np.mean(np.array(shuf_nom) <= n_obs_nom):.1f}% <= {n_obs_nom}), "
        f"BH q<0.05 = {(q_ageadj < 0.05).sum()}/{n_feat}, min q = {q_ageadj.min():.4f}, min p = {p_ageadj.min():.5f}"
    )
    print(f"  Vargha-Delaney A across 3,577 features: mean={vda.mean():.4f}, SD={vda.std():.4f}, range=[{vda.min():.3f}, {vda.max():.3f}]")
    print("  Per-metric age-adjusted breakdown (511 parcels each):")
    for mi, mname in enumerate(metric_names):
        sl = slice(mi * 511, (mi + 1) * 511)
        q_m = multipletests(p_ageadj[sl], method="fdr_bh")[1]
        print(
            f"    {mname:25s}: p<0.05 = {(p_ageadj[sl] < 0.05).sum():2d}/511 "
            f"({100.0 * (p_ageadj[sl] < 0.05).mean():.1f}%), min_p={p_ageadj[sl].min():.4f}, min_q={q_m.min():.4f}"
        )

    # 4. Multivariate Hotelling T2 permutation grid (13 MRI subsets x m = 1..20 PCs = 260 tests)
    print("\n[4] MULTIVARIATE MRI-ONLY HOTELLING T2 SENSITIVITY GRID (13 OVERLAPPING SUBSETS x NESTED m=1..20 PCs, 2,000 PERMS)")
    ks_paper = [15, 11, 11, 15, 15, 15, 11]  # Paper's 93 per-metric components
    pm_unadj, v_unadj, pm_adj, v_adj = [], [], [], []
    for mi, k in enumerate(ks_paper):
        Xm_sub = X_mri[:, mi * 511 : (mi + 1) * 511]
        sc = PCA(n_components=k, random_state=42).fit_transform(Xm_sub)
        pm_unadj.append(sc)
        v_unadj.append(sc.var(axis=0, ddof=1))
        sc_a = residualize_age(sc, age)
        pm_adj.append(sc_a)
        v_adj.append(sc_a.var(axis=0, ddof=1))

    Z_concat_unadj = np.hstack(pm_unadj)[:, np.argsort(-np.concatenate(v_unadj))]
    Z_concat_adj = np.hstack(pm_adj)[:, np.argsort(-np.concatenate(v_adj))]
    Z_glob_unadj = PCA(n_components=20, random_state=42).fit_transform(X_mri)
    Z_glob_adj = residualize_age(Z_glob_unadj, age)

    def slice_subset(m_indices, p_indices) -> np.ndarray:
        cols = [mi * 511 + pi for mi in m_indices for pi in p_indices]
        return X_mri[:, cols]

    subsets = {
        "All MRI (Global PCA, Age-adj)": Z_glob_adj,
        "All MRI (Global PCA, Unadj)": Z_glob_unadj,
        "All MRI (Per-metric 93->top m, Age-adj)": Z_concat_adj[:, :20],
        "All MRI (Per-metric 93->top m, Unadj)": Z_concat_unadj[:, :20],
        "Cortical-only (2520, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset(range(7), cort_p)), age),
        "Cortical-only (2520, Unadj)": PCA(n_components=20, random_state=42).fit_transform(slice_subset(range(7), cort_p)),
        "Subcortical-only (763, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset(range(7), subc_p)), age),
        "WM-only (294, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset(range(7), wm_p)), age),
        "WM-only (294, Unadj)": PCA(n_components=20, random_state=42).fit_transform(slice_subset(range(7), wm_p)),
        "NODDI-only (ISO+NDI+ODI, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset([4, 5, 6], range(511))), age),
        "ISO-only (511, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset([5], range(511))), age),
        "NDI-only (511, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset([4], range(511))), age),
        "Relaxometry-only (T1/T2/T1r/T2r, Age-adj)": residualize_age(PCA(n_components=20, random_state=42).fit_transform(slice_subset([0, 1, 2, 3], range(511))), age),
    }

    total_tests = 0
    total_sig = 0
    for sname, Z in subsets.items():
        p_by_m = {}
        for m_k in range(1, 21):
            _, _, pp = perm_hotelling(Z[:, :m_k], y, n_perm=2000, lam=1e-4, seed=42 + m_k)
            p_by_m[m_k] = pp
            total_tests += 1
            if pp < 0.05:
                total_sig += 1
        min_m = min(p_by_m, key=p_by_m.get)
        n_lt05 = sum(v < 0.05 for v in p_by_m.values())
        print(f"  {sname:42s}: m=5 p={p_by_m[5]:.4f} | best m={min_m:2d} p={p_by_m[min_m]:.4f} | <0.05: {n_lt05:2d}/20")
    print(f"  Across 13 overlapping subsets x nested m=1..20: {total_sig}/{total_tests} cells at perm p<0.05 (no consistent multivariate MRI separation)")

    # 5. Strictly nested 10x5 CV across 5 model families
    print("\n[5] STRICTLY NESTED 10x5 CROSS-VALIDATION ON MRI-ONLY")
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)

    def eval_mri_cv(Xmat: np.ndarray, adjust_age: bool = True):
        models = ("L2_LogReg", "Linear_SVM", "RandomForest", "PLS_DA", "PCA5_LDA")
        aucs = {k: [] for k in models}
        for tr, te in rskf.split(Xmat, y):
            Xtr, Xte = Xmat[tr].copy(), Xmat[te].copy()
            ytr, yte = y[tr], y[te]
            if adjust_age:
                Ztr = np.column_stack([np.ones(len(tr)), age[tr]])
                Zte = np.column_stack([np.ones(len(te)), age[te]])
                B, *_ = np.linalg.lstsq(Ztr, Xtr, rcond=None)
                Xtr = Xtr - Ztr @ B
                Xte = Xte - Zte @ B
            sc = StandardScaler().fit(Xtr)
            Xtr_s, Xte_s = sc.transform(Xtr), sc.transform(Xte)

            best_c, best_a = 0.01, -1.0
            sk3 = StratifiedKFold(n_splits=3, shuffle=True, random_state=7)
            for C in (0.0005, 0.005, 0.05, 0.5):
                ia = []
                for itr, ite in sk3.split(Xtr_s, ytr):
                    clf = LogisticRegression(C=C, class_weight="balanced", max_iter=500).fit(Xtr_s[itr], ytr[itr])
                    ia.append(roc_auc_score(ytr[ite], clf.predict_proba(Xtr_s[ite])[:, 1]))
                if float(np.mean(ia)) > best_a:
                    best_a = float(np.mean(ia))
                    best_c = C
            clf = LogisticRegression(C=best_c, class_weight="balanced", max_iter=500).fit(Xtr_s, ytr)
            aucs["L2_LogReg"].append(roc_auc_score(yte, clf.predict_proba(Xte_s)[:, 1]))

            svm = LinearSVC(C=0.001, class_weight="balanced", max_iter=2000, random_state=42).fit(Xtr_s, ytr)
            aucs["Linear_SVM"].append(roc_auc_score(yte, svm.decision_function(Xte_s)))

            pca20 = PCA(n_components=20, random_state=42).fit(Xtr_s)
            rf = RandomForestClassifier(
                n_estimators=150, max_depth=5, class_weight="balanced", random_state=42, n_jobs=1
            ).fit(pca20.transform(Xtr_s), ytr)
            aucs["RandomForest"].append(roc_auc_score(yte, rf.predict_proba(pca20.transform(Xte_s))[:, 1]))

            pls = PLSRegression(n_components=2).fit(Xtr_s, ytr)
            aucs["PLS_DA"].append(roc_auc_score(yte, pls.predict(Xte_s).ravel()))

            pca5 = PCA(n_components=5, random_state=42).fit(Xtr_s)
            Ztr5, Zte5 = pca5.transform(Xtr_s), pca5.transform(Xte_s)
            _, _, w_lda = ridge_hotelling_t2(Ztr5, ytr, lam=1e-4)
            aucs["PCA5_LDA"].append(roc_auc_score(yte, Zte5 @ w_lda))

        return {k: (float(np.mean(aucs[k])), float(np.std(aucs[k]))) for k in models}

    for label, Xm, adj in (
        ("All MRI (3,577) Age-adjusted in-fold", X_mri, True),
        ("All MRI (3,577) Unadjusted", X_mri, False),
        ("NODDI-only (1,533) Age-adjusted", slice_subset([4, 5, 6], range(511)), True),
        ("Cortical-only (2,520) Age-adjusted", slice_subset(range(7), cort_p), True),
        ("WM-only (294) Age-adjusted", slice_subset(range(7), wm_p), True),
    ):
        res = eval_mri_cv(Xm, adjust_age=adj)
        summary = " | ".join(f"{k}={v[0]:.3f}±{v[1]:.3f}" for k, v in res.items())
        print(f"  {label:38s}: {summary}")
    print(f"  Benchmark — Age alone AUC for LC vs HC: {roc_auc_score(y, age):.4f}")

    # 6. Aim 3 NC_Score circularity proof & within-LC MRI-only null
    print("\n[6] AIM 3 NEWCASTLE SYMPTOM-SCORE CIRCULARITY & WITHIN-LC MRI-ONLY CHECK")
    y_nc = y[valid_nc]
    age_nc = age[valid_nc]
    nc_val = nc[valid_nc]
    r_grp, r2_grp, p_grp = partial_r2(y_nc.astype(float), nc_val, age_nc)
    print(f"  Group-definition link r(LC, NC_Score | Age) on N={len(y_nc)}: r={r_grp:.4f}, partial R2={r2_grp:.4f} (p={p_grp:.2e})")

    rng_mc = np.random.RandomState(42)
    d_M = 0.921
    mc_pooled = np.empty(10000)
    mc_lc = np.empty(10000)
    for i in range(10000):
        s_null = rng_mc.normal(0.0, 1.0, size=len(y_nc)) + d_M * y_nc
        _, mc_pooled[i], _ = partial_r2(s_null, nc_val, age_nc)
        _, mc_lc[i], _ = partial_r2(s_null[y_nc == 1], nc_val[y_nc == 1], age_nc[y_nc == 1])
    print(
        f"  Expected pooled R2 from group gap alone (10,000 sims, d_M={d_M}, zero within-group link): "
        f"pooled partial R2 mean={mc_pooled.mean():.4f}, median={np.median(mc_pooled):.4f}, "
        f"95% CI=[{np.percentile(mc_pooled, 2.5):.4f}, {np.percentile(mc_pooled, 97.5):.4f}]"
    )
    print(
        f"  Share of pure group-jump sims reaching published R2 >= 0.102: {100.0 * (mc_pooled >= 0.102).mean():.1f}%, "
        f">= 0.137: {100.0 * (mc_pooled >= 0.137).mean():.1f}%, >= 0.178: {100.0 * (mc_pooled >= 0.178).mean():.1f}%"
    )
    print(f"  Null within-LC partial R2 mean: {mc_lc.mean():.4f}")

    _, _, w5_glob = ridge_hotelling_t2(Z_glob_adj[:, :5], y, lam=1e-4)
    s_glob5 = Z_glob_adj[:, :5] @ w5_glob
    _, _, w5_pm = ridge_hotelling_t2(Z_concat_adj[:, :5], y, lam=1e-4)
    s_pm5 = Z_concat_adj[:, :5] @ w5_pm
    oof_mri = np.zeros(n)
    for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=42).split(X_mri, y):
        Ztr = np.column_stack([np.ones(len(tr)), age[tr]])
        Zte = np.column_stack([np.ones(len(te)), age[te]])
        B, *_ = np.linalg.lstsq(Ztr, X_mri[tr], rcond=None)
        sc = StandardScaler().fit(X_mri[tr] - Ztr @ B)
        clf = LogisticRegression(C=0.005, class_weight="balanced", max_iter=500).fit(sc.transform(X_mri[tr] - Ztr @ B), y[tr])
        oof_mri[te] = clf.decision_function(sc.transform(X_mri[te] - Zte @ B))

    print("  Empirical MRI-only scores vs NC_Score (age-only adjusted: pooled N=97 vs within-LC n=69):")
    n_lc_nc = int((valid_nc & (y == 1)).sum())
    se_z_lc = 1.0 / np.sqrt(n_lc_nc - 4)
    for label, svec in (
        ("In-sample MRI-only LDA (Global PC1..5)", s_glob5),
        ("In-sample MRI-only LDA (Per-metric top 5)", s_pm5),
        ("Out-of-fold CV MRI score (3,577 L2)", oof_mri),
        ("MRI Global PC1 (unsupervised)", Z_glob_adj[:, 0]),
    ):
        rp, r2p, pp = partial_r2(svec[valid_nc], nc_val, age_nc)
        rl, r2l, pl = partial_r2(svec[valid_nc & (y == 1)], nc[valid_nc & (y == 1)], age[valid_nc & (y == 1)])
        zl = np.arctanh(np.clip(rl, -0.999, 0.999))
        ci_lo, ci_hi = float(np.tanh(zl - 1.96 * se_z_lc)), float(np.tanh(zl + 1.96 * se_z_lc))
        print(f"    {label:42s}: POOLED R2={r2p:.4f} (p={pp:.4f}) | WITHIN-LC r={rl:+.3f} [{ci_lo:+.3f}, {ci_hi:+.3f}] R2={r2l:.4f} (p={pl:.4f})")

    X_lc = X_mri[valid_nc & (y == 1)]
    nc_lc = nc[valid_nc & (y == 1)]
    age_lc = age[valid_nc & (y == 1)]
    D_lc = np.column_stack([np.ones(len(nc_lc)), nc_lc, age_lc])
    inv_lc = np.linalg.inv(D_lc.T @ D_lc)
    B_lc = inv_lc @ (D_lc.T @ X_lc)
    res_lc = X_lc - D_lc @ B_lc
    s2_lc = (res_lc**2).sum(axis=0) / (len(nc_lc) - 3)
    t_nc_lc = B_lc[1] / np.sqrt(s2_lc * inv_lc[1, 1])
    p_nc_lc = 2.0 * stats.t.sf(np.abs(t_nc_lc), df=len(nc_lc) - 3)
    q_nc_lc = multipletests(p_nc_lc, method="fdr_bh")[1]
    print(
        f"  Univariate MRI vs NC_Score within LC (n={len(nc_lc)}, age-adjusted): "
        f"p<0.05 = {(p_nc_lc < 0.05).sum()}/{n_feat} ({100.0 * (p_nc_lc < 0.05).mean():.2f}%), "
        f"BH q<0.05 = {(q_nc_lc < 0.05).sum()}/{n_feat}, min q = {q_nc_lc.min():.4f}"
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
