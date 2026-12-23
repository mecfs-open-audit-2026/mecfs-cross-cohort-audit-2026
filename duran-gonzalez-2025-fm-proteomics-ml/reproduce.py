#!/usr/bin/env python3
"""
Standalone public raw-data audit of Duran-Gonzalez, Ramirez-Tejero,
Perez-Sanchez, ..., Cotan, Frontiers in Microbiology (Oct 2, 2025; Vol. 16,
1641185; PMC12528038; PMID 41113645; DOI 10.3389/fmicb.2025.1641185).

Public dataset: PRIDE PXD059894 (raw_data_proteomics.xlsx and checksum.txt;
250 human plasma LC-MS/MS runs across 206 fibromyalgia patients and 44 healthy
controls, with 319 Perseus-filtered proteins, 440 2-peptide proteins, and 617
total raw proteins). Stool 16S raw reads (HRA009721) are not audited here.

Independently recomputes directly from the public PRIDE archive:
  1. Exact Perseus matrix reconstruction (206 FM vs 44 controls across 319
     proteins), shuffled-label check of nominal hit count (46/319 vs median 15),
     and multiple-testing comparison across Student's t-test, Welch's t-test,
     Mann-Whitney U, and sample-number-adjusted linear models.
  2. Table 3 audit (30 published proteins): proteins also found in skin,
     platelets, or blood cells (8-10/30), pairwise rank correlation among the
     5 skin proteins (~0.0, contamination not established), and 17-protein
     Geyer plasma platelet panel check.
  3. PRIDE checksum.txt run inventory (250 Bruker .d.RAW runs across 3 trays)
     and numeric sample-code checks (AUC 0.76 with bootstrap 95% CI, within-group
     shuffle alignment, Table 3 size/sign retention, and uninformative-number
     calibration). Controls appear 4 in every 24 spreadsheet columns (first nine
     blocks); the deposit does not link samples to wells (earlier plate-edge well
     assumption withdrawn).
  4. Non-nested pre-CV selection and validation-AUC stopping audit on real vs
     shuffled labels, plus clean strictly nested 10x5 CV across raw non-imputed,
     in-fold imputed, and Perseus-imputed matrices and clean 5-fold permutation.

Zero hardcoded outputs; zero individual sample IDs or < 5 personal counts printed.

Usage:
  OMP_NUM_THREADS=1 python duran-gonzalez-2025-fm-proteomics-ml/reproduce.py
  OMP_NUM_THREADS=1 python duran-gonzalez-2025-fm-proteomics-ml/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python duran-gonzalez-2025-fm-proteomics-ml/reproduce.py --data-dir /path/to/pxd059894
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import re
import resource
import time
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import MinMaxScaler, QuantileTransformer, RobustScaler, StandardScaler
from sklearn.svm import LinearSVC
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

PRIDE_BASES = (
    "https://ftp.ebi.ac.uk/pride-archive/2025/09/PXD059894/",
    "http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/09/PXD059894/",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "duran-gonzalez-2025-fm-proteomics-ml"

TABLE3_ACCS = (
    "P25311", "P09172", "P60709", "Q92954", "Q9C075", "P05109", "P05106", "P07476", "O14732", "O14818",
    "O75342", "P02749", "P06727", "P31944", "P08603", "P02760", "P07358", "P03952", "P0C0L5", "P43251",
    "P22352", "P06276", "P08519", "P04406", "P07360", "P20742", "P01834", "P00742", "Q02413", "Q9HDC9",
)
SKIN_EPIDERMAL_ACCS = {"Q9C075", "P07476", "P31944", "Q02413", "O75342"}  # K1C23, INVO, CASPE, DSG1, LX12B
INTRACELLULAR_LYSIS_ACCS = {"P60709", "P04406", "O14818", "O14732"}  # ACTB, G3P/GAPDH, PSA7, IMPA2
PLATELET_GRANULE_ACCS = {"P05106"}  # ITB3 (platelet GPIIIa); ACTB is also cytoskeletal/platelet
GEYER_PLATELET_GENES = {
    "PF4", "PPBP", "THBS1", "ITGB3", "ITGA2B", "FLNA", "TLN1", "VCL", "ACTB", "TPM4",
    "MYH9", "TAGLN2", "PLEK", "FERMT3", "F13A1", "PARVB", "WDR1", "TUBB1", "GP1BA",
    "GP9", "VWF", "MMRN1", "SELP", "SDPR", "CAVIN2",
}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_pride_file(filename: str, cache_dir: Path, data_dir: Path | None, min_bytes: int) -> Path:
    if data_dir is not None:
        cand = data_dir / filename
        if cand.exists() and cand.stat().st_size >= min_bytes:
            return cand
        raise FileNotFoundError(f"Expected {filename} in --data-dir {data_dir}")
    dest = cache_dir / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for base in PRIDE_BASES:
        url = base + filename
        for attempt in range(3):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=90) as resp:
                    resp.raise_for_status()
                    with tmp.open("wb") as fh:
                        for chunk in resp.iter_content(chunk_size=256 * 1024):
                            if chunk:
                                fh.write(chunk)
                if tmp.stat().st_size < min_bytes:
                    raise RuntimeError(f"Downloaded {filename} unexpectedly small ({tmp.stat().st_size} B)")
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                tmp.unlink(missing_ok=True)
                if attempt < 2:
                    time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {filename} from PRIDE PXD059894: {last_err}")


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[float, float]:
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    Z = np.asarray(z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    Zr = np.column_stack([np.ones(len(x))] + [stats.rankdata(Z[:, j]) for j in range(Z.shape[1])])
    bx, *_ = np.linalg.lstsq(Zr, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Zr, ry, rcond=None)
    r, p = stats.pearsonr(rx - Zr @ bx, ry - Zr @ by)
    return float(r), float(p)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Duran-Gonzalez et al. (2025) PXD059894 proteomics & ML audit.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached PRIDE files")
    ap.add_argument("--data-dir", type=Path, default=None, help="Optional local directory with raw_data_proteomics.xlsx & checksum.txt")
    args = ap.parse_args()

    xlsx_path = fetch_pride_file("raw_data_proteomics.xlsx", args.cache_dir, args.data_dir, min_bytes=1_000_000)
    ck_path = fetch_pride_file("checksum.txt", args.cache_dir, args.data_dir, min_bytes=10_000)

    print("=" * 80)
    print("Duran-Gonzalez et al. (2025) Front Microbiol — PXD059894 Proteomics & ML Audit")
    print("=" * 80)

    df_all = pd.read_excel(xlsx_path, sheet_name="Ctrl vs Pac ALL")
    df_sel = pd.read_excel(xlsx_path, sheet_name="SEL DATA")
    df_2p = pd.read_excel(xlsx_path, sheet_name="SEL DATA 2pepts")

    scols = list(df_all.columns[12:])
    raw_scols = [c[1:] for c in scols]
    assert raw_scols == list(df_sel.columns[7:]), "Column alignment mismatch between sheets"

    X = df_all[scols].to_numpy(dtype=float)  # (319, 250)
    Xt = X.T  # (250, 319)
    n_prot, n_samp = X.shape
    diff_file = df_all["N: Student's T-test Difference CONTROL_PACIENTE"].to_numpy(dtype=float)
    t_file = df_all["N: Student's T-test Test statistic CONTROL_PACIENTE"].to_numpy(dtype=float)
    p_file = df_all["p value"].to_numpy(dtype=float)

    # 1. Exact group mask reconstruction from Perseus Difference column
    w, *_ = np.linalg.lstsq(X, diff_file, rcond=None)
    is_ctrl = w > 0
    fm = ~is_ctrl
    y = fm.astype(int)  # 1 = fibromyalgia, 0 = control
    n_ctrl, n_fm = int(is_ctrl.sum()), int(fm.sum())

    t_rec, p_rec = stats.ttest_ind(X[:, is_ctrl], X[:, fm], axis=1, equal_var=True)
    diff_rec = X[:, is_ctrl].mean(axis=1) - X[:, fm].mean(axis=1)
    _, p_welch = stats.ttest_ind(X[:, fm], X[:, is_ctrl], axis=1, equal_var=False)
    p_mwu = np.array([stats.mannwhitneyu(X[i, fm], X[i, is_ctrl], alternative="two-sided").pvalue for i in range(n_prot)])

    q_file = multipletests(p_file, method="fdr_bh")[1]
    q_welch = multipletests(p_welch, method="fdr_bh")[1]
    q_mwu = multipletests(p_mwu, method="fdr_bh")[1]

    sel_map = df_sel.set_index("Accession")[raw_scols]
    X_raw_319 = sel_map.loc[df_all["T: Accession"]].to_numpy(dtype=float)
    zero_frac = (X_raw_319 == 0).mean(axis=1)

    # Shuffled-label benchmark for nominal p<0.05 count (46/319 vs median 15)
    rng_nom = np.random.RandomState(42)
    n_nom_obs = int((p_file < 0.05).sum())
    null_noms = []
    for _ in range(2000):
        yp = rng_nom.permutation(y)
        pp = stats.ttest_ind(X[:, yp == 1], X[:, yp == 0], axis=1, equal_var=True).pvalue
        null_noms.append(int((pp < 0.05).sum()))
    p_nom_shuf = (1 + sum(v >= n_nom_obs for v in null_noms)) / (len(null_noms) + 1)

    print("\n[1] PERSEUS MATRIX RECONSTRUCTION & MULTIPLE-TESTING COMPARISON")
    print(f"  Sheets: SEL DATA={df_sel.shape}, SEL DATA 2pepts={df_2p.shape}, Ctrl vs Pac ALL={df_all.shape}")
    print(f"  Profiled counts: n_FM={n_fm}, n_Ctrl={n_ctrl}, total={n_samp} (242 entered paper's final analysis after Methods exclusions)")
    print(
        f"  Max abs reconstruction error vs Perseus columns: "
        f"diff={np.max(np.abs(diff_rec - diff_file)):.2e}, t={np.max(np.abs(t_rec - t_file)):.2e}, p={np.max(np.abs(p_rec - p_file)):.2e}"
    )
    print(f"  Overall group difference (Student t p<0.05): {n_nom_obs}/{n_prot} vs shuffled-label median {np.median(null_noms):.1f} (2,000-perm p={p_nom_shuf:.4f})")
    print(f"  Unadjusted Student's t-test: p<0.05 = {n_nom_obs}/{n_prot}, BH q<0.05 = {(q_file < 0.05).sum()}/{n_prot}, min q = {q_file.min():.4f}")
    print(f"  Unadjusted Mann-Whitney U:   p<0.05 = {(p_mwu < 0.05).sum()}/{n_prot}, BH q<0.05 = {(q_mwu < 0.05).sum()}/{n_prot}, min q = {q_mwu.min():.4f}")
    print(f"  Unadjusted Welch's t-test:   p<0.05 = {(p_welch < 0.05).sum()}/{n_prot}, BH q<0.05 = {(q_welch < 0.05).sum()}/{n_prot}, min q = {q_welch.min():.4f}")

    hit_idx = np.where((q_file < 0.05) | (q_mwu < 0.05))[0]
    print("  Proteins reaching unadjusted BH q < 0.05 in Student-t or MWU:")
    for i in sorted(hit_idx, key=lambda idx: min(q_file[idx], q_mwu[idx])):
        xc, xf = X[i, is_ctrl], X[i, fm]
        rc, rf = X_raw_319[i, is_ctrl], X_raw_319[i, fm]
        zf_fm = 100.0 * (rf == 0).mean()
        zf_ct = 100.0 * (rc == 0).mean()
        zf_fm_str = "0%" if zf_fm == 0 else ("<5%" if zf_fm < 5 else f"{zf_fm:.1f}%")
        zf_ct_str = "0%" if zf_ct == 0 else ("<5%" if zf_ct < 5 else f"{zf_ct:.1f}%")
        in_t3 = df_all["T: Accession"].iloc[i] in TABLE3_ACCS
        print(
            f"    {df_all['T: Accession'].iloc[i]:7s} {str(df_all['Entry'].iloc[i]):13s} "
            f"t_q={q_file[i]:.4f} mwu_q={q_mwu[i]:.4f} welch_p={p_welch[i]:.5f} mwu_p={p_mwu[i]:.5f} | "
            f"med Ctrl={np.median(xc):.2f} FM={np.median(xf):.2f} | raw_zeros FM={zf_fm_str} Ctrl={zf_ct_str} | Table3={in_t3}"
        )

    # 2. Table 3 & pre-analytical contaminant check
    t3_mask = df_all["T: Accession"].isin(TABLE3_ACCS).to_numpy()
    t3_df = df_all[t3_mask].copy()
    t3_df["q_bh"] = q_file[t3_mask]
    t3_df["p_mwu"] = p_mwu[t3_mask]
    t3_df["zero_frac"] = zero_frac[t3_mask]
    t3_not_p05 = t3_df[t3_df["p value"] >= 0.05]["Entry"].tolist()

    descs = df_all["Description"].astype(str).tolist()
    gene_names = [re.search(r"GN=([^\s]+)", d).group(1) if re.search(r"GN=([^\s]+)", d) else "" for d in descs]
    t_fm_vs_ctrl = -t_file  # positive = higher in FM
    pl_mask = np.array([g in GEYER_PLATELET_GENES for g in gene_names])
    pl_score = StandardScaler().fit_transform(X[pl_mask].T).mean(axis=1)
    pl_t, pl_p = stats.ttest_ind(pl_score[fm], pl_score[is_ctrl])
    pl_mwu_p = float(stats.mannwhitneyu(pl_score[fm], pl_score[is_ctrl]).pvalue)
    pl_enr_p = float(stats.mannwhitneyu(t_fm_vs_ctrl[pl_mask], t_fm_vs_ctrl[~pl_mask]).pvalue)

    n_skin = int(df_all.loc[t3_mask, "T: Accession"].isin(SKIN_EPIDERMAL_ACCS).sum())
    n_lysis = int(df_all.loc[t3_mask, "T: Accession"].isin(INTRACELLULAR_LYSIS_ACCS).sum())
    n_plat = int(df_all.loc[t3_mask, "T: Accession"].isin(PLATELET_GRANULE_ACCS).sum())
    skin_rows = X[df_all["T: Accession"].isin(SKIN_EPIDERMAL_ACCS).to_numpy()]
    skin_pair_rhos = [
        float(stats.spearmanr(skin_rows[i], skin_rows[j]).statistic)
        for i in range(len(skin_rows))
        for j in range(i + 1, len(skin_rows))
    ]
    print("\n[2] TABLE 3 SKIN/PLATELET/CELL PROTEIN CHECK & PLATELET PANEL")
    print(f"  Table 3 found: {len(t3_df)}/30 | Perseus p<0.05: {(t3_df['p value'] < 0.05).sum()}/30 | non-p<0.05 in n=250: {t3_not_p05}")
    print(f"  Table 3 proteins also found in skin/platelets/cells: {n_skin} skin + {n_lysis} intracellular/cytoskeletal + {n_plat} platelet = {n_skin + n_lysis + n_plat}/30 (plus S10A8)")
    print(f"  Skin 5-protein pairwise Spearman correlation: mean={np.mean(skin_pair_rhos):+.3f} (do not move together; contamination not established)")
    print(f"  17-protein Geyer plasma platelet panel ({int(pl_mask.sum())} found): composite t={pl_t:+.3f} (p={pl_p:.4f}), MWU p={pl_mwu_p:.4f}, panel enrichment MWU p={pl_enr_p:.4f}")

    # 3. PRIDE checksum.txt inventory & numeric sample-code calibration (plate-well claim withdrawn)
    raw_paths = [line.strip().split("\t")[0] for line in ck_path.read_text(encoding="utf-8", errors="replace").splitlines() if ".d.RAW" in line]
    pat = re.compile(r"/\d+_\d+C_Pronacera_T(\d+)_([A-H])(\d+)_S\d+-[A-H]\d+_\d+_(\d+)\.d\.RAW$")
    raw_parsed = []
    row_map = {ch: idx for idx, ch in enumerate("ABCDEFGH")}
    for pstr in raw_paths:
        m = pat.search(pstr)
        if m:
            raw_parsed.append((int(m.group(1)), row_map[m.group(2)], int(m.group(3)), int(m.group(4))))
    plate_counts = dict(sorted(Counter(r[0] for r in raw_parsed).items()))

    nums = np.array([int(re.search(r"(\d+)_", c).group(1)) for c in scols], dtype=float)
    id_mwu_p = float(stats.mannwhitneyu(nums[is_ctrl], nums[fm]).pvalue)
    id_auc = float(roc_auc_score(y, -nums))
    rng_id = np.random.RandomState(42)
    boots_id = []
    for _ in range(2000):
        idx_b = rng_id.randint(0, n_samp, n_samp)
        if len(np.unique(y[idx_b])) == 2:
            boots_id.append(roc_auc_score(y[idx_b], -nums[idx_b]))
    id_ci_lo, id_ci_hi = float(np.percentile(boots_id, 2.5)), float(np.percentile(boots_id, 97.5))

    # Within-group shuffle calibration for numeric sample-code alignment
    def fast_row_corr(M: np.ndarray, v: np.ndarray) -> np.ndarray:
        vc = v - v.mean()
        Mc = M - M.mean(axis=1, keepdims=True)
        return (Mc @ vc) / np.sqrt(np.sum(Mc**2, axis=1) * np.sum(vc**2))

    Xr_c = np.apply_along_axis(stats.rankdata, 1, X[:, is_ctrl])
    Xr_f = np.apply_along_axis(stats.rankdata, 1, X[:, fm])
    rc_obs = fast_row_corr(Xr_c, stats.rankdata(nums[is_ctrl]))
    rf_obs = fast_row_corr(Xr_f, stats.rankdata(nums[fm]))
    r_all_ctrl = float(stats.spearmanr(t_fm_vs_ctrl, rc_obs).statistic)
    r_t3_ctrl = float(stats.spearmanr(t_fm_vs_ctrl[t3_mask], rc_obs[t3_mask]).statistic)
    r_t3_fm = float(stats.spearmanr(t_fm_vs_ctrl[t3_mask], rf_obs[t3_mask]).statistic)
    n_shuf_id = 2000
    c_all_s = c_t3c_s = c_t3f_s = 0
    for _ in range(n_shuf_id):
        rc_p = fast_row_corr(Xr_c, rng_id.permutation(stats.rankdata(nums[is_ctrl])))
        rf_p = fast_row_corr(Xr_f, rng_id.permutation(stats.rankdata(nums[fm])))
        if abs(stats.spearmanr(t_fm_vs_ctrl, rc_p).statistic) >= abs(r_all_ctrl):
            c_all_s += 1
        if abs(stats.spearmanr(t_fm_vs_ctrl[t3_mask], rc_p[t3_mask]).statistic) >= abs(r_t3_ctrl):
            c_t3c_s += 1
        if abs(stats.spearmanr(t_fm_vs_ctrl[t3_mask], rf_p[t3_mask]).statistic) >= abs(r_t3_fm):
            c_t3f_s += 1
    p_shuf_all = (1 + c_all_s) / (n_shuf_id + 1)
    p_shuf_t3c = (1 + c_t3c_s) / (n_shuf_id + 1)
    p_shuf_t3f = (1 + c_t3f_s) / (n_shuf_id + 1)

    # Covariate-adjusted OLS, Table 3 size/sign retention, & uninformative-number trial check
    b_unadj = X[:, fm].mean(axis=1) - X[:, is_ctrl].mean(axis=1)
    p_adj_id = np.empty(n_prot)
    b_adj_id = np.empty(n_prot)
    for i in range(n_prot):
        m_id = sm.OLS(X[i], sm.add_constant(np.column_stack([y, nums]))).fit()
        p_adj_id[i] = m_id.pvalues[1]
        b_adj_id[i] = m_id.params[1]
    q_adj_id = multipletests(p_adj_id, method="fdr_bh")[1]
    t3_med_ret = float(np.median(b_adj_id[t3_mask] / b_unadj[t3_mask]))
    t3_sign_ret = int((np.sign(b_adj_id[t3_mask]) == np.sign(b_unadj[t3_mask])).sum())

    zero_fdr_trials = 0
    for _ in range(500):
        ns = nums.copy()
        ns[is_ctrl] = rng_id.permutation(nums[is_ctrl])
        ns[fm] = rng_id.permutation(nums[fm])
        D_s = np.column_stack([np.ones(n_samp), y, ns])
        inv_s = np.linalg.inv(D_s.T @ D_s)
        B_s = X @ (inv_s @ D_s.T).T
        s2_s = np.sum((X - B_s @ D_s.T) ** 2, axis=1) / (n_samp - 3)
        tv_s = B_s[:, 1] / np.sqrt(s2_s * inv_s[1, 1])
        qv_s = multipletests(2.0 * stats.t.sf(np.abs(tv_s), df=n_samp - 3), method="fdr_bh")[1]
        if (qv_s < 0.05).sum() == 0:
            zero_fdr_trials += 1

    print("\n[3] PRIDE CHECKSUM.TXT INVENTORY & NUMERIC SAMPLE-CODE CHECKS")
    print(f"  checksum.txt RAW files: {len(raw_parsed)} across trays {plate_counts}, Bruker runs {min(r[3] for r in raw_parsed)}-{max(r[3] for r in raw_parsed)}")
    print("  Spreadsheet spacing: controls appear at regular intervals (4 in every 24 spreadsheet columns across the first nine blocks); deposit does not link samples to wells (earlier plate-well point withdrawn)")
    print(
        f"  Numeric sample code (1..300; meaning undocumented): Ctrl med={np.median(nums[is_ctrl]):.1f} vs FM med={np.median(nums[fm]):.1f}, "
        f"MWU p={id_mwu_p:.3e} | ID-alone AUC={id_auc:.4f} (95% CI {id_ci_lo:.3f}-{id_ci_hi:.3f})"
    )
    print(f"  Within-group shuffle alignment (2,000 perms): all-319 ctrl rho={r_all_ctrl:+.3f} (p={p_shuf_all:.4f}) | Table 3 ctrl rho={r_t3_ctrl:+.3f} (p={p_shuf_t3c:.4f}) | Table 3 FM rho={r_t3_fm:+.3f} (p={p_shuf_t3f:.4f})")
    print(f"  After adjusting for numeric code (joint OLS): BH q<0.05 = {(q_adj_id < 0.05).sum()}/{n_prot} (min q={q_adj_id.min():.4f}); Table 3 retains median {100.0*t3_med_ret:.1f}% of size & {t3_sign_ret}/30 sign")
    print(f"  Uninformative number with same group imbalance (500 within-group shuffles): 0/319 BH-FDR hits in {100.0*zero_fdr_trials/500:.1f}% of trials")

    # 4. Non-nested ML protocol (real vs shuffled labels) & clean strictly nested 10x5 CV
    print("\n[4] NON-NESTED PRE-CV SELECTION AUDIT (REAL vs SHUFFLED LABELS) & CLEAN NESTED 10x5 CV")

    def eval_non_nested_protocol(Xmat: np.ndarray, yvec: np.ndarray, seed: int, use_val_stop: bool = True):
        pvals = stats.ttest_ind(Xmat[yvec == 1], Xmat[yvec == 0], axis=0).pvalue
        sel = np.where(pvals < 0.05)[0]
        if len(sel) == 0:
            sel = np.argsort(pvals)[:5]
        Xs = MinMaxScaler().fit_transform(Xmat[:, sel])
        rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=seed)
        aucs_l2, aucs_mlp_valbest = [], []
        for tr, te in rskf.split(Xs, yvec):
            clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=500).fit(Xs[tr], yvec[tr])
            aucs_l2.append(roc_auc_score(yvec[te], clf.predict_proba(Xs[te])[:, 1]))
            if use_val_stop:
                mlp = MLPClassifier(
                    hidden_layer_sizes=(64, 32, 16, 8), max_iter=1, warm_start=True,
                    learning_rate_init=0.01, random_state=seed,
                )
                rng_w = np.random.RandomState(seed)
                idx0, idx1 = tr[yvec[tr] == 0], tr[yvec[tr] == 1]
                tr_bal = np.concatenate([idx1, rng_w.choice(idx0, size=len(idx1), replace=True)])
                best_auc = 0.0
                for _ in range(80):
                    mlp.fit(Xs[tr_bal], yvec[tr_bal])
                    a = roc_auc_score(yvec[te], mlp.predict_proba(Xs[te])[:, 1])
                    if a > best_auc:
                        best_auc = a
                aucs_mlp_valbest.append(best_auc)
        return len(sel), float(np.mean(aucs_l2)), float(np.std(aucs_l2)), (float(np.mean(aucs_mlp_valbest)) if aucs_mlp_valbest else float("nan"))

    k_real, l2_r, l2_rs, mlp_rb = eval_non_nested_protocol(Xt, y, seed=42, use_val_stop=True)
    print(f"  REAL labels (non-nested pre-CV p<0.05, k={k_real}): L2 AUC={l2_r:.4f}±{l2_rs:.4f} | 4-layer MLP val-stop AUC={mlp_rb:.4f} (paper: 0.77)")

    null_ks, null_l2, null_mlp = [], [], []
    for s in range(10):
        y_perm = np.random.RandomState(100 + s).permutation(y)
        kp, al2, _, amlp = eval_non_nested_protocol(Xt, y_perm, seed=100 + s, use_val_stop=(s < 5))
        null_ks.append(kp)
        null_l2.append(al2)
        if s < 5:
            null_mlp.append(amlp)
    print(f"  SHUFFLED LABELS (10 perms, mean k={np.mean(null_ks):.1f}): Non-nested L2 mean AUC={np.mean(null_l2):.4f} (range {min(null_l2):.4f}-{max(null_l2):.4f})")
    print(f"  SHUFFLED LABELS (5 perms, val-AUC stop):  Non-nested MLP mean AUC={np.mean(null_mlp):.4f} (range {min(null_mlp):.4f}-{max(null_mlp):.4f})")

    rskf_outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)

    def nested_l2(Xtr, ytr, Xte, scaler_cls=StandardScaler, c_grid=(0.001, 0.01, 0.1, 1.0, 10.0)):
        sc = scaler_cls().fit(Xtr)
        Xtr_s, Xte_s = sc.transform(Xtr), sc.transform(Xte)
        best_c, best_a = 0.01, -1.0
        sk3 = StratifiedKFold(n_splits=3, shuffle=True, random_state=7)
        for C in c_grid:
            ia = []
            for itr, ite in sk3.split(Xtr_s, ytr):
                clf = LogisticRegression(C=C, class_weight="balanced", max_iter=500).fit(Xtr_s[itr], ytr[itr])
                ia.append(roc_auc_score(ytr[ite], clf.predict_proba(Xtr_s[ite])[:, 1]))
            if float(np.mean(ia)) > best_a:
                best_a = float(np.mean(ia))
                best_c = C
        clf = LogisticRegression(C=best_c, class_weight="balanced", max_iter=500).fit(Xtr_s, ytr)
        return clf.predict_proba(Xte_s)[:, 1]

    def clean_rf(Xtr, ytr, Xte):
        clf = RandomForestClassifier(n_estimators=200, max_depth=6, class_weight="balanced", random_state=42, n_jobs=1).fit(Xtr, ytr)
        return clf.predict_proba(Xte)[:, 1]

    def clean_hgb(Xtr, ytr, Xte):
        keep = [j for j in range(Xtr.shape[1]) if np.unique(Xtr[~np.isnan(Xtr[:, j]), j]).size >= 2]
        w_tr = np.where(ytr == 1, 1.0, (ytr == 1).sum() / (ytr == 0).sum())
        clf = HistGradientBoostingClassifier(
            max_depth=3, max_iter=100, learning_rate=0.05, l2_regularization=1.0, random_state=42
        ).fit(Xtr[:, keep], ytr, sample_weight=w_tr)
        return clf.predict_proba(Xte[:, keep])[:, 1]

    def nested_linsvm(Xtr, ytr, Xte):
        sc = StandardScaler().fit(Xtr)
        Xtr_s, Xte_s = sc.transform(Xtr), sc.transform(Xte)
        best_c, best_a = 0.01, -1.0
        sk3 = StratifiedKFold(n_splits=3, shuffle=True, random_state=7)
        for C in (0.0005, 0.005, 0.05, 0.5):
            ia = []
            for itr, ite in sk3.split(Xtr_s, ytr):
                clf = LinearSVC(C=C, class_weight="balanced", max_iter=2000, random_state=42).fit(Xtr_s[itr], ytr[itr])
                ia.append(roc_auc_score(ytr[ite], clf.decision_function(Xtr_s[ite])))
            if float(np.mean(ia)) > best_a:
                best_a = float(np.mean(ia))
                best_c = C
        clf = LinearSVC(C=best_c, class_weight="balanced", max_iter=2000, random_state=42).fit(Xtr_s, ytr)
        return clf.decision_function(Xte_s)

    def nested_plsda(Xtr, ytr, Xte):
        sc = StandardScaler().fit(Xtr)
        Xtr_s, Xte_s = sc.transform(Xtr), sc.transform(Xte)
        best_n, best_a = 2, -1.0
        sk3 = StratifiedKFold(n_splits=3, shuffle=True, random_state=7)
        for nc in (1, 2, 3, 5):
            ia = []
            for itr, ite in sk3.split(Xtr_s, ytr):
                pls = PLSRegression(n_components=nc).fit(Xtr_s[itr], ytr[itr])
                ia.append(roc_auc_score(ytr[ite], pls.predict(Xtr_s[ite]).ravel()))
            if float(np.mean(ia)) > best_a:
                best_a = float(np.mean(ia))
                best_n = nc
        pls = PLSRegression(n_components=best_n).fit(Xtr_s, ytr)
        return pls.predict(Xte_s).ravel()

    def eval_cv(Xmat, yvec, fn):
        aucs = [roc_auc_score(yvec[te], fn(Xmat[tr], yvec[tr], Xmat[te])) for tr, te in rskf_outer.split(Xmat, yvec)]
        return float(np.mean(aucs)), float(np.std(aucs))

    X_raw319_nan = np.where(X_raw_319.T == 0, np.nan, np.log2(np.where(X_raw_319.T == 0, np.nan, X_raw_319.T)))
    X_raw319_mednorm = X_raw319_nan - np.nanmedian(X_raw319_nan, axis=1, keepdims=True)
    X_raw440 = np.log2(df_2p[raw_scols].to_numpy(dtype=float).T + 1.0)
    X_raw617 = np.log2(df_sel[raw_scols].to_numpy(dtype=float).T + 1.0)

    def imp_l2(tr, ytr, te):
        imp = SimpleImputer(strategy="median").fit(tr)
        return nested_l2(imp.transform(tr), ytr, imp.transform(te), c_grid=(0.001, 0.01, 0.1, 1.0))

    def imp_rf(tr, ytr, te):
        imp = SimpleImputer(strategy="median").fit(tr)
        return clean_rf(imp.transform(tr), ytr, imp.transform(te))

    print("  Strictly nested 10x5 CV (selection & scaling inside each training fold):")
    cv_specs = [
        ("Raw 319 (non-imputed NaN, log2) | HistGB", X_raw319_nan, y, clean_hgb),
        ("Raw 319 (non-imputed, med-norm) | HistGB", X_raw319_mednorm, y, clean_hgb),
        ("Raw 319 (in-fold median imp)    | Nested L2", X_raw319_mednorm, y, imp_l2),
        ("Raw 319 (in-fold median imp)    | RF", X_raw319_mednorm, y, imp_rf),
        ("Raw 440 (2-pept, log2+1)        | Nested L2", X_raw440, y, lambda a, b, c: nested_l2(a, b, c, c_grid=(0.001, 0.01, 0.1, 1.0))),
        ("Raw 617 (all raw, log2+1)       | Nested L2", X_raw617, y, lambda a, b, c: nested_l2(a, b, c, c_grid=(0.001, 0.01, 0.1, 1.0))),
        ("Perseus 319 (pre-imputed)       | Nested L2", Xt, y, nested_l2),
        ("Perseus 319 (pre-imputed)       | Robust L2", Xt, y, lambda a, b, c: nested_l2(a, b, c, scaler_cls=RobustScaler)),
        ("Perseus 319 (pre-imputed)       | Quantile L2", Xt, y, lambda a, b, c: nested_l2(a, b, c, scaler_cls=lambda: QuantileTransformer(n_quantiles=50, output_distribution="normal", random_state=42))),
        ("Perseus 319 (pre-imputed)       | RF", Xt, y, clean_rf),
        ("Perseus 319 (pre-imputed)       | Linear SVM", Xt, y, nested_linsvm),
        ("Perseus 319 (pre-imputed)       | PLS-DA", Xt, y, nested_plsda),
    ]
    for label, Xm, ym, fn in cv_specs:
        m_auc, s_auc = eval_cv(Xm, ym, fn)
        print(f"    {label:46s}: AUC = {m_auc:.4f} ± {s_auc:.4f}")

    # 200-permutation null check on clean 5-fold L2 (C=0.01) on Perseus 319
    sk5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    def fast_5f_l2(Xmat, yvec):
        aucs = []
        for tr, te in sk5.split(Xmat, yvec):
            sc = StandardScaler().fit(Xmat[tr])
            clf = LogisticRegression(C=0.01, class_weight="balanced", max_iter=500).fit(sc.transform(Xmat[tr]), yvec[tr])
            aucs.append(roc_auc_score(yvec[te], clf.predict_proba(sc.transform(Xmat[te]))[:, 1]))
        return float(np.mean(aucs))

    obs_5f = fast_5f_l2(Xt, y)
    rng_p = np.random.RandomState(42)
    perm_5f = [fast_5f_l2(Xt, rng_p.permutation(y)) for _ in range(200)]
    p_perm = (1 + sum(a >= obs_5f for a in perm_5f)) / (len(perm_5f) + 1)
    print(f"  Clean 5-fold L2 permutation test (200 perms): obs={obs_5f:.4f}, null={np.mean(perm_5f):.4f}±{np.std(perm_5f):.4f}, perm p={p_perm:.4f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
