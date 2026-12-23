#!/usr/bin/env python3
"""
Standalone public raw-data audit of Germain, Glass, Eckert, Giloteaux & Hanson,
Molecular & Cellular Proteomics (Nov 17, 2025; DOI 10.1016/j.mcpro.2025.101467;
PMC12757482; PMID 41237904).

Public data: Elsevier Supplementary Data mmc1.xlsx (500 plasma SomaScan 7K
profiles across 132 participants and 4 timepoints; 7,288 SOMAmers), mmc2.xlsx
(authors' full linear/mixed-model statistical tables), mmc3.xlsx (Figure 4 KEGG
GSEA tables), and mmc6.xlsx (t-SNE intra-subject stability logistic regression).

Independently recomputes directly from the live public files (normalizing
SeqId trailing-zero differences between mmc1/mmc2 sheets so all 7,288 probes
match cleanly):
  1. Authors' own Dx x Time interaction columns in mmc2.xlsx (0 / 7,288 at
     q < 0.05 and q < 0.10 across all 6 transitions in TOTAL and FEMALE;
     1,911 in MALE t3-t2) vs within-group recovery counts highlighted in
     Figure 5 (3,425 F-ME vs 21 F-HC; 2,544 M-HC vs 3 M-ME), plus recovery-
     vector correlation between Female ME/CFS and Male HC across all 7,288
     probes.
  2. Global PCA axes (PC1 and PC2 hold half of variance and correlate with
     dilution groups, RBC/platelet markers, and site), site imbalance
     (Site x Dx), person-level and sample-level site associations with PC1, and
     site-level within-subject longitudinal PC1 variability.
  3. Paired recovery (D2PRE - D1POST, N = 120) across all 7,288 aptamers before
     and after adjusting for Site, dPlt4 + dRBC, dPC1, and dPC2 (noting that
     dPC1/dPC2 adjustment removes the male/3-way counts while leaving shared
     recovery hits, though PCA built from the same proteins cannot separate
     technical confounding from a real biological shift along PC1).
  4. Five headline D2PRE proteins (AHSG, CBLN4, MYBPC1, KLHL41, MYL3) plus the
     sibling PASS AHSG aptamer (10966-1): equal-sex marginal means vs
     cohort-weighted OLS and PC1+PC2 adjustment, plus baseline muscle/unloading
     context at D1PRE.
  5. Figure 4 KEGG GSEA (mmc3.xlsx): correlation of NES across all 47
     significant pathways with mean leading-edge PC1 loadings, unadjusted median
     log2FC tracking of PC1, and multi-aptamer max-|log2FC| probe selection.
  6. t-SNE intra-subject stability regression (mmc6.xlsx: null Phenotype vs
     LA vs Ithaca site association) and exact noncentral-t MDE80 bounds.

Privacy & scope: Zero raw participant or sample IDs are printed. Some three-way
diagnosis-by-sex-by-site cells are under five, so none are shown (two-way
Sex x Site counts and per-arm paired counts are also omitted). Research use
only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python germain-2025-mcp-mecfs-cpet-proteomics/reproduce.py
  OMP_NUM_THREADS=1 python germain-2025-mcp-mecfs-cpet-proteomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import math
import resource
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import optimize, stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

PII = "S1535947625005663"
BASE_URL = f"https://ars.els-cdn.com/content/image/1-s2.0-{PII}"
FILES = ["mmc1.xlsx", "mmc2.xlsx", "mmc3.xlsx", "mmc6.xlsx"]
HEADERS = {
    "User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36",
    "Accept": "*/*",
}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "germain-2025-mcp-mecfs-cpet-proteomics"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
    df = n1 + n2 - 2
    tc = stats.t.isf(alpha / 2.0, df)
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def download_file(url: str, dest: Path, timeout: int = 180) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    head = data[:250].lower()
    if b"<!doctype html" in head or b"<html" in head:
        raise RuntimeError(f"Unexpected HTML response downloading {url}")
    dest.write_bytes(data)
    return dest


def norm_seq_id(val: object) -> str:
    """Normalize SomaScan SeqId trailing zeros stripped in mmc1 codebook and mmc2 MALE."""
    s = str(val).strip()
    parts = s.split("-")
    if len(parts) == 2:
        return f"{parts[0]}-{parts[1].rstrip('0') or '0'}"
    return s


def load_xlsx_sheet(path: Path, sheet_name: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    header = list(rows[0])
    last_non_empty = len(header) - 1
    while last_non_empty >= 0 and (header[last_non_empty] is None or str(header[last_non_empty]).strip() == ""):
        last_non_empty -= 1
    header = header[: last_non_empty + 1]
    data = [list(r[: last_non_empty + 1]) for r in rows[1:] if any(x is not None for x in r[: last_non_empty + 1])]
    return pd.DataFrame(data, columns=header)


def ols_vec_t_p(Y: np.ndarray, X_design: np.ndarray, coef_idx: int):
    n, k = X_design.shape
    df_res = n - k
    XtX_inv = np.linalg.pinv(X_design.T @ X_design)
    B = XtX_inv @ (X_design.T @ Y)
    resid = Y - X_design @ B
    s2 = np.sum(resid ** 2, axis=0) / df_res
    se = np.sqrt(XtX_inv[coef_idx, coef_idx] * s2)
    t_stat = np.where(se > 0, B[coef_idx, :] / se, 0.0)
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df_res)
    _, q_val, _, _ = multipletests(p_val, method="fdr_bh")
    return B[coef_idx, :], t_stat, p_val, q_val


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Germain et al. (MCP 2025) proteomics audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying Elsevier supplementary files (mmc1, mmc2, mmc3, mmc6)...")
    paths = {}
    for fn in FILES:
        paths[fn] = download_file(f"{BASE_URL}-{fn}", cache / fn)
        print(f"  {fn}: {paths[fn].stat().st_size:,} bytes")

    # =========================================================================
    # 1. Authors' own mmc2.xlsx statistical outputs & recovery correlations
    # =========================================================================
    print("\n=== 1. Authors' Own mmc2.xlsx Statistical Tables (7,288 SOMAmers) ===")
    mmc2_dfs = {}
    for sheet in ["TOTAL", "FEMALE", "MALE"]:
        df = load_xlsx_sheet(paths["mmc2.xlsx"], sheet)
        if df.columns[0] is None or str(df.columns[0]).strip() == "":
            df = df.iloc[:, 1:].copy()
        df["SOMAmer"] = df["SOMAmer"].astype(str).str.strip()
        df["norm_id"] = df["SOMAmer"].map(norm_seq_id)
        mmc2_dfs[sheet] = df
        print(f"\n[{sheet}] N aptamers = {len(df)}")
        for qc in [
            "t1_CFSvsControl_q", "t3_CFSvsControl_q",
            "Control_t2vst3_q", "CFS_t2vst3_q",
            "t2minust1_CFSvsControl_q", "t3minust1_CFSvsControl_q", "t4minust1_CFSvsControl_q",
            "t3minust2_CFSvsControl_q", "t4minust2_CFSvsControl_q", "t4minust3_CFSvsControl_q",
        ]:
            vals = pd.to_numeric(df[qc], errors="coerce")
            print(
                f"  {qc:28s}: q<0.05={int((vals < 0.05).sum()):4d}, "
                f"q<0.10={int((vals < 0.10).sum()):4d}, min_q={float(vals.min()):.4f}"
            )
        # Genomic inflation factor lambda for TOTAL t3-t2 interaction
        if sheet == "TOTAL":
            p_t32 = pd.to_numeric(df["t3minust2_CFSvsControl_p"], errors="coerce").dropna()
            lam = float(np.median(stats.chi2.isf(p_t32, 1)) / stats.chi2.ppf(0.5, 1))
            print(f"  TOTAL t3-t2 Dx*Time raw p<0.05={int((p_t32 < 0.05).sum())} (expected 364.4), lambda={lam:.3f}")

    df_f = mmc2_dfs["FEMALE"].set_index("norm_id")
    df_m = mmc2_dfs["MALE"].set_index("norm_id")
    df_t = mmc2_dfs["TOTAL"].set_index("norm_id")
    common = df_f.index.intersection(df_m.index)
    assert len(common) == 7288

    f_cfs_rec = pd.to_numeric(df_f.loc[common, "CFSt3_mean"]) - pd.to_numeric(df_f.loc[common, "CFSt2_mean"])
    f_hc_rec = pd.to_numeric(df_f.loc[common, "Controlt3_mean"]) - pd.to_numeric(df_f.loc[common, "Controlt2_mean"])
    m_cfs_rec = pd.to_numeric(df_m.loc[common, "CFSt3_mean"]) - pd.to_numeric(df_m.loc[common, "CFSt2_mean"])
    m_hc_rec = pd.to_numeric(df_m.loc[common, "Controlt3_mean"]) - pd.to_numeric(df_m.loc[common, "Controlt2_mean"])

    r_f_mhc, _ = stats.pearsonr(f_cfs_rec, m_hc_rec)
    rho_f_mhc, _ = stats.spearmanr(f_cfs_rec, m_hc_rec)
    r_f_fhc, _ = stats.pearsonr(f_cfs_rec, f_hc_rec)
    rho_f_fhc, _ = stats.spearmanr(f_cfs_rec, f_hc_rec)
    f_sig = pd.to_numeric(df_f.loc[common, "CFS_t2vst3_q"]) < 0.05
    m_sig = pd.to_numeric(df_m.loc[common, "Control_t2vst3_q"]) < 0.05
    both_sig = f_sig & m_sig
    n_same = int(((f_cfs_rec[both_sig] * m_hc_rec[both_sig]) > 0).sum())
    print(f"\nRecovery vector correlations (D2PRE - D1POST, mmc2 means across all {len(common):,} probes):")
    print(f"  Female ME/CFS vs Male HC:   Pearson r = {r_f_mhc:+.4f}, Spearman rho = {rho_f_mhc:+.4f}")
    print(f"  Overlapping significant hits: {int(both_sig.sum())} (same direction: {n_same}/{int(both_sig.sum())} = {100.0 * n_same / int(both_sig.sum()):.2f}%)")
    print(f"  Female ME/CFS vs Female HC: Pearson r = {r_f_fhc:+.4f}, Spearman rho = {rho_f_fhc:+.4f}")

    # =========================================================================
    # 2. Load mmc1.xlsx: Demographics, Codebook, Expression Matrix (500 x 7288)
    # =========================================================================
    print("\n=== 2. Cohort Structure, Global PCA, Dilution, Blood-Cell & Site Structure ===")
    codebook = load_xlsx_sheet(paths["mmc1.xlsx"], "Somalogic_codebook")
    codebook["SeqId"] = codebook["SeqId"].astype(str).str.strip()
    codebook["norm_id"] = codebook["SeqId"].map(norm_seq_id)
    codebook["Dilution_f"] = pd.to_numeric(codebook["Dilution"], errors="coerce")

    demo = load_xlsx_sheet(paths["mmc1.xlsx"], "Demographics")
    demo["subj_key"] = demo["cor_id"].astype(str).str.strip()
    demo["site"] = demo["site"].astype(str).str.strip()
    demo["sex"] = demo["sex"].astype(str).str.strip()
    demo["phenotype"] = demo["phenotype"].astype(str).str.strip()

    ct_dx_sex = pd.crosstab(demo["phenotype"], demo["sex"])
    ct_dx_site = pd.crosstab(demo["phenotype"], demo["site"])
    chi2_dx_site, p_dx_site, _, _ = stats.chi2_contingency(ct_dx_site)
    ct_3way_internal = pd.crosstab([demo["phenotype"], demo["sex"]], demo["site"])
    has_lt5 = bool((ct_3way_internal.values < 5).any())

    print(f"Total participants: N = {len(demo)}")
    print("Phenotype x Sex (all cells >= 17):")
    print(ct_dx_sex.to_string())
    print("\nPhenotype x Site (Site 1=Ithaca, 2=LA, 3=NYC; all cells >= 9):")
    print(ct_dx_site.to_string())
    print(f"Site x Diagnosis chi2 = {chi2_dx_site:.3f}, p = {p_dx_site:.4f}")
    if has_lt5:
        print("Privacy note: Some three-way cells are under five, so none are shown.")

    wb = openpyxl.load_workbook(paths["mmc1.xlsx"], read_only=True, data_only=True)
    ws = wb["Somalogic_dataset"]
    it = ws.iter_rows(values_only=True)
    header = list(next(it))
    seq_ids = [str(x).strip() for x in header[2:]]
    norm_ids = [norm_seq_id(s) for s in seq_ids]
    sample_meta, expr_rows = [], []
    for row in it:
        if row[0] is None:
            continue
        sample_meta.append((str(row[0]).strip(), str(row[1]).strip()))
        expr_rows.append(np.array(row[2:], dtype=np.float64))
    wb.close()
    X = np.vstack(expr_rows)
    del expr_rows
    gc.collect()

    smeta = pd.DataFrame(sample_meta, columns=["subj_key", "timepoint"]).merge(demo, on="subj_key", how="left")
    cb = codebook.set_index("norm_id").reindex(norm_ids)
    assert cb["Dilution_f"].notna().all()
    print(f"Expression matrix: {X.shape[0]} plasma samples x {X.shape[1]} SOMAmers (all {len(cb)} matched in codebook)")

    # Centered SVD (exact PCA on 500 x 7288)
    Xc = X - X.mean(axis=0, keepdims=True)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    var_exp = (S ** 2) / np.sum(S ** 2)
    PC1 = U[:, 0] * S[0]
    PC2 = U[:, 1] * S[1]
    smeta["PC1"] = PC1
    smeta["PC2"] = PC2

    X_z = Xc / X.std(axis=0, keepdims=True)
    plt4_mask = cb["EntrezGeneSymbol"].isin(["PF4", "PPBP", "THBS1", "PDGFB"]).values
    plt_all_mask = cb["EntrezGeneSymbol"].isin(
        ["PF4", "PPBP", "THBS1", "PDGFB", "PDGFA", "SELP", "SPARC", "CCL5", "TGFB1", "F13A1", "GP1BA"]
    ).values
    rbc_mask = cb["EntrezGeneSymbol"].isin(
        ["HBA1", "HBB", "CA1", "CA2", "PRDX2", "BLVRB", "CAT", "HBG1", "HBD", "SPTA1", "ANK1"]
    ).values

    smeta["platelet_score_4"] = X_z[:, plt4_mask].mean(axis=1)
    smeta["platelet_score_all"] = X_z[:, plt_all_mask].mean(axis=1)
    smeta["rbc_score"] = X_z[:, rbc_mask].mean(axis=1)
    smeta["sample_mean"] = X.mean(axis=1)
    for dval in [20.0, 0.5, 0.005]:
        dm = (cb["Dilution_f"] == dval).values
        smeta[f"dil_{dval}"] = X[:, dm].mean(axis=1)

    print(
        f"\nPCA variance explained: PC1 = {100*var_exp[0]:.2f}%, PC2 = {100*var_exp[1]:.2f}%, "
        f"PC1+PC2 = {100*(var_exp[0]+var_exp[1]):.2f}%"
    )
    print(
        f"  PC1 correlations: dil_20% r={stats.pearsonr(PC1, smeta['dil_20.0'])[0]:+.4f} (n={int((cb['Dilution_f']==20.0).sum())}), "
        f"dil_0.5% r={stats.pearsonr(PC1, smeta['dil_0.5'])[0]:+.4f} (n={int((cb['Dilution_f']==0.5).sum())}), "
        f"sample_mean r={stats.pearsonr(PC1, smeta['sample_mean'])[0]:+.4f}, "
        f"RBC r={stats.pearsonr(PC1, smeta['rbc_score'])[0]:+.4f}"
    )
    print(
        f"  PC2 correlations: platelet_4 r={stats.pearsonr(PC2, smeta['platelet_score_4'])[0]:+.4f}, "
        f"platelet_16 r={stats.pearsonr(PC2, smeta['platelet_score_all'])[0]:+.4f} (n={int(plt_all_mask.sum())})"
    )

    pc1_r_apt = np.array([stats.pearsonr(PC1, X[:, j])[0] for j in range(X.shape[1])])
    pc2_r_apt = np.array([stats.pearsonr(PC2, X[:, j])[0] for j in range(X.shape[1])])
    plt4_r_apt = np.array([stats.pearsonr(smeta["platelet_score_4"], X[:, j])[0] for j in range(X.shape[1])])
    rbc_r_apt = np.array([stats.pearsonr(smeta["rbc_score"], X[:, j])[0] for j in range(X.shape[1])])
    print(f"  Aptamers with |r(PC1)| > 0.50: {int((np.abs(pc1_r_apt) > 0.5).sum())} / {X.shape[1]}")

    for ax in ["PC1", "PC2", "rbc_score", "platelet_score_4"]:
        mod = smf.ols(f"{ax} ~ C(site) + C(timepoint) + C(phenotype) + C(sex)", data=smeta).fit()
        aov = sm.stats.anova_lm(mod, typ=2)
        smeans = smeta.groupby("site")[ax].mean()
        print(
            f"  Axis {ax:16s}: Site p={aov.loc['C(site)','PR(>F)']:.2e}, "
            f"Time p={aov.loc['C(timepoint)','PR(>F)']:.2e}, "
            f"Dx p={aov.loc['C(phenotype)','PR(>F)']:.2e} | "
            f"Site means: 1(Ithaca)={smeans.get('1', np.nan):+.2f}, 2(LA)={smeans.get('2', np.nan):+.2f}, 3(NYC)={smeans.get('3', np.nan):+.2f}"
        )

    subj_pc1_mean = smeta.groupby(["subj_key", "site", "phenotype", "sex"])["PC1"].mean().reset_index()
    mod_p_site = smf.ols("PC1 ~ C(site) + C(phenotype) + C(sex)", data=subj_pc1_mean).fit()
    aov_p_site = sm.stats.anova_lm(mod_p_site, typ=2)
    mod_s_only = smf.ols("PC1 ~ C(site)", data=smeta).fit()
    print(
        f"  Person-level mean PC1 vs Site (N={len(subj_pc1_mean)}): Site p={aov_p_site.loc['C(site)','PR(>F)']:.2e} "
        f"(sample-level Site R^2={100*mod_s_only.rsquared:.1f}%)"
    )

    subj_pc1_sd = smeta.groupby(["subj_key", "site"])["PC1"].std().reset_index()
    kw_stat, kw_p = stats.kruskal(*[g["PC1"].dropna() for _, g in subj_pc1_sd.groupby("site")])
    med_sd = subj_pc1_sd.groupby("site")["PC1"].median()
    print(
        f"  Within-subject PC1 SD across draws by Site: Kruskal-Wallis H={kw_stat:.2f}, p={kw_p:.5f} | "
        f"Medians: Ithaca={med_sd.get('1', np.nan):.2f}, LA={med_sd.get('2', np.nan):.2f} "
        f"({med_sd.get('2', np.nan)/med_sd.get('1', np.nan):.2f}x Ithaca), NYC={med_sd.get('3', np.nan):.2f}"
    )

    seq_to_idx = {s: i for i, s in enumerate(norm_ids)}
    idx_common = [seq_to_idx[s] for s in common]
    print("  Recovery vector correlations with PC1 / RBC / Platelet loadings:")
    print(
        f"    F_CFS recovery: r(PC1)={stats.pearsonr(f_cfs_rec, pc1_r_apt[idx_common])[0]:+.3f}, "
        f"r(RBC)={stats.pearsonr(f_cfs_rec, rbc_r_apt[idx_common])[0]:+.3f}, "
        f"r(Plt4)={stats.pearsonr(f_cfs_rec, plt4_r_apt[idx_common])[0]:+.3f}"
    )
    print(
        f"    M_HC  recovery: r(PC1)={stats.pearsonr(m_hc_rec, pc1_r_apt[idx_common])[0]:+.3f}, "
        f"r(RBC)={stats.pearsonr(m_hc_rec, rbc_r_apt[idx_common])[0]:+.3f}, "
        f"r(Plt4)={stats.pearsonr(m_hc_rec, plt4_r_apt[idx_common])[0]:+.3f}"
    )

    # =========================================================================
    # 3. Paired recovery (D2PRE - D1POST, N = 120) genome-wide audit
    # =========================================================================
    print("\n=== 3. Paired Recovery (D2PRE - D1POST, N = 120) Across All 7,288 Aptamers ===")
    d1post_ids = set(smeta.loc[smeta["timepoint"] == "D1POST", "subj_key"])
    d2pre_ids = set(smeta.loc[smeta["timepoint"] == "D2PRE", "subj_key"])
    paired_ids = sorted(d1post_ids & d2pre_ids)
    id_tp_to_row = {(r["subj_key"], r["timepoint"]): i for i, r in smeta.iterrows()}
    rows_post = [id_tp_to_row[(cid, "D1POST")] for cid in paired_ids]
    rows_pre2 = [id_tp_to_row[(cid, "D2PRE")] for cid in paired_ids]

    Y_rec = X[rows_pre2, :] - X[rows_post, :]
    pmeta = demo.set_index("subj_key").loc[paired_ids].copy()
    pmeta["dPC1"] = smeta.iloc[rows_pre2]["PC1"].values - smeta.iloc[rows_post]["PC1"].values
    pmeta["dPC2"] = smeta.iloc[rows_pre2]["PC2"].values - smeta.iloc[rows_post]["PC2"].values
    pmeta["dPlt4"] = smeta.iloc[rows_pre2]["platelet_score_4"].values - smeta.iloc[rows_post]["platelet_score_4"].values
    pmeta["dRBC"] = smeta.iloc[rows_pre2]["rbc_score"].values - smeta.iloc[rows_post]["rbc_score"].values
    pmeta["dx"] = (pmeta["phenotype"] == "ME/CFS").astype(float)
    pmeta["male"] = (pmeta["sex"] == "M").astype(float)
    pmeta["site2"] = (pmeta["site"] == "2").astype(float)
    pmeta["site3"] = (pmeta["site"] == "3").astype(float)

    print(f"Paired recovery subjects (overall, covering nearly all of each arm): N = {len(pmeta)}")
    for (ph, sx), sub in pmeta.groupby(["phenotype", "sex"]):
        t_pc1, p_pc1 = stats.ttest_1samp(sub["dPC1"], 0.0)
        t_pc2, p_pc2 = stats.ttest_1samp(sub["dPC2"], 0.0)
        t_pl, p_pl = stats.ttest_1samp(sub["dPlt4"], 0.0)
        print(
            f"  {ph:6s} {sx}: dPC1={sub['dPC1'].mean():+6.2f} (p={p_pc1:.4f}), "
            f"dPC2={sub['dPC2'].mean():+6.2f} (p={p_pc2:.4f}), dPlt4={sub['dPlt4'].mean():+.3f} (p={p_pl:.4f})"
        )

    print("\nPaired recovery BH q < 0.05 hit counts across 7,288 SOMAmers:")
    hdr_line = f"{'Adjustment':22s} | {'F_CFS':>5s} {'F_HC':>4s} {'M_HC':>4s} {'M_CFS':>5s} | {'TOT_CFS':>7s} {'TOT_HC':>6s} | {'DxT_TOT':>7s} {'DxT_F':>5s} {'DxT_M':>5s} | {'3way_DxTS':>16s}"
    print(hdr_line)
    print("-" * len(hdr_line))
    for adj_name, extra_cols in [
        ("Unadjusted", []),
        ("+ Site", ["site2", "site3"]),
        ("+ dPlt4 + dRBC", ["dPlt4", "dRBC"]),
        ("+ dPC1", ["dPC1"]),
        ("+ dPC1 + dPC2", ["dPC1", "dPC2"]),
        ("+ dPC1 + dPC2 + Site", ["dPC1", "dPC2", "site2", "site3"]),
    ]:
        counts = {}
        for label, mask in [
            ("F_CFS", (pmeta["phenotype"] == "ME/CFS") & (pmeta["sex"] == "F")),
            ("F_HC", (pmeta["phenotype"] == "HC") & (pmeta["sex"] == "F")),
            ("M_HC", (pmeta["phenotype"] == "HC") & (pmeta["sex"] == "M")),
            ("M_CFS", (pmeta["phenotype"] == "ME/CFS") & (pmeta["sex"] == "M")),
            ("TOT_CFS", pmeta["phenotype"] == "ME/CFS"),
            ("TOT_HC", pmeta["phenotype"] == "HC"),
        ]:
            sub_m = pmeta.loc[mask]
            sub_Y = Y_rec[mask.values, :]
            cols = [np.ones(len(sub_m))]
            for ec in extra_cols:
                v = sub_m[ec].values
                cols.append(v - v.mean() if ec.startswith("site") else v)
            _, _, _, qv = ols_vec_t_p(sub_Y, np.column_stack(cols), 0)
            counts[label] = (int((qv < 0.05).sum()), float(qv.min()))

        for grp, mask in [
            ("DxT_TOT", np.ones(len(pmeta), dtype=bool)),
            ("DxT_F", (pmeta["sex"] == "F").values),
            ("DxT_M", (pmeta["sex"] == "M").values),
        ]:
            sub_m = pmeta.loc[mask]
            sub_Y = Y_rec[mask, :]
            cols = [np.ones(len(sub_m)), sub_m["dx"].values]
            if grp == "DxT_TOT":
                cols.append(sub_m["male"].values)
            for ec in extra_cols:
                cols.append(sub_m[ec].values)
            _, _, _, qv = ols_vec_t_p(sub_Y, np.column_stack(cols), 1)
            counts[grp] = (int((qv < 0.05).sum()), float(qv.min()))

        dx_v, m_v = pmeta["dx"].values, pmeta["male"].values
        cols3 = [np.ones(len(pmeta)), dx_v, m_v, dx_v * m_v] + [pmeta[ec].values for ec in extra_cols]
        _, _, _, q3 = ols_vec_t_p(Y_rec, np.column_stack(cols3), 3)
        counts["3way"] = (int((q3 < 0.05).sum()), float(q3.min()))

        print(
            f"{adj_name:22s} | {counts['F_CFS'][0]:5d} {counts['F_HC'][0]:4d} {counts['M_HC'][0]:4d} {counts['M_CFS'][0]:5d} | "
            f"{counts['TOT_CFS'][0]:7d} {counts['TOT_HC'][0]:6d} | "
            f"{counts['DxT_TOT'][0]:7d} {counts['DxT_F'][0]:5d} {counts['DxT_M'][0]:5d} | "
            f"{counts['3way'][0]:4d} (min q={counts['3way'][1]:.3f})"
        )
        if adj_name == "+ dPC1 + dPC2":
            print(
                f"  -> Under + dPC1 + dPC2: TOT_CFS min q={counts['TOT_CFS'][1]:.2e}, TOT_HC min q={counts['TOT_HC'][1]:.2e}, "
                f"M_HC min q={counts['M_HC'][1]:.3f}, DxT_M min q={counts['DxT_M'][1]:.3f}, 3way min q={counts['3way'][1]:.3f}"
            )

    # =========================================================================
    # 4. Five headline D2PRE proteins (+ sibling AHSG aptamer) & baseline D1PRE
    # =========================================================================
    print("\n=== 4. Five Headline D2PRE Proteins & Sibling AHSG Aptamer ===")
    d2_mask = (smeta["timepoint"] == "D2PRE").values
    d2_meta = smeta.loc[d2_mask].copy().reset_index(drop=True)
    Y_d2 = X[d2_mask, :]
    d2_meta["dx"] = (d2_meta["phenotype"] == "ME/CFS").astype(float)
    d2_meta["male"] = (d2_meta["sex"] == "M").astype(float)
    d2_meta["sex_ec"] = np.where(d2_meta["sex"] == "M", 0.5, -0.5)
    d2_meta["age_num"] = pd.to_numeric(d2_meta["age"], errors="coerce")
    d2_meta["bmi_num"] = pd.to_numeric(d2_meta["bmi"], errors="coerce")
    covs_d2 = [
        (d2_meta["site"] == "2").astype(float).values,
        (d2_meta["site"] == "3").astype(float).values,
        d2_meta["age_num"].values,
        d2_meta["bmi_num"].values,
    ]
    d2_models = {}
    for mname, Xd, cidx in [
        ("emmeans_eq", np.column_stack([np.ones(len(d2_meta)), d2_meta["dx"], d2_meta["sex_ec"], d2_meta["dx"]*d2_meta["sex_ec"]] + covs_d2), 1),
        ("cohort_wt", np.column_stack([np.ones(len(d2_meta)), d2_meta["dx"], d2_meta["male"]] + covs_d2), 1),
        ("emmeans_PC12", np.column_stack([np.ones(len(d2_meta)), d2_meta["dx"], d2_meta["sex_ec"], d2_meta["dx"]*d2_meta["sex_ec"], d2_meta["PC1"], d2_meta["PC2"]] + covs_d2), 1),
        ("cohort_PC12", np.column_stack([np.ones(len(d2_meta)), d2_meta["dx"], d2_meta["male"], d2_meta["PC1"], d2_meta["PC2"]] + covs_d2), 1),
    ]:
        _, _, pv, qv = ols_vec_t_p(Y_d2, Xd, cidx)
        d2_models[mname] = {"p": pv, "q": qv}
        print(f"  D2PRE {mname:14s}: q<0.05={int((qv < 0.05).sum()):2d}, q<0.10={int((qv < 0.10).sum()):2d}, min_q={float(qv.min()):.5f}")

    headline_genes = ["AHSG", "CBLN4", "MYBPC1", "KLHL41", "MYL3"]
    sub_hl = codebook[codebook["EntrezGeneSymbol"].isin(headline_genes)].copy()
    print("\nSeqId      Gene    Dil(%) ColCheck  mmc2_D1p  mmc2_D2q  mmc2_t3-t1q  re_em_q  re_cw_q  em_PC12q  cw_PC12q")
    for _, r in sub_hl.iterrows():
        sid = r["SeqId"]
        nid = r["norm_id"]
        j = seq_to_idx[nid]
        print(
            f"{sid:10s} {r['EntrezGeneSymbol']:7s} {str(r['Dilution']):6s} {str(r['ColCheck']):8s}  "
            f"{float(df_t.loc[nid, 't1_CFSvsControl_p']):8.2e}  {float(df_t.loc[nid, 't3_CFSvsControl_q']):8.4f}  "
            f"{float(df_t.loc[nid, 't3minust1_CFSvsControl_q']):11.4f}  "
            f"{float(d2_models['emmeans_eq']['q'][j]):7.4f}  {float(d2_models['cohort_wt']['q'][j]):7.4f}  "
            f"{float(d2_models['emmeans_PC12']['q'][j]):8.5f}  {float(d2_models['cohort_PC12']['q'][j]):8.4f}"
        )

    # Baseline D1PRE muscle/unloading markers (cohort-weighted OLS)
    d1_mask = (smeta["timepoint"] == "D1PRE").values
    d1_meta = smeta.loc[d1_mask].copy().reset_index(drop=True)
    Y_d1 = X[d1_mask, :]
    d1_meta["dx"] = (d1_meta["phenotype"] == "ME/CFS").astype(float)
    d1_meta["male"] = (d1_meta["sex"] == "M").astype(float)
    Xd1 = np.column_stack([
        np.ones(len(d1_meta)), d1_meta["dx"], d1_meta["male"],
        (d1_meta["site"] == "2").astype(float), (d1_meta["site"] == "3").astype(float),
        pd.to_numeric(d1_meta["age"], errors="coerce"), pd.to_numeric(d1_meta["bmi"], errors="coerce"),
    ])
    b_d1, _, p_d1, _ = ols_vec_t_p(Y_d1, Xd1, 1)
    sd_d1 = Y_d1.std(axis=0, ddof=1)
    print("\nBaseline (D1PRE) cross-sectional muscle/unloading markers (cohort-weighted OLS):")
    for g in ["ANTXR2", "COMP", "MYOC", "NOTCH3", "MYL3", "MYBPC1", "KLHL41"]:
        hits = codebook[codebook["EntrezGeneSymbol"] == g]
        if len(hits) > 0:
            r0 = hits.iloc[0]
            j = seq_to_idx[r0["norm_id"]]
            print(f"  {g:8s} ({r0['SeqId']}): beta_SD={b_d1[j]/sd_d1[j]:+.3f}, p={p_d1[j]:.4f}")

    # =========================================================================
    # 5. Figure 4 KEGG GSEA (mmc3.xlsx) vs PC1 loadings & multi-aptamer collapse
    # =========================================================================
    print("\n=== 5. Figure 4 KEGG GSEA (mmc3.xlsx) vs PC1 Loadings ===")
    mmc3 = load_xlsx_sheet(paths["mmc3.xlsx"], "GSEA")
    mmc3["padj"] = pd.to_numeric(mmc3["padj"], errors="coerce")
    mmc3["NES"] = pd.to_numeric(mmc3["NES"], errors="coerce")
    sig_gsea = mmc3[(mmc3["padj"] < 0.05) & (mmc3["NES"].abs() > 1.5)].copy()
    cb["pc1_r"] = pc1_r_apt
    gene_pc1_r = cb.groupby("EntrezGeneSymbol")["pc1_r"].mean()
    le_nes, le_pc1 = [], []
    for _, r in sig_gsea.iterrows():
        genes = [g.strip() for g in str(r["leadingEdge"]).split(",") if g.strip()]
        vals = gene_pc1_r.reindex(genes).dropna()
        if len(vals) >= 5:
            le_nes.append(float(r["NES"]))
            le_pc1.append(float(vals.mean()))
    r_gsea, p_gsea = stats.pearsonr(le_nes, le_pc1)
    print(f"Significant KEGG pathways (padj<0.05 & |NES|>1.5): n = {len(le_nes)}")
    print(f"Correlation(NES, mean leading-edge PC1 loading): r = {r_gsea:+.4f}, p = {p_gsea:.2e}")

    uniprot_counts = codebook["UniProt"].value_counts()
    n_multi = int((uniprot_counts > 1).sum())
    print(f"Multi-aptamer UniProt entries reduced by max |log2FC|: {n_multi} / {int(codebook['UniProt'].nunique())}")
    for tp in ["D1PRE", "D1POST", "D2PRE", "D2POST"]:
        m_tp = (smeta["timepoint"] == tp).values
        med_fc = np.median(X[m_tp & (smeta["phenotype"] == "ME/CFS").values, :], axis=0) - np.median(
            X[m_tp & (smeta["phenotype"] == "HC").values, :], axis=0
        )
        r_m_pc1 = stats.pearsonr(med_fc, pc1_r_apt)[0]
        r_m_rbc = stats.pearsonr(med_fc, rbc_r_apt)[0]
        # Compare unadjusted vs Site+Sex adjusted PC1 difference at each timepoint
        sub_tp = smeta.loc[m_tp].copy()
        mod_u = smf.ols("PC1 ~ C(phenotype)", data=sub_tp).fit()
        mod_a = smf.ols("PC1 ~ C(phenotype) + C(site) + C(sex)", data=sub_tp).fit()
        d_u = float(mod_u.params["C(phenotype)[T.ME/CFS]"])
        p_u = float(mod_u.pvalues["C(phenotype)[T.ME/CFS]"])
        d_a = float(mod_a.params["C(phenotype)[T.ME/CFS]"])
        p_a = float(mod_a.pvalues["C(phenotype)[T.ME/CFS]"])
        print(
            f"  {tp:6s}: r(unadj_medFC, PC1)={r_m_pc1:+.3f}, r(RBC)={r_m_rbc:+.3f} | "
            f"PC1 diff unadj={d_u:+.2f} (p={p_u:.4f}) -> adj Site+Sex={d_a:+.2f} (p={p_a:.4f})"
        )

    # =========================================================================
    # 6. t-SNE intra-subject stability table (mmc6.xlsx) & MDE80 power bounds
    # =========================================================================
    print("\n=== 6. t-SNE Stability Logistic Regression (mmc6.xlsx) & Power Bounds ===")
    mmc6 = load_xlsx_sheet(paths["mmc6.xlsx"], "Sheet1")
    keep_preds = mmc6["Predictor"].astype(str).str.strip().isin(["Phenotype", "LA vs Ithaca", "NYC vs Ithaca", "NYC vs LA"])
    print(mmc6.loc[keep_preds, ["Predictor", "Timepoint", "Coefficient", "Odds Ratio", "p-value"]].to_string(index=False))

    print("\nExact two-sample noncentral-t MDE80 (two-sided alpha=0.05 / Bonferroni-7,288):")
    for label, n1, n2 in [
        ("Full cohort (79 ME vs 53 HC)", 79, 53),
        ("Female cohort (60 ME vs 36 HC)", 60, 36),
        ("Male cohort (19 ME vs 17 HC)", 19, 17),
    ]:
        print(
            f"  {label:32s}: nominal MDE80 = {exact_mde80(n1, n2, 0.05):.2f} SD | "
            f"Bonferroni-7,288 = {exact_mde80(n1, n2, 0.05/7288):.2f} SD"
        )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
