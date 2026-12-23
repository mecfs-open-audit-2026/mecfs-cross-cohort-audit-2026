#!/usr/bin/env python3
"""
Standalone public raw-data and code audit of Wu, Zou, Li, Hu, Wang, Chen, Chen &
Li (2025), Frontiers in Neuroscience (Mar 17, 2025; DOI 10.3389/fnins.2025.1535088;
PMC11955708; PMID 40165832; ChiCTR2000032577): "Multiple voxel pattern analysis
shows associations between chronic fatigue syndrome and cortical atrophy".

Public data and code downloaded live:
  - PMC JATS XML full text (PMC11955708).
  - Source data, analysis scripts, and PDFs from the repository named in the
    article's data-availability statement (demographics table paired by row
    order with Five_thickness.csv and Twelve_thickness.csv because thickness
    CSVs carry no subject key, plus thickness_comparison.R, mvpa_processes.py,
    Supplementary-Materials.pdf, and Trial_Study_Protocol_Translation_revised.pdf).

Note on scope: Raw 3D voxel-level gray-matter MRI maps are not publicly
deposited, so the voxel-level linear SVM cannot be retrained from raw scans.
All checks below operate directly on the deposited ROI tables, clinical table,
analysis scripts, and protocol/supplementary PDFs.

Privacy & hygiene: Zero raw subject IDs, zero single-year age counts under five,
zero per-group test-half confusion-matrix counts, fractions, or percentages, and
zero exact minimum/maximum individual age, BMI, symptom, or illness-duration
endpoints are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python wu-2025-front-neurosci-cfs-mvpa-mri/reproduce.py
  OMP_NUM_THREADS=1 python wu-2025-front-neurosci-cfs-mvpa-mri/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import pdfplumber
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import optimize, stats
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, LeaveOneOut
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36"
    )
}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "wu-2025-front-neurosci-cfs-mvpa-mri"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11955708&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11955708/fullTextXML",
]
GH_BASE = "https://raw.githubusercontent.com/Clancy-wu/PaperScripts/main/mvpa-vbm-analysis-CFS-baseline"
GH_FILES = {
    "subjects_71_demographics.xlsx": f"{GH_BASE}/source_data_codes/subjects_71_demographics.xlsx",
    "Five_thickness.csv": f"{GH_BASE}/source_data_codes/Five_thickness.csv",
    "Twelve_thickness.csv": f"{GH_BASE}/source_data_codes/Twelve_thickness.csv",
    "thickness_comparison.R": f"{GH_BASE}/source_data_codes/thickness_comparison.R",
    "mvpa_processes.py": f"{GH_BASE}/mvpa_processes.py",
    "Supplementary-Materials.pdf": f"{GH_BASE}/Supplementary-Materials.pdf",
    "Trial_Study_Protocol_Translation_revised.pdf": f"{GH_BASE}/Trial_Study_Protocol_Translation_revised.pdf",
}

ROI_LABELS = [
    "L_G_front_sup", "L_S_central", "L_S_temporal_sup",
    "L_G_and_S_paracentral", "L_G_precentral", "L_G_postcentral",
    "R_G_front_sup", "R_S_intrapariet_and_P_trans", "R_G_pariet_inf_Supramar",
    "R_G_orbital", "R_S_temporal_sup", "R_G_and_S_paracentral",
]
FIVE_COLS = [
    "L_G_and_S_paracentral", "L_G_precentral", "L_S_central",
    "R_S_intrapariet_and_P_trans", "R_S_temporal_sup",
]
OTHER7_COLS = [c for c in ROI_LABELS if c not in FIVE_COLS]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, min_bytes: int = 200, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        for _ in range(2):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    data = resp.read()
                if len(data) < min_bytes:
                    continue
                dest.write_bytes(data)
                return dest
            except Exception as exc:
                last_err = exc
                time.sleep(1.0)
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg_raw = float(stats.nct.cdf(-tc, df, nc))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def exact_mde80_corr(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided correlation MDE80 (Pearson |r|) via nct.sf + finite lower tail."""
    df = n - 2
    tc = float(stats.t.isf(alpha / 2.0, df))

    def obj(r: float) -> float:
        nc = r * math.sqrt(df / (1.0 - r * r))
        pos = float(stats.nct.sf(tc, df, nc))
        neg_raw = float(stats.nct.cdf(-tc, df, nc))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 0.9999))


def fast_aic(X: np.ndarray, y: np.ndarray) -> float:
    n, p = X.shape
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    rss = float(np.dot(resid, resid))
    return n * math.log(max(rss, 1e-30) / n) + 2.0 * p


def stepwise_aic_both(X_full: np.ndarray, y: np.ndarray) -> list[int]:
    """Replica of R MASS::stepAIC(lm(y ~ ., data), direction='both')."""
    n, p = X_full.shape
    selected = list(range(p))
    ones = np.ones((n, 1))
    cur_aic = fast_aic(np.hstack([ones, X_full[:, selected]]), y)
    while True:
        best_aic = cur_aic
        best_sel = None
        for j in selected:
            cand = [k for k in selected if k != j]
            X_c = np.hstack([ones, X_full[:, cand]]) if cand else ones
            a = fast_aic(X_c, y)
            if a < best_aic - 1e-10:
                best_aic = a
                best_sel = cand
        for j in range(p):
            if j not in selected:
                cand = sorted(selected + [j])
                a = fast_aic(np.hstack([ones, X_full[:, cand]]), y)
                if a < best_aic - 1e-10:
                    best_aic = a
                    best_sel = cand
        if best_sel is None:
            break
        selected = best_sel
        cur_aic = best_aic
    return selected


def ols_oof_r2(X: np.ndarray, y: np.ndarray, cv) -> float:
    preds = np.empty(len(y), dtype=float)
    for tr, te in cv.split(X):
        m = LinearRegression().fit(X[tr], y[tr])
        preds[te] = m.predict(X[te])
    ss_res = float(np.sum((y - preds) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / ss_tot


def read_pdf_text(pdf_path: Path) -> str:
    parts = []
    with pdfplumber.open(pdf_path) as pdf:
        for page in pdf.pages:
            t = page.extract_text() or ""
            parts.append(t)
    return "\n".join(parts)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Audit Wu et al. (2025, Front Neurosci) MVPA cortical-thickness study.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--n-perm", type=int, default=1000, help="Null shuffles for stepwise AIC check (default 1000)")
    args = ap.parse_args()

    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("=" * 92)
    print("AUDIT: Wu et al. (2025, Frontiers in Neuroscience, PMC11955708) — MVPA Structural MRI")
    print("=" * 92)

    xml_path = download_with_fallback(XML_URLS, cache / "PMC11955708.xml", min_bytes=5000)
    paths = {fn: download_with_fallback([url], cache / fn, min_bytes=500) for fn, url in GH_FILES.items()}

    demo = pd.read_excel(paths["subjects_71_demographics.xlsx"])
    five = pd.read_csv(paths["Five_thickness.csv"])
    twelve = pd.read_csv(paths["Twelve_thickness.csv"])
    r_src = paths["thickness_comparison.R"].read_text(encoding="utf-8", errors="replace")
    py_src = paths["mvpa_processes.py"].read_text(encoding="utf-8", errors="replace")

    demo["disease_month"] = pd.to_numeric(demo["disease_month"], errors="coerce")
    demo["is_cfs"] = (demo["group"] == "patient").astype(int)

    cfs = demo[demo["is_cfs"] == 1]
    hc = demo[demo["is_cfs"] == 0]

    # 1. Privacy-safe demographics & inclusion audit (NO raw IDs, NO <5 age bins, NO min/max endpoints!)
    print(f"\n[1] Demographics & inclusion audit (N={len(demo)}: CFS={len(cfs)}, HC={len(hc)}):")
    for col in ("age", "BMI", "SF-36", "PRI", "FS-14"):
        _, u_p = stats.mannwhitneyu(cfs[col], hc[col], alternative="two-sided")
        _, t_p = stats.ttest_ind(cfs[col], hc[col], equal_var=True)
        print(
            f"  {col:6s}: CFS={cfs[col].mean():.2f} +/- {cfs[col].std(ddof=1):.2f} | "
            f"HC={hc[col].mean():.2f} +/- {hc[col].std(ddof=1):.2f} | "
            f"diff={cfs[col].mean() - hc[col].mean():+.2f} | MWU p={u_p:.4g} | t p={t_p:.4g}"
        )
    age_lt25 = demo["age"] < 25
    n_lt25_cfs = int((age_lt25 & (demo["is_cfs"] == 1)).sum())
    n_lt25_hc = int((age_lt25 & (demo["is_cfs"] == 0)).sum())
    n_hc_fs_gt7 = int((hc["FS-14"] > 7).sum())
    print(
        f"  Age inclusion ('25 to 65' stated in Methods): {int(age_lt25.sum())}/{len(demo)} "
        f"(CFS={n_lt25_cfs}, HC={n_lt25_hc}) are aged < 25; aged > 65: {int((demo['age'] > 65).sum())}"
    )
    print(f"  Healthy controls with FS-14 > 7 (disclosed in Discussion): {n_hc_fs_gt7}/{len(hc)}")

    # 2. Type-I sequential aov() bug vs true Age + Sex + BMI-adjusted OLS & HC3
    df = demo.copy()
    df["Five_mean"] = five["mean"].values
    df["Twelve_mean"] = twelve["mean"].values
    twelve_raw_cols = [c for c in twelve.columns if c != "mean"]
    for raw_c, nice_c in zip(twelve_raw_cols, ROI_LABELS):
        df[nice_c] = twelve[raw_c].values
    df["Other7_mean"] = df[OTHER7_COLS].mean(axis=1)

    has_r_aov = "summary(aov(fatigue_thickness$mean ~ clinic_score$group + clinic_score$age" in r_src
    print(f"\n[2] Type-I Sequential aov() in Script vs Age + Sex + BMI-Adjusted OLS & HC3 (R script pattern verified={has_r_aov}):")
    print("  Note: Five_thickness.csv and Twelve_thickness.csv hold no subject key; rows are paired with demographics by row order (matching thickness_comparison.R).")
    roi_rows = []
    for col, is_sum in [("Five_mean", True), ("Twelve_mean", True)] + [(c, False) for c in ROI_LABELS]:
        yc = df.loc[df["is_cfs"] == 1, col].values
        yh = df.loc[df["is_cfs"] == 0, col].values
        _, p_mwu = stats.mannwhitneyu(yc, yh, alternative="two-sided")
        r_age, p_age = stats.pearsonr(df["age"], df[col])
        m = smf.ols(f"{col} ~ C(group) + age + C(gender) + BMI", data=df).fit()
        t1 = sm.stats.anova_lm(m, typ=1)
        t2 = sm.stats.anova_lm(m, typ=2)
        m_hc3 = m.get_robustcov_results(cov_type="HC3")
        g_idx = list(m.params.index).index("C(group)[T.patient]")
        roi_rows.append({
            "region": col, "is_summary": is_sum,
            "raw_diff": float(yc.mean() - yh.mean()), "r_age": float(r_age), "p_age": float(p_age),
            "p_mwu": float(p_mwu),
            "F_type1": float(t1.loc["C(group)", "F"]), "p_type1": float(t1.loc["C(group)", "PR(>F)"]),
            "b_adj": float(m.params.iloc[g_idx]),
            "F_type2": float(t2.loc["C(group)", "F"]), "p_ols": float(m.pvalues.iloc[g_idx]),
            "p_hc3": float(m_hc3.pvalues[g_idx]),
        })
    rdf = pd.DataFrame(roi_rows)
    m12 = ~rdf["is_summary"]
    rdf.loc[m12, "q_ols"] = multipletests(rdf.loc[m12, "p_ols"], method="fdr_bh")[1]
    rdf.loc[m12, "q_hc3"] = multipletests(rdf.loc[m12, "p_hc3"], method="fdr_bh")[1]

    for _, row in rdf.iterrows():
        qtxt = "" if row["is_summary"] else f" | q_BH(OLS)={row['q_ols']:.3f}, q_BH(HC3)={row['q_hc3']:.3f}"
        print(
            f"  {row['region']:28s}: diff={row['raw_diff']:+.4f}mm (adj={row['b_adj']:+.4f}) | "
            f"r_age={row['r_age']:+.3f} | MWU={row['p_mwu']:.4f} | Type1_aov={row['p_type1']:.4f} -> "
            f"True_OLS={row['p_ols']:.4f} | HC3={row['p_hc3']:.4f}{qtxt}"
        )

    n_sig_ols = int((rdf.loc[m12, "p_ols"] < 0.05).sum())
    n_sig_hc3 = int((rdf.loc[m12, "p_hc3"] < 0.05).sum())
    n_fdr_ols = int((rdf.loc[m12, "q_ols"] < 0.05).sum())
    n_fdr_hc3 = int((rdf.loc[m12, "q_hc3"] < 0.05).sum())
    print(
        f"  12-ROI adjusted summary: nominal p<0.05 OLS={n_sig_ols}/12, HC3={n_sig_hc3}/12 | "
        f"BH-FDR q<0.05 OLS={n_fdr_ols}/12 (min q={rdf.loc[m12,'q_ols'].min():.3f}), "
        f"HC3={n_fdr_hc3}/12 (min q={rdf.loc[m12,'q_hc3'].min():.3f})"
    )

    m_glob = smf.ols("Five_mean ~ C(group) + Other7_mean + age + C(gender) + BMI", data=df).fit()
    m_glob_hc3 = m_glob.get_robustcov_results(cov_type="HC3")
    gi = list(m_glob.params.index).index("C(group)[T.patient]")
    print(
        f"  Global-thickness proxy check (Five_mean ~ group + Other7_mean + age + sex + BMI): "
        f"beta={m_glob.params.iloc[gi]:+.4f} mm, p_OLS={m_glob.pvalues.iloc[gi]:.4f}, p_HC3={m_glob_hc3.pvalues[gi]:.4f}"
    )

    # 3. Code-vs-Methods audit of mvpa_processes.py, Figure 2a, Supplementary & Protocol PDFs
    print("\n[3] Direct Code Audit of mvpa_processes.py, Figure 2a & Protocol/Supplement PDFs:")
    pos_scale = py_src.find("StandardScaler()")
    pos_fit_tr = py_src.find("fit_transform(gmv_prepare)")
    pos_split = py_src.find("train_test_split(")
    has_c1 = "C=1.0" in py_src
    has_xtest_perm = "permutation_test_score(svc, x_test, y_test, cv=2" in py_src
    print(f"  Full-sample StandardScaler before train_test_split: {0 <= pos_scale < pos_fit_tr < pos_split}")
    print(f"  Hardcoded LinearSVC(C=1.0) without hyperparameter search: {has_c1}")
    print(f"  permutation_test_score runs cv=2 inside x_test alone (discarding x_train): {has_xtest_perm}")

    print(
        "  Test-half classification: article reports 70% balanced accuracy (p=0.023) on the test half "
        "(matching line 36 cv=2 inside x_test; per-group test-half fractions/percentages omitted for small-cell protection)"
    )

    supp_txt = read_pdf_text(paths["Supplementary-Materials.pdf"])
    prot_txt = read_pdf_text(paths["Trial_Study_Protocol_Translation_revised.pdf"])
    has_unknown_lh = "Unknown" in supp_txt and "0.162" in supp_txt
    has_unknown_rh = "Unknown" in supp_txt and "0.101" in supp_txt
    has_hamd_psqi = ("HAMD" in prot_txt) and ("PSQI" in prot_txt)
    has_feb2023 = bool(re.search(r"Feb\s*14\s*2023", prot_txt, re.I))
    print(
        f"  Supplement Table 1 Destrieux 'Unknown' rank #1 LH (0.162)={has_unknown_lh}, rank #2 RH (0.101)={has_unknown_rh} | "
        f"Protocol Part 1 dated Feb 14, 2023={has_feb2023}, Part 2 records HAMD & PSQI={has_hamd_psqi}"
    )

    # 4. Within-CFS correlations, 5-ROI vs 12-ROI GLM, CV R^2, and stepwise AIC null permutation
    print("\n[4] Within-CFS Correlations, 5-ROI vs 12-ROI GLM, Out-of-Fold CV R^2 & Stepwise AIC Null Audit:")
    cfs_df = df[df["is_cfs"] == 1].copy()
    for scol in ("SF-36", "FS-14", "PRI", "disease_month"):
        tmp = cfs_df[["Five_mean", scol, "age"]].dropna()
        pr, pp = stats.pearsonr(tmp["Five_mean"], tmp[scol])
        sr, sp = stats.spearmanr(tmp["Five_mean"], tmp[scol])
        p_adj = float(smf.ols(f"Q('{scol}') ~ Five_mean + age", data=tmp).fit().pvalues["Five_mean"])
        print(
            f"  CFS (n={len(tmp)}) Five_mean vs {scol:13s}: Pearson r={pr:+.3f} (p={pp:.4f}) | "
            f"Spearman rho={sr:+.3f} (p={sp:.4f}) | age-adj p={p_adj:.4f}"
        )

    for sub_name, sub_df in [("All (N=71)", df), ("CFS only (n=37)", cfs_df)]:
        for mname, cols in [("5-ROI (pruned)", FIVE_COLS), ("12-ROI (unpruned)", ROI_LABELS)]:
            for scol in ("SF-36", "FS-14", "PRI"):
                if sub_name != "All (N=71)" and scol != "SF-36":
                    continue
                X = sub_df[cols].values
                y = sub_df[scol].values
                fit = sm.OLS(y, sm.add_constant(X)).fit()
                r2_loo = ols_oof_r2(X, y, LeaveOneOut())
                r2_5f = ols_oof_r2(X, y, KFold(n_splits=5, shuffle=True, random_state=42))
                npos, nneg = int(np.sum(fit.params[1:] > 0)), int(np.sum(fit.params[1:] < 0))
                print(
                    f"  {sub_name:15s} | {mname:17s} -> {scol:5s}: adjR2={fit.rsquared_adj:+.3f}, "
                    f"p={fit.f_pvalue:.4g} | LOOCV R2={r2_loo:+.3f}, 5f-CV R2={r2_5f:+.3f} | signs(+/-)={npos}/{nneg}"
                )
                if mname == "5-ROI (pruned)" and scol == "SF-36" and sub_name == "CFS only (n=37)":
                    bstr = ", ".join(f"{c}={b:+.2f}(p={p:.3f})" for c, b, p in zip(cols, fit.params[1:], fit.pvalues[1:]))
                    print(f"    CFS 5-ROI SF-36 betas: {bstr}")

    # Fair-credit check: joint F-test of 5 ROIs controlling for group + age (All N=71) & pooled FS-14/PRI controlling for group+age+sex+BMI
    for scol in ("SF-36", "FS-14", "PRI"):
        m_base = smf.ols(f"Q('{scol}') ~ C(group) + age + C(gender) + BMI", data=df).fit()
        m_ext = smf.ols(f"Q('{scol}') ~ " + " + ".join(FIVE_COLS) + " + C(group) + age + C(gender) + BMI", data=df).fit()
        an = sm.stats.anova_lm(m_base, m_ext)
        print(f"  Joint 5-ROI F-test -> {scol:5s} controlling for group+age+sex+BMI: F={an['F'].iloc[1]:.3f}, p={an['Pr(>F)'].iloc[1]:.4f}")
    m_base_ga = smf.ols("Q('SF-36') ~ C(group) + age", data=df).fit()
    m_ext_ga = smf.ols("Q('SF-36') ~ " + " + ".join(FIVE_COLS) + " + C(group) + age", data=df).fit()
    an_ga = sm.stats.anova_lm(m_base_ga, m_ext_ga)
    print(f"  Joint 5-ROI F-test -> SF-36 controlling for group+age:           F={an_ga['F'].iloc[1]:.3f}, p={an_ga['Pr(>F)'].iloc[1]:.4f}")

    # Stepwise AIC null permutation (N=71 and CFS n=37)
    rng = np.random.default_rng(2026)
    X12_all = df[ROI_LABELS].values
    y_sf_all = df["SF-36"].values
    n_perm = args.n_perm
    perm_p_all = np.empty(n_perm)
    perm_adj_all = np.empty(n_perm)
    for b in range(n_perm):
        yp = rng.permutation(y_sf_all)
        sidx = stepwise_aic_both(X12_all, yp)
        if not sidx:
            perm_p_all[b], perm_adj_all[b] = 1.0, 0.0
        else:
            f = sm.OLS(yp, sm.add_constant(X12_all[:, sidx])).fit()
            perm_p_all[b], perm_adj_all[b] = f.f_pvalue, f.rsquared_adj

    X12_cfs = cfs_df[ROI_LABELS].values
    y_sf_cfs = cfs_df["SF-36"].values
    perm_p_cfs = np.empty(n_perm)
    perm_adj_cfs = np.empty(n_perm)
    for b in range(n_perm):
        yp = rng.permutation(y_sf_cfs)
        sidx = stepwise_aic_both(X12_cfs, yp)
        if not sidx:
            perm_p_cfs[b], perm_adj_cfs[b] = 1.0, 0.0
        else:
            f = sm.OLS(yp, sm.add_constant(X12_cfs[:, sidx])).fit()
            perm_p_cfs[b], perm_adj_cfs[b] = f.f_pvalue, f.rsquared_adj

    print(f"\n  Stepwise AIC null permutation audit (B={n_perm} random shuffles of SF-36 from 12 ROIs):")
    print(
        f"    All (N=71):  p<0.05 in {np.mean(perm_p_all < 0.05)*100:.1f}% | p<0.01 in {np.mean(perm_p_all < 0.01)*100:.1f}% | "
        f"median adjR2={np.median(perm_adj_all):.3f} | emp p(SF-36>=0.219)={np.mean(perm_adj_all >= 0.219):.4f}, "
        f"emp p(FS-14>=0.122)={np.mean(perm_adj_all >= 0.122):.4f}, emp p(PRI>=0.114)={np.mean(perm_adj_all >= 0.114):.4f}"
    )
    print(
        f"    CFS (n=37):  p<0.05 in {np.mean(perm_p_cfs < 0.05)*100:.1f}% | p<0.01 in {np.mean(perm_p_cfs < 0.01)*100:.1f}% | "
        f"median adjR2={np.median(perm_adj_cfs):.3f} | emp p(CFS SF-36>=0.272)={np.mean(perm_adj_cfs >= 0.272):.4f}"
    )

    # 5. Exact statistical power (MDE80 via nct.sf + finite lower tail)
    mde_nom = exact_mde80_two_sample(len(cfs), len(hc), alpha=0.05)
    mde_bonf12 = exact_mde80_two_sample(len(cfs), len(hc), alpha=0.05 / 12.0)
    mde_r_cfs = exact_mde80_corr(len(cfs), alpha=0.05)
    print(
        f"\n[5] Exact statistical power (80% power, two-sided alpha=0.05, nct.sf + finite lower tail):\n"
        f"  Case-control (37 vs 34, df=69): nominal MDE80 d = {mde_nom:.3f} SD | Bonferroni-12 d = {mde_bonf12:.3f} SD\n"
        f"  Within-CFS correlation (n=37, df=35): nominal MDE80 |r| = {mde_r_cfs:.3f}"
    )
    print(f"\n[DONE] Runtime: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
