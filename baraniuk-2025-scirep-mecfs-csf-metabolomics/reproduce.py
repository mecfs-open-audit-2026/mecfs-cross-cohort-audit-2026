#!/usr/bin/env python3
"""
Standalone public raw-data audit of Baraniuk, Scientific Reports (Mar 3, 2025;
DOI 10.1038/s41598-025-91324-1; PMC11873053; PMID 40025157) with independent
external CSF replication in Lipkin & Fiehn (Metabolomics Workbench
ST000910-ST000913).

Public data:
  - Springer Nature MOESM1-MOESM4.xlsx (Baraniuk 2025: N = 92 in MOESM2,
    446 analytes = 217 metabolites + 229 lipids; MOESM4 EMM table N = 94).
  - Metabolomics Workbench REST API mwTab JSON for ST000910, ST000911,
    ST000912, and ST000913 (Lipkin & Fiehn CSF: 32 ME/CFS, 19 healthy
    non-neurological disease controls, 40 MS).

Independently recomputes directly from the live public files:
  1. Exact verification in MOESM4 (df_res = 84) that every printed "Sidak p"
     equals the raw unadjusted 1-df F-test p-value reconstructed from Partial
     Eta Squared to machine precision (max |diff| <= 7.22e-16), confirming zero
     cross-analyte adjustment across the 446 analytes.
  2. Cross-analyte BH-FDR across all 446 analytes in MOESM2 (additive GLM,
     full-factorial EMM, Dx x Exercise, Dx x Sex, 3-way interaction, and
     separate non-exercise and post-exercise cohorts), plus residual ComBat
     separate-cohort exercise batch shift, z-score check, sex imbalance, and
     MOESM3 Spearman correlation null check.
  3. External CSF replication of headline Baraniuk claims (serine, 6
     sphingomyelins, choline, acetylcarnitine) alongside positive control
     mannose and exploratory threonic acid in Lipkin/Fiehn ST000910-ST000913,
     with exact noncentral-t MDE80 power bounds.

Privacy & scope: Zero raw sample or subject IDs are printed. Because the
post-exercise female sedentary control cell contains fewer than five
participants, no exact count for that cell, no sex-by-exercise control cell
counts or percentages whose subtraction exposes it, and no exact CYSTEAMINE
simple-effect p/q are printed (only total cohort sizes, overall female shares,
and a qualitative note on the imputed detection floor). Research use only; not
clinical advice.

Usage:
  OMP_NUM_THREADS=1 python baraniuk-2025-scirep-mecfs-csf-metabolomics/reproduce.py
  OMP_NUM_THREADS=1 python baraniuk-2025-scirep-mecfs-csf-metabolomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import math
import re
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
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ESM_BASE = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-91324-1/MediaObjects"
MOESM_FILES = [f"41598_2025_91324_MOESM{i}_ESM.xlsx" for i in range(1, 5)]
MW_STUDIES = ["ST000910", "ST000911", "ST000912", "ST000913"]
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "baraniuk-2025-scirep-mecfs-csf-metabolomics"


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


def download_file(url: str, dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def load_xlsx_rows(path: Path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    return rows


def fit_vec_ols(Ym: np.ndarray, Xd: np.ndarray, term_map: dict[str, int], names: list[str]):
    n, k = Xd.shape
    df_r = n - k
    XtX_inv = np.linalg.pinv(Xd.T @ Xd)
    B = XtX_inv @ (Xd.T @ Ym)
    resid = Ym - Xd @ B
    s2 = np.sum(resid ** 2, axis=0) / df_r
    res = {}
    for tname, cidx in term_map.items():
        se = np.sqrt(XtX_inv[cidx, cidx] * s2)
        t = B[cidx, :] / se
        p = 2.0 * stats.t.sf(np.abs(t), df_r)
        _, q, _, _ = multipletests(p, method="fdr_bh")
        best = int(np.argmin(p))
        res[tname] = {
            "n": n,
            "df_res": df_r,
            "p_lt_0.05": int((p < 0.05).sum()),
            "q_lt_0.05": int((q < 0.05).sum()),
            "q_lt_0.10": int((q < 0.10).sum()),
            "min_p": float(p[best]),
            "min_q": float(q[best]),
            "top_analyte": names[best],
            "b_vec": B[cidx, :],
            "p_vec": p,
            "q_vec": q,
        }
    return res


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Baraniuk (Sci Rep 2025) CSF metabolomics audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying Baraniuk MOESM1-4 and Lipkin/Fiehn ST000910-ST000913...")
    moesm_paths = {}
    for fn in MOESM_FILES:
        moesm_paths[fn] = download_file(f"{ESM_BASE}/{fn}", cache / fn)
    mw_paths = {}
    for st in MW_STUDIES:
        mw_paths[st] = download_file(
            f"https://www.metabolomicsworkbench.org/rest/study/study_id/{st}/mwtab",
            cache / f"{st}.mwtab.json",
        )

    # =========================================================================
    # 1. MOESM4 SPSS "Sidak p" exact mathematical verification + MOESM1 count
    # =========================================================================
    print("\n=== 1. MOESM4 SPSS 'Sidak p' vs Unadjusted 1-df F-test p (df_res = 84) ===")
    rows1 = load_xlsx_rows(moesm_paths["41598_2025_91324_MOESM1_ESM.xlsx"])
    m1_types = [str(r[0]).strip().lower() for r in rows1[1:] if r[0] is not None]
    n_m1_met = sum(1 for x in m1_types if "metabol" in x)
    n_m1_lip = sum(1 for x in m1_types if "lipid" in x)
    print(f"MOESM1 listed 'significant' analytes: total={len(m1_types)} (metabolites={n_m1_met}, lipids={n_m1_lip})")

    rows4 = load_xlsx_rows(moesm_paths["41598_2025_91324_MOESM4_ESM.xlsx"])
    hdr4 = list(rows4[0])
    df4 = pd.DataFrame(rows4[1:], columns=hdr4)
    eta_cols = [i for i, h in enumerate(hdr4) if h and "eta" in str(h).lower()]
    for ec in eta_cols:
        pc = ec - 1
        sub = df4.iloc[:, [pc, ec]].copy()
        sub.columns = ["sidak_p", "eta2"]
        sub["sidak_p"] = pd.to_numeric(sub["sidak_p"], errors="coerce")
        sub["eta2"] = pd.to_numeric(sub["eta2"], errors="coerce")
        sub = sub.dropna()
        F_84 = 84.0 * sub["eta2"] / (1.0 - sub["eta2"])
        p_84 = stats.f.sf(F_84, 1, 84)
        max_abs = float(np.max(np.abs(sub["sidak_p"] - p_84)))
        max_rel = float(np.max(np.abs(sub["sidak_p"] - p_84) / np.maximum(p_84, 1e-12)))
        print(
            f"  {str(hdr4[pc]):18s} (n={len(sub):2d} rows, df_res=84): "
            f"max|Sidak_p - unadj_F_p| = {max_abs:.2e} (max rel diff = {max_rel:.2e})"
        )

    # =========================================================================
    # 2. MOESM2 subject-level audit (strict privacy: no <5 counts or subtractions)
    # =========================================================================
    print("\n=== 2. MOESM2 Subject-Level Data (N = 92, 446 Analytes) ===")
    rows2 = load_xlsx_rows(moesm_paths["41598_2025_91324_MOESM2_ESM.xlsx"])
    hdr2 = list(rows2[0])
    analyte_idxs = list(range(6, 223)) + list(range(232, 461))
    is_lipid = np.array([i >= 232 for i in analyte_idxs])
    data_rows = [r for r in rows2[1:] if r[1] is not None]

    meta_df = pd.DataFrame(
        [[r[1], r[2], r[3], r[4], r[5]] for r in data_rows],
        columns=["Disease", "Sex", "Exercise", "Age", "BMI"],
    )
    for col in ["Disease", "Sex", "Exercise"]:
        meta_df[col] = meta_df[col].astype(str).str.strip().str.lower()
    meta_df["Age"] = pd.to_numeric(meta_df["Age"], errors="coerce")
    meta_df["BMI"] = pd.to_numeric(meta_df["BMI"], errors="coerce")

    an_names = [str(hdr2[i]).strip() for i in analyte_idxs]
    Y = np.column_stack([pd.to_numeric([r[i] for r in data_rows], errors="coerce") for i in analyte_idxs])
    Y_imp = np.where(np.isnan(Y), np.nanmean(Y, axis=0, keepdims=True), Y)

    col_means = np.nanmean(Y, axis=0)
    col_sds = np.nanstd(Y, axis=0, ddof=1)
    frac_neg = float(np.nanmean(Y < 0))

    n_me = int((meta_df["Disease"] == "cfs").sum())
    n_sc = int((meta_df["Disease"] == "sc").sum())
    f_me = int(((meta_df["Disease"] == "cfs") & (meta_df["Sex"] == "female")).sum())
    f_sc = int(((meta_df["Disease"] == "sc") & (meta_df["Sex"] == "female")).sum())
    ct_dx_sex = pd.crosstab(meta_df["Disease"], meta_df["Sex"])
    or_sex, p_sex = stats.fisher_exact(ct_dx_sex)
    n_nonex = int((meta_df["Exercise"] == "nonexercise").sum())
    n_postex = int((meta_df["Exercise"] == "postexercise").sum())

    # Verify small-cell status and CYSTEAMINE floor qualitatively (do NOT print <5 integer count)
    f_post_sc_mask = (
        (meta_df["Disease"] == "sc") & (meta_df["Sex"] == "female") & (meta_df["Exercise"] == "postexercise")
    ).values
    cys_idx = an_names.index("CYSTEAMINE_pos_1")
    cys_vals = Y_imp[f_post_sc_mask, cys_idx]
    cys_all_floor = bool(np.std(cys_vals) == 0.0 and np.allclose(cys_vals, np.min(Y_imp[:, cys_idx])))

    print(f"Cohort total: N = {len(meta_df)} ({n_me} ME/CFS, {n_sc} SC); Non-exercise total = {n_nonex}, Post-exercise total = {n_postex}")
    print(f"Overall female share: ME/CFS {100*f_me/n_me:.1f}% ({f_me}/{n_me}) vs SC {100*f_sc/n_sc:.1f}% ({f_sc}/{n_sc}); Fisher OR = {or_sex:.2f}, p = {p_sex:.2e}")
    print(f"Analytes: {len(an_names)} total ({int((~is_lipid).sum())} metabolites + {int(is_lipid.sum())} lipids)")
    print(
        f"Z-score verification (Methods claimed unstandardized raw abundances): "
        f"{100*frac_neg:.1f}% negative; col means [{col_means.min():.2f}, {col_means.max():.2f}] (med {np.median(col_means):+.3f}); "
        f"col SDs [{col_sds.min():.2f}, {col_sds.max():.2f}] (med {np.median(col_sds):.3f})"
    )
    print(
        f"Small-cell privacy check: post-exercise female SC cell has fewer than five participants "
        f"(n < 5 = {bool(f_post_sc_mask.sum() < 5)}); all participants in that cell sit identically at the "
        f"CYSTEAMINE imputed detection floor (SD = 0, equals column minimum = {cys_all_floor})."
    )

    # =========================================================================
    # 3. Cross-analyte BH-FDR across all 446 analytes
    # =========================================================================
    print("\n=== 3. Cross-Analyte BH-FDR Across All 446 CSF Analytes (MOESM2, N = 92) ===")
    dx = np.where(meta_df["Disease"] == "cfs", 0.5, -0.5)
    ex = np.where(meta_df["Exercise"] == "postexercise", 0.5, -0.5)
    sx = np.where(meta_df["Sex"] == "male", 0.5, -0.5)
    age = meta_df["Age"].values - meta_df["Age"].mean()
    bmi = meta_df["BMI"].values - meta_df["BMI"].mean()

    t_un, p_un = stats.ttest_ind(Y_imp[meta_df["Disease"] == "cfs"], Y_imp[meta_df["Disease"] == "sc"], axis=0)
    _, q_un, _, _ = multipletests(p_un, method="fdr_bh")
    best_un = int(np.argmin(p_un))
    # Unadjusted Hedges' g for SERINE
    ser_idx = an_names.index("SERINE_pos_2")
    y1s = Y_imp[meta_df["Disease"] == "cfs", ser_idx]
    y0s = Y_imp[meta_df["Disease"] == "sc", ser_idx]
    sp_s = math.sqrt(((len(y1s)-1)*np.var(y1s, ddof=1) + (len(y0s)-1)*np.var(y0s, ddof=1)) / (len(y1s)+len(y0s)-2))
    g_ser = (1.0 - 3.0 / (4.0 * (len(y1s)+len(y0s)-2) - 1.0)) * (y1s.mean() - y0s.mean()) / sp_s

    Xd_add = np.column_stack([np.ones(len(meta_df)), dx, ex, sx, age, bmi])
    res_add = fit_vec_ols(Y_imp, Xd_add, {"Disease": 1, "Exercise": 2, "Sex": 3}, an_names)

    Xd_ff = np.column_stack([np.ones(len(meta_df)), dx, ex, sx, dx*ex, dx*sx, ex*sx, dx*ex*sx, age, bmi])
    res_ff = fit_vec_ols(
        Y_imp, Xd_ff,
        {"EMM_Disease": 1, "Dx_x_Exercise": 4, "Dx_x_Sex": 5, "Dx_x_Ex_x_Sex": 7},
        an_names,
    )

    print(
        f"  {'Unadjusted t-test (ME vs SC)':34s}: p<0.05={int((p_un<0.05).sum()):3d}, BH q<0.05={int((q_un<0.05).sum()):2d}, "
        f"min q={q_un[best_un]:.4f} ({an_names[best_un]}, g={g_ser:+.3f})"
    )
    for lbl, d in [
        ("Additive GLM - Disease", res_add["Disease"]),
        ("Full-factorial EMM - Disease", res_ff["EMM_Disease"]),
        ("Full-factorial Dx x Exercise", res_ff["Dx_x_Exercise"]),
        ("Full-factorial Dx x Sex", res_ff["Dx_x_Sex"]),
        ("Full-factorial 3-way interaction", res_ff["Dx_x_Ex_x_Sex"]),
        ("Additive GLM - Exercise (batch)", res_add["Exercise"]),
        ("Additive GLM - Sex", res_add["Sex"]),
    ]:
        print(
            f"  {lbl:34s}: p<0.05={d['p_lt_0.05']:3d}, BH q<0.05={d['q_lt_0.05']:2d}, "
            f"q<0.10={d['q_lt_0.10']:2d}, min q={d['min_q']:.3g} ({d['top_analyte']})"
        )

    for ex_lbl in ["nonexercise", "postexercise"]:
        msk = (meta_df["Exercise"] == ex_lbl).values
        sub_m = meta_df.loc[msk]
        Xd_s = np.column_stack([
            np.ones(len(sub_m)),
            np.where(sub_m["Disease"] == "cfs", 0.5, -0.5),
            np.where(sub_m["Sex"] == "male", 0.5, -0.5),
            sub_m["Age"].values, sub_m["BMI"].values,
        ])
        rs = fit_vec_ols(Y_imp[msk, :], Xd_s, {"Disease": 1}, an_names)["Disease"]
        print(
            f"  {f'Subset {ex_lbl} (n={len(sub_m)})':34s}: p<0.05={rs['p_lt_0.05']:3d}, BH q<0.05={rs['q_lt_0.05']:2d}, "
            f"q<0.10={rs['q_lt_0.10']:2d}, min q={rs['min_q']:.3g} ({rs['top_analyte']})"
        )

    diff_ex = Y_imp[meta_df["Exercise"] == "postexercise"].mean(axis=0) - Y_imp[meta_df["Exercise"] == "nonexercise"].mean(axis=0)
    print(
        f"  Post-ComBat Exercise shift (post - non): lipids {int((diff_ex[is_lipid]<0).sum())}/{int(is_lipid.sum())} "
        f"({100*(diff_ex[is_lipid]<0).mean():.1f}%) negative (med {np.median(diff_ex[is_lipid]):+.3f} SD) vs "
        f"metabolites {100*(diff_ex[~is_lipid]<0).mean():.1f}% negative (med {np.median(diff_ex[~is_lipid]):+.3f} SD)"
    )

    print("\nHeadline Baraniuk analytes (MOESM2 additive GLM & full-factorial EMM, 446 analytes):")
    print(f"  {'Analyte':36s} {'Add beta':>9s} {'Add p':>10s} {'Add q':>7s} {'EMM p':>10s} {'EMM q':>7s}")
    targets_b = [
        "SERINE_pos_2", "SARCOSINE_pos_1", "5-METHYLTETRAHYDROFOLIC ACID_pos_4",
        "CHOLINE_pos_1", "DIMETHYLGLYCINE_pos_1", "L-ACETYLCARNITINE_pos_1",
        "1-METHYL-L-HISTIDINE_pos_4", "GLUCURONATE_neg_3",
        "SM(d18:1/18:4)", "SM(d18:1/20:5)", "SM(d18:1/22:5)",
    ]
    for nm in targets_b:
        if nm in an_names:
            j = an_names.index(nm)
            print(
                f"  {nm:36s} {res_add['Disease']['b_vec'][j]:+9.3f} "
                f"{res_add['Disease']['p_vec'][j]:10.4g} {res_add['Disease']['q_vec'][j]:7.3f} "
                f"{res_ff['EMM_Disease']['p_vec'][j]:10.6f} {res_ff['EMM_Disease']['q_vec'][j]:7.3f}"
            )

    # MOESM3 Spearman correlation check (direct count of numeric cells with |R| > 0.3)
    rows3 = load_xlsx_rows(moesm_paths["41598_2025_91324_MOESM3_ESM.xlsx"])
    n_corr_gt03 = sum(
        1
        for r in rows3[1:]
        for v in r[4:]
        if isinstance(v, (int, float)) and abs(v) > 0.3
    )
    n_pairs_m3 = 446 * 55
    print(f"\nMOESM3 Spearman |R| > 0.3 count: {n_corr_gt03} across {n_pairs_m3:,} pairs ({100*n_corr_gt03/n_pairs_m3:.2f}%; ~368 expected at p<0.015)")

    # =========================================================================
    # 4. External CSF replication in Lipkin & Fiehn (ST000910-ST000913)
    # =========================================================================
    print("\n=== 4. External CSF Replication: Lipkin & Fiehn (ST000910-ST000913) ===")
    target_regexes = {
        "serine": r"^serine$|l-serine|d-serine",
        "sphingomyelin": r"^sm\s*\(|sphingomyelin|sphingenyl-1-o-phosphorylcholine",
        "choline": r"^choline$",
        "acetylcarnitine": r"acetylcarnitine",
        "mannose": r"^mannose$|d-mannose",
        "threonic_acid": r"^threonic acid$",
    }
    sm_gs = []
    sm_ps = []
    for st in MW_STUDIES:
        obj = json.loads(mw_paths[st].read_text(errors="replace"))
        if isinstance(obj, list):
            obj = obj[0]
        ssf = obj.get("SUBJECT_SAMPLE_FACTORS", [])
        s_rows = []
        for item in ssf:
            fac = item.get("Factors", {})
            add = item.get("Additional sample data", {})
            s_rows.append({
                "SampleID": item.get("Sample ID"),
                "Diagnosis": fac.get("Diagnosis"),
                "Sex": fac.get("Sex"),
                "Age": pd.to_numeric(add.get("Age"), errors="coerce"),
            })
        s_df = pd.DataFrame(s_rows)
        mdf = pd.DataFrame(obj.get("MS_METABOLITE_DATA", {}).get("Data", []))
        non_istd = ~mdf["Metabolite"].astype(str).str.contains("iSTD", case=False, na=False)
        mdf = mdf.loc[non_istd].reset_index(drop=True)
        metab_names = mdf["Metabolite"].astype(str).tolist()
        sample_cols = [c for c in s_df["SampleID"].tolist() if c in mdf.columns]
        s_df = s_df[s_df["SampleID"].isin(sample_cols)].reset_index(drop=True)
        mat = mdf[s_df["SampleID"].tolist()].apply(pd.to_numeric, errors="coerce").values

        m_cfs = (s_df["Diagnosis"] == "MECFS").values
        m_nd = (s_df["Diagnosis"] == "ND").values
        sub_mask = m_cfs | m_nd
        sub_s = s_df.loc[sub_mask].reset_index(drop=True)
        sub_mat = mat[:, sub_mask]
        sub_log = np.where(sub_mat > 0, np.log2(np.where(sub_mat > 0, sub_mat, np.nan)), np.nan)

        n1, n2 = int(m_cfs.sum()), int(m_nd.sum())
        mde_nom = exact_mde80(n1, n2, 0.05)
        mde_bonf = exact_mde80(n1, n2, 0.05 / len(metab_names))

        dx_b = (sub_s["Diagnosis"] == "MECFS").astype(float).values
        sx_b = (sub_s["Sex"].str.upper() == "MALE").astype(float).values
        age_v = sub_s["Age"].values

        p_ols, g_vals, p_welch = np.full(len(metab_names), np.nan), np.full(len(metab_names), np.nan), np.full(len(metab_names), np.nan)
        for i in range(len(metab_names)):
            y = sub_log[i, :]
            ok = np.isfinite(y) & np.isfinite(age_v)
            y1, y0 = y[ok & (dx_b == 1)], y[ok & (dx_b == 0)]
            if len(y1) < 5 or len(y0) < 5:
                continue
            sp = math.sqrt(((len(y1)-1)*np.var(y1, ddof=1) + (len(y0)-1)*np.var(y0, ddof=1)) / (len(y1)+len(y0)-2))
            J = 1.0 - 3.0 / (4.0 * (len(y1)+len(y0)-2) - 1.0)
            g_vals[i] = J * (np.mean(y1) - np.mean(y0)) / sp if sp > 0 else 0.0
            p_welch[i] = float(stats.ttest_ind(y1, y0, equal_var=False)[1])
            fit = sm.OLS(y[ok], np.column_stack([np.ones(ok.sum()), dx_b[ok], sx_b[ok], age_v[ok]])).fit()
            p_ols[i] = float(fit.pvalues[1])

        valid = np.isfinite(p_ols)
        q_ols = np.full(len(metab_names), np.nan)
        q_ols[valid] = multipletests(p_ols[valid], method="fdr_bh")[1]
        print(
            f"\n[{st}] n_features={len(metab_names)} | ME/CFS={n1}, ND={n2} | "
            f"MDE80 nom={mde_nom:.2f} SD, Bonf={mde_bonf:.2f} SD | BH q<0.05={int((q_ols[valid]<0.05).sum())}"
        )
        for j, mname in enumerate(metab_names):
            ml = mname.strip().lower()
            for cat, rgx in target_regexes.items():
                if re.search(rgx, ml):
                    print(
                        f"  {cat:15s} | {mname:48s} g={g_vals[j]:+6.3f}  OLS p={p_ols[j]:9.3g}  BH q={q_ols[j]:9.3g}  Welch p={p_welch[j]:.3g}"
                    )
                    if cat == "sphingomyelin":
                        sm_gs.append(float(g_vals[j]))
                        sm_ps.append(float(p_ols[j]))
                    break

    if sm_gs:
        print(
            f"\nLipkin/Fiehn Sphingomyelin summary ({len(sm_gs)} features): "
            f"median g = {np.median(sm_gs):+.3f}, {sum(1 for g in sm_gs if g < 0)}/{len(sm_gs)} negative, "
            f"{sum(1 for p in sm_ps if p < 0.05)}/{len(sm_gs)} p < 0.05"
        )
    print(f"Baraniuk MOESM2 MDE80 (60 ME vs 32 SC): nominal = {exact_mde80(60, 32, 0.05):.2f} SD, Bonf-446 = {exact_mde80(60, 32, 0.05/446):.2f} SD")
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
