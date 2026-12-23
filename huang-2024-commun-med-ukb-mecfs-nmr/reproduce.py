#!/usr/bin/env python3
"""
Standalone public summary-table audit of Huang, de Sa, Thomas, Phair, Gooley,
Ascher & Armstrong, Communications Medicine (Nov 26, 2024;
DOI 10.1038/s43856-024-00669-7; PMC11599898; PMID 39592839).

Public data: Springer Nature aggregate supplementary workbooks MOESM7 (SD4, full
cohort ORs across 249 Nightingale NMR biomarkers and 7 single-comorbidity arms),
MOESM9 (SD6, female ORs), MOESM10 (SD7, male ORs), MOESM12 (SD9, lower-comorbidity
ME/CFS subset n = 354), MOESM16 (SD13, 13 ML models blind-test confusion
matrices), MOESM17 (SD14, 28-feature LightGBM SHAP & multivariable scores),
MOESM18 (SD15, score-percentile stratification), and MOESM19 (SD16, medication
summary). Individual UK Biobank participant records are NOT accessed.

Independently recomputes directly from the live public files:
  1. Sex-stratified NMR analysis (882 females vs 312 males): Female vs Male
     log(OR) correlation (r = 0.9173, slope = 1.038, SE_M/SE_F = 1.646 vs
     theoretical sqrt(882/312) = 1.681), direction agreement across "female-only"
     hits (58/62 = 93.5%), and exact 2-sample z-tests for Sex x Disease
     interaction across all 249 markers (1/249 BH q < 0.05: S_LDL_C_pct, stronger
     in males; alanine p_int = 0.866, q = 0.891).
  2. LightGBM 28-feature Mean SHAP & separate logistic score breakdown (MOESM17):
     69.1% of Mean SHAP from 19 baseline characteristics (47.3% from 10 symptom
     questions; tiredness alone 22.5%), 30.9% from 9 NMR markers, with 5/9 NMR
     markers not significant in the logistic score and only 1/9 passing
     Bonferroni-28 after statin/fish-oil adjustment.
  3. Blind test confusion matrices & MOESM16 Specificity(Test) misprint
     (N = 16,876, 232 ME/CFS = 1.375% prevalence): zero-NMR AdaBoost (20 feats)
     beats the selected 9-NMR LightGBM on every metric, while zero-NMR XGBoost
     (6 feats) beats it on AUC/recall/PPV/F1/MCC with slightly lower specificity
     (0.7982 vs 0.8008); LGBM PPV = 4.69% (163 TP vs 3,316 FP, 20.3 FP/TP); all
     7 forward-selection rows in MOESM16 misprint Specificity(Test) as
     Recall(Test) + 0.001..0.002 (0.704 vs true 0.8008 for LGBM, making models
     look worse) while all 6 LASSO rows match TN/(TN+FP) to machine precision.
  4. Comorbidity overlap (r = +0.940 hypothyroidism, +0.865 hypertension,
     +0.821 depression), attenuation in the lower-comorbidity subset (158/168 =
     94.0%, median -34.3%), blood-pressure/statin medication imbalance (MOESM19),
     and partly circular SD15 score-percentile stratification (MOESM18).

Zero individual participant records accessed or printed. Research use only;
not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python huang-2024-commun-med-ukb-mecfs-nmr/reproduce.py
  OMP_NUM_THREADS=1 python huang-2024-commun-med-ukb-mecfs-nmr/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import resource
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ESM_BASE = "https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-024-00669-7/MediaObjects"
FILES = [
    "43856_2024_669_MOESM7_ESM.xlsx",
    "43856_2024_669_MOESM9_ESM.xlsx",
    "43856_2024_669_MOESM10_ESM.xlsx",
    "43856_2024_669_MOESM12_ESM.xlsx",
    "43856_2024_669_MOESM16_ESM.xlsx",
    "43856_2024_669_MOESM17_ESM.xlsx",
    "43856_2024_669_MOESM18_ESM.xlsx",
    "43856_2024_669_MOESM19_ESM.xlsx",
]
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "huang-2024-commun-med-ukb-mecfs-nmr"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def load_rows(path: Path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    return rows


def parse_or_table(path: Path) -> pd.DataFrame:
    rows = load_rows(path)
    data = []
    for r in rows[6:]:
        if r[0] is None or str(r[0]).strip() == "":
            continue
        data.append({
            "Biomarker": str(r[0]).strip(),
            "Group": str(r[1]).strip() if r[1] is not None else "",
            "ME_OR": float(r[2]), "ME_p": float(r[3]),
            "HTN_OR": float(r[4]) if r[4] is not None else np.nan,
            "DEP_OR": float(r[6]) if r[6] is not None else np.nan,
            "AST_OR": float(r[8]) if r[8] is not None else np.nan,
            "IBS_OR": float(r[10]) if r[10] is not None else np.nan,
            "HAY_OR": float(r[12]) if r[12] is not None else np.nan,
            "HYP_OR": float(r[14]) if r[14] is not None else np.nan,
            "MIG_OR": float(r[16]) if len(r) > 16 and r[16] is not None else np.nan,
        })
    return pd.DataFrame(data).set_index("Biomarker")


def to_f(val) -> float:
    try:
        return float(val)
    except (ValueError, TypeError):
        return np.nan


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Huang et al. (Commun Med 2024) UKB NMR audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying Springer Nature MOESM7/9/10/12/16/17/18/19...")
    paths = {fn: download_file(f"{ESM_BASE}/{fn}", cache / fn) for fn in FILES}

    # =========================================================================
    # 1. Sex-stratified NMR associations & exact 2-sample interaction z-test
    # =========================================================================
    print("\n=== 1. Sex-Stratified UKB NMR Associations & Exact Sex Interaction (249 Markers) ===")
    df_all = parse_or_table(paths["43856_2024_669_MOESM7_ESM.xlsx"])
    df_fem = parse_or_table(paths["43856_2024_669_MOESM9_ESM.xlsx"])
    df_mal = parse_or_table(paths["43856_2024_669_MOESM10_ESM.xlsx"])
    common = df_all.index.intersection(df_fem.index).intersection(df_mal.index)
    bonf = 0.05 / 249.0

    sig_all = df_all.loc[common, "ME_p"] < bonf
    sig_f = df_fem.loc[common, "ME_p"] < bonf
    sig_m = df_mal.loc[common, "ME_p"] < bonf
    f_only = sig_f & (~sig_m)
    m_only = sig_m & (~sig_f)
    both_fm = sig_f & sig_m

    b_f = np.log(df_fem.loc[common, "ME_OR"].values)
    p_f = df_fem.loc[common, "ME_p"].values
    b_m = np.log(df_mal.loc[common, "ME_OR"].values)
    p_m = df_mal.loc[common, "ME_p"].values

    z_f = stats.norm.isf(np.clip(p_f / 2.0, 1e-300, 0.5))
    z_m = stats.norm.isf(np.clip(p_m / 2.0, 1e-300, 0.5))
    se_f_raw = np.where((np.abs(b_f) > 1e-3) & (z_f > 0.05), np.abs(b_f) / z_f, np.nan)
    se_m_raw = np.where((np.abs(b_m) > 1e-3) & (z_m > 0.05), np.abs(b_m) / z_m, np.nan)
    med_se_f = float(np.nanmedian(se_f_raw))
    med_se_m = float(np.nanmedian(se_m_raw))
    se_f = np.where(np.isfinite(se_f_raw), se_f_raw, med_se_f)
    se_m = np.where(np.isfinite(se_m_raw), se_m_raw, med_se_m)
    se_ratio_emp = float(np.nanmedian(se_m_raw / se_f_raw))

    r_p, p_rp = stats.pearsonr(b_f, b_m)
    r_s, _ = stats.spearmanr(b_f, b_m)
    sl_mf = stats.linregress(b_f, b_m).slope

    z_int = (b_f - b_m) / np.sqrt(se_f ** 2 + se_m ** 2)
    p_int = 2.0 * stats.norm.sf(np.abs(z_int))
    _, q_int, _, _ = multipletests(p_int, method="fdr_bh")

    # Median interaction MDE80 in log(OR) units: (z_{0.975} + z_{0.80}) * median SE_diff
    se_diff_med = float(np.median(np.sqrt(se_f ** 2 + se_m ** 2)))
    mde80_int_logor = (stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) * se_diff_med

    print(
        f"Bonferroni hits (p < 0.05/249): Full={int(sig_all.sum())}, Female={int(sig_f.sum())} "
        f"({int(f_only.sum())} F-only, {int(both_fm.sum())} shared), Male={int(sig_m.sum())} ({int(m_only.sum())} M-only)"
    )
    print(f"Female vs Male log(OR): Pearson r = {r_p:.4f} (p = {p_rp:.2e}), Spearman rho = {r_s:.4f}, OLS slope M on F = {sl_mf:.4f}")
    print(
        f"Reconstructed SE_M / SE_F = {se_ratio_emp:.4f} (median SE_F={med_se_f:.4f}, SE_M={med_se_m:.4f}) "
        f"vs theoretical sqrt(882/312) = {math.sqrt(882/312):.4f}"
    )
    print(
        f"Same sign: {int(((b_f[f_only.values]*b_m[f_only.values])>0).sum())}/{int(f_only.sum())} ({100*((b_f[f_only.values]*b_m[f_only.values])>0).mean():.1f}%) F-only | "
        f"{int(((b_f[m_only.values]*b_m[m_only.values])>0).sum())}/{int(m_only.sum())} ({100*((b_f[m_only.values]*b_m[m_only.values])>0).mean():.1f}%) M-only"
    )
    print(
        f"Exact 2-sample Sex x Disease z-test (249 markers): BH q<0.05 = {int((q_int<0.05).sum())}, "
        f"q<0.10 = {int((q_int<0.10).sum())} | median interaction MDE80 = {mde80_int_logor:.3f} log(OR) ({math.exp(mde80_int_logor):.2f}x OR ratio)"
    )

    sex_df = pd.DataFrame({
        "Biomarker": common, "OR_F": df_fem.loc[common, "ME_OR"].values, "p_F": p_f,
        "OR_M": df_mal.loc[common, "ME_OR"].values, "p_M": p_m, "z_int": z_int, "p_int": p_int, "q_int": q_int,
    }).set_index("Biomarker")
    print("\nSelected markers (top interaction hit + highlighted energy/ketone/PUFA markers):")
    for mk in ["S_LDL_C_pct", "Ala", "Total_BCAA", "PUFA_pct", "PUFA_by_MUFA", "bOHbutyrate", "Acetone", "Acetoacetate"]:
        if mk in sex_df.index:
            r = sex_df.loc[mk]
            print(f"  {mk:15s}: OR_F={r['OR_F']:.3f} (p={r['p_F']:.2e}) vs OR_M={r['OR_M']:.3f} (p={r['p_M']:.2e}) -> p_int={r['p_int']:.4g}, BH q={r['q_int']:.4f}")

    # =========================================================================
    # 2. LightGBM 28-feature SHAP & multivariable breakdown (MOESM17 / SD14)
    # =========================================================================
    print("\n=== 2. LightGBM 28-Feature Breakdown (MOESM17 / SD14) ===")
    rows17 = load_rows(paths["43856_2024_669_MOESM17_ESM.xlsx"])
    feats = []
    for r in rows17[4:]:
        if r[0] is None and r[2] is None:
            continue
        feats.append({
            "Name": str(r[1]).strip() if r[1] is not None else "",
            "Feature": str(r[2]).strip() if r[2] is not None else "",
            "Feature_type": str(r[3]).strip() if r[3] is not None else "",
            "Split_imp": to_f(r[6]), "Mean_SHAP": to_f(r[7]),
            "Score_Beta": to_f(r[8]), "Score_p": to_f(r[9]),
            "Adj_Score_Beta": to_f(r[10]), "Adj_Score_p": to_f(r[11]),
            "Indiv_Beta_vs_C2": to_f(r[12]) if len(r) > 12 else np.nan,
            "Indiv_p_vs_C2": to_f(r[13]) if len(r) > 13 else np.nan,
        })
    df28 = pd.DataFrame(feats)
    tot_shap = df28["Mean_SHAP"].sum()
    tot_split = df28["Split_imp"].sum()

    def subcat(row):
        ft, fn = row["Feature_type"].lower(), row["Feature"].lower()
        if "biomarker" in ft or "nmr" in ft:
            return "NMR_biomarker"
        if any(k in fn for k in ("tiredness", "sleep", "pain", "depressed", "nap_", "insomnia")):
            return "Symptom_questionnaire"
        if any(k in fn for k in ("reticulocyte", "red_blood_cell")):
            return "Routine_CBC"
        return "Demographic_lifestyle_vital"

    df28["Subcategory"] = df28.apply(subcat, axis=1)
    nmr_mask = df28["Subcategory"] == "NMR_biomarker"
    base_shap_pct = 100.0 * df28.loc[~nmr_mask, "Mean_SHAP"].sum() / tot_shap
    nmr_shap_pct = 100.0 * df28.loc[nmr_mask, "Mean_SHAP"].sum() / tot_shap
    nmr_split_pct = 100.0 * df28.loc[nmr_mask, "Split_imp"].sum() / tot_split
    symp_shap_pct = 100.0 * df28.loc[df28["Subcategory"] == "Symptom_questionnaire", "Mean_SHAP"].sum() / tot_shap
    tired_pct = 100.0 * df28.loc[df28["Feature"] == "frequency_of_tiredness_lethargy_in_last_2_weeks", "Mean_SHAP"].values[0] / tot_shap
    pain_pct = 100.0 * df28.loc[df28["Feature"] == "painWhole_body", "Mean_SHAP"].values[0] / tot_shap

    print(f"Total Mean SHAP = {tot_shap:.2f}: 19 Baseline traits = {base_shap_pct:.2f}% (10 symptom items = {symp_shap_pct:.2f}%; tiredness = {tired_pct:.2f}%, whole-body pain = {pain_pct:.2f}%)")
    print(f"9 NMR biomarkers = {nmr_shap_pct:.2f}% of Mean SHAP ({nmr_split_pct:.1f}% of tree splits)")
    nmr9 = df28.loc[nmr_mask]
    bonf28 = 0.05 / 28.0
    print(
        f"9 NMR markers in separate logistic score: {int((nmr9['Score_p']>=0.05).sum())}/9 not significant (p>=0.05), "
        f"{int((nmr9['Adj_Score_p']<bonf28).sum())}/9 pass Bonf-28 after statin/fish-oil adjustment, "
        f"{int(((nmr9['Score_Beta']*nmr9['Indiv_Beta_vs_C2'])<0).sum())}/9 flip sign vs univariable"
    )
    print(nmr9[["Name", "Mean_SHAP", "Score_Beta", "Score_p", "Adj_Score_p", "Indiv_p_vs_C2"]].to_string(index=False))

    # =========================================================================
    # 3. Blind test confusion matrix & Specificity(Test) misprint (MOESM16 / SD13)
    # =========================================================================
    print("\n=== 3. Blind Test Confusion Matrix & Specificity(Test) Audit (MOESM16 / SD13) ===")
    rows16 = load_rows(paths["43856_2024_669_MOESM16_ESM.xlsx"])
    hdr_idx = next(i for i, r in enumerate(rows16) if r[0] is not None and "initial feature set" in str(r[0]).lower())
    cols16 = [str(x).strip() if x is not None else f"col_{j}" for j, x in enumerate(rows16[hdr_idx])]
    df16 = pd.DataFrame([dict(zip(cols16, r)) for r in rows16[hdr_idx + 1 :] if r[0] is not None and str(r[0]).strip() != ""])

    nmr_names_lower = {x.lower() for x in df_all.index}
    print(f"  {'Model':22s} {'Feats':>5s} {'AUC':>6s} {'Rec':>6s} {'PrSpec':>7s} {'TrSpec':>7s} {'PPV%':>6s} {'FP:TP':>6s} {'F1':>7s} {'MCC':>7s}")
    for _, r in df16.iterrows():
        tp, fn, tn, fp = float(r["TP(Test)"]), float(r["FN(Test)"]), float(r["TN(Test)"]), float(r["FP(Test)"])
        rec = tp / (tp + fn)
        spec_true = tn / (tn + fp)
        prec = tp / (tp + fp)
        f1 = 2 * prec * rec / (prec + rec)
        mcc = (tp * tn - fp * fn) / math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        lbl = f"{r[cols16[0]]} {r[cols16[3]]}"
        print(
            f"  {lbl:22s} {int(float(r['Number of features'])):5d} {float(r['AUC(Test)']):6.3f} "
            f"{rec:6.4f} {float(r['Specificity(Test)']):7.4f} {spec_true:7.4f} "
            f"{100*prec:5.2f}% {fp/tp:5.1f} {f1:7.4f} {mcc:7.4f}"
        )

    # Check RF CV precision typo if present
    for _, r in df16.iterrows():
        if str(r[cols16[3]]).strip() == "RF" and int(float(r["Number of features"])) == 15:
            tp_cv, fp_cv = float(r["TP(CV)"]), float(r["FP(CV)"])
            print(f"  Note: RF (15 feats) printed Precision(CV) = {float(r['Precision(CV)']):.4f} vs true TP/(TP+FP) = {tp_cv/(tp_cv+fp_cv):.4f}")

    # =========================================================================
    # 4. Comorbidity pleiotropy, subset attenuation, meds & SD15 circularity
    # =========================================================================
    print("\n=== 4. Comorbidity Overlap, Subset Attenuation, Medications & SD15 Circularity ===")
    for col, label in [
        ("HYP_OR", "Hypothyroidism"), ("HTN_OR", "Hypertension"), ("DEP_OR", "Depression"),
        ("IBS_OR", "IBS"), ("MIG_OR", "Migraine"), ("AST_OR", "Asthma"), ("HAY_OR", "Hay fever"),
    ]:
        v = np.log(df_all[col].values)
        ok = np.isfinite(v)
        rc, _ = stats.pearsonr(np.log(df_all["ME_OR"].values[ok]), v[ok])
        print(f"  ME/CFS vs {label:15s} (249 NMR log OR): r = {rc:+.4f}")

    rows12 = load_rows(paths["43856_2024_669_MOESM12_ESM.xlsx"])
    sub_df = pd.DataFrame(
        [[str(r[0]).strip(), float(r[1])] for r in rows12[3:] if r[0] is not None],
        columns=["Biomarker", "Subset_OR"],
    ).set_index("Biomarker")
    comp = df_all[["ME_OR", "ME_p"]].join(sub_df, how="inner")
    sig_comp = comp[comp["ME_p"] < bonf]
    l_full, l_sub = np.log(sig_comp["ME_OR"]), np.log(sig_comp["Subset_OR"])
    n_att = int((np.abs(l_sub) < np.abs(l_full)).sum())
    med_ratio = float(np.median(l_sub / l_full))
    print(
        f"Lower-comorbidity ME/CFS subset (n=354 vs n=1,194, 168 Bonf markers): "
        f"{n_att}/{len(sig_comp)} ({100*n_att/len(sig_comp):.1f}%) attenuated; median logOR ratio = {med_ratio:.3f} ({100*(1-med_ratio):.1f}% reduction)"
    )

    rows18 = load_rows(paths["43856_2024_669_MOESM18_ESM.xlsx"])
    sd15 = pd.DataFrame(rows18[3:], columns=rows18[2]).dropna(subset=["Biomarker"]).copy()
    for c in ["high_biomarker_or", "high.biomarker_p", "medium_biomarker_or", "medium.biomarker_p", "low_biomarker_or", "low.biomarker_p", "full_biomarker_or", "full_biomarker_p"]:
        sd15[c] = pd.to_numeric(sd15[c], errors="coerce")
    sd15_sig = sd15[sd15["full_biomarker_p"] < bonf]
    r_hi = float(np.median(np.abs(np.log(sd15_sig["high_biomarker_or"])) / np.abs(np.log(sd15_sig["full_biomarker_or"]))))
    r_lo = float(np.median(np.abs(np.log(sd15_sig["low_biomarker_or"])) / np.abs(np.log(sd15_sig["full_biomarker_or"]))))
    print(
        f"SD15 score-percentile stratification (partly circular 9-NMR score): Bonf hits high={int((sd15['high.biomarker_p']<bonf).sum())}, "
        f"med={int((sd15['medium.biomarker_p']<bonf).sum())}, low={int((sd15['low.biomarker_p']<bonf).sum())} "
        f"(low p<0.05={int((sd15['low.biomarker_p']<0.05).sum())}/249); |logOR| ratio high/full={r_hi:.3f}, low/full={r_lo:.3f}"
    )

    rows19 = load_rows(paths["43856_2024_669_MOESM19_ESM.xlsx"])
    print("Medication imbalance (MOESM19 / SD16, ME/CFS vs C2 controls):")
    cur_field = ""
    for r in rows19:
        if r[0] in (6177, 6153):
            cur_field = "Males (6177)" if r[0] == 6177 else "Females (6153)"
        if r[2] in ("Blood pressure medication", "Cholesterol lowering medication"):
            print(f"  {cur_field:15s} {r[2]:32s}: ME/CFS = {r[3]} vs C2 = {r[5]}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
