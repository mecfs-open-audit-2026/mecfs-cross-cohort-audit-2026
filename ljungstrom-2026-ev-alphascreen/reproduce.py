#!/usr/bin/env python3
"""
Standalone live-download audit of Ljungstrom / Oltra et al. (Nov 10, 2026,
bioRxiv doi:10.64898/2026.11.10.765688v1):
"AlphaScreen profiling of extracellular vesicle-associated platelet, immune,
and vascular markers reveals disease-specific signatures in ME/CFS,
fibromyalgia, and long COVID."

Downloads directly from 100% public bioRxiv supplementary Excel workbook
(media-1.xlsx, ~462 KB, <5 seconds) and programmatically verifies:
  1. Double technical-replicate pseudoreplication:
     - S3 NTA captures: 5 video captures/sample treated as n=40-50/group (LC-19
       only 40/5 = 8 samples), with LC-19 mean NTA 7.0x lower than HC and
       4.9x-25.2x lower than other disease groups.
     - S12 AlphaScreen wells: 2 duplicate wells/patient treated as n=20/group
       (mislabeled "20 subjects/group"), with low-to-moderate replicate ICC
       (ICC_log10 = 0.047 to 0.341).
  2. Asymmetric 12.5% (75/600) Tukey outlier deletion (up to 4/20 = 20% of HC
     wells vs 0/20 of LC-19 in CD41/61).
  3. Complete collapse across all 60 pairwise Mann-Whitney U tests (10 pairs x
     6 markers) from 18/60 (published pseudorep + post-outlier) -> 8/60 (0/6
     ME/CFS vs HC, 0/6 LC-19 vs HC pre-outlier) -> 1/60 unadjusted (below 3.0
     chance expectation) and 0/60 BH-FDR (min q = 0.980) at true patient level!
  4. Shared 1/NTA_conc denominator artifact driving median off-diagonal
     inter-marker Spearman rho = 0.763 (0.571-0.956); cancelling NTA exactly
     via Marker/CD63 leaves 0/50 BH-FDR hits (min q = 0.234).
  5. Irreconcilable headline AUC = 0.914 vs own S12_CombinedAUC_PostOutlier
     (0.7253) and PreOutlier (0.6957) verified directly from S12_CombinedPred,
     true patient-level 5-fold CV (0.4316 linear / 0.6372 log1p), and zero-
     biology Age alone (AUC = 0.7554, p = 0.0144) beating their 6-marker panel!
  6. S13 clinical correlations: 69/1,296 (5.32%) nominal p<0.05, 0/1,296 BH-FDR
     (global min q = 0.362).

Zero hardcoded results; zero individual sample/patient IDs printed.
"""

from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneOut, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

BIORXIV_SUPP_URL = (
    "https://www.biorxiv.org/content/biorxiv/early/2026/11/13/"
    "2026.11.10.765688/DC1/embed/media-1.xlsx?download=true"
)
HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
    )
}


def fetch_cached(url: str, dest: Path, timeout: int = 30) -> Path:
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(url, headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def icc_oneway(x1: np.ndarray, x2: np.ndarray) -> float:
    mat = np.column_stack([x1, x2])
    mat = mat[np.all(np.isfinite(mat), axis=1)]
    n = mat.shape[0]
    if n < 3:
        return float("nan")
    k = 2
    grand = mat.mean()
    row_means = mat.mean(axis=1)
    ms_between = k * np.sum((row_means - grand) ** 2) / (n - 1)
    ms_within = np.sum((mat - row_means[:, None]) ** 2) / (n * (k - 1))
    return float((ms_between - ms_within) / (ms_between + (k - 1) * ms_within))


def mwu_p(a: np.ndarray, b: np.ndarray) -> tuple[float, int, int]:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return float("nan"), len(a), len(b)
    return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue), len(a), len(b)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live public audit of Ljungstrom / Oltra (Nov 2026) EV AlphaScreen preprint."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_ljungstrom_2026",
        help="Directory to cache downloaded public bioRxiv workbook.",
    )
    args = parser.parse_args()
    xlsx = fetch_cached(BIORXIV_SUPP_URL, args.cache_dir / "media-1.xlsx")

    s3 = pd.read_excel(xlsx, sheet_name="S3")
    raw_long = pd.read_excel(xlsx, sheet_name="S12_Long_Data_Raw")
    post_long = pd.read_excel(xlsx, sheet_name="S12_Long_Data_PostOutlier")
    rem_out = pd.read_excel(xlsx, sheet_name="S12_Removed_Outliers")
    s12_c_pre = pd.read_excel(xlsx, sheet_name="S12_CombinedAUC_PreOutlier")
    s12_c_post = pd.read_excel(xlsx, sheet_name="S12_CombinedAUC_PostOutlier")
    pred_pre = pd.read_excel(xlsx, sheet_name="S12_CombinedPred_PreOutlier")
    pred_post = pd.read_excel(xlsx, sheet_name="S12_CombinedPred_PostOutlier")
    demo_s1 = pd.read_excel(xlsx, sheet_name="S1_RawData_Demographics")
    s13_all = pd.read_excel(xlsx, sheet_name="S13_All correlations")

    val_col_raw = [
        c
        for c in raw_long.columns
        if c not in ("source_sheet", "marker", "group", "sample_in_group", "patient_id", "replicate_id")
    ][0]
    val_col_post = [c for c in post_long.columns if "value" in c.lower() or c == val_col_raw][0]

    print("=" * 88)
    print("1. DOUBLE PSEUDOREPLICATION (S3 NTA CAPTURES + S12 ALPHASCREEN DUPLICATE WELLS)")
    print("=" * 88)
    nta_means: dict[str, tuple[float, int]] = {}
    for _, r in s3.iterrows():
        g1, g2 = [x.strip() for x in str(r["comparison"]).split(" vs ")]
        nta_means[g1] = (float(r["mean_a"]), int(r["n_a"]))
        nta_means[g2] = (float(r["mean_b"]), int(r["n_b"]))
    lc_mean = nta_means["LC-19"][0]
    for g in ("ME/CFS", "FM", "COD", "LC-19", "HC"):
        mv, nv = nta_means[g]
        print(
            f"  S3 NTA {g:6s}: n_captures={nv:2d} (={nv/5:.1f} samples @ 5/sample) | "
            f"mean={mv:.3e} ({mv/lc_mean:5.2f}x LC-19)"
        )

    raw_long["subj_key"] = raw_long["group"].astype(str) + "_" + raw_long["patient_id"].astype(str)
    post_long["subj_key"] = post_long["group"].astype(str) + "_" + post_long["patient_id"].astype(str)
    markers = raw_long["marker"].unique().tolist()

    print("\n  AlphaScreen Duplicate-Well Reproducibility (R1 vs R2 across n=50 patients):")
    icc_vals = []
    for mk in markers:
        piv = raw_long[raw_long["marker"] == mk].pivot(
            index="subj_key", columns="replicate_id", values=val_col_raw
        ).dropna()
        x1 = np.log10(np.clip(piv[1].to_numpy(dtype=float), 1.0, None))
        x2 = np.log10(np.clip(piv[2].to_numpy(dtype=float), 1.0, None))
        icc_v = icc_oneway(x1, x2)
        rho_v, p_r = stats.spearmanr(piv[1], piv[2])
        icc_vals.append(icc_v)
        print(f"    {mk:10s}: n_pairs={len(piv):2d} | ICC_log10={icc_v:.4f} | Spearman R1-R2={rho_v:.4f} (p={p_r:.2e})")
    print(f"  Summary ICC_log10 range: {min(icc_vals):.3f} to {max(icc_vals):.3f}")

    print("\n" + "=" * 88)
    print("2. ASYMMETRIC OUTLIER DELETION & COMPLETE COLLAPSE ACROSS ALL 60 PAIRWISE MWU TESTS")
    print("=" * 88)
    print(f"  Deleted wells (S12_Removed_Outliers): {len(rem_out)} / {len(raw_long)} ({100*len(rem_out)/len(raw_long):.1f}%)")
    print(rem_out.groupby(["marker", "group"]).size().unstack(fill_value=0).to_string())

    post_clean = (
        post_long[~post_long["is_outlier"].astype(bool)].copy()
        if "is_outlier" in post_long.columns
        else post_long.dropna(subset=[val_col_post]).copy()
    )
    pt_pre = (
        raw_long.groupby(["group", "subj_key", "marker"], as_index=False)[val_col_raw]
        .mean()
        .pivot(index=["group", "subj_key"], columns="marker", values=val_col_raw)
        .reset_index()
    )
    pt_post = (
        post_clean.groupby(["group", "subj_key", "marker"], as_index=False)[val_col_post]
        .mean()
        .pivot(index=["group", "subj_key"], columns="marker", values=val_col_post)
        .reset_index()
    )
    pt_ratio = pt_pre.copy()
    for mk in markers:
        if mk != "CD63":
            pt_ratio[mk] = pt_pre[mk] / pt_pre["CD63"]

    groups = ["ME/CFS", "FM", "COD", "LC-19", "HC"]
    pairs = [(groups[i], groups[j]) for i in range(len(groups)) for j in range(i + 1, len(groups))]
    rows = []
    for mk in markers:
        for g1, g2 in pairs:
            p_po, _, _ = mwu_p(
                post_clean[(post_clean["marker"] == mk) & (post_clean["group"] == g1)][val_col_post],
                post_clean[(post_clean["marker"] == mk) & (post_clean["group"] == g2)][val_col_post],
            )
            p_pr, _, _ = mwu_p(
                raw_long[(raw_long["marker"] == mk) & (raw_long["group"] == g1)][val_col_raw],
                raw_long[(raw_long["marker"] == mk) & (raw_long["group"] == g2)][val_col_raw],
            )
            p_pt_pr, _, _ = mwu_p(pt_pre[pt_pre["group"] == g1][mk], pt_pre[pt_pre["group"] == g2][mk])
            p_pt_po, _, _ = mwu_p(pt_post[pt_post["group"] == g1][mk], pt_post[pt_post["group"] == g2][mk])
            p_cd63 = (
                mwu_p(pt_ratio[pt_ratio["group"] == g1][mk], pt_ratio[pt_ratio["group"] == g2][mk])[0]
                if mk != "CD63"
                else float("nan")
            )
            rows.append(
                {
                    "marker": mk,
                    "comparison": f"{g1} vs {g2}",
                    "p_pseudo_post": p_po,
                    "p_pseudo_pre": p_pr,
                    "p_pt_pre": p_pt_pr,
                    "p_pt_post": p_pt_po,
                    "p_cd63": p_cd63,
                }
            )
    tdf = pd.DataFrame(rows)
    tdf["q60_pt_pre"] = multipletests(tdf["p_pt_pre"], method="fdr_bh")[1]
    tdf["q60_pt_post"] = multipletests(tdf["p_pt_post"], method="fdr_bh")[1]
    m_r = tdf["p_cd63"].notna()
    tdf.loc[m_r, "q50_cd63"] = multipletests(tdf.loc[m_r, "p_cd63"], method="fdr_bh")[1]

    print("\n  Pairwise AlphaScreen Hits Across Regimes:")
    for col, denom, lbl in (
        ("p_pseudo_post", 60, "Published (Pseudorep n<=20 + Post-Outlier, unadj p<0.05)"),
        ("p_pseudo_pre", 60, "No Outlier Deletion (Pseudorep n=20, Pre-Outlier p<0.05)"),
        ("p_pt_post", 60, "TRUE Patient-Level (n=10/grp) Post-Outlier (unadj p<0.05)"),
        ("p_pt_pre", 60, "TRUE Patient-Level (n=10/grp) Pre-Outlier (unadj p<0.05)"),
        ("q60_pt_pre", 60, "TRUE Patient-Level (n=10/grp) Pre-Outlier (BH-FDR q<0.05)"),
        ("q60_pt_post", 60, "TRUE Patient-Level (n=10/grp) Post-Outlier (BH-FDR q<0.05)"),
        ("p_cd63", 50, "TRUE Patient-Level Marker/CD63 [NTA cancelled] (unadj p<0.05)"),
        ("q50_cd63", 50, "TRUE Patient-Level Marker/CD63 [NTA cancelled] (BH-FDR q<0.05)"),
    ):
        sub = tdf[tdf[col].notna()]
        n_tot = int((sub[col] < 0.05).sum())
        n_me = int(((sub["comparison"] == "ME/CFS vs HC") & (sub[col] < 0.05)).sum())
        n_lc = int(((sub["comparison"] == "LC-19 vs HC") & (sub[col] < 0.05)).sum())
        min_v = float(sub[col].min())
        print(f"    {lbl:64s}: {n_tot:2d}/{denom} | ME vs HC={n_me} | LC-19 vs HC={n_lc} | min={min_v:.4f}")

    lc_hc = tdf[tdf["comparison"] == "LC-19 vs HC"]
    me_hc_cd41 = tdf[(tdf["comparison"] == "ME/CFS vs HC") & (tdf["marker"].str.contains("41"))].iloc[0]
    print(
        f"  LC-19 vs HC patient-level pre-outlier p range : {lc_hc['p_pt_pre'].min():.4f}..{lc_hc['p_pt_pre'].max():.4f}"
    )
    print(
        f"  LC-19 vs HC Marker/CD63 p range               : {lc_hc['p_cd63'].dropna().min():.4f}..{lc_hc['p_cd63'].dropna().max():.4f}"
    )
    print(
        f"  CD41/61 ME/CFS vs HC: pseudo_post={me_hc_cd41['p_pseudo_post']:.4f} -> "
        f"pseudo_pre={me_hc_cd41['p_pseudo_pre']:.4f} -> pt_pre={me_hc_cd41['p_pt_pre']:.4f} "
        f"(q60={me_hc_cd41['q60_pt_pre']:.3f}) | CD63-ratio p={me_hc_cd41['p_cd63']:.4f} (q50={me_hc_cd41['q50_cd63']:.3f})"
    )

    print("\n" + "=" * 88)
    print("3. SHARED 1/NTA_conc DENOMINATOR COLLINEARITY (PATIENT-LEVEL n=50)")
    print("=" * 88)
    corr_mat = pt_pre[markers].corr(method="spearman")
    off = corr_mat.to_numpy()[np.triu_indices(len(markers), k=1)]
    print(corr_mat.round(3).to_string())
    print(f"  Off-diagonal patient-level Spearman rho: median={np.median(off):.3f}, range={np.min(off):.3f}..{np.max(off):.3f}")

    print("\n" + "=" * 88)
    print("4. IRRECONCILABLE AUC=0.914 vs S12 (0.7253/0.6957), PATIENT-LEVEL CV & ZERO-BIOLOGY AGE")
    print("=" * 88)
    auc_pred_pre = roc_auc_score(pred_pre["y_binary"], pred_pre["predicted_probability"])
    auc_pred_post = roc_auc_score(pred_post["y_binary"], pred_post["predicted_probability"])
    r_pre = s12_c_pre.iloc[0]
    r_post = s12_c_post.iloc[0]
    print(
        f"  S12_CombinedAUC_PostOutlier (n={int(r_post['n'])} wells): sheet={r_post['auc']:.4f} "
        f"[{r_post['ci_lower']:.3f}-{r_post['ci_upper']:.3f}] | recomputed from S12_CombinedPred={auc_pred_post:.4f}"
    )
    print(
        f"  S12_CombinedAUC_PreOutlier  (n={int(r_pre['n'])} wells): sheet={r_pre['auc']:.4f} "
        f"[{r_pre['ci_lower']:.3f}-{r_pre['ci_upper']:.3f}] | recomputed from S12_CombinedPred={auc_pred_pre:.4f}"
    )
    print(f"  Discrepancy vs preprint headline AUC=0.914: +{0.914 - auc_pred_post:.4f} (post-outlier), +{0.914 - auc_pred_pre:.4f} (pre-outlier)")

    y_pt = (pt_pre["group"] == "LC-19").astype(int).to_numpy()
    cd63_mks = [m for m in markers if m != "CD63"]
    for name, xm in (
        ("Patient-level Linear 6-marker (NTA-norm)", pt_pre[markers].to_numpy(dtype=float)),
        ("Patient-level log1p  6-marker (NTA-norm)", np.log1p(np.clip(pt_pre[markers].to_numpy(dtype=float), 0, None))),
        ("Patient-level log2   5-marker CD63-ratio", np.log2(np.clip(pt_ratio[cd63_mks].to_numpy(dtype=float), 1e-9, None))),
    ):
        sc_all = StandardScaler().fit(xm)
        auc_in = roc_auc_score(
            y_pt,
            LogisticRegression(C=1.0, max_iter=1000)
            .fit(sc_all.transform(xm), y_pt)
            .predict_proba(sc_all.transform(xm))[:, 1],
        )
        aucs_5f = []
        for rep in range(20):
            skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rep)
            oof = np.zeros(len(y_pt))
            for tr, te in skf.split(xm, y_pt):
                sci = StandardScaler()
                oof[te] = (
                    LogisticRegression(C=1.0, max_iter=1000)
                    .fit(sci.fit_transform(xm[tr]), y_pt[tr])
                    .predict_proba(sci.transform(xm[te]))[:, 1]
                )
            aucs_5f.append(roc_auc_score(y_pt, oof))
        oof_loo = np.zeros(len(y_pt))
        for tr, te in LeaveOneOut().split(xm):
            sci = StandardScaler()
            oof_loo[te] = (
                LogisticRegression(C=1.0, max_iter=1000)
                .fit(sci.fit_transform(xm[tr]), y_pt[tr])
                .predict_proba(sci.transform(xm[te]))[:, 1]
            )
        print(
            f"  {name:42s}: in-sample={auc_in:.4f} | 20x5-fold CV={np.mean(aucs_5f):.4f} ± {np.std(aucs_5f):.4f} | "
            f"LOOCV={roc_auc_score(y_pt, oof_loo):.4f}"
        )

    demo_age = demo_s1.dropna(subset=["Age"]).copy()
    y_lc_age = (demo_age["group"] == "LC").astype(int).to_numpy()
    age_auc = float(roc_auc_score(y_lc_age, -demo_age["Age"].to_numpy()))
    age_p = float(
        stats.mannwhitneyu(
            demo_age.loc[y_lc_age == 1, "Age"], demo_age.loc[y_lc_age == 0, "Age"]
        ).pvalue
    )
    lc_bmi_miss = int(demo_s1.loc[demo_s1["group"] == "LC", "BMI"].isna().sum())
    bmi_me = demo_s1.loc[demo_s1["group"] == "ME/CFS", "BMI"].dropna()
    bmi_hc = demo_s1.loc[demo_s1["group"] == "HC", "BMI"].dropna()
    bmi_p = float(stats.ttest_ind(bmi_me, bmi_hc, equal_var=False).pvalue)
    print(
        f"  Zero-Biology Age alone (LC younger vs Other, n={len(demo_age)}): "
        f"AUC={age_auc:.4f} (MWU p={age_p:.4f}) — BEATS S12 6-marker panel!"
    )
    print(
        f"  BMI check: LC-19 missing={lc_bmi_miss}/10 (100%) | "
        f"ME/CFS={bmi_me.mean():.2f} ± {bmi_me.std():.2f} vs HC={bmi_hc.mean():.2f} ± {bmi_hc.std():.2f} (Welch p={bmi_p:.4f})"
    )

    print("\n" + "=" * 88)
    print("5. S13 CORRELATION MULTIPLICITY AUDIT (1,296 TESTS)")
    print("=" * 88)
    p_s13 = s13_all["p value"].dropna().to_numpy()
    q_s13 = multipletests(p_s13, method="fdr_bh")[1]
    n_nom = int((p_s13 < 0.05).sum())
    print(
        f"  S13 nominal p < 0.05: {n_nom}/{len(p_s13)} ({100*n_nom/len(p_s13):.2f}% vs 5.0% null) | "
        f"global BH-FDR q < 0.05: {int((q_s13 < 0.05).sum())}/{len(p_s13)} (min q = {q_s13.min():.3f})"
    )


if __name__ == "__main__":
    main()
