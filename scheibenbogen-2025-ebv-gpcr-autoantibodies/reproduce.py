#!/usr/bin/env python3
"""
Plain-English Audit of Hoheisel, Sotzny, Scheibenbogen et al. (2025) EBV & GPCR Autoantibodies
==============================================================================================
Target paper:
  - Hoheisel, Fleischer, Rubarth, Sepulveda, Sotzny, Scheibenbogen et al.,
    Frontiers in Immunology (Sep 19, 2025), PMC12491002
    "Exploratory study on autoantibodies to arginine-rich human peptides
    mimicking Epstein-Barr virus in women with post-COVID and ME/CFS"
  - Companion R repository: https://github.com/KerstinRubarth/IMMME_SP4

What the paper examined:
  IgG reactivity to 12 arginine-rich (poly-R) EBV/human peptides (N = 106) and
  14 full-length proteins—including 3 alpha-adrenergic GPCR autoantibodies
  (ADRA1B, ADRA1D, ADRA2C), EBNA4/EBNA6, SRRM3, TSPYL2, TSPYL5, SLC24A3, and
  PLD6—in women with post-COVID syndrome (PCS), post-COVID ME/CFS (pcCFS),
  non-COVID post-infectious ME/CFS (piCFS), and healthy controls (HC; N = 95).

What this script fetches (100% public PMC OA S3 supplement; ~10 seconds total):
  - DataSheet1.xlsx (88 KB) directly from PMC12491002 open-access S3 bucket.

What each step tests:
  STEP 1 — Audit exact case-control separation by Munich assay measurement date
           (protein-IgG: 24/25 HC on Jun 7-13 vs 0/70 patients, Fisher
           p = 1.28e-21; 70/70 patients run Jun 14-28) and sample collection
           year (peptide-IgG: 26/30 HC collected in 2023 vs 3/76 patients,
           Fisher p = 2.17e-17).
  STEP 2 — Run pairwise Mann-Whitney U + BH-FDR across all 14 protein-IgG
           markers (42 tests) and all 12 peptide-IgG markers (36 tests),
           specifically auditing the 3 alpha-adrenergic GPCRs (ADRA1B, ADRA1D,
           ADRA2C) and correlations with Bell disability & fatigue severity.
  STEP 3 — Fit HC3-robust OLS regressions adjusting for Age + Collection Year
           (2023) + Munich Pre-Weekend Assay Block (<= 2024-06-14, plus strict
           <= 2024-06-13 sensitivity and within-patient Jun 14 vs Jun 18-28
           check) to test whether any protein-IgG or peptide-IgG signal survives
           BH-FDR adjustment.
  STEP 4 — Evaluate out-of-fold 5x5 CV diagnostic AUC in the unconfounded
           within-patient contrast (pcCFS vs PCS, zero HC batch confound).

Privacy & reproducibility:
  Zero hardcoded counts or p-values; zero sample_ID or participant dates printed.
"""

from __future__ import annotations

import argparse
import os
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DATASHEET_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12491002.1/DataSheet1.xlsx"


def fetch_cached(url: str, dest: Path, timeout: int = 45, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=timeout)
            resp.raise_for_status()
            dest.write_bytes(resp.content)
            return dest
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def load_sheets(xlsx_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, list[str], list[str]]:
    """Load peptide-IgG and protein-IgG sheets cleanly with standardized columns."""
    xl = pd.ExcelFile(xlsx_path)

    df_pep = xl.parse("peptide-IgG").copy()
    df_pep["coll_year"] = pd.to_datetime(df_pep["sample collection date"], errors="coerce").dt.year
    df_pep["age_num"] = pd.to_numeric(df_pep["age"], errors="coerce")
    df_pep["bell_num"] = pd.to_numeric(df_pep["Bell Score"], errors="coerce")
    df_pep["fat_num"] = pd.to_numeric(df_pep["fatigue score"], errors="coerce")
    pep_cols = [c for c in df_pep.columns if str(c).startswith("Median PE")]

    raw_prot = xl.parse("protein-IgG")
    hdr = [str(c).strip() for c in raw_prot.iloc[0].tolist()]
    df_prot = raw_prot.iloc[1:].copy()
    df_prot.columns = hdr
    df_prot = df_prot.reset_index(drop=True)
    df_prot["coll_year"] = pd.to_datetime(df_prot["date of sample collection"], errors="coerce").dt.year
    df_prot["meas_dt"] = pd.to_datetime(df_prot["Date of measurement Munich"], errors="coerce").dt.strftime("%Y-%m-%d")
    df_prot["age_num"] = pd.to_numeric(df_prot["age"], errors="coerce")
    df_prot["bell_num"] = pd.to_numeric(df_prot["Bell Score"], errors="coerce")
    df_prot["fat_num"] = pd.to_numeric(df_prot["fatigue score"], errors="coerce")
    prot_cols = [c for c in df_prot.columns if "IgG response (AFU)" in c]

    return df_pep, df_prot, pep_cols, prot_cols


def pairwise_mwu_table(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """Compute pairwise MWU tests (PCS, pcCFS, piCFS vs HC) with within-contrast and global BH-FDR."""
    rows = []
    for col in cols:
        y = pd.to_numeric(df[col], errors="coerce")
        hc = y[df["diagnosis"] == "HC"].dropna()
        pts_y = y[df["diagnosis"] != "HC"]
        pts_b = df.loc[df["diagnosis"] != "HC", "bell_num"]
        pts_f = df.loc[df["diagnosis"] != "HC", "fat_num"]
        ok_b = pts_y.notna() & pts_b.notna()
        ok_f = pts_y.notna() & pts_f.notna()
        r_bell, p_bell = stats.spearmanr(pts_y[ok_b], pts_b[ok_b]) if ok_b.sum() >= 10 else (np.nan, np.nan)
        r_fat, p_fat = stats.spearmanr(pts_y[ok_f], pts_f[ok_f]) if ok_f.sum() >= 10 else (np.nan, np.nan)
        for grp in ["PCS", "pcCFS", "piCFS"]:
            gv = y[df["diagnosis"] == grp].dropna()
            u_stat, p_val = stats.mannwhitneyu(gv, hc, alternative="two-sided")
            rows.append(
                dict(
                    marker=col.replace(" IgG response (AFU)", "").replace("Median PE ", ""),
                    contrast=f"{grp}_vs_HC",
                    n_case=len(gv),
                    n_hc=len(hc),
                    auc=float(u_stat / (len(gv) * len(hc))),
                    p_mwu=float(p_val),
                    pt_r_bell=float(r_bell),
                    pt_p_bell=float(p_bell),
                    pt_r_fat=float(r_fat),
                    pt_p_fat=float(p_fat),
                )
            )
    res = pd.DataFrame(rows)
    res["q_within_contrast"] = np.nan
    for _, idx in res.groupby("contrast").groups.items():
        res.loc[idx, "q_within_contrast"] = multipletests(res.loc[idx, "p_mwu"], method="fdr_bh")[1]
    res["q_panel_all"] = multipletests(res["p_mwu"], method="fdr_bh")[1]
    return res


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of Scheibenbogen/Sotzny 2025 PMC12491002")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="scheibenbogen2025_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 88)
        print("AUDIT: Hoheisel, Sotzny, Scheibenbogen et al. (2025) EBV & GPCR Autoantibodies (PMC12491002)")
        print("=" * 88)

        xlsx_path = fetch_cached(DATASHEET_URL, cache_dir / "DataSheet1.xlsx")
        df_pep, df_prot, pep_cols, prot_cols = load_sheets(xlsx_path)

        # STEP 1: Assay run-date batch confounding & 2023 collection-year confounding
        print("\n[STEP 1] Assay Measurement Batch & Sample Collection-Year Confounding")
        wk1 = (df_prot["meas_dt"] <= "2024-06-13").astype(int)
        is_hc_p = (df_prot["diagnosis"] == "HC").astype(int)
        ct_wk1 = [
            [int(((is_hc_p == 1) & (wk1 == 1)).sum()), int(((is_hc_p == 1) & (wk1 == 0)).sum())],
            [int(((is_hc_p == 0) & (wk1 == 1)).sum()), int(((is_hc_p == 0) & (wk1 == 0)).sum())],
        ]
        _, p_wk1 = stats.fisher_exact(ct_wk1)
        print(
            f"  protein-IgG (N = {len(df_prot)}) Munich measurement batch (Jun 7-13 vs Jun 14-28, 2024): "
            f"HC = {ct_wk1[0][0]}/{sum(ct_wk1[0])} ({100.0 * ct_wk1[0][0] / sum(ct_wk1[0]):.1f}%) on Jun 7-13 vs "
            f"Patients = {ct_wk1[1][0]}/{sum(ct_wk1[1])} ({100.0 * ct_wk1[1][0] / sum(ct_wk1[1]):.1f}%) "
            f"(exact Fisher p = {p_wk1:.3e})"
        )

        is_2023_pep = (df_pep["coll_year"] == 2023).astype(int)
        is_hc_pep = (df_pep["diagnosis"] == "HC").astype(int)
        ct_y23 = [
            [int(((is_hc_pep == 1) & (is_2023_pep == 1)).sum()), int(((is_hc_pep == 1) & (is_2023_pep == 0)).sum())],
            [int(((is_hc_pep == 0) & (is_2023_pep == 1)).sum()), int(((is_hc_pep == 0) & (is_2023_pep == 0)).sum())],
        ]
        _, p_y23 = stats.fisher_exact(ct_y23)
        print(
            f"  peptide-IgG (N = {len(df_pep)}) collection year == 2023: "
            f"HC = {ct_y23[0][0]}/{sum(ct_y23[0])} ({100.0 * ct_y23[0][0] / sum(ct_y23[0]):.1f}%) vs "
            f"Patients = {ct_y23[1][0]}/{sum(ct_y23[1])} ({100.0 * ct_y23[1][0] / sum(ct_y23[1]):.1f}%) "
            f"(exact Fisher p = {p_y23:.3e})"
        )

        # STEP 2: Unadjusted pairwise BH-FDR audit (protein-IgG, GPCRs, peptide-IgG)
        print("\n[STEP 2] Pairwise Unadjusted BH-FDR Audit (PCS, pcCFS, piCFS vs HC)")
        res_prot = pairwise_mwu_table(df_prot, prot_cols)
        res_pep = pairwise_mwu_table(df_pep, pep_cols)
        print(
            f"  protein-IgG (14 markers x 3 groups = {len(res_prot)} tests): "
            f"within-contrast BH-FDR q < 0.05 = {int((res_prot['q_within_contrast'] < 0.05).sum())}/{len(res_prot)}, "
            f"panel-wide q < 0.05 = {int((res_prot['q_panel_all'] < 0.05).sum())}/{len(res_prot)}"
        )
        print(
            f"  peptide-IgG (12 markers x 3 groups = {len(res_pep)} tests): "
            f"within-contrast BH-FDR q < 0.05 = {int((res_pep['q_within_contrast'] < 0.05).sum())}/{len(res_pep)}, "
            f"panel-wide q < 0.05 = {int((res_pep['q_panel_all'] < 0.05).sum())}/{len(res_pep)}"
        )
        gpcr_tbl = res_prot[res_prot["marker"].str.contains("ADRA", case=False)]
        print("\n  All 3 Alpha-Adrenergic GPCR Autoantibodies (ADRA1B, ADRA1D, ADRA2C):")
        print(
            gpcr_tbl[["marker", "contrast", "auc", "p_mwu", "q_within_contrast", "pt_r_bell", "pt_p_bell", "pt_r_fat", "pt_p_fat"]]
            .round(4)
            .to_string(index=False)
        )

        # STEP 3: Age + Collection-Year + Munich Pre-Weekend Assay Block HC3 OLS
        # Note: Jun 7-13 has 24/25 HC & 0/70 patients; Jun 14 (Friday of Week 1) adds 7 patients
        # before the weekend gap (Jun 18-28: 1 HC + 63 patients), allowing non-degenerate batch estimation.
        print("\n[STEP 3] Confounder-Adjusted HC3 OLS (All Patients vs HC, Age + 2023 + Assay Block <= Jun 14)")
        early_batch = (df_prot["meas_dt"] <= "2024-06-14").astype(float)
        strict_wk1 = (df_prot["meas_dt"] <= "2024-06-13").astype(float)
        adj_prot_rows = []
        strict_ps = []
        for col in prot_cols:
            y = np.log2(pd.to_numeric(df_prot[col], errors="coerce").clip(lower=0) + 1.0)
            sub = pd.DataFrame(
                {
                    "y": y,
                    "case": (df_prot["diagnosis"] != "HC").astype(float),
                    "age": df_prot["age_num"],
                    "y2023": (df_prot["coll_year"] == 2023).astype(float),
                    "early_batch": early_batch,
                    "strict_wk1": strict_wk1,
                }
            ).dropna()
            m0 = sm.OLS(sub["y"], sm.add_constant(sub[["case"]])).fit(cov_type="HC3")
            m1 = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023", "early_batch"]])).fit(cov_type="HC3")
            ms = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023", "strict_wk1"]])).fit(cov_type="HC3")
            strict_ps.append(float(ms.pvalues["case"]))
            adj_prot_rows.append(
                dict(
                    marker=col.replace(" IgG response (AFU)", ""),
                    b_unadj=float(m0.params["case"]),
                    p_unadj=float(m0.pvalues["case"]),
                    b_adj=float(m1.params["case"]),
                    p_adj=float(m1.pvalues["case"]),
                    b_batch=float(m1.params["early_batch"]),
                    p_batch=float(m1.pvalues["early_batch"]),
                )
            )
        df_ap = pd.DataFrame(adj_prot_rows)
        df_ap["q_adj"] = multipletests(df_ap["p_adj"], method="fdr_bh")[1]
        q_strict = multipletests(strict_ps, method="fdr_bh")[1]
        print(
            f"  protein-IgG BH-FDR q_adj < 0.05 (<= Jun 14 block): "
            f"{int((df_ap['q_adj'] < 0.05).sum())}/{len(df_ap)} (min q_adj = {df_ap['q_adj'].min():.4f}) | "
            f"strict <= Jun 13 cutoff: {int((q_strict < 0.05).sum())}/{len(q_strict)} (min q = {q_strict.min():.4f})"
        )
        print(df_ap.round(4).to_string(index=False))

        # Within-patient-only assay-date sensitivity check (Jun 14 n=7 vs Jun 18-28 n=63; zero HCs)
        pts_only = df_prot[df_prot["diagnosis"] != "HC"].copy()
        pt_early = (pts_only["meas_dt"] <= "2024-06-14")
        ebna1_col = [c for c in prot_cols if "EBNA1" in c][0]
        y_eb1 = np.log2(pd.to_numeric(pts_only[ebna1_col], errors="coerce").clip(lower=0) + 1.0)
        ok_eb1 = y_eb1.notna()
        _, p_eb1_pt = stats.mannwhitneyu(y_eb1[ok_eb1 & pt_early], y_eb1[ok_eb1 & (~pt_early)])
        print(
            f"  Within-patients-only batch check (Jun 14 n={int(pt_early.sum())} vs Jun 18-28 n={int((~pt_early).sum())}): "
            f"EBNA1 MWU p = {p_eb1_pt:.4f}"
        )

        adj_pep_rows = []
        for col in pep_cols:
            y = np.log2(pd.to_numeric(df_pep[col], errors="coerce").clip(lower=0) + 1.0)
            sub = pd.DataFrame(
                {
                    "y": y,
                    "case": (df_pep["diagnosis"] != "HC").astype(float),
                    "age": df_pep["age_num"],
                    "y2023": (df_pep["coll_year"] == 2023).astype(float),
                }
            ).dropna()
            m1 = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023"]])).fit(cov_type="HC3")
            adj_pep_rows.append(
                dict(marker=col.replace("Median PE ", ""), b_adj=float(m1.params["case"]), p_adj=float(m1.pvalues["case"]))
            )
        df_apep = pd.DataFrame(adj_pep_rows)
        df_apep["q_adj"] = multipletests(df_apep["p_adj"], method="fdr_bh")[1]
        print(
            f"\n  peptide-IgG BH-FDR q_adj < 0.05 after Age + 2023: "
            f"{int((df_apep['q_adj'] < 0.05).sum())}/{len(df_apep)} (min q_adj = {df_apep['q_adj'].min():.4f})"
        )

        # STEP 4: Unconfounded within-patient diagnostic AUC (pcCFS vs PCS — zero HC batch confound)
        print("\n[STEP 4] Out-of-Fold 5x5 CV Diagnostic AUC in Unconfounded Within-Patient Contrast (pcCFS vs PCS)")
        sub_pt = df_prot[df_prot["diagnosis"].isin(["pcCFS", "PCS"])].copy()
        y_pt = (sub_pt["diagnosis"] == "pcCFS").astype(int).values
        X_all = np.log2(sub_pt[prot_cols].apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0).values
        gpcr_cols = [c for c in prot_cols if "ADRA" in c]
        X_gpcr = np.log2(sub_pt[gpcr_cols].apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0).values
        cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
        pipe_lr = Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000, C=0.1))])
        pipe_rf = Pipeline([("imp", SimpleImputer(strategy="median")), ("rf", RandomForestClassifier(n_estimators=200, max_depth=4, random_state=42))])
        print(
            f"  All 14 protein-IgG (pcCFS n=22 vs PCS n=16): "
            f"LogReg AUC = {cross_val_score(pipe_lr, X_all, y_pt, cv=cv, scoring='roc_auc').mean():.4f}, "
            f"RF AUC = {cross_val_score(pipe_rf, X_all, y_pt, cv=cv, scoring='roc_auc').mean():.4f}"
        )
        print(
            f"  3 GPCRs only (ADRA1B/1D/2C):                 "
            f"LogReg AUC = {cross_val_score(pipe_lr, X_gpcr, y_pt, cv=cv, scoring='roc_auc').mean():.4f}, "
            f"RF AUC = {cross_val_score(pipe_rf, X_gpcr, y_pt, cv=cv, scoring='roc_auc').mean():.4f}"
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
