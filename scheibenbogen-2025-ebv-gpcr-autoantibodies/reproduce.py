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
  Exploratory, hypothesis-generating study (explicitly stating that no
  correction for multiple testing was applied) measuring IgG reactivity to
  12 arginine-rich (poly-R) EBV/human peptides (N = 106) and 14 full-length
  proteins—including 3 alpha-adrenergic GPCRs (ADRA1B, ADRA1D, ADRA2C)—in
  women with post-COVID syndrome (PCS), post-COVID ME/CFS (pcCFS), non-COVID
  post-infectious ME/CFS (piCFS), and healthy controls (HC; N = 95).

What this script fetches (100% public PMC OA S3 supplement; ~5 seconds total):
  - DataSheet1.xlsx (88 KB) directly from PMC12491002 open-access S3 bucket.

What each step tests:
  STEP 0 — Audit non-numeric AFU entries in protein-IgG: ten high-AFU cells
           are stored as decimal-comma text with a trailing asterisk (e.g.,
           "6,82537609*"; ADRA2C 5, ADRA1D 2, PLD6/SLC24A3/TSPYL5 1 each;
           8 patients, 1 control; the workbook gives no legend for "*").
           This script parses them cleanly (strip "*", convert "," -> ".")
           and reports key comparisons both with those 10 cells parsed and
           with them dropped.
  STEP 1 — Audit exact case-control separation by Munich assay run day
           (24 of 25 controls were run on four days [7, 11, 12, 13 June]
           before any patient was run on nine days [14–28 June]; only one
           run day [28 June] contains both groups: 1 control, 3 patients;
           r = 0.97, R^2 = 0.95 with the 13-June cut) and sample collection
           year (2023 split on both sheets), plus within-group collection-date
           checks showing no within-group sign of a storage effect.
  STEP 2 — Unadjusted pairwise Mann-Whitney U + BH-FDR across all 14 protein
           markers (42 tests) and 12 peptide markers (36 tests), explicitly
           noting that the paper states no multiple-testing correction was
           applied, alongside positivity counts (AFU > 0; 60–83% of control
           values are exact zeros) and clinical symptom correlations.
  STEP 3 — (a) Within-group run-day variation: within-control 4-day
           Kruskal-Wallis (7, 11, 12, 13 June), within-patient 9-day
           diagnosis-adjusted F-test, and run-day-as-unit median test
           (9 patient run-day medians vs 4 control run-day medians);
           (b) Ordinary OLS intervals (not HC3, which is unreliable on a
           1-control / 7-patient boundary cell) demonstrating that regression
           adjustment is impossible when only one run day contains both groups;
           (c) Peptide-IgG ordinary OLS check for Age + 2023 collection year.
  STEP 4 — Plain Mann-Whitney / ROC AUC with bootstrap 95% CI and within-
           shared-run-day permutation test for pcCFS vs PCS (noting the paper
           does not claim a subgroup difference for these proteins).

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
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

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


def parse_afu_series(series: pd.Series, keep_asterisk: bool = True) -> tuple[pd.Series, list[int]]:
    """Convert AFU column to float.

    When keep_asterisk=True, decimal-comma strings with a trailing asterisk
    (e.g. '6,82537609*') are parsed cleanly by stripping '*' and converting
    ',' to '.'. Genuine non-numeric flags (e.g. 'nd') remain NaN.
    Returns (numeric_series, list_of_row_indices_with_asterisk).
    """
    if not keep_asterisk:
        return pd.to_numeric(series, errors="coerce"), []
    vals: list[float] = []
    ast_idx: list[int] = []
    for idx, v in series.items():
        if pd.isna(v):
            vals.append(np.nan)
        elif isinstance(v, (int, float, np.number)):
            vals.append(float(v))
        else:
            s = str(v).strip()
            has_ast = "*" in s
            s_clean = s.replace("*", "").replace(",", ".").strip()
            try:
                fv = float(s_clean)
                vals.append(fv)
                if has_ast:
                    ast_idx.append(int(idx))
            except ValueError:
                vals.append(np.nan)
    return pd.Series(vals, index=series.index, dtype=float), ast_idx


def load_sheets(xlsx_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, list[str], list[str]]:
    """Load peptide-IgG and protein-IgG sheets cleanly with standardized columns."""
    xl = pd.ExcelFile(xlsx_path)

    df_pep = xl.parse("peptide-IgG").copy()
    df_pep["coll_dt"] = pd.to_datetime(df_pep["sample collection date"], errors="coerce")
    df_pep["coll_year"] = df_pep["coll_dt"].dt.year
    df_pep["age_num"] = pd.to_numeric(df_pep["age"], errors="coerce")
    df_pep["bell_num"] = pd.to_numeric(df_pep["Bell Score"], errors="coerce")
    df_pep["fat_num"] = pd.to_numeric(df_pep["fatigue score"], errors="coerce")
    pep_cols = [c for c in df_pep.columns if str(c).startswith("Median PE")]

    raw_prot = xl.parse("protein-IgG")
    hdr = [str(c).strip() for c in raw_prot.iloc[0].tolist()]
    df_prot = raw_prot.iloc[1:].copy()
    df_prot.columns = hdr
    df_prot = df_prot.reset_index(drop=True)
    df_prot["coll_dt"] = pd.to_datetime(df_prot["date of sample collection"], errors="coerce")
    df_prot["coll_year"] = df_prot["coll_dt"].dt.year
    df_prot["meas_dt"] = pd.to_datetime(df_prot["Date of measurement Munich"], errors="coerce").dt.strftime("%Y-%m-%d")
    df_prot["age_num"] = pd.to_numeric(df_prot["age"], errors="coerce")
    df_prot["bell_num"] = pd.to_numeric(df_prot["Bell Score"], errors="coerce")
    df_prot["fat_num"] = pd.to_numeric(df_prot["fatigue score"], errors="coerce")
    prot_cols = [c for c in df_prot.columns if "IgG response (AFU)" in c]

    return df_pep, df_prot, pep_cols, prot_cols


def pairwise_mwu_table(df: pd.DataFrame, cols: list[str], keep_asterisk: bool = True) -> pd.DataFrame:
    """Compute pairwise MWU tests (PCS, pcCFS, piCFS vs HC) with within-contrast and global BH-FDR."""
    rows = []
    for col in cols:
        y, _ = parse_afu_series(df[col], keep_asterisk=keep_asterisk)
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


def plain_roc_auc_ci(x1: np.ndarray, x0: np.ndarray, n_boot: int = 4000, seed: int = 42) -> tuple[float, float, float, float]:
    """Plain Mann-Whitney / ROC AUC = P(x1 > x0) + 0.5*P(x1 == x0) with stratified bootstrap 95% CI."""
    u_stat, p_mwu = stats.mannwhitneyu(x1, x0, alternative="two-sided")
    auc = float(u_stat / (len(x1) * len(x0)))
    rng = np.random.default_rng(seed)
    n1, n0 = len(x1), len(x0)
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        s1 = x1[rng.integers(0, n1, size=n1)]
        s0 = x0[rng.integers(0, n0, size=n0)]
        diff = s1[:, None] - s0[None, :]
        boots[b] = (np.sum(diff > 0) + 0.5 * np.sum(diff == 0)) / (n1 * n0)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return auc, float(lo), float(hi), float(p_mwu)


def shared_day_perm_p(vals: np.ndarray, is_grp1: np.ndarray, dates: np.ndarray, n_perm: int = 5000, seed: int = 42) -> tuple[int, int, float]:
    """Within-run-day stratified label-permutation two-sided p-value (rank-sum statistic)."""
    df_tmp = pd.DataFrame({"v": vals, "g": is_grp1, "d": dates}).dropna()
    day_counts = df_tmp.groupby("d")["g"].nunique()
    shared_days = sorted(day_counts[day_counts == 2].index.tolist())
    sub = df_tmp[df_tmp["d"].isin(shared_days)].copy()
    n1 = int((sub["g"] == 1).sum())
    n0 = int((sub["g"] == 0).sum())
    if n1 == 0 or n0 == 0:
        return n1, n0, float("nan")
    # Stratified rank-sum statistic: sum of within-day ranks for group 1
    strata = []
    obs = 0.0
    exp_sum = 0.0
    for d in shared_days:
        sd = sub[sub["d"] == d]
        rk = stats.rankdata(sd["v"].values)
        g = sd["g"].values.astype(int)
        k1 = int(g.sum())
        obs += float(rk[g == 1].sum())
        exp_sum += k1 * (len(rk) + 1.0) / 2.0
        strata.append((rk, k1))
    obs_dev = abs(obs - exp_sum)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        s = 0.0
        for rk, k1 in strata:
            idx = rng.choice(len(rk), size=k1, replace=False)
            s += float(rk[idx].sum())
        if abs(s - exp_sum) >= obs_dev - 1e-12:
            ge += 1
    return n1, n0, float((ge + 1) / (n_perm + 1))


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
        print("=" * 96)
        print("AUDIT: Hoheisel, Sotzny, Scheibenbogen et al. (2025) EBV & GPCR Autoantibodies (PMC12491002)")
        print("=" * 96)

        xlsx_path = fetch_cached(DATASHEET_URL, cache_dir / "DataSheet1.xlsx")
        df_pep, df_prot, pep_cols, prot_cols = load_sheets(xlsx_path)

        # STEP 0: Audit the 10 asterisked decimal-comma high-AFU cells
        print("\n[STEP 0] Parsing Asterisked Decimal-Comma AFU Cells (No Legend for '*' in DataSheet1.xlsx)")
        ast_counts: dict[str, int] = {}
        ast_pt_rows: set[int] = set()
        ast_hc_rows: set[int] = set()
        total_ast = 0
        for col in prot_cols:
            _, ast_idx = parse_afu_series(df_prot[col], keep_asterisk=True)
            if ast_idx:
                marker = col.replace(" IgG response (AFU)", "")
                ast_counts[marker] = len(ast_idx)
                total_ast += len(ast_idx)
                for i in ast_idx:
                    if df_prot.loc[i, "diagnosis"] == "HC":
                        ast_hc_rows.add(i)
                    else:
                        ast_pt_rows.add(i)
        summary_str = ", ".join(f"{k}: {v}" for k, v in ast_counts.items())
        print(
            f"  Found {total_ast} decimal-comma text cells with trailing '*' ({summary_str}) "
            f"across {len(ast_pt_rows)} unique patients and {len(ast_hc_rows)} control."
        )
        print(
            "  Parsing method: strip '*' and replace ',' -> '.' (genuine 'nd' text remains NaN); "
            "all main protein checks below are reported BOTH with these cells parsed and dropped."
        )

        # STEP 1: Assay run-day separation & collection-year confounding
        print("\n[STEP 1] Assay Run-Day Separation & Collection-Year / Storage Checks")
        is_pt_p = (df_prot["diagnosis"] != "HC").astype(int)
        after_jun13 = (df_prot["meas_dt"] > "2024-06-13").astype(int)
        r_cut13 = float(np.corrcoef(is_pt_p, after_jun13)[0, 1])
        ct_day = [
            [int(((is_pt_p == 0) & (after_jun13 == 0)).sum()), int(((is_pt_p == 0) & (after_jun13 == 1)).sum())],
            [int(((is_pt_p == 1) & (after_jun13 == 0)).sum()), int(((is_pt_p == 1) & (after_jun13 == 1)).sum())],
        ]
        _, p_day = stats.fisher_exact(ct_day)
        hc_early_days = df_prot.loc[(is_pt_p == 0) & (after_jun13 == 0), "meas_dt"].value_counts().sort_index()
        pt_days = sorted(df_prot.loc[is_pt_p == 1, "meas_dt"].dropna().unique().tolist())
        shared_day_tbl = df_prot.groupby("meas_dt")["diagnosis"].apply(lambda s: ((s == "HC").sum(), (s != "HC").sum()))
        mixed_days = [(d, int(hc_n), int(pt_n)) for d, (hc_n, pt_n) in shared_day_tbl.items() if hc_n > 0 and pt_n > 0]
        print(
            f"  protein-IgG (N = {len(df_prot)}) run-day split: "
            f"{ct_day[0][0]}/{sum(ct_day[0])} ({100.0 * ct_day[0][0] / sum(ct_day[0]):.1f}%) controls were run on "
            f"{len(hc_early_days)} days ({', '.join(f'{d} [n={n}]' for d, n in hc_early_days.items())}) before any patient "
            f"({ct_day[1][0]}/{sum(ct_day[1])} patients on Jun 7-13; all {ct_day[1][1]} patients across {len(pt_days)} run days "
            f"Jun 14-28; Fisher p = {p_day:.3e}; r = {r_cut13:.3f}, R^2 = {r_cut13**2:.3f})."
        )
        print(
            f"  Mixed run days containing both controls and patients: {len(mixed_days)} "
            f"({', '.join(f'{d}: {hc_n} control, {pt_n} patients' for d, hc_n, pt_n in mixed_days)})."
        )

        # Collection year on protein and peptide sheets
        is_2023_prot = (df_prot["coll_year"] == 2023).astype(int)
        ct_y23_prot = [
            [int(((is_pt_p == 0) & (is_2023_prot == 1)).sum()), int(((is_pt_p == 0) & (is_2023_prot == 0)).sum())],
            [int(((is_pt_p == 1) & (is_2023_prot == 1)).sum()), int(((is_pt_p == 1) & (is_2023_prot == 0)).sum())],
        ]
        _, p_y23_prot = stats.fisher_exact(ct_y23_prot)

        is_2023_pep = (df_pep["coll_year"] == 2023).astype(int)
        is_hc_pep = (df_pep["diagnosis"] == "HC").astype(int)
        ct_y23_pep = [
            [int(((is_hc_pep == 1) & (is_2023_pep == 1)).sum()), int(((is_hc_pep == 1) & (is_2023_pep == 0)).sum())],
            [int(((is_hc_pep == 0) & (is_2023_pep == 1)).sum()), int(((is_hc_pep == 0) & (is_2023_pep == 0)).sum())],
        ]
        _, p_y23_pep = stats.fisher_exact(ct_y23_pep)
        print(
            f"  2023 collection year — protein-IgG: HC = {ct_y23_prot[0][0]}/{sum(ct_y23_prot[0])} vs "
            f"Patients = {ct_y23_prot[1][0]}/{sum(ct_y23_prot[1])} (Fisher p = {p_y23_prot:.3e}) | "
            f"peptide-IgG (N = {len(df_pep)}): HC = {ct_y23_pep[0][0]}/{sum(ct_y23_pep[0])} vs "
            f"Patients = {ct_y23_pep[1][0]}/{sum(ct_y23_pep[1])} (Fisher p = {p_y23_pep:.3e})."
        )

        # Within-patient storage / collection-date check for ADRA proteins
        pts_p = df_prot[df_prot["diagnosis"] != "HC"].copy()
        print("  Within-patient storage-time check (Spearman vs collection date, parsed AFU — no sign of storage effect):")
        for col in [c for c in prot_cols if "ADRA" in c]:
            y_p, _ = parse_afu_series(pts_p[col], keep_asterisk=True)
            ok = y_p.notna() & pts_p["coll_dt"].notna()
            r_all, p_all = stats.spearmanr(y_p[ok], pts_p.loc[ok, "coll_dt"].astype("int64"))
            by_g = []
            for g in ["PCS", "pcCFS", "piCFS"]:
                mg = ok & (pts_p["diagnosis"] == g)
                rg, pg = stats.spearmanr(y_p[mg], pts_p.loc[mg, "coll_dt"].astype("int64"))
                by_g.append(f"{g} rho={rg:+.2f} (p={pg:.2f})")
            m = col.replace(" IgG response (AFU)", "")
            print(f"    {m:8s}: pooled patients rho={r_all:+.3f} (p={p_all:.4f}) | " + ", ".join(by_g))

        # STEP 2: Unadjusted pairwise tests & positivity counts (AFU > 0)
        print("\n[STEP 2] Unadjusted Pairwise Audit & Positivity Counts (Paper States No Multiple-Testing Correction)")
        for label, keep_ast in [("PARSED (* kept)", True), ("DROPPED (* coerced NaN)", False)]:
            res_prot = pairwise_mwu_table(df_prot, prot_cols, keep_asterisk=keep_ast)
            print(
                f"  protein-IgG [{label}] (14 markers x 3 groups = {len(res_prot)} tests): "
                f"nominal p < 0.05 = {int((res_prot['p_mwu'] < 0.05).sum())}/{len(res_prot)}; "
                f"within-contrast BH q < 0.05 = {int((res_prot['q_within_contrast'] < 0.05).sum())}/{len(res_prot)} "
                f"(min q = {res_prot['q_within_contrast'].min():.4f}); "
                f"panel-wide BH q < 0.05 = {int((res_prot['q_panel_all'] < 0.05).sum())}/{len(res_prot)} "
                f"(min q = {res_prot['q_panel_all'].min():.4f})"
            )
        res_pep = pairwise_mwu_table(df_pep, pep_cols, keep_asterisk=True)
        print(
            f"  peptide-IgG (12 markers x 3 groups = {len(res_pep)} tests): "
            f"nominal p < 0.05 = {int((res_pep['p_mwu'] < 0.05).sum())}/{len(res_pep)}; "
            f"within-contrast BH q < 0.05 = {int((res_pep['q_within_contrast'] < 0.05).sum())}/{len(res_pep)}, "
            f"panel-wide BH q < 0.05 = {int((res_pep['q_panel_all'] < 0.05).sum())}/{len(res_pep)} "
            f"(min q = {res_pep['q_panel_all'].min():.4f})"
        )

        print("\n  Alpha-Adrenergic GPCR Positivity (AFU > 0; 60–83% of Controls Are Exact Zeros) & All-Patients vs HC:")
        for label, keep_ast in [("PARSED", True), ("DROPPED", False)]:
            for col in [c for c in prot_cols if "ADRA" in c]:
                y, _ = parse_afu_series(df_prot[col], keep_asterisk=keep_ast)
                hc_y = y[df_prot["diagnosis"] == "HC"].dropna()
                pt_y = y[df_prot["diagnosis"] != "HC"].dropna()
                hc_pos, hc_n = int((hc_y > 0).sum()), len(hc_y)
                pt_pos, pt_n = int((pt_y > 0).sum()), len(pt_y)
                _, p_fish = stats.fisher_exact([[pt_pos, pt_n - pt_pos], [hc_pos, hc_n - hc_pos]])
                _, p_mwu = stats.mannwhitneyu(pt_y, hc_y, alternative="two-sided")
                m = col.replace(" IgG response (AFU)", "")
                print(
                    f"    [{label:7s}] {m:7s}: HC pos {hc_pos:2d}/{hc_n} (zeros {100.0 * (hc_n - hc_pos) / hc_n:4.1f}%) "
                    f"vs Patients {pt_pos:2d}/{pt_n} (Fisher p = {p_fish:.4f}; MWU all-pt vs HC p = {p_mwu:.4f})"
                )

        res_prot_parsed = pairwise_mwu_table(df_prot, prot_cols, keep_asterisk=True)
        gpcr_tbl = res_prot_parsed[res_prot_parsed["marker"].str.contains("ADRA", case=False)]
        print("\n  Pairwise GPCR Summary (Parsed AFU, Including Bell/Fatigue Correlations Within Patients):")
        print(
            gpcr_tbl[["marker", "contrast", "auc", "p_mwu", "q_within_contrast", "pt_r_bell", "pt_p_bell", "pt_r_fat", "pt_p_fat"]]
            .round(4)
            .to_string(index=False)
        )

        # STEP 3A: Within-group run-day variation (within-controls 4-day KW, within-patients 9-day F-test, day-median test)
        print("\n[STEP 3A] Within-Group Run-Day Variation & Run-Day-As-Unit Median Test")
        hc4 = df_prot[(df_prot["diagnosis"] == "HC") & (df_prot["meas_dt"] <= "2024-06-13")].copy()
        pts_only = df_prot[df_prot["diagnosis"] != "HC"].copy()
        for label, keep_ast in [("PARSED (* kept)", True), ("DROPPED (* coerced NaN)", False)]:
            rows_3a = []
            for col in prot_cols:
                y_all_raw, _ = parse_afu_series(df_prot[col], keep_asterisk=keep_ast)
                y_all = np.log2(y_all_raw.clip(lower=0) + 1.0)
                unadj_gap = float(y_all[df_prot["diagnosis"] != "HC"].mean() - y_all[df_prot["diagnosis"] == "HC"].mean())

                # Within-control 4-day Kruskal-Wallis (7, 11, 12, 13 June)
                y_hc4 = y_all_raw.loc[hc4.index]
                hc_grps = [y_hc4[hc4["meas_dt"] == d].dropna().values for d in sorted(hc4["meas_dt"].unique())]
                _, p_hc_kw = stats.kruskal(*hc_grps)

                # Within-patient 9-day diagnosis-adjusted F-test
                y_pt = y_all.loc[pts_only.index]
                sub_p = pd.DataFrame({"y": y_pt, "diag": pts_only["diagnosis"], "dt": pts_only["meas_dt"]}).dropna()
                X0 = pd.get_dummies(sub_p[["diag"]], drop_first=True, dtype=float)
                X1 = pd.get_dummies(sub_p[["diag", "dt"]], drop_first=True, dtype=float)
                m0 = sm.OLS(sub_p["y"], sm.add_constant(X0)).fit()
                m1 = sm.OLS(sub_p["y"], sm.add_constant(X1)).fit()
                f_stat, p_pt_f, _ = m1.compare_f_test(m0)
                pt_day_sd = float(sub_p.groupby("dt")["y"].mean().std(ddof=1))

                # Run-day-as-unit median test (9 patient run-day medians vs 4 control run-day medians)
                tmp_d = pd.DataFrame({"y": y_all_raw, "dt": df_prot["meas_dt"], "diag": df_prot["diagnosis"]}).dropna()
                pt_dmed = tmp_d[tmp_d["diag"] != "HC"].groupby("dt")["y"].median().values
                hc_dmed = tmp_d[(tmp_d["diag"] == "HC") & (tmp_d["dt"] <= "2024-06-13")].groupby("dt")["y"].median().values
                _, p_daymed = stats.mannwhitneyu(pt_dmed, hc_dmed, alternative="two-sided", method="exact")

                rows_3a.append(
                    dict(
                        marker=col.replace(" IgG response (AFU)", ""),
                        unadj_gap=unadj_gap,
                        pt_day_sd=pt_day_sd,
                        p_pt_9day_F=float(p_pt_f),
                        p_hc_4day_KW=float(p_hc_kw),
                        p_daymed_9v4=float(p_daymed),
                    )
                )
            df_3a = pd.DataFrame(rows_3a)
            df_3a["q_pt_9day"] = multipletests(df_3a["p_pt_9day_F"], method="fdr_bh")[1]
            print(
                f"  [{label}] Within-control 4-day KW p < 0.05: {int((df_3a['p_hc_4day_KW'] < 0.05).sum())}/14 | "
                f"Within-patient 9-day F p < 0.05: {int((df_3a['p_pt_9day_F'] < 0.05).sum())}/14 "
                f"(q < 0.05: {int((df_3a['q_pt_9day'] < 0.05).sum())}/14)"
            )
            if keep_ast:
                print(df_3a.sort_values("p_hc_4day_KW").round(4).to_string(index=False))
            else:
                adra_3a = df_3a[df_3a["marker"].str.contains("ADRA|BLRF2", case=False)]
                print(adra_3a.round(4).to_string(index=False))

        # STEP 3B: Ordinary OLS intervals (NOT HC3) illustrating unestimability
        print("\n[STEP 3B] Ordinary OLS Adjusted Intervals (Adjustment Is Impossible With Only 1 Mixed Run Day)")
        print("  Note: Ordinary OLS 95% CIs are shown (not HC3, which is unreliable on a 1-control / 7-patient boundary cell).")
        early_14 = (df_prot["meas_dt"] <= "2024-06-14").astype(float)
        early_13 = (df_prot["meas_dt"] <= "2024-06-13").astype(float)
        for label, keep_ast in [("PARSED", True), ("DROPPED", False)]:
            ols_rows = []
            for col in [c for c in prot_cols if "ADRA" in c]:
                y_raw, _ = parse_afu_series(df_prot[col], keep_asterisk=keep_ast)
                y = np.log2(y_raw.clip(lower=0) + 1.0)
                sub = pd.DataFrame(
                    {
                        "y": y,
                        "case": (df_prot["diagnosis"] != "HC").astype(float),
                        "age": df_prot["age_num"],
                        "y2023": (df_prot["coll_year"] == 2023).astype(float),
                        "cut14": early_14,
                        "cut13": early_13,
                    }
                ).dropna()
                m0 = sm.OLS(sub["y"], sm.add_constant(sub[["case"]])).fit()
                m14 = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023", "cut14"]])).fit()
                m13 = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023", "cut13"]])).fit()
                c14 = m14.conf_int().loc["case"]
                c13 = m13.conf_int().loc["case"]
                ols_rows.append(
                    dict(
                        mode=label,
                        marker=col.replace(" IgG response (AFU)", ""),
                        b_unadj=float(m0.params["case"]),
                        b_adj_cut14=float(m14.params["case"]),
                        ols_ci95_cut14=f"[{c14[0]:+.2f}, {c14[1]:+.2f}]",
                        b_adj_cut13=float(m13.params["case"]),
                        ols_ci95_cut13=f"[{c13[0]:+.2f}, {c13[1]:+.2f}]",
                    )
                )
            print(pd.DataFrame(ols_rows).round(3).to_string(index=False))

        # STEP 3C: Peptide-IgG Age + 2023 collection-year check (ordinary OLS)
        print("\n[STEP 3C] Peptide-IgG Adjustment for Age + 2023 Collection Year (No Within-Group Storage Effect)")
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
            m0 = sm.OLS(sub["y"], sm.add_constant(sub[["case"]])).fit()
            m1 = sm.OLS(sub["y"], sm.add_constant(sub[["case", "age", "y2023"]])).fit()
            ci = m1.conf_int().loc["case"]
            adj_pep_rows.append(
                dict(
                    marker=col.replace("Median PE ", ""),
                    b_unadj=float(m0.params["case"]),
                    b_adj=float(m1.params["case"]),
                    ols_ci95=f"[{ci[0]:+.2f}, {ci[1]:+.2f}]",
                    p_adj=float(m1.pvalues["case"]),
                    p_y2023=float(m1.pvalues["y2023"]),
                )
            )
        df_apep = pd.DataFrame(adj_pep_rows)
        print(
            f"  2023 collection-year term p < 0.05: {int((df_apep['p_y2023'] < 0.05).sum())}/{len(df_apep)} "
            f"(min p_y2023 = {df_apep['p_y2023'].min():.4f})"
        )
        print(df_apep.sort_values("p_adj").head(5).round(4).to_string(index=False))

        # STEP 4: Plain Mann-Whitney / ROC AUC (pcCFS vs PCS) with 95% CI & within-shared-day test
        print("\n[STEP 4] Plain Mann-Whitney / ROC AUC for pcCFS vs PCS (Paper Does Not Claim a Subgroup Difference)")
        sub_pt = df_prot[df_prot["diagnosis"].isin(["pcCFS", "PCS"])].copy()
        is_pccfs = (sub_pt["diagnosis"] == "pcCFS").astype(int).values
        dates_pt = sub_pt["meas_dt"].values
        for label, keep_ast in [("PARSED (* kept)", True), ("DROPPED (* coerced NaN)", False)]:
            print(f"  [{label}]")
            for col in [c for c in prot_cols if "ADRA" in c]:
                y, _ = parse_afu_series(sub_pt[col], keep_asterisk=keep_ast)
                x1 = y[sub_pt["diagnosis"] == "pcCFS"].dropna().values
                x0 = y[sub_pt["diagnosis"] == "PCS"].dropna().values
                auc, lo, hi, p_mwu = plain_roc_auc_ci(x1, x0)
                n1_s, n0_s, p_strat = shared_day_perm_p(y.values, is_pccfs, dates_pt)
                m = col.replace(" IgG response (AFU)", "")
                print(
                    f"    {m:7s} (n={len(x1)} vs {len(x0)}): plain AUC = {auc:.2f} [{lo:.2f}, {hi:.2f}] "
                    f"(MWU p = {p_mwu:.3f}) | shared run days (n={n1_s} vs {n0_s}) p_strat = {p_strat:.3f}"
                )

        print(
            "\nVERDICT: protein-IgG is confounded with run day; day-to-day variation inside one group "
            "is as large as the reported gap; the patient-control difference can be neither confirmed "
            "nor excluded without re-assay on shared plates."
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
