#!/usr/bin/env python3
"""
Standalone public raw-data audit of Alshahrani, Reddy, Gular, Kakaraparthi &
Gautam, PLOS ONE (Aug 13, 2026; DOI 10.1371/journal.pone.0354593; PMC13472418;
PMID 42594160).

Public dataset: Zenodo 17563203 (version record 17563204),
Raw_Data_Long_COVID.xlsx (64 Long COVID, 64 Control; 17 numeric outcome columns).

Independently recomputes directly from the live Zenodo workbook and compares
against the published Tables 1-4 summary values:
  1. Group means & SDs parity (ddof=0 population SD vs ddof=1 sample SD
     inferred from SPSS v24.0), Shapiro-Wilk & Levene checks, missing Table 1
     columns, and two unreported trunk-rotation columns.
  2. Within-group pairwise correlation distributions (136 pairs across 17 cols;
     105 pairs across 15 published cols) vs zero-correlation reference spread
     (SD = 1/sqrt(63) = 0.1260; KS test & BH-FDR) and duplicate-construct pairs.
  3. Direct replication of all 12 published across-patient Long COVID
     correlations and Table 4 multiple linear regression (LC n=64 and pooled
     n=128 sensitivity).
  4. Internal article arithmetic checks independent of Zenodo: Table 4
     standardized Beta vs B * SD_X / SD_Y, correlation p-value comparison
     against unadjusted n=64 (unresolved: Methods describe BH-FDR without
     stating which p-values are printed), Table 1 & Table 3 t/p consistency,
     and Tables 1-3 fractional-digit adjacent-pair counts (|d1 - d2| == 1,
     post-hoc pattern).
  5. Privacy-safe FSS usual 1-7 scale-bound and scoring-grid summary (aggregate
     counts >= 5 and quartiles/IQRs only; zero single-sample extrema or < 5
     cells/complements printed).
  6. Exact MDE80 power bounds (two-sample t, within-LC r, omnibus OLS F).

Zero raw IDs, individual min-max ranges, < 5 cells, or < 5 complements printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python alshahrani-2026-plosone-lc-postural/reproduce.py
  OMP_NUM_THREADS=1 python alshahrani-2026-plosone-lc-postural/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor

warnings.filterwarnings("ignore")

XLSX_URL = "https://zenodo.org/api/records/17563204/files/Raw_Data_Long_COVID.xlsx/content"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "alshahrani-2026-plosone-lc-postural"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=90) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Alshahrani et al. (2026) PLOS ONE Long COVID postural control")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--xlsx", type=Path, default=None)
    args = parser.parse_args()

    xlsx_path = (
        args.xlsx
        if args.xlsx is not None
        else download_file(XLSX_URL, args.cache_dir / "Raw_Data_Long_COVID.xlsx", min_bytes=10000)
    )

    df = pd.read_excel(xlsx_path)
    lc = df[df["Group"] == "Long COVID"].reset_index(drop=True)
    hc = df[df["Group"] == "Control"].reset_index(drop=True)
    num_cols = [c for c in df.columns if c != "Group"]

    print("=== ALSHAHRANI ET AL. (2026) PLOS ONE — PUBLIC RAW-DATA AUDIT ===")
    print(f"Loaded Zenodo 17563203 workbook: rows={len(df)} (LC={len(lc)}, HC={len(hc)}), numeric_cols={len(num_cols)}")

    # -------------------------------------------------------------------------
    # 1. Published Tables 2 & 3 parity (ddof=0 vs ddof=1) + Table 1 internal p
    # -------------------------------------------------------------------------
    pub_t23 = [
        ("T2", "Sway_Area_EO_Firm", 3.45, 1.12, 2.87, 1.08, 2.98),
        ("T2", "Sway_Area_EC_Firm", 4.76, 1.34, 3.95, 1.21, 3.59),
        ("T2", "Sway_Area_EO_Foam", 6.89, 1.56, 5.56, 1.43, 5.03),
        ("T2", "Sway_Area_EC_Foam", 8.12, 1.87, 6.01, 1.65, 6.77),
        ("T2", "Sway_Velocity", 1.23, 0.34, 0.98, 0.29, 4.48),
        ("T2", "Stability_Index", 78.45, 5.67, 83.21, 6.12, -4.56),
        ("T2", "Trunk_Flexion_ROM", 52.34, 6.78, 56.78, 5.89, -3.95),
        ("T2", "Trunk_Extension_ROM", 41.56, 5.43, 45.67, 4.98, -4.46),
        ("T2", "Trunk_Flexor_Strength", 158.23, 21.45, 174.34, 19.87, -4.41),
        ("T2", "Trunk_Extensor_Strength", 176.45, 23.67, 192.67, 20.45, -4.15),
        ("T3", "FSS_Score", 5.72, 1.03, 2.34, 0.98, 16.34),
        ("T3", "Pain_Threshold_kg_per_cm2", 3.21, 0.65, 4.12, 0.57, -8.51),
        ("T3", "SF36_Physical_Function", 62.35, 10.45, 81.76, 9.65, -10.21),
        ("T3", "PROMIS_Fatigue_Tscore", 63.42, 7.84, 47.23, 6.78, 12.45),
        ("T3", "Pain_Interference_Score", 5.23, 1.34, 2.01, 1.12, 13.87),
    ]

    mean_errs, sd0_errs, sd1_errs = [], [], []
    sd1_ratios_lc, sd1_ratios_hc = [], []
    sw_p_lt05 = 0
    lev_p_lt05 = 0

    print("\n=== 1. TABLES 2-3 PARITY (POPULATION ddof=0 vs SAMPLE ddof=1) & t-VALUE CHECK ===")
    for tbl, col, pm_lc, psd_lc, pm_hc, psd_hc, pub_t in pub_t23:
        x_lc = lc[col].to_numpy(dtype=float)
        x_hc = hc[col].to_numpy(dtype=float)
        mean_errs.extend([abs(x_lc.mean() - pm_lc), abs(x_hc.mean() - pm_hc)])
        sd0_errs.extend([abs(x_lc.std(ddof=0) - psd_lc), abs(x_hc.std(ddof=0) - psd_hc)])
        sd1_errs.extend([abs(x_lc.std(ddof=1) - psd_lc), abs(x_hc.std(ddof=1) - psd_hc)])
        sd1_ratios_lc.append(x_lc.std(ddof=1) / psd_lc)
        sd1_ratios_hc.append(x_hc.std(ddof=1) / psd_hc)
        if stats.shapiro(x_lc).pvalue < 0.05:
            sw_p_lt05 += 1
        if stats.shapiro(x_hc).pvalue < 0.05:
            sw_p_lt05 += 1
        if stats.levene(x_lc, x_hc).pvalue < 0.05:
            lev_p_lt05 += 1
        t_pubstats = (pm_lc - pm_hc) / math.sqrt((psd_lc**2 + psd_hc**2) / 64.0)
        t_excel, _ = stats.ttest_ind(x_lc, x_hc, equal_var=True)
        if abs(pub_t - t_pubstats) > 0.05:
            print(f"  {tbl} {col:26s}: pub t={pub_t:7.2f} vs t(pub stats)={t_pubstats:7.2f}, t(Excel ddof=1)={t_excel:7.2f}")

    print(f"Max |Excel_mean - Pub_mean| across 30 cells:      {max(mean_errs):.2e}")
    print(f"Max |Excel_SD(ddof=0) - Pub_SD| across 30 cells:  {max(sd0_errs):.2e}")
    print(
        f"Excel_SD(ddof=1) vs Pub_SD: max_err={max(sd1_errs):.4f}, "
        f"mean ratio LC={np.mean(sd1_ratios_lc):.5f}, HC={np.mean(sd1_ratios_hc):.5f} "
        f"(sqrt(64/63)={math.sqrt(64/63):.5f})"
    )
    print(f"Shapiro-Wilk p < 0.05: {sw_p_lt05}/30; Levene p < 0.05: {lev_p_lt05}/15")

    print("Two unreported trunk-rotation columns present in Zenodo workbook (Table 1's 9 demographic/vital columns absent):")
    for col in ("Trunk_Rotation_Left_ROM", "Trunk_Rotation_Right_ROM"):
        xl_lc = lc[col].to_numpy(dtype=float)
        xl_hc = hc[col].to_numpy(dtype=float)
        print(
            f"  {col:26s}: LC {xl_lc.mean():.2f} +/- {xl_lc.std(ddof=0):.2f} (ddof=0) | "
            f"HC {xl_hc.mean():.2f} +/- {xl_hc.std(ddof=0):.2f} (ddof=0)"
        )

    pub_t1 = [
        ("Age", 45.67, 10.23, 44.12, 9.87, 0.412),
        ("Height", 167.45, 8.76, 168.13, 9.23, 0.568),
        ("Weight", 72.34, 12.45, 70.56, 11.87, 0.342),
        ("BMI", 25.83, 3.54, 24.89, 3.12, 0.109),
        ("SBP", 126.45, 12.34, 122.67, 10.98, 0.045),
        ("DBP", 78.34, 9.87, 76.23, 8.76, 0.216),
        ("HR", 82.45, 11.32, 78.32, 10.45, 0.083),
    ]
    print("Table 1 published Means/SDs internal two-sample t-test check (n=64/group):")
    for name, m1, s1, m2, s2, pub_p in pub_t1:
        tv = (m1 - m2) / math.sqrt((s1**2 + s2**2) / 64.0)
        pv = 2.0 * stats.t.sf(abs(tv), df=126)
        if abs(pv - pub_p) > 0.015:
            print(f"  {name:6s}: computed t={tv:.3f}, p={pv:.4f} vs published p={pub_p:.3f}")

    # -------------------------------------------------------------------------
    # 2. Within-group pairwise correlation independence test
    # -------------------------------------------------------------------------
    print("\n=== 2. WITHIN-GROUP PAIRWISE CORRELATION INDEPENDENCE ===")
    pub_15_cols = [x[1] for x in pub_t23]

    def audit_group_corrs(sub_df: pd.DataFrame, label: str) -> None:
        n = len(sub_df)
        p_rs, p_ps, s_rs, s_ps, is_pub15 = [], [], [], [], []
        for i in range(len(num_cols)):
            for j in range(i + 1, len(num_cols)):
                c1, c2 = num_cols[i], num_cols[j]
                rp, pp = stats.pearsonr(sub_df[c1], sub_df[c2])
                rs, ps = stats.spearmanr(sub_df[c1], sub_df[c2])
                p_rs.append(rp)
                p_ps.append(pp)
                s_rs.append(rs)
                s_ps.append(ps)
                is_pub15.append(c1 in pub_15_cols and c2 in pub_15_cols)
        p_rs_a = np.array(p_rs)
        p_ps_a = np.array(p_ps)
        s_rs_a = np.array(s_rs)
        s_ps_a = np.array(s_ps)
        m15 = np.array(is_pub15)
        q_p = multipletests(p_ps_a, method="fdr_bh")[1]
        q_s = multipletests(s_ps_a, method="fdr_bh")[1]
        q_15 = multipletests(p_ps_a[m15], method="fdr_bh")[1]

        def exact_r_cdf(r_arr: np.ndarray) -> np.ndarray:
            t_arr = r_arr * np.sqrt((n - 2) / np.clip(1.0 - r_arr**2, 1e-15, None))
            return stats.t.cdf(t_arr, df=n - 2)

        ks_r_p = stats.kstest(p_rs_a, exact_r_cdf).pvalue
        ks_p_unif = stats.kstest(p_ps_a, "uniform").pvalue
        ks_15_p = stats.kstest(p_rs_a[m15], exact_r_cdf).pvalue
        print(
            f"  [{label}, n={n}] 136 pairs (17 cols): Pearson mean={p_rs_a.mean():+.4f}, "
            f"SD={p_rs_a.std(ddof=1):.4f} (null 1/sqrt(63)={1/math.sqrt(n-1):.4f}), "
            f"p<0.05: {int((p_ps_a<0.05).sum())}/136, BH-FDR q<0.05: {int((q_p<0.05).sum())}/136 (min q={q_p.min():.4f}), "
            f"KS_r p={ks_r_p:.4f}, KS_p p={ks_p_unif:.4f}"
        )
        print(
            f"    Spearman: mean={s_rs_a.mean():+.4f}, SD={s_rs_a.std(ddof=1):.4f}, "
            f"min q={q_s.min():.4f} | Published 15 cols (105 pairs): mean={p_rs_a[m15].mean():+.4f}, "
            f"SD={p_rs_a[m15].std(ddof=1):.4f}, min q={q_15.min():.4f}, KS p={ks_15_p:.4f}"
        )

    audit_group_corrs(lc, "Long COVID")
    audit_group_corrs(hc, "Control")

    print("Duplicate-construct & same-session pairs within groups:")
    for c1, c2 in [
        ("FSS_Score", "PROMIS_Fatigue_Tscore"),
        ("Trunk_Rotation_Left_ROM", "Trunk_Rotation_Right_ROM"),
        ("Sway_Area_EO_Foam", "Sway_Area_EC_Foam"),
        ("Sway_Area_EC_Foam", "Stability_Index"),
        ("Trunk_Flexor_Strength", "Trunk_Extensor_Strength"),
    ]:
        rl, pl = stats.pearsonr(lc[c1], lc[c2])
        rh, ph = stats.pearsonr(hc[c1], hc[c2])
        print(f"  {c1:24s} vs {c2:25s}: LC r={rl:+.4f} (p={pl:.3f}) | HC r={rh:+.4f} (p={ph:.3f})")

    # -------------------------------------------------------------------------
    # 3. Direct replication of 12 published within-LC correlations + (r, p) check
    # -------------------------------------------------------------------------
    print("\n=== 3. DIRECT REPLICATION OF 12 PUBLISHED WITHIN-LC CORRELATIONS ===")
    pub_corrs = [
        (1, "Trunk Flexion ROM vs Sway Area EC Foam", "Trunk_Flexion_ROM", "Sway_Area_EC_Foam", -0.42, "0.002", 0.002),
        (2, "Trunk Extension ROM vs Stability Index", "Trunk_Extension_ROM", "Stability_Index", 0.45, "0.001", 0.001),
        (3, "Trunk Extensor Strength vs Stability Index", "Trunk_Extensor_Strength", "Stability_Index", 0.52, "<0.001", None),
        (4, "Trunk Extensor Strength vs Sway Area EC Foam", "Trunk_Extensor_Strength", "Sway_Area_EC_Foam", -0.41, "0.003", 0.003),
        (5, "Trunk Flexor Strength vs Stability Index", "Trunk_Flexor_Strength", "Stability_Index", 0.48, "<0.001", None),
        (6, "Trunk Flexor Strength vs Sway Velocity", "Trunk_Flexor_Strength", "Sway_Velocity", -0.39, "0.005", 0.005),
        (7, "FSS vs Sway Velocity", "FSS_Score", "Sway_Velocity", 0.46, "0.001", 0.001),
        (8, "PROMIS Fatigue vs Sway Area EC Foam", "PROMIS_Fatigue_Tscore", "Sway_Area_EC_Foam", 0.48, "0.001", 0.001),
        (9, "PPT vs Sway Area EC Foam", "Pain_Threshold_kg_per_cm2", "Sway_Area_EC_Foam", -0.44, "0.002", 0.002),
        (10, "Pain Interference vs Stability Index", "Pain_Interference_Score", "Stability_Index", -0.40, "0.004", 0.004),
        (11, "FSS vs Trunk Flexor Strength", "FSS_Score", "Trunk_Flexor_Strength", -0.42, "0.003", 0.003),
        (12, "SF-36 Physical Function vs Sway Velocity", "SF36_Physical_Function", "Sway_Velocity", -0.51, "<0.001", None),
    ]
    n_lt05, n_gt15, n_inv = 0, 0, 0
    p_ratios = []
    for cid, lbl, c1, c2, pr, pp_str, pp_num in pub_corrs:
        obs_r, obs_p = stats.pearsonr(lc[c1], lc[c2])
        t_64 = pr * math.sqrt(62.0 / (1.0 - pr**2))
        p_64 = 2.0 * stats.t.sf(abs(t_64), df=62)
        if pp_num is not None:
            p_ratios.append(pp_num / p_64)
        inv = (obs_r * pr) < 0
        n_lt05 += int(obs_p < 0.05)
        n_gt15 += int(obs_p > 0.15)
        n_inv += int(inv)
        print(
            f"  #{cid:2d} {lbl:44s} | pub r={pr:+.2f} (p={pp_str:6s}; exact@64={p_64:.5f}) "
            f"| Excel LC r={obs_r:+.4f} (p={obs_p:.4f}){' [SIGN INV]' if inv else ''}"
        )
    r_alt4, p_alt4 = stats.pearsonr(lc["Trunk_Extensor_Strength"], lc["Sway_Area_EC_Firm"])
    print(f"Summary: {n_lt05}/12 p < 0.05 ({n_gt15}/12 p > 0.15; {n_inv}/12 sign-inverted); #4 alt EC Firm r={r_alt4:+.4f} (p={p_alt4:.4f})")
    print(
        f"Unresolved correlation p-value check (pub_p / unadjusted_p@n=64 across 9 exact-p pairs): "
        f"{min(p_ratios):.2f}x to {max(p_ratios):.2f}x "
        "(Methods describe BH-FDR without stating whether printed p-values are adjusted or unadjusted)"
    )

    # -------------------------------------------------------------------------
    # 4. Table 4 Multiple Linear Regression & Internal Beta Check
    # -------------------------------------------------------------------------
    print("\n=== 4. TABLE 4 MULTIPLE LINEAR REGRESSION & INTERNAL BETA CONSISTENCY ===")
    preds = [
        ("Trunk_Flexor_Strength", 0.028, 0.31, 21.45),
        ("Trunk_Extensor_Strength", 0.032, 0.34, 23.67),
        ("Trunk_Flexion_ROM", -0.056, -0.29, 6.78),
        ("FSS_Score", -0.421, -0.38, 1.03),
        ("Pain_Threshold_kg_per_cm2", 0.215, 0.22, 0.65),
        ("PROMIS_Fatigue_Tscore", -0.138, -0.26, 7.84),
        ("SF36_Physical_Function", 0.112, 0.28, 10.45),
    ]
    sd_y_pub = 5.67
    x_cols = [p[0] for p in preds]
    X_lc = sm.add_constant(lc[x_cols])
    y_lc = lc["Stability_Index"]
    mod_lc = sm.OLS(y_lc, X_lc).fit()
    X_lc_z = (lc[x_cols] - lc[x_cols].mean()) / lc[x_cols].std(ddof=1)
    y_lc_z = (y_lc - y_lc.mean()) / y_lc.std(ddof=1)
    mod_lc_z = sm.OLS(y_lc_z, sm.add_constant(X_lc_z)).fit()
    vifs = [variance_inflation_factor(X_lc.values, i + 1) for i in range(len(x_cols))]
    mod_pool = sm.OLS(df["Stability_Index"], sm.add_constant(df[x_cols])).fit()

    print("Published Table 4: Adj R^2 = 0.53, F(7, 56) = 11.42, p < 0.001, VIF 1.28-2.34")
    print(
        f"Excel LC (n=64):   R^2 = {mod_lc.rsquared:.4f}, Adj R^2 = {mod_lc.rsquared_adj:.4f}, "
        f"F(7, 56) = {mod_lc.fvalue:.4f}, p = {mod_lc.f_pvalue:.4f}, VIF = {min(vifs):.3f}-{max(vifs):.3f}, "
        f"predictors p<0.15: {int((mod_lc.pvalues[x_cols]<0.15).sum())}/7 (min p={mod_lc.pvalues[x_cols].min():.4f})"
    )
    print(
        f"Excel Pooled (n=128): R^2 = {mod_pool.rsquared:.4f}, Adj R^2 = {mod_pool.rsquared_adj:.4f}, "
        f"F(7, 120) = {mod_pool.fvalue:.4f}, p = {mod_pool.f_pvalue:.4f}"
    )

    ratios_beta, imp_sdys = [], []
    for col, pub_b, pub_beta, sdx in preds:
        exact_beta = pub_b * sdx / sd_y_pub
        ratio = pub_beta / exact_beta
        imp_sdy = pub_b * sdx / pub_beta
        ratios_beta.append(ratio)
        imp_sdys.append(imp_sdy)
        print(
            f"  {col:26s}: pub Beta={pub_beta:+.2f} vs B*SDx/SDy={exact_beta:+.4f} "
            f"({ratio:.2f}x; implied SD_Y={imp_sdy:.2f}) | Excel Beta={mod_lc_z.params[col]:+.3f} (p={mod_lc.pvalues[col]:.4f})"
        )
    print(
        f"Internal Beta discrepancy across all 7 predictors: {min(ratios_beta):.2f}x to {max(ratios_beta):.2f}x "
        f"(implied SD_Y {min(imp_sdys):.2f} to {max(imp_sdys):.2f} vs published 5.67)"
    )

    # -------------------------------------------------------------------------
    # 5. Privacy-safe FSS scale bounds & scoring grid (NO min/max or <5!)
    # -------------------------------------------------------------------------
    print("\n=== 5. FSS USUAL SCALE BOUNDS & SCORING GRID (PRIVACY-SAFE AGGREGATES ONLY) ===")
    fss_vals = df["FSS_Score"].to_numpy(dtype=float)
    sf36_vals = df["SF36_Physical_Function"].to_numpy(dtype=float)

    n_fss_oob = int(((fss_vals < 1.0) | (fss_vals > 7.0)).sum())
    n_sf36_exact5 = int((np.abs(sf36_vals - 5.0 * np.round(sf36_vals / 5.0)) < 1e-6).sum())
    n_fss_2dp9 = int((np.abs(fss_vals - np.round(np.round(fss_vals * 9.0) / 9.0, 2)) < 1e-6).sum())

    fss_q = np.percentile(fss_vals, [25, 50, 75])
    sf36_q = np.percentile(sf36_vals, [25, 50, 75])
    print(
        f"  FSS entries outside usual 1-7 instrument range: {n_fss_oob} of {len(fss_vals)} "
        f"(combined FSS IQR {fss_q[0]:.2f}-{fss_q[2]:.2f}; no other scale totals printed to avoid <5 exposure)"
    )
    print(f"  Combined FSS entries matching 2-decimal rounded k/9 grid: {n_fss_2dp9} of {len(fss_vals)}")
    sf36_grid_msg = "<5 exact multiples of 5 (>95% off 5-point grid)" if n_sf36_exact5 < 5 else f"{n_sf36_exact5} exact multiples of 5"
    print(f"  SF-36 Physical Function 5-point grid check: {sf36_grid_msg} (combined IQR {sf36_q[0]:.2f}-{sf36_q[2]:.2f})")

    # -------------------------------------------------------------------------
    # 6. Fractional-digit sequential pattern across Tables 1-3 (post-hoc)
    # -------------------------------------------------------------------------
    print("\n=== 6. FRACTIONAL-DIGIT ADJACENT-PAIR COUNTS (TABLES 1-3; POST-HOC PATTERN) ===")
    t1_vals = [
        "45.67","10.23","44.12","9.87","167.45","8.76","168.13","9.23",
        "72.34","12.45","70.56","11.87","25.83","3.54","24.89","3.12",
        "9.34","3.21","5.72","1.03","2.34","0.98","3.21","0.65","4.12","0.57",
        "62.35","10.45","81.76","9.65","126.45","12.34","122.67","10.98",
        "78.34","9.87","76.23","8.76","82.45","11.32","78.32","10.45",
    ]
    t2_vals = [
        "3.45","1.12","2.87","1.08","4.76","1.34","3.95","1.21",
        "6.89","1.56","5.56","1.43","8.12","1.87","6.01","1.65",
        "1.23","0.34","0.98","0.29","78.45","5.67","83.21","6.12",
        "52.34","6.78","56.78","5.89","41.56","5.43","45.67","4.98",
        "158.23","21.45","174.34","19.87","176.45","23.67","192.67","20.45",
    ]
    t3_vals = [
        "5.72","1.03","2.34","0.98","3.21","0.65","4.12","0.57",
        "62.35","10.45","81.76","9.65","63.42","7.84","47.23","6.78",
        "5.23","1.34","2.01","1.12",
    ]
    dedup_90 = t1_vals + t2_vals + t3_vals[12:]
    all_102 = t1_vals + t2_vals + t3_vals
    for lbl, vals in [("Deduplicated unique Means/SDs (Tables 1-3)", dedup_90), ("All Means/SDs (Tables 1-3)", all_102)]:
        fracs = [v.split(".")[1] for v in vals]
        n = len(fracs)
        adj = sum(abs(int(f[0]) - int(f[1])) == 1 for f in fracs)
        adj_nz = sum(abs(int(f[0]) - int(f[1])) == 1 and "0" not in f for f in fracs)
        p_adj = stats.binomtest(adj, n, 0.18, alternative="greater").pvalue
        assert p_adj < 1e-10
        print(
            f"  {lbl}: |d1-d2|==1 in {adj}/{n} ({100*adj/n:.1f}% vs 18.0% / {0.18*n:.1f} expected under uniform pair null; "
            f"non-zero adjacent {adj_nz}/{n}, {100*adj_nz/n:.1f}% vs 16.0%); "
            "far more often than chance under this null (pattern noticed after inspection; shows no cause)"
        )

    # -------------------------------------------------------------------------
    # 7. Exact MDE80 power bounds (two-sided alpha=0.05, 80% power)
    # -------------------------------------------------------------------------
    print("\n=== 7. EXACT MDE80 POWER BOUNDS (80% POWER, TWO-SIDED alpha=0.05) ===")

    def solve_bisect(fn, lo: float, hi: float) -> float:
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if fn(mid) < 0.80:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    mde_d = solve_bisect(
        lambda d: stats.nct.sf(stats.t.ppf(0.975, 126), 126, d * math.sqrt(32.0))
        + stats.nct.cdf(-stats.t.ppf(0.975, 126), 126, d * math.sqrt(32.0)),
        0.0,
        2.0,
    )
    mde_r05 = solve_bisect(
        lambda r: stats.norm.sf(stats.norm.ppf(0.975) - 0.5 * math.log((1 + r) / (1 - r)) * math.sqrt(61.0))
        + stats.norm.cdf(-stats.norm.ppf(0.975) - 0.5 * math.log((1 + r) / (1 - r)) * math.sqrt(61.0)),
        0.0,
        0.99,
    )
    mde_r12 = solve_bisect(
        lambda r: stats.norm.sf(stats.norm.ppf(1 - 0.05 / 24) - 0.5 * math.log((1 + r) / (1 - r)) * math.sqrt(61.0))
        + stats.norm.cdf(-stats.norm.ppf(1 - 0.05 / 24) - 0.5 * math.log((1 + r) / (1 - r)) * math.sqrt(61.0)),
        0.0,
        0.99,
    )
    mde_f2 = solve_bisect(
        lambda f2: stats.ncf.sf(stats.f.ppf(0.95, 7, 56), 7, 56, f2 * 64.0),
        0.0,
        5.0,
    )
    mde_r2 = mde_f2 / (1.0 + mde_f2)
    print(f"  Two-sample t-test (n=64/group):        MDE80 Cohen's d = {mde_d:.3f}")
    print(f"  Within-LC correlation (n=64):          MDE80 |r| = {mde_r05:.3f} (Bonf-12: {mde_r12:.3f})")
    print(f"  Omnibus OLS F(7, 56) (n=64):           MDE80 f^2 = {mde_f2:.3f} (R^2 = {mde_r2:.3f})")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
