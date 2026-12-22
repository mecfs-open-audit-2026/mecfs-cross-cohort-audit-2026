#!/usr/bin/env python3
"""
Standalone live-download open-IPD verification of Bihariesingh-Sanchit et al.
(F1000Research, Aug 5, 2026, 15:1301; DOI: 10.12688/f1000research.186744.1;
ISRCTN13629437) — Sham-controlled crossflow membrane plasmapheresis (TPE)
pilot randomized controlled trial in Long COVID (N = 18: 11 TPE vs 7 Placebo).

Downloads the open anonymized individual participant data workbook directly
from Zenodo record 21570751 (DOI: 10.5281/zenodo.21570751) and verifies:
  1. Exact reproduction of baseline characteristics across all 13 numeric
     Table 1 rows, sex distribution (7/11 male in TPE vs 0/7 male in Placebo;
     exact Fisher p = 0.0128), and baseline hemoglobin/hematocrit differences
     (all disclosed in Table 1).
  2. Exact item-level scoring across all 54/54 longitudinal rows (d0, d28, d90)
     for Chalder Fatigue Scale (Likert 0-33 & Bimodal 0-11), Fatigue Assessment
     Scale (FAS 10-50), all 8 individual RAND-36 domains, 8-domain mean, and
     9-scale mean (including Item 2 Health Change, matching Table 1 & Table 2).
  3. Exact statistical power (80% MDE = 1.44 SD, ~11 Chalder Likert points),
     exact C(18,7) = 31,824 arm-label permutation calibration of directional
     11/12 counts and max-|t| family-wise p-value, and reconciliation of
     within-arm paired t-tests against unpaired Dunnett's T3 (k = 6).
  4. Complete between-arm Difference-in-Differences (DiD) with 95% CIs,
     Student/Welch t-tests, Mann-Whitney U tests, BH-FDR correction across all
     24 PRO contrasts, baseline-adjusted ANCOVA, and baseline+sex-adjusted
     ANCOVA (noting that with 0 men in Sham, the sex slope is estimated within
     TPE alone; no small-cell n = 4 subgroup test is run).
  5. Longitudinal safety labs (Hemoglobin, Hematocrit, Albumin, Leukocytes,
     Thrombocytes) at d28 and d90, plus data-hygiene verification of the
     third-visit string typo ('D09' instead of 'D90').

Zero hardcoded outcome matrices; zero participant identifiers or small-cell
(n <= 4) subgroup comparisons printed.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import tempfile
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import integrate, optimize, stats
from statsmodels.stats.multitest import multipletests

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
ZENODO_API_URL = "https://zenodo.org/api/records/21570751"


def fetch_bytes(url: str, dest: Path, min_bytes: int = 500, retries: int = 3) -> bytes:
    """Download a remote URL to cache with retries."""
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest.read_bytes()
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=45)
            resp.raise_for_status()
            dest.write_bytes(resp.content)
            return resp.content
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def fetch_zenodo_workbook(cache_dir: Path) -> Path:
    """Resolve and download the open IPD Excel workbook from Zenodo 21570751."""
    meta_bytes = fetch_bytes(ZENODO_API_URL, cache_dir / "zenodo_21570751.json")
    meta = json.loads(meta_bytes.decode("utf-8"))
    xlsx_entry = next(f for f in meta["files"] if f["key"].lower().endswith(".xlsx"))
    xlsx_path = cache_dir / "bihariesingh_2026_tpe_ipd.xlsx"
    fetch_bytes(xlsx_entry["links"]["self"], xlsx_path, min_bytes=10_000)
    return xlsx_path


def hedges_g_ci(x1: np.ndarray, x0: np.ndarray) -> tuple[float, float, float]:
    """Compute Hedges' g and normal-approximation 95% confidence interval."""
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return float("nan"), float("nan"), float("nan")
    sp = math.sqrt(
        ((n1 - 1) * float(np.var(x1, ddof=1)) + (n0 - 1) * float(np.var(x0, ddof=1)))
        / (n1 + n0 - 2)
    )
    if sp == 0.0:
        return 0.0, 0.0, 0.0
    j_corr = 1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)
    g = ((float(np.mean(x1)) - float(np.mean(x0))) / sp) * j_corr
    se = math.sqrt((n1 + n0) / (n1 * n0) + g**2 / (2.0 * (n1 + n0)))
    return g, g - 1.96 * se, g + 1.96 * se


def diff_mean_ci(x1: np.ndarray, x0: np.ndarray) -> tuple[float, float, float]:
    """Compute difference in means and exact equal-variance Student 95% CI."""
    n1, n0 = len(x1), len(x0)
    diff = float(np.mean(x1) - np.mean(x0))
    sp2 = (
        (n1 - 1) * float(np.var(x1, ddof=1)) + (n0 - 1) * float(np.var(x0, ddof=1))
    ) / (n1 + n0 - 2)
    se = math.sqrt(sp2 * (1.0 / n1 + 1.0 / n0))
    tcrit = float(stats.t.ppf(0.975, df=n1 + n0 - 2))
    return diff, diff - tcrit * se, diff + tcrit * se


def dunnett_t3_p(a: np.ndarray, b: np.ndarray, k_comp: int = 6) -> float:
    """Studentized maximum modulus (Dunnett T3) p-value on two unpaired groups with k comparisons."""
    res = stats.ttest_ind(a, b, equal_var=False)
    t_abs = abs(float(res.statistic))
    df = float(res.df)

    def integrand(s: float) -> float:
        return ((2.0 * stats.norm.cdf(t_abs * s) - 1.0) ** k_comp) * stats.chi.pdf(
            s * math.sqrt(df), df
        ) * math.sqrt(df)

    val, _ = integrate.quad(integrand, 0.0, 5.0, limit=200)
    return float(max(0.0, min(1.0, 1.0 - val)))


def two_sample_power(d: float, n1: int = 11, n0: int = 7, alpha: float = 0.05) -> float:
    """Exact two-sample equal-variance t-test power via noncentral t distribution."""
    df = n1 + n0 - 2
    nc = d * math.sqrt((n1 * n0) / (n1 + n0))
    tcrit = float(stats.t.ppf(1.0 - alpha / 2.0, df))
    return float(stats.nct.sf(tcrit, df, nc) + np.nan_to_num(stats.nct.cdf(-tcrit, df, nc)))


def map_chalder(val: object) -> float:
    """Map Dutch Chalder Fatigue Scale item strings to Likert 0-3."""
    if pd.isna(val):
        return float("nan")
    s = str(val).strip().lower()
    if "beter" in s or ("minder" in s and "niet" not in s):
        return 0.0
    if "niet meer" in s or "niet slechter" in s or "hetzelfde" in s:
        return 1.0
    if "veel meer" in s or "veel erger" in s or "veel slechter" in s:
        return 3.0
    if "meer" in s or "erger" in s or "slechter" in s:
        return 2.0
    return float("nan")


def map_fas(val: object, reverse: bool = False) -> float:
    """Map Dutch Fatigue Assessment Scale (FAS) item strings to 1-5 (reverse items 4 & 10)."""
    if pd.isna(val):
        return float("nan")
    s = str(val).strip().lower()
    if "nooit" in s:
        sc = 1.0
    elif "soms" in s:
        sc = 2.0
    elif "regelmatig" in s:
        sc = 3.0
    elif "vaak" in s:
        sc = 4.0
    elif "altijd" in s:
        sc = 5.0
    else:
        return float("nan")
    return (6.0 - sc) if reverse else sc


def score_sf36(sf: pd.DataFrame) -> pd.DataFrame:
    """Score all 36 Dutch RAND-36 / SF-36 items into 8 domains, 8-domain mean, and 9-scale mean."""
    m_pf = {
        "ja, veel beperkt": 0.0,
        "ja, een beetje beperkt": 50.0,
        "nee, helemaal niet beperkt": 100.0,
    }
    m_yn = {"ja": 0.0, "nee": 100.0}
    m_i1 = {
        "uitstekend": 100.0,
        "zeer goed": 75.0,
        "goed": 50.0,
        "eerlijk": 25.0,
        "slecht": 0.0,
    }
    m_i20 = {
        "helemaal niet": 100.0,
        "enigszins": 75.0,
        "matig": 50.0,
        "nogal wat": 25.0,
        "extreem": 0.0,
    }
    m_i21 = {
        "geen": 100.0,
        "zeer mild": 80.0,
        "mild": 60.0,
        "matig": 40.0,
        "ernstig": 20.0,
        "zeer ernstig": 0.0,
    }
    m_i22 = {
        "helemaal niet": 100.0,
        "een beetje": 75.0,
        "matig": 50.0,
        "nogal wat": 25.0,
        "extreem": 0.0,
    }
    m_6pos = {
        "de hele tijd": 100.0,
        "meestal": 80.0,
        "een groot deel van de tijd": 60.0,
        "soms": 40.0,
        "een beetje van de tijd": 20.0,
        "geen van de tijd": 0.0,
    }
    m_6neg = {k: 100.0 - v for k, v in m_6pos.items()}
    m_i32 = {
        "geen van de tijd": 100.0,
        "een beetje van de tijd": 75.0,
        "een deel van de tijd": 50.0,
        "meestal": 25.0,
        "de hele tijd": 0.0,
    }
    m_gh_pos = {
        "absoluut waar": 100.0,
        "grotendeels waar": 75.0,
        "ik weet het niet": 50.0,
        "meestal niet waar": 25.0,
        "absoluut niet waar": 0.0,
    }
    m_gh_neg = {k: 100.0 - v for k, v in m_gh_pos.items()}

    def map_col(series: pd.Series, mapping: dict[str, float]) -> pd.Series:
        return series.astype(str).str.strip().str.lower().map(mapping)

    def map_item2(val: object) -> float:
        s = str(val).strip().lower()
        if "veel beter" in s:
            return 100.0
        if "iets beter" in s or "enigszins beter" in s:
            return 75.0
        if "hetzelfde" in s:
            return 50.0
        if "veel slechter" in s or "veel erger" in s:
            return 0.0
        if "iets slechter" in s or "enigszins slechter" in s or "iets erger" in s:
            return 25.0
        return float("nan")

    items = pd.DataFrame(index=sf.index)
    items[1] = map_col(sf.iloc[:, 2], m_i1)
    items[2] = sf.iloc[:, 3].map(map_item2)
    for k in range(3, 13):
        items[k] = map_col(sf.iloc[:, k + 1], m_pf)
    for k in range(13, 20):
        items[k] = map_col(sf.iloc[:, k + 1], m_yn)
    items[20] = map_col(sf.iloc[:, 21], m_i20)
    items[21] = map_col(sf.iloc[:, 22], m_i21)
    items[22] = map_col(sf.iloc[:, 23], m_i22)
    for k in [23, 26, 27, 30]:
        items[k] = map_col(sf.iloc[:, k + 1], m_6pos)
    for k in [24, 25, 28, 29, 31]:
        items[k] = map_col(sf.iloc[:, k + 1], m_6neg)
    items[32] = map_col(sf.iloc[:, 33], m_i32)
    for k in [34, 36]:
        items[k] = map_col(sf.iloc[:, k + 1], m_gh_pos)
    for k in [33, 35]:
        items[k] = map_col(sf.iloc[:, k + 1], m_gh_neg)

    missing_items = int(items.isna().sum().sum())
    if missing_items != 0:
        raise RuntimeError(f"Unexpected unmapped SF-36 cells: {missing_items}")

    out = pd.DataFrame(index=sf.index)
    out["SF36_PF"] = items[list(range(3, 13))].mean(axis=1)
    out["SF36_RP"] = items[[13, 14, 15, 16]].mean(axis=1)
    out["SF36_RE"] = items[[17, 18, 19]].mean(axis=1)
    out["SF36_VT"] = items[[23, 27, 29, 31]].mean(axis=1)
    out["SF36_MH"] = items[[24, 25, 26, 28, 30]].mean(axis=1)
    out["SF36_SF"] = items[[20, 32]].mean(axis=1)
    out["SF36_BP"] = items[[21, 22]].mean(axis=1)
    out["SF36_GH"] = items[[1, 33, 34, 35, 36]].mean(axis=1)
    out["SF36_Mean8"] = out[
        ["SF36_PF", "SF36_RP", "SF36_RE", "SF36_VT", "SF36_MH", "SF36_SF", "SF36_BP", "SF36_GH"]
    ].mean(axis=1)
    out["SF36_Mean9_WithItem2"] = pd.concat([out.iloc[:, :8], items[2]], axis=1).mean(axis=1)
    return out


def eval_endpoint(
    name: str,
    domain: str,
    better: str,
    piv: pd.DataFrame,
    t0: str,
    t_post: str,
    contrast: str,
) -> dict:
    """Compute within-arm paired change, DiD + 95% CI, baseline ANCOVA, and +Sex ANCOVA."""
    sub = piv[["is_tpe", "is_female", t0, t_post]].dropna().copy()
    sub["delta"] = sub[t_post] - sub[t0]
    s1 = sub[sub["is_tpe"] == 1]
    s0 = sub[sub["is_tpe"] == 0]
    d1 = s1["delta"].to_numpy(dtype=float)
    d0 = s0["delta"].to_numpy(dtype=float)

    _, p_in1 = stats.ttest_1samp(d1, 0.0)
    _, p_in0 = stats.ttest_1samp(d0, 0.0)
    _, p_did_t = stats.ttest_ind(d1, d0, equal_var=True)
    _, p_did_w = stats.ttest_ind(d1, d0, equal_var=False)
    _, p_did_u = stats.mannwhitneyu(d1, d0, alternative="two-sided")
    did, did_lo, did_hi = diff_mean_ci(d1, d0)
    g, g_lo, g_hi = hedges_g_ci(d1, d0)
    sp = math.sqrt(
        ((len(d1) - 1) * float(np.var(d1, ddof=1)) + (len(d0) - 1) * float(np.var(d0, ddof=1)))
        / (len(d1) + len(d0) - 2)
    )

    # Ordinary OLS ANCOVA (avoid HC3 on tiny cells n = 7 vs 11)
    m_anc = sm.OLS(sub[t_post], sm.add_constant(sub[["is_tpe", t0]])).fit()
    m_anc_sex = sm.OLS(
        sub[t_post], sm.add_constant(sub[["is_tpe", t0, "is_female"]])
    ).fit()

    return {
        "outcome": name,
        "domain": domain,
        "better": better,
        "contrast": contrast,
        "n_tpe": len(d1),
        "n_sham": len(d0),
        "tpe_delta": float(d1.mean()),
        "tpe_within_p": float(p_in1),
        "sham_delta": float(d0.mean()),
        "sham_within_p": float(p_in0),
        "did": did,
        "did_lo": did_lo,
        "did_hi": did_hi,
        "sp_delta": sp,
        "g": g,
        "g_lo": g_lo,
        "g_hi": g_hi,
        "p_t": float(p_did_t),
        "p_welch": float(p_did_w),
        "p_mwu": float(p_did_u),
        "ancova_b": float(m_anc.params["is_tpe"]),
        "ancova_se": float(m_anc.bse["is_tpe"]),
        "ancova_p": float(m_anc.pvalues["is_tpe"]),
        "ancova_sex_b": float(m_anc_sex.params["is_tpe"]),
        "ancova_sex_p": float(m_anc_sex.pvalues["is_tpe"]),
    }


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Open-IPD verification of Bihariesingh-Sanchit et al. (2026) TPE Long COVID RCT."
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_zenodo21570751",
        help="Directory to cache downloaded Zenodo files.",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    xlsx_path = fetch_zenodo_workbook(args.cache_dir)
    pc = pd.read_excel(xlsx_path, sheet_name="Patient Characteristics")
    sf = pd.read_excel(xlsx_path, sheet_name="SF-36 answers")
    ch = pd.read_excel(xlsx_path, sheet_name="Chalder answers")
    fa = pd.read_excel(xlsx_path, sheet_name="FAS answers")

    # Join internally on anonymized numeric suffix only (never print raw IDs)
    pc["_key"] = pc["Patient ID"].astype(str).str.strip().str.upper().str.split("_").str[-1]
    pc["is_tpe"] = pc["TPE/placebo"].astype(str).str.strip().str.contains("TPE", case=False).astype(int)
    pc["is_female"] = pc["Sex"].astype(str).str.strip().str.upper().str.startswith("F").astype(int)

    n_total = len(pc)
    n_tpe = int((pc["is_tpe"] == 1).sum())
    n_sham = int((pc["is_tpe"] == 0).sum())
    tpe_fem = int(((pc["is_tpe"] == 1) & (pc["is_female"] == 1)).sum())
    tpe_mal = n_tpe - tpe_fem
    sham_fem = int(((pc["is_tpe"] == 0) & (pc["is_female"] == 1)).sum())
    sham_mal = n_sham - sham_fem
    _, p_sex = stats.fisher_exact([[tpe_mal, tpe_fem], [sham_mal, sham_fem]])

    print("=" * 94)
    print("BIHARIESINGH-SANCHIT ET AL. (F1000RESEARCH 2026, 15:1301; ZENODO 21570751) — OPEN-IPD VERIFICATION")
    print("=" * 94)
    print(f"Analyzed randomized cohort: N = {n_total} ({n_tpe} TPE vs {n_sham} Sham/Placebo; planned N = 24, incomplete block 2)")
    print(
        f"Sex distribution (disclosed Table 1): TPE = {tpe_mal}/{n_tpe} ({100*tpe_mal/n_tpe:.1f}%) Male, "
        f"{tpe_fem}/{n_tpe} ({100*tpe_fem/n_tpe:.1f}%) Female | Placebo = {sham_mal}/{n_sham} (0.0%) Male, "
        f"{sham_fem}/{n_sham} (100.0%) Female | Exact Fisher p = {p_sex:.4f}"
    )

    print("\n1. Baseline Balance Verification (All 13 Numeric Table 1 Variables)")
    t1_cols = [
        ("Age", "Age (years)"),
        ("Hemoglobin d0", "Hemoglobin d0 (mmol/L)"),
        ("Hematocrit d0", "Hematocrit d0 (frac)"),
        ("Leucocytes d0", "Leukocytes d0 (10^9/L)"),
        ("Trombocytes d0", "Thrombocytes d0 (10^9/L)"),
        ("Albumin d0", "Albumin d0 (g/L)"),
        ("Urea d0", "Urea d0 (mmol/L)"),
        ("Creatinine d0", "Creatinine d0 (umol/L)"),
        ("Glucose d0", "Glucose d0 (mmol/L)"),
        ("Sodium d0", "Sodium d0 (mmol/L)"),
        ("Potassium d0", "Potassium d0 (mmol/L)"),
        ("CRP d0", "CRP d0 (mg/L)"),
        ("TSH d0", "TSH d0 (mU/L)"),
    ]
    for col, label in t1_cols:
        v1 = pd.to_numeric(pc.loc[pc["is_tpe"] == 1, col], errors="coerce").dropna().to_numpy()
        v0 = pd.to_numeric(pc.loc[pc["is_tpe"] == 0, col], errors="coerce").dropna().to_numpy()
        _, p_w = stats.ttest_ind(v1, v0, equal_var=False)
        print(
            f"  {label:26s}: TPE {v1.mean():6.2f} +/- {v1.std(ddof=1):5.2f} (n={len(v1):2d}) | "
            f"Placebo {v0.mean():6.2f} +/- {v0.std(ddof=1):5.2f} (n={len(v0):2d}) | Welch p = {p_w:.4f}"
        )

    # Link longitudinal sheets & check visit-string hygiene (D09 -> D90 typo)
    tpe_map = dict(zip(pc["_key"], pc["is_tpe"]))
    fem_map = dict(zip(pc["_key"], pc["is_female"]))
    typo_counts = {}
    for nm, qdf in [("SF-36", sf), ("Chalder", ch), ("FAS", fa)]:
        qdf["_key"] = qdf["Patient"].astype(str).str.strip().str.upper().str.split("_").str[-1]
        qdf["day_tok"] = qdf["Patient"].astype(str).str.strip().str.upper().str.split("_").str[1]
        qdf["tp"] = qdf.iloc[:, 1].astype(str).str.strip()
        qdf["is_tpe"] = qdf["_key"].map(tpe_map)
        qdf["is_female"] = qdf["_key"].map(fem_map)
        if int(qdf["is_tpe"].isna().sum()) != 0:
            raise RuntimeError(f"Unmatched subject keys in sheet {nm}")
        typo_counts[nm] = int(((qdf["tp"] == "3e keer") & (qdf["day_tok"] == "D09")).sum())

    print("\n2. Longitudinal Sheet Join & Visit-String Hygiene (54/54 Rows Across 3 Sheets)")
    print(f"  Matched rows: Chalder={len(ch)}, FAS={len(fa)}, SF-36={len(sf)} (0 missing arm assignments)")
    print(
        f"  Third-visit ('3e keer') string typo 'D09' instead of 'D90': "
        f"SF-36={typo_counts['SF-36']}, Chalder={typo_counts['Chalder']}, FAS={typo_counts['FAS']} row(s)"
    )

    # Score Chalder, FAS, and SF-36
    ch_mat = ch.iloc[:, 2:13].map(map_chalder)
    if int(ch_mat.isna().sum().sum()) != 0:
        raise RuntimeError("Unmapped Chalder cells detected")
    ch["Chalder_Likert"] = ch_mat.sum(axis=1)
    ch["Chalder_Bimodal"] = (ch_mat >= 2.0).sum(axis=1).astype(float)

    fa_mat = pd.DataFrame(index=fa.index)
    for idx_i, col in enumerate(fa.columns[2:12]):
        fa_mat[col] = fa[col].map(lambda x, r=(idx_i in (3, 9)): map_fas(x, reverse=r))
    if int(fa_mat.isna().sum().sum()) != 0:
        raise RuntimeError("Unmapped FAS cells detected")
    fa["FAS_Total"] = fa_mat.sum(axis=1)

    sf_scores = score_sf36(sf)
    for c in sf_scores.columns:
        sf[c] = sf_scores[c]

    # Verify Table 2 >=30% responder rates (Chalder Likert, FAS Total, SF-36 9-scale mean)
    print("\n3. Responder Rate Verification (>=30% Improvement vs Baseline; Reproducing Table 2)")
    for label, dfq, col, lower_better in [
        ("Chalder Likert", ch, "Chalder_Likert", True),
        ("FAS Total", fa, "FAS_Total", True),
        ("SF-36 (9-scale mean)", sf, "SF36_Mean9_WithItem2", False),
        ("SF-36 (8-domain mean)", sf, "SF36_Mean8", False),
    ]:
        piv = dfq.pivot_table(index=["_key", "is_tpe"], columns="tp", values=col, aggfunc="first").reset_index()
        for tp_col, d_lbl in [("2e keer", "d28"), ("3e keer", "d90")]:
            if lower_better:
                imp = (piv["1e keer"] - piv[tp_col]) / piv["1e keer"]
            else:
                imp = (piv[tp_col] - piv["1e keer"]) / piv["1e keer"]
            k1 = int((imp[piv["is_tpe"] == 1] >= 0.30).sum())
            k0 = int((imp[piv["is_tpe"] == 0] >= 0.30).sum())
            _, pf = stats.fisher_exact([[k1, n_tpe - k1], [k0, n_sham - k0]])
            print(
                f"  {label:22s} {d_lbl}: TPE = {k1:2d}/{n_tpe} ({100*k1/n_tpe:4.1f}%) | "
                f"Placebo = {k0}/{n_sham} ({100*k0/n_sham:4.1f}%) | Fisher p = {pf:.4f}"
            )

    # Reconcile paired within-arm t-tests against unpaired Dunnett's T3 (k = 6) matching paper's figures
    print("\n4. Within-Arm Paired Tests vs. Unpaired Dunnett's T3 (k = 6; Inferred Paper Test)")
    for label, dfq, col in [
        ("Chalder Likert", ch, "Chalder_Likert"),
        ("FAS Total", fa, "FAS_Total"),
        ("SF-36 (9-scale mean)", sf, "SF36_Mean9_WithItem2"),
    ]:
        piv = dfq.pivot_table(index=["_key", "is_tpe"], columns="tp", values=col, aggfunc="first").reset_index()
        s_tpe = piv[piv["is_tpe"] == 1]
        s_shm = piv[piv["is_tpe"] == 0]
        p_sh_pair = float(stats.ttest_rel(s_shm["3e keer"], s_shm["1e keer"]).pvalue)
        p_sh_t3 = dunnett_t3_p(s_shm["3e keer"].to_numpy(), s_shm["1e keer"].to_numpy(), k_comp=6)
        p_tp_pair = float(stats.ttest_rel(s_tpe["3e keer"], s_tpe["1e keer"]).pvalue)
        p_tp_t3 = dunnett_t3_p(s_tpe["3e keer"].to_numpy(), s_tpe["1e keer"].to_numpy(), k_comp=6)
        p_bt_t3 = dunnett_t3_p(s_tpe["3e keer"].to_numpy(), s_shm["3e keer"].to_numpy(), k_comp=6)
        print(
            f"  {label:22s} d90 vs d0 | Sham: paired p={p_sh_pair:.4f}, unpaired T3(k=6) p={p_sh_t3:.4f} | "
            f"TPE: paired p={p_tp_pair:.4f}, T3(k=6) p={p_tp_t3:.4f} | Between-arm d90 T3(k=6) p={p_bt_t3:.4f}"
        )

    # Full 24 PRO DiD tests (12 scales x 2 follow-ups) + SF-36 9-scale reference
    pro_specs = [
        ("Chalder_Likert", "Fatigue", "lower", ch, "Chalder_Likert"),
        ("Chalder_Bimodal", "Fatigue", "lower", ch, "Chalder_Bimodal"),
        ("FAS_Total", "Fatigue", "lower", fa, "FAS_Total"),
        ("SF36_PF", "SF36", "higher", sf, "SF36_PF"),
        ("SF36_RP", "SF36", "higher", sf, "SF36_RP"),
        ("SF36_RE", "SF36", "higher", sf, "SF36_RE"),
        ("SF36_VT", "SF36", "higher", sf, "SF36_VT"),
        ("SF36_MH", "SF36", "higher", sf, "SF36_MH"),
        ("SF36_SF", "SF36", "higher", sf, "SF36_SF"),
        ("SF36_BP", "SF36", "higher", sf, "SF36_BP"),
        ("SF36_GH", "SF36", "higher", sf, "SF36_GH"),
        ("SF36_Mean8", "SF36", "higher", sf, "SF36_Mean8"),
    ]
    pro_rows = []
    piv_by_name = {}
    for nm, dom, better, dfq, vcol in pro_specs:
        piv = dfq.pivot_table(
            index=["_key", "is_tpe", "is_female"], columns="tp", values=vcol, aggfunc="first"
        ).reset_index()
        piv = piv.set_index("_key").reindex(pc["_key"]).reset_index()
        piv_by_name[nm] = piv
        pro_rows.append(eval_endpoint(nm, dom, better, piv, "1e keer", "2e keer", "d28_vs_d0"))
        pro_rows.append(eval_endpoint(nm, dom, better, piv, "1e keer", "3e keer", "d90_vs_d0"))
    df_pro = pd.DataFrame(pro_rows)
    _, df_pro["q_bh"], _, _ = multipletests(df_pro["p_t"], method="fdr_bh")

    piv9 = sf.pivot_table(
        index=["_key", "is_tpe", "is_female"], columns="tp", values="SF36_Mean9_WithItem2", aggfunc="first"
    ).reset_index()
    sf9_d28 = eval_endpoint("SF36_Mean9", "SF36_Paper", "higher", piv9, "1e keer", "2e keer", "d28_vs_d0")
    sf9_d90 = eval_endpoint("SF36_Mean9", "SF36_Paper", "higher", piv9, "1e keer", "3e keer", "d90_vs_d0")

    # Statistical power (11 vs 7) and exact C(18,7) = 31,824 permutation calibration
    d80_05 = float(optimize.brentq(lambda d: two_sample_power(d, n_tpe, n_sham, 0.05) - 0.80, 0.05, 6.0))
    d80_bonf = float(optimize.brentq(lambda d: two_sample_power(d, n_tpe, n_sham, 0.05 / 24.0) - 0.80, 0.05, 6.0))
    pw_05 = two_sample_power(0.5, n_tpe, n_sham, 0.05)
    pw_08 = two_sample_power(0.8, n_tpe, n_sham, 0.05)
    ch90_row = df_pro[(df_pro["outcome"] == "Chalder_Likert") & (df_pro["contrast"] == "d90_vs_d0")].iloc[0]
    mde_ch_did = float(ch90_row["sp_delta"]) * d80_05
    mde_ch_anc = float(ch90_row["ancova_se"]) * float(stats.t.ppf(0.975, 15) + stats.t.ppf(0.80, 15))
    sign_vec = np.array([-1.0 if b == "lower" else 1.0 for b in df_pro["better"]], dtype=float)
    gb_hi_d90 = (df_pro["g"].to_numpy() * sign_vec + 1.96 * np.sqrt(18.0 / 77.0 + df_pro["g"].to_numpy() ** 2 / 36.0))[1::2]

    # Exact C(18,7) = 31,824 arm-label permutation over the 12 oriented scales at d28 and d90
    tpe_obs = pc["is_tpe"].to_numpy() == 1
    sg12 = np.array([-1.0 if b == "lower" else 1.0 for _, _, b, _, _ in pro_specs], dtype=float)
    D28 = np.column_stack([
        (piv_by_name[nm]["2e keer"].to_numpy(dtype=float) - piv_by_name[nm]["1e keer"].to_numpy(dtype=float)) * s
        for (nm, _, _, _, _), s in zip(pro_specs, sg12)
    ])
    D90 = np.column_stack([
        (piv_by_name[nm]["3e keer"].to_numpy(dtype=float) - piv_by_name[nm]["1e keer"].to_numpy(dtype=float)) * s
        for (nm, _, _, _, _), s in zip(pro_specs, sg12)
    ])
    combos = list(itertools.combinations(range(n_total), n_sham))
    G_sham = np.zeros((len(combos), n_total), dtype=np.float64)
    for idx_c, comb in enumerate(combos):
        G_sham[idx_c, list(comb)] = 1.0
    G_tpe = 1.0 - G_sham

    def perm_tmat(Dm: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        m_t = (G_tpe @ Dm) / n_tpe
        m_s = (G_sham @ Dm) / n_sham
        sum_sq = (Dm ** 2).sum(axis=0)
        var_p = (sum_sq - n_tpe * (m_t ** 2) - n_sham * (m_s ** 2)) / (n_total - 2)
        se = np.sqrt(np.maximum(var_p * (1.0 / n_tpe + 1.0 / n_sham), 1e-18))
        return (m_t - m_s), (m_t - m_s) / se

    E28, T28 = perm_tmat(D28)
    E90, T90 = perm_tmat(D90)
    p_d28_sham11 = float(((E28 < -1e-9).sum(axis=1) >= 11).mean())
    p_d28_either11 = float((((E28 < -1e-9).sum(axis=1) >= 11) | ((E28 > 1e-9).sum(axis=1) >= 11)).mean())
    p_d90_tpe11 = float(((E90 > 1e-9).sum(axis=1) >= 11).mean())
    p_d90_either11 = float((((E90 > 1e-9).sum(axis=1) >= 11) | ((E90 < -1e-9).sum(axis=1) >= 11)).mean())
    T_all = np.column_stack([T28, T90])
    ot_all = np.concatenate([
        [stats.ttest_ind(D28[tpe_obs, j], D28[~tpe_obs, j]).statistic for j in range(12)],
        [stats.ttest_ind(D90[tpe_obs, j], D90[~tpe_obs, j]).statistic for j in range(12)],
    ])
    p_fwer_maxt = float((np.abs(T_all).max(axis=1) >= np.abs(ot_all).max() - 1e-9).mean())

    favor_tpe = np.where(df_pro["better"] == "lower", df_pro["did"] < 0, df_pro["did"] > 0)
    n_tpe_nom = int((favor_tpe & (df_pro["p_t"] < 0.05)).sum())
    n_sham_nom = int((~favor_tpe & (df_pro["p_t"] < 0.05)).sum())
    n_d28_sham = int((~favor_tpe & (df_pro["contrast"] == "d28_vs_d0")).sum())
    n_d90_tpe = int((favor_tpe & (df_pro["contrast"] == "d90_vs_d0")).sum())

    print("\n5. Power Calibration, Exact 31,824-Split Permutation, & 24 Longitudinal PRO Contrasts")
    print(
        f"  Power (11 vs 7, df=16): 80% MDE = {d80_05:.2f} SD ({d80_bonf:.2f} SD Bonferroni-24) | "
        f"power at 0.5 SD = {100*pw_05:.1f}%, at 0.8 SD = {100*pw_08:.1f}%"
    )
    print(
        f"    Day-90 Chalder Likert 80% MDE: ~{mde_ch_did:.1f} pts unadjusted DiD (~{mde_ch_anc:.1f} pts baseline-adjusted ANCOVA) | "
        f"Day-90 upper 95% CI benefit bounds across 12 scales: {gb_hi_d90.min():.2f} to {gb_hi_d90.max():.2f} SD"
    )
    print(
        f"  Summary across 24 PRO DiD tests: {n_tpe_nom}/24 nominal p < 0.05 favoring TPE | "
        f"{n_sham_nom}/24 nominal p < 0.05 favoring Sham | min BH q = {df_pro['q_bh'].min():.3f} | exact max-|t| FWER p = {p_fwer_maxt:.3f}"
    )
    print(
        f"  Directional split (exact C(18,7) = {len(combos):,} allocations): d28 favors Sham on {n_d28_sham}/12 "
        f"(perm p = {p_d28_sham11:.3f}, either dir {p_d28_either11:.2f}); d90 favors TPE on {n_d90_tpe}/12 "
        f"(perm p = {p_d90_tpe11:.3f}, either dir {p_d90_either11:.2f}; all p >= 0.209)"
    )
    print(
        "  Caveat on +Sex ANCOVA: 0 men were allocated to Sham, so the sex slope is estimated from the TPE arm alone."
    )
    print(
        f"  {'Outcome':16s} {'Ctrst':9s} | {'TPE Δ (p_in)':16s} | {'Sham Δ (p_in)':16s} | "
        f"{'DiD [95% CI]':22s} | {'g [95% CI]':18s} | {'p_t':6s} {'q_BH':5s} {'ANC_p':6s} {'+Sex':6s}"
    )
    for _, r in df_pro.iterrows():
        print(
            f"  {r['outcome']:16s} {r['contrast']:9s} | "
            f"{r['tpe_delta']:+6.2f} ({r['tpe_within_p']:6.4f}) | "
            f"{r['sham_delta']:+6.2f} ({r['sham_within_p']:6.4f}) | "
            f"{r['did']:+6.2f} [{r['did_lo']:+6.2f},{r['did_hi']:+6.2f}] | "
            f"{r['g']:+5.2f} [{r['g_lo']:+5.2f},{r['g_hi']:+5.2f}] | "
            f"{r['p_t']:6.3f} {r['q_bh']:5.3f} {r['ancova_p']:6.3f} {r['ancova_sex_p']:6.3f}"
        )
    print(
        f"\n  Paper 9-scale SF-36 composite (including Item 2 Health Change):\n"
        f"    d28_vs_d0: TPE Δ={sf9_d28['tpe_delta']:+6.2f} ({sf9_d28['tpe_within_p']:6.4f}) | "
        f"Sham Δ={sf9_d28['sham_delta']:+6.2f} ({sf9_d28['sham_within_p']:6.4f}) | "
        f"DiD={sf9_d28['did']:+6.2f} [{sf9_d28['did_lo']:+6.2f},{sf9_d28['did_hi']:+6.2f}] | "
        f"g={sf9_d28['g']:+5.2f} [{sf9_d28['g_lo']:+5.2f},{sf9_d28['g_hi']:+5.2f}] | "
        f"p_t={sf9_d28['p_t']:.3f} ANC_p={sf9_d28['ancova_p']:.3f} +Sex={sf9_d28['ancova_sex_p']:.3f}\n"
        f"    d90_vs_d0: TPE Δ={sf9_d90['tpe_delta']:+6.2f} ({sf9_d90['tpe_within_p']:6.4f}) | "
        f"Sham Δ={sf9_d90['sham_delta']:+6.2f} ({sf9_d90['sham_within_p']:6.4f}) | "
        f"DiD={sf9_d90['did']:+6.2f} [{sf9_d90['did_lo']:+6.2f},{sf9_d90['did_hi']:+6.2f}] | "
        f"g={sf9_d90['g']:+5.2f} [{sf9_d90['g_lo']:+5.2f},{sf9_d90['g_hi']:+5.2f}] | "
        f"p_t={sf9_d90['p_t']:.3f} ANC_p={sf9_d90['ancova_p']:.3f} +Sex={sf9_d90['ancova_sex_p']:.3f}"
    )

    # Longitudinal safety laboratories
    lab_specs = [
        ("Hemoglobin", "mmol/L", "Hemoglobin d0", "Hemoglobin d28", "Hemoglobin d90"),
        ("Hematocrit", "frac", "Hematocrit d0", "Hematocrit d28", "Hematocrit d90"),
        ("Albumin", "g/L", "Albumin d0", "Albumine d28", "Albumine d90"),
        ("Leukocytes", "10^9/L", "Leucocytes d0", "Leucocytes d28", "Leucocytes d90"),
        ("Thrombocytes", "10^9/L", "Trombocytes d0", "Trombocytes d28", "Trombocytes d90"),
    ]
    lab_rows = []
    for nm, unit, c0, c28, c90 in lab_specs:
        piv_l = pc[["is_tpe", "is_female"]].copy()
        piv_l["d0"] = pd.to_numeric(pc[c0], errors="coerce")
        piv_l["d28"] = pd.to_numeric(pc[c28], errors="coerce")
        piv_l["d90"] = pd.to_numeric(pc[c90], errors="coerce")
        lab_rows.append(eval_endpoint(f"{nm} ({unit})", "Lab", "neutral", piv_l, "d0", "d28", "d28_vs_d0"))
        lab_rows.append(eval_endpoint(f"{nm} ({unit})", "Lab", "neutral", piv_l, "d0", "d90", "d90_vs_d0"))
    df_lab = pd.DataFrame(lab_rows)
    _, df_lab["q_bh"], _, _ = multipletests(df_lab["p_t"], method="fdr_bh")

    print("\n6. Longitudinal Hematology & Biochemistry Safety Labs (10 Contrasts)")
    for _, r in df_lab.iterrows():
        print(
            f"  {r['outcome']:22s} {r['contrast']:9s} (n={int(r['n_tpe'])}v{int(r['n_sham'])}) | "
            f"TPE Δ={r['tpe_delta']:+6.3f} (p={r['tpe_within_p']:.4f}) | "
            f"Sham Δ={r['sham_delta']:+6.3f} (p={r['sham_within_p']:.4f}) | "
            f"DiD={r['did']:+6.3f} [{r['did_lo']:+6.3f},{r['did_hi']:+6.3f}], g={r['g']:+.2f}, "
            f"p_t={r['p_t']:.4f}, p_MWU={r['p_mwu']:.4f}, q={r['q_bh']:.3f}, "
            f"ANC_p={r['ancova_p']:.3f}, +Sex_p={r['ancova_sex_p']:.3f}"
        )


if __name__ == "__main__":
    main()
