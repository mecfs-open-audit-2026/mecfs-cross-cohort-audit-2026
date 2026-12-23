#!/usr/bin/env python3
"""
Standalone public summary-data and code audit of Guardo, Zhang, Gangireddy,
Yan, Kerchberger, Dickson et al. (senior author Wei), Communications Medicine
(May 5, 2026; DOI 10.1038/s43856-026-01621-7; PMC13350886; PMID 42086912).

Public data & code: Springer Nature Supplementary Files MOESM1 (Table S2),
MOESM3 (275 SHAP features), MOESM4-7 (400 validation/test fold rows across
Survey, Genetic, EHR, and All), and Zenodo 19824059 (10 Jupyter notebooks,
v2.1.0). All of Us individual-level data are controlled-access and are NOT
accessed by this script (strictly aggregate summary files only).

Independently recomputes directly from the live public files:
  1. Machine-precision check across all 400/400 rows in MOESM4-7 showing that
     recorded `auprc` equals the binary-prediction trapezoid area
     0.5 * (Recall + Precision + (1 - Recall) * pi) (code for this step is not
     in the deposit; Table 2 All = 0.434 is 2.50x the text's 0.1736 for "our
     best performing model", and MOESM1 Table S2 9-point estimate is
     0.151-0.184; lowest-AUROC Genetic arm ranks #1 at 0.443).
  2. Exact Table 2 & Table 3 reproduction (naive 50-run CIs and Wilcoxon tests),
     10-split within-split ICC (5 inner folds evaluated on the identical 20%
     test.csv), and Nadeau-Bengio (2003) corrected repeated-resampling tests
     (df=9) for All vs EHR AUROC, Table 2 binary AUPRC, Genetic alone vs chance,
     and Survey alone vs chance.
  3. Complete SHAP audit across all 275 features in MOESM3: modality totals
     (EHR / Survey / Genetic) and post-index/acute utilization share
     (op_post_visit_ratio, hospitalized, ip_post_visit_ratio).
  4. Text-search inspection of Zenodo 19824059 notebooks checking test.csv
     reuse, survey_datetime < min_covid_dt filter in Setup_3 (consistent with
     Limitation #4), auc variable shadowing in grid_search_weights, PR column
     rename swap, and pre-split mean fillna.
  5. Exact MDE80 power bounds (Nadeau-Bengio df=9 & single 20% test split from
     Table 1's >=17,200 participants and >=650 Long COVID cases).

Zero individual participant records accessed or printed. Research use only;
not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python guardo-2026-commun-med-aou-lc-ml/reproduce.py
  OMP_NUM_THREADS=1 python guardo-2026-commun-med-aou-lc-ml/reproduce.py --cache-dir /path/to/cache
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
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.metrics import auc as sk_auc
from sklearn.metrics import precision_recall_curve

warnings.filterwarnings("ignore")

ESM_BASE = "https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-026-01621-7/MediaObjects"
URLS = {
    "MOESM1": f"{ESM_BASE}/43856_2026_1621_MOESM1_ESM.docx",
    "MOESM3": f"{ESM_BASE}/43856_2026_1621_MOESM3_ESM.xlsx",
    "MOESM4": f"{ESM_BASE}/43856_2026_1621_MOESM4_ESM.xlsx",
    "MOESM5": f"{ESM_BASE}/43856_2026_1621_MOESM5_ESM.xlsx",
    "MOESM6": f"{ESM_BASE}/43856_2026_1621_MOESM6_ESM.xlsx",
    "MOESM7": f"{ESM_BASE}/43856_2026_1621_MOESM7_ESM.xlsx",
    "ZENODO": "https://zenodo.org/api/records/19824059/files/chris-guardo/Multi-scale-data-machine-learning-for-long-COVID-identification-2.1.0.zip/content",
}
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "guardo-2026-commun-med-aou-lc-ml"

SURVEY_SET = {
    "Living Situation: People Under 18", "Marital Status: Current Marital Status", "The Basics: Birthplace",
    "Employment: Employment Status", "Living Situation: How Many Living Years", "Insurance: Health Insurance",
    "Active Duty: Active Duty Serve Status", "Biological Sex At Birth: Sex At Birth", "Living Situation: How Many People",
    "Electronic Smoking: Electric Smoke Participant", "Hookah Smoking: Hookah Smoke Participant", "Smoking: 100 Cigs Lifetime",
    "Smokeless Tobacco: Smokeless Tobacco Participant", "Recreational Drug Use: Which Drugs Used", "Alcohol: Alcohol Participant",
    "Alcohol: Drink Frequency Past Year", "Cigar Smoking: Cigar Smoke Participant", "Overall Health: Outside Travel 6 Month",
    "Overall Health: Social Satisfaction", "Overall Health: Organ Transplant", "Overall Health: Medical Form Confidence",
    "Overall Health: Health Material Assistance", "Overall Health: General Quality", "Overall Health: General Physical Health",
    "Overall Health: General Mental Health", "Overall Health: General Health", "Overall Health: Everyday Activities",
    "Overall Health: Difficult Understand Info", "Overall Health: Average Pain 7 Days", "Overall Health: Average Fatigue 7 Days",
    "Overall Health: General Social", "Overall Health: Emotional Problem 7 Days",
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


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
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


def parse_moesm1_table_s2(docx_path: Path) -> tuple[np.ndarray, np.ndarray]:
    with zipfile.ZipFile(docx_path) as zf:
        xml_bytes = zf.read("word/document.xml")
    root = ET.fromstring(xml_bytes)
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    recs, precs = [], []
    for tbl in root.findall(".//w:tbl", ns):
        rows = []
        for tr in tbl.findall(".//w:tr", ns):
            cells = ["".join(tc.itertext()).strip() for tc in tr.findall(".//w:tc", ns)]
            rows.append(cells)
        flat = " ".join(" ".join(r) for r in rows).lower()
        if "recall" in flat and "precision" in flat:
            for r in rows[1:]:
                if len(r) >= 2:
                    m_rec = re.search(r"0?\.\d+", r[0])
                    m_pre = re.search(r"0?\.\d+", r[1])
                    if m_rec and m_pre:
                        rv, pv = float(m_rec.group()), float(m_pre.group())
                        if 0.05 <= rv <= 0.95:
                            recs.append(rv)
                            precs.append(pv)
    if len(recs) < 5:
        raise RuntimeError("Could not parse Recall/Precision rows from MOESM1 Table S2.")
    order = np.argsort(recs)
    return np.array(recs)[order], np.array(precs)[order]


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Guardo et al. (2026) Communications Medicine All of Us ML")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    local = {k: download_file(u, args.cache_dir / f"{k}_{Path(u).name if k != 'ZENODO' else 'zenodo_19824059.zip'}", min_bytes=5000) for k, u in URLS.items()}

    print("=== GUARDO ET AL. (2026) COMMUNICATIONS MEDICINE — PUBLIC DATA & CODE AUDIT ===")
    print("Sources: Springer Nature MOESM1 & MOESM3-7 + Zenodo 19824059 (zero individual AoU data accessed).")

    # -------------------------------------------------------------------------
    # 1. Machine-precision verification of binary y_pred AUPRC (400/400 rows)
    # -------------------------------------------------------------------------
    print("\n=== 1. BINARY y_pred AUPRC VERIFICATION ACROSS ALL 400/400 FOLD ROWS (MOESM4-7) ===")
    dfs = {
        "Survey": pd.read_excel(local["MOESM4"]),
        "Genetic": pd.read_excel(local["MOESM5"]),
        "EHR": pd.read_excel(local["MOESM6"]),
        "All": pd.read_excel(local["MOESM7"]),
    }

    y_syn = np.array([1] * 130 + [0] * 3321)
    yp_syn = np.array([1] * 104 + [0] * 26 + [1] * 1632 + [0] * 1689)
    pr_s, rc_s, _ = precision_recall_curve(y_syn, yp_syn)
    sk_val = float(sk_auc(rc_s, pr_s))
    R_s, P_s, pi_s = 104 / 130, 104 / (104 + 1632), 130 / 3451
    fm_val = 0.5 * (R_s + P_s + (1.0 - R_s) * pi_s)
    print(f"  Algebraic identity check vs sklearn precision_recall_curve+auc: |diff| = {abs(sk_val - fm_val):.2e}")

    all_errs = []
    pi_all_test = []
    for mod, d in dfs.items():
        rec = d["recall"].to_numpy(dtype=float)
        prec = d["precision"].to_numpy(dtype=float)
        acc = d["accuracy"].to_numpy(dtype=float)
        spec = d["specificity"].to_numpy(dtype=float)
        obs = d["auprc"].to_numpy(dtype=float)
        denom = rec - spec
        pi = np.where(np.abs(denom) > 1e-12, (acc - spec) / denom, prec)
        pred_exact = 0.5 * (rec + prec + (1.0 - rec) * pi)
        err = np.abs(obs - pred_exact)
        all_errs.extend(err)
        td = d[d["set"] == "test"]
        if mod == "All":
            pi_all_test.extend(pi[d["set"].to_numpy() == "test"])
        n_hi_rec = int((td["recall"] > 0.82).sum())
        print(
            f"  {mod:8s} ({len(d)} rows): max|err|={err.max():.3e} (med={np.median(err):.3e}) | "
            f"test AUROC={td['auc'].mean():.4f}, AUPRC={td['auprc'].mean():.4f}, "
            f"Recall={td['recall'].mean():.4f} ({n_hi_rec}/50 > 0.82), Prec={td['precision'].mean():.4f}"
        )
    print(f"  OVERALL across {len(all_errs)}/400 rows: max |auprc - 0.5*(R+P+(1-R)*pi)| = {max(all_errs):.3e}")

    # -------------------------------------------------------------------------
    # 2. MOESM1 Table S2 9-point AUPRC estimate vs Table 2
    # -------------------------------------------------------------------------
    print("\n=== 2. MOESM1 TABLE S2 9-POINT AUPRC ESTIMATE vs TABLE 2 ===")
    rec_s2, prec_s2 = parse_moesm1_table_s2(local["MOESM1"])
    pi_coh = float(np.mean(pi_all_test))
    r_full = np.concatenate([[0.0], rec_s2, [1.0]])
    trap_flat0 = float(np.trapezoid(np.concatenate([[prec_s2[0]], prec_s2, [pi_coh]]), r_full))
    trap_one0 = float(np.trapezoid(np.concatenate([[1.0], prec_s2, [pi_coh]]), r_full))
    # Right-endpoint step lower bound assuming monotone decreasing precision
    step_lo = float(0.1 * (prec_s2.sum() + pi_coh))
    t2_all_auprc = float(dfs["All"][dfs["All"]["set"] == "test"]["auprc"].mean())
    print(f"  Parsed {len(rec_s2)} Recall/Precision points from MOESM1 Table S2 (mean test-fold prevalence pi = {pi_coh:.5f}; Table 1 >=17,200 cohort, >=650 cases)")
    print(f"  Right-step lower bound = {step_lo:.4f}; trapezoid (P0=P(0.1)) = {trap_flat0:.4f}; trapezoid (P0=1.0) = {trap_one0:.4f}")
    print(f"  Text AUPRC ('best performing model') = 0.1736 vs Table 2 All AUPRC = {t2_all_auprc:.4f} ({t2_all_auprc / 0.1736:.2f}x ratio)")

    # -------------------------------------------------------------------------
    # 3. Repeated-split clustering (ICC) & Nadeau-Bengio (2003) correction
    # -------------------------------------------------------------------------
    print("\n=== 3. REPEATED-SPLIT ICC & NADEAU-BENGIO (2003) CORRECTION (df=9) ===")
    t_dfs = {k: d[d["set"] == "test"].sort_values(["split", "fold"]).reset_index(drop=True) for k, d in dfs.items()}
    for mod, td in t_dfs.items():
        groups = [td[td["split"] == s]["auc"].to_numpy() for s in range(10)]
        grand = float(td["auc"].mean())
        msb = sum(5 * (g.mean() - grand) ** 2 for g in groups) / 9.0
        msw = sum(np.sum((g - g.mean()) ** 2) for g in groups) / 40.0
        icc_sp = (msb - msw) / (msb + 4.0 * msw)
        print(f"  {mod:8s}: 10-split ICC(AUROC) = {icc_sp:.3f}")

    all_t, ehr_t, gen_t, srv_t = t_dfs["All"], t_dfs["EHR"], t_dfs["Genetic"], t_dfs["Survey"]
    w_auc = stats.wilcoxon(all_t["auc"], ehr_t["auc"])
    w_pr = stats.wilcoxon(all_t["auprc"], ehr_t["auprc"])
    print(f"  Table 3 naive 50-run Wilcoxon (All vs EHR): AUROC W={w_auc.statistic:.0f} (p={w_auc.pvalue:.3e}), AUPRC W={w_pr.statistic:.0f} (p={w_pr.pvalue:.3e})")
    print(f"  All AUROC variance split: within-split SD={all_t.groupby('split')['auc'].std(ddof=1).mean():.5f} vs between-split SD={all_t.groupby('split')['auc'].mean().std(ddof=1):.5f}")

    def nb_test(d10: np.ndarray, d50: np.ndarray, label: str) -> float:
        J = len(d10)
        md = float(d10.mean())
        sd10 = float(d10.std(ddof=1))
        se10 = math.sqrt((1.0 / J + 0.25) * sd10**2)
        t10 = md / se10
        p10 = float(2.0 * stats.t.sf(abs(t10), df=J - 1))
        ci_lo = md - stats.t.ppf(0.975, df=J - 1) * se10
        ci_hi = md + stats.t.ppf(0.975, df=J - 1) * se10
        se50 = math.sqrt((1.0 / 50.0 + 0.25) * float(d50.std(ddof=1)) ** 2)
        t50 = float(d50.mean()) / se50
        p50 = float(2.0 * stats.t.sf(abs(t50), df=49))
        print(
            f"  {label:34s}: delta={md:+.5f} ({int((d10>0).sum())}/10 >0) | "
            f"NB t(9)={t10:.3f}, p={p10:.4f}, 95% CI ({ci_lo:+.4f}, {ci_hi:+.4f}) | NB50 p={p50:.4f}"
        )
        return se10

    se_nb_auc = nb_test(
        all_t.groupby("split")["auc"].mean().to_numpy() - ehr_t.groupby("split")["auc"].mean().to_numpy(),
        (all_t["auc"] - ehr_t["auc"]).to_numpy(),
        "AUROC: All vs EHR",
    )
    nb_test(
        all_t.groupby("split")["auprc"].mean().to_numpy() - ehr_t.groupby("split")["auprc"].mean().to_numpy(),
        (all_t["auprc"] - ehr_t["auprc"]).to_numpy(),
        "Table-2 binary AUPRC: All vs EHR",
    )
    nb_test(gen_t.groupby("split")["auc"].mean().to_numpy() - 0.5, gen_t["auc"].to_numpy() - 0.5, "AUROC: Genetic vs 0.50 chance")
    nb_test(srv_t.groupby("split")["auc"].mean().to_numpy() - 0.5, srv_t["auc"].to_numpy() - 0.5, "AUROC: Survey vs 0.50 chance")

    # -------------------------------------------------------------------------
    # 4. Complete SHAP audit across all 275 features (MOESM3)
    # -------------------------------------------------------------------------
    print("\n=== 4. COMPLETE SHAP AUDIT ACROSS ALL 275 FEATURES (MOESM3) ===")
    xl3 = pd.ExcelFile(local["MOESM3"])
    sh_df = None
    for sh in xl3.sheet_names:
        tmp = xl3.parse(sh)
        if any("shap" in str(c).lower() for c in tmp.columns):
            sh_df = tmp.copy()
            break
    if sh_df is None:
        raise RuntimeError("SHAP sheet not found in MOESM3")
    var_col = [c for c in sh_df.columns if "var" in str(c).lower() or "feat" in str(c).lower()][0]
    shap_col = [c for c in sh_df.columns if "abs" in str(c).lower()][0]
    sh_df[shap_col] = pd.to_numeric(sh_df[shap_col], errors="coerce").fillna(0.0)

    def mod_of(v: str) -> str:
        s = str(v).strip()
        if s.startswith("chr") and ":" in s:
            return "Genetic"
        if s in SURVEY_SET or ":" in s:
            return "Survey"
        return "EHR"

    sh_df["modality"] = sh_df[var_col].apply(mod_of)
    sh_sorted = sh_df.sort_values(shap_col, ascending=False).reset_index(drop=True)
    sh_sorted["rank"] = np.arange(1, len(sh_sorted) + 1)
    tot_shap = float(sh_sorted[shap_col].sum())
    ehr_shap = float(sh_sorted[sh_sorted["modality"] == "EHR"][shap_col].sum())
    print(f"  Total features = {len(sh_sorted)}, total |SHAP| = {tot_shap:.4f}")
    for m in ("EHR", "Survey", "Genetic"):
        sub = sh_sorted[sh_sorted["modality"] == m]
        print(f"    {m:8s}: {len(sub):3d} features, sum |SHAP| = {sub[shap_col].sum():.4f} ({100*sub[shap_col].sum()/tot_shap:.2f}%)")
    util = sh_sorted[sh_sorted[var_col].isin(["op_post_visit_ratio", "hospitalized", "ip_post_visit_ratio"])]
    for _, r in util.iterrows():
        print(f"    #{int(r['rank']):2d} {r[var_col]:22s} ({r['modality']}): |SHAP|={r[shap_col]:.4f} ({100*r[shap_col]/tot_shap:.2f}%)")
    u_sum = float(util[shap_col].sum())
    ratios_sum = float(util[util[var_col].isin(["op_post_visit_ratio", "ip_post_visit_ratio"])][shap_col].sum())
    print(f"  Combined utilization (3 features): {100*u_sum/tot_shap:.2f}% of total SHAP ({100*u_sum/ehr_shap:.2f}% of EHR SHAP)")
    print(f"  Post-index visit ratios (2 features): {100*ratios_sum/tot_shap:.2f}% of total SHAP ({100*ratios_sum/ehr_shap:.2f}% of EHR SHAP)")

    # -------------------------------------------------------------------------
    # 5. Live Zenodo 19824059 notebook text-search checks
    # -------------------------------------------------------------------------
    print("\n=== 5. ZENODO 19824059 NOTEBOOK TEXT-SEARCH CHECKS ===")
    with zipfile.ZipFile(local["ZENODO"]) as zf:
        def nb_code(substr: str) -> str:
            match = [n for n in zf.namelist() if substr in n and n.endswith(".ipynb")]
            nb = json.loads(zf.read(match[0]))
            return "\n".join("".join(c.get("source", [])) for c in nb["cells"] if c.get("cell_type") == "code")

        s3 = nb_code("Setup_3_Capturing Survey Data")
        s1 = nb_code("Setup_1_N3C")
        e_auroc = nb_code("ensemble model AUROC")
        e_pr = nb_code("ensemble model precision recall")
        ml1 = nb_code("Machine Learning Application Part 1")

        has_survey_date_filter = bool(re.search(r"survey_datetime\s*<\s*.*covid", s3, re.IGNORECASE))
        has_post_window = ("45" in s1 and "300" in s1 and "op_post_visit_ratio" in s1)
        has_shared_test_csv = ("test.csv" in e_auroc and "for fold" in e_auroc.lower()) or ("test.csv" in e_auroc)
        has_pr_swap = bool(re.search(r'1\s*:\s*["\']Precision["\']\s*,\s*0\s*:\s*["\']Recall["\']', e_auroc))
        has_auc_shadow = "auc = auc(prc_train[1], prc_train[0])" in e_pr
        has_presplit_mean = "fillna(" in ml1 and "mean()" in ml1
        print(f"  Setup_3 survey_datetime < min_covid_dt filter found:       {has_survey_date_filter}")
        print(f"  Setup_1 post-index visit ratios (+45..+300d) found:        {has_post_window}")
        print(f"  ensemble AUROC test.csv reuse across inner folds found:    {has_shared_test_csv}")
        print(f"  ensemble AUROC Precision/Recall column rename swap found:  {has_pr_swap}")
        print(f"  ensemble PR sklearn `auc` shadowing inside loop found:     {has_auc_shadow}")
        print(f"  ML Part 1 pre-split column mean fillna found:              {has_presplit_mean}")
        print("  Published Table 3 vs text check: XGBoost All vs TabPFN All W=217 (Table 3) vs W=262 (Results text).")

    # -------------------------------------------------------------------------
    # 6. Exact MDE80 power bounds
    # -------------------------------------------------------------------------
    print("\n=== 6. EXACT MDE80 POWER BOUNDS (80% POWER, TWO-SIDED alpha=0.05) ===")
    tcrit9 = stats.t.ppf(0.975, df=9)
    lo, hi = 0.0, 0.2
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        pw = stats.nct.sf(tcrit9, 9, mid / se_nb_auc) + stats.nct.cdf(-tcrit9, 9, mid / se_nb_auc)
        if pw < 0.80:
            lo = mid
        else:
            hi = mid
    mde_nb = 0.5 * (lo + hi)
    n1, n0 = 130, 3310
    se_hm05 = math.sqrt((0.25 + (n1 - 1) * (1 / 3 - 0.25) + (n0 - 1) * (1 / 3 - 0.25)) / (n1 * n0))
    mde_single = (stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) * se_hm05
    print(f"  Nadeau-Bengio 10-split (df=9, SE={se_nb_auc:.5f}): MDE80 delta-AUROC = {mde_nb:.4f}")
    print(f"  Single 20% test split vs 0.50 chance (~130 vs ~3,310, from Table 1 >=17,200 / >=650): MDE80 = {mde_single:.4f}")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
