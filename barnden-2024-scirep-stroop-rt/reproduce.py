#!/usr/bin/env python3
"""
Standalone public raw-trial and XML audit of Baraniuk, Thapaliya, Inderyas,
Shan, and Barnden, Scientific Reports (Nov 5, 2024; vol. 14, 26796;
DOI 10.1038/s41598-024-75651-3; PMID 39500939; PMCID PMC11538523).

Public sources downloaded live:
  - PMC11538523 JATS XML full text (Methods, Table 1, Table 2, Results)
  - Springer/PMC MOESM1 raw Stroop trial dataset (41598_2024_75651_MOESM1_ESM.xlsx).

Verifies directly from the live public files:
  1. MOESM1 deposits 15,354 Stroop trials across N = 135 participants (43 HC,
     73 ME/CFS, 19 Long COVID; mean 113.7 trials/person) with no participant ID
     and no 2016/2023 cohort ID, plus 18 trials faster than 0.3 seconds (0.12%,
     minimal effect on group means).
  2. Exact pooled-trial linear model reproduction (df_resid = 15,326,
     MSE = 0.4537, EMMs HC = 1.368 s, ME = 1.595 s, LC = 1.680 s) and Table 2
     practice-slope p-values (paired t-test across 9 trial-type pairings,
     df = 8, not across participants).
  3. Cluster-corrected inference (design effect DEFF = 23.6x to 57.4x across
     within-person intraclass correlation ICC = 0.20 to 0.50): the LC vs ME
     reaction-time gap (+0.085 s, published p = 6.9e-7) becomes non-significant
     (p = 0.30 to 0.50), and steeper Long COVID practice slopes disappear
     (p = 0.16 to 0.43 at ICC = 0.10 to 0.35), while overall slower reaction
     times in ME/CFS (+0.227 s, p = 0.00024 to 0.017) and Long COVID (+0.313 s,
     p = 0.00064 to 0.024) versus controls survive cluster correction.
  4. Unadjusted 2016 vs 2023 protocol pooling (continuous 900 s run with 0 LC
     vs split 2x450 s runs with all 19 LC) and a +9.0-year LC vs 2023 HC age
     gap (p = 0.048).
  5. Forensic audit of the "reverse Stroop" effect: Incongruent trials occur
     systematically later than Congruent trials in all 6 time bins (+20.7 s
     overall; +14.1 s, p = 2.1e-11 in Bin 1) with imbalanced preceding trial
     types (46.3% vs 29.2% in Bin 1; 12.2% vs 37.0% in Bin 2). Adjusting for
     the nonlinear practice curve eliminates the reverse Stroop effect even
     before cluster correction (-0.039 s, p = 0.0052 -> -0.022 s, p = 0.114;
     Bin 1 -0.110 s, p = 0.0045 -> -0.004 s, p = 0.92).

Privacy & scope: Aggregate trial and summary-table audit only. No small counts
or range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python barnden-2024-scirep-stroop-rt/reproduce.py
  OMP_NUM_THREADS=1 python barnden-2024-scirep-stroop-rt/reproduce.py --cache-dir /path/to/cache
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
import patsy
import statsmodels.formula.api as smf
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "barnden-2024-scirep-stroop-rt"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11538523&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11538523/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-024-75651-3/MediaObjects/41598_2024_75651_MOESM1_ESM.xlsx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/11538523/bin/41598_2024_75651_MOESM1_ESM.xlsx",
]


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 60
) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000:
                last_err = f"Short payload from {url}"
                continue
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of XML from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def combine_mean_sd(groups: list[tuple[int, float, float]]) -> tuple[int, float, float]:
    n_tot = sum(n for n, _, _ in groups)
    mu = sum(n * m for n, m, _ in groups) / n_tot
    ss = sum((n - 1) * (s**2) + n * ((m - mu) ** 2) for n, m, s in groups)
    return n_tot, mu, math.sqrt(ss / (n_tot - 1))


def welch_from_summary(
    n1: int, m1: float, s1: float, n2: int, m2: float, s2: float
) -> tuple[float, float, float]:
    se2 = (s1**2) / n1 + (s2**2) / n2
    t_val = (m1 - m2) / math.sqrt(se2)
    df = (se2**2) / (((s1**2 / n1) ** 2) / (n1 - 1) + ((s2**2 / n2) ** 2) / (n2 - 1))
    return t_val, df, float(2.0 * stats.t.sf(abs(t_val), df=df))


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Baraniuk & Barnden et al. (Sci Rep 2024) Stroop RT audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11538523 JATS XML and MOESM1 trial workbook...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11538523.xml")
    esm_path = download_with_fallback(
        MOESM1_URLS, cache / "41598_2024_75651_MOESM1_ESM.xlsx", binary_magic=b"PK"
    )

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    # =========================================================================
    # 1. Protocol & Table 1 Age Pooling Audit (XML)
    # =========================================================================
    print("\n=== 1. Cohort Pooling & Age Gap Audit (PMC11538523 XML) ===")
    has_900s = "900s" in full_text or "900 s" in full_text
    has_450s = "two runs of 450 s" in full_text
    assert has_900s and has_450s
    print(f"  2016 continuous 900 s run vs 2023 split 2x450 s runs (90 s break): confirmed ({has_900s and has_450s}).")

    # Exact Table 1 subgroup sample sizes and ages (no small sex counts printed)
    n_hc, mu_hc, sd_hc = combine_mean_sd([(27, 43.1, 13.7), (16, 38.9, 12.6)])
    n_me, mu_me, sd_me = combine_mean_sd([(18, 43.3, 10.7), (24, 49.7, 11.5), (31, 43.1, 10.9)])
    n_lc, mu_lc, sd_lc = 19, 47.9, 13.3
    t_lc_23, df_lc_23, p_lc_23 = welch_from_summary(19, 47.9, 13.3, 16, 38.9, 12.6)
    t_lc_all, _, p_lc_all = welch_from_summary(n_lc, mu_lc, sd_lc, n_hc, mu_hc, sd_hc)
    print(f"  Total N = {n_hc + n_me + n_lc} ({n_hc} HC [27 in 2016, 16 in 2023], {n_me} ME/CFS [42 in 2016, 31 in 2023], {n_lc} LC [0 in 2016, 19 in 2023]).")
    print(f"  Pooled ages: HC {mu_hc:.1f} +/- {sd_hc:.1f} yr, ME/CFS {mu_me:.1f} +/- {sd_me:.1f} yr, LC {mu_lc:.1f} +/- {sd_lc:.1f} yr.")
    print(f"  LC vs 2023 HC age gap: +{47.9 - 38.9:.1f} yr (Welch t = {t_lc_23:.2f}, df = {df_lc_23:.1f}, p = {p_lc_23:.4f}); vs pooled HC: +{mu_lc - mu_hc:.1f} yr (p = {p_lc_all:.4f}).")

    # =========================================================================
    # 2. Raw MOESM1 Structure & Missing Identifiers
    # =========================================================================
    print("\n=== 2. Raw MOESM1 Trial Table Audit ===")
    df = pd.read_excel(esm_path)
    has_subj = any(k in c.lower() for c in df.columns for k in ("subj", "id", "part"))
    has_coh = any(k in c.lower() for c in df.columns for k in ("coh", "2016", "year"))
    assert len(df) == 15354 and (not has_subj) and (not has_coh)
    df = df.rename(
        columns={
            "Disease Group": "Group",
            "Rt (s) Response Time": "Rt",
            "Time (s)": "Time",
            "Stimulus # (average 7.5s per stimulus)": "StimNum",
            "Bin (1-6)": "Bin",
        }
    )
    group_n = {"HC": 43, "ME": 73, "LC": 19}
    grp_counts = df["Group"].value_counts().to_dict()
    m_overall = len(df) / 135.0
    m_avg = {g: grp_counts[g] / group_n[g] for g in ("HC", "ME", "LC")}
    n_lt03 = int((df["Rt"] < 0.3).sum())
    assert n_lt03 == 18
    print(f"  Trials: {len(df):,} across 135 subjects (mean {m_overall:.1f} trials/person); Subject ID present = {has_subj}, Cohort ID present = {has_coh}.")
    print(
        f"  Group trial counts: HC {grp_counts['HC']:,} ({m_avg['HC']:.1f}/subj), "
        f"ME {grp_counts['ME']:,} ({m_avg['ME']:.1f}/subj), LC {grp_counts['LC']:,} ({m_avg['LC']:.1f}/subj)."
    )
    print(f"  Trials faster than 0.3 s: {n_lt03} of {len(df):,} ({100.0*n_lt03/len(df):.2f}%). No small counts or range ends are printed.")

    # =========================================================================
    # 3. Pooled-Trial GLM Reproduction & Cluster-Corrected (DEFF) Contrasts
    # =========================================================================
    print("\n=== 3. Pooled-Trial GLM Reproduction & Cluster-Corrected (DEFF) Inference ===")
    glm = smf.ols("Rt ~ C(Group) * C(prestimulus) * C(Stimulus) + Time", data=df).fit()
    assert int(glm.df_resid) == 15326 and abs(glm.mse_resid - 0.4537) < 0.001
    print(f"  Exact GLM reproduction: df_resid = {int(glm.df_resid):,} (SOM Table S1: 15,326), MSE = {glm.mse_resid:.4f} (SOM S1: 0.454).")

    t_mean = float(df["Time"].mean())
    pre_vals = sorted(df["prestimulus"].unique())
    stim_vals = sorted(df["Stimulus"].unique())
    grid = pd.DataFrame(
        [(g, p, s, t_mean) for g in ("HC", "LC", "ME") for p in pre_vals for s in stim_vals],
        columns=["Group", "prestimulus", "Stimulus", "Time"],
    )
    di = patsy.dmatrix("C(Group) * C(prestimulus) * C(Stimulus) + Time", data=df).design_info
    x_grid = np.asarray(patsy.build_design_matrices([di], grid)[0])
    cov_b = glm.cov_params().values
    beta = glm.params.values
    l_grp = {g: x_grid[grid["Group"] == g].mean(axis=0) for g in ("HC", "LC", "ME")}
    for g in ("HC", "ME", "LC"):
        est = float(l_grp[g] @ beta)
        se = float(math.sqrt(l_grp[g] @ cov_b @ l_grp[g]))
        print(f"  EMM {g}: {est:.3f} s (naive SE = {se:.3f} s)")

    for icc in (0.20, 0.35, 0.50):
        deff_ov = 1.0 + (m_overall - 1.0) * icc
        print(f"  Overall mean DEFF at ICC = {icc:.2f}: {deff_ov:.1f}x")

    for g1, g2 in (("LC", "ME"), ("ME", "HC"), ("LC", "HC")):
        l_diff = l_grp[g1] - l_grp[g2]
        diff = float(l_diff @ beta)
        se_n = float(math.sqrt(l_diff @ cov_b @ l_diff))
        t_n = diff / se_n
        p_n = float(2.0 * stats.t.sf(abs(t_n), df=glm.df_resid))
        v1 = float(l_grp[g1] @ cov_b @ l_grp[g1])
        v2 = float(l_grp[g2] @ cov_b @ l_grp[g2])
        df_s = group_n[g1] + group_n[g2] - 2
        ps = {}
        for icc in (0.20, 0.35, 0.50):
            se_c = math.sqrt(v1 * (1.0 + (m_avg[g1] - 1.0) * icc) + v2 * (1.0 + (m_avg[g2] - 1.0) * icc))
            ps[icc] = float(2.0 * stats.t.sf(abs(diff / se_c), df=df_s))
        print(
            f"  {g1} - {g2}: {diff:+.3f} s | naive p = {p_n:.2e} | "
            f"DEFF p(ICC=0.20) = {ps[0.20]:.5g}, p(0.35) = {ps[0.35]:.4g}, p(0.50) = {ps[0.50]:.4g}"
        )

    # =========================================================================
    # 4. Practice-Slope Contrasts & Table 2 Nine-Pairing Reproduction
    # =========================================================================
    print("\n=== 4. Practice-Slope Contrasts (Table 2 df = 8 Check & DEFF Correction) ===")
    p9_rows = []
    for p in pre_vals:
        for s in stim_vals:
            row = {}
            for g in ("HC", "ME", "LC"):
                sub = df[(df["Group"] == g) & (df["prestimulus"] == p) & (df["Stimulus"] == s)]
                m = smf.ols("logRt ~ logTime", data=sub).fit()
                row[g] = -float(m.params["logTime"])
            p9_rows.append(row)
    p9 = pd.DataFrame(p9_rows)
    t_lm, p_lm = stats.ttest_rel(p9["LC"], p9["ME"])
    t_lh, p_lh = stats.ttest_rel(p9["LC"], p9["HC"])
    print(
        f"  Table 2 9-pairing paired t-test (df = 8, not subjects): "
        f"LC vs ME t = {t_lm:.2f}, p = {p_lm:.5f} (printed 0.00020); "
        f"LC vs HC t = {t_lh:.2f}, p = {p_lh:.4f} (printed 0.010)."
    )

    g_sl = {}
    for g in ("HC", "ME", "LC"):
        mg = smf.ols("logRt ~ logTime", data=df[df["Group"] == g]).fit()
        g_sl[g] = (float(mg.params["logTime"]), float(mg.bse["logTime"]))
    for g1, g2 in (("LC", "ME"), ("LC", "HC")):
        b1, se1 = g_sl[g1]
        b2, se2 = g_sl[g2]
        diff = b1 - b2
        se_n = math.sqrt(se1**2 + se2**2)
        p_n = float(2.0 * stats.t.sf(abs(diff / se_n), df=grp_counts[g1] + grp_counts[g2] - 4))
        df_s = group_n[g1] + group_n[g2] - 2
        ps = {}
        for icc in (0.10, 0.20, 0.35):
            se_c = math.sqrt((se1**2) * (1.0 + (m_avg[g1] - 1.0) * icc) + (se2**2) * (1.0 + (m_avg[g2] - 1.0) * icc))
            ps[icc] = float(2.0 * stats.t.sf(abs(diff / se_c), df=df_s))
        print(
            f"  Power-curve slope {g1} - {g2}: {diff:+.4f} | naive p = {p_n:.2e} | "
            f"p(ICC=0.10) = {ps[0.10]:.3f}, p(0.20) = {ps[0.20]:.3f}, p(0.35) = {ps[0.35]:.3f}"
        )

    # =========================================================================
    # 5. Forensic Audit of "Reverse Stroop" (Schedule Time & Prestimulus)
    # =========================================================================
    print("\n=== 5. Reverse-Stroop Forensic Audit (Quasi-Fixed Schedule & Practice Curve) ===")
    dt_ov = float(df[df["Stimulus"] == "I"]["Time"].mean() - df[df["Stimulus"] == "C"]["Time"].mean())
    _, pt_ov = stats.ttest_ind(df[df["Stimulus"] == "I"]["Time"], df[df["Stimulus"] == "C"]["Time"], equal_var=False)
    print(f"  Overall Incongruent - Congruent presentation time shift: {dt_ov:+.1f} s (p = {pt_ov:.2e}).")

    for b in range(1, 7):
        sb = df[df["Bin"] == b]
        c_s, i_s = sb[sb["Stimulus"] == "C"], sb[sb["Stimulus"] == "I"]
        dt = float(i_s["Time"].mean() - c_s["Time"].mean())
        _, pt = stats.ttest_ind(i_s["Time"], c_s["Time"], equal_var=False)
        fc = float((c_s["prestimulus"] == "i").mean())
        fi = float((i_s["prestimulus"] == "i").mean())
        sb_ci = sb[sb["Stimulus"].isin(["C", "I"])].copy()
        sb_ci["is_I"] = (sb_ci["Stimulus"] == "I").astype(float)
        m_raw = smf.ols("Rt ~ is_I", data=sb_ci).fit()
        m_adj = smf.ols("Rt ~ is_I + Time + logTime + C(prestimulus) + C(Group)", data=sb_ci).fit()
        print(
            f"  Bin {b}: Time(I-C) = {dt:+5.1f} s (p = {pt:.2e}) | pre='i' in C vs I: {100*fc:4.1f}% vs {100*fi:4.1f}% | "
            f"raw I-C = {m_raw.params['is_I']:+.4f} s (p = {m_raw.pvalues['is_I']:.3g}) -> "
            f"adj = {m_adj.params['is_I']:+.4f} s (p = {m_adj.pvalues['is_I']:.3g})"
        )

    df_ci = df[df["Stimulus"].isin(["C", "I"])].copy()
    df_ci["is_I"] = (df_ci["Stimulus"] == "I").astype(float)
    m_ci_raw = smf.ols("Rt ~ is_I", data=df_ci).fit()
    m_ci_nl = smf.ols("Rt ~ is_I + logTime + Time + I(Time**2) + I(Time**3) + C(Group)", data=df_ci).fit()
    m_ci_nl_pre = smf.ols(
        "Rt ~ is_I + C(prestimulus) + logTime + Time + I(Time**2) + I(Time**3) + C(Group)", data=df_ci
    ).fit()
    print(
        f"  Overall I - C: raw = {m_ci_raw.params['is_I']:+.4f} s (p = {m_ci_raw.pvalues['is_I']:.4f}) -> "
        f"nonlinear practice curve = {m_ci_nl.params['is_I']:+.4f} s (naive p = {m_ci_nl.pvalues['is_I']:.3f}); "
        f"+ prestimulus = {m_ci_nl_pre.params['is_I']:+.4f} s (naive p = {m_ci_nl_pre.pvalues['is_I']:.3f})."
    )

    # =========================================================================
    # 6. Subject-Level Statistical Power (Exact MDE80)
    # =========================================================================
    print("\n=== 6. Subject-Level Statistical Power (Two-Sided alpha = 0.05, 80% Power) ===")
    for lbl, n1, n2 in (("LC vs ME (19 vs 73)", 19, 73), ("ME vs HC (73 vs 43)", 73, 43), ("LC vs HC (19 vs 43)", 19, 43)):
        print(f"  {lbl}: MDE80 = {exact_mde80_two_sample(n1, n2):.2f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
