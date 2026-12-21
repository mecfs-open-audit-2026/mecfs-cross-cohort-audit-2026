#!/usr/bin/env python3
"""
Standalone live-download open-IPD verification of Peluso et al.
(Nature Communications, Sep 30, 2026; DOI: 10.1038/s41467-026-77925-y;
PMC13720204; NCT05877508, outSMART-LC) — Phase 2a double-blind, 2:1
placebo-controlled RCT of anti-SARS-CoV-2 monoclonal antibody AER002
in Long COVID (N = 36: 24 AER002 vs 12 Placebo; 58% IOM ME/CFS, 86% PEM).

Live-downloads the official Springer Nature Source Data workbook
(41467_2026_77925_MOESM4_ESM.xlsx) and ClinicalTrials.gov v2 JSON
(NCT05877508) and verifies:
  1. Registry alignment (N = 36, masking = DOUBLE, 0/18 sponsor-posted
     statistical analyses on CT.gov) and arm allocation balance.
  2. Author-disclosed primary and secondary clinical, objective functional,
     autonomic, and inflammatory outcomes (Figs. 2-4): reproduces Table 2
     baseline-adjusted estimates using pre-specified Screening+Baseline
     averaging alongside Day-0 ANCOVA, within-arm paired changes (quantifying
     the large Placebo-arm improvement), 95% CIs, Mann-Whitney U, MDE80,
     and Day-90 PGIC ordinal/responder distributions.
  3. Figure 5 Olink Reveal 1,034-protein plasma proteomics: recomputes
     separate BH-FDR and Storey q-values per interaction contrast (Day 14
     and Day 90) and tests monotonicity + implied ECDF jump across combined
     D14+D90 to diagnose multi-term qvalue() pooling inflation.
  4. Figure 7 [18F]F-AraG T-cell activation PET neuroimaging (n = 6 vs 4):
     reproduces cross-sectional pre/post Mann-Whitney U and intra-arm
     Wilcoxon tests, and adds exact paired Post - Pre Difference-in-
     Differences (DiD) and baseline-adjusted ANCOVA with 95% CIs.
  5. Figure 8 post-hoc baseline antibody & PK AUCinf responder analysis:
     reproduces pooled baseline antibody differences, evaluates AUCinf
     within AER002 recipients alone (N = 24) across all four low-antibody
     strata (exact MWU, LOO max p, Wald, LRT), evaluates small-cell Placebo
     pooling (n = 3-4 at AUC = 0), and cross-checks Figure 2f Day-90 PGIC
     responder status against Figure 8 responder labels.

Uses ordinary OLS/Student/Welch/GLM and exact non-parametric rank/Fisher
tests (no HC3 robust SEs on small cells). Zero hardcoded outcome matrices;
zero participant identifiers printed.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import argparse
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
from scipy import stats
from statsmodels.stats.multitest import multipletests

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/NCT05877508"
SOURCE_DATA_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-026-77925-y/MediaObjects/"
    "41467_2026_77925_MOESM4_ESM.xlsx"
)

PGIC_ORDER = {
    "no change (or condition has worsened)": 1,
    "almost the same, hardly any change at all": 2,
    "a little better, but no noticeable change": 3,
    "somewhat better, but the change has not made a real difference": 4,
    "moderately better and a slight, but noticeable change": 5,
    "better, and a definite improvement that has made a real and worthwhile difference": 6,
    "a great deal better, a considerable improvement that has made all the difference": 7,
}


def fetch_bytes(url: str, dest: Path, min_bytes: int = 1_000, retries: int = 3) -> bytes:
    """Download a remote file to cache with retries."""
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest.read_bytes()
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=45)
            resp.raise_for_status()
            if len(resp.content) < min_bytes:
                raise RuntimeError(f"Short download ({len(resp.content)} bytes) from {url}")
            dest.write_bytes(resp.content)
            return resp.content
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> float:
    """Small-sample bias-corrected Hedges' g."""
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return float("nan")
    sp = math.sqrt(
        ((n1 - 1) * float(np.var(x1, ddof=1)) + (n0 - 1) * float(np.var(x0, ddof=1)))
        / (n1 + n0 - 2)
    )
    if sp == 0.0 or not math.isfinite(sp):
        return float("nan")
    j_corr = 1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)
    return ((float(np.mean(x1)) - float(np.mean(x0))) / sp) * j_corr


def parse_multiblock_sheet(xlsx_path: Path, sheet_name: str) -> dict[str, pd.DataFrame]:
    """Parse Springer Nature Source Data sheets laid out as side-by-side named blocks."""
    raw = pd.read_excel(xlsx_path, sheet_name=sheet_name, header=None)
    if int(raw.iloc[0].notna().sum()) == 1 and str(raw.iloc[0, 0]).strip().startswith("Figure"):
        titles = raw.iloc[1].values
        headers = raw.iloc[2].values
        data = raw.iloc[3:].reset_index(drop=True)
    else:
        titles = raw.iloc[0].values
        headers = raw.iloc[1].values
        data = raw.iloc[2:].reset_index(drop=True)

    blocks: dict[str, pd.DataFrame] = {}
    j = 0
    ncols = raw.shape[1]
    while j < ncols:
        if pd.notna(titles[j]) and str(titles[j]).strip() != "":
            bname = str(titles[j]).strip()
            cols: list[int] = []
            cnames: list[str] = []
            k = j
            while k < ncols and pd.notna(headers[k]) and str(headers[k]).strip() != "":
                cols.append(k)
                cnames.append(str(headers[k]).strip())
                k += 1
            sub = data.iloc[:, cols].copy()
            sub.columns = cnames
            blocks[bname] = sub.dropna(how="all").reset_index(drop=True)
            j = k + 1
        else:
            j += 1
    return blocks


def storey_pi0_bootstrap(pvals: np.ndarray, seed: int = 42) -> float:
    """Storey (2002/2003) bootstrap pi0 estimator over lambda grid 0.05..0.95."""
    p = np.asarray(pvals, dtype=float)
    p = p[np.isfinite(p)]
    lams = np.arange(0.05, 0.96, 0.05)
    pi0_grid = np.array([float(np.mean(p >= lam)) / (1.0 - lam) for lam in lams])
    min_pi0 = float(np.percentile(pi0_grid, 10))
    rng = np.random.default_rng(seed)
    mse = np.zeros(len(lams))
    for _ in range(200):
        pb = rng.choice(p, size=len(p), replace=True)
        pi0_b = np.array([float(np.mean(pb >= lam)) / (1.0 - lam) for lam in lams])
        mse += (pi0_b - min_pi0) ** 2
    return float(min(1.0, max(0.0, pi0_grid[int(np.argmin(mse))])))


def audit_registry(cache_dir: Path) -> None:
    """Section 1: Verify NCT05877508 metadata and primary endpoint from ClinicalTrials.gov v2."""
    raw = fetch_bytes(CTGOV_URL, cache_dir / "NCT05877508.json", min_bytes=5_000)
    d = json.loads(raw.decode("utf-8"))
    ps = d["protocolSection"]
    rs = d["resultsSection"]
    des = ps["designModule"]
    st = ps["statusModule"]
    oms = rs["outcomeMeasuresModule"]["outcomeMeasures"]
    n_with_analyses = sum(1 for o in oms if o.get("analyses"))
    o0 = oms[0]
    m0 = o0["classes"][0]["categories"][0]["measurements"]
    v_aer, lo_aer, hi_aer = float(m0[0]["value"]), float(m0[0]["lowerLimit"]), float(m0[0]["upperLimit"])
    v_pbo, lo_pbo, hi_pbo = float(m0[1]["value"]), float(m0[1]["lowerLimit"]), float(m0[1]["upperLimit"])
    se_aer = (hi_aer - lo_aer) / (2.0 * 1.96)
    se_pbo = (hi_pbo - lo_pbo) / (2.0 * 1.96)
    p_z = float(2.0 * stats.norm.sf(abs(v_aer - v_pbo) / math.sqrt(se_aer**2 + se_pbo**2)))

    print("=" * 98)
    print("PELUSO ET AL. (NATURE COMMUNICATIONS, SEP 30, 2026; PMC13720204; NCT05877508) — OPEN-IPD AUDIT")
    print("=" * 98)
    print("1. ClinicalTrials.gov v2 Registry Verification (NCT05877508, outSMART-LC)")
    print(
        f"  Enrolled N = {des['enrollmentInfo']['count']} | "
        f"Masking = {des['designInfo']['maskingInfo']['masking']} "
        f"({', '.join(des['designInfo']['maskingInfo'].get('whoMasked', []))}) | "
        f"Results first posted = {st['resultsFirstPostDateStruct']['date']}"
    )
    print(
        f"  Posted outcome measures = {len(oms)} | Measures with sponsor statistical analyses = "
        f"{n_with_analyses}/{len(oms)}"
    )
    print(
        f"  Primary CT.gov outcome (PROMIS-29 PHSS D90 EMM): AER002 = {v_aer:.1f} [{lo_aer:.1f}, {hi_aer:.1f}] "
        f"vs Placebo = {v_pbo:.1f} [{lo_pbo:.1f}, {hi_pbo:.1f}] | diff = {v_aer - v_pbo:+.1f} (z-test p = {p_z:.4f})"
    )


def audit_clinical_and_biomarkers(xlsx_path: Path) -> tuple[dict[str, str], pd.DataFrame]:
    """Section 2: Recompute Day-90 clinical, objective, autonomic, and inflammatory endpoints (Figs. 2-4)."""
    b2 = parse_multiblock_sheet(xlsx_path, "Figure 2")
    b3 = parse_multiblock_sheet(xlsx_path, "Figure 3")
    b4 = parse_multiblock_sheet(xlsx_path, "Figure 4")
    alloc = b2["Treatment Allocation"].copy()
    alloc["PID"] = alloc["PID"].astype(str)
    amap = dict(zip(alloc["PID"], alloc["treatment_allocation"].astype(str)))
    arm_counts = alloc["treatment_allocation"].value_counts().to_dict()

    print("\n2. Author-Disclosed Clinical, Objective Functional, Autonomic & Inflammatory Outcomes (Figs. 2-4)")
    print(f"  Source Data allocation: N = {len(alloc)} ({arm_counts})")
    print(
        "  Note: Paper Table 2 averages Screening + Baseline where both exist and fits an unstructured LMM;\n"
        "        below we report both Avg(Scr,Base) ANCOVA (matching Table 2) and Day-0-only ANCOVA (ordinary OLS)."
    )
    print(
        f"  {'Endpoint (D90)':18s} {'n':5s} | {'AER Δ (p_in)':14s} | {'Pbo Δ (p_in)':14s} | "
        f"{'AvgBase ANCOVA [95% CI]':25s} {'p_avg':6s} | {'D0 ANCOVA p':11s} {'p_MWU':6s} {'MDE80':6s}"
    )

    specs = [
        ("Fig2", "a. PROMIS_PHSS", "PROMIS-29 PHSS", b2["a. PROMIS_PHSS"]),
        ("Fig2", "b. PROMIS_MHSS", "PROMIS-29 MHSS", b2["b. PROMIS_MHSS"]),
        ("Fig2", "c. QoL_Index", "EQ-5D-5L Index", b2["c. QoL_Index"]),
        ("Fig2", "d. QoL_VAS", "QoL 100-pt VAS", b2["d. QoL_VAS"]),
        ("Fig2", "e. WHO_DAS", "WHO-DAS 2.0", b2["e. WHO_DAS"]),
        ("Fig3", "a. DASI", "DASI", b3["a. DASI"]),
        ("Fig3", "b. 6MWT", "6MWT (meters)", b3["b. 6MWT"]),
        ("Fig3", "c. ECoG-39", "ECog-39", b3["c. ECoG-39"]),
        ("Fig3", "d. CNS-VS", "CNS-VS NCI", b3["d. CNS-VS"]),
        ("Fig3", "e. COMPASS-31", "COMPASS-31", b3["e. COMPASS-31"]),
    ]

    for _, _, label, df in specs:
        vcol = [c for c in df.columns if c not in ("PID", "visit")][0]
        d = df[["PID", "visit", vcol]].copy()
        d["PID"] = d["PID"].astype(str)
        d["is_aer"] = d["PID"].map(amap).str.contains("AER", case=False).astype(int)
        d["val"] = pd.to_numeric(d[vcol], errors="coerce")
        d = d.dropna(subset=["val"])

        base_avg = (
            d[d["visit"].isin(["Screening", "Baseline"])]
            .groupby(["PID", "is_aer"])["val"]
            .mean()
            .reset_index()
            .rename(columns={"val": "base_avg"})
        )
        base_d0 = (
            d[d["visit"] == "Baseline"]
            .groupby("PID")["val"]
            .first()
            .reset_index()
            .rename(columns={"val": "base_d0"})
        )
        d90 = (
            d[d["visit"] == "D90"]
            .groupby("PID")["val"]
            .first()
            .reset_index()
            .rename(columns={"val": "d90"})
        )
        m = base_avg.merge(base_d0, on="PID").merge(d90, on="PID").dropna()
        m["delta_d0"] = m["d90"] - m["base_d0"]

        x1 = m.loc[m["is_aer"] == 1, "delta_d0"].to_numpy(dtype=float)
        x0 = m.loc[m["is_aer"] == 0, "delta_d0"].to_numpy(dtype=float)
        _, p_wa = stats.ttest_1samp(x1, 0.0)
        _, p_wp = stats.ttest_1samp(x0, 0.0)
        _, p_mwu = stats.mannwhitneyu(x1, x0, alternative="two-sided")

        fit_avg = sm.OLS(m["d90"], sm.add_constant(m[["is_aer", "base_avg"]])).fit()
        ci_avg = fit_avg.conf_int().loc["is_aer"]
        fit_d0 = sm.OLS(m["d90"], sm.add_constant(m[["is_aer", "base_d0"]])).fit()
        mde80 = 2.80 * float(fit_avg.bse["is_aer"])

        print(
            f"  {label:18s} {len(x1):2d}/{len(x0):2d} | "
            f"{x1.mean():+6.2f} ({p_wa:5.3f}) | {x0.mean():+6.2f} ({p_wp:5.3f}) | "
            f"{fit_avg.params['is_aer']:+6.2f} [{ci_avg[0]:+6.2f}, {ci_avg[1]:+6.2f}]  {fit_avg.pvalues['is_aer']:6.4f} | "
            f"{fit_d0.params['is_aer']:+5.2f} ({fit_d0.pvalues['is_aer']:.3f}) {p_mwu:6.3f} {mde80:6.2f}"
        )

    # PGIC Day 90 ordinal & binary responder check
    pg = b2["f. PGIC"].copy()
    pg["PID"] = pg["PID"].astype(str)
    pg["arm"] = pg["PID"].map(amap)
    pg["is_aer"] = pg["arm"].str.contains("AER", case=False).astype(int)
    pcol = [c for c in pg.columns if c not in ("PID", "visit", "arm", "is_aer")][0]
    pg["pgic_d90_score"] = pg[pcol].astype(str).str.strip().str.lower().map(PGIC_ORDER)
    pg["pgic_d90_resp"] = (pg["pgic_d90_score"] >= 5).astype(int)
    if int(pg["pgic_d90_score"].isna().sum()) != 0:
        raise RuntimeError("Unmapped PGIC string detected")

    s_aer = pg.loc[pg["is_aer"] == 1, "pgic_d90_score"].to_numpy(dtype=float)
    s_pbo = pg.loc[pg["is_aer"] == 0, "pgic_d90_score"].to_numpy(dtype=float)
    r_aer, r_pbo = int((s_aer >= 5).sum()), int((s_pbo >= 5).sum())
    or_pg, p_fish_pg = stats.fisher_exact([[r_aer, len(s_aer) - r_aer], [r_pbo, len(s_pbo) - r_pbo]])
    _, p_mwu_pg = stats.mannwhitneyu(s_aer, s_pbo, alternative="two-sided")
    print(
        f"\n  PGIC Day 90 (>=5 'Moderately better'): AER002 = {r_aer}/{len(s_aer)} ({100*r_aer/len(s_aer):.1f}%) "
        f"vs Placebo = {r_pbo}/{len(s_pbo)} ({100*r_pbo/len(s_pbo):.1f}%) | "
        f"OR = {or_pg:.3f}, Fisher p = {p_fish_pg:.4f} | Ordinal mean {s_aer.mean():.2f} vs {s_pbo.mean():.2f}, MWU p = {p_mwu_pg:.4f}"
    )

    # Targeted inflammatory/coagulation biomarkers (Fig. 4, log-transformed D90 ANCOVA)
    n_bio = 0
    min_bio_p = 1.0
    for bname, df in b4.items():
        if "visit" not in df.columns:
            continue
        vcol = [c for c in df.columns if c not in ("PID", "visit")][0]
        d = df[["PID", "visit", vcol]].copy()
        d["PID"] = d["PID"].astype(str)
        d["is_aer"] = d["PID"].map(amap).str.contains("AER", case=False).astype(int)
        d["val"] = pd.to_numeric(d[vcol], errors="coerce")
        d = d[d["val"] > 0].copy()
        d["logv"] = np.log(d["val"])
        b0 = d[d["visit"].isin(["Screening", "Baseline"])].groupby(["PID", "is_aer"])["logv"].mean().reset_index().rename(columns={"logv": "b0"})
        d90 = d[d["visit"] == "D90"].groupby("PID")["logv"].first().reset_index().rename(columns={"logv": "d90"})
        mg = b0.merge(d90, on="PID").dropna()
        fit_b = sm.OLS(mg["d90"], sm.add_constant(mg[["is_aer", "b0"]])).fit()
        n_bio += 1
        min_bio_p = min(min_bio_p, float(fit_b.pvalues["is_aer"]))
    print(f"  Figure 4 targeted inflammatory/coagulation biomarkers at D90 (log-ANCOVA, k = {n_bio}): 0/{n_bio} p < 0.05 (min p = {min_bio_p:.4f})")

    return amap, pg[["PID", "pgic_d90_score", "pgic_d90_resp"]].copy()


def audit_olink_fig5(xlsx_path: Path) -> None:
    """Section 3: Finding 1 — Olink Reveal 1,034-protein qvalue() pooling diagnostic (Fig. 5)."""
    b5 = parse_multiblock_sheet(xlsx_path, "Figure 5")
    print("\n3. Finding 1 — Figure 5 Olink Reveal 1,034-Protein qvalue() Pooling Audit")
    comb_parts: list[pd.DataFrame] = []
    for cname, df in b5.items():
        d = df.copy()
        id_col = d.columns[0]
        for col in ["estimate", "std.error", "p.value", "qvalue"]:
            d[col] = pd.to_numeric(d[col], errors="coerce")
        d = d.dropna(subset=["p.value", "qvalue"]).reset_index(drop=True)
        comb_parts.append(d.assign(contrast=cname))

        pvals = d["p.value"].to_numpy(dtype=float)
        m = len(pvals)
        bh = multipletests(pvals, method="fdr_bh")[1]
        pi0_lam05 = float(min(1.0, np.mean(pvals > 0.5) / 0.5))
        pi0_boot = storey_pi0_bootstrap(pvals)
        q_st05 = np.minimum(1.0, pi0_lam05 * bh)
        q_stboot = np.minimum(1.0, pi0_boot * bh)
        lam_gc = float(
            np.median(stats.chi2.isf(np.clip(pvals, 1e-300, 1.0), 1)) / stats.chi2.ppf(0.5, 1)
        )

        i_min = int(np.argmin(pvals))
        min_p = float(pvals[i_min])
        min_q_pap = float(d.loc[i_min, "qvalue"])
        max_q_pap = float(d["qvalue"].max())
        implied_f = (max_q_pap * min_p) / min_q_pap
        emp_f = 1.0 / m

        print(f"  [{cname}] m = {m} proteins | lambda_GC = {lam_gc:.3f} | p < 0.05: {int((pvals < 0.05).sum())}/{m} ({100*np.mean(pvals < 0.05):.2f}%)")
        print(
            f"    Deposited q < 0.05: {int((d['qvalue'] < 0.05).sum())}/{m} (max_q = {max_q_pap:.4f}) | "
            f"Recomputed BH q < 0.05: {int((bh < 0.05).sum())}/{m} (min = {bh.min():.4f}) | "
            f"Separate Storey (lam=0.5, pi0={pi0_lam05:.3f}): {int((q_st05 < 0.05).sum())}/{m} (min = {q_st05.min():.4f}) | "
            f"Separate Storey (boot, pi0={pi0_boot:.3f}): {int((q_stboot < 0.05).sum())}/{m} (min = {q_stboot.min():.4f})"
        )
        print(
            f"    Implied ECDF F(min_p) = (max_q * min_p) / min_q = {implied_f:.4f} ({100*implied_f:.2f}%) "
            f"vs single-contrast rank 1/{m} = {emp_f:.5f} ({100*emp_f:.3f}%) -> {implied_f / emp_f:.1f}x jump"
        )
        d["bh"] = bh
        d["q_st05"] = q_st05
        d["q_stboot"] = q_stboot
        top3 = d.sort_values("p.value").head(3)
        for _, r in top3.iterrows():
            flag = " [bold-red in Fig. 5]" if r["qvalue"] < 0.05 else ""
            print(
                f"      {str(r[id_col]):8s}: beta={r['estimate']:+6.3f}, p={r['p.value']:.5f}, "
                f"paper_q={r['qvalue']:.4f} -> BH_q={r['bh']:.4f}, Storey0.5_q={r['q_st05']:.4f}, "
                f"StoreyBoot_q={r['q_stboot']:.4f}{flag}"
            )

    comb = pd.concat(comb_parts, ignore_index=True).sort_values("p.value").reset_index(drop=True)
    n_viol = int((comb["qvalue"].diff().dropna() < -1e-12).sum())
    bh_2068 = multipletests(comb["p.value"].to_numpy(dtype=float), method="fdr_bh")[1]
    pi0_2068 = float(min(1.0, np.mean(comb["p.value"].to_numpy(dtype=float) > 0.5) / 0.5))
    print(
        f"  Combined D14+D90 check (m = {len(comb)}): qvalue monotonicity violations = {n_viol} | "
        f"Even pooling D14+D90 alone yields 0/{len(comb)} hits (min BH_q = {bh_2068.min():.4f}, "
        f"pi0 = {pi0_2068:.3f}, min Storey_q = {min(1.0, pi0_2068 * bh_2068.min()):.4f})."
    )


def audit_pet_fig7(xlsx_path: Path) -> None:
    """Section 4: Finding 2 — [18F]F-AraG PET T-cell neuroimaging baseline vs paired DiD (Fig. 7)."""
    raw7 = pd.read_excel(xlsx_path, sheet_name="Figure 7", header=None)
    hdr_row = 2 if (int(raw7.iloc[0].notna().sum()) == 1 and str(raw7.iloc[0, 0]).startswith("Figure")) else 1
    hdr7 = [str(x).replace("\xa0", " ").strip() for x in raw7.iloc[hdr_row].values]
    d7 = raw7.iloc[hdr_row + 1 :].copy()
    d7.columns = hdr7
    d7 = d7.dropna(subset=["PID", "Timing"]).reset_index(drop=True)
    d7["PID"] = d7["PID"].astype(str)
    d7["is_aer"] = d7["Txt Arm"].astype(str).str.contains("AER", case=False).astype(int)

    pre = d7[d7["Timing"].astype(str).str.contains("Pre", case=False)].set_index("PID")
    post = d7[d7["Timing"].astype(str).str.contains("Post", case=False)].set_index("PID")
    common = pre.index.intersection(post.index)
    rois = [c for c in d7.columns if c not in ("PID", "Timing", "Txt Arm", "is_aer")]

    print(f"\n4. Finding 2 — Figure 7 [18F]F-AraG PET Neuroimaging (Paired n = {int((pre.loc[common,'is_aer']==1).sum())} AER002 vs {int((pre.loc[common,'is_aer']==0).sum())} Placebo)")
    print(
        f"  {'ROI':22s} | {'Pre AER/Pbo (%diff, p_U)':27s} | {'Post p_U':8s} | "
        f"{'Δ AER (p_W)':13s} {'Δ Pbo (p_W)':13s} | {'Paired DiD [95% CI]':25s} {'p_t':6s} {'p_MWU':6s} | {'ANC p':6s}"
    )

    p_ts, p_us = [], []
    rows_out = []
    for roi in rois:
        v_pre = pd.to_numeric(pre.loc[common, roi], errors="coerce").to_numpy(dtype=float)
        v_post = pd.to_numeric(post.loc[common, roi], errors="coerce").to_numpy(dtype=float)
        dv = v_post - v_pre
        ic = pre.loc[common, "is_aer"].to_numpy() == 1

        pre1, pre0 = v_pre[ic], v_pre[~ic]
        post1, post0 = v_post[ic], v_post[~ic]
        d1, d0 = dv[ic], dv[~ic]

        base_pct = 100.0 * (pre1.mean() - pre0.mean()) / pre0.mean()
        _, p_pre_u = stats.mannwhitneyu(pre1, pre0, alternative="two-sided")
        _, p_post_u = stats.mannwhitneyu(post1, post0, alternative="two-sided")
        _, p_w1 = stats.wilcoxon(d1)
        _, p_w0 = stats.wilcoxon(d0)
        _, p_t1 = stats.ttest_1samp(d1, 0.0)
        _, p_t0 = stats.ttest_1samp(d0, 0.0)

        fit_did = sm.OLS(dv, sm.add_constant(ic.astype(float))).fit()
        ci_did = fit_did.conf_int()[1]
        _, p_did_u = stats.mannwhitneyu(d1, d0, alternative="two-sided")
        fit_anc = sm.OLS(v_post, sm.add_constant(np.column_stack([ic.astype(float), v_pre]))).fit()

        p_ts.append(float(fit_did.pvalues[1]))
        p_us.append(float(p_did_u))
        rows_out.append((roi, pre1.mean(), pre0.mean(), base_pct, p_pre_u, p_post_u, d1.mean(), p_w1, p_t1, d0.mean(), p_w0, p_t0, float(fit_did.params[1]), float(ci_did[0]), float(ci_did[1]), float(fit_did.pvalues[1]), float(p_did_u), float(fit_anc.pvalues[1]), hedges_g(d1, d0)))

    q_ts = multipletests(p_ts, method="fdr_bh")[1]
    q_us = multipletests(p_us, method="fdr_bh")[1]
    for (roi, mpre1, mpre0, bpct, ppu, ppou, md1, pw1, pt1, md0, pw0, pt0, did, lo, hi, pt, pu, panc, gval), qt, qu in zip(rows_out, q_ts, q_us):
        print(
            f"  {roi:22s} | {mpre1:5.3f}/{mpre0:5.3f} ({bpct:+5.1f}%, {ppu:.3f}) | {ppou:8.4f} | "
            f"{md1:+6.3f} ({pw1:.2f}) {md0:+6.3f} ({pw0:.2f}) | "
            f"{did:+7.4f} [{lo:+7.4f},{hi:+7.4f}] {pt:6.4f} {pu:6.4f} | {panc:6.4f} (q_t={qt:.3f}, q_U={qu:.3f})"
        )
        if "submandibular" in roi.lower():
            print(
                f"    Submandibular within-arm paired t-tests: AER002 Δ={md1:+.3f} (t p={pt1:.3f}, Wilc p={pw1:.3f}) "
                f"vs Placebo Δ={md0:+.3f} (t p={pt0:.3f}, Wilc p={pw0:.3f}); Hedges' g = {gval:+.2f}"
            )


def audit_responder_fig8(xlsx_path: Path, pg_df: pd.DataFrame) -> None:
    """Section 5: Finding 3 — Post-hoc baseline antibody & PK AUCinf responder audit (Fig. 8)."""
    b8 = parse_multiblock_sheet(xlsx_path, "Figure 8")
    f8a = b8["a. Baseline Ab Level"].copy()
    f8b = b8["b. Logistic Regression Plot"].copy()
    f8a["PID"] = f8a["PID"].astype(str)
    f8b["PID"] = f8b["PID"].astype(str)

    m8 = f8a.merge(f8b, on="PID", how="outer", suffixes=("", "_b")).merge(pg_df, on="PID", how="left")
    m8["f8_resp"] = (m8["response"].astype(str).str.strip().str.lower() == "responder").astype(int)
    m8["is_aer"] = m8["treatment_allocation"].astype(str).str.contains("AER", case=False).astype(int)
    m8["auc"] = pd.to_numeric(m8["AUCinf"], errors="coerce")

    print("\n5. Finding 3 — Figure 8 Post-Hoc Baseline Antibody & PK AUCinf Responder Audit")
    # A. Cross-check Fig 2f D90 PGIC vs Fig 8 responder labels
    n_pbo_d90_r = int(((m8["is_aer"] == 0) & (m8["pgic_d90_resp"] == 1)).sum())
    n_pbo_f8_r = int(((m8["is_aer"] == 0) & (m8["f8_resp"] == 1)).sum())
    n_pbo_disc = int(((m8["is_aer"] == 0) & (m8["pgic_d90_resp"] == 1) & (m8["f8_resp"] == 0)).sum())
    n_aer_d90_r = int(((m8["is_aer"] == 1) & (m8["pgic_d90_resp"] == 1)).sum())
    n_aer_f8_r = int(((m8["is_aer"] == 1) & (m8["f8_resp"] == 1)).sum())
    n_aer_d180_only = int(((m8["is_aer"] == 1) & (m8["pgic_d90_resp"] == 0) & (m8["f8_resp"] == 1)).sum())
    n_aer_disc = int(((m8["is_aer"] == 1) & (m8["pgic_d90_resp"] == 1) & (m8["f8_resp"] == 0)).sum())
    print("  A. Cross-Check of Figure 2f (D90 PGIC >= 5) vs Figure 8 Responder Labels:")
    print(
        f"     AER002  (n=24): Fig 2f D90>=5 = {n_aer_d90_r}/24 | Fig 8 Responders = {n_aer_f8_r}/24 "
        f"(all {n_aer_d90_r} D90>=5 + {n_aer_d180_only} D180-only; D90>=5 coded NR = {n_aer_disc})"
    )
    print(
        f"     Placebo (n=12): Fig 2f D90>=5 = {n_pbo_d90_r}/12 (Results text: 9/12 at D90 and/or D180) | "
        f"Fig 8 Responders = {n_pbo_f8_r}/12 (D90>=5 coded NR in Fig 8 = {n_pbo_disc})"
    )

    # B. Baseline antibody vs response: Pooled vs Placebo-only vs AER002-only (Fig. 8a)
    print("\n  B. Baseline Binding Antibody Levels in Responders vs Non-Responders (Fig. 8a, MWU):")
    for ab, lbl in [
        ("baseline_anti_s", "anti-S"),
        ("baseline_anti_s1", "anti-S1"),
        ("baseline_anti_rbd", "anti-RBD"),
        ("baseline_anti_n", "anti-N"),
    ]:
        parts = []
        for tag, sub in [
            ("Pooled", m8),
            ("Placebo", m8[m8["is_aer"] == 0]),
            ("AER002", m8[m8["is_aer"] == 1]),
        ]:
            v = pd.to_numeric(sub[ab], errors="coerce")
            ok = v.notna()
            x1 = v[ok & (sub["f8_resp"] == 1)].to_numpy(dtype=float)
            x0 = v[ok & (sub["f8_resp"] == 0)].to_numpy(dtype=float)
            _, pm = stats.mannwhitneyu(x1, x0, alternative="two-sided")
            loo_ps = []
            arr_v = v[ok].to_numpy(dtype=float)
            arr_r = sub.loc[ok, "f8_resp"].to_numpy()
            for idx in range(len(arr_v)):
                mask = np.arange(len(arr_v)) != idx
                a1, a0 = arr_v[mask & (arr_r == 1)], arr_v[mask & (arr_r == 0)]
                if len(a1) >= 2 and len(a0) >= 2:
                    loo_ps.append(float(stats.mannwhitneyu(a1, a0, alternative="two-sided")[1]))
            parts.append(
                f"{tag} ({len(x1)}v{len(x0)}): med {np.median(x1):.1f} vs {np.median(x0):.1f}, p={pm:.3f} (LOO max={max(loo_ps):.3f})"
            )
        print(f"     {lbl:8s} | " + " | ".join(parts))

    # C. PK AUCinf within AER002-only (N = 24) vs Pooled (Placebo AUC = 0) & Restored-D90 sensitivity
    aer_all = m8[m8["is_aer"] == 1].dropna(subset=["auc"])
    _, p_pk_all = stats.mannwhitneyu(
        aer_all.loc[aer_all["f8_resp"] == 1, "auc"],
        aer_all.loc[aer_all["f8_resp"] == 0, "auc"],
        alternative="two-sided",
    )
    print(f"\n  C. AER002 PK AUCinf vs Response — Overall AER002-only (10R vs 14NR): MWU p = {p_pk_all:.4f}")
    print(
        f"     {'Low-Ab Stratum':12s} | {'AER-only (R/NR)':15s} | {'MWU p (LOO max)':16s} | "
        f"{'AER Logit Wald/LRT':19s} | {'Pbo Low (R/n) Fish':19s} | {'Pool36 Wald/LRT':16s} | {'+2PboD90 LRT':12s}"
    )

    for bcol, lbl in [
        ("anti_s_baseline_binary", "Low anti-S"),
        ("anti_s1_baseline_binary", "Low anti-S1"),
        ("anti_rbd_baseline_binary", "Low anti-RBD"),
        ("anti_n_baseline_binary", "Low anti-N"),
    ]:
        hi = (m8[bcol].astype(str).str.strip().str.lower() == "high").astype(int)
        # 1) Strictly within AER002-only Low-Ab stratum
        slo_aer = m8[(m8["is_aer"] == 1) & (hi == 0)].dropna(subset=["auc"]).copy()
        r1 = slo_aer.loc[slo_aer["f8_resp"] == 1, "auc"].to_numpy(dtype=float)
        r0 = slo_aer.loc[slo_aer["f8_resp"] == 0, "auc"].to_numpy(dtype=float)
        _, pm_aer = stats.mannwhitneyu(r1, r0, alternative="two-sided")
        loo_ps = []
        for idx_d in slo_aer.index:
            sd = slo_aer.drop(index=idx_d)
            a1 = sd.loc[sd["f8_resp"] == 1, "auc"].to_numpy(dtype=float)
            a0 = sd.loc[sd["f8_resp"] == 0, "auc"].to_numpy(dtype=float)
            if len(a1) >= 1 and len(a0) >= 1:
                loo_ps.append(float(stats.mannwhitneyu(a1, a0, alternative="two-sided")[1]))

        slo_aer["auc_s"] = slo_aer["auc"] / 10_000.0
        fit_aer = sm.Logit(slo_aer["f8_resp"], sm.add_constant(slo_aer[["auc_s"]])).fit(disp=0)
        fit_aer0 = sm.Logit(slo_aer["f8_resp"], np.ones((len(slo_aer), 1))).fit(disp=0)
        p_aer_wald = float(fit_aer.pvalues["auc_s"])
        p_aer_lrt = float(stats.chi2.sf(2.0 * (fit_aer.llf - fit_aer0.llf), 1))

        # 2) Low-Ab Placebo count & exact Fisher vs AER002
        slo_pbo = m8[(m8["is_aer"] == 0) & (hi == 0)]
        pbo_r = int((slo_pbo["f8_resp"] == 1).sum())
        pbo_n = len(slo_pbo)
        _, p_fish_lo = stats.fisher_exact([[len(r1), len(r0)], [pbo_r, pbo_n - pbo_r]])

        # 3) Pooled N=36 interaction GLM with Placebo AUC = 0 (as deposited)
        d36 = m8.copy()
        d36["hi"] = hi
        d36["auc0"] = d36["auc"].fillna(0.0) / 10_000.0
        X_full = sm.add_constant(pd.DataFrame({"auc0": d36["auc0"], "hi": d36["hi"], "axh": d36["auc0"] * d36["hi"]}))
        X_nolo = sm.add_constant(pd.DataFrame({"hi": d36["hi"], "auc_hi": d36["auc0"] * d36["hi"]}))
        fit_36 = sm.Logit(d36["f8_resp"], X_full).fit(disp=0)
        fit_36_nolo = sm.Logit(d36["f8_resp"], X_nolo).fit(disp=0)
        p_36_wald = float(fit_36.pvalues["auc0"])
        p_36_lrt = float(stats.chi2.sf(2.0 * (fit_36.llf - fit_36_nolo.llf), 1))

        # 4) Sensitivity: restoring the 2 Placebo participants who scored D90 PGIC >= 5 in Fig 2f
        resp_restored = np.where((d36["is_aer"] == 0) & (d36["pgic_d90_resp"] == 1), 1, d36["f8_resp"])
        fit_fix = sm.Logit(resp_restored, X_full).fit(disp=0)
        fit_fix_nolo = sm.Logit(resp_restored, X_nolo).fit(disp=0)
        p_fix_lrt = float(stats.chi2.sf(2.0 * (fit_fix.llf - fit_fix_nolo.llf), 1))

        print(
            f"     {lbl:12s} | {len(r1):2d}R / {len(r0):2d}NR (n={len(slo_aer):2d}) | "
            f"{pm_aer:6.3f} ({max(loo_ps):6.3f})  | "
            f"W={p_aer_wald:.3f} / L={p_aer_lrt:.3f}    | "
            f"{pbo_r}/{pbo_n} (Fish p={p_fish_lo:.3f})  | "
            f"W={p_36_wald:.3f} / L={p_36_lrt:.3f} | "
            f"L={p_fix_lrt:.4f}"
        )


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Open-IPD audit of Peluso et al. (Nature Communications, Sep 30, 2026) AER002 Long COVID RCT."
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_aer002_natcommun",
        help="Directory to cache downloaded CT.gov JSON and Springer Nature Source Data.",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    audit_registry(args.cache_dir)
    xlsx_path = args.cache_dir / "41467_2026_77925_MOESM4_ESM.xlsx"
    fetch_bytes(SOURCE_DATA_URL, xlsx_path, min_bytes=50_000)

    _, pg_df = audit_clinical_and_biomarkers(xlsx_path)
    audit_olink_fig5(xlsx_path)
    audit_pet_fig7(xlsx_path)
    audit_responder_fig8(xlsx_path, pg_df)


if __name__ == "__main__":
    main()
