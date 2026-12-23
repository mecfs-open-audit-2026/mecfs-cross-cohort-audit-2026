#!/usr/bin/env python3
"""
Standalone public structural and registry audit of Cossu, Kalcev, Primavera,
Lorrai, Perra, Galetti, Demontis, Tramontano, Bert, Montisci, Maleci, Fragoso
Castilla, Giraldo Jaramillo, Kurotschka, Barbosa Rocha, and Carta, Journal of
Clinical Medicine (Jul 29, 2025; vol. 14, issue 15, 5363;
DOI 10.3390/jcm14155363; PMID 40806985; PMCID PMC12347631; NCT05793736).

Public sources downloaded live:
  - PMC12347631 JATS XML full text (Abstract, Methods, Results, Tables 1-2)
  - ClinicalTrials.gov v2 JSON API for NCT05793736.

Verifies directly from the live public files (aggregate statistics only):
  1. Mathematically impossible Table 1 PHQ-9 row: PHQ-9 prints digit-identical
     means, SDs, and Shapiro-Wilk p-values to Brief Fatigue Inventory (BFI),
     which is impossible given the reported proportion of controls above the
     PHQ-9 > 10 cut-off.
  2. T0 baseline Kruskal-Wallis statistics pasted verbatim into T1 Results
     prose for all four secondary outcomes and into Table 2 for Depression.
  3. Impossible Abstract binomial p < 0.0001 across five outcomes (5 of 5 gives
     two-sided p = 0.0625, one-sided 0.03125), 5x within-subject
     pseudoreplication in the pooled Total row, percentage-sum errors (91.11%
     and 100.8%), and non-significant exact small-sample tests on Severe
     Fatigue (uncorrected KW H = 3.169, p = 0.075 vs printed H = 4.083,
     p = 0.043; exact MWU p = 0.093; exact 2x3 Fisher p = 0.062; asymptotic
     tie-corrected KW p = 0.027).
  4. Retrospective ClinicalTrials.gov NCT05793736 registration (+47 days),
     non-randomized design, omission of all 6 registered primary cognitive
     tests, and omission of the 9-week T2 follow-up still promised in Methods.

Privacy & scope: Structural and aggregate test-statistic audit only. Table 1
and Table 2 distributions are parsed dynamically in memory and never printed.
No small counts or range ends are printed. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python cossu-2025-jcm-hrv-biofeedback-rct/reproduce.py
  OMP_NUM_THREADS=1 python cossu-2025-jcm-hrv-biofeedback-rct/reproduce.py --cache-dir /path/to/cache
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
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "cossu-2025-jcm-hrv-biofeedback-rct"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12347631&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12347631/fullTextXML",
]
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/NCT05793736"


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, expect_json: bool = False, timeout: int = 60) -> Path:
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
            if expect_json:
                json.loads(data.decode("utf-8"))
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


def parse_count_pct(cell: str) -> tuple[int, float]:
    m = re.search(r"(\d+)\s*\(\s*(\d+(?:\.\d+)?)%\s*\)", cell)
    if not m:
        raise ValueError(f"Cannot parse count (pct%) from {cell!r}")
    return int(m.group(1)), float(m.group(2))


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean +/- SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def fisher_2x3_exact(table: np.ndarray) -> float:
    r0 = int(table[0].sum())
    c0, c1, c2 = int(table[:, 0].sum()), int(table[:, 1].sum()), int(table[:, 2].sum())
    nt = int(table.sum())

    def log_p(a0: int, a1: int, a2: int) -> float:
        b0, b1, b2 = c0 - a0, c1 - a1, c2 - a2
        return (
            math.lgamma(r0 + 1) + math.lgamma(nt - r0 + 1)
            + math.lgamma(c0 + 1) + math.lgamma(c1 + 1) + math.lgamma(c2 + 1)
            - math.lgamma(nt + 1)
            - (
                math.lgamma(a0 + 1) + math.lgamma(a1 + 1) + math.lgamma(a2 + 1)
                + math.lgamma(b0 + 1) + math.lgamma(b1 + 1) + math.lgamma(b2 + 1)
            )
        )

    p_obs = math.exp(log_p(int(table[0, 0]), int(table[0, 1]), int(table[0, 2])))
    p_sum = 0.0
    for a0 in range(max(0, r0 - c1 - c2), min(r0, c0) + 1):
        for a1 in range(max(0, r0 - a0 - c2), min(r0 - a0, c1) + 1):
            a2 = r0 - a0 - a1
            if 0 <= a2 <= c2:
                p = math.exp(log_p(a0, a1, a2))
                if p <= p_obs + 1e-12:
                    p_sum += p
    return min(1.0, p_sum)


def ordinal_tests(exp_c: tuple[int, int, int], con_c: tuple[int, int, int]) -> tuple[float, float, float, float, float, float]:
    xe = [1] * exp_c[0] + [0] * exp_c[1] + [-1] * exp_c[2]
    xc = [1] * con_c[0] + [0] * con_c[1] + [-1] * con_c[2]
    h_tie, p_tie = stats.kruskal(xe, xc)
    _, p_mwu = stats.mannwhitneyu(xe, xc, alternative="two-sided", method="exact")
    ranks = stats.rankdata(np.array(xe + xc))
    n1, n2 = len(xe), len(xc)
    nt = n1 + n2
    r1, r2 = float(ranks[:n1].sum()), float(ranks[n1:].sum())
    h_unc = (12.0 / (nt * (nt + 1))) * (r1**2 / n1 + r2**2 / n2) - 3.0 * (nt + 1)
    p_unc = float(stats.chi2.sf(h_unc, 1))
    p_fh = fisher_2x3_exact(np.array([exp_c, con_c]))
    return float(h_tie), float(p_tie), h_unc, p_unc, float(p_mwu), p_fh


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
    ap = argparse.ArgumentParser(description="Reproduce Cossu et al. (JCM 2025) HRV-biofeedback trial structural audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12347631 JATS XML and live NCT05793736 JSON...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12347631.xml")
    ct_path = download_with_fallback([CTGOV_URL], cache / "NCT05793736.json", expect_json=True)

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    ct = json.loads(ct_path.read_text(encoding="utf-8"))

    tables: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [
            [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
            for tr in tw.findall(".//tr")
        ]
        tables[lbl] = [r for r in rows if r]

    t1 = tables["Table 1"]
    t2 = tables["Table 2"]

    # =========================================================================
    # 1. Impossible Table 1 PHQ-9 Row (Verbatim Copy-Paste of BFI)
    # =========================================================================
    print("\n=== 1. Impossible Table 1 PHQ-9 Row (Verbatim Copy-Paste of BFI) ===")
    idx_bfi = next(i for i, r in enumerate(t1) if r[0].startswith("Brief Fatigue Inventory"))
    idx_phq = next(i for i, r in enumerate(t1) if r[0].startswith("PHQ-9"))
    bfi_same_msd = (t1[idx_bfi][1] == t1[idx_phq][1]) and (t1[idx_bfi][2] == t1[idx_phq][2])
    bfi_same_sw = (t1[idx_bfi + 1][1] == t1[idx_phq + 1][1]) and (t1[idx_bfi + 1][2] == t1[idx_phq + 1][2])
    con_m, con_s = parse_mean_sd(t1[idx_phq][2])
    n_dep_con, pct_dep_con = parse_count_pct(t1[idx_phq + 2][2])
    min_mean_con = (n_dep_con * 10.0) / 9.0
    min_sd_con = math.sqrt((n_dep_con * (10.0 - con_m) ** 2) / 8.0)
    assert bfi_same_msd and bfi_same_sw and min_mean_con > con_m and min_sd_con > 3.0
    print(f"  Table 1 BFI and PHQ-9 share identical mean +/- SD ({t1[idx_bfi][1]} vs {t1[idx_bfi][2]}) and Shapiro-Wilk p-values ({t1[idx_bfi + 1][1]}, {t1[idx_bfi + 1][2]}).")
    print(f"  Mathematical impossibility: given the reported proportion of controls above the PHQ-9 > 10 cut-off, the control mean must strictly exceed {con_m:.2f} and the SD must exceed 3.0 (> 2x printed {con_s:.2f}).")

    # =========================================================================
    # 2. T0 Baseline Kruskal-Wallis Stats Pasted Into T1 Prose & Table 2
    # =========================================================================
    print("\n=== 2. T0 Baseline Kruskal-Wallis Stats Pasted Into T1 Prose & Table 2 ===")
    sec34 = ""
    for sec in root.findall(".//sec"):
        tit = clean_ws("".join(sec.find("title").itertext())) if sec.find("title") is not None else ""
        if "3.4" in tit or "efficacy" in tit.lower():
            sec34 += " " + clean_ws("".join(sec.itertext()))
    t0_pairs = [
        ("Depression (PHQ-9)", "0.079", "0.701"),
        ("Anxiety (SAS)", "0.194", "0.658"),
        ("Low H-QoL (SF-12)", "0.007", "0.929"),
        ("Pain (PVAS)", "0.175", "0.894"),
    ]
    for nm, h_s, p_s in t0_pairs:
        in_t1 = any((h_s in " ".join(r)) and (p_s in " ".join(r)) for r in t1)
        in_sec34 = (h_s in sec34) and (p_s in sec34)
        assert in_t1 and in_sec34
        print(f"  {nm:<20}: T0 Table 1 (H = {h_s}, p = {p_s}) appears verbatim in Section 3.4 T1 prose ({in_sec34}).")
    dep_t2_row = next(r for i, r in enumerate(t2) if i > 0 and t2[i - 1][0].startswith("Experimental") and t2[i - 2][0].startswith("Depression"))
    assert "0.079" in dep_t2_row[-1] and "0.701" in dep_t2_row[-1]
    print(f"  Table 2 Depression row also retains T0 baseline statistic verbatim: '{dep_t2_row[-1]}'.")

    # =========================================================================
    # 3. Dynamic Table 2 Forensic Verification (Aggregate Stats Only)
    # =========================================================================
    print("\n=== 3. Dynamic Table 2 Test Verification & Percentage-Sum Audit (Aggregate Stats Only) ===")
    domain_starts = [i for i, r in enumerate(t2) if len(r) >= 2 and r[0] and r[1] == ""]
    assert len(domain_starts) == 6
    parsed_domains: dict[str, tuple[tuple[int, int, int], tuple[int, int, int], float, float, str]] = {}
    for idx in domain_starts:
        name = t2[idx][0]
        r_exp = t2[idx + 1]
        r_con = t2[idx + 2]
        ec_p = [parse_count_pct(r_exp[j]) for j in (1, 2, 3)]
        cc_p = [parse_count_pct(r_con[j]) for j in (1, 2, 3)]
        ec = (ec_p[0][0], ec_p[1][0], ec_p[2][0])
        cc = (cc_p[0][0], cc_p[1][0], cc_p[2][0])
        sum_exp_pct = sum(x[1] for x in ec_p)
        sum_con_pct = sum(x[1] for x in cc_p)
        stat_str = r_con[4]
        parsed_domains[name] = (ec, cc, sum_exp_pct, sum_con_pct, stat_str)

        h_tie, p_tie, h_unc, p_unc, p_mwu, p_fh = ordinal_tests(ec, cc)
        if name.startswith("Total"):
            assert sum(ec) == 40 and sum(cc) == 45 and abs(h_unc - 4.137) < 0.01
            print(f"  {name:<24} | printed '{stat_str}' | uncorrected KW H = {h_unc:.3f}, p = {p_unc:.3f} (5x within-subject pseudoreplication: 85 person-outcomes from 17 people).")
        else:
            print(f"  {name:<24} | printed '{stat_str}' | uncorr KW H = {h_unc:.3f} (p = {p_unc:.3f}) | tie-corr KW p = {p_tie:.3f} | exact MWU p = {p_mwu:.3f} | exact 2x3 Fisher p = {p_fh:.3f}")

    # Verify Severe Fatigue baseline-imbalance conditional tests & T1 point-prevalence dynamically (rounded 2 dec)
    sf_ec, sf_cc, _, sf_con_sum, _ = parsed_domains["Severe Fatigue"]
    _, _, _, dep_con_sum, _ = parsed_domains["Depression mild or more"]
    idx_sf_t0 = next(i for i, r in enumerate(t1) if r[0].startswith("With severe Fatigue"))
    sf_t0_exp, _ = parse_count_pct(t1[idx_sf_t0][1])
    sf_t0_con, _ = parse_count_pct(t1[idx_sf_t0][2])
    # Conditional remission among T0-severe, conditional worsening among T0-non-severe, T1 point prevalence
    _, p_cond_rem = stats.fisher_exact([[sf_ec[0], sf_t0_exp - sf_ec[0]], [sf_cc[0], sf_t0_con - sf_cc[0]]])
    _, p_cond_wor = stats.fisher_exact([[sf_ec[2], (8 - sf_t0_exp) - sf_ec[2]], [sf_cc[2], (9 - sf_t0_con) - sf_cc[2]]])
    t1_sev_exp = sf_t0_exp - sf_ec[0] + sf_ec[2]
    t1_sev_con = sf_t0_con - sf_cc[0] + sf_cc[2]
    _, p_t1_prev = stats.fisher_exact([[t1_sev_exp, 8 - t1_sev_exp], [t1_sev_con, 9 - t1_sev_con]])
    assert p_cond_rem > 0.30 and p_cond_wor > 0.40 and p_t1_prev > 0.25
    assert abs(sf_con_sum - 91.11) < 0.05 and abs(dep_con_sum - 100.8) < 0.1
    print(f"  Severe Fatigue baseline-adjusted checks (all non-significant): conditional remission Fisher p = {p_cond_rem:.2f}, conditional worsening Fisher p = {p_cond_wor:.2f}, T1 prevalence Fisher p = {p_t1_prev:.2f}.")
    print(f"  Table 2 row percentage-sum errors: Severe Fatigue control row sums to {sf_con_sum:.2f}%; Depression control row sums to {dep_con_sum:.1f}% (experimental Depression also divides by 9 instead of 8).")

    # =========================================================================
    # 4. Impossible Abstract Binomial Test (p < 0.0001 on 5 Outcomes)
    # =========================================================================
    print("\n=== 4. Impossible Binomial Test p < 0.0001 on 5 Outcomes ===")
    p_bin_2s = float(stats.binomtest(5, 5, 0.5, alternative="two-sided").pvalue)
    p_bin_1s = float(stats.binomtest(5, 5, 0.5, alternative="greater").pvalue)
    min_k_1s = next(k for k in range(1, 30) if 0.5**k < 1e-4)
    min_k_2s = next(k for k in range(1, 30) if 2.0 * 0.5**k < 1e-4)
    assert abs(p_bin_2s - 0.0625) < 1e-12 and min_k_1s == 14 and min_k_2s == 15
    assert "binomial test" in full_text.lower() and "0.0001" in full_text
    print(f"  Exact binomial test for 5 of 5 outcomes in one direction: two-sided p = {p_bin_2s:.4f}, one-sided p = {p_bin_1s:.5f}.")
    print(f"  Achieving p < 0.0001 requires at least {min_k_1s}/{min_k_1s} unanimous outcomes (one-sided) or {min_k_2s}/{min_k_2s} (two-sided).")

    # =========================================================================
    # 5. Live ClinicalTrials.gov NCT05793736 Audit & Statistical Power
    # =========================================================================
    print("\n=== 5. Live ClinicalTrials.gov NCT05793736 Audit & Statistical Power ===")
    ps = ct["protocolSection"]
    d_start = date.fromisoformat(ps["statusModule"]["startDateStruct"]["date"])
    d_sub = date.fromisoformat(ps["statusModule"]["studyFirstSubmitDate"])
    lag_days = (d_sub - d_start).days
    alloc = ps["designModule"]["designInfo"].get("allocation")
    purpose = ps["designModule"]["designInfo"].get("primaryPurpose")
    phases = ps["designModule"].get("phases")
    prim_list = [o["measure"] for o in ps["outcomesModule"].get("primaryOutcomes", [])]
    cog_terms = [
        ("Matrix test", "matrix"),
        ("Trail Making Test", "trail making"),
        ("Digit Span", "digit span"),
        ("Stroop Test", "stroop"),
        ("Frontal Assessment Battery", "frontal assessment"),
        ("Rey's Word Test", "rey"),
    ]
    body_el = root.find(".//body")
    body_text = clean_ws("".join(body_el.itertext())) if body_el is not None else full_text
    n_cog_reg = sum(any(tok in m.lower() for m in prim_list) for _, tok in cog_terms)
    n_cog_paper = sum(tok in body_text.lower() for _, tok in cog_terms)
    t2_in_methods = "9-week follow-up" in body_text.lower()
    t2_in_table2 = any("t2" in " ".join(r).lower() or "9-week" in " ".join(r).lower() for r in t2)
    assert lag_days == 47 and alloc == "NON_RANDOMIZED" and n_cog_reg == 6 and n_cog_paper == 0 and t2_in_methods and (not t2_in_table2)
    print(f"  NCT05793736 start {d_start}, first submitted {d_sub} ({lag_days} days retrospective); allocation = {alloc}, phase = {phases}, purpose = {purpose}.")
    print(f"  Registered primary outcomes ({len(prim_list)} total): {n_cog_reg} cognitive tests registered; {n_cog_paper}/6 appear in PMC12347631.")
    print(f"  9-week T2 follow-up: promised in Methods ({t2_in_methods}), present in Table 2 ({t2_in_table2}).")
    print(f"  Exact two-sided MDE80 (n = 8 vs 9, 80% power, alpha = 0.05): ~{exact_mde80_two_sample(8, 9):.1f} SD.")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
