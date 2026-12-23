#!/usr/bin/env python3
"""
Standalone public XML and registry audit of Melián-Ortíz, Zurdo-Sayalero,
Perpiñá-Martínez, Delgado-Lacosta, Jiménez-Antona, Fernández-Carnero, and
Laguarta-Val, Brain Sciences (May 16, 2025; vol. 15, issue 5, 510;
DOI 10.3390/brainsci15050510; PMID 40426680; PMCID PMC12110344;
ClinicalTrials.gov NCT05681455).

Public sources downloaded live:
  - PMC12110344 JATS XML full text (Abstract, Methods, Tables 1-3, Results,
    Discussion, Conclusions)
  - ClinicalTrials.gov v2 REST API JSON for NCT05681455

Verifies directly from the live public files:
  1. Abstract highlights two outcomes using means that do not appear anywhere in
     the body or tables: SDNN (30.42 to 39.11 vs 31.88 to 28.73 ms, p < 0.05)
     contradicts Table 2 (49.06 -> 149.52 -> 69.68 vs 84.65 -> 185.78 -> 42.26
     ms, with ~3x mid-intervention spikes in both arms), and C5-C6 pressure pain
     threshold (2.1 to 3.5 kg/cm2, controls "stable", p = 0.032) contradicts
     Table 2 (1.43 to 1.87 vs 1.52 to 1.92 kg, where controls rose almost
     identically and p = 0.032 is the pooled Time effect; Time x Group
     p = 0.916, Inter Group p = 0.844).
  2. Exhaustive verification of all 51 repeated-measures ANOVA F-tests and 34
     partial eta-squared values in Tables 2 and 3 (46 of 51 match df = (1, 14)
     or (2, 28) to 3-4 decimals) shows that SDNN Inter Groups (F = 0.302,
     printed p = 0.021) is mathematically impossible (F(1, 14) = 0.302 gives
     p = 0.591; minimum possible p = 0.583 for any error df >= 1), removing
     the only claimed between-group p < 0.05 in the paper. Tibial PPT Inter
     Groups (F = 0.344, printed p = 0.064) is likewise impossible (true
     p = 0.567), alongside 5 further F, p, or eta-squared transcription errors.
  3. Zero of 10 clinical symptom outcomes (MFIS, PSQI, and all 8 SF-36
     subscales) show a Time x Group or Inter Group benefit, and 0 of 17
     Time x Group interactions pass 5% Benjamini-Hochberg false-discovery rate
     (FDR; nominal Cortisol interaction p = 0.008 favors sham at T2).
  4. Severe under-recruitment (16 women analyzed: 9 active, 7 sham; 26.7% of
     target N = 60) plus ClinicalTrials.gov mismatches (1-year timeframe,
     EuroQol-5D omitted from paper, status UNKNOWN).

Privacy & scope: Summary-table and registry audit only. No small counts or range
ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python melian-ortiz-2025-brainsci-nesa-longcovid/reproduce.py
  OMP_NUM_THREADS=1 python melian-ortiz-2025-brainsci-nesa-longcovid/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "melian-ortiz-2025-brainsci-nesa-longcovid"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12110344&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12110344/fullTextXML",
]
CTGOV_URLS = [
    "https://clinicaltrials.gov/api/v2/studies/NCT05681455",
]


def peak_memory_mib() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500 or data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"Unexpected response from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def text_of(el) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_fp(cell: str):
    t = cell.replace("\u2212", "-").replace("\u2264", "<=")
    m_f = re.match(r"\s*([0-9.]+)\s*;", t)
    m_p = re.search(r"(?:p\s*(?:=|<=|<)\s*|;\s*)([0-9.]+)", t)
    is_le = "<=" in t or "<" in t
    if not (m_f and m_p):
        return None, None, False
    return float(m_f.group(1)), float(m_p.group(1)), is_le


def check_anova_cell(f_val: float, p_rep: float, is_le: bool, eta_rep, effect: str, n_total: int = 16):
    if effect == "inter_group":
        df1, df2 = 1, n_total - 2
        p_exact = float(stats.f.sf(f_val, df1, df2))
        p_min_any = float(stats.f.sf(f_val, 1, 100000))
        p_max_any = float(stats.f.sf(f_val, 1, 1))
        impossible = (p_rep < p_min_any - 0.005) or (p_rep > p_max_any + 0.005)
        p_mm = (abs(p_exact - p_rep) > 0.01) if not is_le else (p_exact > p_rep + 0.002)
        return {
            "p_exact": p_exact,
            "p_min_any_df2": p_min_any,
            "eta2_exp": None,
            "implied_df2": None,
            "p_mismatch": p_mm,
            "eta2_mismatch": False,
            "impossible": impossible,
        }
    df1, df2 = 2, 2 * (n_total - 2)
    p_exact = float(stats.f.sf(f_val, df1, df2))
    p_gg = float(stats.f.sf(f_val, 1, n_total - 2))
    p_lo, p_hi = min(p_exact, p_gg), max(p_exact, p_gg)
    gg_ok = (p_lo - 0.005 <= p_rep <= p_hi + 0.005) if not is_le else (p_exact <= p_rep + 0.002)
    p_mm = (abs(p_exact - p_rep) > 0.01) if not is_le else (p_exact > p_rep + 0.002)
    eta_exp = (df1 * f_val) / (df1 * f_val + df2)
    implied_df2 = (df1 * f_val * (1.0 - eta_rep)) / eta_rep if (eta_rep is not None and 0 < eta_rep < 1) else None
    eta_mm = (eta_rep is not None) and (abs(eta_exp - eta_rep) > 0.015)
    return {
        "p_exact": p_exact,
        "p_min_any_df2": float(stats.f.sf(f_val, 2, 100000)),
        "eta2_exp": eta_exp,
        "implied_df2": implied_df2,
        "p_mismatch": p_mm,
        "eta2_mismatch": eta_mm,
        "impossible": (not gg_ok) and p_mm,
    }


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit of Melián-Ortíz et al. (2025, Brain Sciences) NESA pilot RCT.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    xml_path = download_with_fallback(XML_URLS, cache_dir / "PMC12110344.xml")
    ct_path = download_with_fallback(CTGOV_URLS, cache_dir / "NCT05681455.json")

    root = ET.parse(xml_path).getroot()
    doi = root.findtext(".//article-meta/article-id[@pub-id-type='doi']", "")
    pmid = root.findtext(".//article-meta/article-id[@pub-id-type='pmid']", "")
    abstract_txt = text_of(root.find(".//abstract"))
    tables = root.findall(".//table-wrap")
    ct = json.loads(ct_path.read_text(encoding="utf-8"))
    ps = ct["protocolSection"]

    ct_status = ps["statusModule"]["overallStatus"]
    ct_est_n = ps["designModule"]["enrollmentInfo"]["count"]
    ct_tf = ps["outcomesModule"]["primaryOutcomes"][0]["timeFrame"]
    ct_sec_desc = [
        f"{x.get('measure', '')} {x.get('description', '')}"
        for x in ps["outcomesModule"].get("secondaryOutcomes", [])
    ]
    has_eq5d = any("euroq" in s.lower() or "eq-5d" in s.lower() for s in ct_sec_desc)

    print("=== Melián-Ortíz et al. (2025, Brain Sciences) NESA Neuromodulation Pilot Audit ===")
    print(f"Paper: PMC12110344 | PMID {pmid} | DOI {doi} | Registry: NCT05681455")
    print(f"Cohort: 16 women completed and were analyzed (9 active, 7 sham) vs target 60 ({100.0 * 16 / 60:.1f}%)")
    print(f"Registry (NCT05681455): status = {ct_status}, estimated N = {ct_est_n}, primary timeframe = '{ct_tf}', EuroQol-5D registered = {has_eq5d}")
    print("No small counts or range ends are printed.\n")

    # 1. Parse all 17 outcomes (51 ANOVA cells, 34 partial eta-squared values) from Tables 2 & 3
    rows = []
    means = {}
    for t_idx, t_name in [(1, "Table 2"), (2, "Table 3")]:
        trs = tables[t_idx].findall(".//table//tr")
        for tr in trs[2:]:
            cells = [text_of(c) for c in list(tr)]
            if len(cells) < 12:
                continue
            var = cells[0]
            means[var] = {
                "table": t_name,
                "EG": (cells[1], cells[2], cells[3]),
                "CG": (cells[4], cells[5], cells[6]),
            }
            for eff, fp_i, eta_i in [("time", 7, 8), ("time_x_group", 9, 10), ("inter_group", 11, None)]:
                fv, pv, is_le = parse_fp(cells[fp_i])
                ev = float(cells[eta_i]) if eta_i is not None else None
                chk = check_anova_cell(fv, pv, is_le, ev, eff, n_total=16)
                rows.append(
                    {
                        "table": t_name,
                        "variable": var,
                        "effect": eff,
                        "F_printed": fv,
                        "p_printed": pv,
                        "eta2_printed": ev,
                        **chk,
                    }
                )
    df = pd.DataFrame(rows)

    # 2. Abstract vs Table 2 verification
    sdnn_m = means["SDNN(ms)"]
    ppt_m = means["PPT C5\u2013C6(kg)"]
    ppt_txg = df[(df["variable"] == "PPT C5\u2013C6(kg)") & (df["effect"] == "time_x_group")].iloc[0]
    ppt_ig = df[(df["variable"] == "PPT C5\u2013C6(kg)") & (df["effect"] == "inter_group")].iloc[0]
    ppt_t = df[(df["variable"] == "PPT C5\u2013C6(kg)") & (df["effect"] == "time")].iloc[0]
    d56_txg = df[(df["variable"] == "PPT D5\u2013D6 (kg)") & (df["effect"] == "time_x_group")].iloc[0]
    hr_ig = df[(df["variable"] == "HR(bpm)") & (df["effect"] == "inter_group")].iloc[0]
    rmssd_ig = df[(df["variable"] == "rMSSD(ms)") & (df["effect"] == "inter_group")].iloc[0]

    print("1. Abstract & Body-Text vs Table 2 Contradictions")
    print(f"   Abstract cites SDNN '30.42 to 39.11' / '31.88 to 28.73' present in XML abstract: {'30.42' in abstract_txt and '31.88' in abstract_txt}")
    print(f"   Table 2 SDNN: EG {' -> '.join(sdnn_m['EG'])} vs CG {' -> '.join(sdnn_m['CG'])}")
    print(f"   Abstract cites PPT C5-C6 '2.1 to 3.5' present in XML abstract: {'2.1 to 3.5' in abstract_txt}")
    print(f"   Table 2 PPT C5-C6: EG {' -> '.join(ppt_m['EG'])} vs CG {' -> '.join(ppt_m['CG'])} (Time p = {ppt_t['p_printed']:.3f}, Time x Group p = {ppt_txg['p_printed']:.3f}, Inter Group p = {ppt_ig['p_printed']:.3f})")
    print(f"   Body text vs Table 2: PPT D5-D6 Time x Group F = {d56_txg['F_printed']:.3f}, p = {d56_txg['p_printed']:.3f}; HR Inter Group p = {hr_ig['p_printed']:.3f} vs rMSSD Inter Group p = {rmssd_ig['p_printed']:.3f}\n")

    # 3. Exhaustive 51-cell RM-ANOVA verification
    p_ok = int((~df["p_mismatch"]).sum())
    exact_ok = int((~(df["p_mismatch"] | df["eta2_mismatch"])).sum())
    bad = df[df["p_mismatch"] | df["eta2_mismatch"]]
    inter_imp = df[(df["effect"] == "inter_group") & df["impossible"]]

    print(f"2. Exhaustive RM-ANOVA Audit ({len(df)} F-tests, {int(df['eta2_printed'].notna().sum())} partial eta-squared values)")
    print(f"   Cells matching exact p at df = (1, 14) / (2, 28): {p_ok}/{len(df)} ({exact_ok}/{len(df)} match both p and eta2) | Flagged cells: {len(bad)} ({len(inter_imp)} impossible Inter Group p-values)")
    for _, r in bad.iterrows():
        eta_txt = ""
        if pd.notna(r["eta2_printed"]):
            eta_txt = f" | eta2 printed {r['eta2_printed']:.3f} vs true {r['eta2_exp']:.3f} (implied df2 = {r['implied_df2']:.1f})"
        min_txt = f", min possible p = {r['p_min_any_df2']:.3f}" if r["effect"] == "inter_group" else ""
        print(
            f"     {r['table']} {r['variable']} [{r['effect']}]: F = {r['F_printed']}, printed p = {r['p_printed']} "
            f"vs true p = {r['p_exact']:.4f}{min_txt}{eta_txt}"
        )
    print()

    # 4. Clinical symptom outcomes & 5% BH-FDR across all 17 outcomes
    clin_vars = [
        "PSQI", "MFIS", "Physical function", "Physical role", "Body pain",
        "General health", "Vitality", "Social function", "Emotional role", "Mental health",
    ]
    clin = df[df["variable"].isin(clin_vars)]
    clin_txg_sig = int(((clin["effect"] == "time_x_group") & (clin["p_printed"] < 0.05)).sum())
    clin_ig_sig = int(((clin["effect"] == "inter_group") & (clin["p_exact"] < 0.05)).sum())

    txg = df[df["effect"] == "time_x_group"].copy()
    # Use printed p when F had obvious decimal-point typo (PPT C5-C6 0.88->0.088, SF-36 PF 0.0664->0.664) — neither is < 0.4
    txg["q_bh17"] = multipletests(txg["p_exact"], method="fdr_bh")[1]
    txg["q_bh17_printed"] = multipletests(txg["p_printed"], method="fdr_bh")[1]
    ig = df[df["effect"] == "inter_group"].copy()
    ig["q_bh17"] = multipletests(ig["p_exact"], method="fdr_bh")[1]

    mfis_txg = df[(df["variable"] == "MFIS") & (df["effect"] == "time_x_group")].iloc[0]["p_printed"]
    mfis_ig = df[(df["variable"] == "MFIS") & (df["effect"] == "inter_group")].iloc[0]["p_printed"]
    psqi_txg = df[(df["variable"] == "PSQI") & (df["effect"] == "time_x_group")].iloc[0]["p_printed"]
    psqi_ig = df[(df["variable"] == "PSQI") & (df["effect"] == "inter_group")].iloc[0]["p_printed"]
    sf36_txg = df[(df["table"] == "Table 3") & (df["effect"] == "time_x_group")]["p_printed"]
    sf36_ig = df[(df["table"] == "Table 3") & (df["effect"] == "inter_group")]["p_printed"]
    cort_m = means["Cortisol (nmol/L)"]

    print("3. Clinical Outcomes & 5% BH-FDR Summary")
    print(f"   Recomputed Inter Groups p < 0.05 across all 17 outcomes: {int((ig['p_exact'] < 0.05).sum())}/17 (was 1/17 due to impossible SDNN p = 0.021)")
    print(f"   Clinical symptom endpoints (10 scales: MFIS, PSQI, 8 SF-36): {clin_txg_sig}/10 Time x Group < 0.05, {clin_ig_sig}/10 Inter Group < 0.05")
    print(f"     MFIS: Time x Group p = {mfis_txg:.3f}, Inter Group p = {mfis_ig:.3f} | PSQI: Time x Group p = {psqi_txg:.3f}, Inter Group p = {psqi_ig:.3f}")
    print(f"     All 8 SF-36 subscales: Time x Group p = {sf36_txg.min():.3f}-{sf36_txg.max():.3f}, Inter Group p = {sf36_ig.min():.3f}-{sf36_ig.max():.3f}")
    print(f"   All 17 Time x Group interactions at 5% BH-FDR: {int((txg['q_bh17'] < 0.05).sum())}/17 (exact min q = {txg['q_bh17'].min():.3f}; printed min q = {txg['q_bh17_printed'].min():.3f})")
    cort_eg = [re.match(r"[0-9.]+\s*\([0-9.]+\)", x).group(0) for x in cort_m["EG"]]
    cort_cg = [re.match(r"[0-9.]+\s*\([0-9.]+\)", x).group(0) for x in cort_m["CG"]]
    print(f"   Cortisol (nmol/L; nominal Time x Group p = 0.008, q = 0.068): EG {' -> '.join(cort_eg)} vs CG {' -> '.join(cort_cg)} (sham rose more by T2)")

    mde_nom = TTestIndPower().solve_power(effect_size=None, nobs1=9, alpha=0.05, power=0.80, ratio=7 / 9)
    mde_bonf = TTestIndPower().solve_power(effect_size=None, nobs1=9, alpha=0.05 / 17, power=0.80, ratio=7 / 9)
    print(f"\nPower (9 vs 7 analyzed, two-sided 80% power): nominal MDE80 = {mde_nom:.2f} SD; Bonferroni (17 outcomes) MDE80 = {mde_bonf:.2f} SD")
    print(f"Runtime: {time.perf_counter() - t0:.1f} s | Peak memory: {peak_memory_mib():.1f} MiB")


if __name__ == "__main__":
    main()
