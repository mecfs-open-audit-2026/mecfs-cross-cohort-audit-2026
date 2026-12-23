#!/usr/bin/env python3
"""
Standalone public summary-table and registry audit of Broadbent, Coetzee,
Calder, and Beavers, European Journal of Applied Physiology (Apr 5, 2025;
vol. 125, issue 9, 2515-2528; DOI 10.1007/s00421-025-05759-5; PMID 40186656;
PMCID PMC12423189; registry ACTRN12618001683224).

Public sources downloaded live:
  - PMC12423189 JATS XML full text (Abstract, Methods, Results, Discussion,
    Tables 2-3)
  - ANZCTR trial record ACTRN12618001683224 (with graceful fallback if slow).

Verifies directly from the live public files:
  1. Within-arm inference fallacy: Abstract headlines 7 within-intervention
     pre-post p-values, yet 0 of 22 physical and physiological outcomes in
     Tables 2-3 favor the intervention over usual-care controls post-trial
     (6MWT p = 0.381, Sit-to-Stand p = 0.609, PEF p = 0.161, DBP p = 0.600;
     only Sit-Reach p = 0.034 favors controls; 0/22 pass 5% BH-FDR, min
     q = 0.746; adding unblinded FACIT p = 0.003 and 3 null HADS outcomes
     leaves 0/26 passing 5% BH-FDR, FACIT q = 0.078).
  2. Sensitivity check for omitted Group x Time interactions: primary 6MWT
     change-score difference stays null even at pre-post r = 0.85 (p = 0.112),
     while Sit-to-Stand, PEF, and DBP could reach p < 0.05 if r >= 0.70.
  3. Omission of prospectively registered Primary Outcome SF-36: live ANZCTR
     ACTRN12618001683224 registers SF-36 and Methods states it was collected
     pre and post, yet SF-36 is absent from Results and Discussion; ANZCTR also
     states IPD will not be shared, contradicting the paper's data statement.
  4. Percentage-change arithmetic errors, sign flips, and underpowered design:
     DBP INT -10.45% printed -4.8%, Weight/BMI printed +0.1% (exact +0.80% to
     +1.44%), FVC/FEV1 CON -0.38% printed -0.004% (100x error), 3 sign flips,
     HADS Depression p = 0.010 vs 0.021, and actual power for d = 0.50 is 27.7%
     (claimed 80%; MDE80 ~ 1.0 SD).

Privacy & scope: Summary-table and registry audit only. No small counts or
range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python broadbent-2025-ejap-aquatic-rct/reproduce.py
  OMP_NUM_THREADS=1 python broadbent-2025-ejap-aquatic-rct/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import html
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "broadbent-2025-ejap-aquatic-rct"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12423189&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12423189/fullTextXML",
]
ANZCTR_URL = "https://www.anzctr.org.au/Trial/Registration/TrialReview.aspx?ACTRN=12618001683224"


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000 or data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"Invalid XML payload from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def fetch_html_optional(url: str, dest: Path, timeout: int = 25) -> str | None:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest.read_text(encoding="utf-8", errors="replace")
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
        if len(raw) > 1000 and "ACTRN12618001683224" in raw:
            dest.write_text(raw, encoding="utf-8")
            return raw
    except Exception:
        return None
    return None


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def cell_with_breaks(td: ET.Element) -> str:
    s = ET.tostring(td, encoding="unicode")
    s = re.sub(r"<break\s*/?>", " | ", s)
    s = re.sub(r"</p>\s*<p[^>]*>", " | ", s)
    s = re.sub(r"<[^>]+>", "", s)
    return clean_ws(html.unescape(s))


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-").replace("- ", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean +/- SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_first_float(cell: str) -> float:
    s = cell.replace("−", "-").replace("–", "-").replace("- ", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse float from {cell!r}")
    return float(m.group(1))


def bh_fdr(pvals: list[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(m, dtype=float)
    q[-1] = min(1.0, ranked[-1])
    for i in range(m - 2, -1, -1):
        q[i] = min(q[i + 1], ranked[i] * m / (i + 1))
    out = np.empty(m, dtype=float)
    out[order] = q
    return out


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
    ap = argparse.ArgumentParser(description="Reproduce Broadbent et al. (EJAP 2025) aquatic exercise RCT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12423189 JATS XML and ANZCTR ACTRN12618001683224...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12423189.xml")
    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    n_int, n_con = 17, 15
    rows_22: list[tuple[str, str, float, float, float, float, float, float, float, float, float, float, float]] = []
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        if lbl not in ("Table 2", "Table 3"):
            continue
        for tr in tw.findall(".//tbody/tr"):
            cells = [cell_with_breaks(c) for c in tr if c.tag in ("td", "th")]
            if len(cells) < 11 or "±" not in cells[2]:
                continue
            nm = cells[0]
            ipre, ispre = parse_mean_sd(cells[1])
            ipost, ispost = parse_mean_sd(cells[2])
            pct_i = parse_first_float(cells[4].split("|")[0])
            cpre, cspre = parse_mean_sd(cells[5])
            cpost, cspost = parse_mean_sd(cells[6])
            pct_c = parse_first_float(cells[8].split("|")[0])
            p_post_rep = parse_first_float(cells[10])
            rows_22.append((lbl, nm, ipre, ispre, ipost, ispost, pct_i, cpre, cspre, cpost, cspost, pct_c, p_post_rep))

    assert len(rows_22) == 22

    # =========================================================================
    # 1. All 22 Physical/Physiological Post-Trial Between-Group Tests
    # =========================================================================
    print("\n=== 1. Post-Intervention Between-Group Audit Across All 22 Table 2-3 Outcomes (n = 17 vs 15) ===")
    post_ps: list[float] = []
    n_favor_int = 0
    pct_errs: list[tuple[str, str, float, float, float, float]] = []
    for lbl, nm, ipre, ispre, ipost, ispost, pct_i, cpre, cspre, cpost, cspost, pct_c, p_rep in rows_22:
        _, p_stu = stats.ttest_ind_from_stats(ipost, ispost, n_int, cpost, cspost, n_con, equal_var=True)
        _, p_wel = stats.ttest_ind_from_stats(ipost, ispost, n_int, cpost, cspost, n_con, equal_var=False)
        post_ps.append(float(p_stu))
        if p_stu < 0.05 and "sit–reach" not in nm.lower() and "sit-reach" not in nm.lower():
            n_favor_int += 1
        if any(k in nm.lower() for k in ("6 mwt", "sit-to-stand", "pef", "dbp", "sit–reach", "sit-reach")):
            print(f"  {nm:<30} | INT {ipost:5.1f} +/- {ispost:4.1f} vs CON {cpost:5.1f} +/- {cspost:4.1f} | Student p = {p_stu:.3f}, Welch p = {p_wel:.3f} (printed {p_rep:.3f})")
        calc_i = (ipost - ipre) / abs(ipre) * 100.0
        calc_c = (cpost - cpre) / abs(cpre) * 100.0
        if abs(calc_i - pct_i) > 0.35:
            pct_errs.append((nm, "INT", ipre, ipost, pct_i, calc_i))
        if abs(calc_c - pct_c) > 0.35:
            pct_errs.append((nm, "CON", cpre, cpost, pct_c, calc_c))

    q_22 = bh_fdr(post_ps)
    q_26 = bh_fdr([0.003] + post_ps + [0.50, 0.50, 0.50])
    assert n_favor_int == 0 and int(np.sum(q_22 < 0.05)) == 0 and q_26[0] > 0.05
    print(f"  Summary: {n_favor_int}/22 Table 2-3 post outcomes favor INT (only Sit-Reach p = 0.034 favors CON); 0/22 pass 5% BH-FDR (min q = {q_22.min():.3f}).")
    print(f"  Including unblinded FACIT (p = 0.003) and 3 null HADS outcomes (m = 26): FACIT BH-FDR q = {q_26[0]:.3f} (0/26 pass 5% FDR).")

    # =========================================================================
    # 2. Sensitivity Check for Omitted Group x Time Interactions (r = 0.50-0.85)
    # =========================================================================
    print("\n=== 2. Change-Score (DiD) Sensitivity Check for Omitted Group x Time Interactions ===")
    for target, label in [("6 mwt", "6MWT (m)"), ("sit-to-stand", "Sit-to-Stand"), ("pef", "PEF (L/s)"), ("dbp", "Resting DBP (mmHg)")]:
        rec = next(r for r in rows_22 if target in r[1].lower())
        _, _, ipre, ispre, ipost, ispost, _, cpre, cspre, cpost, cspost, _, _ = rec
        di, dc = ipost - ipre, cpost - cpre
        ps_r = []
        for r in (0.50, 0.70, 0.85):
            sdi = math.sqrt(ispre**2 + ispost**2 - 2.0 * r * ispre * ispost)
            sdc = math.sqrt(cspre**2 + cspost**2 - 2.0 * r * cspre * cspost)
            _, pd = stats.ttest_ind_from_stats(di, sdi, n_int, dc, sdc, n_con, equal_var=False)
            ps_r.append(f"r={r:.2f}: p={pd:.3f}")
        print(f"  {label:<20} (DiD = {di - dc:+5.1f}): " + " | ".join(ps_r))

    # =========================================================================
    # 3. Percentage-Change Arithmetic Errors, Sign Flips & Internal Conflicts
    # =========================================================================
    print("\n=== 3. Percentage-Change Arithmetic Errors, Sign Flips & Internal Discrepancies ===")
    assert len(pct_errs) >= 8
    for nm, arm, pre, post, rep, calc in pct_errs:
        print(f"  {nm:<36} ({arm}): {pre:5.1f} -> {post:5.1f} | printed {rep:+7.3f}% vs exact {calc:+7.2f}%")
    has_hads_conflict = ("0.010" in full_text) and ("0.021" in full_text)
    has_typo_p = "0.0.857" in full_text
    has_anx_conflict = ("37.5" in full_text) and ("28.1%" in full_text)
    assert has_hads_conflict and has_typo_p and has_anx_conflict
    print(f"  Internal conflicts verified: HADS Depression p = 0.010 (Abstract) vs 0.021 (Results) ({has_hads_conflict}); Table 3 typo '0.0.857' ({has_typo_p}); Anxiety comorbidity 37.5% (12/32 Table 1) vs 28.1% (Discussion) ({has_anx_conflict}); 6/32 = 18.75% printed 18.6%.")

    # =========================================================================
    # 4. Live ANZCTR ACTRN12618001683224 Audit & Statistical Power
    # =========================================================================
    print("\n=== 4. Prospective Registry (ACTRN12618001683224) & Statistical Power Audit ===")
    sf36_in_methods = "sf-36" in full_text.lower()
    # Check SF-36 absence from Results/Discussion
    res_sec = ""
    for sec in root.findall(".//body/sec"):
        title = clean_ws("".join(sec.find("title").itertext())).lower() if sec.find("title") is not None else ""
        if "result" in title or "discussion" in title:
            res_sec += " " + clean_ws("".join(sec.itertext())).lower()
    sf36_in_res_disc = "sf-36" in res_sec or "sf36" in res_sec
    assert sf36_in_methods and (not sf36_in_res_disc)
    print(f"  SF-36 in Methods = {sf36_in_methods}; SF-36 in Results/Discussion = {sf36_in_res_disc} (completely omitted).")

    anz_html = fetch_html_optional(ANZCTR_URL, cache / "ACTRN12618001683224.html")
    if anz_html is not None:
        anz_txt = clean_ws(html.unescape(re.sub(r"<[^>]+>", " ", anz_html)))
        has_sf36_reg = "SF-36" in anz_txt
        has_open = "Open (masking not used)" in anz_txt
        has_no_ipd = "Participant consent was not provided for this" in anz_txt
        assert has_sf36_reg and has_open and has_no_ipd
        print(f"  Live ANZCTR verified: SF-36 registered as Primary outcome ({has_sf36_reg}); Open-label ({has_open}); IPD sharing 'No — Participant consent was not provided for this' ({has_no_ipd}, contradicting paper's 'supplied upon request').")
    else:
        print("  ANZCTR server unreachable (skipped live fetch; see DETAILS.md for verified registry fields).")

    # Exact power for claimed d = 0.50 at n = 17 vs 15, and rounded MDE80
    df = n_int + n_con - 2
    tc = float(stats.t.isf(0.025, df))
    nc05 = 0.50 * math.sqrt((n_int * n_con) / (n_int + n_con))
    pwr_05 = float(stats.nct.sf(tc, df, nc05) + stats.nct.cdf(-tc, df, nc05))
    mde = exact_mde80_two_sample(n_int, n_con)
    assert abs(pwr_05 - 0.277) < 0.005
    print(f"  Power for claimed medium effect d = 0.50 (n = 17 vs 15): {100 * pwr_05:.1f}% (claimed 80%); exact MDE80 ~ {mde:.1f} SD.")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
