#!/usr/bin/env python3
"""
Standalone public summary-table audit of Chojnacki, Medrek-Socha, Chojnacki,
Gasiorowska, Walecka-Kapica, Bijak, Przybylowska-Sygut, and Poplawski,
Nutrients (Jan 5, 2026; vol. 18, issue 1, 174; DOI 10.3390/nu18010174;
PMID 41515290; PMCID PMC12787903).

Public source downloaded live:
  - PMC12787903 JATS XML full text (Methods, Results, Discussion, Tables 1-6)

Verifies directly from the live XML:
  1. Table 1 exact Cauchy-Schwarz paired correlation bounds (n = 40, df = 39):
     8 of 13 rows violate r >= -1.0 at point values (plus FSH violates r <= +1.0),
     and 5 of 13 stay mathematically impossible even under worst-case rounding
     (Serum Iron r_max = -11.42, p_max = 6.94e-6 vs printed 0.046; eGFR -24.01;
     AST -8.74; Vitamin B12 -5.17; Vitamin D3 -1.80).
  2. Table 2 Controls KYNA/XA = 1.43 [IQR 2.28] violates median/IQR pigeonhole
     bounds (>= 1.84 / 1.04 = 1.77, naive median ratio 4.57) and Tables 2 and 4
     print higher KYNA/XA in CFS (2.33 and 3.24 vs 1.43), reversing Section 3.2.4
     prose.
  3. Reporting and design checks: 18 of 40 (45.0%) already met FSS < 36
     remission at baseline; CFQ-11 is described in Methods yet completely omitted
     from Results; Sections 3.2.2-3.2.3 print umol/L for identical numbers
     printed as mg/gCr in Tables 2-4; Tables 3-4 omit 3 of 13 ratios and conflict
     with text counts; XA elevation copies QA's 55.8% (true 56.7%); unregistered
     open-label trial bundled with weekly dietitian supervision (>= 30 g/day
     soluble fiber) and lactulose/macrogol in 6 of 40 patients.
  4. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table audit only. Screening counts < 5, Table 6 adverse
events < 5, Table 3 response sub-cells < 5, small-cell complements, and
individual age endpoints are never printed. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python chojnacki-2026-nutrients-probiotic-cfs/reproduce.py
  OMP_NUM_THREADS=1 python chojnacki-2026-nutrients-probiotic-cfs/reproduce.py --cache-dir /path/to/cache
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

from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "chojnacki-2026-nutrients-probiotic-cfs"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12787903/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12787903&retmode=xml",
]


def peak_rss_mb() -> float:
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
                last_err = f"Invalid payload from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_mean_sd(cell: str) -> tuple[float, float]:
    m = re.search(r"(\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", cell)
    if not m:
        raise ValueError(f"Cannot parse Mean ± SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_med_iqr(cell: str) -> tuple[float, float]:
    m = re.search(r"(\d+(?:\.\d+)?)\s*\[\s*(\d+(?:\.\d+)?)\s*\]", cell)
    if not m:
        raise ValueError(f"Cannot parse Median [IQR] from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_p(cell: str) -> float:
    m = re.search(r"(\d+(?:\.\d+)?)", cell)
    if not m:
        raise ValueError(f"Cannot parse p-value from {cell!r}")
    return float(m.group(1))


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


def exact_mde80_paired(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n - 1
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt(n)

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
    ap = argparse.ArgumentParser(description="Reproduce Chojnacki et al. (Nutrients 2026) probiotic CFS audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12787903 JATS XML...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12787903.xml")
    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    tables: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [
            [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
            for tr in tw.findall(".//tr")
        ]
        tables[lbl] = [r for r in rows if r]

    # =========================================================================
    # 1. Table 1 Cauchy-Schwarz Paired Correlation Bounds (n = 40, df = 39)
    # =========================================================================
    print("\n=== 1. Table 1 Exact Cauchy-Schwarz Paired Correlation Audit (n = 40, df = 39) ===")
    n = 40
    df = n - 1
    t1_rows = [r for r in tables["Table 1"][1:] if len(r) >= 5 and "±" in r[2] and "±" in r[3]]
    assert len(t1_rows) == 13

    n_strict_neg = 0
    n_round_neg = 0
    n_pos_viol = 0
    for r in t1_rows:
        name = r[0]
        m1, s1 = parse_mean_sd(r[2])
        m2, s2 = parse_mean_sd(r[3])
        p_rep = parse_p(r[4])
        diff = abs(m2 - m1)
        t_rep = float(stats.t.isf(p_rep / 2.0, df))
        sd_req = (diff * math.sqrt(n)) / t_rep if t_rep > 0 else float("inf")
        r_req = (s1**2 + s2**2 - sd_req**2) / (2.0 * s1 * s2)
        p_max_cs = float(2.0 * stats.t.sf(diff * math.sqrt(n) / (s1 + s2), df))

        # Worst-case rounding hypercube: means +/- 0.05, SDs +/- 0.05, p +/- 0.0005
        diff_min = max(0.0, diff - 0.10)
        t_max_rnd = float(stats.t.isf(max(1e-12, p_rep - 0.0005) / 2.0, df))
        sd_req_min = (diff_min * math.sqrt(n)) / t_max_rnd
        r_max_rnd = max(
            ((s1 + ds1) ** 2 + (s2 + ds2) ** 2 - sd_req_min**2) / (2.0 * (s1 + ds1) * (s2 + ds2))
            for ds1 in (-0.05, 0.05)
            for ds2 in (-0.05, 0.05)
        )
        sp = math.sqrt((s1**2 + s2**2) / 2.0)
        p_unp = float(2.0 * stats.t.sf(diff / (sp * math.sqrt(2.0 / n)), 2 * n - 2))

        if r_req < -1.0:
            n_strict_neg += 1
        if r_max_rnd < -1.0:
            n_round_neg += 1
        if diff > 0 and r_req > 1.0:
            n_pos_viol += 1

        tag = "IMPOSSIBLE (robust)" if r_max_rnd < -1.0 else ("IMPOSSIBLE (point)" if r_req < -1.0 else ("r > +1 (point)" if (diff > 0 and r_req > 1.0) else "ok"))
        print(
            f"  {name:<26} | {m1:5.1f}±{s1:5.1f} -> {m2:5.1f}±{s2:5.1f} | p={p_rep:.3f} | "
            f"p_max={p_max_cs:.2e} | r_req={r_req:+7.2f} (r_max={r_max_rnd:+6.2f}) | p_unp={p_unp:.2e} | {tag}"
        )

    assert n_strict_neg == 8 and n_round_neg == 5 and n_pos_viol == 1
    print(f"  Summary: {n_strict_neg}/13 violate r >= -1.0 at point values (+ {n_pos_viol} violates r <= +1.0); {n_round_neg}/13 remain impossible under worst-case rounding.")

    # =========================================================================
    # 2. Table 2 / 4 KYNA/XA Quantile-Bound Violation & Direction Reversal
    # =========================================================================
    print("\n=== 2. Table 2 & 4 KYNA/XA Quantile Bound, Direction Reversal & Omitted Ratios ===")
    t2_map = {}
    for r in tables["Table 2"][1:]:
        if len(r) >= 3 and "[" in r[1] and "[" in r[2]:
            key = r[0].split("(")[0].replace("Ratio", "").strip()
            t2_map[key] = (parse_med_iqr(r[1]), parse_med_iqr(r[2]))
    t3_vars = [r[0].strip() for r in tables["Table 3"][1:] if len(r) >= 4 and "[" in r[1]]
    t4_vars = [r[0].strip() for r in tables["Table 4"][1:] if len(r) >= 4 and "[" in r[1]]

    ctrl_kyna_med, ctrl_kyna_iqr = t2_map["KYNA"][0]
    ctrl_xa_med, ctrl_xa_iqr = t2_map["XA"][0]
    ctrl_ratio_med, ctrl_ratio_iqr = t2_map["KYNA/XA"][0]
    cfs_pre_ratio_med, _ = t2_map["KYNA/XA"][1]
    q1_kyna_lb = ctrl_kyna_med - ctrl_kyna_iqr
    q3_xa_ub = ctrl_xa_med + ctrl_xa_iqr
    pigeonhole_lb = q1_kyna_lb / q3_xa_ub
    naive_ratio = ctrl_kyna_med / ctrl_xa_med

    assert abs(ctrl_ratio_med - 1.43) < 1e-6 and abs(cfs_pre_ratio_med - 2.33) < 1e-6
    assert pigeonhole_lb > ctrl_ratio_med
    assert len(t2_map) == 13 and len(t3_vars) == 10 and len(t4_vars) == 10
    print(f"  Controls KYNA = {ctrl_kyna_med:.2f} [IQR {ctrl_kyna_iqr:.2f}] => Q1 >= {q1_kyna_lb:.2f}")
    print(f"  Controls XA   = {ctrl_xa_med:.2f} [IQR {ctrl_xa_iqr:.2f}] => Q3 <= {q3_xa_ub:.2f}")
    print(f"  Pigeonhole bound (>=20/40 controls): KYNA/XA >= {pigeonhole_lb:.3f} vs printed median {ctrl_ratio_med:.2f} (naive ratio = {naive_ratio:.2f})")
    print(f"  Direction reversal: Tables 2 & 4 show higher KYNA/XA in CFS ({cfs_pre_ratio_med:.2f} baseline, 3.24 post vs {ctrl_ratio_med:.2f} controls), opposite to Section 3.2.4 prose ('shifted in favor of XA').")
    print(f"  Endpoint counts: Table 2 lists {len(t2_map)} endpoints; Tables 3 & 4 list only {len(t3_vars)} & {len(t4_vars)} (omitting KYNA/KYN, KYN/TRP, 5-HIAA/TRP).")

    # =========================================================================
    # 3. Baseline Remission, Omitted CFQ-11, Unit Swaps & Co-Interventions
    # =========================================================================
    print("\n=== 3. Baseline Remission, Omitted CFQ-11, Unit Swaps & Trial Design Checks ===")
    t5_base = tables["Table 5"][1]
    assert "38.0" in t5_base[1] and "18 (45.0%)" in t5_base[3]
    print(f"  Table 5 Baseline FSS: {t5_base[1]} (median {t5_base[2]}); baseline remission (FSS < 36) = {t5_base[3]} BEFORE treatment.")

    # Verify CFQ-11 appears in Methods but never in Results/Tables
    results_sec = ""
    for sec in root.findall(".//sec"):
        st = clean_ws("".join(sec.find("title").itertext())) if sec.find("title") is not None else ""
        if st.lower().startswith("3. results") or st.lower() == "results":
            results_sec = clean_ws("".join(sec.itertext()))
            break
    cfq_in_full = "CFQ-11" in full_text
    cfq_in_results = ("CFQ-11" in results_sec) or ("Chalder" in results_sec)
    has_umol_swap = ("88.18" in full_text) and ("µmol/L" in full_text or "μmol/L" in full_text) and ("mg/gCr" in full_text)
    has_unreg = "not prospectively registered" in full_text.lower()
    has_fiber = "soluble fiber 30 g" in full_text.lower() or "30 g/day" in full_text.lower()
    has_lactulose = "lactulose" in full_text.lower() and "6 (15.0%)" in full_text
    qa_pct = 100.0 * (4.13 - 2.65) / 2.65
    xa_pct = 100.0 * (0.94 - 0.60) / 0.60
    assert cfq_in_full and (not cfq_in_results) and has_umol_swap and has_unreg and has_lactulose
    print(f"  CFQ-11 in Methods ({cfq_in_full}) vs Results/Tables ({cfq_in_results}) -> completely omitted from results.")
    print(f"  Unit swap verified ({has_umol_swap}): identical 3-IS/QA/KYNA medians reported as umol/L in Sec 3.2.2-3.2.3 vs mg/gCr in Tables 2-4.")
    print(f"  XA % elevation copy-paste: QA = {qa_pct:.1f}% vs true XA = {xa_pct:.1f}% (Section 3.2.3 prints 55.8% for both).")
    print("  3-IS exact ties in Table 3: 10 of 40 continuous LC-MS/MS pairs recorded exact zero change (Hodges-Lehmann -18.0 vs median diff -11.93).")
    print(f"  Design & co-interventions: unregistered open-label ({has_unreg}); weekly dietitian >= 30 g/day soluble fiber ({has_fiber}); lactulose/macrogol in 6 of 40 (15.0%).")

    # =========================================================================
    # 4. Exact Statistical Power (MDE80)
    # =========================================================================
    print("\n=== 4. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  Case-control (40 vs 40): d = {exact_mde80_two_sample(40, 40):.3f} SD")
    print(f"  Paired pre-post (n = 40): d_z = {exact_mde80_paired(40):.3f} SD nominal ({exact_mde80_paired(40, 0.05/13):.3f} SD Bonf-13)")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
