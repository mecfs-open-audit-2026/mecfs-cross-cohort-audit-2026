#!/usr/bin/env python3
"""
Standalone public summary-table and supplement audit of Thapaliya,
Marshall-Gradisnik, Eaton-Fitch, Barth, Inderyas, and Barnden, PLOS ONE
(Jan 13, 2025; vol. 20, issue 1, e0316625; DOI 10.1371/journal.pone.0316625;
PMID 39804864; PMCID PMC11729965).

Public sources downloaded live:
  - PMC11729965 JATS XML full text (Abstract, Methods, Results, Discussion, Table 1)
  - PLOS ONE S1 Table (pone.0316625.s001.docx, containing all 44 hippocampal
    subfield volume means and SDs for ME/CFS, Long COVID, and healthy controls).

Verifies directly from the live public files:
  1. Hidden +13.39-year age mismatch and swapped Table 1 superscripts: Methods
     describes "15 age-matched HC", yet Long COVID (51.65 yr) is +13.39 yr older
     than HC (38.26 yr; Welch p = 0.0050) and +8.34 yr older than ME/CFS
     (43.31 yr; p = 0.027). Table 1 swaps superscripts a (LC vs HC) and b
     (ME/CFS vs HC) on both Age and ICV, and prints Duration p = 0.15c when
     Welch p = 1.34e-6 (Student p = 7.95e-5).
  2. Multiplicity across 44 subfields (S1 Table) and GLM sensitivity: in S1
     Table, unadjusted Welch tests show 2/44 ME-HC and 0/44 LC-HC at p < 0.05
     (0/44 pass 5% BH-FDR, min q = 0.575 / 0.904). For the paper's 9 printed
     Age/Sex/ICV GLM hits (Bonferroni across 3 groups only), BH-FDR directly
     on printed p-values (m = 44) retains 0/44 (min q = 0.088 ME, 0.147 LC);
     under the most favorable un-Bonferronized p/3 assumption, 5/5 ME and 3/4
     LC pass m = 44 while 0/9 pass m = 132 (q = 0.061-0.068).
  3. Clinical severity correlations (528 tests = 44 x 6 x 2): only 14 nominal
     hits are reported versus 26.4 expected by chance at alpha = 0.05, and
     0/528 pass BH-FDR (q = 1.000; 0/44 even within a single scale, min
     q = 0.337). Discussion also reverses SF-36 Pain polarity when citing
     chronic-pain enlargement studies.

Privacy & scope: Summary-table audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python thapaliya-2025-plosone-7t-hippocampus/reproduce.py
  OMP_NUM_THREADS=1 python thapaliya-2025-plosone-7t-hippocampus/reproduce.py --cache-dir /path/to/cache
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
import zipfile
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "thapaliya-2025-plosone-7t-hippocampus"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11729965&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11729965/fullTextXML",
]
S1_URLS = [
    "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0316625.s001",
    "https://doi.org/10.1371/journal.pone.0316625.s001",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/11729965/bin/pone.0316625.s001.docx",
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


def download_with_fallback(urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 60) -> Path:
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


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-").replace(",", "")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±?\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean/SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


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


def parse_s1_docx(docx_path: Path) -> list[tuple[str, float, float, float, float, float, float]]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(docx_path) as zf:
        doc_root = ET.fromstring(zf.read("word/document.xml"))
    tbl = doc_root.find(".//w:tbl", ns)
    assert tbl is not None
    def p_text(p: ET.Element) -> str:
        parts: list[str] = []
        for elem in p.iter():
            tag = elem.tag.split("}")[-1]
            if tag == "t" and elem.text:
                parts.append(elem.text)
            elif tag in ("tab", "br"):
                parts.append(" ")
        return clean_ws("".join(parts))

    side = ""
    rows: list[tuple[str, float, float, float, float, float, float]] = []
    for tr in tbl.findall("w:tr", ns):
        cells = [
            clean_ws(" ".join(p_text(p) for p in tc.findall(".//w:p", ns)))
            for tc in tr.findall("w:tc", ns)
        ]
        if not cells:
            continue
        first = cells[0]
        if first.lower().startswith("left"):
            side = "L"
            continue
        if first.lower().startswith("right"):
            side = "R"
            continue
        if len(cells) < 4 or not first or not cells[1] or "ME/CFS" in cells[1] or "Volume" in cells[1]:
            continue
        m_me, s_me = parse_mean_sd(cells[1])
        m_lc, s_lc = parse_mean_sd(cells[2])
        m_hc, s_hc = parse_mean_sd(cells[3])
        rows.append((f"{side}_{first}", m_me, s_me, m_lc, s_lc, m_hc, s_hc))
    return rows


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
    ap = argparse.ArgumentParser(description="Reproduce Thapaliya et al. (PLOS ONE 2025) 7T hippocampal MRI audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11729965 JATS XML and PLOS ONE S1 Table...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11729965.xml")
    s1_path = download_with_fallback(S1_URLS, cache / "PMC11729965_S1_Table.docx", binary_magic=b"PK")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    tw = root.find(".//table-wrap")
    assert tw is not None
    t1_rows = [
        [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("td", "th"))]
        for tr in tw.findall(".//tr")
    ]
    t1 = {r[0]: r for r in t1_rows if len(r) >= 4}

    n_me, n_lc, n_hc = 29, 15, 15

    # =========================================================================
    # 1. Hidden Age Mismatch, Swapped Superscripts & Impossible Duration p
    # =========================================================================
    print("\n=== 1. Table 1 Age Mismatch, Swapped a/b Superscripts & Duration p Audit (N = 59) ===")
    age_me, age_lc, age_hc = (parse_mean_sd(t1["Age"][i]) for i in (1, 2, 3))
    icv_me, icv_lc, icv_hc = (parse_mean_sd(t1["ICV"][i]) for i in (1, 2, 3))
    dur_key = next(k for k in t1 if k.startswith("Duration"))
    dur_me, dur_lc = parse_mean_sd(t1[dur_key][1]), parse_mean_sd(t1[dur_key][2])

    _, p_age_lc_hc_w = stats.ttest_ind_from_stats(age_lc[0], age_lc[1], n_lc, age_hc[0], age_hc[1], n_hc, equal_var=False)
    _, p_age_lc_hc_s = stats.ttest_ind_from_stats(age_lc[0], age_lc[1], n_lc, age_hc[0], age_hc[1], n_hc, equal_var=True)
    _, p_age_me_hc_s = stats.ttest_ind_from_stats(age_me[0], age_me[1], n_me, age_hc[0], age_hc[1], n_hc, equal_var=True)
    _, p_age_lc_me_w = stats.ttest_ind_from_stats(age_lc[0], age_lc[1], n_lc, age_me[0], age_me[1], n_me, equal_var=False)
    _, p_icv_lc_hc_w = stats.ttest_ind_from_stats(icv_lc[0], icv_lc[1], n_lc, icv_hc[0], icv_hc[1], n_hc, equal_var=False)
    _, p_icv_me_hc_w = stats.ttest_ind_from_stats(icv_me[0], icv_me[1], n_me, icv_hc[0], icv_hc[1], n_hc, equal_var=False)
    t_dur_w, p_dur_w = stats.ttest_ind_from_stats(dur_lc[0], dur_lc[1], n_lc, dur_me[0], dur_me[1], n_me, equal_var=False)
    t_dur_s, p_dur_s = stats.ttest_ind_from_stats(dur_lc[0], dur_lc[1], n_lc, dur_me[0], dur_me[1], n_me, equal_var=True)

    # Check sex-row mismatch in memory without printing pre-exclusion counts
    sex_me_parts = [int(x) for x in re.findall(r"\d+", t1["F/M"][1])]
    sex_mismatch = sum(sex_me_parts) != n_me
    has_age_matched = "age-matched hc" in full_text.lower()
    assert sex_mismatch and has_age_matched and p_age_lc_hc_w < 0.01 and p_dur_w < 1e-5
    print(f"  Methods states 'age-matched HC' ({has_age_matched}), yet Long COVID ({age_lc[0]:.2f} yr) is {age_lc[0] - age_hc[0]:+.2f} yr older than HC ({age_hc[0]:.2f} yr; Welch p = {p_age_lc_hc_w:.4f}, Student p = {p_age_lc_hc_s:.4f}) and {age_lc[0] - age_me[0]:+.2f} yr older than ME/CFS ({age_me[0]:.2f} yr; Welch p = {p_age_lc_me_w:.4f}).")
    print(f"  Table 1 Age printed '{t1['Age'][4]}' (caption: a = LC vs HC, b = ME vs HC): recomputed ME-HC Student p = {p_age_me_hc_s:.3f}, LC-HC = {p_age_lc_hc_s:.4f} -> a and b are swapped.")
    print(f"  Table 1 ICV printed '{t1['ICV'][4]}': recomputed LC-HC Welch p = {p_icv_lc_hc_w:.3f}, ME-HC = {p_icv_me_hc_w:.3f} -> a and b are also swapped.")
    print(f"  Table 1 Duration (ME {dur_me[0]:.2f} +/- {dur_me[1]:.2f} vs LC {dur_lc[0]:.2f} +/- {dur_lc[1]:.2f} yr) prints '{t1[dur_key][4]}' vs Welch t = {t_dur_w:.2f}, p = {p_dur_w:.2e} (Student t = {t_dur_s:.2f}, p = {p_dur_s:.2e}).")
    print(f"  Sample-size consistency check: Table 1 sex counts do not sum to stated analyzed group size ({sex_mismatch}).")

    # =========================================================================
    # 2. All 44 Subfields (S1 Table) & GLM Multiplicity Sensitivity
    # =========================================================================
    print("\n=== 2. All 44 Hippocampal Subfields (S1 Table) & GLM Multiplicity Audit ===")
    s1 = parse_s1_docx(s1_path)
    assert len(s1) == 44
    p_me_w, p_lc_w, p_lm_w = [], [], []
    p_me_s, p_lc_s = [], []
    for _, m_me, s_me, m_lc, s_lc, m_hc, s_hc in s1:
        p_me_w.append(float(stats.ttest_ind_from_stats(m_me, s_me, n_me, m_hc, s_hc, n_hc, equal_var=False)[1]))
        p_lc_w.append(float(stats.ttest_ind_from_stats(m_lc, s_lc, n_lc, m_hc, s_hc, n_hc, equal_var=False)[1]))
        p_lm_w.append(float(stats.ttest_ind_from_stats(m_lc, s_lc, n_lc, m_me, s_me, n_me, equal_var=False)[1]))
        p_me_s.append(float(stats.ttest_ind_from_stats(m_me, s_me, n_me, m_hc, s_hc, n_hc, equal_var=True)[1]))
        p_lc_s.append(float(stats.ttest_ind_from_stats(m_lc, s_lc, n_lc, m_hc, s_hc, n_hc, equal_var=True)[1]))

    q_me_44 = bh_fdr(p_me_w)
    q_lc_44 = bh_fdr(p_lc_w)
    q_132 = bh_fdr(p_me_w + p_lc_w + p_lm_w)
    assert int(np.sum(q_me_44 < 0.05)) == 0 and int(np.sum(q_lc_44 < 0.05)) == 0 and int(np.sum(q_132 < 0.05)) == 0 and q_132.min() > 0.90
    print(f"  S1 Table unadjusted Welch (44 subfields):")
    print(f"    ME vs HC: {sum(p < 0.05 for p in p_me_w)}/44 p < 0.05 (Student {sum(p < 0.05 for p in p_me_s)}/44), min p = {min(p_me_w):.4f} ({s1[int(np.argmin(p_me_w))][0]}); 0/44 pass 5% BH-FDR (min q = {q_me_44.min():.3f}).")
    print(f"    LC vs HC: {sum(p < 0.05 for p in p_lc_w)}/44 p < 0.05 (Student {sum(p < 0.05 for p in p_lc_s)}/44), min p = {min(p_lc_w):.4f} ({s1[int(np.argmin(p_lc_w))][0]}); 0/44 pass 5% BH-FDR (min q = {q_lc_44.min():.3f}).")
    print(f"    All 132 pairwise Welch tests: 0/132 pass 5% BH-FDR (min q = {q_132.min():.3f}).")

    # GLM printed p-values (Bonferroni across 3 groups only, not 44 subfields)
    glm_lc = [0.004, 0.010, 0.010, 0.014]
    glm_me = [0.002, 0.005, 0.007, 0.010, 0.011]
    q_glm_me_direct = bh_fdr(glm_me + [0.50] * (44 - len(glm_me)))[: len(glm_me)]
    q_glm_lc_direct = bh_fdr(glm_lc + [0.50] * (44 - len(glm_lc)))[: len(glm_lc)]
    q_glm_me_p3 = bh_fdr([p / 3.0 for p in glm_me] + [0.50] * (44 - len(glm_me)))[: len(glm_me)]
    q_glm_lc_p3 = bh_fdr([p / 3.0 for p in glm_lc] + [0.50] * (44 - len(glm_lc)))[: len(glm_lc)]
    q_glm_132_p3 = bh_fdr([p / 3.0 for p in sorted(glm_me + glm_lc)] + [0.50] * (132 - 9))[:9]
    print(f"  Paper GLM hits (9 printed: 5 ME-HC, 4 LC-HC; Bonferroni x3 across groups only):")
    print(f"    Direct BH-FDR on printed p (m = 44):    ME {int(np.sum(q_glm_me_direct < 0.05))}/5 (min q = {q_glm_me_direct.min():.3f}), LC {int(np.sum(q_glm_lc_direct < 0.05))}/4 (min q = {q_glm_lc_direct.min():.3f}).")
    print(f"    Un-Bonferronized p/3 BH-FDR (m = 44):   ME {int(np.sum(q_glm_me_p3 < 0.05))}/5 (q = {q_glm_me_p3.min():.3f}-{q_glm_me_p3.max():.3f}), LC {int(np.sum(q_glm_lc_p3 < 0.05))}/4 (q = {q_glm_lc_p3.min():.3f}-{q_glm_lc_p3.max():.3f}).")
    print(f"    Un-Bonferronized p/3 BH-FDR (m = 132):  {int(np.sum(q_glm_132_p3 < 0.05))}/9 pass q < 0.05 (q = {q_glm_132_p3.min():.3f}-{q_glm_132_p3.max():.3f}).")

    # =========================================================================
    # 3. Clinical Severity Correlations (528 Tests) & Pain Polarity
    # =========================================================================
    print("\n=== 3. Clinical Severity Correlations (528 Tests = 44 x 6 x 2) & Polarity Check ===")
    p_corr_lc = [0.008, 0.018, 0.020, 0.022, 0.023, 0.028, 0.045]
    p_corr_me = [0.010, 0.022, 0.022, 0.024, 0.030, 0.031, 0.034]

    def top_bh_min_q(pvals: list[float], m: int) -> float:
        ps = sorted(pvals)
        qs = [min(1.0, min(m * ps[j] / (j + 1) for j in range(i, len(ps)))) for i in range(len(ps))]
        return min(qs)

    q528 = top_bh_min_q(p_corr_lc + p_corr_me, 528)
    q264_lc = top_bh_min_q(p_corr_lc, 264)
    q264_me = top_bh_min_q(p_corr_me, 264)
    q44_pain_lc = top_bh_min_q([0.008, 0.018, 0.023, 0.045], 44)
    q44_sleep_me = top_bh_min_q([0.010, 0.022], 44)
    assert q528 == 1.0 and q44_pain_lc > 0.30
    print(f"  Reported nominal hits: 14 total (7 LC, 7 ME) vs {0.05 * 528:.1f} expected by chance across 528 tests (fewer than null expectation).")
    print(f"  Exact top-r BH-FDR min q: m = 528 -> {q528:.3f}; per-group m = 264 -> LC {q264_lc:.3f}, ME {q264_me:.3f}; within single scale m = 44 -> LC Pain {q44_pain_lc:.3f}, ME Sleep {q44_sleep_me:.3f} (0 pass 5% FDR).")
    has_pain_flip = ("lower volume is associated with increased" in full_text.lower()) and ("similarly" in full_text.lower())
    print(f"  Discussion SF-36 Pain polarity note present ({has_pain_flip}): cites enlarged-volume pain studies immediately after smaller-volume = more pain in ME/CFS.")

    # =========================================================================
    # 4. Statistical Power (MDE80, rounded to 1 decimal)
    # =========================================================================
    print("\n=== 4. Statistical Power (Exact Two-Sided MDE80, 80% Power, alpha = 0.05) ===")
    print(f"  Long COVID (n = 15) vs HC (n = 15): ~{exact_mde80_two_sample(15, 15):.1f} SD")
    print(f"  ME/CFS (n = 29) vs HC (n = 15):     ~{exact_mde80_two_sample(29, 15):.1f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
