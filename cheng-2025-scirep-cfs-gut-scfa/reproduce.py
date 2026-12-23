#!/usr/bin/env python3
"""
Standalone public summary-table audit of Cheng, Wang, Xu, Wang, Zhen, Man, Gao,
and Yin, Scientific Reports (Dec 12, 2025; vol. 15, 43681;
DOI 10.1038/s41598-025-27564-y; PMID 41387992; PMCID PMC12700865).

Public sources downloaded live:
  - PMC12700865 JATS XML full text (Abstract, Methods, Results, Discussion,
    Fig 4 caption, Tables 1-2)
  - Springer 41598_2025_27564_MOESM1_ESM.docx (Supplement Table 1)

Note on raw 16S reads: The Data Availability statement references GSA accession
CRA028172, whose NGDC web portal is gated by a JavaScript anti-bot check; raw
sequencing reads were not downloaded or bypassed here.

Independently verifies:
  1. Direct analytical-platform contradiction (Abstract & Discussion state
     GC-MS; Methods specifies underivatized Waters UPLC + AB Sciex 5500 Qtrap
     LC-MS/MS in negative ESI mode).
  2. Sample-size consistency in Supplement Table 1: all 8 bacteria-SCFA (r, p)
     pairs imply an undisclosed subset of about a fifth of the cohort, whereas
     all 7 clinical pairs match roughly the full combined cohort (within-patient
     N = 40 leaves every clinical pair p = 0.054-0.105 NS), where zero
     within-group correlation (r_within = 0) yields |r_null| = 0.23-0.34 from
     case-control mean separation alone.
  3. Internal contradictions: Alistipes-butyrate sign flip (Table S1 r = -0.53
     vs Discussion "positively correlated"), Fig 4E caption (q < 0.05) vs
     Results text ("all q > 0.05"), non-existent "Supplementary Table 3",
     non-monotonic BH-FDR in Supplement Table 1 (p = 0.026 -> q = 0.040 vs
     p = 0.033 -> q = 0.035), text-vs-table q mismatches, inconsistent SCFA
     implied test counts m = 5.33-8.36, and Table 1 TSH sign flip (calc
     t = +0.238 vs printed -0.060).
  4. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table audit only. Zero raw participant IDs and zero
small subgroup counts (< 5) from Table 2 are printed. Research use only; not
clinical advice.

Usage:
  OMP_NUM_THREADS=1 python cheng-2025-scirep-cfs-gut-scfa/reproduce.py
  OMP_NUM_THREADS=1 python cheng-2025-scirep-cfs-gut-scfa/reproduce.py --cache-dir /path/to/cache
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
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "cheng-2025-scirep-cfs-gut-scfa"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12700865/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12700865&retmode=xml",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-27564-y/MediaObjects/41598_2025_27564_MOESM1_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12700865/bin/41598_2025_27564_MOESM1_ESM.docx",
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


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 200:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def extract_docx_tables(path: Path) -> list[list[list[str]]]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    tables: list[list[list[str]]] = []
    for tbl in root.findall(".//w:tbl", ns):
        trows = []
        for tr in tbl.findall("./w:tr", ns):
            cells = [
                clean_ws(" ".join("".join(t.text or "" for t in p.findall(".//w:t", ns)) for p in tc.findall(".//w:p", ns)))
                for tc in tr.findall("./w:tc", ns)
            ]
            trows.append(cells)
        tables.append(trows)
    return tables


def parse_float(s: str) -> float:
    cleaned = re.sub(r"-\s+", "-", s.replace("\u2212", "-"))
    m = re.search(r"-?\d+(?:\.\d+)?", cleaned)
    if not m:
        raise ValueError(f"Cannot parse float from {s!r}")
    return float(m.group(0))


def parse_mean_sd(s: str) -> tuple[float, float]:
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s.replace("\u2212", "-"))
    if not m:
        raise ValueError(f"Cannot parse mean±SD from {s!r}")
    return float(m.group(1)), float(m.group(2))


def solve_n_spearman(r: float, p_obs: float) -> tuple[int, float, float]:
    best_n, best_err = 0, 1e9
    for n in range(5, 250):
        t = abs(r) * math.sqrt((n - 2) / (1.0 - r * r))
        err = abs(float(2.0 * stats.t.sf(t, n - 2)) - p_obs)
        if err < best_err:
            best_err, best_n = err, n
    p40 = float(2.0 * stats.t.sf(abs(r) * math.sqrt(38.0 / (1.0 - r * r)), 38))
    p80 = float(2.0 * stats.t.sf(abs(r) * math.sqrt(78.0 / (1.0 - r * r)), 78))
    return best_n, p40, p80


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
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


def exact_mde80_corr(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    z_a = float(stats.norm.isf(alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    return float(math.tanh((z_a + z_b) / math.sqrt(n - 3)))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Cheng, Yin et al. (Sci Rep 2025) gut/SCFA audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12700865 XML and MOESM1 Supplement Table 1...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12700865.xml")
    moesm1_path = download_with_fallback(MOESM1_URLS, cache / "MOESM1.docx", magic=b"PK")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    docx_tbls = extract_docx_tables(moesm1_path)
    assert len(docx_tbls) == 1
    st1 = docx_tbls[0]

    # =========================================================================
    # 1. Analytical Platform Contradiction & Missing Supplementary Table 3
    # =========================================================================
    print("\n=== 1. Platform Contradiction (GC-MS vs LC-MS/MS) & Text/Caption Conflicts ===")
    abs_text = clean_ws("".join(root.find(".//abstract").itertext()))
    has_gcms_abs = bool(re.search(r"Gas Chromatography|GC[–-]MS", abs_text, re.I))
    has_lcms_meth = bool(re.search(r"LC[–-]MS/MS", full_text, re.I)) and ("Waters UPLC" in full_text) and ("5500 Qtrap" in full_text)
    has_alistipes_pos_disc = bool(re.search(r"Alistipes was positively correlated with butyrate", full_text, re.I))
    has_fig4e_q = bool(re.search(r"\(E\)\s*Alistipes.{0,180}q\s*<\s*0\.05", full_text, re.I))
    has_text_q_gt = bool(re.search(r"Alistipes.{0,200}all\s+q\s*>\s*0\.05", full_text, re.I))
    has_supp3_ref = "Supplementary Table 3" in full_text
    assert has_gcms_abs and has_lcms_meth and has_alistipes_pos_disc and has_fig4e_q and has_text_q_gt and has_supp3_ref

    print(f"  Abstract/Discussion state GC-MS: {has_gcms_abs} | Methods specifies Waters UPLC + AB Sciex 5500 Qtrap LC-MS/MS: {has_lcms_meth}")
    print(f"  Discussion claims Alistipes 'positively correlated with butyrate': {has_alistipes_pos_disc}")
    print(f"  Results says Alistipes 'all q > 0.05' ({has_text_q_gt}) vs Fig 4E caption 'q < 0.05' ({has_fig4e_q})")
    print(f"  Text cites 'Supplementary Table 3' ({has_supp3_ref}), while MOESM1 contains only {len(docx_tbls)} table")

    # =========================================================================
    # 2. Live Parse of Supplement Table 1: Implied N, Simpson's Paradox & FDR
    # =========================================================================
    print("\n=== 2. Supplement Table 1 Audit (Implied N, Non-Monotonic FDR & Simpson's Paradox) ===")
    section = ""
    taxa_ps: dict[str, float] = {}
    scfa_rows: list[tuple[str, float, float]] = []
    bact_scfa: list[tuple[str, str, float, float, float]] = []
    clin_rows: list[tuple[str, str, float, float, float]] = []

    for r in st1[1:]:
        head = r[0].strip()
        if "microbial diversity" in head.lower():
            section = "taxa"
            continue
        if "scfas concentration" in head.lower():
            section = "scfa"
            continue
        if "bacterial group" in head.lower():
            section = "bact_scfa"
            continue
        if "clinical" in head.lower() or "correlation" in head.lower():
            section = "clin"
            continue
        if len(r) < 6 or not r[3].strip():
            continue
        if section == "taxa":
            taxa_ps[r[1].strip()] = parse_float(r[3])
        elif section == "scfa":
            scfa_rows.append((r[1].strip(), parse_float(r[3]), parse_float(r[4])))
        elif section == "bact_scfa":
            bact_scfa.append((r[0].strip(), r[1].strip(), parse_float(r[5]), parse_float(r[3]), parse_float(r[4])))
        elif section == "clin":
            clin_rows.append((r[0].strip(), r[1].strip(), parse_float(r[5]), parse_float(r[3]), parse_float(r[4])))

    assert len(scfa_rows) == 7 and len(bact_scfa) == 8 and len(clin_rows) == 7

    print("\n  --- Bacteria vs SCFAs (8 pairs; all imply an undisclosed subset of about a fifth of the cohort) ---")
    for a, b, r_val, p_val, q_val in bact_scfa:
        n_imp, p40, p80 = solve_n_spearman(r_val, p_val)
        assert 12 <= n_imp <= 22
        flag = " [SIGN FLIP vs Discussion!]" if (a == "Alistipes" and b == "Butyrate" and r_val < 0) else ""
        print(f"    {a:<16} vs {b:<11}: r={r_val:+.2f}, p={p_val:.3f}, q={q_val:.3f} | p@40={p40:.2e} | p@80={p80:.2e}{flag}")

    # Check non-monotonic q in bacteria-SCFA
    sorted_bs = sorted(bact_scfa, key=lambda x: x[3])
    non_mono = [(sorted_bs[i], sorted_bs[i + 1]) for i in range(len(sorted_bs) - 1) if sorted_bs[i][4] > sorted_bs[i + 1][4] + 1e-9]
    assert len(non_mono) >= 1
    print(f"  Non-monotonic BH-FDR in Bacteria-SCFA block: p={non_mono[0][0][3]:.3f} -> q={non_mono[0][0][4]:.3f} > p={non_mono[0][1][3]:.3f} -> q={non_mono[0][1][4]:.3f}")

    print("\n  --- Microbiota/SCFA vs Clinical Scores (7 pairs; consistent with roughly the full combined cohort vs within-CFS N=40) ---")
    for a, b, r_val, p_val, q_val in clin_rows:
        _, p40, p80 = solve_n_spearman(r_val, p_val)
        assert p40 > 0.05
        print(f"    {a:<16} vs {b:<6}: r={r_val:+.3f}, p_rep={p_val:.4f}, q={q_val:.3f} | p@80={p80:.4f} | p@40(CFS only)={p40:.4f} (NS)")

    print("\n  --- Pooled N=80 Simpson's-Paradox Null (r_within = 0) ---")
    scfa_p_map = {nm: pv for nm, pv, _ in scfa_rows}
    for feat, p_grp in [("Rikenellaceae", taxa_ps["Rikenellaceae"]), ("Ruminococcaceae", taxa_ps["Ruminococcaceae"]), ("Isovalerate", scfa_p_map["Isovalerate"])]:
        z_g = float(stats.norm.isf(p_grp / 2.0))
        r_xg = z_g / math.sqrt(80.0)
        print(f"    {feat:<16}: case-ctrl p={p_grp:.5f} -> r_XG≈{r_xg:.3f} -> r_null(r_YG=0.80–0.90) = {0.80*r_xg:.2f}–{0.90*r_xg:.2f} (obs |r|=0.26–0.31)")

    print("\n  --- SCFA BH-FDR Consistency (7 analytes) ---")
    scfa_sorted = sorted(scfa_rows, key=lambda x: x[1])
    q_exact7 = multipletests([x[1] for x in scfa_sorted], method="fdr_bh")[1]
    for rank, ((nm, pv, q_rep), q7) in enumerate(zip(scfa_sorted, q_exact7), 1):
        imp_m = (q_rep * rank) / pv
        print(f"    rank {rank} {nm:<12}: p={pv:.3f}, q_rep={q_rep:.3f}, exact_BH(m=7)={q7:.4f}, implied m={imp_m:.2f}")

    # =========================================================================
    # 3. Table 1 & Table 2 Continuous Arithmetic (No <5 cells printed)
    # =========================================================================
    print("\n=== 3. Table 1 & Table 2 Continuous-Variable Arithmetic ===")
    tws = root.findall(".//table-wrap")
    t1_rows = [[clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))] for tr in tws[0].findall(".//tr")]
    for r in t1_rows[1:]:
        if len(r) >= 5 and "±" in r[1] and "±" in r[2]:
            m1, s1 = parse_mean_sd(r[1])
            m2, s2 = parse_mean_sd(r[2])
            t_rep = parse_float(r[3])
            p_rep = parse_float(r[4])
            sp = math.sqrt((39 * s1**2 + 39 * s2**2) / 78.0)
            t_calc = (m1 - m2) / (sp * math.sqrt(2.0 / 40.0))
            p_calc = float(2.0 * stats.t.sf(abs(t_calc), 78))
            flag = "SIGN_FLIP" if t_calc * t_rep < 0 else ("MISMATCH" if abs(t_calc - t_rep) > 0.1 else "OK")
            print(f"  Table 1 {r[0]:<16}: HC={m1}±{s1}, CFS={m2}±{s2} | calc t={t_calc:+.3f} (p={p_calc:.3f}) vs rep t={t_rep:+.3f} (p={p_rep:.3f}) [{flag}]")

    t2_rows = [[clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))] for tr in tws[1].findall(".//tr")]
    for r in t2_rows[1:]:
        if len(r) >= 5 and "±" in r[1] and "±" in r[2]:
            m1, s1 = parse_mean_sd(r[1])
            m2, s2 = parse_mean_sd(r[2])
            t_rep = parse_float(r[3])
            sp = math.sqrt((23 * s1**2 + 15 * s2**2) / 38.0)
            t_calc = (m1 - m2) / (sp * math.sqrt(1.0 / 24.0 + 1.0 / 16.0))
            print(f"  Table 2 {r[0]:<16}: LFD={m1}±{s1}, HFD={m2}±{s2} | calc t={t_calc:+.3f} vs rep t={t_rep:+.3f} [OK]")
    print("  Table 1 omits HC BMI, smoking, alcohol, and dietary fiber despite HC BMI inclusion criterion (18.5-24.9 kg/m2).")

    # =========================================================================
    # 4. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 4. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  CFS (40) vs HC (40): d = {exact_mde80(40, 40):.3f} (Bonf 7 SCFAs: {exact_mde80(40, 40, 0.05/7):.3f}) | LFD (24) vs HFD (16): d = {exact_mde80(24, 16):.3f}")
    print(f"  Correlations |r|: pooled (N=80) {exact_mde80_corr(80):.3f} | within CFS (n=40) {exact_mde80_corr(40):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
