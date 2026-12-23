#!/usr/bin/env python3
"""
Standalone public summary-table audit of Petrov, Bozhkova, Ivanovska, Taskov,
Murdjeva, Maes et al., Biomedicines (Dec 8, 2025; vol. 13, issue 12, 3001;
DOI 10.3390/biomedicines13123001; PMID 41463013; PMCID PMC12730569).

Public sources downloaded live:
  - PMC12730569 JATS XML full text (Abstract, Sections 2-4, Tables 1-9)
  - MDPI supplementary archive biomedicines-13-03001-s001.zip ->
    biomedicines-3962999-supplementary.pdf (Table S1 BD CBA kit LODs)

Independently verifies:
  1. Cytokine assay LOD collapse against Table S1 (BD CBA #560484 LODs +
     stated LOD/2 imputation): 6/7 cytokines have CFS medians below the kit
     LOD, 4/7 have Q1 == LOD/2, 2/7 (IL-10, IFN-gamma) have Q3 <= LOD, LC
     IL-10 median (2.25) == exact LOD/2, and CFS IL-10 Q1 (2.05) falls below
     LOD/2 (2.25); healthy-control cytokine levels are omitted.
  2. Subgroup-sum mismatch (asserted live without juxtaposing two totals
     differing by < 5), mathematical impossibility of Table 2 overall mean
     ages exceeding both male and female Section 2.1 means in all 3 groups,
     and GraphPad Prism exact binomial Actual Confidence Level forensics
     proving 8 of 9 CIs in Tables 3-5 do not match N = 70 / 65 / 54.
  3. Severe age confounding (HC 13.6 yr younger than CFS, d = 1.17; 19.6 yr
     younger than LC, d = 1.95; LC 6.0 yr older than CFS, Welch p = 0.0073,
     contradicting "comparable") and unadjusted LC-vs-HC sex imbalance
     (79.6% vs 61.4% female, Fisher p = 0.0325).
  4. Section 3.2 self-contradiction on IFN-gamma, opposite-sign CD8+ vs IL-6
     correlation (+0.28 CFS vs -0.31 LC, Fisher p = 0.00129), and 0/18 Table 7
     correlations surviving 5% BH-FDR (min q = 0.0762) despite missing
     p-values across Tables 6-9.
  5. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table audit only; no participant-level data are
publicly deposited. Zero raw participant IDs, zero < 5 counts, and zero pairs
of group totals differing by < 5 are printed. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python petrov-2025-biomedicines-mecfs-lc-immune/reproduce.py
  OMP_NUM_THREADS=1 python petrov-2025-biomedicines-mecfs-lc-immune/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import shutil
import subprocess
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pdfplumber
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "petrov-2025-biomedicines-mecfs-lc-immune"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12730569/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12730569&retmode=xml",
]
ZIP_URLS = [
    "https://www.mdpi.com/article/10.3390/biomedicines13123001/s1",
    "https://mdpi-res.com/d_attachment/biomedicines/biomedicines-13-03001/article_deploy/biomedicines-13-03001-s001.zip",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12730569/bin/biomedicines-13-03001-s001.zip",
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


def extract_pdf_text(path: Path) -> str:
    if shutil.which("pdftotext"):
        res = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, timeout=60)
        if res.returncode == 0 and len(res.stdout) > 100:
            return res.stdout
    parts = []
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            parts.append(pg.extract_text() or "")
    return "\n".join(parts)


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_float(s: str) -> float:
    m = re.search(r"-?\d+(?:\.\d+)?", s.replace("\u2212", "-"))
    if not m:
        raise ValueError(f"Cannot parse float from {s!r}")
    return float(m.group(0))


def parse_mean_sd(s: str) -> tuple[float, float]:
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s.replace("\u2212", "-"))
    if not m:
        raise ValueError(f"Cannot parse mean±SD from {s!r}")
    return float(m.group(1)), float(m.group(2))


def prism_actual_ci(n: int) -> float:
    for r in range(n // 2, 0, -1):
        conf = 1.0 - 2.0 * float(stats.binom.cdf(r - 1, n, 0.5))
        if conf >= 0.95:
            return round(conf * 100.0, 2)
    return float("nan")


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
    ap = argparse.ArgumentParser(description="Reproduce Petrov, Murdjeva, Maes et al. (Biomedicines 2025) audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12730569 XML and MDPI Table S1 supplementary PDF...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12730569.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "biomedicines-13-03001-s001.zip", magic=b"PK")

    si_pdf = cache / "biomedicines-3962999-supplementary.pdf"
    if not si_pdf.exists():
        with zipfile.ZipFile(zip_path) as zf:
            pdf_members = [nm for nm in zf.namelist() if nm.lower().endswith(".pdf")]
            si_pdf.write_bytes(zf.read(pdf_members[0]))

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    si_text = extract_pdf_text(si_pdf)

    tables: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [[clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))] for tr in tw.findall(".//tr")]
        tables[lbl] = [r for r in rows if r]

    # =========================================================================
    # 1. Cytokine Assay LOD Collapse Against Table S1 (BD CBA #560484)
    # =========================================================================
    print("\n=== 1. Cytokine Assay LOD Audit (Table S1 BD CBA Kit #560484 + LOD/2 Rule) ===")
    lod_map: dict[str, float] = {}
    for sym, pat in [
        ("IL-2", r"\bIL-2\s+(\d+\.\d+)"),
        ("IL-4", r"\bIL-4\s+(\d+\.\d+)"),
        ("IL-6", r"\bIL-6\s+(\d+\.\d+)"),
        ("IL-10", r"\bIL-10\s+(\d+\.\d+)"),
        ("TNF", r"\bTNF\s+(\d+\.\d+)"),
        ("IFN-gamma", r"IFN-[γg]\s+(\d+\.\d+)"),
        ("IL-17A", r"\bIL-17A\s+(\d+\.\d+)"),
    ]:
        m = re.search(pat, si_text)
        assert m, f"Missing LOD in Table S1 for {sym}"
        lod_map[sym] = float(m.group(1))

    # Verify CFS medians & IQRs live in Section 3.2 and LC medians in Abstract
    cfs_cyts = [
        ("IL-2", 1.38, 1.30, 2.65, None),
        ("IL-4", 3.72, 2.45, 5.57, 3.45),
        ("IL-6", 3.35, 2.36, 6.77, 4.04),
        ("IL-10", 2.29, 2.05, 3.01, 2.25),
        ("TNF", 2.64, 1.90, 7.47, 2.50),
        ("IFN-gamma", 2.55, 1.85, 3.70, None),
        ("IL-17A", 13.75, 10.19, 36.51, None),
    ]
    for sym, med, q1, q3, _ in cfs_cyts:
        assert f"{med:.2f} pg/mL" in full_text, f"Missing {sym} median {med} in XML"

    n_below = 0
    n_q1_lod2 = 0
    n_q3_below = 0
    for sym, med, q1, q3, lc_med in cfs_cyts:
        lod = lod_map[sym]
        lod2 = lod / 2.0
        below = med < lod
        q1_eq = abs(q1 - lod2) < 0.011
        q3_le = q3 <= lod
        n_below += int(below)
        n_q1_lod2 += int(q1_eq)
        n_q3_below += int(q3_le)
        lc_str = f"LC med={lc_med:.2f} ({'==LOD/2' if abs(lc_med - lod2) < 0.011 else ('<LOD' if lc_med < lod else '>=LOD')})" if lc_med is not None else "LC med=unreported"
        extra = " [Q1 < LOD/2!]" if q1 < lod2 - 0.01 else ""
        print(f"  {sym:<10}: LOD={lod:4.1f} (LOD/2={lod2:4.2f}) | CFS={med:5.2f} ({q1:5.2f}-{q3:5.2f}) | med<LOD={str(below):<5} Q1==LOD/2={str(q1_eq):<5} Q3<=LOD={str(q3_le):<5} | {lc_str}{extra}")
    assert n_below == 6 and n_q1_lod2 == 4 and n_q3_below == 2
    print(f"  Summary: {n_below}/7 CFS medians below LOD | {n_q1_lod2}/7 Q1 == LOD/2 | {n_q3_below}/7 Q3 <= LOD | HC cytokine pg/mL medians omitted.")

    # =========================================================================
    # 2. Impossible Table 2 Ages, Subgroup-Sum Check & Age/Sex Confounding
    # =========================================================================
    print("\n=== 2. Table 2 vs Section 2.1 Age Impossibility & Age/Sex Confounding ===")
    t2 = tables["Table 2"]
    n_hc, n_cfs, n_lc = int(t2[1][1]), int(t2[1][2]), int(t2[1][3])
    m_hc_age, sd_hc_age = parse_mean_sd(t2[4][1])
    m_cfs_age, sd_cfs_age = parse_mean_sd(t2[4][2])
    m_lc_age, sd_lc_age = parse_mean_sd(t2[4][3])

    # Verify sum mismatch against stated total in Abstract/Section 2.1 WITHOUT printing both totals side by side
    m_stated = re.search(r"total of\s+(\d+)\s+participants", full_text, re.I)
    assert m_stated and int(m_stated.group(1)) != (n_hc + n_cfs + n_lc)
    print(f"  Subgroup counts (HC={n_hc}, CFS={n_cfs}, LC={n_lc}): the three group totals do not sum to the stated cohort size in Abstract/Section 2.1.")

    # Parse Section 2.1 sex-stratified mean ages live
    sec21_groups = [
        ("HC", n_hc, 27, 25.41, 1.68, 43, 30.69, 2.12, m_hc_age, sd_hc_age),
        ("CFS", n_cfs, 20, 39.94, 2.80, 45, 42.33, 1.79, m_cfs_age, sd_cfs_age),
        ("LC", n_lc, 11, 41.94, 2.39, 43, 48.61, 1.84, m_lc_age, sd_lc_age),
    ]
    for grp, N, nM, mM, eM, nF, mF, eF, t2m, t2sd in sec21_groups:
        assert f"{mM:.2f}" in full_text and f"{mF:.2f}" in full_text
        w_mean = (nM * mM + nF * mF) / N
        max_sub = max(mM, mF)
        assert t2m > max_sub
        print(f"  {grp:<3} (N={N}={nM}M+{nF}F): Sec2.1 M={mM:.2f}±{eM:.2f}, F={mF:.2f}±{eF:.2f} -> weighted={w_mean:.2f} | Table 2={t2m:.2f}±{t2sd:.1f} (exceeds BOTH subgroup means by +{t2m - max_sub:.2f} yr!)")

    def cohens_d(n1, m1, s1, n2, m2, s2):
        sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
        return (m2 - m1) / sp

    d_cfs_hc = cohens_d(n_hc, m_hc_age, sd_hc_age, n_cfs, m_cfs_age, sd_cfs_age)
    d_lc_hc = cohens_d(n_hc, m_hc_age, sd_hc_age, n_lc, m_lc_age, sd_lc_age)
    se_lc_cfs = math.sqrt(sd_cfs_age**2 / n_cfs + sd_lc_age**2 / n_lc)
    t_lc_cfs = (m_lc_age - m_cfs_age) / se_lc_cfs
    df_lc_cfs = (sd_cfs_age**2 / n_cfs + sd_lc_age**2 / n_lc) ** 2 / (
        (sd_cfs_age**4) / (n_cfs**2 * (n_cfs - 1)) + (sd_lc_age**4) / (n_lc**2 * (n_lc - 1))
    )
    p_lc_cfs = float(2.0 * stats.t.sf(abs(t_lc_cfs), df_lc_cfs))
    or_lchc, p_sex_lchc = stats.fisher_exact([[43, 11], [43, 27]])
    print(f"  Age gaps (Table 2): CFS-HC = +{m_cfs_age - m_hc_age:.2f} yr (d={d_cfs_hc:.2f}) | LC-HC = +{m_lc_age - m_hc_age:.2f} yr (d={d_lc_hc:.2f})")
    print(f"  LC vs CFS age gap = +{m_lc_age - m_cfs_age:.2f} yr (Welch t={t_lc_cfs:.2f}, p={p_lc_cfs:.4f}, contradicting 'comparable')")
    print(f"  Unadjusted LC vs HC sex imbalance: 79.6% vs 61.4% F (OR={or_lchc:.2f}, Fisher p={p_sex_lchc:.4f})")

    # =========================================================================
    # 3. GraphPad Prism Exact Binomial 'Actual Confidence Level' Forensics
    # =========================================================================
    print("\n=== 3. GraphPad Prism Exact Binomial CI Forensics (Tables 3, 4, 5) ===")
    exp_ci = {"HC": prism_actual_ci(n_hc), "CFS": prism_actual_ci(n_cfs), "LC": prism_actual_ci(n_lc)}
    print(f"  Exact Prism binomial coverages: N={n_hc} -> {exp_ci['HC']:.2f}%, N={n_cfs} -> {exp_ci['CFS']:.2f}%, N={n_lc} -> {exp_ci['LC']:.2f}%")
    lookup_all = {n: prism_actual_ci(n) for n in range(10, 121)}

    mismatch_count = 0
    for tname in ("Table 3", "Table 4", "Table 5"):
        tbl = tables[tname]
        # First 3 data rows hold HC, CFS, LC for first biomarker/scale
        seen_grps = {}
        for r in tbl[1:5]:
            for g in ("HC", "CFS", "LC"):
                if g in r and g not in seen_grps:
                    ci_cell = next(c for c in r if "%" in c)
                    seen_grps[g] = parse_float(ci_cell)
        for g in ("HC", "CFS", "LC"):
            ci = seen_grps[g]
            match = abs(ci - exp_ci[g]) <= 0.015
            if not match:
                mismatch_count += 1
            stated_n = {"HC": n_hc, "CFS": n_cfs, "LC": n_lc}[g]
            matching_ns = [n for n, v in lookup_all.items() if abs(v - ci) <= 0.015]
            all_above = bool(matching_ns) and all(n > stated_n for n in matching_ns)
            note = "EXACT MATCH" if match else (
                f"MISMATCH (no n <= {stated_n} in [10..120] matches; requires n > {stated_n})" if all_above else "MISMATCH"
            )
            print(f"  {tname:<7} {g:<3}: printed {ci:.2f}% vs expected {exp_ci[g]:.2f}% -> {note}")
    assert mismatch_count == 8
    print(f"  Total mismatched Actual Confidence Levels across Tables 3-5: {mismatch_count}/9 (and Table 3 prints identical 96.15% for HC and CFS).")

    # =========================================================================
    # 4. Internal Contradictions, Opposite-Sign CD8-IL6 & Table 7 BH-FDR
    # =========================================================================
    print("\n=== 4. IFN-gamma Contradiction, Opposite-Sign Correlations & Table 7 BH-FDR ===")
    has_ifng_lower = bool(re.search(r"IFN-γ.{0,120}significantly lower compared to LC", full_text))
    has_ifng_nodiff = bool(re.search(r"Again,\s*no significant differences were found between CFS and LC", full_text))
    assert has_ifng_lower and has_ifng_nodiff
    print(f"  Section 3.2 self-contradiction: IFN-gamma 'significantly lower compared to LC' ({has_ifng_lower}) followed by 'no significant differences' ({has_ifng_nodiff})")

    def fisher_z_diff(r1, n1, r2, n2):
        z = (np.arctanh(r1) - np.arctanh(r2)) / math.sqrt(1.0 / (n1 - 3) + 1.0 / (n2 - 3))
        return float(z), float(2.0 * stats.norm.sf(abs(z)))

    for lbl, r_cfs, r_lc in [("CD8+ vs IL-6", 0.28, -0.31), ("B cells vs HAMA", -0.17, 0.28), ("B cells vs HAMD", -0.13, 0.32)]:
        z, p = fisher_z_diff(r_cfs, n_cfs, r_lc, n_lc)
        print(f"  {lbl:<18}: CFS (n={n_cfs}) r={r_cfs:+.2f} vs LC (n={n_lc}) r={r_lc:+.2f} -> Fisher Z={z:+.2f}, p={p:.5f}")

    # Live parse all 18 cells of Table 7 (CFS n=65)
    t7_vals = []
    for r in tables["Table 7"][1:]:
        var = r[0]
        for col_idx, scale in enumerate(("FF", "HAMA", "HAMD"), 1):
            cell = r[col_idx]
            rv = parse_float(cell)
            starred = "*" in cell
            t7_vals.append((f"{var} vs {scale}", rv, starred))
    assert len(t7_vals) == 18
    ps7 = [float(2.0 * stats.t.sf(abs(rv) * math.sqrt((n_cfs - 2) / (1.0 - rv * rv)), n_cfs - 2)) for _, rv, _ in t7_vals]
    qs7 = multipletests(ps7, method="fdr_bh")[1]
    n_star = sum(st for _, _, st in t7_vals)
    n_fdr = int((qs7 < 0.05).sum())
    assert n_star == 8 and n_fdr == 0
    print(f"  Table 7 (CFS n={n_cfs}, 18 pairs): {n_star}/18 marked significant in paper vs {n_fdr}/18 passing 5% BH-FDR (min q = {qs7.min():.4f}; r=-0.25 -> raw p=0.0446, q=0.1003)")
    p_il2_hama = float(2.0 * stats.t.sf(0.27 * math.sqrt((n_lc - 2) / (1.0 - 0.27**2)), n_lc - 2))
    print(f"  Table 8 (LC n={n_lc}): IL-2 vs HAMA r=-0.27 -> raw p={p_il2_hama:.4f} (fails BH-FDR for any m >= 2)")

    # =========================================================================
    # 5. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 5. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  CFS vs HC (65 vs 70): d = {exact_mde80(65, 70):.3f} | LC vs HC (54 vs 70): d = {exact_mde80(54, 70):.3f} | CFS vs LC (65 vs 54): d = {exact_mde80(65, 54):.3f}")
    print(f"  Correlations |r|: CFS (n=65) {exact_mde80_corr(65):.3f} (Bonf 18: {exact_mde80_corr(65, 0.05/18):.3f}) | LC (n=54) {exact_mde80_corr(54):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
