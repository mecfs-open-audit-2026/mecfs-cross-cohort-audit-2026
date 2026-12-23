#!/usr/bin/env python3
"""
Standalone public XML and supplementary-document audit of Godlewska, Sylvester,
Emir, Sharpley, Clarke, Williams, Goncalves, Raman, Valkovic, and Cowen,
Molecular Psychiatry (Jul 12, 2025; vol. 30, issue 11, 5215-5226;
DOI 10.1038/s41380-025-03108-8; PMID 40652046; PMCID PMC12532701).

Public sources downloaded live:
  - PMC12532701 JATS XML full text (Tables 1-3 and text)
  - Springer supplementary document (41380_2025_3108_MOESM1_ESM.docx: Tables S1-S2)

Verifies directly from the live public files:
  1. Benjamini-Hochberg 5% false-discovery rate (FDR) across all 18 biological
     7T MRS metabolites (6 pgACC + 6 dACC + 6 calf muscle): only 1 of 18 passes
     (dACC Total choline: p = 0.0008, q = 0.0144 across 18 / 0.0096 across 12
     brain metabolites), driven by Long COVID vs controls (p = 0.0002) while
     ME/CFS vs controls is null (p = 0.210).
  2. Neither headline brain lactate result passes 5% FDR across 18 metabolites
     (q = 0.084) or 12 brain metabolites (q = 0.056). Unadjusted dACC Lactate is
     null (F = 1.693, p = 0.194; raw means 1.14 ME/CFS, 1.11 LC, 0.98 HC) and
     becomes nominal only after linear age adjustment across an 11.7-year
     ME/CFS-vs-Long COVID age gap (32.6 vs 44.3 yr, p = 0.001). Direct ME/CFS vs
     Long COVID pairwise lactate tests are non-significant in both voxels
     (pgACC p = 0.052; dACC p = 0.088).
  3. pgACC Glutathione (p = 0.040, q = 0.180), all 6 muscle metabolites
     (p = 0.094-0.551), and all 7 BACS cognitive tests in MOESM1 Table S2
     (min q = 0.105) fail 5% FDR.
  4. Table 3 Muscle IMCL prints LC = 1.1 (0.03) (Mean (SEM) verified across
     Tables 1-3), implying unadjusted F = 13.014 (p = 1.86e-5) versus printed
     F = 1.442 (p = 0.244) -- indicating a likely 10-fold decimal typo for 0.3
     (which gives F = 2.477, p = 0.092).
  5. Prominent author disclosures in the paper (exploratory non-correction,
     failed primary creatine replication, 1.35 ppm lactate-macromolecule overlap,
     unpredicted/possible chance choline hit, and medication/comorbidity limits).

Privacy & scope: Summary-table audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python godlewska-2025-mol-psychiatry-7t-mrs/reproduce.py
  OMP_NUM_THREADS=1 python godlewska-2025-mol-psychiatry-7t-mrs/reproduce.py --cache-dir /path/to/cache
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
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "godlewska-2025-mol-psychiatry-7t-mrs"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12532701&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12532701/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41380-025-03108-8/MediaObjects/41380_2025_3108_MOESM1_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12532701/bin/41380_2025_3108_MOESM1_ESM.docx",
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


def parse_mean_sem(s: str) -> tuple[float, float]:
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*\(\s*(\d+(?:\.\d+)?)\s*\)", s.replace("−", "-"))
    if not m:
        raise ValueError(f"Cannot parse Mean (SEM) from: {s!r}")
    return float(m.group(1)), float(m.group(2))


def parse_f_p(s: str) -> tuple[float, float]:
    # Handles both '1.054, 0.355' and typo '1.054. 0.355'
    m = re.search(r"(\d+(?:\.\d+)?)\s*[,.]\s+(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse (F, p) from: {s!r}")
    return float(m.group(1)), float(m.group(2))


def parse_ns(s: str, default: tuple[int, int, int] = (21, 22, 23)) -> tuple[int, int, int]:
    m = re.search(r"n\s*=\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)", s)
    if m:
        return int(m.group(1)), int(m.group(2)), int(m.group(3))
    return default


def anova_from_mean_sem(
    means: list[float], sems: list[float], ns: tuple[int, int, int]
) -> tuple[float, float]:
    k = len(means)
    N = sum(ns)
    sds = [se * math.sqrt(n) for se, n in zip(sems, ns)]
    grand = sum(m * n for m, n in zip(means, ns)) / N
    ssb = sum(n * ((m - grand) ** 2) for m, n in zip(means, ns))
    ssw = sum((n - 1) * (sd ** 2) for sd, n in zip(sds, ns))
    F = (ssb / (k - 1)) / (ssw / (N - k))
    p = float(stats.f.sf(F, k - 1, N - k))
    return F, p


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
        description="Reproduce Godlewska et al. (Mol Psychiatry 2025) 7T MRS audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12532701 JATS XML and MOESM1 supplementary document...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12532701.xml")
    docx_path = download_with_fallback(
        MOESM1_URLS, cache / "41380_2025_3108_MOESM1_ESM.docx", binary_magic=b"PK"
    )

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    # =========================================================================
    # 1. Parse Tables 2 & 3 Live from XML (All 18 Biological MRS Metabolites)
    # =========================================================================
    cap2 = clean_ws("".join(root.find(".//table-wrap[@id='Tab2']/caption").itertext()))
    cap3 = clean_ws("".join(root.find(".//table-wrap[@id='Tab3']/caption").itertext()))
    assert "Mean (SEM)" in cap2 and "Mean (SEM)" in cap3

    metabolites: list[dict] = []
    qc_rows: list[dict] = []

    # Parse Table 2 (pgACC + dACC)
    cur_reg = ""
    t2_trs = root.findall(".//table-wrap[@id='Tab2']//tbody/tr")
    i = 0
    while i < len(t2_trs):
        vals = [clean_ws("".join(c.itertext())) for c in t2_trs[i].findall("./*")]
        if len(vals) == 1 and vals[0] in ("pgACC", "dACC"):
            cur_reg = vals[0]
            i += 1
            continue
        if len(vals) >= 5:
            label = vals[0]
            cfs_m, cfs_se = parse_mean_sem(vals[1])
            lc_m, lc_se = parse_mean_sem(vals[2])
            hc_m, hc_se = parse_mean_sem(vals[3])
            pF, pp = parse_f_p(vals[4])
            # Collect 3 pairwise lines (current row col 5 + next two single-cell rows)
            pw_cells = [vals[5]] if len(vals) > 5 else []
            j = i + 1
            while j < len(t2_trs) and len(t2_trs[j].findall("./*")) == 1:
                c_txt = clean_ws("".join(t2_trs[j].itertext()))
                if c_txt in ("pgACC", "dACC"):
                    break
                pw_cells.append(c_txt)
                j += 1
            is_bio = any(
                label.startswith(k)
                for k in ("Creatine", "Glutamate", "Glutamine", "Glutathione", "Lactate", "Total choline")
            )
            if is_bio:
                ns = parse_ns(label)
                pw_parsed = None
                if len(pw_cells) >= 3 and all(x != "N/A" for x in pw_cells[:3]):
                    pw_parsed = {
                        "ME_vs_HC": parse_f_p(pw_cells[0]),
                        "LC_vs_HC": parse_f_p(pw_cells[1]),
                        "ME_vs_LC": parse_f_p(pw_cells[2]),
                    }
                clean_name = re.sub(r"\s*\(n\s*=.*$", "", label).strip()
                metabolites.append(
                    {
                        "region": cur_reg,
                        "name": clean_name,
                        "ns": ns,
                        "means": [cfs_m, lc_m, hc_m],
                        "sems": [cfs_se, lc_se, hc_se],
                        "printed_F": pF,
                        "printed_p": pp,
                        "pairwise": pw_parsed,
                    }
                )
            else:
                # QC row (pgACC uses 24,21,24; dACC uses 23,17,21)
                qc_ns = (24, 21, 24) if cur_reg == "pgACC" else (23, 17, 21)
                qc_rows.append(
                    {
                        "region": cur_reg,
                        "name": label,
                        "ns": qc_ns,
                        "means": [cfs_m, lc_m, hc_m],
                        "sems": [cfs_se, lc_se, hc_se],
                        "printed_F": pF,
                        "printed_p": pp,
                    }
                )
            i = j
            continue
        i += 1

    # Parse Table 3 (Calf Muscle)
    for tr in root.findall(".//table-wrap[@id='Tab3']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) >= 5:
            label = vals[0]
            cfs_m, cfs_se = parse_mean_sem(vals[1])
            lc_m, lc_se = parse_mean_sem(vals[2])
            hc_m, hc_se = parse_mean_sem(vals[3])
            pF, pp = parse_f_p(vals[4])
            ns = parse_ns(label, default=(21, 22, 23))
            clean_name = re.sub(r"\s*\(n\s*=.*$", "", label).strip()
            metabolites.append(
                {
                    "region": "Muscle",
                    "name": clean_name,
                    "ns": ns,
                    "means": [cfs_m, lc_m, hc_m],
                    "sems": [cfs_se, lc_se, hc_se],
                    "printed_F": pF,
                    "printed_p": pp,
                    "pairwise": None,
                }
            )

    assert len(metabolites) == 18, f"Expected 18 biological MRS metabolites, got {len(metabolites)}"

    # Compute BH-FDR across all 18, brain 12, muscle 6, and per-region 6
    _, q_all18, _, _ = multipletests([m["printed_p"] for m in metabolites], method="fdr_bh")
    _, q_brain12, _, _ = multipletests([m["printed_p"] for m in metabolites[:12]], method="fdr_bh")
    _, q_musc6, _, _ = multipletests([m["printed_p"] for m in metabolites[12:]], method="fdr_bh")
    for idx, m in enumerate(metabolites):
        raw_F, raw_p = anova_from_mean_sem(m["means"], m["sems"], m["ns"])
        m["raw_F"] = raw_F
        m["raw_p"] = raw_p
        m["q_all18"] = float(q_all18[idx])
        m["q_group"] = float(q_brain12[idx]) if idx < 12 else float(q_musc6[idx - 12])

    n_pass_18 = sum(1 for m in metabolites if m["q_all18"] < 0.05)
    n_pass_brain12 = sum(1 for m in metabolites[:12] if m["q_group"] < 0.05)
    n_pass_musc6 = sum(1 for m in metabolites[12:] if m["q_group"] < 0.05)
    assert n_pass_18 == 1 and n_pass_brain12 == 1 and n_pass_musc6 == 0

    print("\n=== 1. 5% BH-FDR Across All 18 Biological MRS Metabolites ===")
    print(
        f"  Passing 5% BH-FDR: {n_pass_18}/18 overall | {n_pass_brain12}/12 brain | {n_pass_musc6}/6 calf muscle"
    )
    for m in metabolites:
        if m["printed_p"] < 0.05 or "IMCL" in m["name"]:
            pw_str = ""
            if m["pairwise"]:
                pw = m["pairwise"]
                pw_str = (
                    f" | pairwise ME-HC p={pw['ME_vs_HC'][1]:.4g}, "
                    f"LC-HC p={pw['LC_vs_HC'][1]:.4g}, ME-LC p={pw['ME_vs_LC'][1]:.4g}"
                )
            print(
                f"  {m['region']:6s} {m['name']:34s}: GLM F={m['printed_F']:.3f}, p={m['printed_p']:.4g} | "
                f"q18={m['q_all18']:.4f}, q12/6={m['q_group']:.4f} | unadj F={m['raw_F']:.3f}, p={m['raw_p']:.4g}{pw_str}"
            )

    # =========================================================================
    # 2. Table 3 Muscle IMCL Decimal-Typo Check & SEM Verification
    # =========================================================================
    print("\n=== 2. Table 3 Muscle IMCL Decimal-Typo Check & Mean (SEM) Verification ===")
    dacc_snr = [q for q in qc_rows if q["region"] == "dACC" and q["name"] == "SNR"][0]
    snr_F, snr_p = anova_from_mean_sem(dacc_snr["means"], dacc_snr["sems"], dacc_snr["ns"])
    imcl = [m for m in metabolites if "IMCL" in m["name"]][0]
    imcl_03_F, imcl_03_p = anova_from_mean_sem(imcl["means"], [0.1, 0.3, 0.1], imcl["ns"])
    assert abs(snr_F - dacc_snr["printed_F"]) < 0.005
    assert abs(imcl["raw_F"] - 13.014) < 0.02 and abs(imcl_03_F - 2.477) < 0.02

    print(
        f"  SEM confirmation (dACC SNR QC row): printed F = {dacc_snr['printed_F']:.3f} (p = {dacc_snr['printed_p']:.3f}) "
        f"vs recomputed F = {snr_F:.3f} (p = {snr_p:.3f})"
    )
    print(
        f"  Muscle IMCL as printed [LC 1.1 (0.03)]: unadjusted F = {imcl['raw_F']:.3f} (p = {imcl['raw_p']:.3e}) "
        f"vs printed age-adjusted F = {imcl['printed_F']:.3f} (p = {imcl['printed_p']:.3f})"
    )
    print(
        f"  Muscle IMCL if LC SEM = 0.30 (10x typo): unadjusted F = {imcl_03_F:.3f} (p = {imcl_03_p:.4f})"
    )

    # =========================================================================
    # 3. Table 1 Age/Medication Confounders & MOESM1 Table S2 BACS Battery
    # =========================================================================
    print("\n=== 3. Table 1 Confounders & MOESM1 Table S2 BACS Cognitive Tests ===")
    age_F, age_p = anova_from_mean_sem([32.6, 44.3, 40.5], [1.9, 2.3, 2.1], (24, 25, 24))
    assert abs(age_F - 7.995) < 0.02
    print(
        f"  Age (ME/CFS 32.6 vs LC 44.3 vs HC 40.5 yr): ME/CFS is 11.7 yr younger than LC "
        f"(recomputed ANOVA F = {age_F:.3f}, p = {age_p:.4f}; printed F = 8.062, p = 0.001)"
    )
    print("  Table 1 antidepressants (safe >= 5 counts): 5 of 24 ME/CFS and 6 of 25 Long COVID (HC listed as N/A).")

    # Parse MOESM1 Table S2 live from DOCX
    with zipfile.ZipFile(docx_path) as zf:
        doc = ET.fromstring(zf.read("word/document.xml"))
    ns_w = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tbls = doc.findall(".//w:body/w:tbl", ns_w)
    assert len(tbls) >= 2
    bacs_rows = []
    for tr in tbls[1].findall("w:tr", ns_w)[2:]:
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("w:tc", ns_w)]
        if vals and vals[0] != "" and len(vals) >= 5 and vals[4] != "":
            bf, bp = parse_f_p(vals[4])
            bacs_rows.append({"domain": vals[0], "me": vals[1], "lc": vals[2], "hc": vals[3], "F": bf, "p": bp})
    assert len(bacs_rows) == 7
    _, q_bacs, _, _ = multipletests([r["p"] for r in bacs_rows], method="fdr_bh")
    n_bacs_fdr = int(sum(q < 0.05 for q in q_bacs))
    assert n_bacs_fdr == 0
    min_bacs_q = float(min(q_bacs))
    tol = [r for r in bacs_rows if "Tower of London" in r["domain"]][0]
    print(
        f"  MOESM1 Table S2 BACS cognitive battery ({len(bacs_rows)} tests): {n_bacs_fdr}/{len(bacs_rows)} pass 5% BH-FDR "
        f"(smallest q = {min_bacs_q:.4f}; nominal Tower of London p = {tol['p']:.3f}, ME/CFS {tol['me']} > HC {tol['hc']})."
    )

    # =========================================================================
    # 4. Author Disclosures & Statistical Power
    # =========================================================================
    print("\n=== 4. Author Disclosures & Statistical Power ===")
    disclosures = {
        "exploratory_no_mult_corr": "no correction for multiple testing" in full_text.lower(),
        "primary_creatine_null": "negative for our primary objective" in full_text.lower(),
        "lactate_MM_overlap": "macromolecule (mm) resonance at ~1.35 ppm" in full_text.lower(),
        "choline_chance_caveat": "unpredicted and may be a chance finding" in full_text.lower(),
        "medications_caveat": "diversity of medications used, including antidepressants" in full_text.lower(),
    }
    assert all(disclosures.values())
    mde_nom = exact_mde80_two_sample(22, 17, alpha=0.05)
    mde_bonf = exact_mde80_two_sample(22, 17, alpha=0.05 / 18.0)
    print(f"  All 5 key author disclosures verified verbatim in XML: {all(disclosures.values())}")
    print(f"  Two-sided MDE80 (dACC lactate n = 22 vs 17): nominal alpha = 0.05 -> {mde_nom:.2f} SD; Bonferroni (18) -> {mde_bonf:.2f} SD")
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
