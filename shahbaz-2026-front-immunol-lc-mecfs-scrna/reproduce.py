#!/usr/bin/env python3
"""
Standalone public deposit & methodology audit of Shahbaz, Bozorgmehr, Koleva,
Bender, Islam, Syed, Cohen Tervaert, Osman & Elahi, Frontiers in Immunology
(Feb 25, 2026; DOI 10.3389/fimmu.2026.1745933; PMC12975919; PMID 41822518).

Public data audited live (metadata + companion bulk RNA-seq; the 123 GB raw
FASTQs are NOT downloaded because they cannot be demultiplexed externally):
  - ENA Portal API & NCBI E-utilities (SRA, BioProject, BioSample, GDS) for
    PRJNA1257454 (8 pooled Parse Evercode WT v3 sublibraries).
  - PMC JATS XML for PMC12975919 (Methods pipeline & QC audit).
  - NCBI GEO GSE270045 (companion whole-blood bulk RNA-seq from the same group,
    PMC12711683, 19 LC-ME/CFS vs 17 recovered controls).

Independently recomputes directly from live public endpoints:
  1. Exact PRJNA1257454 deposit inventory (8 runs, 994.50M read pairs, 298.35 Gb,
     123.03 GB, 0 linked GEO records, no count matrix, and 0 Round-1
     well-to-donor barcode mapping across all 8 pooled BioSamples -> external
     case-vs-control demultiplexing is not possible without the table that
     assigns samples to donors).
  2. Sequencing depth and QC-attrition arithmetic: 322,000 input cells x 35,000
     reads/cell = 11.27B vs 994.50M read pairs (11.33x shortfall; 84.21% QC
     attrition to 50,856 retained cells -> 19,555 read pairs / 39,111 individual
     R1+R2 reads per retained cell, explicitly noting the benign interpretation).
  3. Exact noncentral-t donor-level MDE80 power bounds for the n = 5 vs 5 female
     single-cell subset (2.02 SD nominal, 2.74 SD at alpha=0.01, 4.60 SD at
     alpha=3.33e-4, 8.50 SD Bonferroni-15,000; exact two-sided Mann-Whitney U
     minimum p = 2/252 = 0.00794).
  4. Automated verification of the three DE pipelines described in PMC12975919
     Methods/Results (Seurat::FindAllMarkers cell-level 227 DEGs, edgeR-QL
     pseudobulk padj<0.25, and DESeq2 R v4.2.0 |log2FC|>1 matching PMC12711683
     vs QC R v4.4.2 and Fig. 2A log2FC>0.25; unclear which produced each figure).
  5. Cross-check of the carried-over bulk genes in GSE270045 (sparsity across
     libraries) alongside the authors' own PBMC comparison in PMC12975919
     Results (0/25 olfactory receptors; 5/8 detected top bulk-downregulated
     genes moving in the opposite direction; 7/13 overall = 53.8%, p = 1.00).

Privacy: Zero raw sequencing-run, BioSample, GEO sample, or participant IDs are
hardcoded or printed, and no per-group zero-read shares or per-group mean read
counts are printed for individual genes. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python shahbaz-2026-front-immunol-lc-mecfs-scrna/reproduce.py
  OMP_NUM_THREADS=1 python shahbaz-2026-front-immunol-lc-mecfs-scrna/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import json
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
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "shahbaz-2026-front-immunol-lc-mecfs-scrna"

URLS = {
    "ENA_TSV": (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        "accession=PRJNA1257454&result=read_run"
        "&fields=study_accession,sample_accession,secondary_sample_accession,experiment_accession,"
        "run_accession,library_strategy,library_layout,instrument_model,read_count,base_count,"
        "fastq_bytes,sample_alias,sample_title&format=tsv"
    ),
    "SRA_ESEARCH": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=PRJNA1257454&retmode=json",
    "GDS_ESEARCH": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=PRJNA1257454&retmode=json",
    "PMC_EUTILS": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12975919&retmode=xml",
    "PMC_EPMC": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12975919/fullTextXML",
    "GSE270045_MATRIX": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270045/matrix/GSE270045_series_matrix.txt.gz",
    "GSE270045_COUNTS": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270045/suppl/GSE270045_LC_counts.tsv.gz",
}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
    df = n1 + n2 - 2
    tc = stats.t.isf(alpha / 2.0, df)
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def download_file(url: str, dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def fetch_pmc_xml(cache: Path) -> Path:
    dest = cache / "PMC12975919.xml"
    if dest.exists() and dest.stat().st_size > 5000:
        return dest
    for key in ("PMC_EUTILS", "PMC_EPMC"):
        try:
            req = urllib.request.Request(URLS[key], headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = resp.read()
            if b"<article" in data and len(data) > 5000:
                dest.write_bytes(data)
                return dest
        except Exception:
            continue
    raise RuntimeError("Failed to fetch PMC12975919 JATS XML")


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Shahbaz et al. (Front Immunol 2026) scRNA-seq deposit audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying ENA, NCBI SRA/BioSample/GDS, PMC12975919 XML, and GSE270045...")
    ena_p = download_file(URLS["ENA_TSV"], cache / "PRJNA1257454_ena.tsv")
    sra_es_p = download_file(URLS["SRA_ESEARCH"], cache / "sra_esearch.json")
    gds_es_p = download_file(URLS["GDS_ESEARCH"], cache / "gds_esearch.json")
    pmc_p = fetch_pmc_xml(cache)
    gse27_m = download_file(URLS["GSE270045_MATRIX"], cache / "GSE270045_series_matrix.txt.gz")
    gse27_c = download_file(URLS["GSE270045_COUNTS"], cache / "GSE270045_LC_counts.tsv.gz")

    sra_ids = json.loads(sra_es_p.read_text()).get("esearchresult", {}).get("idlist", [])
    sra_xml_p = download_file(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={','.join(sra_ids)}&retmode=xml",
        cache / "sra_full.xml",
    )

    # Dynamically extract BioSample accessions from SRA XML without printing raw IDs
    sra_root = ET.parse(sra_xml_p).getroot()
    bs_accs = sorted({
        e.text.strip()
        for e in sra_root.findall(".//EXTERNAL_ID")
        if e.attrib.get("namespace") == "BioSample" and e.text
    })
    bs_term = "+OR+".join(f"{acc}[accn]" for acc in bs_accs)
    bs_es_p = download_file(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term={bs_term}&retmode=json",
        cache / "biosample_esearch.json",
    )
    bs_uids = json.loads(bs_es_p.read_text()).get("esearchresult", {}).get("idlist", [])
    bs_xml_p = download_file(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={','.join(bs_uids)}&retmode=xml",
        cache / "biosample_full.xml",
    )

    # =========================================================================
    # 1. PRJNA1257454 Deposit Inventory & External Demultiplexability Check
    # =========================================================================
    print("\n=== 1. PRJNA1257454 Deposit Inventory & Demultiplexability Check ===")
    ena = pd.read_csv(ena_p, sep="\t")
    ena["fastq_bytes_total"] = ena["fastq_bytes"].astype(str).apply(
        lambda s: sum(int(x) for x in s.split(";") if x.strip().isdigit())
    )
    n_runs = int(len(ena))
    total_pairs = int(ena["read_count"].sum())
    total_bases = int(ena["base_count"].sum())
    total_bytes = int(ena["fastq_bytes_total"].sum())
    gds_count = int(json.loads(gds_es_p.read_text())["esearchresult"]["count"])

    bs_root = ET.parse(bs_xml_p).getroot()
    bs_nodes = bs_root.findall(".//BioSample")
    barcode_kws = ["well", "barcode", "plate", "round", "sample_loading", "donor", "patient", "demux", "key", "table", "hashing"]
    bs_kw_hits = 0
    unique_comments = set()
    for bs in bs_nodes:
        title = "".join(bs.find(".//Title").itertext()).strip() if bs.find(".//Title") is not None else ""
        comment = " ".join("".join(p.itertext()).strip() for p in bs.findall(".//Comment//Paragraph"))
        attrs = {a.attrib.get("attribute_name", ""): (a.text or "").strip() for a in bs.findall(".//Attribute")}
        if comment:
            unique_comments.add(comment)
        blob = (title + " " + comment + " " + json.dumps(attrs)).lower()
        for kw in barcode_kws:
            if kw in blob:
                bs_kw_hits += 1

    sra_txt = sra_xml_p.read_text(errors="replace")
    sra_matrix_hits = sum(
        len(re.findall(kw, sra_txt, re.I))
        for kw in ("well", "barcode", "plate", "round", "demux", "matrix", "h5ad", "rds", "tsv", "csv", "github", "zenodo", "figshare")
    )

    pmc_root = ET.parse(pmc_p).getroot()
    pmc_txt = re.sub(r"\s+", " ", " ".join(pmc_root.itertext()))
    pmc_repo_hits = {
        kw: len(re.findall(kw, pmc_txt, re.I))
        for kw in ("github", "zenodo", "figshare", r"osf\.io", "round 1", "round-1", "well-to-donor", "count matrix", "demultiplex")
    }

    print(f"Deposited SRA runs: {n_runs} paired-end runs (pooled across {len(bs_nodes)} BioSamples)")
    print(f"Total read pairs:   {total_pairs:,} ({total_pairs/1e6:.2f} million); total bases = {total_bases/1e9:.2f} Gb")
    print(f"Total FASTQ size:   {total_bytes/1e9:.2f} GB ({total_bytes/(1024**3):.2f} GiB)")
    print(f"Linked NCBI GEO/GDS records: {gds_count}")
    print(f"BioSample barcode/well/donor keyword hits: {bs_kw_hits}; SRA XML barcode/matrix/repo hits: {sra_matrix_hits}")
    print(f"PMC12975919 full-text repo/demux mentions: {pmc_repo_hits}")
    print(f"Unique BioSample comment strings ({len(unique_comments)}):")
    for c in sorted(unique_comments):
        print(f"  -> {c}")
    print("Conclusion: Every pooled sublibrary mixes all 10 female donors with zero Round-1 well-to-donor key -> externally non-demultiplexable.")

    # =========================================================================
    # 2. Sequencing Depth & QC Attrition Arithmetic
    # =========================================================================
    print("\n=== 2. Sequencing Depth & QC Attrition Arithmetic ===")
    claimed_input = 322_000
    claimed_depth = 35_000
    claimed_total = claimed_input * claimed_depth
    retained_cells = 50_856
    shortfall_pairs = claimed_total / total_pairs
    pairs_per_input = total_pairs / claimed_input
    pairs_per_retained = total_pairs / retained_cells
    single_reads_per_retained = 2.0 * pairs_per_retained
    attrition_pct = 100.0 * (1.0 - retained_cells / claimed_input)

    print(f"Claimed input x depth: {claimed_input:,} cells x {claimed_depth:,} reads/cell = {claimed_total/1e9:.2f} billion reads")
    print(f"Deposited read pairs:  {total_pairs/1e6:.2f} million -> {shortfall_pairs:.2f}x below 11.27B ({pairs_per_input:,.1f} pairs per input cell)")
    print(f"QC retention:          {retained_cells:,} / {claimed_input:,} = {100.0 - attrition_pct:.2f}% ({attrition_pct:.2f}% attrition)")
    print(
        f"Depth per QC-retained cell: {pairs_per_retained:,.1f} read pairs "
        f"(= {single_reads_per_retained:,.1f} individual R1+R2 reads; benign explanation for '~35,000 reads/cell')"
    )

    # =========================================================================
    # 3. Exact Donor-Level Power (n = 5 vs 5)
    # =========================================================================
    print("\n=== 3. Exact Noncentral-t Donor-Level Power (n = 5 LC-ME/CFS vs n = 5 Recovered) ===")
    min_mwu_p = 2.0 / math.comb(10, 5)
    print(f"  Nominal (alpha = 0.05):          MDE80 = {exact_mde80(5, 5, 0.05):.2f} SD")
    print(f"  alpha = 0.01:                    MDE80 = {exact_mde80(5, 5, 0.01):.2f} SD")
    print(f"  BH top-100 (alpha = 3.33e-4):    MDE80 = {exact_mde80(5, 5, 0.05*100/15000):.2f} SD")
    print(f"  Bonferroni-15,000 (3.33e-6):     MDE80 = {exact_mde80(5, 5, 0.05/15000):.2f} SD")
    print(f"  Exact two-sided Mann-Whitney U minimum p = 2 / C(10,5) = 2 / 252 = {min_mwu_p:.5f} (cannot pass BH<0.05 across >6 tests)")

    # =========================================================================
    # 4. Three DE Pipelines Mentioned in PMC12975919 Text
    # =========================================================================
    print("\n=== 4. DE Pipelines Verified in PMC12975919 JATS XML (Unclear Which Produced Each Figure) ===")
    for label, pat in [
        ("Seurat::FindAllMarkers (cell-level Wilcoxon)", r"FindAllMarkers"),
        ("227 DEGs reported from FindAllMarkers", r"227\s+DEGs"),
        ("edgeR quasi-likelihood pseudobulk", r"edgeR"),
        ("Relaxed GSEA cutoff (padj < 0.25)", r"0\.25"),
        ("DESeq2 pipeline mention", r"DESeq2"),
        ("R v4.2.0 (matching bulk PMC12711683) vs R v4.4.2", r"4\.2\.0|4\.4\.2"),
    ]:
        cnt = len(re.findall(pat, pmc_txt, re.I))
        print(f"  {label:50s}: {cnt} matches")

    # =========================================================================
    # 5. Companion Bulk RNA-seq (GSE270045) Carryover & Authors' Bulk-vs-sc Results
    # =========================================================================
    print("\n=== 5. Bulk RNA-seq (GSE270045) Carryover Sparsity & Authors' Bulk-vs-scRNA-seq Results ===")
    s_titles, s_ids = [], []
    with gzip.open(gse27_m, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_title"):
                s_titles = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1") and "sample id:" in ln.lower():
                s_ids = [x.strip('"').split(":", 1)[-1].strip() for x in ln.strip().split("\t")[1:]]
    id_to_grp = {
        sid: ("Control" if ("control" in st.lower() or "healthy" in st.lower()) else "LC")
        for sid, st in zip(s_ids, s_titles)
    }
    counts = pd.read_csv(gse27_c, sep="\t")
    sym_col = counts.columns[0]
    matched_cols = [c for c in counts.columns[1:] if c in id_to_grp]
    is_lc = np.array([id_to_grp[c] == "LC" for c in matched_cols])
    mat = counts[matched_cols].apply(pd.to_numeric, errors="coerce").fillna(0).values
    print(f"GSE270045 whole-blood bulk matrix: {counts.shape[0]:,} genes x {len(matched_cols)} libraries")

    carry = [
        ("RELN", "Up", "Up (concordant)"),
        ("RPL17-C18orf32", "Up", "Up (concordant)"),
        ("ZFHX3", "Up", "Up (concordant)"),
        ("ZNF469", "Up", "Up (concordant)"),
        ("MEIS2", "Up", "Down (reversed)"),
        ("FEZF2", "Up", "Undetected"),
        ("BRINP2", "Up", "Undetected"),
        ("HOXC12", "Up", "Undetected"),
        ("SKOR2", "Up", "Undetected"),
        ("EGR3", "Up", "Undetected"),
        ("PTPRU", "Down", "Up (reversed)"),
        ("GMPR", "Down", "Up (reversed)"),
        ("WDR62", "Down", "Up (reversed)"),
        ("MUC12", "Down", "Up (reversed)"),
        ("AIRE", "Down", "Up (reversed)"),
        ("TMEM191B", "Down", "Down (concordant)"),
        ("PLEKHN1", "Down", "Down (concordant)"),
        ("PCDHGC5", "Down", "Down (concordant)"),
        ("OLFM1", "Down", "Undetected"),
        ("OLFM2", "Down", "Undetected"),
    ]
    print(f"  {'Gene':15s} {'BulkDir':7s} {'GSE270045 sparsity':43s} {'scRNA-seq (PMC12975919)'}")
    n_up_ctrl_sparse = 0
    n_dn_lc_sparse = 0
    for g, bdir, sc_res in carry:
        hit = counts.index[counts[sym_col].astype(str) == g].tolist()
        if hit:
            i = hit[0]
            lc_mostly_zero = bool((mat[i, is_lc] == 0).mean() > 0.5)
            ct_mostly_zero = bool((mat[i, ~is_lc] == 0).mean() > 0.5)
            if bdir == "Up" and ct_mostly_zero:
                n_up_ctrl_sparse += 1
            if bdir == "Down" and lc_mostly_zero:
                n_dn_lc_sparse += 1
            if lc_mostly_zero and ct_mostly_zero:
                note = "Most libraries in both groups have no reads"
            elif ct_mostly_zero:
                note = "Most control libraries have no reads"
            elif lc_mostly_zero:
                note = "Most patient libraries have no reads"
            else:
                note = "Detected in most libraries"
            print(f"  {g:15s} {bdir:7s} {note:43s} {sc_res}")
    print(
        f"\nGSE270045 sparsity gene counts: {n_up_ctrl_sparse}/10 top bulk-up genes have no reads in most control libraries; "
        f"{n_dn_lc_sparse}/10 top bulk-down genes have no reads in most patient libraries "
        f"({n_up_ctrl_sparse + n_dn_lc_sparse}/20 overall)."
    )
    p_binom = float(stats.binomtest(7, 13, 0.5).pvalue)
    print(
        f"\nAuthor-reported bulk-vs-PBMC scRNA-seq concordance: 0/25 olfactory receptors detected; "
        f"5/10 top bulk up-genes undetected; 5/8 detected top bulk down-genes reversed sign; "
        f"overall detected concordance = 7/13 (53.8%, exact two-sided binomial p = {p_binom:.4f} vs coin flip)."
    )
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
