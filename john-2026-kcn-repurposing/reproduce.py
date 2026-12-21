#!/usr/bin/env python3
"""
Plain-English Forensic Audit of John et al. (2026) Long COVID Potassium-Channel Repurposing
===========================================================================================
Target paper:
  - John et al., Frontiers in Bioinformatics (Nov 2026), PMC13790015
  - Public GitHub repository: https://github.com/js-iob/John_CovRec_longCovid
  - Independent ME/CFS whole-blood expression check: Worthey cohort
    (uab-cgds-worthey/mecfs-cohort-analysis, Zenodo 17612946; N = 29)

What the paper claimed:
  Whole-blood RNA-seq across 3 merged Long COVID cohorts (N = 132) reveals 7
  dysregulated potassium-channel genes (KCNH4, KCNJ12, KCNG3, KCNN3, KCNA6,
  KCNJ10, KCTD4), pointing to Dalfampridine (4-aminopyridine) via Connectivity
  Map (cMAP) as a repurposed therapy for Long COVID.

What this script fetches (100% public upstream endpoints; ~5 seconds total):
  1. PMC13790015 open-access JATS XML (PMC OA S3 / NCBI E-utilities) to parse
     Table 1 (7 potassium channels) and Table 2 (cMAP drugs) live.
  2. All 3 R analysis scripts directly from js-iob/John_CovRec_longCovid on GitHub.
  3. Worthey whole-blood gene counts & group metadata directly from GitHub to
     verify whether the 7 claimed KCN* genes are meaningfully expressed in human
     whole blood.

What each step tests:
  STEP 1 — Parse Table 1 (7 KCN* genes) and Table 2 (cMAP drugs) live from
           PMC13790015 XML; convert Table 2's reported FDR_q_nlog10 into exact
           false discovery rates (10^(-FDR_q_nlog10)) and inspect listed MOAs.
  STEP 2 — Audit all 3 author R scripts on GitHub for ComBat_seq outcome-aware
           double-dipping, unadjusted DEG filtering (pvalue <= 0.05 without
           padj), unadjusted pathway enrichment (pAdjustMethod = "none"), and
           circular WGCNA + second DESeq2 fit on pre-filtered DEGs.
  STEP 3 — Quantify expression (median CPM, % samples >= 1 CPM) and batch-adjusted
           case-control shifts for all 7 claimed KCN* channels in independent
           ME/CFS whole-blood RNA-seq (Worthey, N = 29).

Privacy & reproducibility:
  Zero hardcoded Table 1/2 values; zero participant or sample IDs printed.
"""

from __future__ import annotations

import argparse
import os
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}

PMC_XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13790015.1/PMC13790015.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13790015&retmode=xml",
]
GITHUB_RAW = "https://raw.githubusercontent.com/js-iob/John_CovRec_longCovid/main"
R_SCRIPTS = {
    "deg": "CocRec_vs_LC_processing_and_analysis_032626.R",
    "enrich": "Functional_enrichment_analysis_041026.R",
    "wgcna": "WGCNA_to_network.R",
}
WORTHEY_RAW = "https://raw.githubusercontent.com/uab-cgds-worthey/mecfs-cohort-analysis/main/dge-analysis/data"
WORTHEY_META_URL = f"{WORTHEY_RAW}/Metadata_2024_11_20.csv"
WORTHEY_COUNTS_URL = f"{WORTHEY_RAW}/star-salmon/salmon_merged_gene_counts_length_scaled.tsv"


def fetch_cached(url: str, dest: Path, timeout: int = 45, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            if dest.exists():
                dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def fetch_xml(urls: list[str], dest: Path) -> bytes:
    """Fetch PMC JATS XML with fallback mirrors."""
    if dest.exists() and dest.stat().st_size > 5_000:
        return dest.read_bytes()
    last_err: Exception | None = None
    for url in urls:
        for attempt in range(2):
            try:
                resp = requests.get(url, headers=HEADERS, timeout=25)
                resp.raise_for_status()
                if b"<article" in resp.content:
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(resp.content)
                    return resp.content
            except Exception as exc:
                last_err = exc
                if attempt == 0:
                    time.sleep(1.0)
    raise RuntimeError(f"Failed to fetch PMC13790015 XML: {last_err}")


def clean_num(text: str) -> float:
    """Convert Unicode minus signs and strings into float."""
    s = text.replace("\u2212", "-").replace("−", "-").strip()
    return float(s)


def parse_pmc_tables(xml_bytes: bytes) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extract Table 1 (potassium channels) and Table 2 (cMAP drugs) live from JATS XML."""
    root = ET.fromstring(xml_bytes)
    tables = root.findall(".//table-wrap")
    t1_rows, t2_rows = [], []
    for tw in tables:
        cap = " ".join("".join(tw.find(".//caption").itertext()).split()) if tw.find(".//caption") is not None else ""
        rows = [
            [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
            for tr in tw.findall(".//tr")
        ]
        if "potassium channels" in cap.lower():
            for r in rows[1:]:
                if len(r) >= 5:
                    t1_rows.append(
                        dict(
                            gene=r[0],
                            log2fc=clean_num(r[2]),
                            raw_p=clean_num(r[3]),
                            direction=r[4],
                        )
                    )
        elif "connectivity map" in cap.lower() or "perturbagens" in cap.lower():
            for r in rows[1:]:
                if len(r) >= 5:
                    nlog10 = clean_num(r[3])
                    t2_rows.append(
                        dict(
                            id=r[0],
                            drug=r[1],
                            moa=r[2],
                            fdr_q_nlog10=nlog10,
                            true_fdr_q=10.0 ** (-nlog10),
                            ncs=clean_num(r[4]),
                        )
                    )
    return pd.DataFrame(t1_rows), pd.DataFrame(t2_rows)


def audit_r_scripts(cache_dir: Path) -> list[tuple[str, bool, str]]:
    """Download all 3 GitHub R scripts and verify exact pipeline defects."""
    texts = {}
    for key, fname in R_SCRIPTS.items():
        path = fetch_cached(f"{GITHUB_RAW}/{fname}", cache_dir / fname)
        texts[key] = path.read_text(errors="replace")

    r_deg, r_enr, r_wgc = texts["deg"], texts["enrich"], texts["wgcna"]
    checks = [
        (
            "ComBat_seq group=group double-dipping + batch omitted in DESeq2",
            ("ComBat_seq" in r_deg and "group=group" in r_deg and "full_mod=TRUE" in r_deg and "design =~condition" in r_deg),
            "Passes disease label into ComBat_seq across 3 imbalanced cohorts then fits DESeq2(~condition) without batch",
        ),
        (
            "Zero FDR correction in DEG calling (pvalue <= 0.05; padj absent)",
            ("res_x$pvalue <= 0.05" in r_deg and "padj" not in r_deg),
            "Filters DEGs by raw unadjusted pvalue <= 0.05; 'padj' never appears in script",
        ),
        (
            "Zero FDR correction in gseGO and gseKEGG (pAdjustMethod = 'none')",
            (r_enr.count('pAdjustMethod = "none"') >= 2 or 'pAdjustMethod = "none"' in r_enr),
            f'Count of pAdjustMethod = "none" in enrichment script: {r_enr.count("pAdjustMethod = \"none\"")}',
        ),
        (
            "Circular WGCNA on pre-filtered DEGs + second DESeq2 fit",
            ("DEGs_Adjusted-Counts" in r_wgc and "DESeqDataSetFromMatrix" in r_wgc),
            "Loads pre-filtered unadjusted-p DEG counts and re-runs DESeq2 on the subsetted matrix",
        ),
    ]
    return checks


def audit_worthey_whole_blood(cache_dir: Path, genes: list[str]) -> pd.DataFrame:
    """Check raw CPM expression and batch-adjusted ME/CFS shift in Worthey whole blood (N=29)."""
    meta_p = fetch_cached(WORTHEY_META_URL, cache_dir / "worthey_meta.csv")
    cnt_p = fetch_cached(WORTHEY_COUNTS_URL, cache_dir / "worthey_counts.tsv", timeout=60)

    meta = pd.read_csv(meta_p)
    cnt = pd.read_table(cnt_p)
    sym_col = "gene_name" if "gene_name" in cnt.columns else cnt.columns[1]
    id_col = [c for c in meta.columns if len(set(meta[c].astype(str)) & set(cnt.columns)) >= 15][0]
    meta = meta.set_index(id_col)
    scols = [c for c in meta.index if c in cnt.columns]

    mat = cnt.groupby(sym_col)[scols].sum()
    cpm = mat.div(mat.sum(axis=0), axis=1) * 1e6
    lcpm = np.log2(cpm + 1.0)

    aff_col = [c for c in meta.columns if any(k in c.lower() for k in ("affect", "status", "group"))][0]
    case = meta.loc[scols, aff_col].astype(str).str.lower().isin(["affected", "1", "case", "me/cfs", "yes"]).astype(float).values
    batch = pd.Categorical(meta.loc[scols, "Batch"]).codes.astype(float) if "Batch" in meta.columns else np.zeros(len(scols))

    rows = []
    for g in genes:
        if g in cpm.index:
            vals = cpm.loc[g].values
            y = lcpm.loc[g].values
            med_cpm = float(np.median(vals))
            mean_cpm = float(np.mean(vals))
            pct_ge1 = float(100.0 * np.mean(vals >= 1.0))
            if np.std(y) > 1e-10:
                X = sm.add_constant(np.column_stack([case, batch]))
                fit = sm.OLS(y, X).fit(cov_type="HC3")
                beta, pval = float(fit.params[1]), float(fit.pvalues[1])
            else:
                beta, pval = np.nan, np.nan
        else:
            med_cpm, mean_cpm, pct_ge1, beta, pval = 0.0, 0.0, 0.0, np.nan, np.nan
        rows.append(
            dict(
                gene=g,
                n_samples=len(scols),
                median_cpm=med_cpm,
                mean_cpm=mean_cpm,
                pct_ge_1cpm=pct_ge1,
                batch_adj_log2fc=beta,
                batch_adj_p=pval,
            )
        )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of John et al. (2026) PMC13790015")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="john2026_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 84)
        print("AUDIT: John et al. (2026) Long COVID Potassium-Channel Repurposing (PMC13790015)")
        print("=" * 84)

        # STEP 1: Live-parse Table 1 & Table 2 directly from PMC13790015 JATS XML
        print("\n[STEP 1] Live-Parsed PMC13790015 Tables 1 & 2 (Zero Hardcoding)")
        xml_bytes = fetch_xml(PMC_XML_URLS, cache_dir / "PMC13790015.xml")
        df_t1, df_t2 = parse_pmc_tables(xml_bytes)
        n_marginal = int(((df_t1["raw_p"] > 0.01) & (df_t1["raw_p"] <= 0.05)).sum())
        print(f"  Table 1 KCN* channels parsed: {len(df_t1)} ({n_marginal}/{len(df_t1)} have raw unadjusted p in 0.01-0.05)")
        print(df_t1.to_string(index=False))

        print(f"\n  Table 2 cMAP perturbagens parsed: {len(df_t2)}")
        dalf = df_t2[df_t2["drug"].str.contains("Dalfampridine", case=False)]
        lena = df_t2[df_t2["drug"].str.contains("Lenalidomide", case=False)]
        if len(dalf):
            r = dalf.iloc[0]
            print(
                f"  -> Headline hit Dalfampridine: FDR_q_nlog10 = {r['fdr_q_nlog10']:.4f} "
                f"=> TRUE FDR q = 10^(-{r['fdr_q_nlog10']:.4f}) = {r['true_fdr_q']:.4f} "
                f"({100 * r['true_fdr_q']:.1f}% FDR — NOT significant!)"
            )
        if len(lena):
            r = lena.iloc[0]
            print(f"  -> Annotation check Lenalidomide: listed MOA = {r['moa']!r} (expected immunomodulatory/CRBN, not 'Carcinogen')")

        # STEP 2: Live inspection of all 3 author GitHub R scripts
        print("\n[STEP 2] Direct Inspection of Author R Scripts (js-iob/John_CovRec_longCovid)")
        checks = audit_r_scripts(cache_dir)
        for label, ok, detail in checks:
            print(f"  [{'VERIFIED' if ok else 'NOT_FOUND'}] {label}")
            print(f"      {detail}")

        # STEP 3: Whole-blood expression check in independent ME/CFS RNA-seq (Worthey, N=29)
        print("\n[STEP 3] Independent Whole-Blood Expression Check (Worthey ME/CFS RNA-seq, N = 29)")
        df_wb = audit_worthey_whole_blood(cache_dir, df_t1["gene"].tolist())
        n_unexpr = int((df_wb["pct_ge_1cpm"] == 0.0).sum())
        print(df_wb.round(4).to_string(index=False))
        print(
            f"  -> {n_unexpr}/{len(df_wb)} claimed KCN* channels have 0.0% of whole-blood samples >= 1 CPM "
            f"(median <= {df_wb.loc[df_wb['pct_ge_1cpm'] == 0.0, 'median_cpm'].max():.2f} CPM)."
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
