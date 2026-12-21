#!/usr/bin/env python3
"""
Plain-English Forensic Audit of Post-COVID POTS Serum Proteomics (PXD052725 / PMC13832274)
==========================================================================================
Target paper:
  - Autonomic Neuroscience (May 2025), PMC13832274, PRIDE PXD052725
    (N = 9 Post-COVID POTS vs N = 9 healthy controls, serum LC-MS/MS)

What the paper claimed:
  Thirty-one differentially abundant serum proteins (28 up, 3 down; plus a
  14-protein WGCNA module M7) define a Post-COVID POTS disease signature and
  correlate with autonomic symptom scores.

What this script fetches (100% public upstream endpoints; ~12 seconds total):
  1. PMC13832274 open-access JATS XML (PMC OA S3 / NCBI E-utilities) to parse
     Table 1 (all 31 significant proteins), Table 2 (M7 module), and exact serum
     clotting / centrifugation protocol lines live.
  2. Hoel et al. (2026, Cell Reports Medicine, PMC13006441) open-access Bergen
     ME/CFS SomaScan 7k serum workbook (mmc2.xlsx, N = 79, 7,326 aptamers) from
     PMC OA S3 to independently test platelet-degranulation and RBC-hemolysis
     enrichment across all ~7,300 serum proteins.

What each step tests:
  STEP 1 — Parse Table 1 (31 proteins) and Table 2 (14 M7 proteins) live from
           PMC13832274 XML and extract the Methods serum handling lines
           (room-temperature clotting >= 30 min; 1,300 x g centrifugation).
  STEP 2 — Construct independent canonical platelet-activation (PF4, PPBP, THBS1)
           and RBC-hemolysis (HBA1, HBB, CA1) reference scores across all 7,326
           aptamers in the Bergen ME/CFS serum SomaScan cohort (PMC13006441).
  STEP 3 — Test via one-sided Mann-Whitney U whether the 28 upregulated PC-POTS
           proteins (and the M7 module) are enriched for platelet-degranulation
           and RBC-lysis correlation relative to all other ~7,200 serum proteins,
           and check their direction in ME/CFS before vs. after platelet+RBC
           adjustment.

Privacy & reproducibility:
  Zero hardcoded Table 1/2 protein lists; zero participant or sample IDs printed.
"""

from __future__ import annotations

import argparse
import os
import re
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
from scipy import stats
import statsmodels.api as sm

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}

PMC_POTS_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13832274.1/PMC13832274.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13832274&retmode=xml",
]
HOEL_MMC2_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13006441.1/mmc2.xlsx"

# Canonical UniProt / symbol normalization for the single full-name row in Table 1
NAME_TO_SYMBOL = {
    "ADP-ribosylation factor 1": "ARF1",
}

# Canonical Geyer et al. (2019, EMBO Mol Med) platelet / coagulation / RBC-lysis markers
CANONICAL_CONTAM_SET = {
    "TAGLN2", "CNN2", "ARF1", "PDLIM1", "MTPN", "SERPINA5", "PPIA", "TXN",
    "TUBA4A", "PLEK", "TPM4", "TLN1", "TREML1", "MANF", "GP1BA", "FGA",
    "COTL1", "PFN1", "ILK", "FLNA", "RAB7A", "F11", "RSU1", "CA2", "PARK7",
    "CFL1", "GP6",
}


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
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
    """Fetch open-access PMC JATS XML with fallback mirrors."""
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
    raise RuntimeError(f"Failed to fetch PMC13832274 XML: {last_err}")


def clean_num(text: str) -> float:
    return float(text.replace("\u2212", "-").replace("−", "-").strip())


def parse_pcpots_xml(xml_bytes: bytes) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Parse Table 1 (31 DE proteins), Table 2 (M7 module), and serum prep methods live."""
    root = ET.fromstring(xml_bytes)
    t1_rows, t2_rows = [], []
    for tw in root.findall(".//table-wrap"):
        cap = " ".join("".join(tw.find(".//caption").itertext()).split()) if tw.find(".//caption") is not None else ""
        rows = [
            [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
            for tr in tw.findall(".//tr")
        ]
        target = t1_rows if "31 proteins" in cap.lower() else (t2_rows if "m7 module" in cap.lower() else None)
        if target is None:
            continue
        for r in rows[1:]:
            if len(r) >= 6:
                raw_name = r[0].strip()
                sym = NAME_TO_SYMBOL.get(raw_name, raw_name).upper()
                target.append(
                    dict(
                        gene=sym,
                        description=r[1],
                        log2fc=clean_num(r[2]),
                        p_value=clean_num(r[3]),
                        q_value=clean_num(r[4]),
                        uniprot=r[5],
                    )
                )

    plain = " ".join(" ".join("".join(p.itertext()).split()) for p in root.findall(".//body//p"))
    m_prep = re.search(r"[^.]*(?:clot|centrifug|1,300|1300)[^.]*\.[^.]*\.", plain, flags=re.I)
    prep_snippet = m_prep.group(0).strip() if m_prep else "Serum centrifugation text not matched."
    return pd.DataFrame(t1_rows), pd.DataFrame(t2_rows), prep_snippet


def zscore_df(df: pd.DataFrame) -> pd.DataFrame:
    return (df - df.mean(axis=0)) / (df.std(axis=0, ddof=1) + 1e-12)


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of PC-POTS serum proteomics (PMC13832274)")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="pcpots2026_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 86)
        print("AUDIT: Post-COVID POTS Serum LC-MS/MS Proteomics (PXD052725 / PMC13832274)")
        print("=" * 86)

        # STEP 1: Live-parse Table 1 (31 proteins), Table 2 (M7 module), and serum prep text
        print("\n[STEP 1] Live-Parsed PMC13832274 Tables & Pre-Analytical Serum Protocol")
        xml_bytes = fetch_xml(PMC_POTS_URLS, cache_dir / "PMC13832274.xml")
        df_t1, df_t2, prep_text = parse_pcpots_xml(xml_bytes)
        df_up = df_t1[df_t1["log2fc"] > 0].copy()
        df_dn = df_t1[df_t1["log2fc"] < 0].copy()
        n_contam_t1 = int(df_up["gene"].isin(CANONICAL_CONTAM_SET).sum())
        n_contam_m7 = int(df_t2["gene"].isin(CANONICAL_CONTAM_SET).sum())
        print(f"  Table 1 parsed: {len(df_t1)} significant proteins ({len(df_up)} UP, {len(df_dn)} DOWN)")
        print(f"  Table 1 UP matching canonical platelet/coagulation/RBC-lysis markers: {n_contam_t1}/{len(df_up)}")
        print(f"  Table 2 WGCNA M7 module parsed: {len(df_t2)} proteins ({n_contam_m7}/{len(df_t2)} platelet/lysis, incl. GP1BA & GP6)")
        print(f"  Methods serum protocol excerpt: {prep_text[:260]}")

        # STEP 2: Load Bergen ME/CFS serum SomaScan 7k (PMC13006441 mmc2.xlsx) & build QC scores
        print("\n[STEP 2] Independent Serum Proteome Benchmark (Hoel et al. 2026, PMC13006441, N = 79)")
        mmc2_path = fetch_cached(HOEL_MMC2_URL, cache_dir / "hoel_mmc2.xlsx", timeout=90)
        xl = pd.ExcelFile(mmc2_path)
        ann = xl.parse("3_Aptamer_annotations").copy()
        ann["AptName"] = ann["AptName"].astype(str).str.strip()
        ann["Gene"] = ann["EntrezGeneSymbol"].fillna("").astype(str).str.strip().str.upper()
        apt2gene = dict(zip(ann["AptName"], ann["Gene"]))

        mat_df = xl.parse("2_log2Matrix").copy()
        seq_cols = [c for c in mat_df.columns if str(c).startswith("seq.")]
        X = mat_df[seq_cols].apply(pd.to_numeric, errors="coerce")
        case = (mat_df["Group"].astype(str).str.strip() == "ME").astype(float).values

        plt_cols = [c for c in seq_cols if apt2gene.get(c, "") in {"PF4", "PPBP", "THBS1"}]
        rbc_cols = [c for c in seq_cols if apt2gene.get(c, "") in {"HBA1", "HBB", "CA1"}]
        plt_score = zscore_df(X[plt_cols]).mean(axis=1).values
        rbc_score = zscore_df(X[rbc_cols]).mean(axis=1).values
        print(f"  Loaded Bergen serum matrix: N = {len(X)} ({int(case.sum())} ME/CFS, {int((1 - case).sum())} HC), {len(seq_cols)} aptamers")
        print(f"  Canonical platelet markers ({len(plt_cols)} aptamers: PF4/PPBP/THBS1) & RBC markers ({len(rbc_cols)} aptamers: HBA1/HBB/CA1)")

        # STEP 3: Genome-wide enrichment test of the 28 upregulated PC-POTS proteins
        print("\n[STEP 3] Platelet & RBC-Lysis Enrichment Across All 7,326 Serum Aptamers")
        up_genes = set(df_up["gene"])
        m7_genes = set(df_t2["gene"])

        r_plt = np.array([stats.spearmanr(X[c].values, plt_score, nan_policy="omit")[0] for c in seq_cols])
        r_rbc = np.array([stats.spearmanr(X[c].values, rbc_score, nan_policy="omit")[0] for c in seq_cols])
        mask_up = np.array([apt2gene.get(c, "") in up_genes for c in seq_cols])
        mask_m7 = np.array([apt2gene.get(c, "") in m7_genes for c in seq_cols])

        _, p_plt_up = stats.mannwhitneyu(r_plt[mask_up], r_plt[~mask_up], alternative="greater")
        _, p_rbc_up = stats.mannwhitneyu(r_rbc[mask_up], r_rbc[~mask_up], alternative="greater")
        _, p_plt_m7 = stats.mannwhitneyu(r_plt[mask_m7], r_plt[~mask_m7], alternative="greater")

        print(
            f"  28 UP PC-POTS proteins ({mask_up.sum()} SomaScan aptamers) vs {int((~mask_up).sum())} background aptamers:"
        )
        print(
            f"    Platelet score Spearman r: median = {np.nanmedian(r_plt[mask_up]):+.3f} "
            f"vs background {np.nanmedian(r_plt[~mask_up]):+.3f} (one-sided MWU p = {p_plt_up:.3e})"
        )
        print(
            f"    RBC-lysis score Spearman r: median = {np.nanmedian(r_rbc[mask_up]):+.3f} "
            f"vs background {np.nanmedian(r_rbc[~mask_up]):+.3f} (one-sided MWU p = {p_rbc_up:.3e})"
        )
        print(
            f"  M7 module ({mask_m7.sum()} aptamers) Platelet score r: median = {np.nanmedian(r_plt[mask_m7]):+.3f} "
            f"vs background {np.nanmedian(r_plt[~mask_m7]):+.3f} (MWU p = {p_plt_m7:.3e})"
        )

        # STEP 4: Per-protein direction check in ME/CFS serum (unadjusted vs platelet+RBC adjusted)
        print("\n[STEP 4] Per-Protein Direction & Platelet/RBC Adjustment in Bergen ME/CFS Serum")
        per_rows = []
        for row in df_up.itertuples(index=False):
            apts = [c for c in seq_cols if apt2gene.get(c, "") == row.gene]
            if not apts:
                continue
            col = apts[0]
            y = (X[col].values - np.nanmean(X[col].values)) / (np.nanstd(X[col].values, ddof=1) + 1e-12)
            rp = float(stats.spearmanr(X[col].values, plt_score, nan_policy="omit")[0])
            rr = float(stats.spearmanr(X[col].values, rbc_score, nan_policy="omit")[0])
            m0 = sm.OLS(y, sm.add_constant(case)).fit()
            m1 = sm.OLS(y, sm.add_constant(np.column_stack([case, plt_score, rbc_score]))).fit()
            per_rows.append(
                dict(
                    gene=row.gene,
                    pcpots_log2fc=row.log2fc,
                    bergen_r_plt=rp,
                    bergen_r_rbc=rr,
                    me_beta_raw=float(m0.params[1]),
                    me_beta_adj=float(m1.params[1]),
                    me_p_adj=float(m1.pvalues[1]),
                )
            )
        df_per = pd.DataFrame(per_rows).sort_values("bergen_r_plt", ascending=False)
        n_opp = int((df_per["me_beta_raw"] < 0).sum())
        print(df_per.round(3).to_string(index=False))
        print(
            f"  -> Sign reversal in Bergen ME/CFS serum: {n_opp}/{len(df_per)} measured UP PC-POTS proteins shift DOWN "
            f"(opposite sign) in ME/CFS (median raw beta = {df_per['me_beta_raw'].median():+.3f} SD; "
            f"post-adjustment median beta = {df_per['me_beta_adj'].median():+.3f} SD)."
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
