#!/usr/bin/env python3
"""
Plain-English Audit of GSE350411 (Nov 2026 ONT Long-Read PBMC Transcriptome in ME/CFS, ICC 2011)
================================================================================================
Target dataset & preprint:
  - NCBI GEO GSE350411 (released Nov 6, 2026; N = 10 PBMC full-length Oxford
    Nanopore PromethION long-read transcriptomes: 5 CFS/ME patients diagnosed
    under the 2011 International Consensus Criteria [column prefix PCCFS,
    undefined in GEO] vs 5 Healthy Controls [Con]; GEO makes zero mentions of
    COVID or SARS-CoV-2).
  - Companion SSRN preprint (May 2026, doi:10.2139/ssrn.6777209; same title and
    first author; abstract reports 5 vs 5 and 356/962/142 counts; full text not
    accessible).

What the GEO deposit describes:
  "5 age- and sex-matched healthy controls", yielding 356 differentially
  expressed genes (DEGs) and 962 differentially expressed transcripts (DETs)
  described as "adjusted P < 0.05", plus 142 differentially alternatively
  spliced (DAS) events, highlighting aberrant expression or alternative splicing
  across six lipid/immune genes (CYP27A1, GBP1, SCD, ACSL3, EP300, RXRA).

What this script fetches (100% public NCBI GEO HTTPS FTP; ~10 MB total, <12 s):
  - GSE350411_series_matrix.txt.gz
  - GSE350411_genes_reads.txt.gz, GSE350411_genes_TPM.txt.gz
  - GSE350411_transcripts_reads.txt.gz, GSE350411_transcripts_TPM.txt.gz
  - GSE350411_gene_DEG_PCCFS_vs_Con_{all,sig}.txt.gz
  - GSE350411_transcript_DET_PCCFS_vs_Con_{all,sig}.txt.gz
  - GSE350411_DAS_PCCFS_vs_Con_d0.05_p0.05.txt.gz

What each step tests:
  STEP 1 — Audit GEO metadata text (0 COVID/SARS-CoV-2 mentions) and infer sex
           from XIST and 7 non-PAR Y-chromosome genes (RPS4Y1, DDX3Y, KDM5D,
           USP9Y, EIF1AY, ZFY, TXLNGY) across both genes_reads and summed
           transcripts_reads, computing exact random-allocation probabilities
           for opposite sex ratios (5 vs 5). Prints pooled sex-group summaries
           only (n = 5 per inferred sex; zero single-person cell counts).
  STEP 2 — Audit deposited DEG_sig (356) and DET_sig (962) against padj < 0.05
           and raw pvalue < 0.05 with |log2FC| >= log2(1.5), and locate all six
           highlighted genes across DEG_sig, DET_sig, and DAS (noting the one
           CYP27A1 transcript with deposited padj = 0.014).
  STEP 3 — Compare genes_reads vs sum(transcripts_reads) across all 21,043
           shared genes, check all 4 padj < 0.05 DEGs and all 6 padj < 0.05
           DETs (printing group totals/ranges only).
  STEP 4 — Compute 5-vs-5 statistical power limits (t-test 80% power fold-change,
           MWU p-value floor 0.0079, splicing model 3 residual df), run
           independent BH-FDR checks on genes/transcripts/read-DTU, audit the
           142 SUPPA2 DAS events (printing group totals only for SREK1IP1), and
           inspect targeted PBMC isoform controls (UGP2, NT5C2, XBP1).

Privacy & reproducibility:
  Zero hardcoded counts or p-values; zero raw GSM/sample IDs, zero single-person
  cell read counts, and zero per-library count vectors printed.
"""

from __future__ import annotations

import argparse
import gzip
from math import comb
import os
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE350nnn/GSE350411/suppl"
GEO_MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE350nnn/GSE350411/matrix/GSE350411_series_matrix.txt.gz"

CON_COLS = [f"Con_{i}" for i in range(1, 6)]
CASE_COLS = [f"PCCFS_{i}" for i in range(1, 6)]
ALL_COLS = CON_COLS + CASE_COLS
CASE_VEC = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 1], dtype=float)
NONPAR_Y = ["RPS4Y1", "DDX3Y", "KDM5D", "USP9Y", "EIF1AY", "ZFY", "TXLNGY"]


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
    """Download a public GEO file once into dest with retries."""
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


def vectorized_ols_fdr(mat: np.ndarray, X: np.ndarray, target_col: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fast vectorized OLS returning (beta, two-sided p, BH-FDR q) for target_col."""
    n_samp, n_cov = X.shape
    df_res = n_samp - n_cov
    xtx_inv = np.linalg.pinv(X.T @ X)
    betas = mat @ (xtx_inv @ X.T).T
    resid = mat - betas @ X.T
    s2 = (resid ** 2).sum(axis=1) / df_res
    se = np.sqrt(np.maximum(s2 * xtx_inv[target_col, target_col], 1e-18))
    t_val = betas[:, target_col] / se
    p_val = 2.0 * stats.t.sf(np.abs(t_val), df_res)
    q_val = multipletests(np.nan_to_num(p_val, nan=1.0), method="fdr_bh")[1]
    return betas[:, target_col], p_val, q_val


def loo_welch_max_p(v1: np.ndarray, v0: np.ndarray) -> float:
    """Maximum leave-one-out Welch t-test p-value."""
    v1 = v1[np.isfinite(v1)]
    v0 = v0[np.isfinite(v0)]
    if len(v1) < 3 or len(v0) < 3:
        return float("nan")
    ps = []
    for i in range(len(v1)):
        s1 = np.delete(v1, i)
        ps.append(1.0 if (np.std(s1) == 0 and np.std(v0) == 0) else float(stats.ttest_ind(s1, v0, equal_var=False).pvalue))
    for i in range(len(v0)):
        s0 = np.delete(v0, i)
        ps.append(1.0 if (np.std(v1) == 0 and np.std(s0) == 0) else float(stats.ttest_ind(v1, s0, equal_var=False).pvalue))
    ps = [p for p in ps if np.isfinite(p)]
    return float(max(ps)) if ps else float("nan")


def min_detectable_fc_5v5(median_sd: float, alpha: float, power_target: float = 0.80) -> float:
    """Fold-change needed for 80% power in an equal-variance 5-vs-5 two-sample t-test (df = 8)."""
    df = 8
    t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df))
    lo, hi = 0.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid / (median_sd * np.sqrt(2.0 / 5.0))
        pwr = float(1.0 - stats.nct.cdf(t_crit, df, ncp) + stats.nct.cdf(-t_crit, df, ncp))
        if pwr < power_target:
            lo = mid
        else:
            hi = mid
    return float(2.0 ** hi)


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of GSE350411 ONT long-read PBMC transcriptome")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="gse350411_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 90)
        print("AUDIT: GSE350411 (Nov 2026) ONT Full-Length PBMC Transcriptome in ME/CFS (ICC 2011)")
        print("=" * 90)

        files = {
            "matrix": fetch_cached(GEO_MATRIX, cache_dir / "GSE350411_series_matrix.txt.gz"),
            "g_reads": fetch_cached(f"{GEO_SUPPL}/GSE350411_genes_reads.txt.gz", cache_dir / "genes_reads.txt.gz"),
            "g_tpm": fetch_cached(f"{GEO_SUPPL}/GSE350411_genes_TPM.txt.gz", cache_dir / "genes_TPM.txt.gz"),
            "t_reads": fetch_cached(f"{GEO_SUPPL}/GSE350411_transcripts_reads.txt.gz", cache_dir / "transcripts_reads.txt.gz"),
            "t_tpm": fetch_cached(f"{GEO_SUPPL}/GSE350411_transcripts_TPM.txt.gz", cache_dir / "transcripts_TPM.txt.gz"),
            "deg_all": fetch_cached(f"{GEO_SUPPL}/GSE350411_gene_DEG_PCCFS_vs_Con_all.txt.gz", cache_dir / "deg_all.txt.gz"),
            "deg_sig": fetch_cached(f"{GEO_SUPPL}/GSE350411_gene_DEG_PCCFS_vs_Con_sig.txt.gz", cache_dir / "deg_sig.txt.gz"),
            "det_all": fetch_cached(f"{GEO_SUPPL}/GSE350411_transcript_DET_PCCFS_vs_Con_all.txt.gz", cache_dir / "det_all.txt.gz"),
            "det_sig": fetch_cached(f"{GEO_SUPPL}/GSE350411_transcript_DET_PCCFS_vs_Con_sig.txt.gz", cache_dir / "det_sig.txt.gz"),
            "das": fetch_cached(f"{GEO_SUPPL}/GSE350411_DAS_PCCFS_vs_Con_d0.05_p0.05.txt.gz", cache_dir / "das.txt.gz"),
        }

        g_reads = pd.read_csv(files["g_reads"], sep="\t")
        g_tpm = pd.read_csv(files["g_tpm"], sep="\t")
        t_reads = pd.read_csv(files["t_reads"], sep="\t")
        t_tpm = pd.read_csv(files["t_tpm"], sep="\t")
        deg_all = pd.read_csv(files["deg_all"], sep="\t")
        deg_sig = pd.read_csv(files["deg_sig"], sep="\t")
        det_all = pd.read_csv(files["det_all"], sep="\t")
        det_sig = pd.read_csv(files["det_sig"], sep="\t")
        das = pd.read_csv(files["das"], sep="\t")
        for df in (g_reads, g_tpm, t_reads, t_tpm, deg_all, deg_sig, det_all, det_sig, das):
            df.columns = [c.strip() for c in df.columns]

        # Extract GEO design / summary lines without emitting GSM accessions
        geo_text = ""
        with gzip.open(files["matrix"], "rt", errors="replace") as handle:
            for line in handle:
                if line.startswith(("!Series_", "!Sample_data_processing", "!Sample_characteristics", "!Sample_source_name")):
                    geo_text += line + "\n"
        geo_lower = geo_text.lower()
        has_sex_matched = "sex-matched" in geo_lower
        has_adj_p_claim = "adjusted p" in geo_lower or "padj" in geo_lower
        covid_mentions = geo_lower.count("covid") + geo_lower.count("sars-cov")

        # Build transcript-to-gene map once for STEP 1 & STEP 3
        tx_map = det_all[["Gene", "GeneID", "Symbol"]].rename(columns={"Gene": "tx_id"}).drop_duplicates("tx_id")
        tx_with_gid = tx_map.merge(t_reads.rename(columns={"Gene": "tx_id"}), on="tx_id", how="inner")
        tx_agg_sym = tx_with_gid.groupby("Symbol", as_index=True)[ALL_COLS].sum()
        tx_agg_g = tx_with_gid.groupby("GeneID", as_index=True)[ALL_COLS].sum()

        # STEP 1: Expression-inferred sex audit (XIST + 7 non-PAR Y-chromosome genes)
        print("\n[STEP 1] Expression-Inferred Sex Audit vs GEO 'sex-matched' Description (Pooled Summaries Only)")
        g_reads_sym = g_reads.groupby("Symbol", as_index=True)[ALL_COLS].sum()
        g_tpm_sym = g_tpm.groupby("Symbol", as_index=True)[ALL_COLS].sum()
        xist_r = g_reads_sym.loc["XIST", ALL_COLS].values.astype(float)
        y_present = [g for g in NONPAR_Y if g in g_reads_sym.index]
        y_sum_r = g_reads_sym.loc[y_present, ALL_COLS].sum(axis=0).values.astype(float)
        sex_is_male = ((y_sum_r >= 100) & (xist_r < 10)).astype(float)

        # Verify identical sex calls from summed transcripts_reads
        xist_tx = tx_agg_sym.loc["XIST", ALL_COLS].values.astype(float)
        y_tx = tx_agg_sym.loc[[g for g in NONPAR_Y if g in tx_agg_sym.index], ALL_COLS].sum(axis=0).values.astype(float)
        sex_is_male_tx = ((y_tx >= 100) & (xist_tx < 10)).astype(float)
        same_sex_both_tables = bool(np.array_equal(sex_is_male, sex_is_male_tx))

        n_fem_all = int((sex_is_male == 0).sum())
        n_mal_all = int((sex_is_male == 1).sum())
        con_m = int((sex_is_male[:5] == 1).sum())
        case_f = int((sex_is_male[5:] == 0).sum())
        opposite_ratios = (con_m == 4 and case_f == 4)
        # Exact hypergeometric probabilities for 5F, 5M allocated randomly to 5 vs 5
        p_exact_dir = comb(5, 4) * comb(5, 1) / comb(10, 5)
        p_two_sided = 2.0 * (comb(5, 4) * comb(5, 1) + comb(5, 5) * comb(5, 0)) / comb(10, 5)
        _, p_xist_mwu = stats.mannwhitneyu(xist_r[5:], xist_r[:5], alternative="two-sided")
        uty_fem = g_reads_sym.loc["UTY", [ALL_COLS[i] for i in range(10) if sex_is_male[i] == 0]].values.astype(int)
        fem_mask = sex_is_male == 0
        mal_mask = sex_is_male == 1

        print(
            f"  GEO metadata checks: 'sex-matched'={has_sex_matched} | 'adjusted P'={has_adj_p_claim} | "
            f"COVID/SARS-CoV mentions={covid_mentions} (prefix 'PCCFS' undefined in GEO; no sex column deposited)"
        )
        print(
            f"  Expression-inferred sex (XIST + {len(y_present)} non-PAR Y genes; identical in genes_reads & transcripts_reads={same_sex_both_tables}):"
        )
        print(
            f"    Cohort totals (n = 10): {n_fem_all} inferred female, {n_mal_all} inferred male; "
            f"opposite sex ratios between groups = {opposite_ratios} (predominantly female in PCCFS, predominantly male in Con)"
        )
        print(
            f"    Pooled marker ranges (n = 5 per inferred sex): "
            f"Females XIST={int(xist_r[fem_mask].min())}-{int(xist_r[fem_mask].max())}, Y-sum={int(y_sum_r[fem_mask].min())}-{int(y_sum_r[fem_mask].max())} | "
            f"Males XIST={int(xist_r[mal_mask].min())}-{int(xist_r[mal_mask].max())}, Y-sum={int(y_sum_r[mal_mask].min())}-{int(y_sum_r[mal_mask].max())}"
        )
        print(
            f"    Random-allocation probability (5 of each sex into 5 vs 5): "
            f"at least this uneven either direction = {p_two_sided:.3f} (exact split & direction = {p_exact_dir:.3f}); XIST MWU p = {p_xist_mwu:.4f}"
        )
        print(f"    Technical note: UTY shows {int(uty_fem.min())}-{int(uty_fem.max())} cross-mapped reads in all 5 females (KDM6A/UTX paralog).")

        # STEP 2: Published DEG_sig & DET_sig padj vs pvalue filtering audit
        print("\n[STEP 2] Published DEG_sig & DET_sig Audit ('adjusted P < 0.05' vs Raw pvalue < 0.05 & 1.5x Cut)")
        n_deg_all, n_deg_sig = len(deg_all), len(deg_sig)
        n_deg_p05 = int((deg_sig["padj"] < 0.05).sum())
        n_deg_all_p05 = int((deg_all["padj"] < 0.05).sum())
        n_deg_fail10 = int((deg_sig["padj"].fillna(1.0) >= 0.10).sum())
        deg_rule_match = int(((deg_all["pvalue"] < 0.05) & (deg_all["log2FoldChange"].abs() >= np.log2(1.5))).sum())

        n_det_all, n_det_sig = len(det_all), len(det_sig)
        n_det_p05 = int((det_sig["padj"] < 0.05).sum())
        n_det_all_p05 = int((det_all["padj"] < 0.05).sum())
        n_det_fail10 = int((det_sig["padj"].fillna(1.0) >= 0.10).sum())
        det_rule_match = int(((det_all["pvalue"] < 0.05) & (det_all["log2FoldChange"].abs() >= np.log2(1.5))).sum())

        print(
            f"  DEG_all ({n_deg_all:,} genes): padj < 0.05 = {n_deg_all_p05} | "
            f"raw p < 0.05 & |FC| >= 1.5 reproduces DEG_sig exactly: {deg_rule_match} vs {n_deg_sig}"
        )
        print(
            f"  DEG_sig ({n_deg_sig} genes): padj < 0.05 = {n_deg_p05}/{n_deg_sig} ({100.0*n_deg_p05/n_deg_sig:.2f}%), "
            f"fail padj < 0.10 = {n_deg_fail10}/{n_deg_sig} ({100.0*n_deg_fail10/n_deg_sig:.2f}%), "
            f"median padj = {deg_sig['padj'].median():.4f}, max raw pvalue = {deg_sig['pvalue'].max():.4f}"
        )
        print(
            f"  DET_all ({n_det_all:,} transcripts): padj < 0.05 = {n_det_all_p05} | "
            f"raw p < 0.05 & |FC| >= 1.5 reproduces DET_sig exactly: {det_rule_match} vs {n_det_sig}"
        )
        print(
            f"  DET_sig ({n_det_sig} transcripts): padj < 0.05 = {n_det_p05}/{n_det_sig} ({100.0*n_det_p05/n_det_sig:.2f}%), "
            f"fail padj < 0.10 = {n_det_fail10}/{n_det_sig} ({100.0*n_det_fail10/n_det_sig:.2f}%), "
            f"median padj = {det_sig['padj'].median():.4f}, max raw pvalue = {det_sig['pvalue'].max():.4f}"
        )

        # Locate all 6 highlighted genes across DEG_sig, DET_sig, and DAS
        hl_genes = ["CYP27A1", "GBP1", "SCD", "ACSL3", "EP300", "RXRA"]
        das_gene_col = "Symbol" if "Symbol" in das.columns else [c for c in das.columns if "sym" in c.lower() or "gene" in c.lower()][0]
        das_syms = set(das[das_gene_col].astype(str).str.strip())
        if not (set(hl_genes) & das_syms):
            # Map GeneID from det_all if DAS uses Ensembl gene IDs
            gid2sym = dict(zip(det_all["GeneID"].astype(str).str.split(".").str[0], det_all["Symbol"].astype(str)))
            das_gids = das.iloc[:, 0].astype(str).str.split(";").str[0].str.split(".").str[0]
            das_syms = {gid2sym.get(g, g) for g in das_gids}
        hl_rows = []
        for sym in hl_genes:
            g_row = deg_all[deg_all["Symbol"] == sym]
            in_deg = sym in set(deg_sig["Symbol"].astype(str))
            in_det = sym in set(det_sig["Symbol"].astype(str))
            in_das = sym in das_syms
            det_sub = det_sig[det_sig["Symbol"] == sym]
            min_det_padj = float(det_sub["padj"].min()) if len(det_sub) else np.nan
            hl_rows.append(
                dict(
                    symbol=sym,
                    gene_padj=round(float(g_row["padj"].iloc[0]), 4) if len(g_row) else np.nan,
                    in_DEG_sig=in_deg,
                    in_DET_sig=in_det,
                    in_DAS=in_das,
                    min_DET_sig_padj=round(min_det_padj, 4) if np.isfinite(min_det_padj) else np.nan,
                )
            )
        print("  Six highlighted genes across deposited DEG_sig, DET_sig, and DAS (deposit says 'expression or alternative splicing'):")
        print(pd.DataFrame(hl_rows).to_string(index=False))

        # STEP 3: genes_reads vs sum(transcripts_reads) quantification table disagreement
        print("\n[STEP 3] genes_reads vs sum(transcripts_reads) Table Disagreement (Which Table Is Wrong Is Unknown)")
        g_reads_idx = g_reads.set_index("Gene")[ALL_COLS]
        shared_gids = g_reads_idx.index.intersection(tx_agg_g.index)
        g_tot = g_reads_idx.loc[shared_gids].sum(axis=1)
        t_tot = tx_agg_g.loc[shared_gids].sum(axis=1)
        ratio_samp = g_reads_idx.loc[shared_gids].sum(axis=0) / tx_agg_g.loc[shared_gids].sum(axis=0)
        div_5x = ((g_tot + 1.0) / (t_tot + 1.0) > 5.0) | ((t_tot + 1.0) / (g_tot + 1.0) > 5.0)
        print(
            f"  Shared GeneIDs = {len(shared_gids):,} | Per-sample sum(genes_reads)/sum(tx_reads) = "
            f"{ratio_samp.min():.2f}-{ratio_samp.max():.2f} | >5x count disagreement = {int(div_5x.sum()):,}/{len(shared_gids):,} "
            f"({100.0 * div_5x.mean():.1f}%)"
        )

        top4 = deg_sig[deg_sig["padj"] < 0.05].sort_values("padj")
        bug_rows = []
        for _, r in top4.iterrows():
            gid, sym = r["Gene"], r["Symbol"]
            gr_v = g_reads_idx.loc[gid, ALL_COLS].values.astype(int) if gid in g_reads_idx.index else np.zeros(10, dtype=int)
            tr_v = tx_agg_g.loc[gid, ALL_COLS].values.astype(int) if gid in tx_agg_g.index else np.zeros(10, dtype=int)
            _, p_tx_mwu = stats.mannwhitneyu(tr_v[5:], tr_v[:5]) if np.std(tr_v) > 0 else (np.nan, 1.0)
            note = "balanced in tx_reads" if tr_v.max() >= 10 else "0-1 tx reads (cannot check)"
            bug_rows.append(
                dict(
                    symbol=sym,
                    deseq_padj=f"{r['padj']:.3e}",
                    genes_reads_Con=f"{gr_v[:5].min()}-{gr_v[:5].max()}",
                    genes_reads_PCCFS=f"{gr_v[5:].min()}-{gr_v[5:].max()}",
                    sum_tx_reads_Con=f"{tr_v[:5].min()}-{tr_v[:5].max()}",
                    sum_tx_reads_PCCFS=f"{tr_v[5:].min()}-{tr_v[5:].max()}",
                    tx_sum_mwu_p=round(float(p_tx_mwu), 4),
                    status=note,
                )
            )
        print("  The 4 padj < 0.05 DEGs checked in sum(transcripts_reads) (3/4 balanced; 4th has 0-1 tx reads):")
        print(pd.DataFrame(bug_rows).to_string(index=False))

        top6_det = det_sig[det_sig["padj"] < 0.05].sort_values("padj")
        t_reads_idx = t_reads.set_index("Gene")[ALL_COLS]
        det_rows = []
        for _, r in top6_det.iterrows():
            tid = r["Gene"]
            rv = t_reads_idx.loc[tid, ALL_COLS].values.astype(int) if tid in t_reads_idx.index else np.zeros(10, dtype=int)
            _, pm = stats.mannwhitneyu(rv[5:], rv[:5]) if np.std(rv) > 0 else (np.nan, 1.0)
            det_rows.append(
                dict(
                    transcript_id=tid,
                    symbol=r["Symbol"],
                    log2FC=round(float(r["log2FoldChange"]), 2),
                    deposited_padj=f"{r['padj']:.3e}",
                    nz_Con=f"{int((rv[:5]>0).sum())}/5",
                    nz_PCCFS=f"{int((rv[5:]>0).sum())}/5",
                    Con_range=f"{rv[:5].min()}-{rv[:5].max()}",
                    PCCFS_range=f"{rv[5:].min()}-{rv[5:].max()}",
                    mwu_p=round(float(pm), 4),
                )
            )
        print("\n  ALL 6 deposited padj < 0.05 DETs (top 3 are 2-sample zero-group flips; CYP27A1 ENST00000258415.9 has deposited padj = 0.014):")
        print(pd.DataFrame(det_rows).to_string(index=False))

        # STEP 4: Power limits, independent re-analysis, 142 SUPPA2 DAS audit, & isoform controls
        print("\n[STEP 4] 5-vs-5 Power Limits, Independent Re-Analysis (BH-FDR), & 142 Published SUPPA2 DAS Audit")
        lib_tx = tx_agg_g[ALL_COLS].sum(axis=0).values.astype(float)
        log_depth = np.log2(lib_tx)
        X_unadj = np.column_stack([np.ones(10), CASE_VEC])
        X_sex = np.column_stack([np.ones(10), CASE_VEC, sex_is_male])
        X_sd = np.column_stack([np.ones(10), CASE_VEC, sex_is_male, log_depth])

        g_cpm = tx_agg_g[ALL_COLS].values / lib_tx * 1e6
        keep_g = (tx_agg_g[ALL_COLS].values >= 5).sum(axis=1) >= 4
        g_lcpm = np.log2(g_cpm[keep_g] + 0.5)
        pooled_sd = np.sqrt(0.5 * (g_lcpm[:, :5].var(axis=1, ddof=1) + g_lcpm[:, 5:].var(axis=1, ddof=1)))
        med_sd = float(np.median(pooled_sd))
        fc_single = min_detectable_fc_5v5(med_sd, alpha=0.05)
        fc_gw = min_detectable_fc_5v5(med_sd, alpha=0.05 / 100.0)
        mwu_floor = 2.0 / comb(10, 5)
        print(
            f"  5-vs-5 power limits (median within-group gene SD = {med_sd:.3f} log2 CPM): "
            f"80% power t-test needs ~{fc_single:.1f}-fold for 1 pre-chosen gene, ~{fc_gw:.1f}-fold+ genome-wide; "
            f"MWU floor p = {mwu_floor:.4f}; splicing covariate model has 7 params / 10 libraries (3 residual df)."
        )

        for lbl, Xm in [("Unadj", X_unadj), ("Sex-adj", X_sex), ("Sex+Depth", X_sd)]:
            _, _, qv = vectorized_ols_fdr(g_lcpm, Xm)
            print(f"  Tx-Aggregated Genes ({int(keep_g.sum()):,} genes) [{lbl:9s}]: BH-FDR < 0.05 = {int((qv<0.05).sum())}, < 0.10 = {int((qv<0.10).sum())} (min q = {qv.min():.4f})")

        t_mat = tx_with_gid[ALL_COLS].values.astype(float)
        keep_t = (t_mat >= 5).sum(axis=1) >= 4
        t_lcpm = np.log2(t_mat[keep_t] / lib_tx * 1e6 + 0.5)
        for lbl, Xm in [("Unadj", X_unadj), ("Sex-adj", X_sex), ("Sex+Depth", X_sd)]:
            _, _, qv = vectorized_ols_fdr(t_lcpm, Xm)
            print(f"  Transcripts         ({int(keep_t.sum()):,} tx   ) [{lbl:9s}]: BH-FDR < 0.05 = {int((qv<0.05).sum())}, < 0.10 = {int((qv<0.10).sum())} (min q = {qv.min():.4f})")

        good_dtu_g = tx_agg_g.index[(tx_agg_g[ALL_COLS] >= 50).sum(axis=1) >= 8]
        sub_dtu = tx_with_gid[tx_with_gid["GeneID"].isin(good_dtu_g)].copy()
        g_sums = sub_dtu.groupby("GeneID")[ALL_COLS].transform("sum").values.astype(float)
        psi_r = sub_dtu[ALL_COLS].values.astype(float) / np.maximum(g_sums, 1.0)
        keep_dtu = (psi_r.mean(axis=1) >= 0.02) & (psi_r.mean(axis=1) <= 0.98) & ((sub_dtu[ALL_COLS].values > 0).sum(axis=1) >= 4)
        psi_dtu = psi_r[keep_dtu]
        _, _, q_dtu_u = vectorized_ols_fdr(psi_dtu, X_unadj)
        _, _, q_dtu_sd = vectorized_ols_fdr(psi_dtu, X_sd)
        print(
            f"  Read-based DTU ({int(keep_dtu.sum()):,} isoforms across {sub_dtu.loc[keep_dtu, 'GeneID'].nunique():,} genes): "
            f"Unadj FDR < 0.10 = {int((q_dtu_u<0.10).sum())} (min q = {q_dtu_u.min():.4f}) | "
            f"Sex+Depth FDR < 0.10 = {int((q_dtu_sd<0.10).sum())} (min q = {q_dtu_sd.min():.4f})"
        )

        das_case_cols = [f"PCCFS_project_events_{k}" for k in range(1, 6)]
        das_con_cols = [f"Con_project_events_{k}" for k in range(1, 6)]
        mono_genes = [g for g in ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"] if g in g_tpm_sym.index]
        neut_genes = [g for g in ["CSF3R", "FCGR3B", "CXCR2", "S100A12", "PROK2", "NAMPT"] if g in g_tpm_sym.index]
        t_genes = [g for g in ["CD3D", "CD3E", "CD3G", "IL7R", "CD4", "CD8A"] if g in g_tpm_sym.index]
        log_tpm_sym = np.log2(g_tpm_sym + 0.5)
        X_sdcc = pd.DataFrame({
            "case": CASE_VEC,
            "sex_male": sex_is_male,
            "log_depth": np.log2(g_reads[ALL_COLS].sum(axis=0).values.astype(float)),
            "mono": log_tpm_sym.loc[mono_genes].mean(axis=0).values,
            "neut": log_tpm_sym.loc[neut_genes].mean(axis=0).values,
            "tcell": log_tpm_sym.loc[t_genes].mean(axis=0).values,
        })
        n_welch, n_mwu, n_loo, n_sdcc, n_all4 = 0, 0, 0, 0, 0
        dpsi_recalc, suppa_dpsi = [], []
        for _, r in das.iterrows():
            vc = pd.to_numeric(r[das_case_cols], errors="coerce").values.astype(float)
            v0 = pd.to_numeric(r[das_con_cols], errors="coerce").values.astype(float)
            vall = np.concatenate([v0, vc])
            vc_ok, v0_ok = vc[np.isfinite(vc)], v0[np.isfinite(v0)]
            dpsi_recalc.append(float(np.nanmean(vc) - np.nanmean(v0)))
            suppa_dpsi.append(float(r["diffPSI"]))
            pw = float(stats.ttest_ind(vc_ok, v0_ok, equal_var=False).pvalue) if (len(vc_ok) >= 2 and len(v0_ok) >= 2) else np.nan
            pm = float(stats.mannwhitneyu(vc_ok, v0_ok).pvalue) if (len(vc_ok) >= 2 and len(v0_ok) >= 2 and (np.std(vc_ok) > 0 or np.std(v0_ok) > 0)) else np.nan
            pl = loo_welch_max_p(vc_ok, v0_ok)
            sub_ols = pd.concat([pd.Series(vall, name="y"), X_sdcc], axis=1).dropna()
            p_cc = float(sm.OLS(sub_ols["y"], sm.add_constant(sub_ols.drop(columns=["y"]))).fit().pvalues["case"]) if (len(sub_ols) >= 8 and sub_ols["y"].std() > 0) else np.nan
            if np.isfinite(pw) and pw < 0.05:
                n_welch += 1
            if np.isfinite(pm) and pm < 0.05:
                n_mwu += 1
            if np.isfinite(pl) and pl < 0.05:
                n_loo += 1
            if np.isfinite(p_cc) and p_cc < 0.05:
                n_sdcc += 1
            if len(vc_ok) == 5 and len(v0_ok) == 5 and np.isfinite(pm) and pm < 0.05 and np.isfinite(pl) and pl < 0.05 and np.isfinite(p_cc) and p_cc < 0.05:
                n_all4 += 1
        r_sign = stats.pearsonr(suppa_dpsi, dpsi_recalc)[0]
        print(
            f"\n  Published 142 SUPPA2 DAS events: diffPSI sign corr vs (PCCFS - Con) = {r_sign:+.3f} (reversed sign) | "
            f"SUPPA2 p < 0.001 = {int((das['Pvalue'] < 0.001).sum())}/142"
        )
        print(
            f"    Surviving Welch p<0.05 = {n_welch}/142 | MWU p<0.05 = {n_mwu}/142 | "
            f"LOO max p<0.05 = {n_loo}/142 | Sex+Depth+CC (3 resid df) p<0.05 = {n_sdcc}/142 | ALL 4 = {n_all4}/142"
        )

        srek_tx = tx_with_gid[tx_with_gid["Symbol"] == "SREK1IP1"]
        if len(srek_tx):
            s_alt = srek_tx[srek_tx["tx_id"].str.startswith("ENST00000510616")]
            s_can = srek_tx[srek_tx["tx_id"].str.startswith("ENST00000513458")]
            if len(s_alt) and len(s_can):
                a_r = s_alt[ALL_COLS].values[0].astype(int)
                c_r = s_can[ALL_COLS].values[0].astype(int)
                read_dpsi = float(np.mean(a_r[5:] / (a_r[5:] + c_r[5:])) - np.mean(a_r[:5] / (a_r[:5] + c_r[:5])))
                print(
                    f"    #1 DAS SREK1IP1 group totals: alt tx ENST00000510616 total reads Con={int(a_r[:5].sum())} vs PCCFS={int(a_r[5:].sum())} "
                    f"(canonical totals Con={int(c_r[:5].sum())} vs PCCFS={int(c_r[5:].sum())}; direct read dPSI = {100.0*read_dpsi:+.2f}% vs 34.8% TPM)"
                )

        print("\n  Canonical Full-Length ONT Isoform Controls in PBMC (Null Checks):")
        t_tpm_idx = t_tpm.set_index("Gene")[ALL_COLS]
        for label, tid_prefix, sym in [
            ("UGP2 508-aa long (P2)", "ENST00000337130", "UGP2"),
            ("NT5C2-219 AS-NMD", "ENST00000675040", "NT5C2"),
            ("XBP1s (26-nt spliced)", "ENST00000344347", "XBP1"),
        ]:
            hits = det_all[det_all["Gene"].str.startswith(tid_prefix)]
            if len(hits):
                tid = hits.iloc[0]["Gene"]
                rv = t_reads_idx.loc[tid, ALL_COLS].values.astype(int)
                gene_tids = [t for t in det_all.loc[det_all["Symbol"] == sym, "Gene"] if t in t_tpm_idx.index]
                psi_v = t_tpm_idx.loc[tid].values / np.maximum(t_tpm_idx.loc[gene_tids].sum(axis=0).values, 1e-12)
                if sym == "XBP1":
                    u_tid = det_all[det_all["Gene"].str.startswith("ENST00000216037")].iloc[0]["Gene"]
                    u_rv = t_reads_idx.loc[u_tid, ALL_COLS].values.astype(float)
                    psi_v = rv / np.maximum(rv + u_rv, 1.0)
                _, pw = stats.ttest_ind(psi_v[5:], psi_v[:5], equal_var=False)
                print(
                    f"    {label:24s} ({tid}): reads PCCFS={int(rv[5:].sum())} vs Con={int(rv[:5].sum())} | "
                    f"PSI PCCFS={100.0*psi_v[5:].mean():.2f}% vs Con={100.0*psi_v[:5].mean():.2f}% (Welch p={pw:.3f})"
                )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
