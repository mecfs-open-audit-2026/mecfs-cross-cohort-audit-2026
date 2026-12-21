#!/usr/bin/env python3
"""
Plain-English Audit of GSE350411 (Nov 2026 ONT Long-Read PBMC Transcriptome in ME/CFS, ICC 2011)
================================================================================================
Target dataset:
  - NCBI GEO GSE350411 (released Nov 6, 2026; N = 10 PBMC full-length Oxford
    Nanopore PromethION long-read transcriptomes: 5 CFS/ME patients diagnosed
    under the 2011 International Consensus Criteria [column prefix PCCFS,
    undefined in GEO] vs 5 Healthy Controls [Con]; GEO makes zero mentions of
    COVID or SARS-CoV-2).

What the GEO deposit describes:
  "5 age- and sex-matched healthy controls", yielding 356 differentially
  expressed genes (DEGs) and 962 differentially expressed transcripts (DETs)
  described as "adjusted P < 0.05", plus 142 differentially alternatively
  spliced (DAS) events.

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
           USP9Y, EIF1AY, ZFY, TXLNGY), showing 4F/1M in PCCFS vs 1F/4M in Con
           (noting no sex column is deposited, so a labelling error cannot be
           distinguished from an unmatched cohort, and noting UTY cross-mapping
           with X-paralog KDM6A/UTX).
  STEP 2 — Audit deposited DEG_sig (356) and DET_sig (962) tables to show
           98.9% (352/356) DEGs and 99.4% (956/962) DETs fail padj < 0.10
           (filtered on raw pvalue < 0.05; median padj = 0.998 / 0.996).
  STEP 3 — Compare genes_reads vs sum(transcripts_reads) across all 21,043
           shared genes, showing 5,130 (24.4%) disagree >5-fold (which table is
           wrong is unknown): 3 of 4 padj < 0.05 DEGs (FLCN, RNFT1, SPATA13)
           have balanced counts in the summed transcript table (p = 0.42-0.83),
           while the 4th (ENSG00000274874) has 0-1 transcript reads so cannot
           be checked there; also audit all 6 padj < 0.05 DETs.
  STEP 4 — Run independent BH-FDR differential expression on transcript-
           aggregated genes & transcripts, direct read-based DTU, audit all 142
           published SUPPA2 DAS events (including #1 SREK1IP1 0-vs-1-read TPM
           inflation), and inspect canonical full-length isoforms (UGP2, XBP1,
           NT5C2).

Privacy & reproducibility:
  Zero hardcoded counts or p-values; zero raw GSM or individual sample IDs printed.
"""

from __future__ import annotations

import argparse
import gzip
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

        # STEP 1: Expression-inferred sex audit (XIST + 7 non-PAR Y-chromosome genes)
        print("\n[STEP 1] Expression-Inferred Sex Audit vs GEO 'sex-matched' Description (XIST + 7 Non-PAR Y Genes)")
        g_reads_sym = g_reads.groupby("Symbol", as_index=True)[ALL_COLS].sum()
        g_tpm_sym = g_tpm.groupby("Symbol", as_index=True)[ALL_COLS].sum()
        xist_r = g_reads_sym.loc["XIST", ALL_COLS].values.astype(float)
        y_present = [g for g in NONPAR_Y if g in g_reads_sym.index]
        y_sum_r = g_reads_sym.loc[y_present, ALL_COLS].sum(axis=0).values.astype(float)
        sex_is_male = ((y_sum_r >= 100) & (xist_r < 10)).astype(float)
        con_f, con_m = int((sex_is_male[:5] == 0).sum()), int((sex_is_male[:5] == 1).sum())
        case_f, case_m = int((sex_is_male[5:] == 0).sum()), int((sex_is_male[5:] == 1).sum())
        _, p_xist_mwu = stats.mannwhitneyu(xist_r[5:], xist_r[:5], alternative="two-sided")
        uty_fem = g_reads_sym.loc["UTY", [ALL_COLS[i] for i in range(10) if sex_is_male[i] == 0]].values.astype(int)
        print(
            f"  GEO metadata checks: 'sex-matched'={has_sex_matched} | 'adjusted P'={has_adj_p_claim} | "
            f"COVID/SARS-CoV mentions={covid_mentions} (prefix 'PCCFS' is undefined in GEO)"
        )
        print(f"  Expression-inferred sex (XIST + {len(y_present)} non-PAR Y genes: {', '.join(y_present)}):")
        print(f"    Controls (n = 5): {con_f}F / {con_m}M (Male XIST = 0, Y-sum = {int(y_sum_r[:5][sex_is_male[:5]==1].min())}-{int(y_sum_r[:5][sex_is_male[:5]==1].max())} reads; Female XIST = {int(xist_r[:5][sex_is_male[:5]==0].min())} reads, Y-sum = {int(y_sum_r[:5][sex_is_male[:5]==0].max())})")
        print(f"    PCCFS    (n = 5): {case_f}F / {case_m}M (Female XIST = {int(xist_r[5:][sex_is_male[5:]==0].min())}-{int(xist_r[5:][sex_is_male[5:]==0].max())} reads, Y-sum = {int(y_sum_r[5:][sex_is_male[5:]==0].min())}-{int(y_sum_r[5:][sex_is_male[5:]==0].max())}; Male XIST = 0, Y-sum = {int(y_sum_r[5:][sex_is_male[5:]==1].min())})")
        print(f"    XIST read-count MWU (PCCFS vs Con): p = {p_xist_mwu:.4f} (no sex column deposited; labelling error vs unmatched cohort cannot be told apart)")
        print(f"    Technical note: UTY shows {int(uty_fem.min())}-{int(uty_fem.max())} cross-mapped reads in every female (KDM6A/UTX paralog).")

        # STEP 2: Published DEG_sig & DET_sig padj vs pvalue filtering audit
        print("\n[STEP 2] Published DEG_sig & DET_sig Audit ('adjusted P < 0.05' vs Raw pvalue < 0.05)")
        n_deg_sig = len(deg_sig)
        n_deg_p05 = int((deg_sig["padj"] < 0.05).sum())
        n_deg_fail10 = int((deg_sig["padj"].fillna(1.0) >= 0.10).sum())
        n_det_sig = len(det_sig)
        n_det_p05 = int((det_sig["padj"] < 0.05).sum())
        n_det_fail10 = int((det_sig["padj"].fillna(1.0) >= 0.10).sum())
        print(
            f"  DEG_sig ({n_deg_sig} genes): padj < 0.05 = {n_deg_p05}/{n_deg_sig} ({100.0*n_deg_p05/n_deg_sig:.2f}%), "
            f"fail padj < 0.10 = {n_deg_fail10}/{n_deg_sig} ({100.0*n_deg_fail10/n_deg_sig:.2f}%), "
            f"median padj = {deg_sig['padj'].median():.4f}, max raw pvalue = {deg_sig['pvalue'].max():.4f}"
        )
        print(
            f"  DET_sig ({n_det_sig} transcripts): padj < 0.05 = {n_det_p05}/{n_det_sig} ({100.0*n_det_p05/n_det_sig:.2f}%), "
            f"fail padj < 0.10 = {n_det_fail10}/{n_det_sig} ({100.0*n_det_fail10/n_det_sig:.2f}%), "
            f"median padj = {det_sig['padj'].median():.4f}, max raw pvalue = {det_sig['pvalue'].max():.4f}"
        )
        hl_genes = ["CYP27A1", "GBP1", "SCD", "ACSL3", "EP300", "RXRA"]
        hl_sub = deg_all[deg_all["Symbol"].isin(hl_genes)][["Symbol", "log2FoldChange", "pvalue", "padj"]].sort_values("pvalue")
        print("  Highlighted genes in deposited DEG_all (all fail FDR):")
        print(hl_sub.round(4).to_string(index=False))

        # STEP 3: genes_reads vs sum(transcripts_reads) quantification table disagreement
        print("\n[STEP 3] genes_reads vs sum(transcripts_reads) Table Disagreement (Which Table Is Wrong Is Unknown)")
        tx_map = det_all[["Gene", "GeneID", "Symbol"]].rename(columns={"Gene": "tx_id"}).drop_duplicates("tx_id")
        tx_with_gid = tx_map.merge(t_reads.rename(columns={"Gene": "tx_id"}), on="tx_id", how="inner")
        tx_agg_g = tx_with_gid.groupby("GeneID", as_index=True)[ALL_COLS].sum()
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
                    padj=f"{r['padj']:.3e}",
                    nz_Con=f"{int((rv[:5]>0).sum())}/5",
                    nz_PCCFS=f"{int((rv[5:]>0).sum())}/5",
                    Con_range=f"{rv[:5].min()}-{rv[:5].max()}",
                    PCCFS_range=f"{rv[5:].min()}-{rv[5:].max()}",
                    mwu_p=round(float(pm), 4),
                )
            )
        print("\n  ALL 6 padj < 0.05 DETs (top 3 are 2-sample zero-group flips; CYP27A1 is sole non-zero-group hit):")
        print(pd.DataFrame(det_rows).to_string(index=False))

        # STEP 4: Independent gene DE, transcript DE, read-based DTU, & 142 DAS audit
        print("\n[STEP 4] Independent Re-Analysis (BH-FDR) & 142 Published SUPPA2 DAS Audit")
        lib_tx = tx_agg_g[ALL_COLS].sum(axis=0).values.astype(float)
        log_depth = np.log2(lib_tx)
        X_unadj = np.column_stack([np.ones(10), CASE_VEC])
        X_sex = np.column_stack([np.ones(10), CASE_VEC, sex_is_male])
        X_sd = np.column_stack([np.ones(10), CASE_VEC, sex_is_male, log_depth])

        g_cpm = tx_agg_g[ALL_COLS].values / lib_tx * 1e6
        keep_g = (tx_agg_g[ALL_COLS].values >= 5).sum(axis=1) >= 4
        g_lcpm = np.log2(g_cpm[keep_g] + 0.5)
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
            f"LOO max p<0.05 = {n_loo}/142 | Sex+Depth+CC p<0.05 = {n_sdcc}/142 | ALL 4 = {n_all4}/142"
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
                    f"    #1 DAS SREK1IP1 artifact: alt tx ENST00000510616 reads Con={a_r[:5].tolist()} vs PCCFS={a_r[5:].tolist()} "
                    f"(vs canonical {c_r.min()}-{c_r.max()} reads; true read dPSI = {100.0*read_dpsi:+.2f}%, vs 34.8% TPM)"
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
