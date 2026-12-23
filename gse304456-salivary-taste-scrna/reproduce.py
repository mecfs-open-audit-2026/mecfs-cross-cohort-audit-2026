#!/usr/bin/env python3
"""
Standalone public raw-data audit of Jaishankar et al., Int J Mol Sci (Mar 24, 2026),
DOI 10.3390/ijms27072953 (PMC13072927, PMID 41977143) on NCBI GEO GSE304456
(12 Parse Evercode WT v3 salivary epithelial scRNA-seq matrices: 6 Long COVID
bitter-taste-dysfunction donors vs 6 cryopreserved pre-COVID saliva-bank controls).

Independently recomputes directly from the NCBI GEO supplementary files:
  1. Submitter GSE304456_feature_README.txt plate-row listing (controls in Rows A-B,
     patients in Rows C-D; layout description only, not a test of effect), minimum
     pooled gene count cutoff in the deposit (100 counts), and aggregate control
     sequencing-depth unevenness without singling out specific libraries or rows.
  2. Cell-level pseudoreplication (Wilcoxon tests treating cells as independent
     replicates) versus donor-level pseudobulk DE (n = 6 vs 6) across Python
     Welch/MWU and, when R with edgeR + limma is installed, R edgeR QL (robust
     and standard), edgeR LRT, limma-voom, limma-voomQW, and limma-trend across
     11 matrices (raw, 5-MAD+MT<=10% QC, >=350 genes/cell, >=400 genes/cell,
     equalized cells/donor at 3 filters, and 4 sparse-SVD k-means clusters).
  3. Cluster-proportion tests at cell level versus donor level (n = 6 vs 6),
     donor-level MDE80 in percentage points, and an exact 462-split shuffled-donor
     control for cell-level chi-square tests.
  4. Donor-level estimates and 95% CIs for PATJ, the 5 genes with printed percentages
     (TAS1R1, TAS1R2, CD36, SNAP25, GAD1), innate-immune/epithelial markers, and the
     2 TAS2R* genes with rows in the deposit.
  5. Exact analytical t-test power bounds (MDE80) for n = 6 vs 6 (df = 10) and HGNC
     receptor identity lookup for TAS1R1, TAS1R2, TAS1R3, CD36, and TAS2R38.

Privacy safeguard: Zero GSM/SRR IDs, zero individual sample names, zero per-donor
table rows, zero per-group min/max ranges, and no singling out of specific control
libraries or plate-row totals printed anywhere.

Usage:
  OMP_NUM_THREADS=1 python gse304456-salivary-taste-scrna/reproduce.py
  OMP_NUM_THREADS=1 python gse304456-salivary-taste-scrna/reproduce.py --cache-dir /path/to/cache --no-r
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import csv
import gc
import gzip
import itertools
import math
import resource
import shutil
import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import integrate, sparse, stats
from sklearn.cluster import KMeans
from sklearn.decomposition import TruncatedSVD
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

GEO_SUPPL_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304456/suppl/"
HGNC_FETCH_URL = "https://rest.genenames.org/fetch/symbol/{sym}"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "gse304456-salivary-taste-scrna"

R_PSEUDOBULK_SCRIPT = r"""
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})
args <- commandArgs(trailingOnly = TRUE)
pb_dir <- args[1]
out_summary <- args[2]
out_focal <- args[3]

tags <- c("all", "qc", "ge350", "ge400", "ge400_qc", "eq_all", "eq_qc", "eq_350",
          "cluster_0", "cluster_1", "cluster_2", "cluster_3")
focal <- c("PATJ", "TAS1R1", "TAS1R2", "CD36", "SNAP25", "GAD1", "TLR2", "TLR4", "TP63", "ITGA6", "DSG1")

res_rows <- list()
focal_rows <- list()

run_de <- function(tag, filt_mode) {
  fpath <- file.path(pb_dir, paste0("pb_", tag, ".tsv"))
  if (!file.exists(fpath)) return(NULL)
  mat <- as.matrix(read.delim(fpath, row.names = 1, check.names = FALSE))
  keep_s <- colSums(mat) > 0
  mat <- mat[, keep_s, drop = FALSE]
  grp <- factor(ifelse(grepl("^HC_", colnames(mat)), "HC", "LCD"), levels = c("HC", "LCD"))
  if (sum(grp == "HC") < 3 || sum(grp == "LCD") < 3) return(NULL)
  y <- DGEList(counts = mat, group = grp)
  design <- model.matrix(~ grp)
  if (filt_mode == "filterByExpr_default") {
    keep <- filterByExpr(y, design = design)
  } else {
    keep <- rowSums(mat) >= 10
  }
  if (sum(keep) < 20) return(NULL)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)

  tt_ql_r <- topTags(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = 2), n = Inf, sort.by = "none")$table
  tt_ql <- topTags(glmQLFTest(glmQLFit(y, design, robust = FALSE), coef = 2), n = Inf, sort.by = "none")$table
  tt_lrt <- topTags(glmLRT(glmFit(y, design), coef = 2), n = Inf, sort.by = "none")$table
  fit_v <- eBayes(lmFit(voom(y, design, plot = FALSE), design), robust = TRUE)
  tt_v <- topTable(fit_v, coef = 2, number = Inf, sort.by = "none", confint = TRUE)
  tt_vw <- topTable(eBayes(lmFit(voomWithQualityWeights(y, design, plot = FALSE), design), robust = TRUE), coef = 2, number = Inf, sort.by = "none")
  tt_lt <- topTable(eBayes(lmFit(cpm(y, log = TRUE, prior.count = 3), design), trend = TRUE, robust = TRUE), coef = 2, number = Inf, sort.by = "none")

  sig_lrt <- paste(head(rownames(tt_lrt)[order(tt_lrt$FDR)][tt_lrt$FDR[order(tt_lrt$FDR)] < 0.05], 5), collapse = ",")
  sig_ql <- paste(head(rownames(tt_ql_r)[order(tt_ql_r$FDR)][tt_ql_r$FDR[order(tt_ql_r$FDR)] < 0.05], 5), collapse = ",")

  if (tag %in% c("all", "qc", "ge350", "ge400_qc", "eq_all", "eq_350") && filt_mode == "tot_ge_10") {
    for (g in intersect(focal, rownames(tt_ql_r))) {
      focal_rows[[length(focal_rows) + 1]] <<- data.frame(
        dataset = tag, gene = g,
        logFC_edgeR = round(tt_ql_r[g, "logFC"], 3),
        p_QL_rob = signif(tt_ql_r[g, "PValue"], 4),
        q_QL_rob = signif(tt_ql_r[g, "FDR"], 4),
        logFC_voom = round(tt_v[g, "logFC"], 3),
        ci_lo_voom = round(tt_v[g, "CI.L"], 3),
        ci_hi_voom = round(tt_v[g, "CI.R"], 3),
        p_voom = signif(tt_v[g, "P.Value"], 4),
        q_voom = signif(tt_v[g, "adj.P.Val"], 4),
        stringsAsFactors = FALSE
      )
    }
  }

  data.frame(
    dataset = tag, filter = filt_mode, n_genes = nrow(y),
    edgeR_QL_rob_FDR05 = sum(tt_ql_r$FDR < 0.05), edgeR_QL_rob_minQ = round(min(tt_ql_r$FDR), 4),
    edgeR_QL_std_FDR05 = sum(tt_ql$FDR < 0.05), edgeR_QL_std_minQ = round(min(tt_ql$FDR), 4),
    edgeR_LRT_FDR05 = sum(tt_lrt$FDR < 0.05), edgeR_LRT_minQ = round(min(tt_lrt$FDR), 4),
    limma_voom_FDR05 = sum(tt_v$adj.P.Val < 0.05), limma_voom_minQ = round(min(tt_v$adj.P.Val), 4),
    limma_voomQW_FDR05 = sum(tt_vw$adj.P.Val < 0.05), limma_voomQW_minQ = round(min(tt_vw$adj.P.Val), 4),
    limma_trend_FDR05 = sum(tt_lt$adj.P.Val < 0.05), limma_trend_minQ = round(min(tt_lt$adj.P.Val), 4),
    top_LRT_genes = sig_lrt, top_QL_genes = sig_ql,
    stringsAsFactors = FALSE
  )
}

for (tg in tags) {
  for (fm in c("filterByExpr_default", "tot_ge_10")) {
    r <- run_de(tg, fm)
    if (!is.null(r)) res_rows[[length(res_rows) + 1]] <- r
  }
}
write.table(do.call(rbind, res_rows), out_summary, sep = "\t", row.names = FALSE, quote = FALSE)
if (length(focal_rows) > 0) {
  write.table(do.call(rbind, focal_rows), out_focal, sep = "\t", row.names = FALSE, quote = FALSE)
}
"""


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_file(url: str, dest: Path, min_bytes: int = 200) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=90) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < min_bytes:
                raise RuntimeError(f"Downloaded file unexpectedly small ({tmp.stat().st_size} B)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < 2:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def has_r_edger_limma() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        [
            "Rscript",
            "-e",
            "quit(status=ifelse(requireNamespace('edgeR',quietly=TRUE)&&requireNamespace('limma',quietly=TRUE),0,1))",
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc.returncode == 0


def load_parse_matrix_sparse(path: Path) -> tuple[list[str], int, sparse.csc_matrix]:
    genes: list[str] = []
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    with gzip.open(path, "rt", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        n_cells = len(header) - 2
        for g_idx, row in enumerate(reader):
            genes.append(row[1])
            for c_idx, v in enumerate(row[2:]):
                if v != "0" and v != "0.0" and v != "":
                    fv = float(v)
                    if fv != 0.0:
                        rows.append(g_idx)
                        cols.append(c_idx)
                        vals.append(fv)
    mat = sparse.csc_matrix(
        (np.array(vals, dtype=np.float32), (np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32))),
        shape=(len(genes), n_cells),
        dtype=np.float32,
    )
    return genes, n_cells, mat


def sparse_cell_wilcox_fdr05(
    X_csr: sparse.csr_matrix,
    cell_mask: np.ndarray,
    group_labels: np.ndarray,
    n_umi_arr: np.ndarray,
) -> tuple[int, int]:
    """Exact tie-corrected cell-level Mann-Whitney U test on log1p(CP10k) without densification."""
    Xm = X_csr[cell_mask].tocsc()
    gm = group_labels[cell_mask] == "LC-D"
    n1 = int(gm.sum())
    n0 = int((~gm).sum())
    n = n1 + n0
    inv = 1e4 / np.maximum(n_umi_arr[cell_mask], 1.0)
    ps = np.ones(Xm.shape[1], dtype=np.float64)
    for j in range(Xm.shape[1]):
        start, end = int(Xm.indptr[j]), int(Xm.indptr[j + 1])
        if start == end:
            continue
        idx = Xm.indices[start:end]
        dat = np.log1p(Xm.data[start:end] * inv[idx])
        nz = len(idx)
        n_zero = n - nz
        r_nz = stats.rankdata(dat) + n_zero
        nz_lc = gm[idx]
        k1_nz = int(nz_lc.sum())
        k1_z = n1 - k1_nz
        R1 = float(r_nz[nz_lc].sum()) + k1_z * (n_zero + 1.0) / 2.0
        U1 = R1 - n1 * (n1 + 1.0) / 2.0
        _, cnts = np.unique(dat, return_counts=True)
        tie_sum = float(n_zero**3 - n_zero) + float(np.sum(cnts.astype(np.float64) ** 3 - cnts))
        var_u = (n1 * n0 / 12.0) * ((n + 1.0) - tie_sum / (n * (n - 1.0)))
        if var_u <= 0.0:
            continue
        z = (U1 - n1 * n0 / 2.0) / math.sqrt(var_u)
        ps[j] = float(2.0 * stats.norm.sf(abs(z)))
    q = multipletests(ps, method="fdr_bh")[1]
    return int((q < 0.05).sum()), int((ps < 0.05).sum())


def exact_t_power(d: float, n_per_group: int, alpha: float) -> float:
    df = 2 * n_per_group - 2
    t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df=df))
    ncp = d * math.sqrt(n_per_group / 2.0)

    def integrand(v: float) -> float:
        if v <= 0.0:
            return 0.0
        s = math.sqrt(v / df)
        return float((stats.norm.sf(t_crit * s - ncp) + stats.norm.cdf(-t_crit * s - ncp)) * stats.chi2.pdf(v, df=df))

    return float(integrate.quad(integrand, 0.0, np.inf, limit=200)[0])


def welch_diff_ci(a: np.ndarray, b: np.ndarray) -> tuple[float, float, float]:
    diff = float(a.mean() - b.mean())
    va = float(a.var(ddof=1)) / len(a)
    vb = float(b.var(ddof=1)) / len(b)
    se = math.sqrt(va + vb)
    if se <= 0.0:
        return diff, diff, diff
    df_w = ((va + vb) ** 2) / ((va**2) / (len(a) - 1) + (vb**2) / (len(b) - 1))
    tcrit = float(stats.t.ppf(0.975, df=df_w))
    return diff, diff - tcrit * se, diff + tcrit * se


def iqr_str(arr: np.ndarray) -> str:
    q25, med, q75 = np.percentile(arr, [25, 50, 75])
    return f"median {med:.1f} (IQR {q25:.1f}–{q75:.1f})"


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Public raw-data audit of Jaishankar et al. (IJMS 2026) on NCBI GEO GSE304456."
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--no-r", action="store_true", help="Skip optional R edgeR/limma verification")
    args = ap.parse_args()

    # Download submitter feature README and all 12 count matrices dynamically (zero hardcoded GSMs)
    readme_path = fetch_file(
        GEO_SUPPL_BASE + "GSE304456_feature_README.txt",
        args.cache_dir / "GSE304456_feature_README.txt",
        min_bytes=200,
    )
    readme = pd.read_csv(readme_path, sep=r"\s+")

    samples = []
    hc_counter = 0
    lc_counter = 0
    for _, row in readme.iterrows():
        raw_id = str(row["id"])
        wells = str(row["wells"])
        fn = "GSE304456_" + str(row["processed_file"]) + ".gz"
        is_hc = raw_id.lower().startswith("healthy")
        if is_hc:
            hc_counter += 1
            anon_key = f"HC_{hc_counter}"
        else:
            lc_counter += 1
            anon_key = f"LCD_{lc_counter}"
        samples.append(
            dict(
                anon_key=anon_key,
                group="HC" if is_hc else "LC-D",
                plate_row=wells[0],
                file=fn,
            )
        )

    all_genes: list[str] | None = None
    mats: list[sparse.csc_matrix] = []
    qc_rows = []
    for s in samples:
        fpath = fetch_file(GEO_SUPPL_BASE + s["file"], args.cache_dir / s["file"], min_bytes=50_000)
        genes, n_cells, mat = load_parse_matrix_sparse(fpath)
        if all_genes is None:
            all_genes = genes
        else:
            assert genes == all_genes, "Gene list mismatch across matrices"
        umi_cell = np.asarray(mat.sum(axis=0)).ravel()
        genes_cell = np.diff(mat.indptr)
        qc_rows.append(
            dict(
                anon_key=s["anon_key"],
                group=s["group"],
                plate_row=s["plate_row"],
                n_cells_raw=n_cells,
                total_umis_raw=int(umi_cell.sum()),
                median_umi_raw=float(np.median(umi_cell)),
                median_genes_raw=float(np.median(genes_cell)),
            )
        )
        mats.append(mat)
        gc.collect()

    assert all_genes is not None
    qc_df = pd.DataFrame(qc_rows)

    # =========================================================================
    # 1. PLATE-ROW LISTING, DEPOSIT CUTOFF & AGGREGATE SEQUENCING DEPTH UNEVENNESS
    # =========================================================================
    print("=" * 94)
    print("1. SUBMITTER PLATE-ROW LISTING, DEPOSIT CUTOFF & AGGREGATE DEPTH UNEVENNESS (GSE304456)")
    print("=" * 94)
    ab_hc = int(((qc_df["plate_row"].isin(["A", "B"])) & (qc_df["group"] == "HC")).sum())
    ab_lc = int(((qc_df["plate_row"].isin(["A", "B"])) & (qc_df["group"] == "LC-D")).sum())
    cd_hc = int(((qc_df["plate_row"].isin(["C", "D"])) & (qc_df["group"] == "HC")).sum())
    cd_lc = int(((qc_df["plate_row"].isin(["C", "D"])) & (qc_df["group"] == "LC-D")).sum())
    print(
        f"Submitter GSE304456_feature_README.txt barcoding-plate rows: Rows A–B = {ab_hc} HC / {ab_lc} LC-D; "
        f"Rows C–D = {cd_hc} HC / {cd_lc} LC-D (layout description; whether plate row affects expression is not shown)"
    )

    X_full = sparse.hstack(mats, format="csc").T.tocsr()
    donor_keys = np.concatenate([[s["anon_key"]] * m.shape[1] for s, m in zip(samples, mats)])
    group_labels = np.concatenate([[s["group"]] * m.shape[1] for s, m in zip(samples, mats)])
    del mats
    gc.collect()

    gene_totals = np.asarray(X_full.sum(axis=0)).ravel()
    min_pooled_gene_count = int(gene_totals.min())

    n_genes_arr = np.diff(X_full.indptr)
    n_umi_arr = np.asarray(X_full.sum(axis=1)).ravel()
    mt_mask = np.array([g.startswith("MT-") for g in all_genes], dtype=bool)
    mt_umi_arr = np.asarray(X_full[:, mt_mask].sum(axis=1)).ravel()
    mt_pct_arr = np.where(n_umi_arr > 0, 100.0 * mt_umi_arr / n_umi_arr, 0.0)

    mask_ge350 = n_genes_arr >= 350
    mask_ge400 = n_genes_arr >= 400
    mad_genes_r = float(stats.median_abs_deviation(n_genes_arr, scale="normal"))
    mad_umi_r = float(stats.median_abs_deviation(n_umi_arr, scale="normal"))
    qc_mask_r = (
        (n_genes_arr <= np.median(n_genes_arr) + 5.0 * mad_genes_r)
        & (n_umi_arr <= np.median(n_umi_arr) + 5.0 * mad_umi_r)
        & (mt_pct_arr <= 10.0)
    )
    mask_paper_like = mask_ge400 & qc_mask_r

    tot_raw = X_full.shape[0]
    tot_lc = int((group_labels == "LC-D").sum())
    tot_hc = int((group_labels == "HC").sum())
    print(
        f"Deposited barcodes: {tot_raw:,} ({tot_lc:,} LC-D, {tot_hc:,} HC; overall median {np.median(n_genes_arr):.0f} genes/cell; "
        f"paper analysed 8,472 cells, 7,321 post-QC)"
    )
    print(f"Deposited genes: {len(all_genes):,} | minimum pooled count across all deposited genes = {min_pooled_gene_count}")

    # Aggregate unevenness across controls (no sample counts, no library IDs, no plate-row totals)
    hc_keys = [s["anon_key"] for s in samples if s["group"] == "HC"]
    lc_keys = [s["anon_key"] for s in samples if s["group"] == "LC-D"]
    hc_top_shares = {}
    for lbl, m in [
        ("all barcodes", np.ones(tot_raw, dtype=bool)),
        (">=350 genes/cell", mask_ge350),
        (">=400 genes/cell", mask_ge400),
        ("paper-like (>=400g + upper QC)", mask_paper_like),
    ]:
        umis = sorted([float(n_umi_arr[m & (donor_keys == k)].sum()) for k in hc_keys], reverse=True)
        hc_top_shares[lbl] = 100.0 * sum(umis[:2]) / sum(umis)
    g_lc_pl = np.array([np.median(n_genes_arr[mask_paper_like & (donor_keys == k)]) for k in lc_keys])
    g_hc_pl = np.array([np.median(n_genes_arr[mask_paper_like & (donor_keys == k)]) for k in hc_keys])
    print(
        "Sequencing depth is uneven among controls: a small subset of control libraries accounts for "
        f"{hc_top_shares['all barcodes']:.1f}% of raw control UMIs, "
        f"{hc_top_shares['>=350 genes/cell']:.1f}%–{hc_top_shares['>=400 genes/cell']:.1f}% at >=350–400 genes/cell, "
        f"and {hc_top_shares['paper-like (>=400g + upper QC)']:.1f}% after upper QC filters "
        f"(paper-like median genes/cell ratio LC-D/HC = {np.mean(g_lc_pl) / np.mean(g_hc_pl):.2f})"
    )

    print("\nAggregate donor-level QC comparison (n = 6 LC-D vs 6 HC; medians & IQRs only):")
    for col, lbl in [
        ("n_cells_raw", "Raw cells/donor"),
        ("total_umis_raw", "Total UMIs/donor"),
        ("median_umi_raw", "Median UMIs/cell"),
        ("median_genes_raw", "Median genes/cell"),
    ]:
        x_lc = qc_df.loc[qc_df["group"] == "LC-D", col].to_numpy(dtype=float)
        x_hc = qc_df.loc[qc_df["group"] == "HC", col].to_numpy(dtype=float)
        p_u = float(stats.mannwhitneyu(x_lc, x_hc, alternative="two-sided").pvalue)
        p_t = float(stats.ttest_ind(x_lc, x_hc, equal_var=False).pvalue)
        print(f"  {lbl:18s}: LC-D {iqr_str(x_lc)} vs HC {iqr_str(x_hc)} | MWU p={p_u:.3f}, Welch p={p_t:.3f}")

    # =========================================================================
    # 2. CELL-LEVEL PSEUDOREPLICATION vs DONOR-LEVEL PSEUDOBULK DE
    # =========================================================================
    print("\n" + "=" * 94)
    print("2. CELL-LEVEL PSEUDOREPLICATION vs DONOR-LEVEL PSEUDOBULK DE (n = 6 vs 6)")
    print("=" * 94)
    fdr_cell_all, nom_cell_all = sparse_cell_wilcox_fdr05(X_full, np.ones(tot_raw, dtype=bool), group_labels, n_umi_arr)
    fdr_cell_350, nom_cell_350 = sparse_cell_wilcox_fdr05(X_full, mask_ge350, group_labels, n_umi_arr)
    print(f"Cell-level Wilcoxon (all {tot_raw:,} barcodes, pseudoreplicated): {fdr_cell_all:,} genes at 5% BH-FDR ({nom_cell_all:,} at p<0.05)")
    print(f"Cell-level Wilcoxon (>=350 genes/cell, {int(mask_ge350.sum()):,} cells): {fdr_cell_350:,} genes at 5% BH-FDR ({nom_cell_350:,} at p<0.05)")

    sample_keys = [s["anon_key"] for s in samples]
    sample_groups = [s["group"] for s in samples]
    lc_idx = np.array([g == "LC-D" for g in sample_groups])
    hc_idx = np.array([g == "HC" for g in sample_groups])

    def make_pb(cell_mask: np.ndarray) -> tuple[np.ndarray, list[int]]:
        pb = np.zeros((len(all_genes), len(samples)), dtype=np.int64)
        counts = []
        for i, key in enumerate(sample_keys):
            idx = np.where((donor_keys == key) & cell_mask)[0]
            counts.append(len(idx))
            if len(idx) > 0:
                pb[:, i] = np.asarray(X_full[idx, :].sum(axis=0)).ravel().astype(np.int64)
        return pb, counts

    pb_all, cc_all = make_pb(np.ones(tot_raw, dtype=bool))
    pb_qc, cc_qc = make_pb(qc_mask_r)
    pb_350, cc_350 = make_pb(mask_ge350)
    pb_400, _ = make_pb(mask_ge400)
    pb_400_qc, _ = make_pb(mask_paper_like)

    rng = np.random.default_rng(42)

    def make_eq_pb(cell_mask: np.ndarray, n_take: int) -> np.ndarray:
        pb = np.zeros((len(all_genes), len(samples)), dtype=np.int64)
        for i, key in enumerate(sample_keys):
            idx = np.where((donor_keys == key) & cell_mask)[0]
            sel = rng.choice(idx, size=n_take, replace=False)
            pb[:, i] = np.asarray(X_full[sel, :].sum(axis=0)).ravel().astype(np.int64)
        return pb

    min_all, min_qc, min_350 = min(cc_all), min(cc_qc), min(cc_350)
    pb_eq_all = make_eq_pb(np.ones(tot_raw, dtype=bool), min_all)
    pb_eq_qc = make_eq_pb(qc_mask_r, min_qc)
    pb_eq_350 = make_eq_pb(mask_ge350, min_350)

    # Sparse-SVD + KMeans(4) clustering (our own clustering; paper's clusters were not rebuilt)
    cl_eval_mask = mask_ge350 & qc_mask_r
    X_cl = X_full[cl_eval_mask, :].tocsr().astype(np.float32)
    row_sums = np.maximum(np.asarray(X_cl.sum(axis=1)).ravel(), 1.0)
    X_cl = sparse.diags(1e4 / row_sums) @ X_cl
    X_cl.data = np.log1p(X_cl.data)
    X_pcs = TruncatedSVD(n_components=15, random_state=42).fit_transform(X_cl)
    clusters = KMeans(n_clusters=4, random_state=42, n_init=20).fit_predict(X_pcs).astype(str)
    cl_donors = donor_keys[cl_eval_mask]
    cl_groups = group_labels[cl_eval_mask]
    ct_cell = pd.crosstab(clusters, cl_groups)
    ct_donor = pd.crosstab(cl_donors, clusters, normalize="index")
    ct_donor["group"] = ["HC" if d.startswith("HC_") else "LC-D" for d in ct_donor.index]

    # Exact 462-split shuffled-donor control for cell-level chi-square on clusters
    d_cl = np.zeros((len(samples), 4), dtype=np.int64)
    for i, key in enumerate(sample_keys):
        mk = cl_donors == key
        for c in range(4):
            d_cl[i, c] = int((clusters[mk] == str(c)).sum())
    n_sig_splits = []
    for comb in itertools.combinations(range(12), 6):
        if 0 not in comb:
            continue
        ma = np.zeros(12, dtype=bool)
        ma[list(comb)] = True
        ca = d_cl[ma].sum(axis=0)
        cb = d_cl[~ma].sum(axis=0)
        ta, tb = int(ca.sum()), int(cb.sum())
        ns = 0
        for c in range(4):
            _, p_c = stats.chi2_contingency([[ca[c], cb[c]], [ta - ca[c], tb - cb[c]]], correction=False)[:2]
            if p_c < 0.05:
                ns += 1
        n_sig_splits.append(ns)

    print(f"\nCluster proportions (our own Sparse SVD-15 KMeans-4 on {int(cl_eval_mask.sum()):,} >=350g QC cells):")
    qc_indices = np.where(cl_eval_mask)[0]
    pb_clusters: dict[str, np.ndarray] = {}
    for cl in sorted(np.unique(clusters)):
        x = ct_donor.loc[ct_donor["group"] == "LC-D", cl].to_numpy(dtype=float) * 100.0
        y = ct_donor.loc[ct_donor["group"] == "HC", cl].to_numpy(dtype=float) * 100.0
        p_u = float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)
        p_t = float(stats.ttest_ind(x, y, equal_var=False).pvalue)
        s_pool = math.sqrt((float(x.var(ddof=1)) + float(y.var(ddof=1))) / 2.0)
        mde_pp = 1.80 * s_pool
        c_lc, c_hc = int(ct_cell.loc[cl, "LC-D"]), int(ct_cell.loc[cl, "HC"])
        o_lc, o_hc = int(ct_cell["LC-D"].sum() - c_lc), int(ct_cell["HC"].sum() - c_hc)
        _, p_fish = stats.fisher_exact([[c_lc, c_hc], [o_lc, o_hc]])
        print(
            f"  Cluster {cl}: LC-D donor mean {x.mean():.1f}% vs HC {y.mean():.1f}% | "
            f"cell-level Fisher p={p_fish:.2e} vs donor MWU p={p_u:.3f}, Welch p={p_t:.3f} (MDE80 ~{mde_pp:.1f} pp)"
        )
        cl_mask = np.zeros(tot_raw, dtype=bool)
        cl_mask[qc_indices[clusters == cl]] = True
        pb_clusters[f"cluster_{cl}"], _ = make_pb(cl_mask)
    print(
        f"  Shuffled-donor control (all 462 unique splits): cell-level chi2 flags median {np.median(n_sig_splits):.0f}/4 "
        f"(mean {np.mean(n_sig_splits):.2f}/4) clusters at p < 0.05"
    )
    del X_cl, X_pcs
    gc.collect()

    print("\nPython donor-level genome-wide DE (log2(CPM+1), Welch t-test & MWU, BH-FDR < 0.05):")
    for tag, pb in [
        ("all", pb_all),
        ("qc", pb_qc),
        ("ge350", pb_350),
        ("ge400", pb_400),
        ("ge400_qc", pb_400_qc),
        (f"eq_all({min_all})", pb_eq_all),
        (f"eq_qc({min_qc})", pb_eq_qc),
        (f"eq_350({min_350})", pb_eq_350),
    ]:
        lib = pb.sum(axis=0).astype(np.float64)
        lcpm = np.log2(1e6 * pb / lib[None, :] + 1.0)
        keep = pb.sum(axis=1) >= 10
        Xlc = lcpm[keep][:, lc_idx]
        Xhc = lcpm[keep][:, hc_idx]
        _, pw = stats.ttest_ind(Xlc, Xhc, axis=1, equal_var=False)
        pw = np.nan_to_num(pw, nan=1.0)
        qw = multipletests(pw, method="fdr_bh")[1]
        pm = np.array([stats.mannwhitneyu(Xlc[k], Xhc[k], alternative="two-sided").pvalue for k in range(Xlc.shape[0])])
        qm = multipletests(pm, method="fdr_bh")[1]
        print(
            f"  [{tag:13s} | tot>=10: {int(keep.sum()):5d} genes] "
            f"Welch FDR<0.05: {int((qw < 0.05).sum())} (min q={qw.min():.4f}) | "
            f"MWU FDR<0.05: {int((qm < 0.05).sum())} (min q={qm.min():.4f})"
        )

    # Optional R edgeR / limma pseudobulk verification across all matrices
    r_focal_df = None
    if not args.no_r and has_r_edger_limma():
        print("\nR donor-level pseudobulk DE (edgeR QL robust/std, edgeR LRT, limma-voom, limma-voomQW, limma-trend):")
        with tempfile.TemporaryDirectory(prefix="gse304456_r_") as td:
            td_path = Path(td)
            pb_map = {
                "all": pb_all,
                "qc": pb_qc,
                "ge350": pb_350,
                "ge400": pb_400,
                "ge400_qc": pb_400_qc,
                "eq_all": pb_eq_all,
                "eq_qc": pb_eq_qc,
                "eq_350": pb_eq_350,
                **pb_clusters,
            }
            for tag, pb in pb_map.items():
                pd.DataFrame(pb, index=all_genes, columns=sample_keys).to_csv(td_path / f"pb_{tag}.tsv", sep="\t")
            r_script = td_path / "run_pb.R"
            r_script.write_text(R_PSEUDOBULK_SCRIPT, encoding="utf-8")
            out_sum = td_path / "r_summary.tsv"
            out_foc = td_path / "r_focal.tsv"
            subprocess.run(["Rscript", str(r_script), str(td_path), str(out_sum), str(out_foc)], check=True)
            r_sum = pd.read_csv(out_sum, sep="\t")
            for _, rr in r_sum.iterrows():
                if rr["filter"] == "filterByExpr_default" or rr["dataset"] in ("all", "eq_all", "eq_qc", "eq_350"):
                    hits = str(rr["top_QL_genes"]) if pd.notna(rr["top_QL_genes"]) and rr["top_QL_genes"] else (
                        str(rr["top_LRT_genes"]) if pd.notna(rr["top_LRT_genes"]) and rr["top_LRT_genes"] else "None"
                    )
                    print(
                        f"  [{rr['dataset']:9s} | {rr['filter']:20s} | {int(rr['n_genes']):5d}] "
                        f"QLr={int(rr['edgeR_QL_rob_FDR05'])}({rr['edgeR_QL_rob_minQ']:.3f}) "
                        f"QLs={int(rr['edgeR_QL_std_FDR05'])}({rr['edgeR_QL_std_minQ']:.3f}) "
                        f"LRT={int(rr['edgeR_LRT_FDR05'])}({rr['edgeR_LRT_minQ']:.3f}) "
                        f"voom={int(rr['limma_voom_FDR05'])}({rr['limma_voom_minQ']:.3f}) "
                        f"vQW={int(rr['limma_voomQW_FDR05'])}({rr['limma_voomQW_minQ']:.3f}) "
                        f"trend={int(rr['limma_trend_FDR05'])}({rr['limma_trend_minQ']:.3f}) | hits={hits}"
                    )
            if out_foc.exists():
                r_focal_df = pd.read_csv(out_foc, sep="\t")
    else:
        print("\n[Note] R edgeR/limma skipped (--no-r or R packages unavailable); Python donor tests shown above.")

    # =========================================================================
    # 3. HEADLINE GENES (PATJ, 5 PRINTED-PERCENTAGE GENES) & TAS2R* RECEPTORS
    # =========================================================================
    print("\n" + "=" * 94)
    print("3. HEADLINE GENES & TAS2R* BITTER-TASTE RECEPTOR AUDIT")
    print("=" * 94)
    gene_to_idx = {g: i for i, g in enumerate(all_genes)}
    lib_all = pb_all.sum(axis=0).astype(np.float64)
    cpm_all = 1e6 * pb_all / lib_all[None, :]
    logcpm_all = np.log2(cpm_all + 1.0)
    lib_pl = pb_400_qc.sum(axis=0).astype(np.float64)
    logcpm_pl = np.log2(1e6 * pb_400_qc / lib_pl[None, :] + 1.0)

    tas2r_genes = sorted([g for g in all_genes if g.upper().startswith("TAS2R")])
    print(
        f"TAS2R* genes with rows in the deposited 19,527-gene matrices: {len(tas2r_genes)} "
        f"(smallest pooled count of any deposited gene is {min_pooled_gene_count}, so other TAS2R* genes "
        "sit below a 100-count deposit cutoff or were removed)"
    )
    for g in tas2r_genes:
        gi = gene_to_idx[g]
        tot_u = int(pb_all[gi, :].sum())
        lc_u = int(pb_all[gi, lc_idx].sum())
        hc_u = int(pb_all[gi, hc_idx].sum())
        pos_pct = 100.0 * float((X_full[:, gi].toarray().ravel() > 0).mean())
        c_lc = cpm_all[gi, lc_idx]
        c_hc = cpm_all[gi, hc_idx]
        p_w = float(stats.ttest_ind(c_lc, c_hc, equal_var=False).pvalue)
        p_u = float(stats.mannwhitneyu(c_lc, c_hc, alternative="two-sided").pvalue)
        print(
            f"  {g:8s}: {tot_u:,} UMIs (LC-D {lc_u}, HC {hc_u}; {pos_pct:.2f}% cells) | "
            f"Donor CPM: LC-D {iqr_str(c_lc)} vs HC {iqr_str(c_hc)} | Welch p={p_w:.3f}, MWU p={p_u:.3f}"
        )

    print("\nFocal headline markers (cell-level Wilcoxon vs donor-level log2(CPM+1), paper-like 95% CI, & R):")
    focal_list = ["PATJ", "TAS1R1", "TAS1R2", "CD36", "SNAP25", "GAD1", "TLR2", "TLR4", "TP63", "ITGA6", "DSG1"]
    for g in focal_list:
        gi = gene_to_idx[g]
        raw_qc = X_full[qc_mask_r, gi].toarray().ravel()
        grp_qc = group_labels[qc_mask_r]
        norm_qc = np.log1p(1e4 * raw_qc / np.maximum(n_umi_arr[qc_mask_r], 1.0))
        p_cell = float(stats.mannwhitneyu(norm_qc[grp_qc == "LC-D"], norm_qc[grp_qc == "HC"], alternative="two-sided").pvalue)
        lc_v = logcpm_all[gi, lc_idx]
        hc_v = logcpm_all[gi, hc_idx]
        lfc_py = float(lc_v.mean() - hc_v.mean())
        p_w = float(stats.ttest_ind(lc_v, hc_v, equal_var=False).pvalue)
        p_u = float(stats.mannwhitneyu(lc_v, hc_v, alternative="two-sided").pvalue)
        pl_diff, pl_lo, pl_hi = welch_diff_ci(logcpm_pl[gi, lc_idx], logcpm_pl[gi, hc_idx])
        r_str = ""
        if r_focal_df is not None:
            sub_r = r_focal_df[(r_focal_df["dataset"] == "all") & (r_focal_df["gene"] == g)]
            sub_pl = r_focal_df[(r_focal_df["dataset"] == "ge400_qc") & (r_focal_df["gene"] == g)]
            if len(sub_r) == 1:
                row_r = sub_r.iloc[0]
                r_str = f" | edgeR all={row_r['logFC_edgeR']:+.3f}(p={row_r['p_QL_rob']:.3f},q={row_r['q_QL_rob']:.4f})"
            if len(sub_pl) == 1:
                row_pl = sub_pl.iloc[0]
                r_str += f" | voom ge400_qc={row_pl['logFC_voom']:+.2f}[{row_pl['ci_lo_voom']:+.2f},{row_pl['ci_hi_voom']:+.2f}]"
        print(
            f"  {g:7s}: cell p={p_cell:.2e} | all log2CPM={lfc_py:+.3f}(p={p_w:.3f},MWU={p_u:.3f}) | "
            f"ge400_qc={pl_diff:+.2f}[{pl_lo:+.2f},{pl_hi:+.2f}]{r_str}"
        )

    # =========================================================================
    # 4. EXACT ANALYTICAL POWER BOUNDS (n = 6 vs 6, df = 10) & HGNC IDENTITY
    # =========================================================================
    print("\n" + "=" * 94)
    print("4. ANALYTICAL POWER BOUNDS (n = 6 vs 6, df = 10) & HGNC RECEPTOR IDENTITY")
    print("=" * 94)
    for lbl, alpha in [
        ("Nominal alpha = 0.05", 0.05),
        ("Moderate alpha = 0.005", 0.005),
        ("BH-typical alpha = 1e-4", 1e-4),
        ("Bonferroni (0.05 / 15,618)", 0.05 / 15618.0),
    ]:
        lo, hi = 0.0, 20.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if exact_t_power(mid, 6, alpha) < 0.80:
                lo = mid
            else:
                hi = mid
        p08 = exact_t_power(0.8, 6, alpha) * 100.0
        p10 = exact_t_power(1.0, 6, alpha) * 100.0
        print(f"  {lbl:28s}: MDE80 Cohen's d = {hi:.2f} | Power(d=0.8) = {p08:.1f}%, Power(d=1.0) = {p10:.1f}%")

    print("\nHGNC gene definitions (live REST query):")
    for sym in ("TAS1R1", "TAS1R2", "TAS1R3", "CD36", "TAS2R38"):
        try:
            resp = requests.get(
                HGNC_FETCH_URL.format(sym=sym),
                headers={"Accept": "application/json", **HEADERS},
                timeout=15,
            )
            resp.raise_for_status()
            doc = resp.json()["response"]["docs"][0]
            print(f"  {sym:8s} ({doc.get('hgnc_id')}): {doc.get('name')} | groups={doc.get('gene_group')}")
        except Exception as exc:
            print(f"  {sym:8s}: HGNC lookup skipped ({exc})")

    print(f"\nPeak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
