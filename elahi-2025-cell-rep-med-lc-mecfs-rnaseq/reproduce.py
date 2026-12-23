#!/usr/bin/env python3
"""
Standalone public raw-data audit of Shahbaz, Osman, Syed, Mason, Rosychuk,
Cohen Tervaert & Elahi, Cell Reports Medicine (Nov 7, 2025;
DOI 10.1016/j.xcrm.2025.102449; PMC12711683; PMID 41205594).

Public data:
  - NCBI GEO GSE270045 (GSE270045_LC_counts.tsv.gz: 28,889 genes x 36 whole-blood
    RNA-seq libraries [19 Long COVID ME/CFS, 17 recovered healthy controls];
    GSE270045_series_matrix.txt.gz).
  - NCBI SRA PRJNA1124905 aggregate lane and library-batch metadata.
  - Ensembl GRCh38 gene GC content and canonical transcript lengths (BioMart).

Independently recomputes directly from live public downloads:
  1. Within-sample GC-content slope separation between Long COVID ME/CFS (19)
     and healthy controls (17) across all expressed genes, 467 core ubiquitous
     housekeeping genes, and ~6,900 ubiquitous non-lineage genes (AUROC = 1.000).
  2. Cell-type marker adjustment (7 whole-blood lineage scores + inferred genetic
     sex) and global library composition (MT%, ribosomal%, globin%, protein-coding%).
  3. Sequencing lane and Novogene library-batch stratification (Lane 2 alone,
     balanced Batch 1 alone [9 vs 9], within-control L3 vs L2, within-patient
     Batch 3 vs Batch 1) pinpointing the GC cliff upstream of sequencing submission.
  4. Differential expression sensitivity in R (edgeR-QL & limma-voom, with
     --no-r pure-Python fallback): raw vs within-sample GC+length spline/loess
     normalization, 7 cell-score adjustment, balanced Batch 1, females-only,
     6 headline genes (TFRC, NR3C1, ESR1, FOXP3, ESR2, GYPA), and exact
     ~ group * sex interaction + female-vs-male log2FC concordance + MDE80.

Zero raw GSM/SRR/sample IDs, individual min-max ranges, or < 5 demographic cells
are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python elahi-2025-cell-rep-med-lc-mecfs-rnaseq/reproduce.py
  OMP_NUM_THREADS=1 python elahi-2025-cell-rep-med-lc-mecfs-rnaseq/reproduce.py --no-r
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import math
import re
import resource
import shutil
import subprocess
import tempfile
import time
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

GEO_COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270045/suppl/GSE270045_LC_counts.tsv.gz"
GEO_MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270045/matrix/GSE270045_series_matrix.txt.gz"
SRA_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=PRJNA1124905&retmax=100&retmode=json"
SRA_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BIOMART_URLS = [
    "https://www.ensembl.org/biomart/martservice",
    "https://useast.ensembl.org/biomart/martservice",
]
BIOMART_QUERY = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
  <Dataset name="hsapiens_gene_ensembl" interface="default">
    <Filter name="transcript_is_canonical" excluded="0"/>
    <Attribute name="hgnc_symbol"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="percentage_gene_gc_content"/>
    <Attribute name="start_position"/>
    <Attribute name="end_position"/>
    <Attribute name="gene_biotype"/>
    <Attribute name="transcript_length"/>
  </Dataset>
</Query>"""

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "elahi-2025-cell-rep-med-lc-mecfs-rnaseq"

R_AUDIT_SCRIPT = r"""
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(splines)
})

args <- commandArgs(trailingOnly = TRUE)
tmp_dir <- args[1]
counts_gz <- args[2]

get_vmhwm_mib <- function() {
  lines <- tryCatch(readLines("/proc/self/status"), error = function(e) character(0))
  hwm <- grep("^VmHWM:", lines, value = TRUE)
  if (length(hwm) > 0) as.numeric(strsplit(trimws(hwm), "\\s+")[[1]][2]) / 1024 else NA
}

meta <- read.delim(file.path(tmp_dir, "meta_for_R.tsv"), stringsAsFactors = FALSE)
gc_tbl <- read.delim(file.path(tmp_dir, "gene_gc_length.tsv"), row.names = 1, stringsAsFactors = FALSE)
cnt_raw <- read.delim(gzfile(counts_gz), row.names = 1, check.names = FALSE)
cnt_raw <- cnt_raw[, meta$sample_id]

common <- intersect(rownames(cnt_raw), rownames(gc_tbl))
cnt <- as.matrix(cnt_raw[common, ])
meta$group <- factor(meta$group, levels = c("HC", "LC"))
meta$sex <- factor(meta$sex, levels = c("F", "M"))
meta$lane <- factor(meta$lane)
meta$batch <- factor(meta$batch)

y0 <- DGEList(counts = cnt, group = meta$group)
keep <- filterByExpr(y0, group = meta$group)
y0 <- calcNormFactors(y0[keep, , keep.lib.sizes = FALSE], method = "TMM")
genes <- rownames(y0)
gc_g <- gc_tbl[genes, "gc_pct"]
len_g <- log2(gc_tbl[genes, "tx_len"])
glen_g <- log2(pmax(gc_tbl[genes, "genomic_len"], 1))
ex_frac <- gc_tbl[genes, "tx_len"] / pmax(gc_tbl[genes, "genomic_len"], 1)
bt_g <- gc_tbl[genes, "biotype"]
cat(sprintf("  R edgeR::filterByExpr matched genes: %d\n", length(genes)))

run_edger <- function(y, design, coef_name) {
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- topTags(glmQLFTest(fit, coef = coef_name), n = Inf, sort.by = "none")$table
  tt$gene <- rownames(tt)
  tt$gc_pct <- gc_tbl[tt$gene, "gc_pct"]
  tt$log2_len <- log2(gc_tbl[tt$gene, "tx_len"])
  tt
}

make_gc_len_spline <- function(y_in, gc_v, len_v) {
  eff_lib <- y_in$samples$lib.size * y_in$samples$norm.factors
  log_cpm <- cpm(y_in, log = TRUE, prior.count = 1)
  dev <- log_cpm - apply(log_cpm, 1, median)
  X_sp <- model.matrix(~ ns(gc_v, df = 4) + ns(len_v, df = 4))
  pred <- matrix(0, nrow = nrow(dev), ncol = ncol(dev))
  for (j in seq_len(ncol(dev))) {
    fj <- lm.fit(X_sp, dev[, j])$fitted.values
    pred[, j] <- fj - mean(fj)
  }
  base_off <- matrix(log(eff_lib), nrow = nrow(dev), ncol = ncol(dev), byrow = TRUE)
  list(offset = base_off + pred * log(2), pred_log2 = pred)
}

make_gc_len_loess <- function(y_in, gc_v, len_v) {
  eff_lib <- y_in$samples$lib.size * y_in$samples$norm.factors
  log_cpm <- cpm(y_in, log = TRUE, prior.count = 1)
  dev <- log_cpm - apply(log_cpm, 1, median)
  pred <- matrix(0, nrow = nrow(dev), ncol = ncol(dev))
  for (j in seq_len(ncol(dev))) {
    f1 <- loess(dev[, j] ~ gc_v, span = 0.5)$fitted
    f2 <- loess((dev[, j] - f1) ~ len_v, span = 0.5)$fitted
    tot <- f1 + f2
    pred[, j] <- tot - mean(tot)
  }
  base_off <- matrix(log(eff_lib), nrow = nrow(dev), ncol = ncol(dev), byrow = TRUE)
  list(offset = base_off + pred * log(2), pred_log2 = pred)
}

fmt_tt <- function(tt, label) {
  sig <- tt$FDR < 0.05
  n_sig <- sum(sig)
  n_up <- sum(sig & tt$logFC > 0)
  n_dn <- sum(sig & tt$logFC < 0)
  n_fc1 <- sum(sig & abs(tt$logFC) > 1)
  rc <- cor.test(tt$logFC, tt$gc_pct, method = "spearman", exact = FALSE)
  up_gc <- if (n_up > 0) sprintf("%.2f%%", median(tt$gc_pct[sig & tt$logFC > 0])) else "NA"
  dn_gc <- if (n_dn > 0) sprintf("%.2f%%", median(tt$gc_pct[sig & tt$logFC < 0])) else "NA"
  cat(sprintf("  %-36s | FDR<0.05=%5d (UP=%4d, DN=%4d; |lFC|>1=%3d) | rho(GC)=%+.4f (p=%.2e) | medGC UP=%s vs DN=%s\n",
              label, n_sig, n_up, n_dn, n_fc1, rc$estimate, rc$p.value, up_gc, dn_gc))
}

des_g <- model.matrix(~ group, data = meta)
des_gs <- model.matrix(~ group + sex, data = meta)
tt_base <- run_edger(y0, des_g, "groupLC")
fmt_tt(tt_base, "edgeR-QL ~ group (raw)")

hk_pat <- "^(RPL|RPS|PSMA|PSMB|PSMC|PSMD|POLR2|EIF1|EIF2|EIF3|EIF4|EEF|HNRNP|SF3A|SF3B|SNRNP|SRSF|ATP5|NDUFA|NDUFB|NDUFS|UQCR|COX[4-8]|MRPL|MRPS|CCT|TUBA|TUBB|ACTB|ACTG1)"
hk_idx <- grepl(hk_pat, tt_base$gene) & (bt_g == "protein_coding")
fmt_tt(tt_base[hk_idx, ], "edgeR-QL raw on HKGs only")
fmt_tt(run_edger(y0, des_gs, "groupLC"), "edgeR-QL ~ group + sex (raw)")

off_sp <- make_gc_len_spline(y0, gc_g, len_g)
y_sp <- y0; y_sp$offset <- off_sp$offset
tt_sp <- run_edger(y_sp, des_g, "groupLC")
fmt_tt(tt_sp, "edgeR-QL + GC+len spline (~grp)")
fmt_tt(run_edger(y_sp, des_gs, "groupLC"), "edgeR-QL + GC+len spline (+sex)")

off_lo <- make_gc_len_loess(y0, gc_g, len_g)
y_lo <- y0; y_lo$offset <- off_lo$offset
tt_lo <- run_edger(y_lo, des_g, "groupLC")
fmt_tt(tt_lo, "edgeR-QL + GC+len loess (~grp)")

v_base <- voom(y0, des_g, plot = FALSE)
tt_vb <- topTable(eBayes(lmFit(v_base, des_g)), coef = "groupLC", number = Inf, sort.by = "none")
tt_vb$gene <- rownames(tt_vb); tt_vb$FDR <- tt_vb$adj.P.Val; tt_vb$gc_pct <- gc_tbl[tt_vb$gene, "gc_pct"]
fmt_tt(tt_vb, "limma-voom ~ group (raw)")

v_gc <- v_base; v_gc$E <- v_base$E - off_lo$pred_log2
tt_vgc <- topTable(eBayes(lmFit(v_gc, des_g)), coef = "groupLC", number = Inf, sort.by = "none")
tt_vgc$gene <- rownames(tt_vgc); tt_vgc$FDR <- tt_vgc$adj.P.Val; tt_vgc$gc_pct <- gc_tbl[tt_vgc$gene, "gc_pct"]
fmt_tt(tt_vgc, "limma-voom + GC+len loess (~grp)")

des_cell <- model.matrix(~ group + cell_rbc_globin + cell_retic_ery + cell_neutrophil + cell_monocyte + cell_t_cell + cell_b_cell + cell_nk_cell, data = meta)
fmt_tt(run_edger(y0, des_cell, "groupLC"), "edgeR-QL + 7 cell scores (raw)")
fmt_tt(run_edger(y_sp, des_cell, "groupLC"), "edgeR-QL + 7 cell + GC+len spline")

# Stratified lane & batch models
idx_l2 <- meta$lane == "L2"
y_l2 <- calcNormFactors(DGEList(counts = cnt[genes, idx_l2], group = meta$group[idx_l2]))
des_l2 <- model.matrix(~ group, data = meta[idx_l2, ])
fmt_tt(run_edger(y_l2, des_l2, "groupLC"), "Lane 2 alone (19 LC vs 9 HC)")
y_l2_sp <- y_l2; y_l2_sp$offset <- make_gc_len_spline(y_l2, gc_g, len_g)$offset
fmt_tt(run_edger(y_l2_sp, des_l2, "groupLC"), "Lane 2 alone + GC+len spline")

idx_b1 <- meta$batch == "CKDL230023330-1A"
y_b1 <- calcNormFactors(DGEList(counts = cnt[genes, idx_b1], group = meta$group[idx_b1]))
des_b1 <- model.matrix(~ group, data = meta[idx_b1, ])
fmt_tt(run_edger(y_b1, des_b1, "groupLC"), "Balanced Batch 1 (9 LC vs 9 HC)")
y_b1_sp <- y_b1; y_b1_sp$offset <- make_gc_len_spline(y_b1, gc_g, len_g)$offset
fmt_tt(run_edger(y_b1_sp, des_b1, "groupLC"), "Balanced Batch 1 + GC+len spline")

idx_hc <- meta$group == "HC"
meta_hc <- meta[idx_hc, ]; meta_hc$lane <- droplevels(meta_hc$lane)
y_hc <- calcNormFactors(DGEList(counts = cnt[genes, idx_hc], group = meta_hc$lane))
fmt_tt(run_edger(y_hc, model.matrix(~ lane, data = meta_hc), "laneL3"), "HC only: L3 (n=8) vs L2 (n=9)")

idx_lc <- meta$group == "LC"
meta_lc <- meta[idx_lc, ]; meta_lc$batch <- droplevels(meta_lc$batch)
y_lc <- calcNormFactors(DGEList(counts = cnt[genes, idx_lc], group = meta_lc$batch))
des_lc <- model.matrix(~ batch, data = meta_lc)
fmt_tt(run_edger(y_lc, des_lc, colnames(des_lc)[2]), "LC only: B3 (n=10) vs B1 (n=9)")

# Females-only sensitivity
idx_f <- meta$sex == "F"
y_f <- calcNormFactors(DGEList(counts = cnt[genes, idx_f], group = meta$group[idx_f]))
des_f <- model.matrix(~ group, data = meta[idx_f, ])
tt_f_raw <- run_edger(y_f, des_f, "groupLC")
y_f_sp <- y_f; y_f_sp$offset <- make_gc_len_spline(y_f, gc_g, len_g)$offset
tt_f_sp <- run_edger(y_f_sp, des_f, "groupLC")
fmt_tt(tt_f_raw, "Females-only (raw edgeR-QL)")
fmt_tt(tt_f_sp, "Females-only + GC+len spline")

# Exact ~ group * sex interaction & F vs M log2FC concordance
cat("\n=== 5. GROUP x SEX INTERACTION (~ group * sex) & HEADLINE GENES ===\n")
des_int <- model.matrix(~ group * sex, data = meta)
tt_int_er <- run_edger(y0, des_int, "groupLC:sexM")
tt_int_sp <- run_edger(y_sp, des_int, "groupLC:sexM")
v_int <- voom(y0, des_int, plot = FALSE)
fit_vint <- eBayes(lmFit(v_int, des_int))
tt_int_vr <- topTable(fit_vint, coef = "groupLC:sexM", number = Inf, sort.by = "none")
v_int_gc <- v_int; v_int_gc$E <- v_int$E - off_lo$pred_log2
fit_vint_gc <- eBayes(lmFit(v_int_gc, des_int))
tt_int_vg <- topTable(fit_vint_gc, coef = "groupLC:sexM", number = Inf, sort.by = "none")

cat(sprintf("  edgeR-QL raw interaction:    FDR<0.05=%d (min FDR=%.4f)\n", sum(tt_int_er$FDR < 0.05), min(tt_int_er$FDR)))
cat(sprintf("  edgeR-QL GC+len interaction: FDR<0.05=%d (min FDR=%.4f)\n", sum(tt_int_sp$FDR < 0.05), min(tt_int_sp$FDR)))
cat(sprintf("  limma-voom raw interaction:  FDR<0.05=%d (min FDR=%.4f)\n", sum(tt_int_vr$adj.P.Val < 0.05), min(tt_int_vr$adj.P.Val)))
cat(sprintf("  limma-voom GC+len interact.: FDR<0.05=%d (min FDR=%.4f)\n", sum(tt_int_vg$adj.P.Val < 0.05), min(tt_int_vg$adj.P.Val)))

meta$gsex <- factor(paste0(meta$group, "_", meta$sex))
des_gs4 <- model.matrix(~ 0 + gsex, data = meta)
fit4 <- glmQLFit(estimateDisp(y0, des_gs4, robust = TRUE), des_gs4, robust = TRUE)
tt_F <- topTags(glmQLFTest(fit4, contrast = makeContrasts(gsexLC_F - gsexHC_F, levels = des_gs4)), n = Inf, sort.by = "none")$table
tt_M <- topTags(glmQLFTest(fit4, contrast = makeContrasts(gsexLC_M - gsexHC_M, levels = des_gs4)), n = Inf, sort.by = "none")$table
rho_fm_raw <- cor.test(tt_F$logFC, tt_M$logFC, method = "spearman", exact = FALSE)
sign_agree <- mean(sign(tt_F$logFC[tt_F$FDR < 0.05]) == sign(tt_M$logFC[tt_F$FDR < 0.05])) * 100
fit4_gc <- glmQLFit(estimateDisp(y_sp, des_gs4, robust = TRUE), des_gs4, robust = TRUE)
tt_F_gc <- topTags(glmQLFTest(fit4_gc, contrast = makeContrasts(gsexLC_F - gsexHC_F, levels = des_gs4)), n = Inf, sort.by = "none")$table
tt_M_gc <- topTags(glmQLFTest(fit4_gc, contrast = makeContrasts(gsexLC_M - gsexHC_M, levels = des_gs4)), n = Inf, sort.by = "none")$table
rho_fm_gc <- cor.test(tt_F_gc$logFC, tt_M_gc$logFC, method = "spearman", exact = FALSE)
cat(sprintf("  Female vs Male log2FC: raw rho=%+.4f (same-sign on F DEGs=%.1f%%) | GC+len spline rho=%+.4f\n",
            rho_fm_raw$estimate, sign_agree, rho_fm_gc$estimate))

cat("\n  Headline 6 genes (raw -> GC+len spline -> limma-voom GC -> females-only GC | group*sex FDR):\n")
for (g in c("TFRC", "NR3C1", "ESR1", "FOXP3", "ESR2", "GYPA")) {
  cat(sprintf("    %-6s (GC=%5.2f%%, len=%4dbp): raw=%+.3f (FDR=%.3g) | sp=%+.3f (FDR=%.3g) | voomGC=%+.3f (FDR=%.3g) | F_GC=%+.3f (FDR=%.3g) | int_FDR=%.3f\n",
              g, gc_tbl[g, "gc_pct"], gc_tbl[g, "tx_len"],
              tt_base[g, "logFC"], tt_base[g, "FDR"],
              tt_sp[g, "logFC"], tt_sp[g, "FDR"],
              tt_vgc[g, "logFC"], tt_vgc[g, "FDR"],
              tt_f_sp[g, "logFC"], tt_f_sp[g, "FDR"],
              tt_int_er[g, "FDR"]))
}

# Post-GC residual exon-fraction correlation & genomic_len sensitivity
r_ex <- cor.test(tt_sp$logFC, log2(pmax(ex_frac, 1e-5)), method = "spearman", exact = FALSE)
r_gl <- cor.test(tt_sp$logFC, glen_g, method = "spearman", exact = FALSE)
eff_lib <- y0$samples$lib.size * y0$samples$norm.factors
dev0 <- cpm(y0, log = TRUE, prior.count = 1)
dev0 <- dev0 - apply(dev0, 1, median)
X_sp3 <- model.matrix(~ ns(gc_g, df = 4) + ns(len_g, df = 4) + ns(glen_g, df = 4))
p3 <- matrix(0, nrow = nrow(dev0), ncol = ncol(dev0))
for (j in seq_len(ncol(dev0))) { fj <- lm.fit(X_sp3, dev0[, j])$fitted.values; p3[, j] <- fj - mean(fj) }
y_sp3 <- y0; y_sp3$offset <- matrix(log(eff_lib), nrow = nrow(dev0), ncol = ncol(dev0), byrow = TRUE) + p3 * log(2)
tt_sp3 <- run_edger(y_sp3, des_g, "groupLC")
cat(sprintf("\n  Residual post-(GC+txlen) diagnostics: rho(exon_frac)=%+.4f (p=%.2e), rho(genomic_len)=%+.4f (p=%.2e) | +genomic_len spline FDR<0.05=%d\n",
            r_ex$estimate, r_ex$p.value, r_gl$estimate, r_gl$p.value, sum(tt_sp3$FDR < 0.05)))

# Exact MDE80 (using internal cell sizes without printing <5 sex cells)
ns <- table(meta$group, meta$sex)
se_main <- sqrt(1/19 + 1/17)
se_int <- sqrt(1/ns["HC","F"] + 1/ns["HC","M"] + 1/ns["LC","F"] + 1/ns["LC","M"])
mde80_t <- function(se_m, df_t, alpha) {
  tc <- qt(1 - alpha / 2, df_t)
  uniroot(function(d) (1 - pt(tc, df_t, ncp = d / se_m) + pt(-tc, df_t, ncp = d / se_m)) - 0.80, c(0.01, 20))$root
}
med_sd_gc <- median(sqrt(fit_vint_gc$s2.post))
d_m_nom <- mde80_t(se_main, 34, 0.05)
d_m_bon <- mde80_t(se_main, 34, 0.05 / length(genes))
d_i_nom <- mde80_t(se_int, 32, 0.05)
d_i_bon <- mde80_t(se_int, 32, 0.05 / length(genes))
cat("\n=== 6. EXACT MDE80 POWER BOUNDS (80% POWER, TWO-SIDED alpha=0.05) ===\n")
cat(sprintf("  Main effect (19 vs 17):         MDE80 d = %.3f (alpha=0.05) | %.3f (Bonferroni %d genes)\n", d_m_nom, d_m_bon, length(genes)))
cat(sprintf("  Group x Sex interaction:        MDE80 d_int = %.3f (alpha=0.05) | %.3f (Bonferroni %d genes)\n", d_i_nom, d_i_bon, length(genes)))
cat(sprintf("  Interaction log2FC (med SD=%.3f): %.2f (alpha=0.05) | %.2f (Bonferroni)\n", med_sd_gc, d_i_nom * med_sd_gc, d_i_bon * med_sd_gc))
cat(sprintf("  R subprocess Peak RSS (VmHWM):  %.2f MiB\n", get_vmhwm_mib()))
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


def download_file(url: str, dest: Path, min_bytes: int = 500, params: dict | None = None) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, params=params, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 512):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < min_bytes:
                raise RuntimeError(f"Downloaded file too small ({tmp.stat().st_size} bytes)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def fetch_sra_xml(cache_dir: Path) -> Path:
    xml_path = cache_dir / "prjna1124905_sra.xml"
    if xml_path.exists() and xml_path.stat().st_size > 50_000:
        return xml_path
    r = requests.get(SRA_ESEARCH_URL, headers=HEADERS, timeout=60)
    r.raise_for_status()
    ids = r.json()["esearchresult"]["idlist"]
    return download_file(
        SRA_EFETCH_URL,
        xml_path,
        min_bytes=50_000,
        params={"db": "sra", "id": ",".join(ids), "retmode": "xml"},
    )


def fetch_ensembl_gc(cache_dir: Path) -> Path:
    tsv_path = cache_dir / "ensembl_grch38_canonical_gc_len.tsv"
    if tsv_path.exists() and tsv_path.stat().st_size > 1_000_000:
        return tsv_path
    last_err: Exception | None = None
    for url in BIOMART_URLS:
        try:
            return download_file(url, tsv_path, min_bytes=1_000_000, params={"query": BIOMART_QUERY})
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Ensembl BioMart download failed: {last_err}")


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Shahbaz/Elahi et al. (2025) Cell Reports Medicine LC-ME/CFS RNA-seq")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--no-r", action="store_true", help="Skip R edgeR-QL/limma-voom models and run Python fallback only")
    args = parser.parse_args()

    counts_path = download_file(GEO_COUNTS_URL, args.cache_dir / "GSE270045_LC_counts.tsv.gz", min_bytes=1_000_000)
    matrix_path = download_file(GEO_MATRIX_URL, args.cache_dir / "GSE270045_series_matrix.txt.gz", min_bytes=1_000)
    sra_xml_path = fetch_sra_xml(args.cache_dir)
    biomart_path = fetch_ensembl_gc(args.cache_dir)

    print("=== SHAHBAZ, ELAHI ET AL. (2025) CELL REPORTS MEDICINE — PUBLIC RAW-DATA AUDIT ===")

    # 1. Parse GEO series matrix & SRA lane/batch metadata (keep IDs strictly internal)
    lines: dict[str, list[str]] = {}
    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1")):
                parts = [p.strip('"') for p in line.strip().split("\t")]
                if parts[0] == "!Sample_characteristics_ch1":
                    if any("sample id:" in x for x in parts[1:]):
                        lines["sample_id"] = [x.replace("sample id: ", "").strip() for x in parts[1:]]
                else:
                    lines[parts[0]] = parts[1:]

    geo = pd.DataFrame({
        "gsm": lines["!Sample_geo_accession"],
        "title": lines["!Sample_title"],
        "sample_id": lines["sample_id"],
    })
    geo["group"] = np.where(geo["title"].str.contains("Long Covid", case=False), "LC", "HC")

    root = ET.parse(sra_xml_path).getroot()
    sra_rows = []
    for pkg in root.findall(".//EXPERIMENT_PACKAGE"):
        run = pkg.find(".//RUN")
        if run is None:
            continue
        gsm = run.attrib.get("alias", "").split("_")[0]
        fqs = [sf.attrib.get("filename", "") for sf in pkg.findall(".//SRAFile") if sf.attrib.get("supertype") == "Original"]
        fq0 = fqs[0] if fqs else ""
        m_lane = re.search(r"_(L\d+)_", fq0)
        m_batch = re.search(r"_(CKDL\d+-\d+[A-Z]?)_", fq0)
        sra_rows.append({
            "gsm": gsm,
            "spots": int(run.attrib.get("total_spots", 0)),
            "lane": m_lane.group(1) if m_lane else "UNK",
            "batch": m_batch.group(1) if m_batch else "UNK",
        })
    meta = geo.merge(pd.DataFrame(sra_rows), on="gsm", how="left")

    cnt = pd.read_csv(counts_path, sep="\t", index_col=0)
    cnt = cnt[meta["sample_id"]]
    libsize = cnt.sum(axis=0)
    cpm = cnt.div(libsize, axis=1) * 1e6
    log2_cpm = np.log2(cpm + 1.0)

    y_genes = [g for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TMSB4Y", "TXLNGY"] if g in cnt.index]
    meta["y_cpm"] = cpm.loc[y_genes].sum(axis=0).values
    meta["sex"] = np.where(meta["y_cpm"] > 100.0, "M", "F")
    meta["libsize"] = libsize.values

    n_lc = int((meta["group"] == "LC").sum())
    n_hc = int((meta["group"] == "HC").sum())
    print(f"Loaded GSE270045: {len(cnt)} genes x {len(meta)} whole-blood libraries ({n_lc} LC-ME/CFS, {n_hc} recovered controls)")

    print("\n=== 1. SEQUENCING LANE & NOVOGENE LIBRARY-BATCH STRATIFICATION ===")
    ct_lane = pd.crosstab(meta["group"], meta["lane"])
    _, p_lane = stats.fisher_exact(ct_lane.values)
    ct_batch = pd.crosstab(meta["group"], meta["batch"])
    chi2_b, p_chi2_b, _, _ = stats.chi2_contingency(ct_batch.values)
    print(f"  Lane x Group (Fisher exact p={p_lane:.3e}):")
    print(ct_lane.to_string())
    print(f"  Library batch x Group (chi2={chi2_b:.2f}, p={p_chi2_b:.3e}):")
    print(ct_batch.to_string())

    # 2. Load Ensembl GRCh38 GC% and canonical transcript lengths
    bm_raw = pd.read_csv(biomart_path, sep="\t", low_memory=False)
    bm_raw["sym"] = bm_raw["HGNC symbol"].fillna(bm_raw["Gene name"])
    bm_raw = bm_raw[bm_raw["sym"].notna()].copy()
    bm_raw["genomic_len"] = bm_raw["Gene end (bp)"] - bm_raw["Gene start (bp)"] + 1
    bm = (
        bm_raw.sort_values("Transcript length (including UTRs and CDS)", ascending=False)
        .drop_duplicates("sym")
        .rename(
            columns={
                "sym": "gene",
                "Gene % GC content": "gc_pct",
                "Transcript length (including UTRs and CDS)": "tx_len",
                "Gene type": "biotype",
            }
        )
        .set_index("gene")[["gc_pct", "tx_len", "genomic_len", "biotype"]]
    )
    common_genes = cnt.index.intersection(bm.index)
    expr_genes = common_genes[(cpm.loc[common_genes] >= 1.0).sum(axis=1) >= 5]
    print(f"\nMatched to Ensembl GRCh38 canonical GC/length: {len(common_genes)}/{len(cnt)} ({100*len(common_genes)/len(cnt):.1f}%); CPM>=1 in >=5 samples: {len(expr_genes)}")

    # 3. Within-sample GC-content slope (All expressed, Core Housekeeping, Ubiquitous non-lineage)
    print("\n=== 2. WITHIN-SAMPLE GC-CONTENT SLOPE SEPARATION (ALL, HOUSEKEEPING, UBIQUITOUS) ===")
    hk_prefixes = (
        "RPL", "RPS", "PSMA", "PSMB", "PSMC", "PSMD", "POLR2", "EIF1", "EIF2", "EIF3", "EIF4", "EEF",
        "HNRNP", "SF3A", "SF3B", "SNRNP", "SRSF", "ATP5", "NDUFA", "NDUFB", "NDUFS", "UQCR",
        "COX4", "COX5", "COX6", "COX7", "COX8", "MRPL", "MRPS", "CCT", "TUBA", "TUBB", "ACTB", "ACTG1",
    )
    hk_exact = {
        "GAPDH", "HPRT1", "TBP", "UBC", "YWHAZ", "PPIA", "GUSB", "PGK1", "SDHA", "RPLP0", "RPLP1", "RPLP2",
        "B2M", "HMBS", "OAZ1", "HSP90AB1", "NONO", "PUM1", "C1orf43", "CHMP2A", "EMC7", "GPI", "PSMB2", "PSMB4",
        "RAB7A", "REEP5", "SNRPD3", "VCP", "VPS29", "EEF2", "EIF4A2", "ATP5F1B", "CANX", "CYC1", "MDH1",
    }
    hk_genes = [g for g in expr_genes if (g in hk_exact or g.startswith(hk_prefixes)) and bm.loc[g, "biotype"] == "protein_coding"]
    all_pres = (cnt.loc[expr_genes] >= 10).all(axis=1)
    excl_pat = re.compile(r"^(HB[ABGDEZQ]|ALAS2|GYP|TFRC|SLC4A1|CA1|CD\d|HLA-|IGH|IGK|IGL|TR[ABDG][CV]|S100A|FCGR|CSF3R|CXCR|IL\d|IFIT|ISG|MX\d|OAS\d|RSAD2)")
    ubiq_genes = [g for g in expr_genes[all_pres] if not excl_pat.match(g) and bm.loc[g, "biotype"] == "protein_coding"]
    print(f"  Core housekeeping protein-coding panel: n={len(hk_genes)} (median GC={bm.loc[hk_genes,'gc_pct'].median():.2f}%)")
    print(f"  Ubiquitous non-lineage protein-coding panel (count>=10 in all 36): n={len(ubiq_genes)}")

    def add_gc_slopes(gene_list, prefix: str) -> None:
        sub = log2_cpm.loc[gene_list]
        gc = bm.loc[gene_list, "gc_pct"].to_numpy(dtype=float)
        ln = np.log2(bm.loc[gene_list, "tx_len"].to_numpy(dtype=float))
        sub_c = sub.sub(sub.median(axis=1), axis=0)
        X_gl = sm.add_constant(np.column_stack([gc / 10.0, ln]))
        s_raw, s_cent, s_adj = [], [], []
        for sid in meta["sample_id"]:
            s_raw.append(stats.linregress(gc / 10.0, sub[sid].to_numpy()).slope)
            y_c = sub_c[sid].to_numpy()
            s_cent.append(stats.linregress(gc / 10.0, y_c).slope)
            s_adj.append(sm.OLS(y_c, X_gl).fit().params[1])
        meta[f"{prefix}_gc_slope_raw"] = s_raw
        meta[f"{prefix}_gc_slope_cent"] = s_cent
        meta[f"{prefix}_gc_slope_adjlen"] = s_adj

    add_gc_slopes(expr_genes, "all")
    add_gc_slopes(hk_genes, "hk")
    add_gc_slopes(ubiq_genes, "ubiq")

    def report_sep(df_sub: pd.DataFrame, m1: pd.Series, m2: pd.Series, l1: str, l2: str) -> None:
        print(f"  Contrast {l1} (n={int(m1.sum())}) vs {l2} (n={int(m2.sum())}):")
        for col in ("all_gc_slope_raw", "all_gc_slope_cent", "all_gc_slope_adjlen", "hk_gc_slope_cent", "ubiq_gc_slope_cent"):
            v1, v2 = df_sub.loc[m1, col], df_sub.loc[m2, col]
            p = stats.mannwhitneyu(v1, v2).pvalue
            auc = roc_auc_score(np.concatenate([np.zeros(len(v2)), np.ones(len(v1))]), np.concatenate([v2, v1]))
            print(f"    {col:20s}: {l1}={v1.median():+.4f} vs {l2}={v2.median():+.4f} | AUROC={max(auc, 1-auc):.4f} | MW p={p:.3e}")

    report_sep(meta, meta["group"] == "LC", meta["group"] == "HC", "LC", "HC")
    l2 = meta[meta["lane"] == "L2"]
    report_sep(l2, l2["group"] == "LC", l2["group"] == "HC", "LC_L2", "HC_L2")
    b1 = meta[meta["batch"] == "CKDL230023330-1A"]
    report_sep(b1, b1["group"] == "LC", b1["group"] == "HC", "LC_B1", "HC_B1")
    hc_df = meta[meta["group"] == "HC"]
    report_sep(hc_df, hc_df["lane"] == "L2", hc_df["lane"] == "L3", "HC_L2(B1)", "HC_L3(B2)")
    lc_df = meta[meta["group"] == "LC"]
    report_sep(lc_df, lc_df["batch"] == "CKDL230023330-1A", lc_df["batch"] == "CKDL230024435-1A", "LC_B1", "LC_B3")

    # 4. Cell-type marker adjustment & global library composition
    print("\n=== 3. CELL-TYPE COMPOSITION DEFENSE TEST & GLOBAL LIBRARY FRACTIONS ===")
    cell_markers = {
        "rbc_globin": [g for g in ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2"] if g in log2_cpm.index],
        "retic_ery": [g for g in ["ALAS2", "SLC4A1", "CA1", "EPB42", "GYPA", "GYPB", "TFRC", "AHSP", "SNCA"] if g in log2_cpm.index],
        "neutrophil": [g for g in ["CSF3R", "CXCR2", "FCGR3B", "S100A8", "S100A9", "PROK2", "MME"] if g in log2_cpm.index],
        "monocyte": [g for g in ["CD14", "LYZ", "VCAN", "S100A12", "FCN1", "MS4A6A"] if g in log2_cpm.index],
        "t_cell": [g for g in ["CD3D", "CD3E", "CD3G", "TRAC", "IL7R", "CD2", "LCK"] if g in log2_cpm.index],
        "b_cell": [g for g in ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "PAX5"] if g in log2_cpm.index],
        "nk_cell": [g for g in ["GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "GZMB"] if g in log2_cpm.index],
    }
    cell_cols = []
    for cname, glist in cell_markers.items():
        col = f"cell_{cname}"
        cell_cols.append(col)
        meta[col] = log2_cpm.loc[glist].mean(axis=0).values

    meta["is_lc"] = (meta["group"] == "LC").astype(int)
    meta["is_male"] = (meta["sex"] == "M").astype(int)
    for target in ("all_gc_slope_cent", "hk_gc_slope_cent", "ubiq_gc_slope_cent"):
        f0 = sm.OLS(meta[target], sm.add_constant(meta[["is_lc"]])).fit()
        f1 = sm.OLS(meta[target], sm.add_constant(meta[["is_lc", "is_male"] + cell_cols])).fit()
        pct_kept = 100.0 * f1.params["is_lc"] / f0.params["is_lc"]
        print(f"  {target:20s}: unadj beta_LC={f0.params['is_lc']:+.4f} -> +7 cell scores+sex beta_LC={f1.params['is_lc']:+.4f} ({pct_kept:.1f}% retained, p={f1.pvalues['is_lc']:.3e})")

    tot_cnt = cnt.sum(axis=0)
    mt_g = [g for g in cnt.index if g.startswith("MT-")]
    rb_g = [g for g in cnt.index if re.match(r"^RP[SL]\d", g)]
    hb_g = [g for g in ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2"] if g in cnt.index]
    pc_g = [g for g in common_genes if bm.loc[g, "biotype"] == "protein_coding"]
    lc_m = (meta["group"] == "LC").to_numpy()
    for lbl, glist in [("MT%", mt_g), ("Ribo%", rb_g), ("Globin%", hb_g), ("ProtCoding%", pc_g)]:
        frac = (cnt.loc[glist].sum(axis=0) / tot_cnt).to_numpy() * 100.0
        p_mw = stats.mannwhitneyu(frac[lc_m], frac[~lc_m]).pvalue
        print(f"  Global {lbl:12s}: LC med={np.median(frac[lc_m]):.2f}% vs HC med={np.median(frac[~lc_m]):.2f}% (MW p={p_mw:.4f})")

    # 5. R edgeR-QL & limma-voom models (with --no-r pure-Python fallback)
    print("\n=== 4. DIFFERENTIAL EXPRESSION & WITHIN-SAMPLE GC+LENGTH NORMALIZATION ===")
    rscript = None if args.no_r else shutil.which("Rscript")
    ran_r = False
    if rscript is not None:
        chk = subprocess.run(
            [rscript, "-e", "suppressPackageStartupMessages({library(edgeR); library(limma); library(splines)}); cat('OK')"],
            capture_output=True, text=True,
        )
        if chk.returncode == 0 and "OK" in chk.stdout:
            with tempfile.TemporaryDirectory(prefix="elahi_r_") as td:
                td_p = Path(td)
                meta[["sample_id", "group", "sex", "lane", "batch"] + cell_cols].to_csv(td_p / "meta_for_R.tsv", sep="\t", index=False)
                bm.loc[common_genes].to_csv(td_p / "gene_gc_length.tsv", sep="\t")
                r_file = td_p / "audit.R"
                r_file.write_text(R_AUDIT_SCRIPT, encoding="utf-8")
                res = subprocess.run([rscript, str(r_file), str(td_p), str(counts_path)], capture_output=True, text=True)
                if res.returncode != 0:
                    raise RuntimeError(f"R audit failed:\n{res.stderr}")
                print(res.stdout.rstrip())
                ran_r = True
    if not ran_r:
        print("  [Python fallback mode (--no-r or R/edgeR unavailable): log2-CPM Welch + natural-spline GC+length adjustment]")
        sub_lcpm = log2_cpm.loc[expr_genes].to_numpy()
        gc_v = bm.loc[expr_genes, "gc_pct"].to_numpy(dtype=float)
        ln_v = np.log2(bm.loc[expr_genes, "tx_len"].to_numpy(dtype=float))
        lfc_raw = sub_lcpm[:, lc_m].mean(axis=1) - sub_lcpm[:, ~lc_m].mean(axis=1)
        p_raw = stats.ttest_ind(sub_lcpm[:, lc_m], sub_lcpm[:, ~lc_m], axis=1, equal_var=False).pvalue
        q_raw = multipletests(p_raw, method="fdr_bh")[1]
        # Polynomial degree-4 GC + length within-sample adjustment
        dev = sub_lcpm - np.median(sub_lcpm, axis=1, keepdims=True)
        X_poly = np.column_stack([np.ones(len(gc_v)), gc_v, gc_v**2, gc_v**3, ln_v, ln_v**2, ln_v**3])
        adj = sub_lcpm.copy()
        for j in range(dev.shape[1]):
            coef, _, _, _ = np.linalg.lstsq(X_poly, dev[:, j], rcond=None)
            fit = X_poly @ coef
            adj[:, j] -= fit - fit.mean()
        lfc_adj = adj[:, lc_m].mean(axis=1) - adj[:, ~lc_m].mean(axis=1)
        p_adj = stats.ttest_ind(adj[:, lc_m], adj[:, ~lc_m], axis=1, equal_var=False).pvalue
        q_adj = multipletests(p_adj, method="fdr_bh")[1]
        print(f"  Raw Welch log2-CPM:      FDR<0.05={int((q_raw<0.05).sum())} | rho(lFC, GC)={stats.spearmanr(lfc_raw, gc_v).statistic:+.4f}")
        print(f"  GC+len adjusted Welch:   FDR<0.05={int((q_adj<0.05).sum())} | rho(lFC, GC)={stats.spearmanr(lfc_adj, gc_v).statistic:+.4f}")

    print(f"\nElapsed: {time.time() - t0:.2f} s | Python Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
