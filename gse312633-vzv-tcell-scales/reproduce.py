#!/usr/bin/env python3
"""
Standalone public raw-data audit of Carroll, Raman, Visvabharathy et al.,
PLOS Pathogens (Jul 30, 2026, PMC13441075, PMID 42531297,
DOI 10.1371/journal.ppat.1013860) on NCBI GEO GSE312633
(32 matched Pre-COVID and Post-COVID VZV-stimulated CD4+ memory T-cell RNA-seq
libraries from 16 donors).

Independently recomputes from the public Salmon count matrix:
  1. Library-size balance, aggregate biological sex concordance (16/16 pairs),
     and polymorphic donor-pairing verification (zero sample or pair IDs printed).
  2. Data-driven detection of one contaminated post-COVID library carrying an
     opposite-sex Y-chromosome jump and 36 spiked non-T-cell genes (4,127-66,365
     counts) that drives spurious hits in unpaired edgeR and robust limma-voom.
  3. Standard paired t-test, paired Wilcoxon, unpaired Welch, delta-library-size
     adjusted paired OLS, and (when R with edgeR + limma is installed) paired
     edgeR QL / LRT and limma-voom / limma-trend on all 16 pairs and on the 15
     clean pairs excluding the contaminated library.
  4. Direct check of all 10 named headline genes from Figure 2 / Results /
     Discussion plus all 13 mitochondrial-encoded OXPHOS genes.
  5. Exact mechanistic audit of the SCALES noise-PC projection (PC25-31 and
     label-selected top-6 PCs) against 10,000 within-pair sign-flip permutations
     for R^2, 200 within-pair sign-flip nulls for projected DEGs, 20 pure
     Gaussian noise matrices, protein-coding-only PC22-23 loading dissection
     (_PAR_Y / PAR1-2 / snRNA / rRNA), and global multivariate paired shift.

Zero hardcoded outputs; zero sample, donor, pair-number, or GSM IDs printed.

Usage:
  OMP_NUM_THREADS=1 python gse312633-vzv-tcell-scales/reproduce.py
  OMP_NUM_THREADS=1 python gse312633-vzv-tcell-scales/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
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
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

GEO_COUNTS_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312633/suppl/"
    "GSE312633_salmon_counts.csv.gz"
)
HGNC_URLS = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/hgnc_complete_set.txt",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "gse312633-vzv-tcell-scales"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_file(urls: tuple[str, ...], dest: Path, override: Path | None, min_bytes: int = 1000) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided local file does not exist: {override}")
        return override
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for url in urls:
        for attempt in range(3):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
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
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def has_r_edger_limma() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "quit(status=ifelse(requireNamespace('edgeR',quietly=TRUE)&&requireNamespace('limma',quietly=TRUE),0,1))"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc.returncode == 0


def run_r_edger_limma(counts_path: Path, drop_pair_idx: int) -> pd.DataFrame:
    """Run paired edgeR QL/LRT, unpaired edgeR QL, limma-voom, and limma-trend on all 16 pairs and 15 clean pairs."""
    with tempfile.TemporaryDirectory() as td:
        out_tsv = Path(td) / "r_de_summary.tsv"
        r_drop = drop_pair_idx + 1  # 1-based pair index in R (never printed)
        r_code = f"""
suppressPackageStartupMessages({{ library(edgeR); library(limma) }})
raw <- read.csv(gzfile("{counts_path}"), check.names = FALSE, stringsAsFactors = FALSE)
mat <- as.matrix(raw[, -1])
rownames(mat) <- raw$Gene

run_suite <- function(m, n_pairs, label, filter_mode) {{
  donor <- factor(c(paste0("D", seq_len(n_pairs)), paste0("D", seq_len(n_pairs))))
  cond <- factor(c(rep("Pre", n_pairs), rep("Post", n_pairs)), levels = c("Pre", "Post"))
  des_p <- model.matrix(~ donor + cond)
  des_u <- model.matrix(~ cond)
  y0 <- DGEList(counts = m, group = cond)
  if (filter_mode == "filterByExpr") {{
    keep <- filterByExpr(y0, design = des_p)
  }} else {{
    keep <- rowSums(m >= 10) >= 8
  }}
  y <- y0[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  y_p <- estimateDisp(y, des_p, robust = TRUE)
  fit_ql <- glmQLFit(y_p, des_p, robust = TRUE)
  tab_ql <- topTags(glmQLFTest(fit_ql, coef = "condPost"), n = Inf, sort.by = "none")$table

  tab_lrt <- topTags(glmLRT(glmFit(y_p, des_p), coef = "condPost"), n = Inf, sort.by = "none")$table

  y_u <- estimateDisp(y, des_u, robust = TRUE)
  tab_qlu <- topTags(glmQLFTest(glmQLFit(y_u, des_u, robust = TRUE), coef = "condPost"), n = Inf, sort.by = "none")$table

  v <- voom(y, des_p, plot = FALSE)
  tab_v <- topTable(eBayes(lmFit(v, des_p), robust = TRUE), coef = "condPost", number = Inf, sort.by = "none")

  lcpm <- cpm(y, log = TRUE, prior.count = 1)
  tab_tr <- topTable(eBayes(lmFit(lcpm, des_p), trend = TRUE, robust = TRUE), coef = "condPost", number = Inf, sort.by = "none")

  data.frame(
    subset = label, filter = filter_mode, n_genes = nrow(tab_ql),
    method = c("edgeR_QL_paired", "edgeR_LRT_paired", "edgeR_QL_unpaired", "limma_voom_paired", "limma_trend_paired"),
    fdr05 = c(sum(tab_ql$FDR < 0.05), sum(tab_lrt$FDR < 0.05), sum(tab_qlu$FDR < 0.05),
              sum(tab_v$adj.P.Val < 0.05), sum(tab_tr$adj.P.Val < 0.05)),
    fdr10 = c(sum(tab_ql$FDR < 0.10), sum(tab_lrt$FDR < 0.10), sum(tab_qlu$FDR < 0.10),
              sum(tab_v$adj.P.Val < 0.10), sum(tab_tr$adj.P.Val < 0.10)),
    min_fdr = c(min(tab_ql$FDR), min(tab_lrt$FDR), min(tab_qlu$FDR),
                min(tab_v$adj.P.Val), min(tab_tr$adj.P.Val)),
    frac_p05 = c(mean(tab_ql$PValue < 0.05), mean(tab_lrt$PValue < 0.05), mean(tab_qlu$PValue < 0.05),
                 mean(tab_v$P.Value < 0.05), mean(tab_tr$P.Value < 0.05))
  )
}}

res1 <- run_suite(mat, 16, "all_16_pairs", "filterByExpr")
res2 <- run_suite(mat, 16, "all_16_pairs", "cnt10_in_8")
keep_cols <- setdiff(seq_len(32), c({r_drop}, 16 + {r_drop}))
res3 <- run_suite(mat[, keep_cols, drop = FALSE], 15, "clean_15_pairs", "filterByExpr")
res4 <- run_suite(mat[, keep_cols, drop = FALSE], 15, "clean_15_pairs", "cnt10_in_8")
write.table(rbind(res1, res2, res3, res4), "{out_tsv}", sep = "\\t", quote = FALSE, row.names = FALSE)
"""
        r_script = Path(td) / "run_de.R"
        r_script.write_text(r_code, encoding="utf-8")
        subprocess.run(["Rscript", str(r_script)], check=True)
        return pd.read_csv(out_tsv, sep="\t")


def count_proj_degs(
    U_mat: np.ndarray,
    s_vec: np.ndarray,
    V_mat: np.ndarray,
    pc_idxs: np.ndarray,
    y_vec: np.ndarray,
    bonf_alpha: float = 0.05,
) -> tuple[int, int, int, float]:
    W = (U_mat[:, pc_idxs] * s_vec[pc_idxs][None, :]) @ V_mat[pc_idxs, :]
    grp1 = W[:, y_vec > 0]
    grp0 = W[:, y_vec < 0]
    diff_mean = grp1.mean(axis=1) - grp0.mean(axis=1)
    v1 = grp1.var(axis=1, ddof=1)
    v0 = grp0.var(axis=1, ddof=1)
    se = np.sqrt((v1 + v0) / grp1.shape[1] + 1e-30)
    t_u = diff_mean / se
    p_u = 2.0 * stats.t.sf(np.abs(t_u), df=W.shape[1] - 2)
    n_g = W.shape[0]
    n_bonf = int((p_u * n_g < bonf_alpha).sum())
    n_fdr = int((multipletests(p_u, method="fdr_bh")[1] < 0.05).sum())
    n_bonf_lfc1 = int(((p_u * n_g < bonf_alpha) & (np.abs(diff_mean) > 1.0)).sum())
    return n_bonf, n_fdr, n_bonf_lfc1, float(np.median(np.abs(t_u)))


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit GSE312633 VZV CD4+ memory T-cell RNA-seq & SCALES projection.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached public downloads.")
    parser.add_argument("--counts", type=Path, default=None, help="Optional local GSE312633_salmon_counts.csv.gz.")
    parser.add_argument("--hgnc", type=Path, default=None, help="Optional local hgnc_complete_set.txt.")
    parser.add_argument("--no-r", action="store_true", help="Skip optional R edgeR/limma-voom verification.")
    args = parser.parse_args()

    counts_path = fetch_file((GEO_COUNTS_URL,), args.cache_dir / "GSE312633_salmon_counts.csv.gz", args.counts, min_bytes=500_000)
    hgnc_path = fetch_file(HGNC_URLS, args.cache_dir / "hgnc_complete_set.txt", args.hgnc, min_bytes=1_000_000)

    df = pd.read_csv(counts_path)
    hgnc = pd.read_csv(hgnc_path, sep="\t", usecols=["symbol", "ensembl_gene_id", "locus_group"], low_memory=False)
    hgnc = hgnc.dropna(subset=["ensembl_gene_id", "symbol"])
    ens2sym = dict(zip(hgnc["ensembl_gene_id"], hgnc["symbol"]))
    ens2grp = dict(zip(hgnc["ensembl_gene_id"], hgnc["locus_group"]))

    df["ens_base"] = df["Gene"].str.replace(r"\.\d+(_PAR_Y)?$", "", regex=True)
    df["is_par_y"] = df["Gene"].str.contains("_PAR_Y", regex=False)
    df["symbol"] = df["ens_base"].map(ens2sym).fillna("")
    df["locus_group"] = df["ens_base"].map(ens2grp).fillna("")

    pre_cols = [f"Pre{i}" for i in range(1, 17)]
    post_cols = [f"Post{i}" for i in range(1, 17)]
    sample_cols = pre_cols + post_cols
    if list(df.columns[1:33]) != sample_cols:
        raise RuntimeError("Unexpected column layout in GSE312633_salmon_counts.csv.gz")

    counts = df[sample_cols].to_numpy(dtype=np.float64)
    lib_sizes = counts.sum(axis=0)
    pre_lib, post_lib = lib_sizes[:16], lib_sizes[16:]
    t_lib, p_lib = stats.ttest_rel(post_lib, pre_lib)
    _, pw_lib = stats.wilcoxon(post_lib - pre_lib)

    cpm = counts / lib_sizes[None, :] * 1e6
    logcpm = np.log2(cpm + 1.0)

    print("=== 1. GSE312633 MATRIX, LIBRARY DEPTH & AGGREGATE DONOR PAIRING ===")
    print(f"Genes in matrix: {counts.shape[0]:,} | Libraries: 32 (16 matched Pre/Post pairs)")
    print(f"Library depth: Pre mean {pre_lib.mean()/1e6:.2f}M vs Post mean {post_lib.mean()/1e6:.2f}M (paired t={t_lib:.3f}, p={p_lib:.4f}; Wilcoxon p={pw_lib:.4f})")

    # Aggregate biological sex concordance (no individual IDs printed)
    def gene_row(sym: str) -> np.ndarray:
        idx = np.where((df["symbol"].values == sym) & (~df["is_par_y"].values))[0]
        return logcpm[idx[0], :]

    xist = gene_row("XIST")
    ychr_mean = np.mean([gene_row(g) for g in ("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY")], axis=0)
    # Primary biological sex from XIST vs chrY contrast (5 libraries carry low-level cross-sex index-hop bleed)
    primary_sex = np.where(xist > ychr_mean, "F", "M")
    pre_sex, post_sex = primary_sex[:16], primary_sex[16:]
    sex_matches = int((pre_sex == post_sex).sum())
    n_bleed = int((((primary_sex == "F") & (ychr_mean >= 1.0)) | ((primary_sex == "M") & (xist >= 2.0))).sum())
    print(f"Primary biological sex concordance: {sex_matches}/16 pairs match ({int((pre_sex=='F').sum())} female, {int((pre_sex=='M').sum())} male; {n_bleed} libraries show low-level opposite-sex index-hop bleed)")

    # Polymorphic donor-identity correlations (aggregate only)
    for g in ("GSTM1", "ERAP2", "XIST"):
        v = gene_row(g)
        r_pair = stats.pearsonr(v[:16], v[16:])[0]
        print(f"  Paired donor-fingerprint correlation ({g}): r = {r_pair:.3f}")

    keep_cpm1_8 = (cpm >= 1.0).sum(axis=1) >= 8
    keep_cnt10_8 = (counts >= 10.0).sum(axis=1) >= 8
    hla_mask = df["symbol"].str.startswith("HLA-") & (~df["is_par_y"]) & keep_cpm1_8
    M_hla = logcpm[hla_mask, :]
    Mz_hla = (M_hla - M_hla.mean(axis=1, keepdims=True)) / (M_hla.std(axis=1, keepdims=True) + 1e-12)
    corr_hla = np.corrcoef(Mz_hla[:, :16].T, Mz_hla[:, 16:].T)[:16, 16:]
    nn_pre = sum(int(np.argmax(corr_hla[i, :]) == i) for i in range(16))
    nn_post = sum(int(np.argmax(corr_hla[:, j]) == j) for j in range(16))
    print(f"  {int(hla_mask.sum())}-gene HLA nearest-neighbor self-match: Pre->Post {nn_pre}/16, Post->Pre {nn_post}/16 (diag mean r={np.diag(corr_hla).mean():.3f} vs off-diag {corr_hla[~np.eye(16, dtype=bool)].mean():.3f})")

    # 2. Data-driven contaminated library audit (never printing any pair/sample ID)
    print("\n=== 2. SINGLE CONTAMINATED POST-COVID LIBRARY AUDIT (AGGREGATE, NO SAMPLE IDS) ===")
    spike_counts_per_lib = np.zeros(32, dtype=int)
    for j in range(32):
        others = np.delete(counts, j, axis=1)
        other_med = np.median(others, axis=1)
        spike_counts_per_lib[j] = int(((counts[:, j] > 4000.0) & (other_med < 20.0)).sum())
    contam_libs = np.where(spike_counts_per_lib >= 10)[0]
    contam_idx = int(np.argmax(spike_counts_per_lib))
    contam_pair_idx = contam_idx - 16 if contam_idx >= 16 else contam_idx
    others_c = np.delete(counts, contam_idx, axis=1)
    other_med_c = np.median(others_c, axis=1)
    spiked_4k = np.where((counts[:, contam_idx] > 4000.0) & (other_med_c < 20.0))[0]
    spiked_500 = np.where((counts[:, contam_idx] > 500.0) & (other_med_c < 20.0))[0]
    rps4y1 = gene_row("RPS4Y1")
    is_post_lib = contam_idx >= 16
    print(f"Libraries with >=10 spiked non-T-cell genes (>4,000 raw counts, median <20 in other 31): {len(contam_libs)} (in {'Post-COVID' if is_post_lib else 'Pre-COVID'}, {lib_sizes[contam_idx]/1e6:.2f}M reads)")
    print(f"  Spiked non-T-cell genes in contaminated library: {len(spiked_500)} genes >500 counts (top {len(spiked_4k)} genes at {int(counts[spiked_4k, contam_idx].min()):,}–{int(counts[spiked_4k, contam_idx].max()):,} raw counts)")
    print(f"  Opposite-sex male RPS4Y1 jump in this female donor: Pre {rps4y1[contam_pair_idx]:.2f} -> Post {rps4y1[16 + contam_pair_idx]:.2f} log2(CPM+1)")

    # 3. Standard paired & unpaired DE (pure Python)
    print("\n=== 3. STANDARD PAIRED & UNPAIRED DIFFERENTIAL EXPRESSION (PURE PYTHON) ===")
    for label, mask in (("Count>=10_in_>=8", keep_cnt10_8), ("CPM>=1_in_>=8", keep_cpm1_8)):
        Y = logcpm[mask, :]
        preY, postY = Y[:, :16], Y[:, 16:]
        diff = postY - preY
        _, p_p = stats.ttest_rel(postY, preY, axis=1)
        q_p = multipletests(p_p, method="fdr_bh")[1]
        p_w = np.array([stats.wilcoxon(diff[i]).pvalue if np.any(diff[i] != 0) else 1.0 for i in range(Y.shape[0])])
        q_w = multipletests(p_w, method="fdr_bh")[1]
        _, p_u = stats.ttest_ind(postY, preY, axis=1, equal_var=False)
        q_u = multipletests(p_u, method="fdr_bh")[1]
        lam = float(np.median(stats.chi2.isf(np.clip(p_p, 1e-300, 1.0), df=1)) / stats.chi2.ppf(0.5, df=1))
        print(f"  [{label}, n={Y.shape[0]:,}] Paired t FDR<0.05: {int((q_p<0.05).sum())} (min q={q_p.min():.4f}, frac p<0.05={(p_p<0.05).mean():.4f}, lambda={lam:.3f}) | Wilcoxon: {int((q_w<0.05).sum())} (min q={q_w.min():.4f}) | Unpaired Welch: {int((q_u<0.05).sum())} (min q={q_u.min():.4f})")

    # Delta-library-size-adjusted paired OLS & 15 clean pairs
    Y_main = logcpm[keep_cpm1_8, :]
    D = Y_main[:, 16:] - Y_main[:, :16]
    d_lib = np.log2(post_lib / pre_lib)
    X_des = np.column_stack([np.ones(16), d_lib])
    betas, _, _, _ = np.linalg.lstsq(X_des, D.T, rcond=None)
    resid = D.T - X_des @ betas
    s2 = np.sum(resid ** 2, axis=0) / 14.0
    t_libadj = betas[0] / np.sqrt(s2 * np.linalg.inv(X_des.T @ X_des)[0, 0] + 1e-30)
    p_libadj = 2.0 * stats.t.sf(np.abs(t_libadj), df=14)
    q_libadj = multipletests(p_libadj, method="fdr_bh")[1]
    keep15 = [i for i in range(16) if i != contam_pair_idx]
    _, p15 = stats.ttest_rel(Y_main[:, [16 + i for i in keep15]], Y_main[:, keep15], axis=1)
    q15 = multipletests(p15, method="fdr_bh")[1]
    print(f"  Delta-libsize-adjusted paired OLS (n={Y_main.shape[0]:,}): FDR<0.05 = {int((q_libadj<0.05).sum())} (min q={q_libadj.min():.4f})")
    print(f"  Clean 15 pairs excluding contaminated library (n={Y_main.shape[0]:,}): paired t FDR<0.05 = {int((q15<0.05).sum())} (min q={q15.min():.4f}, frac p<0.05={(p15<0.05).mean():.4f})")

    if not args.no_r and has_r_edger_limma():
        print("\n=== 4. OPTIONAL EXACT R edgeR QL & limma-voom VERIFICATION (16 vs 15 CLEAN PAIRS) ===")
        r_df = run_r_edger_limma(counts_path, contam_pair_idx)
        print(r_df.to_string(index=False))
    else:
        print("\n=== 4. OPTIONAL R edgeR/limma-voom SKIPPED (R/edgeR/limma unavailable or --no-r) ===")

    # 5. Headline genes & 13 MT-OXPHOS genes
    print("\n=== 5. NAMED HEADLINE GENES & 13 MT-OXPHOS GENES (PAIRED RAW log2(CPM+1)) ===")
    _, p_main = stats.ttest_rel(Y_main[:, 16:], Y_main[:, :16], axis=1)
    q_main = multipletests(p_main, method="fdr_bh")[1]
    q_lookup = dict(zip(df.loc[keep_cpm1_8, "ens_base"].values, q_main))
    targets = [
        ("SLC5A3", "Down_claimed"), ("TCF7", "Down_claimed"), ("LY6E", "Down_claimed"),
        ("ERAP2", "Down_claimed"), ("IL2RA", "Down_claimed"), ("IL2RB", "Down_claimed"),
        ("MX1", "Up_claimed"), ("CISH", "Up_claimed"), ("MT-ND5", "Up_claimed"), ("MAN1C1", "Up_claimed"),
    ]
    opp_count = 0
    for sym, role in targets:
        idx = np.where((df["symbol"].values == sym) & (~df["is_par_y"].values))[0][0]
        d = logcpm[idx, 16:] - logcpm[idx, :16]
        _, pv = stats.ttest_rel(logcpm[idx, 16:], logcpm[idx, :16])
        qv = q_lookup.get(df["ens_base"].iloc[idx], np.nan)
        diff_m = float(d.mean())
        is_opp = (role.startswith("Down") and diff_m > 0) or (role.startswith("Up") and diff_m < 0)
        if is_opp:
            opp_count += 1
        tag = " [OPPOSITE SIGN]" if is_opp else ""
        print(f"  {sym:8s} ({role:12s}): paired diff={diff_m:+.3f}, pairs Post>Pre={int((d>0).sum()):2d}/16, paired p={pv:.4f}, BH q={qv:.4f}{tag}")
    mt_genes = ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
                "MT-CYB", "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8"]
    mt_diffs, mt_qs = [], []
    for sym in mt_genes:
        idx = np.where((df["symbol"].values == sym) & (~df["is_par_y"].values))[0][0]
        mt_diffs.append(float((logcpm[idx, 16:] - logcpm[idx, :16]).mean()))
        mt_qs.append(q_lookup.get(df["ens_base"].iloc[idx], np.nan))
    print(f"  Opposite-sign headline genes: {opp_count}/10 | 13 MT-OXPHOS genes: {sum(x < 0 for x in mt_diffs)}/13 slightly negative, min BH q={min(mt_qs):.4f}")

    # 6. SCALES circular projection & adversarial permutation tests
    print("\n=== 6. SCALES NOISE-PC PROJECTION & ADVERSARIAL NULL AUDIT ===")
    Xc = Y_main - Y_main.mean(axis=1, keepdims=True)
    U, s, Vt = np.linalg.svd(Xc, full_matrices=False)
    U31, s31, V31 = U[:, :31], s[:31], Vt[:31, :]
    var_exp = (s31 ** 2) / np.sum(s31 ** 2)
    y = np.array([-1.0] * 16 + [1.0] * 16)
    y_norm = y / np.linalg.norm(y)

    # Between-donor vs within-donor decomposition
    within_fracs = np.array([float(2.0 * np.sum((0.5 * (V31[k, 16:] - V31[k, :16])) ** 2)) for k in range(31)])
    r2_all = (V31 @ y_norm) ** 2
    r2_pc25_31 = float(r2_all[24:31].sum())
    var_pc25_31 = float(var_exp[24:31].sum())

    # Variance of PC25-31 on Count>=10_in_>=8 as well for exact cross-check
    Xc_cnt = logcpm[keep_cnt10_8, :] - logcpm[keep_cnt10_8, :].mean(axis=1, keepdims=True)
    _, s_cnt, _ = np.linalg.svd(Xc_cnt, full_matrices=False)
    var_pc25_31_cnt = float((s_cnt[24:31] ** 2).sum() / (s_cnt[:31] ** 2).sum())

    print(f"Variance explained by PC25-31: {var_pc25_31*100:.2f}% (CPM>=1 filter, n={Y_main.shape[0]:,}) / {var_pc25_31_cnt*100:.2f}% (Count>=10 filter, n={int(keep_cnt10_8.sum()):,})")
    print(f"Mean within-donor fraction: PC1-15 = {within_fracs[:15].mean()*100:.1f}% (between-donor {(1-within_fracs[:15].mean())*100:.1f}%) vs PC16-31 = {within_fracs[15:].mean()*100:.1f}%")

    idx_25_31 = np.arange(24, 31)
    idx_top6 = np.argsort(r2_all)[-6:]
    b_25_31, f_25_31, _, _ = count_proj_degs(U31, s31, V31, idx_25_31, y)
    b_top6, f_top6, _, _ = count_proj_degs(U31, s31, V31, idx_top6, y)
    print(f"Real GSE312633 projected DEGs: Fixed PC25-31 = {b_25_31} Bonf ({f_25_31} FDR) | Label-selected Top-6 PCs {sorted((idx_top6+1).tolist())} = {b_top6} Bonf ({f_top6} FDR)")

    rng = np.random.default_rng(20260730)
    signs = rng.choice([-1.0, 1.0], size=(10000, 16))
    Y_perm = np.concatenate([-signs, signs], axis=1) / np.sqrt(32.0)
    R2_perm = (Y_perm @ V31.T) ** 2
    r2_perm_25_31 = R2_perm[:, 24:31].sum(axis=1)
    p_emp_25_31 = float((np.sum(r2_perm_25_31 >= r2_pc25_31) + 1) / 10001)
    print(f"Fixed PC25-31 R^2 vs 10,000 sign-flip nulls: obs={r2_pc25_31:.4f} vs null mean={r2_perm_25_31.mean():.4f} (emp_p={p_emp_25_31:.4f})")

    perm_bonf6, perm_fdr6 = [], []
    for m in range(200):
        ym = np.concatenate([-signs[m], signs[m]])
        r2m = (V31 @ (ym / np.sqrt(32.0))) ** 2
        b6, f6, _, _ = count_proj_degs(U31, s31, V31, np.argsort(r2m)[-6:], ym)
        perm_bonf6.append(b6)
        perm_fdr6.append(f6)
    gauss_bonf6, gauss_fdr6 = [], []
    for _ in range(20):
        G = rng.standard_normal((Y_main.shape[0], 32))
        Gc = G - G.mean(axis=1, keepdims=True)
        Ug, sg, Vtg = np.linalg.svd(Gc, full_matrices=False)
        r2g = (Vtg[:31, :] @ y_norm) ** 2
        b6, f6, _, _ = count_proj_degs(Ug[:, :31], sg[:31], Vtg[:31, :], np.argsort(r2g)[-6:], y)
        gauss_bonf6.append(b6)
        gauss_fdr6.append(f6)
    print(f"200 within-pair sign-flip nulls (Top-6 PCs): Bonf mean={np.mean(perm_bonf6):.0f}, median={np.median(perm_bonf6):.0f} (IQR {np.percentile(perm_bonf6,25):.0f}-{np.percentile(perm_bonf6,75):.0f}) | BH-FDR mean={np.mean(perm_fdr6):.0f}")
    print(f"20 pure Gaussian noise matrices (Top-6 PCs): Bonf mean={np.mean(gauss_bonf6):.0f} (range {min(gauss_bonf6)}-{max(gauss_bonf6)}) | BH-FDR mean={np.mean(gauss_fdr6):.0f}")

    # Pre-empting PC22-23 steelman: protein-coding excluding _PAR_Y & dropping contaminated pair + global multivariate test
    pc_mask = (df["locus_group"] == "protein-coding gene") & (~df["is_par_y"]) & keep_cpm1_8
    X_pc = logcpm[pc_mask, :]
    # 16 pairs protein-coding PC25-31
    Xc_pc16 = X_pc - X_pc.mean(axis=1, keepdims=True)
    _, _, Vt_pc16 = np.linalg.svd(Xc_pc16, full_matrices=False)
    r2_pc16 = (Vt_pc16[:31, :] @ y_norm) ** 2
    p_pc16_25_31 = float((np.sum(((Y_perm @ Vt_pc16[:31, :].T) ** 2)[:, 24:31].sum(axis=1) >= r2_pc16[24:31].sum()) + 1) / 10001)

    # 15 clean pairs protein-coding Top-6 R^2
    idx15_cols = keep15 + [16 + i for i in keep15]
    X_pc15 = X_pc[:, idx15_cols]
    Xc_pc15 = X_pc15 - X_pc15.mean(axis=1, keepdims=True)
    _, _, Vt15 = np.linalg.svd(Xc_pc15, full_matrices=False)
    y15 = np.array([-1.0] * 15 + [1.0] * 15) / np.sqrt(30.0)
    r2_15 = (Vt15[:29, :] @ y15) ** 2
    signs15 = rng.choice([-1.0, 1.0], size=(10000, 15))
    R2_15_perm = ((np.concatenate([-signs15, signs15], axis=1) / np.sqrt(30.0)) @ Vt15[:29, :].T) ** 2
    obs15_top6 = float(np.sort(r2_15)[-6:].sum())
    obs15_max = float(r2_15.max())
    p15_top6 = float((np.sum(np.sort(R2_15_perm, axis=1)[:, -6:].sum(axis=1) >= obs15_top6) + 1) / 10001)
    p15_max = float((np.sum(R2_15_perm.max(axis=1) >= obs15_max) + 1) / 10001)

    # Global multivariate paired shift ||mean(Post - Pre)||^2
    G_gram = D.T @ D
    obs_g = float(np.ones(16) @ G_gram @ np.ones(16) / 256.0)
    perm_g = np.einsum("ij,jk,ik->i", signs, G_gram, signs) / 256.0
    p_glob = float((np.sum(perm_g >= obs_g) + 1) / 10001)

    Xz = Xc / (Xc.std(axis=1, keepdims=True) + 1e-12)
    Dz = Xz[:, 16:] - Xz[:, :16]
    Gz = Dz.T @ Dz
    obs_gz = float(np.ones(16) @ Gz @ np.ones(16) / 256.0)
    perm_gz = np.einsum("ij,jk,ik->i", signs, Gz, signs) / 256.0
    p_glob_z = float((np.sum(perm_gz >= obs_gz) + 1) / 10001)

    print(f"Protein-coding PC22-23 steelman check (n={int(pc_mask.sum()):,} genes excl. _PAR_Y):")
    print(f"  16 pairs fixed PC25-31 R^2 emp_p = {p_pc16_25_31:.4f}")
    print(f"  15 clean pairs excl. contaminated library: max single PC R^2={obs15_max:.4f} (emp_p={p15_max:.4f}) | Top-6 R^2={obs15_top6:.4f} vs null {np.sort(R2_15_perm,axis=1)[:,-6:].sum(axis=1).mean():.4f} (emp_p={p15_top6:.4f})")
    print(f"Global multivariate paired shift ||mean(Post-Pre)||^2: obs={obs_g:.1f} vs null {perm_g.mean():.1f} (emp_p={p_glob:.4f}; Z-scored emp_p={p_glob_z:.4f})")

    print(f"\n[DONE] Runtime: {time.perf_counter() - t0:.1f}s | Peak RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
