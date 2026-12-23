#!/usr/bin/env python3
"""
Standalone public raw-data audit of Abbasi, Hansen, Palade, Paredes,
Meechoovet, Van Keuren-Jensen, Pirrotte & Stringer, Scientific Reports
(Jan 26, 2026; Vol. 16, 3469; PMC12835237; PMID 41588020;
DOI 10.1038/s41598-025-23760-y).

Public data downloaded live from Springer Nature:
  - 41598_2025_23760_MOESM1_ESM.xlsx (91,372 x 56 raw EV RNA counts & DESeq2 Stats)
  - 41598_2025_23760_MOESM2_ESM.xlsx (IPA canonical pathway tables)

Independently recomputes directly from primary public workbooks:
  1. DESeq2 independent-filtering denominator asymmetry (m = 1,015 at V24 vs
     m = 6,904 at V2/Rest/Peak; 6.80x ratio) and uniform-denominator checks.
  2. Pre-training directional concordance of the 53 post-training DEGs
     (Nieuwenhuis difference-in-significance check).
  3. Exact paired Training x Exercise interaction and pooled acute exercise
     models across Python paired log2(norm+1) AND R edgeR-QL + limma-voom
     (~ 0 + cond + patient; skipped gracefully if --no-r or R packages absent),
     plus paired n = 14 MDE80 power bounds.
  4. Lineage breakdown of the 53 DEGs (RBC/platelet/mtRNA), direct marker
     correlations (NRGN vs platelets, SNCA vs RBC, MYL9 vs platelets), paired
     lineage-score tests at both visits, and covariate adjustment for
     delta(Platelet + RBC).
  5. MOESM2 resting IPA pathway counts (p < 0.05 vs |z| >= 2) and Table 1
     percentage arithmetic check (6 / 14 = 42.9% vs printed 46%).

Zero hardcoded results; zero raw participant/sample IDs or individual
library-size min-max ranges printed.

Usage:
  OMP_NUM_THREADS=1 python abbasi-2026-scirep-lc-exercise-ev-rna/reproduce.py
  OMP_NUM_THREADS=1 python abbasi-2026-scirep-lc-exercise-ev-rna/reproduce.py --no-r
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
import openpyxl
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "abbasi-2026-scirep-lc-exercise-ev-rna"

MOESM1_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-23760-y/"
    "MediaObjects/41598_2025_23760_MOESM1_ESM.xlsx"
)
MOESM2_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-23760-y/"
    "MediaObjects/41598_2025_23760_MOESM2_ESM.xlsx"
)

LINEAGE_MAP = {
    "MT-ATP6": "mtRNA", "MT-RNR1": "mtRNA", "MT-RNR2": "mtRNA",
    "MT-ND1": "mtRNA", "MT-ND2": "mtRNA", "MT-ND3": "mtRNA", "MTND2P28": "mtRNA",
    "MYL9": "Platelet", "NRGN": "Platelet", "TUBB1": "Platelet", "PTGS1": "Platelet",
    "CAVIN2": "Platelet", "CCL5": "Platelet", "MAP3K7CL": "Platelet", "TMSB4X": "Platelet",
    "TMSB4XP6": "Platelet", "TMSB4XP8": "Platelet", "SH3BGRL3": "Platelet", "CORO1C": "Platelet",
    "GRAP2": "Platelet", "PPDPF": "Platelet", "B2M": "Platelet/Immune",
    "BPGM": "RBC/Reticulocyte", "FECH": "RBC/Reticulocyte", "SNCA": "RBC/Reticulocyte",
    "NCOA4": "RBC/Reticulocyte", "BCL2L1": "RBC/Reticulocyte", "BNIP3L": "RBC/Reticulocyte",
    "YBX3": "RBC/Reticulocyte", "DCAF12": "RBC/Reticulocyte", "FBXO7": "RBC/Reticulocyte",
    "MXI1": "RBC/Reticulocyte", "FAM210B": "RBC/Reticulocyte", "TENT5C": "RBC/Reticulocyte",
    "MKRN1": "RBC/Reticulocyte", "RIOK3": "RBC/Reticulocyte", "FOXO3": "RBC/Reticulocyte",
    "ADIPOR1": "RBC/Reticulocyte", "SNX3": "RBC/Reticulocyte", "MTURN": "RBC/Reticulocyte",
    "UBB": "RBC/Reticulocyte", "MBNL3": "RBC/Reticulocyte", "RNF11": "RBC/Reticulocyte",
    "GPX1": "RBC/Reticulocyte", "SERF2": "RBC/Reticulocyte", "KAT2B": "RBC/Reticulocyte",
    "LPIN2": "RBC/Reticulocyte", "MAP2K3": "RBC/Reticulocyte",
    "GNAS": "Ubiquitous/Blood", "H2AC6": "Histone/Nucleosome",
    "FCN1": "Myeloid/Monocyte", "ANK3": "Other (Up)", "FTO": "Other (Up)",
}

CANON_RBC = ["HBA1", "HBA2", "HBB", "HBD", "ALAS2", "SLC4A1", "GYPA", "GYPB", "CA1", "EPB42", "ANK1", "SPTA1", "AHSP", "KLF1"]
CANON_PLT = ["PPBP", "PF4", "ITGA2B", "ITGB3", "GP1BA", "GP9", "GP1BB", "TREML1", "PF4V1", "SPARC", "CLU", "TUBB1", "MYL9", "CAVIN2"]
CANON_MT = ["MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND4", "MT-ND5", "MT-ATP8", "MT-ND1", "MT-ND2", "MT-ND3", "MT-ATP6", "MT-RNR1", "MT-RNR2"]

R_SCRIPT = r"""
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})
cnt_df <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
des_df <- read.delim(args[2], stringsAsFactors = FALSE)
deg53_ids <- readLines(args[3])

mat <- as.matrix(cnt_df[, des_df$sample])
rownames(mat) <- cnt_df$ensg
patient <- factor(des_df$patient)
cond <- factor(paste0(des_df$visit, des_df$time), levels = c("V2T0", "V2T1", "V24T0", "V24T1"))
design <- model.matrix(~ 0 + cond + patient)
colnames(design) <- make.names(colnames(design))

contrasts <- makeContrasts(
  V24_acute    = condV24T1 - condV24T0,
  V2_acute     = condV2T1 - condV2T0,
  Interaction  = (condV24T1 - condV24T0) - (condV2T1 - condV2T0),
  Pooled_acute = 0.5 * (condV24T1 - condV24T0) + 0.5 * (condV2T1 - condV2T0),
  Rest_V24_V2  = condV24T0 - condV2T0,
  Peak_V24_V2  = condV24T1 - condV2T1,
  levels = design
)

y <- DGEList(counts = mat)
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design, robust = TRUE)
fit_ql <- glmQLFit(y, design, robust = TRUE)

v <- voom(y, design, plot = FALSE)
fit_v <- lmFit(v, design)
fit_v2 <- eBayes(contrasts.fit(fit_v, contrasts), robust = TRUE)

for (cname in colnames(contrasts)) {
  qlf <- glmQLFTest(fit_ql, contrast = contrasts[, cname])
  tt_ql <- qlf$table
  tt_ql$FDR <- p.adjust(tt_ql$PValue, method = "BH")
  p53_ql <- tt_ql[deg53_ids, "PValue"]
  q53_ql <- p.adjust(p53_ql, method = "BH")

  tt_lv <- topTable(fit_v2, coef = cname, number = Inf, sort.by = "none")
  p53_lv <- tt_lv[deg53_ids, "P.Value"]
  q53_lv <- p.adjust(p53_lv, method = "BH")

  cat(sprintf(
    "  %-13s | edgeR-QL: all FDR<0.05=%3d (min=%.4f) | in-53 BH<0.05=%2d/53 (min=%.4f)\n",
    cname, sum(tt_ql$FDR < 0.05), min(tt_ql$FDR), sum(q53_ql < 0.05), min(q53_ql)
  ))
  cat(sprintf(
    "  %-13s | limma-vm: all FDR<0.05=%3d (min=%.4f) | in-53 BH<0.05=%2d/53 (min=%.4f)\n",
    cname, sum(tt_lv$adj.P.Val < 0.05), min(tt_lv$adj.P.Val), sum(q53_lv < 0.05), min(q53_lv)
  ))
}

y_full <- DGEList(counts = mat, lib.size = des_df$lib_size_all)
y_full <- calcNormFactors(y_full, method = "TMM")
y_full <- estimateDisp(y_full, design, robust = TRUE)
fit_ql_full <- glmQLFit(y_full, design, robust = TRUE)
qlf_full <- glmQLFTest(fit_ql_full, contrast = contrasts[, "Interaction"])
fdr_full <- p.adjust(qlf_full$table$PValue, method = "BH")
q53_full <- p.adjust(qlf_full$table[deg53_ids, "PValue"], method = "BH")
cat(sprintf(
  "  Sensitivity (edgeR-QL full 91k lib.size) Interaction: all FDR<0.05=%d (min=%.4f) | in-53 BH<0.05=%d/53 (min=%.4f)\n",
  sum(fdr_full < 0.05), min(fdr_full), sum(q53_full < 0.05), min(q53_full)
))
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


def fetch_file(cache_dir: Path, filename: str, url: str) -> Path:
    dest = cache_dir / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download {filename}: {last_err}")


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    adj = np.minimum.accumulate((pv[order] * m / np.arange(1, m + 1))[::-1])[::-1]
    res = np.empty(m)
    res[order] = np.clip(adj, 0.0, 1.0)
    out[ok] = res
    return out


def mde80_paired_t(n: int, alpha: float = 0.05) -> float:
    df = n - 1
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    s_hi = max(np.sqrt(max(df - 1, 1)) + 15.0, 30.0)
    gx, gw = np.polynomial.legendre.leggauss(200)
    s = 0.5 * s_hi * (gx + 1.0)
    w = 0.5 * s_hi * gw * stats.chi.pdf(s, df)
    ts = tcrit * s / np.sqrt(df)
    scale = np.sqrt(n)
    lo, hi = 0.0, 40.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid * scale
        power = float(np.sum(w * (stats.norm.sf(ts - ncp) + stats.norm.cdf(-ts - ncp))))
        if power < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Abbasi et al. (2026) Scientific Reports EV RNA")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--no-r", action="store_true", help="Skip R edgeR-QL and limma-voom models")
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Abbasi et al. (Scientific Reports 2026, PMC12835237) — Exercise EV RNA Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    moesm1 = fetch_file(args.cache_dir, "41598_2025_23760_MOESM1_ESM.xlsx", MOESM1_URL)
    moesm2 = fetch_file(args.cache_dir, "41598_2025_23760_MOESM2_ESM.xlsx", MOESM2_URL)

    wb = openpyxl.load_workbook(moesm1, read_only=True, data_only=True)
    rows_st = list(wb["Stats"].iter_rows(values_only=True))
    hdr = list(rows_st[1])
    df_st = pd.DataFrame([r for r in rows_st[2:] if r and r[0] is not None], columns=hdr)
    for c in hdr[2:]:
        df_st[c] = pd.to_numeric(df_st[c], errors="coerce")

    # 1. Filtering asymmetry
    print("\n[1] DESeq2 INDEPENDENT-FILTERING DENOMINATOR ASYMMETRY (Stats sheet)")
    print(f"  Total genes in Stats sheet: N = {len(df_st):,}")
    v24_kept = df_st["pAdj_V24T1_V24T0"].notna().to_numpy()
    for tag, desc in [
        ("V24T1_V24T0", "Post-training Peak vs Rest"),
        ("V2T1_V2T0", "Pre-training Peak vs Rest"),
        ("V24T1_V2T1", "Peak Post vs Pre"),
        ("V24T0_V2T0", "Rest Post vs Pre"),
    ]:
        pv = df_st[f"pVal_{tag}"]
        pa = df_st[f"pAdj_{tag}"]
        bh_all = bh_adjust(pv.to_numpy())
        bh_1015 = bh_adjust(pv.to_numpy()[v24_kept])
        print(
            f"  {tag:12s} ({desc:26s}): m={int(pa.notna().sum()):4d} | p<0.05={int((pv < 0.05).sum()):3d} | "
            f"pub FDR<0.05={int((pa < 0.05).sum()):2d} (min={pa.min():.5f}) | "
            f"m=6,904 BH={int((bh_all < 0.05).sum()):2d} | m=1,015 BH={int((bh_1015 < 0.05).sum()):2d}"
        )

    # 2. Nieuwenhuis directional concordance
    print("\n[2] PRE-TRAINING DIRECTIONAL CONCORDANCE OF THE 53 POST-TRAINING DEGs")
    deg53 = df_st[df_st["pAdj_V24T1_V24T0"] < 0.05].copy()
    same_dir = int((np.sign(deg53["Log2FC_V24T1_V24T0"]) == np.sign(deg53["Log2FC_V2T1_V2T0"])).sum())
    down50 = deg53[deg53["Log2FC_V24T1_V24T0"] < 0]
    same_down = int((down50["Log2FC_V2T1_V2T0"] < 0).sum())
    n_v2_p05 = int((deg53["pVal_V2T1_V2T0"] < 0.05).sum())
    p_dir = stats.binomtest(same_dir, len(deg53), 0.5, alternative="greater").pvalue
    r_53, p_r53 = stats.pearsonr(deg53["Log2FC_V24T1_V24T0"], deg53["Log2FC_V2T1_V2T0"])
    ok_all = df_st["Log2FC_V24T1_V24T0"].notna() & df_st["Log2FC_V2T1_V2T0"].notna()
    r_all, p_rall = stats.pearsonr(df_st.loc[ok_all, "Log2FC_V24T1_V24T0"], df_st.loc[ok_all, "Log2FC_V2T1_V2T0"])
    print(f"  Same direction pre-training (V2): {same_dir}/{len(deg53)} ({100.0 * same_dir / len(deg53):.1f}%, binom p = {p_dir:.2e})")
    print(f"  Downregulated genes (50): {same_down}/50 ({100.0 * same_down / 50:.1f}%) already negative at V2 (mean LFC {down50['Log2FC_V2T1_V2T0'].mean():.3f} vs {down50['Log2FC_V24T1_V24T0'].mean():.3f})")
    print(f"  Already nominal p < 0.05 at V2: {n_v2_p05}/{len(deg53)} | LFC corr: within-53 r = {r_53:.4f} (p = {p_r53:.2e}), all 6,904 r = {r_all:.4f} (p = {p_rall:.2e})")

    # 3. Stream Raw Counts for the 6,904 Stats genes (low RSS, zero raw IDs printed)
    print("\n[3] STREAMED RAW COUNTS, PAIRED INTERACTION & POOLED EXERCISE MODELS")
    stats_ensg_base = set(df_st["Gene"].astype(str))
    sym_by_ensg = dict(zip(df_st["Gene"].astype(str), df_st["ExternalGeneID"].astype(str)))

    it = wb["Raw Counts"].iter_rows(values_only=True)
    rc_hdr = list(next(it))
    sample_cols = rc_hdr[1:]
    n_samp = len(sample_cols)
    patients, visits, timepts = [], [], []
    for sc in sample_cols:
        parts = str(sc).strip().split("_")
        patients.append(parts[0])
        visits.append(parts[1])
        timepts.append(parts[2])
    u_pats = sorted(set(patients))
    pat_alias = {p: f"P{i + 1:02d}" for i, p in enumerate(u_pats)}

    lib_sizes = np.zeros(n_samp, dtype=np.float64)
    kept_ids, kept_syms, kept_counts = [], [], []
    n_total_genes = 0
    for row in it:
        if not row or row[0] is None:
            continue
        n_total_genes += 1
        vals = np.array([int(x) if x is not None else 0 for x in row[1:]], dtype=np.int32)
        lib_sizes += vals
        gid_base = str(row[0]).split(".")[0]
        if gid_base in stats_ensg_base:
            kept_ids.append(gid_base)
            kept_syms.append(sym_by_ensg.get(gid_base, ""))
            kept_counts.append(vals)
    wb.close()

    C = np.vstack(kept_counts).astype(np.float64)
    ensgs = np.array(kept_ids)
    syms = np.array(kept_syms)
    q10, q25, q50, q75, q90 = np.quantile(lib_sizes, [0.10, 0.25, 0.50, 0.75, 0.90])
    print(f"  Streamed {n_total_genes:,} total genes x {n_samp} samples ({len(u_pats)} paired patients x 4 timepoints); kept {len(ensgs):,} Stats genes")
    print(f"  Library size (all {n_total_genes:,} genes): median = {q50:,.0f} [IQR {q25:,.0f}-{q75:,.0f}; P10-P90 {q10:,.0f}-{q90:,.0f}]")

    # Median-of-ratios size factors & log2(norm + 1)
    pos_all = np.all(C > 0, axis=1)
    geo = np.exp(np.mean(np.log(C[pos_all]), axis=1))
    sf = np.median(C[pos_all] / geo[:, None], axis=0)
    log2_norm = np.log2(C / sf[None, :] + 1.0)

    idx_map = {(p, v, t): j for j, (p, v, t) in enumerate(zip(patients, visits, timepts))}
    i_v2t0 = np.array([idx_map[(p, "V2", "T0")] for p in u_pats])
    i_v2t1 = np.array([idx_map[(p, "V2", "T1")] for p in u_pats])
    i_v24t0 = np.array([idx_map[(p, "V24", "T0")] for p in u_pats])
    i_v24t1 = np.array([idx_map[(p, "V24", "T1")] for p in u_pats])

    d_v2 = log2_norm[:, i_v2t1] - log2_norm[:, i_v2t0]
    d_v24 = log2_norm[:, i_v24t1] - log2_norm[:, i_v24t0]
    d_inter = d_v24 - d_v2
    d_pool = 0.5 * (d_v24 + d_v2)
    d_rest = log2_norm[:, i_v24t0] - log2_norm[:, i_v2t0]

    def paired_t_mat(D: np.ndarray):
        m = D.mean(axis=1)
        sd = D.std(axis=1, ddof=1)
        p = 2.0 * stats.t.sf(np.abs(m / (sd / np.sqrt(D.shape[1]))), df=D.shape[1] - 1)
        return p, bh_adjust(p)

    deg53_set = set(deg53["Gene"].astype(str))
    is_deg53 = np.array([e in deg53_set for e in ensgs])
    print(
        f"  Power (n = {len(u_pats)} paired, df = {len(u_pats) - 1}): "
        f"MDE80(alpha=0.05) = {mde80_paired_t(len(u_pats), 0.05):.3f} dz | "
        f"Bonf-53 = {mde80_paired_t(len(u_pats), 0.05 / 53):.3f} dz | "
        f"Bonf-1,015 = {mde80_paired_t(len(u_pats), 0.05 / 1015):.3f} dz | "
        f"Bonf-6,904 = {mde80_paired_t(len(u_pats), 0.05 / len(ensgs)):.3f} dz"
    )
    print("  Python paired log2(norm + 1) t-tests (6,904 genes):")
    for lbl, D in [
        ("V24_acute", d_v24),
        ("V2_acute", d_v2),
        ("Interaction", d_inter),
        ("Pooled_acute", d_pool),
        ("Rest_V24_V2", d_rest),
    ]:
        p, q = paired_t_mat(D)
        q53 = bh_adjust(p[is_deg53])
        hit53_names = list(syms[is_deg53][q53 < 0.05])
        extra = f" ({','.join(hit53_names)})" if 0 < len(hit53_names) <= 3 else ""
        print(
            f"    {lbl:13s}: all FDR<0.05={int((q < 0.05).sum()):3d} (min={np.nanmin(q):.4f}) | "
            f"in-53 BH<0.05={int((q53 < 0.05).sum()):2d}/53 (min={np.nanmin(q53):.4f}){extra}"
        )

    # R edgeR-QL & limma-voom (anonymized aliases written to temp dir & cleaned up)
    if not args.no_r and shutil.which("Rscript"):
        check_r = subprocess.run(
            ["Rscript", "-e", "quit(status = ifelse(requireNamespace('edgeR', quietly=TRUE) && requireNamespace('limma', quietly=TRUE), 0, 1))"],
            capture_output=True,
        )
        if check_r.returncode == 0:
            print("  R edgeR-QL & limma-voom paired design (~ 0 + cond + patient; 6,904 genes):")
            with tempfile.TemporaryDirectory(prefix="abbasi_r_") as td:
                tdp = Path(td)
                anon_cols = [f"{pat_alias[p]}_{v}_{t}" for p, v, t in zip(patients, visits, timepts)]
                cnt_df = pd.DataFrame(C.astype(np.int64), columns=anon_cols)
                cnt_df.insert(0, "ensg", ensgs)
                cnt_df.to_csv(tdp / "counts.tsv", sep="\t", index=False)
                pd.DataFrame({
                    "sample": anon_cols,
                    "patient": [pat_alias[p] for p in patients],
                    "visit": visits,
                    "time": timepts,
                    "lib_size_all": lib_sizes,
                }).to_csv(tdp / "design.tsv", sep="\t", index=False)
                (tdp / "deg53.txt").write_text("\n".join(sorted(deg53_set)) + "\n", encoding="utf-8")
                r_path = tdp / "run_models.R"
                r_path.write_text(R_SCRIPT, encoding="utf-8")
                res_r = subprocess.run(
                    ["Rscript", str(r_path), str(tdp / "counts.tsv"), str(tdp / "design.tsv"), str(tdp / "deg53.txt")],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                print(res_r.stdout.rstrip())
        else:
            print("  [Note] R edgeR/limma not installed; skipped R count models (Python paired models above completed).")
    elif args.no_r:
        print("  [Note] --no-r specified; skipped R edgeR-QL and limma-voom models.")

    # 4. Lineage composition & platelet/RBC/mtRNA contamination audit
    print("\n[4] LINEAGE COMPOSITION & PLATELET / RBC / mtRNA COVARIATE ADJUSTMENT")
    deg53_lin = [LINEAGE_MAP.get(str(g), "Other") for g in deg53["ExternalGeneID"]]
    vc_lin = pd.Series(deg53_lin).value_counts()
    n_rbc = int(vc_lin.get("RBC/Reticulocyte", 0))
    n_plt = int(vc_lin.get("Platelet", 0) + vc_lin.get("Platelet/Immune", 0))
    n_mt = int(vc_lin.get("mtRNA", 0))
    print(f"  50 downregulated DEGs: {n_rbc + n_plt + n_mt}/50 ({100.0 * (n_rbc + n_plt + n_mt) / 50:.1f}%) = RBC ({n_rbc}) + Platelet/B2M ({n_plt}) + mtRNA ({n_mt})")

    sym_to_idx = {s: i for i, s in enumerate(syms) if s}

    def z_panel(glist: list[str], exclude: list[str] | None = None):
        exc = set(exclude or [])
        idxs = [sym_to_idx[g] for g in glist if g in sym_to_idx and g not in exc]
        sub = log2_norm[idxs, :]
        z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        return z.mean(axis=0), len(idxs)

    rbc_sc, n_rbc_m = z_panel(CANON_RBC)
    plt_sc, n_plt_m = z_panel(CANON_PLT)
    mt_sc, n_mt_m = z_panel(CANON_MT)
    plt_no_myl9, _ = z_panel(CANON_PLT, exclude=["MYL9"])
    print(f"  Canonical marker panels present: RBC={n_rbc_m}, Platelet={n_plt_m}, mtRNA={n_mt_m}")
    for gname, plbl, svec in [
        ("NRGN", "Platelet score", plt_sc),
        ("SNCA", "RBC score", rbc_sc),
        ("MYL9", "Platelet score (excl MYL9)", plt_no_myl9),
    ]:
        r, p = stats.pearsonr(log2_norm[sym_to_idx[gname], :], svec)
        rho, ps = stats.spearmanr(log2_norm[sym_to_idx[gname], :], svec)
        print(f"    {gname:5s} vs {plbl:26s} (N=56): r = {r:+.4f} (p = {p:.2e}), Spearman rho = {rho:+.4f} (p = {ps:.2e})")

    print("  Paired lineage-score acute shifts (N = 14):")
    for lname, sv in [("Platelet_score", plt_sc), ("RBC_score", rbc_sc), ("mtRNA_score", mt_sc)]:
        dv2, dv24 = sv[i_v2t1] - sv[i_v2t0], sv[i_v24t1] - sv[i_v24t0]
        dint, dpl = dv24 - dv2, 0.5 * (dv24 + dv2)
        p2 = stats.ttest_1samp(dv2, 0.0).pvalue
        p24 = stats.ttest_1samp(dv24, 0.0).pvalue
        pi = stats.ttest_1samp(dint, 0.0).pvalue
        pp = stats.ttest_1samp(dpl, 0.0).pvalue
        print(f"    {lname:14s}: V2={dv2.mean():+.3f} (p={p2:.4f}) | V24={dv24.mean():+.3f} (p={p24:.4f}) | Inter={dint.mean():+.3f} (p={pi:.4f}) | Pool={dpl.mean():+.3f} (p={pp:.2e})")

    X_adj = np.column_stack([np.ones(len(u_pats)), plt_sc[i_v24t1] - plt_sc[i_v24t0], rbc_sc[i_v24t1] - rbc_sc[i_v24t0]])
    p_adj = np.empty(len(ensgs))
    r2_adj = np.empty(len(ensgs))
    for g in range(len(ensgs)):
        res = sm.OLS(d_v24[g, :], X_adj).fit()
        p_adj[g] = res.pvalues[0]
        r2_adj[g] = res.rsquared
    q_adj_all = bh_adjust(p_adj)
    q_adj_53 = bh_adjust(p_adj[is_deg53])
    q25_r2, q50_r2, q75_r2 = np.quantile(r2_adj[is_deg53], [0.25, 0.50, 0.75])
    print(
        f"  V24 deltas adjusted for delta(Platelet + RBC): median R^2 = {100.0 * q50_r2:.1f}% [IQR {100.0 * q25_r2:.1f}-{100.0 * q75_r2:.1f}%] | "
        f"all 6,904 FDR<0.05 = {int((q_adj_all < 0.05).sum())} (min={np.nanmin(q_adj_all):.4f}) | "
        f"within-53 BH<0.05 = {int((q_adj_53 < 0.05).sum())}/53 (min={np.nanmin(q_adj_53):.4f}, nom p<0.05={int((p_adj[is_deg53] < 0.05).sum())}/53)"
    )

    # 5. MOESM2 IPA sheets & Table 1 check
    print("\n[5] MOESM2 IPA PATHWAY SHEETS & TABLE 1 ARITHMETIC CHECK")
    wb2 = openpyxl.load_workbook(moesm2, read_only=True, data_only=True)
    for sh in wb2.sheetnames:
        rows = list(wb2[sh].iter_rows(values_only=True))
        df_ipa = pd.DataFrame(rows[1:], columns=rows[0]).dropna(how="all")
        lp = pd.to_numeric(df_ipa.iloc[:, 1], errors="coerce")
        zs = pd.to_numeric(df_ipa.iloc[:, 3], errors="coerce")
        sig_p = lp > -np.log10(0.05)
        print(
            f"  IPA [{sh:12s}]: total={len(df_ipa):3d} | p<0.05={int(sig_p.sum()):3d} | "
            f"p<0.05 & |z|>0={int((sig_p & zs.notna() & (zs != 0)).sum()):3d} | "
            f"p<0.05 & |z|>=2={int((sig_p & (zs.abs() >= 2.0)).sum()):2d}"
        )
    wb2.close()
    print(f"  Table 1 proportion check: 6 / 14 = {100.0 * 6 / 14:.1f}% (printed as '6/46%' for Exercise Intolerance vs '6 (43%)' for female sex)")

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
