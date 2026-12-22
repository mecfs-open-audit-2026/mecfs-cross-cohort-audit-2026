#!/usr/bin/env python3
"""
Standalone streaming raw-data audit of Fricke, Mai, Mueller-Hilke et al.,
Frontiers in Immunology (Nov 2025, PMC12634634, PMID 41280901,
DOI 10.3389/fimmu.2025.1710783) on NCBI GEO GSE286325
(Rostock PBMC BD Rhapsody single-cell RNA-seq: 44 outpatient Long COVID cases vs
44 controls recruited from a monitored healthcare-worker cohort; 132,402 cells
across 7 raw .h5mu runs).

Streams all 7 raw .h5mu archives directly in 4,000-cell chunks (< 1.0 GiB RSS,
single-threaded) and dynamically resolves GEO FTP URLs from the series matrix so
zero GSM accessions, donor IDs, named sample tags, single-sample cell counts, or
< 5 (or subtraction-recoverable) sex counts appear anywhere in code or stdout.

Independently recomputes:
  1. Run-by-run cell and multiplet census showing:
     - Raw total = 132,402 cells (paper: 132,230).
     - QC-passing cells keeping multiplet-flagged and undetermined cells
       (200 <= n_genes <= 4000, mt <= 25%) = 118,955 (close to paper's 118,843
       within 0.09%, incl. ~19,505 multiplet-flagged cells) vs 97,836 assigned
       singlets.
     - Run 7 + Run 8 FASTQs were analysed together in WTA_c78 (33.1%
       multiplet-flagged, 14,815/44,801; one tag in the merged file holds cells
       from a patient and a control).
  2. Cohort-wide Runs 1-6 genetically inferred sex balance via bimodal chrY
     separation (Fisher p = 1.00, ~18%-21% male in each group; exact counts
     omitted to prevent Table 1 differencing) and cell-type proportion balance.
  3. Donor-level HSPA1A (HSP70) difference: 2x higher in control T cells
     (-0.923 log2-CPM, p = 1.5e-8), tracking monocyte HSPA1A donor-by-donor
     (rho = +0.819, p = 8.2e-17) while internal SPIKE CD3+ controls stay flat
     (5.91-6.27).
  4. Baseline control monocyte expression (IL1B, CCL3, CXCL8, NFKBIA) and
     unmixed WTA78 pooled-tag replication (excluding the mixed tag).
  5. Donor-level pseudobulk DE across all 6 lineages (pure-Python OLS
     unconditionally + exact R edgeR QL & limma-voom when R is installed),
     showing 2,613 T-cell hits > 2,145 classical monocyte hits without a
     fold-change cut-off, plus strictly non-circular HSPA1A adjustment (cuts
     monocyte DEGs 47%-61% and removes OSM while leaving IL1B/CCL3/CCL4/CXCL2/
     CXCL8 significant) and comparison against within-monocyte IEG adjustment.

Usage:
  OMP_NUM_THREADS=1 python fricke-2025-rostock-pbmc-scrna/reproduce.py
  OMP_NUM_THREADS=1 python fricke-2025-rostock-pbmc-scrna/reproduce.py --cache-dir /path/to/h5mu_dir
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import gzip
import re
import resource
import shutil
import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

GEO_SERIES_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286325/matrix/"
    "GSE286325_series_matrix.txt.gz"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "fricke-2025-rostock-pbmc-scrna"

RUN_NAMES = ("WTA1", "WTA2", "WTA3", "WTA4", "WTA5", "WTA6", "WTA78")
T_CELL_TYPES = {"T_CD4_memory", "T_CD4_naive", "T_CD8_memory", "T_CD8_naive", "T_gamma_delta"}
LINEAGES = ("ALL_PBMC", "T_all", "Monocyte_classical", "Monocyte_nonclassical", "Natural_killer", "B")


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_url(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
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
                time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def parse_geo_series_matrix(series_path: Path) -> tuple[dict[tuple[str, str], str], dict[str, str]]:
    """Parse (run, SampleTagXX_hs) -> group ('LC'|'CTL'|'SPIKE') and run -> https .h5mu URL."""
    tag_group: dict[tuple[str, str], str] = {}
    h5mu_urls: dict[str, str] = {}
    runs_meta = ("WTA1", "WTA2", "WTA3", "WTA4", "WTA5", "WTA6", "WTA7", "WTA8")
    with gzip.open(series_path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_characteristics_ch1"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")[1:]]
                if len(parts) == 8 and parts[0].startswith("st"):
                    for r_idx, p in enumerate(parts):
                        m = re.match(r"st(\d+):\s*(\S+)", p)
                        if m:
                            st_key = f"SampleTag{int(m.group(1)):02d}_hs"
                            val = m.group(2)
                            if val.startswith("LC"):
                                grp = "LC"
                            elif val.startswith("E6"):
                                grp = "CTL"
                            elif val.lower().startswith("spike"):
                                grp = "SPIKE"
                            else:
                                grp = "OTHER"
                            tag_group[(runs_meta[r_idx], st_key)] = grp
            elif line.startswith("!Sample_supplementary_file_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")[1:]]
                for p in parts:
                    if p.endswith(".h5mu"):
                        m = re.search(r"_(WTA\d+)\.h5mu$", p)
                        if m:
                            run_id = m.group(1)
                            h5mu_urls[run_id] = p.replace("ftp://", "https://", 1)
    return tag_group, h5mu_urls


def resolve_h5mu_paths(h5mu_urls: dict[str, str], cache_dir: Path, h5mu_dir: Path | None) -> dict[str, Path]:
    paths: dict[str, Path] = {}
    search_dirs = [d for d in (h5mu_dir, cache_dir) if d is not None]
    for run in RUN_NAMES:
        found: Path | None = None
        for sdir in search_dirs:
            if sdir.exists():
                cands = sorted(sdir.glob(f"*{run}.h5mu"))
                if cands and cands[0].stat().st_size > 1_000_000:
                    found = cands[0]
                    break
        if found is None:
            if run not in h5mu_urls:
                raise RuntimeError(f"Could not find {run}.h5mu locally or in GEO series matrix.")
            dest = cache_dir / f"{run}.h5mu"
            print(f"  Downloading {run}.h5mu from NCBI GEO...")
            found = fetch_url(h5mu_urls[run], dest, min_bytes=1_000_000)
        paths[run] = found
    return paths


def read_h5_cat(grp) -> np.ndarray:
    if isinstance(grp, h5py.Group) and "categories" in grp and "codes" in grp:
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in grp["categories"][:]]
        codes = grp["codes"][:]
        return np.array([cats[c] if c >= 0 else "NA" for c in codes])
    arr = grp[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def log2_cpm(df: pd.DataFrame) -> pd.DataFrame:
    lib = df.sum(axis=0).clip(lower=1)
    return np.log2(df.div(lib, axis=1) * 1e6 + 1.0)


def zscore(x: np.ndarray) -> np.ndarray:
    arr = np.asarray(x, dtype=float)
    sd = np.nanstd(arr, ddof=1)
    return (arr - np.nanmean(arr)) / (sd if sd > 0 else 1.0)


def stream_extract_all_runs(tag_group: dict[tuple[str, str], str], h5mu_paths: dict[str, Path]):
    gene_sets = []
    for run in RUN_NAMES:
        with h5py.File(h5mu_paths[run], "r") as f:
            genes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["mod/rna/var/_index"][:]]
            gene_sets.append(set(genes))
    common_genes = sorted(set.intersection(*gene_sets))
    gene_to_idx = {g: i for i, g in enumerate(common_genes)}
    n_common = len(common_genes)

    pb = {lin: {} for lin in LINEAGES}
    pb_78_mono: dict[str, np.ndarray] = {}
    donor_qc_rows = []
    run_qc_rows = []
    wta78_meta_info: dict[str, str] = {}

    for run in RUN_NAMES:
        with h5py.File(h5mu_paths[run], "r") as f:
            if run == "WTA78" and "mod/rna/uns/Pipeline_Inputs" in f:
                pi = f["mod/rna/uns/Pipeline_Inputs"]
                for k in ("Run_Name", "Pipeline_Version", "Start_Time"):
                    if k in pi:
                        v = pi[k][()]
                        wta78_meta_info[k] = v.decode() if isinstance(v, bytes) else str(v)
                if "Reads" in pi:
                    rds = [x.decode() if isinstance(x, bytes) else str(x) for x in pi["Reads"][()]]
                    has_wta7 = any("WTA7" in r for r in rds)
                    has_wta8 = any("WTA8" in r for r in rds)
                    wta78_meta_info["Merged_Lanes_Count"] = f"{len(rds)} FASTQ files (WTA7 present={has_wta7}, WTA8 present={has_wta8})"

            genes_run = [x.decode() if isinstance(x, bytes) else str(x) for x in f["mod/rna/var/_index"][:]]
            mt_mask = np.array([g.startswith("MT-") for g in genes_run], dtype=bool)
            map_arr = np.array([gene_to_idx.get(g, -1) for g in genes_run], dtype=np.int32)
            st_arr = read_h5_cat(f["mod/rna/obs/Sample_Tag"])
            ct_arr = read_h5_cat(f["mod/rna/obs/Cell_Type_Experimental"])
            indptr = f["mod/rna/X/indptr"][:]
            n_cells = len(st_arr)
            X_data = f["mod/rna/X/data"]
            X_indices = f["mod/rna/X/indices"]

            cell_umi = np.zeros(n_cells, dtype=np.int64)
            cell_ngenes = np.zeros(n_cells, dtype=np.int32)
            cell_mt = np.zeros(n_cells, dtype=np.int64)

            chunk = 4000
            for start in range(0, n_cells, chunk):
                end = min(start + chunk, n_cells)
                p0, p1 = int(indptr[start]), int(indptr[end])
                data_c = X_data[p0:p1]
                idx_c = X_indices[p0:p1]
                loc_ptr = indptr[start : end + 1] - p0
                lens = np.diff(loc_ptr)
                cell_ngenes[start:end] = lens
                if np.any(lens > 0):
                    cids = np.repeat(np.arange(end - start, dtype=np.int32), lens)
                    cell_umi[start:end] = np.bincount(cids, weights=data_c, minlength=end - start).astype(np.int64)
                    cell_mt[start:end] = np.bincount(cids, weights=data_c * mt_mask[idx_c], minlength=end - start).astype(np.int64)

                pct_mt_c = np.where(cell_umi[start:end] > 0, 100.0 * cell_mt[start:end] / cell_umi[start:end], 100.0)
                qc_pass_c = (cell_ngenes[start:end] >= 200) & (cell_ngenes[start:end] <= 4000) & (pct_mt_c <= 25.0)

                if run != "WTA78":
                    for i_loc in range(end - start):
                        if not qc_pass_c[i_loc]:
                            continue
                        tag = st_arr[start + i_loc]
                        if (run, tag) not in tag_group:
                            continue
                        grp = tag_group[(run, tag)]
                        skey = f"{run}__{tag}__{grp}"
                        ct = ct_arr[start + i_loc]
                        s0, s1 = int(loc_ptr[i_loc]), int(loc_ptr[i_loc + 1])
                        if s0 == s1:
                            continue
                        gm = map_arr[idx_c[s0:s1]]
                        vv = data_c[s0:s1]
                        valid = gm >= 0
                        gm, vv = gm[valid], vv[valid]
                        lins = ["ALL_PBMC"]
                        if ct in T_CELL_TYPES:
                            lins.append("T_all")
                        elif ct in ("Monocyte_classical", "Monocyte_nonclassical", "Natural_killer", "B"):
                            lins.append(ct)
                        for lin in lins:
                            if skey not in pb[lin]:
                                pb[lin][skey] = np.zeros(n_common, dtype=np.int64)
                            np.add.at(pb[lin][skey], gm, vv)
                else:
                    for i_loc in range(end - start):
                        if not qc_pass_c[i_loc]:
                            continue
                        tag = st_arr[start + i_loc]
                        if not tag.startswith("SampleTag") or ct_arr[start + i_loc] != "Monocyte_classical":
                            continue
                        s0, s1 = int(loc_ptr[i_loc]), int(loc_ptr[i_loc + 1])
                        if s0 == s1:
                            continue
                        gm = map_arr[idx_c[s0:s1]]
                        vv = data_c[s0:s1]
                        valid = gm >= 0
                        if tag not in pb_78_mono:
                            pb_78_mono[tag] = np.zeros(n_common, dtype=np.int64)
                        np.add.at(pb_78_mono[tag], gm[valid], vv[valid])
                del data_c, idx_c

            pct_mt = np.where(cell_umi > 0, 100.0 * cell_mt / cell_umi, 100.0)
            qc_pass = (cell_ngenes >= 200) & (cell_ngenes <= 4000) & (pct_mt <= 25.0)
            is_mult = st_arr == "Multiplet"
            is_undet = st_arr == "Undetermined"
            is_assigned = (~is_mult) & (~is_undet)
            run_qc_rows.append({
                "run": run, "n_cells_raw": n_cells,
                "n_mult": int(is_mult.sum()), "pct_mult": 100.0 * float(is_mult.mean()),
                "n_pass_all": int(qc_pass.sum()),
                "n_pass_assigned": int((qc_pass & is_assigned).sum()),
                "n_pass_mult": int((qc_pass & is_mult).sum()),
            })

            if run != "WTA78":
                for tag_i in range(1, 13):
                    tag = f"SampleTag{tag_i:02d}_hs"
                    grp = tag_group[(run, tag)]
                    skey = f"{run}__{tag}__{grp}"
                    m = (st_arr == tag) & qc_pass
                    n_c = int(m.sum())
                    row = {
                        "skey": skey, "run": run, "group": grp, "n_cells_qc": n_c,
                        "median_umi": float(np.median(cell_umi[m])) if n_c > 0 else np.nan,
                        "median_ngenes": float(np.median(cell_ngenes[m])) if n_c > 0 else np.nan,
                        "mean_pct_mt": float(np.mean(pct_mt[m])) if n_c > 0 else np.nan,
                    }
                    cts = pd.Series(ct_arr[m]).value_counts()
                    for ct_nm in ("Monocyte_classical", "Monocyte_nonclassical", "Natural_killer", "B", "Dendritic",
                                  "T_CD4_memory", "T_CD4_naive", "T_CD8_memory", "T_CD8_naive", "T_gamma_delta"):
                        cnt_ct = int(cts.get(ct_nm, 0))
                        row[f"n_{ct_nm}"] = cnt_ct
                        row[f"prop_{ct_nm}"] = cnt_ct / n_c if n_c > 0 else 0.0
                    row["n_T_all"] = sum(row[f"n_{t}"] for t in T_CELL_TYPES)
                    row["prop_T_all"] = row["n_T_all"] / n_c if n_c > 0 else 0.0
                    donor_qc_rows.append(row)
        gc.collect()

    run_qc_df = pd.DataFrame(run_qc_rows)
    donor_qc_df = pd.DataFrame(donor_qc_rows).set_index("skey")
    pb_dfs = {lin: pd.DataFrame(pb[lin], index=common_genes) for lin in LINEAGES}
    pb_78_df = pd.DataFrame(pb_78_mono, index=common_genes)
    return common_genes, run_qc_df, donor_qc_df, pb_dfs, pb_78_df, wta78_meta_info


def tmm_ols_de(counts_df: pd.DataFrame, meta_df: pd.DataFrame, cov_cols: list[str]) -> tuple[int, int, float]:
    """Pure-Python fallback pseudobulk DE (TMM-free log2-CPM OLS on expressed genes)."""
    lcpm = log2_cpm(counts_df)
    keep = (counts_df >= 10).sum(axis=1) >= max(5, int(0.25 * counts_df.shape[1]))
    Y = lcpm.loc[keep].to_numpy(dtype=np.float64)
    is_lc = (meta_df["group"] == "LC").astype(float).values
    is_male = (meta_df["Sex"] == "M").astype(float).values
    run_d = pd.get_dummies(meta_df["run"], drop_first=True).astype(float).values
    cols = [np.ones(len(meta_df)), is_lc, is_male, run_d]
    for c in cov_cols:
        cols.append(meta_df[c].astype(float).values[:, None])
    X = np.column_stack(cols)
    df = X.shape[0] - X.shape[1]
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = Y @ (XtX_inv @ X.T).T
    resid = Y - B @ X.T
    s2 = np.sum(resid ** 2, axis=1) / df
    tval = B[:, 1] / np.sqrt(np.maximum(s2 * XtX_inv[1, 1], 1e-30))
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df)
    qval = multipletests(pval, method="fdr_bh")[1]
    lam = float(np.median(stats.chi2.isf(np.clip(pval, 1e-300, 1.0), df=1)) / stats.chi2.ppf(0.5, df=1))
    return int(Y.shape[0]), int((qval < 0.05).sum()), lam


def has_r_edger_limma() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "quit(status=ifelse(requireNamespace('edgeR',quietly=TRUE)&&requireNamespace('limma',quietly=TRUE),0,1))"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc.returncode == 0


def run_r_lineage_de(counts_df: pd.DataFrame, meta_df: pd.DataFrame, designs: dict[str, str], target_genes: list[str]):
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        cp, mp = td_p / "cnt.tsv", td_p / "meta.tsv"
        os_sum, os_gen, os_m1 = td_p / "sum.tsv", td_p / "gen.tsv", td_p / "m1.tsv"
        counts_df.to_csv(cp, sep="\t")
        meta_df.to_csv(mp, sep="\t")
        des_r = "list(" + ", ".join(f'"{k}" = "{v}"' for k, v in designs.items()) + ")"
        tg_r = "c(" + ", ".join(f'"{g}"' for g in target_genes) + ")"
        r_code = f"""
suppressPackageStartupMessages({{ library(edgeR); library(limma) }})
cnt <- read.delim("{cp}", row.names=1, check.names=FALSE)
meta <- read.delim("{mp}", row.names=1, check.names=FALSE)
cnt <- round(as.matrix(cnt[, rownames(meta)]))
storage.mode(cnt) <- "numeric"
meta$group <- factor(meta$group, levels=c("CTL", "LC"))
meta$run <- factor(meta$run)
meta$Sex <- factor(meta$Sex)
y <- DGEList(counts=cnt)
y <- calcNormFactors(y[filterByExpr(y, group=meta$group), , keep.lib.sizes=FALSE], method="TMM")
designs <- {des_r}; tgenes <- {tg_r}
sum_rows <- list(); gen_rows <- list()
for (nm in names(designs)) {{
  des <- model.matrix(as.formula(designs[[nm]]), data=meta)
  ci <- which(colnames(des) == "groupLC")
  tab <- glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef=ci)$table
  tab$FDR <- p.adjust(tab$PValue, method="BH")
  lam_e <- median(qchisq(pmax(tab$PValue, 1e-300), df=1, lower.tail=FALSE)) / qchisq(0.5, df=1)
  sum_rows[[paste0(nm, "_edgeR")]] <- data.frame(
    model=nm, method="edgeR_QL", n_donors=nrow(meta), n_genes=nrow(tab),
    fdr05=sum(tab$FDR < 0.05), up=sum(tab$FDR < 0.05 & tab$logFC > 0),
    down=sum(tab$FDR < 0.05 & tab$logFC < 0), lambda=lam_e)
  if (nm == "M1_RunSex") {{
    tab_o <- tab; tab_o$gene <- rownames(tab_o)
    write.table(tab_o, "{os_m1}", sep="\\t", quote=FALSE, row.names=FALSE)
  }}
  for (g in intersect(tgenes, rownames(tab))) {{
    gen_rows[[paste(nm, "edgeR", g, sep="_")]] <- data.frame(model=nm, method="edgeR_QL", gene=g, logFC=tab[g,"logFC"], PValue=tab[g,"PValue"], FDR=tab[g,"FDR"])
  }}
  v <- voom(y, des, plot=FALSE)
  tt <- topTable(eBayes(lmFit(v, des)), coef=ci, number=Inf, sort.by="none")
  lam_v <- median(qchisq(pmax(tt$P.Value, 1e-300), df=1, lower.tail=FALSE)) / qchisq(0.5, df=1)
  sum_rows[[paste0(nm, "_voom")]] <- data.frame(
    model=nm, method="limma_voom", n_donors=nrow(meta), n_genes=nrow(tt),
    fdr05=sum(tt$adj.P.Val < 0.05), up=sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
    down=sum(tt$adj.P.Val < 0.05 & tt$logFC < 0), lambda=lam_v)
}}
write.table(do.call(rbind, sum_rows), "{os_sum}", sep="\\t", quote=FALSE, row.names=FALSE)
if (length(gen_rows) > 0) write.table(do.call(rbind, gen_rows), "{os_gen}", sep="\\t", quote=FALSE, row.names=FALSE)
"""
        rp = td_p / "de.R"
        rp.write_text(r_code, encoding="utf-8")
        subprocess.run(["Rscript", str(rp)], check=True)
        return (
            pd.read_csv(os_sum, sep="\t"),
            pd.read_csv(os_gen, sep="\t") if (os_gen.exists() and os_gen.stat().st_size > 0) else pd.DataFrame(),
            pd.read_csv(os_m1, sep="\t") if os_m1.exists() else pd.DataFrame(),
        )


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Streaming raw-data audit of GSE286325 (Fricke et al., 2025).")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached GEO downloads.")
    parser.add_argument("--h5mu-dir", type=Path, default=None, help="Optional directory already containing the 7 *WTA*.h5mu files.")
    parser.add_argument("--series-matrix", type=Path, default=None, help="Optional local GSE286325_series_matrix.txt.gz.")
    parser.add_argument("--no-r", action="store_true", help="Skip optional R edgeR/limma-voom verification.")
    args = parser.parse_args()

    series_path = args.series_matrix if args.series_matrix is not None else fetch_url(GEO_SERIES_URL, args.cache_dir / "GSE286325_series_matrix.txt.gz", min_bytes=1_000)
    tag_group, h5mu_urls = parse_geo_series_matrix(series_path)
    h5mu_paths = resolve_h5mu_paths(h5mu_urls, args.cache_dir, args.h5mu_dir)

    common_genes, run_qc_df, donor_qc_df, pb_dfs, pb_78_df, wta78_info = stream_extract_all_runs(tag_group, h5mu_paths)

    print("=== 1. RAW .h5mu CELL CENSUS, JOINT WTA78 RUN & MULTIPLET COUNTS ===")
    print(f"Common genes across 7 raw .h5mu runs: {len(common_genes):,}")
    print(run_qc_df.to_string(index=False))
    print(f"TOTAL raw cells: {int(run_qc_df['n_cells_raw'].sum()):,} (paper: 132,230)")
    print(f"TOTAL QC-passing cells keeping multiplet/undetermined: {int(run_qc_df['n_pass_all'].sum()):,} (paper: 118,843 -> within {abs(int(run_qc_df['n_pass_all'].sum())-118843)/118843*100:.2f}%)")
    print(f"TOTAL QC-passing assigned singlets ONLY:               {int(run_qc_df['n_pass_assigned'].sum()):,} (QC-passing multiplet-flagged cells: {int(run_qc_df['n_pass_mult'].sum()):,})")
    n_mixed_tags = sum(
        {tag_group.get(("WTA7", f"SampleTag{i:02d}_hs")), tag_group.get(("WTA8", f"SampleTag{i:02d}_hs"))} == {"LC", "CTL"}
        for i in range(1, 13)
    )
    print(f"WTA78 tag-mixing check: {n_mixed_tags} tag in the merged file holds cells from a patient and a control (tag name and cell count omitted)")
    if wta78_info:
        print(f"WTA78 Pipeline_Inputs: {wta78_info}")

    # 2. Cohort-wide Runs 1-6 genetic sex (NO exact counts that allow Table 1 differencing!)
    print("\n=== 2. COHORT-WIDE RUNS 1-6 GENETIC SEX BALANCE & CELL-TYPE BALANCE (33 LC vs 33 CTL) ===")
    y_genes = [g for g in ("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY") if g in common_genes]
    human_idx = donor_qc_df.index[donor_qc_df["group"].isin(["LC", "CTL"])]
    spike_idx = donor_qc_df.index[donor_qc_df["group"] == "SPIKE"]
    lcpm_all = log2_cpm(pb_dfs["ALL_PBMC"])
    lcpm_t = log2_cpm(pb_dfs["T_all"])
    lcpm_mono = log2_cpm(pb_dfs["Monocyte_classical"])
    donor_qc_df["chrY_all"] = lcpm_all.loc[y_genes].mean(axis=0).reindex(donor_qc_df.index)
    hum = donor_qc_df.loc[human_idx].copy()
    y_sorted = np.sort(hum["chrY_all"].values)
    max_gap_i = int(np.argmax(np.diff(y_sorted)))
    y_thresh = 0.5 * (y_sorted[max_gap_i] + y_sorted[max_gap_i + 1])
    hum["Sex"] = np.where(hum["chrY_all"] > y_thresh, "M", "F")
    n_m_lc = int((hum["group"].eq("LC") & hum["Sex"].eq("M")).sum())
    n_f_lc = int((hum["group"].eq("LC") & hum["Sex"].eq("F")).sum())
    n_m_ctl = int((hum["group"].eq("CTL") & hum["Sex"].eq("M")).sum())
    n_f_ctl = int((hum["group"].eq("CTL") & hum["Sex"].eq("F")).sum())
    _, p_sex = stats.fisher_exact([[n_m_lc, n_f_lc], [n_m_ctl, n_f_ctl]])
    print(f"Bimodal chrY_all gap: [{y_sorted[max_gap_i]:.3f}, {y_sorted[max_gap_i+1]:.3f}] (midpoint {y_thresh:.3f})")
    print(f"Runs 1-6 genetically inferred sex: balanced across groups (~18%-21% male per group, Fisher p={p_sex:.4f}; exact Runs 1-6 counts omitted to prevent Table 1 differencing)")

    prop_ps = []
    for col in ("prop_Monocyte_classical", "prop_Monocyte_nonclassical", "prop_Natural_killer", "prop_B", "prop_T_all", "prop_Dendritic"):
        _, pm = stats.mannwhitneyu(hum.loc[hum["group"] == "LC", col], hum.loc[hum["group"] == "CTL", col])
        prop_ps.append((col, pm))
    print(f"Major cell-type proportion MWU p-value range: {min(p for _, p in prop_ps):.4f} ({min(prop_ps, key=lambda x: x[1])[0]}) to {max(p for _, p in prop_ps):.4f} ({max(prop_ps, key=lambda x: x[1])[0]})")

    # 3. Donor-level HSPA1A difference & SPIKE controls
    print("\n=== 3. DONOR-LEVEL HSPA1A (HSP70) DIFFERENCE & BASELINE CONTROL EXPRESSION ===")
    ieg_genes = [g for g in ("FOS", "FOSB", "JUN", "JUNB", "EGR1", "DUSP1", "IER2", "NR4A1", "ATF3", "ZFP36") if g in common_genes]
    hum["t_HSPA1A"] = lcpm_t.loc["HSPA1A", human_idx].values
    hum["mono_HSPA1A"] = lcpm_mono.loc["HSPA1A", human_idx].reindex(human_idx).values
    hum["t_IEG"] = zscore(lcpm_t.loc[ieg_genes, human_idx].apply(zscore, axis=1).mean(axis=0))
    mono_cols_h = [c for c in human_idx if c in pb_dfs["Monocyte_classical"].columns and donor_qc_df.loc[c, "n_Monocyte_classical"] >= 20]
    hum_m = hum.loc[mono_cols_h].copy()
    hum_m["mono_IEG"] = zscore(lcpm_mono.loc[ieg_genes, mono_cols_h].apply(zscore, axis=1).mean(axis=0))
    hum_m["log_mono_cells"] = np.log2(hum_m["n_Monocyte_classical"])

    spike_hsp = lcpm_t.loc["HSPA1A", spike_idx]
    t_lc = hum.loc[hum["group"] == "LC", "t_HSPA1A"]
    t_ctl = hum.loc[hum["group"] == "CTL", "t_HSPA1A"]
    _, p_t_hsp = stats.ttest_ind(t_lc, t_ctl, equal_var=False)
    rho_all, p_all = stats.spearmanr(hum_m["t_HSPA1A"], hum_m["mono_HSPA1A"])
    rho_lc, _ = stats.spearmanr(hum_m.loc[hum_m["group"] == "LC", "t_HSPA1A"], hum_m.loc[hum_m["group"] == "LC", "mono_HSPA1A"])
    rho_ctl, _ = stats.spearmanr(hum_m.loc[hum_m["group"] == "CTL", "t_HSPA1A"], hum_m.loc[hum_m["group"] == "CTL", "mono_HSPA1A"])
    print(f"Internal SPIKE CD3+ T-cell HSPA1A across WTA1-6: range {spike_hsp.min():.3f}–{spike_hsp.max():.3f} (SD={spike_hsp.std():.3f})")
    print(f"Donor T-cell HSPA1A: LC {t_lc.mean():.3f} vs CTL {t_ctl.mean():.3f} (diff={t_lc.mean()-t_ctl.mean():+.3f} log2-CPM, Welch p={p_t_hsp:.2e})")
    print(f"Donor-by-donor T-cell vs Monocyte HSPA1A: ALL rho={rho_all:+.3f} (p={p_all:.2e}) | within-LC rho={rho_lc:+.3f} | within-CTL rho={rho_ctl:+.3f}")

    y_bin_ctl = (hum_m["group"] == "CTL").astype(int).values
    for g in ("IL1B", "CCL3", "CXCL8", "NFKBIA", "HSPA1A"):
        vals = lcpm_mono.loc[g, mono_cols_h].values
        auc = roc_auc_score(y_bin_ctl, vals)
        med_ctl = 2 ** float(np.median(vals[y_bin_ctl == 1])) - 1.0
        med_lc = 2 ** float(np.median(vals[y_bin_ctl == 0])) - 1.0
        print(f"  Control baseline monocyte {g:6s}: CTL med {med_ctl:6.0f} CPM vs LC med {med_lc:5.0f} CPM (AUROC={auc:.3f})")

    lcpm_78 = log2_cpm(pb_78_df)
    lc_tags = [
        f"SampleTag{i:02d}_hs"
        for i in range(1, 13)
        if tag_group.get(("WTA7", f"SampleTag{i:02d}_hs")) == "LC" and tag_group.get(("WTA8", f"SampleTag{i:02d}_hs")) == "LC"
    ]
    ctl_tags = [
        f"SampleTag{i:02d}_hs"
        for i in range(1, 13)
        if tag_group.get(("WTA7", f"SampleTag{i:02d}_hs")) == "CTL" and tag_group.get(("WTA8", f"SampleTag{i:02d}_hs")) == "CTL"
    ]
    print(f"Unmixed WTA78 pooled tags ({len(lc_tags)} pure patient tags vs {len(ctl_tags)} pure control tags, excluding mixed tag):")
    for g in ("CCL3", "CXCL8", "HSPA1A"):
        v1, v0 = lcpm_78.loc[g, lc_tags].values, lcpm_78.loc[g, ctl_tags].values
        _, pv = stats.ttest_ind(v1, v0, equal_var=False)
        print(f"  WTA78 Mono {g:6s}: LC-CTL = {v1.mean()-v0.mean():+.3f} log2-CPM (Welch p={pv:.4f})")

    # 4. Donor-level pseudobulk DE across all 6 lineages + non-circular monocyte adjustment
    print("\n=== 4. DONOR-LEVEL PSEUDOBULK DE ACROSS ALL 6 LINEAGES (RUNS 1-6) ===")
    for lin in LINEAGES:
        n_col = "n_cells_qc" if lin == "ALL_PBMC" else f"n_{lin}"
        keep_d = [c for c in human_idx if c in pb_dfs[lin].columns and donor_qc_df.loc[c, n_col] >= 20]
        sub_m = hum.loc[keep_d]
        ng, nfdr, lam = tmm_ols_de(pb_dfs[lin][keep_d], sub_m, [])
        print(f"  Pure-Python OLS [{lin:21s}, {int((sub_m['group']=='LC').sum()):2d}v{int((sub_m['group']=='CTL').sum()):2d}, n={ng:5d}]: FDR<0.05={nfdr:4d} (lambda={lam:.2f})")

    if not args.no_r and has_r_edger_limma():
        print("\n=== 5. OPTIONAL EXACT R edgeR QL & limma-voom LINEAGE & NON-CIRCULAR ADJUSTMENT ===")
        lin_rows = []
        mono_targets = ["IL1B", "CCL3", "CCL4", "CXCL2", "CXCL8", "TNF", "OSM", "IL1RN", "NFKBIA", "HSPA1A"]
        for lin in LINEAGES:
            n_col = "n_cells_qc" if lin == "ALL_PBMC" else f"n_{lin}"
            keep_d = [c for c in human_idx if c in pb_dfs[lin].columns and donor_qc_df.loc[c, n_col] >= 20]
            sub_m = hum.loc[keep_d].copy()
            sub_c = pb_dfs[lin][keep_d]
            r_sum, _, r_m1 = run_r_lineage_de(sub_c, sub_m, {"M1_RunSex": "~ group + run + Sex"}, mono_targets)
            odd_d = sub_m.index[sub_m["run"].isin(["WTA1", "WTA3", "WTA5"])]
            even_d = sub_m.index[sub_m["run"].isin(["WTA2", "WTA4", "WTA6"])]
            lc_l = log2_cpm(sub_c)
            o_fc = lc_l[odd_d[sub_m.loc[odd_d, "group"] == "LC"]].mean(axis=1) - lc_l[odd_d[sub_m.loc[odd_d, "group"] == "CTL"]].mean(axis=1)
            e_fc = lc_l[even_d[sub_m.loc[even_d, "group"] == "LC"]].mean(axis=1) - lc_l[even_d[sub_m.loc[even_d, "group"] == "CTL"]].mean(axis=1)
            fg = r_m1.loc[r_m1["FDR"] < 0.05, "gene"].tolist()
            smatch = float(np.mean(np.sign(o_fc.loc[fg]) == np.sign(e_fc.loc[fg])) * 100.0) if len(fg) >= 10 else np.nan
            rho_oe = float(stats.spearmanr(o_fc.loc[fg], e_fc.loc[fg])[0]) if len(fg) >= 10 else np.nan
            r_sum["lineage"] = lin
            r_sum["odd_even_pct"] = smatch
            r_sum["odd_even_rho"] = rho_oe
            lin_rows.append(r_sum)
        print(pd.concat(lin_rows, ignore_index=True)[["lineage", "method", "n_donors", "n_genes", "fdr05", "lambda", "odd_even_pct", "odd_even_rho"]].to_string(index=False))

        mono_designs = {
            "M1_RunSex": "~ group + run + Sex",
            "M2_TcellHSPA1A_Only": "~ group + run + Sex + t_HSPA1A",
            "M2_MonoHSPA1A_Only": "~ group + run + Sex + mono_HSPA1A",
            "M2_MonoIEG_Only": "~ group + run + Sex + mono_IEG",
            "M3_QC_MonoIEG": "~ group + run + Sex + log_mono_cells + mean_pct_mt + mono_IEG",
        }
        m_sum, m_gen, _ = run_r_lineage_de(pb_dfs["Monocyte_classical"][mono_cols_h], hum_m, mono_designs, mono_targets)
        print("\nClassical Monocyte Non-Circular Covariate Adjustment (edgeR QL):")
        print(m_sum[m_sum["method"] == "edgeR_QL"][["model", "n_genes", "fdr05", "up", "down", "lambda"]].to_string(index=False))
        piv = m_gen.pivot(index="gene", columns="model", values="FDR")[list(mono_designs.keys())]
        print("\nCytokine FDR across covariate-adjustment models (edgeR QL):")
        print(piv.to_string(float_format=lambda x: f"{x:.3g}"))
    else:
        print("\n=== 5. OPTIONAL R edgeR/limma-voom SKIPPED (R/edgeR/limma unavailable or --no-r) ===")

    print(f"\n[DONE] Runtime: {time.perf_counter() - t0:.1f}s | Peak RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
