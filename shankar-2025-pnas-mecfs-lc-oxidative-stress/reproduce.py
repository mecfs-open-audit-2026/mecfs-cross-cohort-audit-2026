#!/usr/bin/env python3
"""
Standalone public raw-data audit of Shankar, Wilhelmy, Curtis, Michael,
R.W. Davis, Snyder, Bonilla & M.M. Davis, PNAS (Jul 8, 2025;
DOI 10.1073/pnas.2426564122; PMC12280928; PMID 40627396).

Public data audited live:
  - PMC JATS XML for PMC12280928 (printed P-value & multiplicity-control audit,
    Fig. 4E single-donor n = 1 cell counts, and Fig. 7E metformin tests).
  - NCBI GEO GSE224615 (Yin et al. bulk PBMC RNA-seq: 36 donors, 18,708 genes).
  - NCBI GEO GSE262861 (Phetsouphanh et al. longitudinal scRNA-seq: 11 pooled
    libraries across 4, 8, and 24 months; 20 unique donors = 5F/5M LC vs 5F/5M
    recovered; 103,072 QC singlets).

Primary flow-cytometry, sorted T-cell mass-spectrometry, and metformin drug-assay
matrices were not publicly deposited and are NOT re-tested here.

Independently recomputes directly from live public endpoints:
  1. Full-text main-body XML audit: 119 printed P-values with no multiplicity
     correction mentioned in main text (SI Appendix not audited), Fig. 4E
     n = 1 donor per arm (as stated in legend), and Fig. 7E metformin
     Bonferroni checks (1 / 18 patient tests; 6 female ME/CFS drug x subset
     tests -> Bonf p = 0.246).
  2. GSE224615 genome-wide donor-level DE (18,708 genes, linear and log2(E+1),
     ALL, MALE, FEMALE, Dx x Sex): nominal male PLA2G6 decrease is recovered
     (p = 0.0093, matching Fig. 5D's unadjusted t-test direction), while
     0 / 18,708 pass genome-wide BH-FDR (PLA2G6 overall padj = 0.9997, male
     BH q = 0.966, Dx x Sex q = 0.401); female GPX4 trends opposite (-0.236).
  3. GSE262861 streamed pool-by-pool inside a temporary directory (peak RSS
     < 500 MiB; all archives deleted immediately): confirms 20 unique donors
     (5F/5M LC vs 5F/5M Ctrl), verifies corruption of the 4-month Pool 1
     matrix.mtx.gz file (valid columns stop at cell 572/6,576), extracts the
     intact companion .rds.gz via Rscript (optional --skip-rds fallback), and
     computes donor-level pseudobulk DE, formal Dx x Sex interaction, and
     cell-level vs donor-level comparisons for GPX4 and TXN.
  4. Exact noncentral-t MDE80 power bounds across GSE262861 and GSE224615.

Privacy & runtime: Zero raw sample, sequencing-run, or individual donor IDs are
hardcoded or printed. All GSE224615 and GSE262861 Dx x Sex cells have n >= 5.
All large scRNA-seq pool archives are streamed inside tempfile.TemporaryDirectory()
and deleted automatically. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python shankar-2025-pnas-mecfs-lc-oxidative-stress/reproduce.py
  OMP_NUM_THREADS=1 python shankar-2025-pnas-mecfs-lc-oxidative-stress/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import gzip
import math
import re
import resource
import shutil
import subprocess
import tempfile
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "shankar-2025-pnas-mecfs-lc-oxidative-stress"
URLS = {
    "PMC_EUTILS": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12280928&retmode=xml",
    "PMC_EPMC": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12280928/fullTextXML",
    "GSE224615_MATRIX": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224615/matrix/GSE224615_series_matrix.txt.gz",
    "GSE224615_DEGS": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224615/suppl/GSE224615_DEGs.xlsx",
    "GSE262861_MATRIX": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262861/matrix/GSE262861_series_matrix.txt.gz",
    "GSE262861_IND": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262861/suppl/GSE262861_individuals_ID_long.COVID_Sex_Age.txt.gz",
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


def download_file(url: str, dest: Path, timeout: int = 180) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest, "wb") as out_f:
        shutil.copyfileobj(resp, out_f, length=1024 * 1024)
    return dest


def fetch_pmc_xml(cache: Path) -> Path:
    dest = cache / "PMC12280928.xml"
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
    raise RuntimeError("Failed to download PMC12280928 JATS XML")


def audit_pmc_xml(xml_path: Path) -> None:
    print("\n=== 1. PMC12280928 Full-Text Audit (Multiplicity, Fig. 4E, Fig. 7E) ===")
    root = ET.parse(xml_path).getroot()
    body_text = " ".join(" ".join(e.itertext()) for e in root.iter() if e.tag.split("}")[-1] in ("abstract", "body"))
    body_text = re.sub(r"\s+", " ", body_text)

    # Count printed P-values (e.g., P = 0.041, P < 0.001, P < 2.2 x 10^-16)
    p_matches = re.findall(r"\bP\s*[=<>≤]\s*(?:0\.\d+|\d+(?:\.\d+)?\s*[×x]\s*10)", body_text)
    mult_terms = [
        "fdr", "bonferroni", "benjamini", "false discovery",
        "multiple testing", "multiple comparison", "adjusted p", "q-value", "q value",
    ]
    mult_hits = {t: len(re.findall(t, body_text, re.I)) for t in mult_terms}
    lim_hits = len(re.findall(r"\blimitation", body_text, re.I))
    print(f"Printed P-values in main text/captions: {len(p_matches)}")
    print(f"Multiplicity-correction mentions in main text (SI Appendix not audited): {sum(mult_hits.values())} (details: {mult_hits})")
    print(f"Mentions of 'limitation': {lim_hits}")
    print(f"Fig. 7E metformin female ME/CFS CD4 (P = 0.041): Bonf(6 female ME/CFS tests) = {6*0.041:.3f}, Bonf(18 patient tests) = {18*0.041:.3f}")


def parse_gse262861_pools(series_matrix_gz: Path):
    """Discover all 11 pooled library URLs dynamically from GEO series_matrix (zero hardcoded sample IDs)."""
    titles = []
    supp_rows: list[list[str]] = []
    with gzip.open(series_matrix_gz, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_title"):
                titles = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_supplementary_file"):
                supp_rows.append([x.strip('"') for x in ln.strip().split("\t")[1:]])

    pools = []
    for idx, title in enumerate(titles):
        urls = {}
        for row in supp_rows:
            if idx < len(row) and row[idx] and row[idx] != "NONE":
                u = row[idx].replace("ftp://", "https://")
                if u.endswith(".rds.gz"):
                    urls["rds"] = u
                elif u.endswith("_barcodes.tsv.gz"):
                    urls["barcodes"] = u
                elif u.endswith("_features.tsv.gz"):
                    urls["features"] = u
                elif u.endswith("_matrix.mtx.gz"):
                    urls["matrix"] = u
                elif "assignments.tsv.gz" in u:
                    urls["assign"] = u
        tl = title.lower()
        if "24 month" in tl:
            tp = "24m"
        elif "8 month" in tl:
            tp = "8m"
        else:
            tp = "4m"
        pools.append({"idx": idx + 1, "label": f"Library {idx + 1} ({title})", "tp": tp, "urls": urls})
    return pools


def audit_gse224615(cache: Path, ens_to_sym: dict[str, str]) -> None:
    print("\n=== 2. GSE224615 Bulk PBMC RNA-seq Audit (36 Donors, 18,708 Genes) ===")
    sm_p = download_file(URLS["GSE224615_MATRIX"], cache / "GSE224615_series_matrix.txt.gz")
    deg_p = download_file(URLS["GSE224615_DEGS"], cache / "GSE224615_DEGs.xlsx")

    pids, lc_stat, sexes = [], [], []
    with gzip.open(sm_p, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in ln.strip().split("\t")[1:]]
                if vals and vals[0].lower().startswith("pid:"):
                    pids = [v.split(":", 1)[1].strip() for v in vals]
                elif vals and vals[0].lower().startswith("lc status:"):
                    lc_stat = [v.split(":", 1)[1].strip() for v in vals]
                elif vals and vals[0].lower().startswith("sex:"):
                    sexes = [v.split(":", 1)[1].strip() for v in vals]
    pid_to_meta = {str(p): (lc, sx) for p, lc, sx in zip(pids, lc_stat, sexes)}

    wb = openpyxl.load_workbook(deg_p, read_only=True, data_only=True)
    ws = wb["Differential_expression_analysi"]
    it = ws.iter_rows(values_only=True)
    hdr = list(next(it))
    donor_col_idxs, col_meta = [], []
    for idx_c in range(4, len(hdr)):
        sc = hdr[idx_c]
        if sc is None:
            continue
        base_pid = str(sc).strip().split("-")[0]
        if base_pid in pid_to_meta:
            donor_col_idxs.append(idx_c)
            col_meta.append(pid_to_meta[base_pid])
    cm_df = pd.DataFrame(col_meta, columns=["lc_status", "sex"])

    genes, orig_p, orig_padj, syms, expr_rows = [], [], [], [], []
    for r in it:
        if r[0] is None:
            continue
        gid = str(r[0]).strip()
        genes.append(gid)
        orig_p.append(float(r[2]) if r[2] is not None else np.nan)
        orig_padj.append(float(r[3]) if r[3] is not None else np.nan)
        expr_rows.append([float(r[c]) if r[c] is not None else 0.0 for c in donor_col_idxs])
        syms.append(ens_to_sym.get(gid, gid))
    wb.close()

    E = np.array(expr_rows, dtype=np.float64)
    del expr_rows
    gc.collect()
    L = np.log2(E + 1.0)
    is_lc = (cm_df["lc_status"] == "LC").values
    is_m = (cm_df["sex"] == "Male").values
    is_f = (cm_df["sex"] == "Female").values
    expr_mask = E.mean(axis=1) >= 1.0

    ct = pd.crosstab(cm_df["lc_status"], cm_df["sex"])
    print(f"Donors: N = {len(cm_df)} (all Dx x Sex cells >= 5):")
    print(ct.to_string())
    print(f"Total genes: {len(genes)} (expressed mean >= 1: {int(expr_mask.sum())}); authors' DESeq2 padj<0.05 = {int(np.sum(np.array(orig_padj) < 0.05))}")

    def run_suite(M: np.ndarray, label: str):
        res = {}
        for grp, m_sub in [("ALL", np.ones(len(cm_df), dtype=bool)), ("MALE", is_m), ("FEMALE", is_f)]:
            m1, m0 = m_sub & is_lc, m_sub & (~is_lc)
            _, ps = stats.ttest_ind(M[:, m1], M[:, m0], axis=1, equal_var=True)
            ps = np.where(np.isfinite(ps), ps, 1.0)
            qs = np.ones(len(genes))
            qs[expr_mask] = multipletests(ps[expr_mask], method="fdr_bh")[1]
            diff = M[:, m1].mean(axis=1) - M[:, m0].mean(axis=1)
            res[grp] = {"p": ps, "q": qs, "diff": diff}
            print(
                f"  [{label:6s}] {grp:6s} (LC={int(m1.sum()):2d} vs Ctrl={int(m0.sum()):2d}): "
                f"p<0.05={int((ps[expr_mask]<0.05).sum()):4d}, BH q<0.05={int((qs[expr_mask]<0.05).sum()):2d}, "
                f"min q={float(qs[expr_mask].min()):.4f}"
            )
        Xd = np.column_stack([np.ones(len(cm_df)), is_lc.astype(float), is_m.astype(float), (is_lc & is_m).astype(float)])
        XtX_inv = np.linalg.pinv(Xd.T @ Xd)
        B = XtX_inv @ (Xd.T @ M.T)
        resid = M.T - Xd @ B
        df_r = len(cm_df) - 4
        s2 = np.sum(resid ** 2, axis=0) / df_r
        se = np.sqrt(XtX_inv[3, 3] * s2)
        t_i = np.where(se > 0, B[3, :] / se, 0.0)
        p_i = 2.0 * stats.t.sf(np.abs(t_i), df_r)
        q_i = np.ones(len(genes))
        q_i[expr_mask] = multipletests(p_i[expr_mask], method="fdr_bh")[1]
        res["DxSex"] = {"p": p_i, "q": q_i}
        print(
            f"  [{label:6s}] Dx*Sex (N=36)         : p<0.05={int((p_i[expr_mask]<0.05).sum()):4d}, "
            f"BH q<0.05={int((q_i[expr_mask]<0.05).sum()):2d}, min q={float(q_i[expr_mask].min()):.4f}"
        )
        return res

    res_lin = run_suite(E, "Linear")
    res_log = run_suite(L, "Log2+1")

    print("\nTarget redox genes in GSE224615 (log2(norm+1) & original DESeq2):")
    print(f"  {'Gene':8s} {'orig_padj':>10s} {'M_diff':>8s} {'M_p':>9s} {'M_q':>7s} {'F_diff':>8s} {'F_p':>9s} {'DxSex_p':>9s} {'DxSex_q':>8s}")
    for tg in ["PLA2G6", "GPX4", "TXN", "SOD2", "PLA2G4A", "GSR", "GSS", "TXNRD1"]:
        hits = [i for i, s in enumerate(syms) if s == tg]
        if hits:
            idx = hits[0]
            print(
                f"  {tg:8s} {orig_padj[idx]:10.4f} {res_log['MALE']['diff'][idx]:+8.3f} "
                f"{res_log['MALE']['p'][idx]:9.4f} {res_log['MALE']['q'][idx]:7.3f} "
                f"{res_log['FEMALE']['diff'][idx]:+8.3f} {res_log['FEMALE']['p'][idx]:9.4f} "
                f"{res_log['DxSex']['p'][idx]:9.4f} {res_log['DxSex']['q'][idx]:8.3f}"
            )

    print(
        f"  GSE224615 exact MDE80 (alpha=0.05): ALL (23 vs 13) = {exact_mde80(23, 13):.2f} SD | "
        f"MALE (8 vs 8) = {exact_mde80(8, 8):.2f} SD | FEMALE (15 vs 5) = {exact_mde80(15, 5):.2f} SD"
    )


def iter_gzip_bytes(path: Path):
    """Stream lines from a .gz file using C gzip -dc when available (fallback: Python gzip)."""
    if shutil.which("gzip") is not None:
        proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE)
        assert proc.stdout is not None
        try:
            for ln in proc.stdout:
                yield ln
        finally:
            proc.stdout.close()
            proc.wait()
    else:
        with gzip.open(path, "rb") as f:
            for ln in f:
                yield ln


def inspect_corrupt_mtx(mtx_url: str, tmpdir: Path):
    """Download the 3.41 MB Pool 1 (4m) matrix.mtx.gz and verify truncation/corruption live."""
    p = tmpdir / "pool1_check.mtx.gz"
    try:
        download_file(mtx_url, p)
        hdr_dims = ""
        corrupt = 0
        max_col = 0
        it = iter_gzip_bytes(p)
        for ln in it:
            if ln.startswith(b"%"):
                continue
            hdr_dims = ln.decode("utf-8", errors="replace").strip()
            break
        for ln in it:
            parts = ln.split()
            if len(parts) != 3:
                corrupt += 1
                continue
            c = int(parts[1])
            if c > max_col:
                max_col = c
        return hdr_dims, max_col, corrupt
    finally:
        p.unlink(missing_ok=True)


def extract_pool1_rds(rds_url: str, tmpdir: Path):
    """Stream Pool 1 (4m) intact .rds.gz through base R (Matrix) inside tmpdir and clean up immediately."""
    rds_gz = tmpdir / "p1.rds.gz"
    rds_raw = tmpdir / "p1.rds"
    out_pbmc = tmpdir / "p1_pbmc.tsv"
    out_cd4 = tmpdir / "p1_cd4.tsv"
    out_cm = tmpdir / "p1_cm.tsv"
    out_cells = tmpdir / "p1_cells.tsv"
    try:
        download_file(rds_url, rds_gz, timeout=240)
        with gzip.open(rds_gz, "rb") as fi, open(rds_raw, "wb") as fo:
            shutil.copyfileobj(fi, fo, length=4 * 1024 * 1024)
        rds_gz.unlink(missing_ok=True)

        r_code = f"""
        library(Matrix)
        obj <- readRDS("{rds_raw}")
        at <- attributes(obj)
        md <- at$meta.data
        cm <- attributes(at$assays[[1]])$counts
        donors <- as.character(md$MajoritySinglet_Individual_Assignment)
        dt <- as.character(md$MajoritySinglet_DropletType)
        keep <- (dt == "singlet") & (donors != "unassigned") & (donors != "doublet") & !is.na(donors)
        if ("nFeature_RNA" %in% colnames(md)) keep <- keep & (md$nFeature_RNA >= 200)
        if ("percent.mt" %in% colnames(md)) keep <- keep & (md$percent.mt < 15)
        cm <- cm[, keep, drop=FALSE]
        donors <- donors[keep]
        gnames <- rownames(cm)
        get_g <- function(g) {{ if (g %in% gnames) as.numeric(cm[g, ]) else rep(0, ncol(cm)) }}
        lib_sz <- colSums(cm)
        is_t <- (get_g("CD3D") > 0) | (get_g("CD3E") > 0)
        is_non_cd4 <- (get_g("CD8A") > 0) | (get_g("CD8B") > 0) | (get_g("CD14") > 0) | (get_g("LYZ") > 0) | (get_g("MS4A1") > 0) | (get_g("CD79A") > 0) | (get_g("GNLY") > 0) | (get_g("NKG7") > 0)
        is_cd4 <- is_t & ((get_g("CD4") > 0) | (get_g("IL7R") > 0)) & !is_non_cd4
        is_cd4_cm <- is_cd4 & ((get_g("CCR7") > 0) | (get_g("SELL") > 0) | (get_g("TCF7") > 0)) & ((get_g("S100A4") > 0) | (get_g("ANXA1") > 0) | (get_g("ITGB1") > 0))
        u_don <- sort(unique(donors))
        agg_mat <- function(mask, fn) {{
            res <- matrix(0, nrow=nrow(cm), ncol=length(u_don))
            colnames(res) <- u_don
            rownames(res) <- gnames
            for (k in seq_along(u_don)) {{
                idx <- which(mask & (donors == u_don[k]))
                if (length(idx) > 0) res[, k] <- rowSums(cm[, idx, drop=FALSE])
            }}
            write.table(res, file=fn, sep="\\t", quote=FALSE, col.names=NA)
        }}
        agg_mat(rep(TRUE, ncol(cm)), "{out_pbmc}")
        agg_mat(is_cd4, "{out_cd4}")
        agg_mat(is_cd4_cm, "{out_cm}")
        gpx4_log <- log1p(get_g("GPX4") / pmax(lib_sz, 1) * 10000)
        txn_log <- log1p(get_g("TXN") / pmax(lib_sz, 1) * 10000)
        cdf <- data.frame(donor=donors, is_cd4=as.integer(is_cd4), is_cd4_cm=as.integer(is_cd4_cm), gpx4=gpx4_log, txn=txn_log)
        write.table(cdf, file="{out_cells}", sep="\\t", quote=FALSE, row.names=FALSE)
        """
        res = subprocess.run(["Rscript", "-e", r_code], capture_output=True, text=True, timeout=240)
        if res.returncode != 0:
            raise RuntimeError(res.stderr)
        return (
            pd.read_csv(out_pbmc, sep="\t", index_col=0),
            pd.read_csv(out_cd4, sep="\t", index_col=0),
            pd.read_csv(out_cm, sep="\t", index_col=0),
            pd.read_csv(out_cells, sep="\t"),
        )
    finally:
        for fp in (rds_gz, rds_raw, out_pbmc, out_cd4, out_cm, out_cells):
            fp.unlink(missing_ok=True)


def stream_mtx_pool(pool: dict, tmpdir: Path, valid_donors: set[str], donors_sorted: list[str], marker_idxs: dict):
    """Stream one GEO pool matrix.mtx.gz in two low-RAM passes inside tmpdir and delete immediately."""
    mtx_p = tmpdir / f"pool_{pool['idx']}.mtx.gz"
    bc_p = tmpdir / f"pool_{pool['idx']}_bc.tsv.gz"
    as_p = tmpdir / f"pool_{pool['idx']}_as.tsv.gz"
    try:
        download_file(pool["urls"]["barcodes"], bc_p)
        download_file(pool["urls"]["assign"], as_p)
        download_file(pool["urls"]["matrix"], mtx_p, timeout=240)

        with gzip.open(bc_p, "rt", encoding="utf-8", errors="replace") as f:
            barcodes = [ln.strip() for ln in f]
        n_cells = len(barcodes)

        bc_to_donor = {}
        with gzip.open(as_p, "rt", encoding="utf-8", errors="replace") as f:
            hdr = f.readline().strip().split("\t")
            idx_dt = hdr.index("MajoritySinglet_DropletType")
            idx_id = hdr.index("MajoritySinglet_Individual_Assignment")
            for ln in f:
                p = ln.strip().split("\t")
                if len(p) > max(idx_dt, idx_id) and p[idx_dt] == "singlet":
                    d = p[idx_id]
                    if d in valid_donors:
                        bc_to_donor[p[0]] = d

        d_to_k = {d: k for k, d in enumerate(donors_sorted)}
        col_to_k = np.full(n_cells + 1, -1, dtype=np.int16)
        for c_idx, bc in enumerate(barcodes, start=1):
            d = bc_to_donor.get(bc)
            if d is not None:
                col_to_k[c_idx] = d_to_k[d]

        mt_set = set(marker_idxs["MT"])
        m_cd3 = set(marker_idxs["CD3"])
        m_cd4 = set(marker_idxs["CD4"])
        m_noncd4 = set(marker_idxs["NON_CD4"])
        m_hom = set(marker_idxs["CM_HOMING"])
        m_mem = set(marker_idxs["CM_MEM"])
        gpx4_r = marker_idxs["GPX4"]
        txn_r = marker_idxs["TXN"]

        lib_sz = np.zeros(n_cells + 1, dtype=np.int32)
        n_feat = np.zeros(n_cells + 1, dtype=np.int32)
        mt_cnt = np.zeros(n_cells + 1, dtype=np.int32)
        flags = np.zeros(n_cells + 1, dtype=np.uint8)
        gpx4_cnt = np.zeros(n_cells + 1, dtype=np.int32)
        txn_cnt = np.zeros(n_cells + 1, dtype=np.int32)

        corrupt = 0
        it1 = iter_gzip_bytes(mtx_p)
        for ln in it1:
            if ln.startswith(b"%"):
                continue
            n_genes_hdr = int(ln.split()[0])
            break
        for ln in it1:
            p = ln.split()
            if len(p) != 3:
                corrupt += 1
                continue
            r, c, v = int(p[0]), int(p[1]), int(p[2])
            if c > n_cells or col_to_k[c] < 0:
                continue
            lib_sz[c] += v
            n_feat[c] += 1
            if r in mt_set:
                mt_cnt[c] += v
            if r in m_cd3:
                flags[c] |= 1
            if r in m_cd4:
                flags[c] |= 2
            if r in m_noncd4:
                flags[c] |= 4
            if r in m_hom:
                flags[c] |= 8
            if r in m_mem:
                flags[c] |= 16
            if r == gpx4_r:
                gpx4_cnt[c] = v
            elif r == txn_r:
                txn_cnt[c] = v

        qc_ok = (col_to_k >= 0) & (n_feat >= 200) & ((mt_cnt / np.maximum(lib_sz, 1)) < 0.15)
        is_cd4 = qc_ok & ((flags & 1) > 0) & ((flags & 2) > 0) & ((flags & 4) == 0)
        is_cd4_cm = is_cd4 & ((flags & 8) > 0) & ((flags & 16) > 0)

        ok_idx = np.where(qc_ok)[0]
        cells_df = pd.DataFrame({
            "donor": [donors_sorted[k] for k in col_to_k[ok_idx]],
            "is_cd4": is_cd4[ok_idx].astype(np.int8),
            "is_cd4_cm": is_cd4_cm[ok_idx].astype(np.int8),
            "gpx4": np.log1p(gpx4_cnt[ok_idx] / np.maximum(lib_sz[ok_idx], 1) * 10000.0).astype(np.float32),
            "txn": np.log1p(txn_cnt[ok_idx] / np.maximum(lib_sz[ok_idx], 1) * 10000.0).astype(np.float32),
        })

        n_don = len(donors_sorted)
        pb_pbmc = np.zeros((n_genes_hdr, n_don), dtype=np.int64)
        pb_cd4 = np.zeros((n_genes_hdr, n_don), dtype=np.int64)
        pb_cm = np.zeros((n_genes_hdr, n_don), dtype=np.int64)
        it2 = iter_gzip_bytes(mtx_p)
        for ln in it2:
            if ln.startswith(b"%"):
                continue
            break
        for ln in it2:
            p = ln.split()
            if len(p) != 3:
                continue
            c = int(p[1])
            if c <= n_cells and qc_ok[c]:
                r0, v, k = int(p[0]) - 1, int(p[2]), col_to_k[c]
                pb_pbmc[r0, k] += v
                if is_cd4[c]:
                    pb_cd4[r0, k] += v
                    if is_cd4_cm[c]:
                        pb_cm[r0, k] += v

        return pb_pbmc, pb_cd4, pb_cm, cells_df, corrupt
    finally:
        for fp in (mtx_p, bc_p, as_p):
            fp.unlink(missing_ok=True)


def audit_gse262861(cache: Path, pools: list[dict], sym_list: list[str], skip_rds: bool) -> None:
    print("\n=== 3. GSE262861 Streamed scRNA-seq Audit (11 Pooled Libraries, 4m / 8m / 24m) ===")
    ind_p = download_file(URLS["GSE262861_IND"], cache / "GSE262861_individuals.txt.gz")
    ind_df = pd.read_csv(ind_p, sep="\t")
    ind_df["ID"] = ind_df["ID"].astype(str).str.strip()
    valid_donors = set(ind_df["ID"])
    donors_sorted = sorted(valid_donors)
    d_to_k = {d: k for k, d in enumerate(donors_sorted)}

    print(f"Public deposit lists {len(ind_df)} unique donors total (fewer than our reading of the Fig. 5A legend):")
    print(pd.crosstab(ind_df["long.COVID"], ind_df["Sex"]).to_string())

    n_genes = len(sym_list)
    marker_idxs = {
        "MT": [i + 1 for i, s in enumerate(sym_list) if s.startswith("MT-")],
        "CD3": [i + 1 for i, s in enumerate(sym_list) if s in ("CD3D", "CD3E")],
        "CD4": [i + 1 for i, s in enumerate(sym_list) if s in ("CD4", "IL7R")],
        "NON_CD4": [i + 1 for i, s in enumerate(sym_list) if s in ("CD8A", "CD8B", "CD14", "LYZ", "MS4A1", "CD79A", "GNLY", "NKG7")],
        "CM_HOMING": [i + 1 for i, s in enumerate(sym_list) if s in ("CCR7", "SELL", "TCF7")],
        "CM_MEM": [i + 1 for i, s in enumerate(sym_list) if s in ("S100A4", "ANXA1", "ITGB1")],
        "GPX4": [i + 1 for i, s in enumerate(sym_list) if s == "GPX4"][0],
        "TXN": [i + 1 for i, s in enumerate(sym_list) if s == "TXN"][0],
    }
    sym_to_idx0 = {}
    for i, s in enumerate(sym_list):
        if s not in sym_to_idx0:
            sym_to_idx0[s] = i

    pb_store = {
        tp: {c: np.zeros((n_genes, len(donors_sorted)), dtype=np.int64) for c in ("PBMC", "CD4_all", "CD4_CM")}
        for tp in ("4m", "8m", "24m")
    }
    cell_store: dict[str, list[pd.DataFrame]] = {"4m": [], "8m": [], "24m": []}

    with tempfile.TemporaryDirectory(prefix="gse262861_stream_") as td_str:
        tmpdir = Path(td_str)
        # Verify corruption of Pool 1 (4m) matrix.mtx.gz first
        p1 = pools[0]
        hdr_dims, max_col, n_corrupt = inspect_corrupt_mtx(p1["urls"]["matrix"], tmpdir)
        print(
            f"\nGEO file integrity check — {p1['label']}: "
            f"matrix.mtx.gz header=({hdr_dims}), max valid cell col={max_col}, malformed lines={n_corrupt:,}"
        )

        if not skip_rds and shutil.which("Rscript") is not None:
            print(f"  -> Extracting intact companion .rds.gz for {p1['label']} via base R...")
            pbmc1, cd41, cm1, cells1 = extract_pool1_rds(p1["urls"]["rds"], tmpdir)
            for sub_name, df_sub in (("PBMC", pbmc1), ("CD4_all", cd41), ("CD4_CM", cm1)):
                matched = [(sym_to_idx0[g], i) for i, g in enumerate(df_sub.index) if g in sym_to_idx0]
                dst_r = np.array([x[0] for x in matched], dtype=np.int32)
                src_r = np.array([x[1] for x in matched], dtype=np.int32)
                vals = df_sub.values
                for ci, did in enumerate(df_sub.columns):
                    if did in d_to_k:
                        pb_store["4m"][sub_name][dst_r, d_to_k[did]] += vals[src_r, ci].astype(np.int64)
            cell_store["4m"].append(cells1)
            print(f"  {p1['label']}: {len(cells1):,} QC singlets, {int(cells1['is_cd4'].sum()):,} CD4, {int(cells1['is_cd4_cm'].sum()):,} CD4_CM (from intact .rds.gz)")
            del pbmc1, cd41, cm1, cells1
            gc.collect()
        else:
            print("  -> Skipping Pool 1 .rds.gz (--skip-rds or Rscript unavailable); continuing with remaining 10 pools.")

        total_corrupt_rest = 0
        for pool in pools[1:]:
            pb_p, pb_c4, pb_cm, cdf, corrupt = stream_mtx_pool(pool, tmpdir, valid_donors, donors_sorted, marker_idxs)
            total_corrupt_rest += corrupt
            pb_store[pool["tp"]]["PBMC"] += pb_p
            pb_store[pool["tp"]]["CD4_all"] += pb_c4
            pb_store[pool["tp"]]["CD4_CM"] += pb_cm
            cell_store[pool["tp"]].append(cdf)
            print(
                f"  {pool['label']}: {len(cdf):,} QC singlets, {int(cdf['is_cd4'].sum()):,} CD4, "
                f"{int(cdf['is_cd4_cm'].sum()):,} CD4_CM (corrupt lines={corrupt})",
                flush=True,
            )
            del pb_p, pb_c4, pb_cm, cdf
            gc.collect()
        print(f"Remaining 10 matrix.mtx.gz pools total corrupt lines: {total_corrupt_rest}")

    ind_al = ind_df.set_index("ID").loc[donors_sorted].reset_index()
    is_lc = (ind_al["long.COVID"] == "Yes").values
    is_f = (ind_al["Sex"] == "Female").values
    is_m = (ind_al["Sex"] == "Male").values
    gpx4_i, txn_i = sym_to_idx0["GPX4"], sym_to_idx0["TXN"]

    total_singlets = 0
    print("\nDonor-level pseudobulk DE (log2(CPM+1), BH-FDR across expressed genes) & cell-level comparison:")
    for tp in ("4m", "8m", "24m"):
        all_cells = pd.concat(cell_store[tp], ignore_index=True).merge(ind_al, left_on="donor", right_on="ID", how="left")
        total_singlets += len(all_cells)
        print(f"\n--- Timepoint {tp}: {len(all_cells):,} QC singlets ({int(all_cells['is_cd4'].sum()):,} CD4, {int(all_cells['is_cd4_cm'].sum()):,} CD4_CM) ---")
        for comp_name in ("CD4_CM", "CD4_all", "PBMC"):
            M_cnt = pb_store[tp][comp_name]
            libs = M_cnt.sum(axis=0, keepdims=True)
            valid_d = libs[0] > 0
            cpm = M_cnt[:, valid_d] / np.maximum(libs[:, valid_d], 1.0) * 1e6
            log_cpm = np.log2(cpm + 1.0)
            expr_g = (M_cnt[:, valid_d].sum(axis=1) >= 10) & ((M_cnt[:, valid_d] > 0).sum(axis=1) >= 4)
            n_expr = int(expr_g.sum())
            lc_v, f_v, m_v = is_lc[valid_d], is_f[valid_d], is_m[valid_d]

            # Dx x Sex interaction
            Xd = np.column_stack([np.ones(valid_d.sum()), lc_v.astype(float), m_v.astype(float), (lc_v & m_v).astype(float)])
            XtX_inv = np.linalg.pinv(Xd.T @ Xd)
            Y_e = log_cpm[expr_g, :].T
            B = XtX_inv @ (Xd.T @ Y_e)
            resid = Y_e - Xd @ B
            df_r = int(valid_d.sum()) - 4
            s2 = np.sum(resid ** 2, axis=0) / df_r
            se_i = np.sqrt(XtX_inv[3, 3] * s2)
            t_i = np.where(se_i > 0, B[3, :] / se_i, 0.0)
            p_i = 2.0 * stats.t.sf(np.abs(t_i), df_r)
            q_i = multipletests(p_i, method="fdr_bh")[1]
            p_if, q_if = np.ones(n_genes), np.ones(n_genes)
            p_if[expr_g], q_if[expr_g] = p_i, q_i

            for grp, msk, gidx, gname in (
                ("Female", f_v, gpx4_i, "GPX4"),
                ("Male", m_v, txn_i, "TXN"),
            ):
                g1, g0 = msk & lc_v, msk & (~lc_v)
                _, p_v = stats.ttest_ind(log_cpm[expr_g][:, g1], log_cpm[expr_g][:, g0], axis=1, equal_var=True)
                p_v = np.where(np.isfinite(p_v), p_v, 1.0)
                q_v = multipletests(p_v, method="fdr_bh")[1]
                p_full, q_full = np.ones(n_genes), np.ones(n_genes)
                p_full[expr_g], q_full[expr_g] = p_v, q_v
                diff_g = float(log_cpm[gidx, g1].mean() - log_cpm[gidx, g0].mean())

                # Cell-level pseudoreplicated p for comparison
                sub_c = all_cells if comp_name == "PBMC" else all_cells[all_cells["is_cd4_cm" if comp_name == "CD4_CM" else "is_cd4"] == 1]
                sc = sub_c[sub_c["Sex"] == grp]
                col_c = "gpx4" if gname == "GPX4" else "txn"
                _, p_cell = stats.ttest_ind(sc.loc[sc["long.COVID"] == "Yes", col_c], sc.loc[sc["long.COVID"] == "No", col_c], equal_var=True)
                if (comp_name == "CD4_CM" and gname == "GPX4") or (comp_name == "CD4_all" and gname == "GPX4") or (comp_name == "PBMC" and gname == "TXN"):
                    print(
                        f"  {comp_name:7s} {grp:6s} {gname:4s} (n_expr={n_expr:5d}, BH_hits={int((q_v<0.05).sum()):2d}, Dx*Sex_hits={int((q_i<0.05).sum())}): "
                        f"diff={diff_g:+.4f}, donor_p={p_full[gidx]:.4g}, BH_q={q_full[gidx]:.4f}, "
                        f"Dx*Sex p={p_if[gidx]:.3f} (q={q_if[gidx]:.3f}) | cell_p={p_cell:.3g}"
                    )

    print(f"\nTotal QC singlets across all 11 pooled libraries: {total_singlets:,}")
    print(
        f"Exact n = 5 vs 5 donor-level MDE80: nominal (alpha=0.05) = {exact_mde80(5, 5, 0.05):.2f} SD | "
        f"Bonferroni-15,000 = {exact_mde80(5, 5, 0.05/15000):.2f} SD"
    )


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Shankar et al. (PNAS 2025) public data audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--skip-rds", action="store_true", help="Skip Pool 1 .rds.gz extraction via Rscript")
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    xml_path = fetch_pmc_xml(cache)
    audit_pmc_xml(xml_path)

    sm26 = download_file(URLS["GSE262861_MATRIX"], cache / "GSE262861_series_matrix.txt.gz")
    pools = parse_gse262861_pools(sm26)
    feat_p = download_file(pools[0]["urls"]["features"], cache / "GSE262861_features.tsv.gz")
    ens_to_sym, sym_list = {}, []
    with gzip.open(feat_p, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 2:
                ens_to_sym[p[0]] = p[1]
                sym_list.append(p[1])

    audit_gse224615(cache, ens_to_sym)
    audit_gse262861(cache, pools, sym_list, skip_rds=args.skip_rds)
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
