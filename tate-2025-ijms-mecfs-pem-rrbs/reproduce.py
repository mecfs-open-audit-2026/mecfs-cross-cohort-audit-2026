#!/usr/bin/env python3
"""
Standalone public raw-data audit of Sharma, Hodges, Peppercorn, Davis, Edgar,
Rodger, Chatterjee & Tate, International Journal of Molecular Sciences
(Sep 3, 2025; DOI 10.3390/ijms26178563; PMC12429597; GEO GSE304805).

Public data (downloaded live):
  - GEO GSE304805 processed DMAP2 RRBS fragment matrices:
      * GSE304805_ME_PEM_PBMC_processed.txt.gz (five ME/CFS patients across
        0 h, 24 h, and 48 h of a two-day CPET protocol)
      * GSE304805_Controls_PEM_PBMC_processed.txt.gz (adjunct control group)
  - PMC12429597 JATS XML full text (Table 2 promoters and Methods disclosures).
  - MDPI supplementary workbook (ijms-26-08563-s001.zip ->
    TatePEM manuscript supplementar tables.xlsx: Tables S1, S5, S6, S9).

Recomputes live:
  1. Exact reproduction of DMAP2 complete-fragment counts (188,343 ME/CFS
     fragments, 5,272 nominal p < 0.05 hits, 211 overlapping control hits) and
     Figure 3A circular z-scaled PCA variance (49.2%).
  2. Genome-wide Benjamini-Hochberg FDR across DMAP2 unpaired F(2, 12),
     recomputed unpaired F(2, 12), donor-blocked repeated-measures ANOVA
     F(2, 8), and split-plot Group x Time interactions across 185,205 shared
     fragments (0/188,343 and 0/185,205 survive 5% or 10% FDR).
  3. Variance decomposition across the genome (global SS share: Donor 57.7%,
     Residual 34.4%, Timepoint 8.0%) and unsupervised all-fragment PCA
     (separating donors rather than exercise timepoints).
  4. Within-donor timepoint randomization test (200 permutations), showing that
     random timepoint shuffles match or exceed observed DMF counts and produce
     virtually identical circular-PCA timepoint separation.
  5. All-female chrX intermediate-methylation (20-80%) bias driving strong chrX
     enrichment in Table S1 (29/205) and headline Table 2 (8/24).
  6. Supplementary curation errors (Table S6 duplicates Table S5 cell-for-cell;
     Table S9 mistitled "Late Response" instead of Gradual response) and exact
     within-ME statistical power (MDE80 via nct.sf + finite lower tail).

Privacy & scope: Zero raw participant labels, GEO GSM accessions, individual
CPET measurements, or small-cell (< 5) participant counts are printed or stored
in code. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python tate-2025-ijms-mecfs-pem-rrbs/reproduce.py
  OMP_NUM_THREADS=1 python tate-2025-ijms-mecfs-pem-rrbs/reproduce.py --cache-dir /path/to/cache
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
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import optimize, stats
from sklearn.metrics import silhouette_score

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "tate-2025-ijms-mecfs-pem-rrbs"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12429597.1/PMC12429597.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12429597&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12429597/fullTextXML",
]
ZIP_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12429597.1/ijms-26-08563-s001.zip",
    "https://www.mdpi.com/1422-0067/26/17/8563/s1",
]
GEO_ME_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304805/suppl/GSE304805_ME_PEM_PBMC_processed.txt.gz",
]
GEO_HC_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304805/suppl/GSE304805_Controls_PEM_PBMC_processed.txt.gz",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 120) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:20].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML error page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def exact_mde80_paired(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact paired two-sided t-test MDE80 (Cohen's d_z) via nct.sf + finite lower tail."""
    df = n - 1
    tc = float(stats.t.isf(alpha / 2.0, df))

    def obj(ncp: float) -> float:
        pos = float(stats.nct.sf(tc, df, ncp))
        neg_raw = float(stats.nct.cdf(-tc, df, ncp))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    hi = 5.0
    while obj(hi) < 0.0 and hi < 1e6:
        hi *= 2.0
    return float(optimize.brentq(obj, 1e-6, hi)) / math.sqrt(n)


def exact_mde80_f(dfn: int, dfd: int, n_obs: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact noncentral-F MDE80 expressed as Cohen's f = sqrt(lambda / n_obs)."""
    fc = float(stats.f.isf(alpha, dfn, dfd))

    def obj(lam: float) -> float:
        return float(stats.ncf.sf(fc, dfn, dfd, lam)) - power

    hi = 10.0
    while obj(hi) < 0.0 and hi < 1e8:
        hi *= 2.0
    return math.sqrt(float(optimize.brentq(obj, 1e-6, hi)) / n_obs)


def detect_timepoint_columns(gz_path: Path) -> tuple[list[str], int]:
    """Detect longitudinal sample columns dynamically without hardcoding donor IDs."""
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
    by_tp = {"0hr": [], "24hr": [], "48hr": []}
    for col in header:
        if col.startswith(("Count_", "Meth_")):
            continue
        for tp in ("0hr", "24hr", "48hr"):
            if col.endswith("_" + tp):
                by_tp[tp].append(col)
                break
    # Align donors in consistent order across all three timepoints
    donors_0 = [c[: -len("_0hr")] for c in by_tp["0hr"]]
    donors_24 = [c[: -len("_24hr")] for c in by_tp["24hr"]]
    donors_48 = [c[: -len("_48hr")] for c in by_tp["48hr"]]
    assert donors_0 == donors_24 == donors_48 and len(donors_0) >= 2
    ordered = by_tp["0hr"] + by_tp["24hr"] + by_tp["48hr"]
    return ordered, len(donors_0)


def load_complete_dmap2(gz_path: Path, sample_cols: list[str], extra_cols: list[str]) -> tuple[dict, int]:
    """Stream DMAP2 processed file in chunks to keep peak RSS well under 1 GiB."""
    usecols = extra_cols + sample_cols
    total_rows = 0
    y_parts: list[np.ndarray] = []
    meta_parts: dict[str, list[np.ndarray]] = {c: [] for c in extra_cols}
    for chunk in pd.read_csv(gz_path, sep="\t", usecols=usecols, low_memory=False, chunksize=50000):
        total_rows += len(chunk)
        valid = chunk[sample_cols].notna().all(axis=1)
        if not valid.any():
            continue
        sub = chunk.loc[valid]
        y_parts.append(sub[sample_cols].to_numpy(dtype=np.float32))
        for c in extra_cols:
            meta_parts[c].append(sub[c].to_numpy())
    out = {c: np.concatenate(meta_parts[c]) for c in extra_cols}
    out["Y_flat"] = np.concatenate(y_parts, axis=0)
    return out, total_rows


def vectorized_unpaired_anova_3g(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Y shape (N, 3, K) -> unpaired one-way ANOVA F(2, 3*K - 3) and p-values."""
    _, G, K = Y.shape
    grand = Y.mean(axis=(1, 2), keepdims=True)
    gmean = Y.mean(axis=2, keepdims=True)
    ss_b = K * np.sum((gmean - grand) ** 2, axis=(1, 2))
    ss_w = np.sum((Y - gmean) ** 2, axis=(1, 2))
    dfn, dfd = G - 1, G * (K - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (ss_b / dfn) / (ss_w / dfd)
    F = np.where(ss_w == 0, np.where(ss_b == 0, 0.0, np.inf), F)
    return F, stats.f.sf(F, dfn, dfd)


def vectorized_rm_anova_3t(Y: np.ndarray):
    """Y shape (N, 3, K) -> donor-blocked RM-ANOVA F(2, 2*(K-1)) and SS components."""
    _, T, K = Y.shape
    grand = Y.mean(axis=(1, 2), keepdims=True)
    tmean = Y.mean(axis=2, keepdims=True)
    dmean = Y.mean(axis=1, keepdims=True)
    ss_tot = np.sum((Y - grand) ** 2, axis=(1, 2))
    ss_time = K * np.sum((tmean - grand) ** 2, axis=(1, 2))
    ss_donor = T * np.sum((dmean - grand) ** 2, axis=(1, 2))
    ss_err = np.maximum(0.0, ss_tot - ss_time - ss_donor)
    dfn, dfd = T - 1, (T - 1) * (K - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (ss_time / dfn) / (ss_err / dfd)
    F = np.where(ss_err == 0, np.where(ss_time == 0, 0.0, np.inf), F)
    return F, stats.f.sf(F, dfn, dfd), ss_time, ss_donor, ss_err, ss_tot


def pca_timepoint_metrics(X_samples_by_feat: np.ndarray, time_labels: np.ndarray, zscale: bool = False):
    X = X_samples_by_feat.astype(np.float64, copy=True)
    X -= X.mean(axis=0, keepdims=True)
    if zscale:
        sd = X.std(axis=0, ddof=1, keepdims=True)
        X /= np.where(sd > 0, sd, 1.0)
    U, s, _ = np.linalg.svd(X, full_matrices=False)
    var = s ** 2
    var_ratio = var / var.sum()
    pc12 = U[:, :2] * s[:2]
    sil = float(silhouette_score(pc12, time_labels))
    grand = pc12.mean(axis=0)
    ss_b = 0.0
    ss_w = 0.0
    for t in np.unique(time_labels):
        pts = pc12[time_labels == t]
        mu = pts.mean(axis=0)
        ss_b += len(pts) * float(np.sum((mu - grand) ** 2))
        ss_w += float(np.sum((pts - mu) ** 2))
    f_ratio = (ss_b / 2.0) / (ss_w / (len(time_labels) - 3))
    return float(var_ratio[0]), float(var_ratio[1]), float(var_ratio[0] + var_ratio[1]), sil, float(f_ratio)


def parse_table2_promoters(xml_path: Path) -> list[tuple[str, int, int, str]]:
    """Extract the 24 Table 2 promoter fragment coordinates directly from PMC XML."""
    root = ET.parse(xml_path).getroot()
    coords: list[tuple[str, int, int, str]] = []
    for tw in root.findall(".//table-wrap"):
        lbl = "".join(tw.find("label").itertext()).strip() if tw.find("label") is not None else ""
        if lbl != "Table 2":
            continue
        for tr in tw.findall(".//tbody/tr"):
            cells = [re.sub(r"\s+", " ", "".join(td.itertext())).strip() for td in tr.findall("td")]
            if len(cells) >= 9:
                chr_s = cells[0].upper().replace("CHR", "").strip()
                start = int(re.sub(r"[^\d]", "", cells[1]))
                end = int(re.sub(r"[^\d]", "", cells[2]))
                gene = cells[8].strip()
                coords.append((chr_s, start, end, gene))
    return coords


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Sharma/Chatterjee/Tate (IJMS 2025) PEM RRBS audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12429597 XML, MDPI supplementary workbook, and GEO GSE304805 files...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12429597.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "ijms-26-08563-s001.zip", magic=b"PK")
    me_gz = download_with_fallback(GEO_ME_URLS, cache / "GSE304805_ME_PEM_PBMC_processed.txt.gz", magic=b"\x1f\x8b")
    hc_gz = download_with_fallback(GEO_HC_URLS, cache / "GSE304805_Controls_PEM_PBMC_processed.txt.gz", magic=b"\x1f\x8b")

    xlsx_path = cache / "TatePEM_supp_tables.xlsx"
    if not xlsx_path.exists():
        with zipfile.ZipFile(zip_path) as zf:
            xnames = [nm for nm in zf.namelist() if nm.lower().endswith(".xlsx")]
            xlsx_path.write_bytes(zf.read(xnames[0]))

    me_cols, n_me_donors = detect_timepoint_columns(me_gz)
    hc_cols, n_hc_donors = detect_timepoint_columns(hc_gz)
    assert n_me_donors == 5

    print("\n=== 1. Exact Reproduction of GEO GSE304805 DMAP2 Counts & Figure 3A Circular PCA ===")
    me_meta_cols = ["Chr", "Start", "End", "Pr", "Meth_0hr", "Meth_24hr", "Meth_48hr", "Enddist"]
    hc_meta_cols = ["Chr", "Start", "End", "Pr", "Meth_0hr", "Meth_24hr", "Meth_48hr"]
    me_data, n_me_total = load_complete_dmap2(me_gz, me_cols, me_meta_cols)
    hc_data, n_hc_total = load_complete_dmap2(hc_gz, hc_cols, hc_meta_cols)

    n_me_comp = me_data["Y_flat"].shape[0]
    n_hc_comp = hc_data["Y_flat"].shape[0]
    me_pr = me_data["Pr"].astype(np.float64)
    hc_pr = hc_data["Pr"].astype(np.float64)
    sig_dmap = me_pr < 0.05
    dmap_me_sig = int(sig_dmap.sum())
    dmap_hc_sig = int((hc_pr < 0.05).sum())

    print(f"ME/CFS file: {n_me_total:,} total rows -> {n_me_comp:,} complete fragments across all 5 patients x 3 timepoints (paper: 188,343)")
    print(f"Control file: {n_hc_total:,} total rows -> {n_hc_comp:,} complete fragments across adjunct control group (< 5 controls)")
    print(f"DMAP2 nominal p < 0.05: ME/CFS = {dmap_me_sig:,} ({dmap_me_sig / n_me_comp:.2%}, paper: 5,272); Controls = {dmap_hc_sig:,} ({dmap_hc_sig / n_hc_comp:.2%}, paper: 14,054)")

    me_keys = np.array([f"{c}:{s}-{e}" for c, s, e in zip(me_data["Chr"], me_data["Start"], me_data["End"])])
    hc_keys = np.array([f"{c}:{s}-{e}" for c, s, e in zip(hc_data["Chr"], hc_data["Start"], hc_data["End"])])
    hc_sig_set = set(hc_keys[hc_pr < 0.05])
    me_sig_set = set(me_keys[sig_dmap])
    print(f"Overlap of nominal p < 0.05 fragments (ME/CFS vs controls): {len(me_sig_set & hc_sig_set)} (paper: 211)")

    dmap_max_diff = np.maximum.reduce([
        np.abs(me_data["Meth_24hr"].astype(np.float64) - me_data["Meth_0hr"].astype(np.float64)),
        np.abs(me_data["Meth_48hr"].astype(np.float64) - me_data["Meth_24hr"].astype(np.float64)),
        np.abs(me_data["Meth_48hr"].astype(np.float64) - me_data["Meth_0hr"].astype(np.float64)),
    ])
    hc_max_diff = np.maximum.reduce([
        np.abs(hc_data["Meth_24hr"].astype(np.float64) - hc_data["Meth_0hr"].astype(np.float64)),
        np.abs(hc_data["Meth_48hr"].astype(np.float64) - hc_data["Meth_24hr"].astype(np.float64)),
        np.abs(hc_data["Meth_48hr"].astype(np.float64) - hc_data["Meth_0hr"].astype(np.float64)),
    ])
    me_sig10_set = set(me_keys[sig_dmap & (dmap_max_diff > 0.10)])
    hc_sig10_set = set(hc_keys[(hc_pr < 0.05) & (hc_max_diff > 0.10)])
    print(f"ME/CFS p < 0.05 & >10% shift: {len(me_sig10_set)} union ({len(me_sig10_set & hc_sig10_set)} overlap with controls -> {len(me_sig10_set - hc_sig10_set)} ME/CFS-specific; paper: 209 -> 205)")

    Y_me = me_data["Y_flat"].astype(np.float64).reshape(-1, 3, n_me_donors)
    Y_hc = hc_data["Y_flat"].astype(np.float64).reshape(-1, 3, n_hc_donors)

    print("\n=== 2. Unpaired F(2,12), Donor-Blocked RM-ANOVA F(2,8), Group x Time DiD & BH-FDR ===")
    _, p_me_unp = vectorized_unpaired_anova_3g(Y_me)
    _, p_me_rm, ss_t_me, ss_d_me, ss_e_me, ss_tot_me = vectorized_rm_anova_3t(Y_me)

    q_me_dmap = bh_fdr(me_pr)
    q_me_unp = bh_fdr(p_me_unp)
    q_me_rm = bh_fdr(p_me_rm)

    corr_pr = float(np.corrcoef(p_me_unp, me_pr)[0, 1])
    med_dp = float(np.median(np.abs(p_me_unp - me_pr)))
    print(f"Recomputed unpaired F(2,12) vs DMAP2 Pr: r = {corr_pr:.6f}, median |delta p| = {med_dp:.5f}, hits = {int((p_me_unp < 0.05).sum()):,} ({int(((p_me_unp < 0.05) & sig_dmap).sum()):,}/{dmap_me_sig:,} overlap)")
    print(f"ME DMAP2 Pr (unpaired):      p < 0.05 = {dmap_me_sig:,} ({dmap_me_sig/n_me_comp:.2%}), BH q < 0.05 = {int((q_me_dmap < 0.05).sum())}, min q = {q_me_dmap.min():.4f}")
    print(f"ME recomputed unpaired F:    p < 0.05 = {int((p_me_unp < 0.05).sum()):,} ({(p_me_unp < 0.05).mean():.2%}), BH q < 0.05 = {int((q_me_unp < 0.05).sum())}, min q = {q_me_unp.min():.4f}")
    print(f"ME donor-blocked RM F(2,8):  p < 0.05 = {int((p_me_rm < 0.05).sum()):,} ({(p_me_rm < 0.05).mean():.2%} vs 5.00% null), BH q < 0.05 = {int((q_me_rm < 0.05).sum())}, min q = {q_me_rm.min():.4f}")

    # Shared complete fragments for split-plot Group x Time (DiD)
    hc_idx_map = {k: i for i, k in enumerate(hc_keys)}
    shared_me_idx = []
    shared_hc_idx = []
    for i, k in enumerate(me_keys):
        j = hc_idx_map.get(k)
        if j is not None:
            shared_me_idx.append(i)
            shared_hc_idx.append(j)
    shared_me_idx = np.asarray(shared_me_idx, dtype=np.int64)
    shared_hc_idx = np.asarray(shared_hc_idx, dtype=np.int64)
    n_shared = len(shared_me_idx)

    Yc_me = Y_me[shared_me_idx] - Y_me[shared_me_idx].mean(axis=1, keepdims=True)
    Yc_hc = Y_hc[shared_hc_idx] - Y_hc[shared_hc_idx].mean(axis=1, keepdims=True)
    mu_me_t = Yc_me.mean(axis=2)
    mu_hc_t = Yc_hc.mean(axis=2)
    n1, n2 = float(n_me_donors), float(n_hc_donors)
    ss_gxt = (n1 * n2 / (n1 + n2)) * np.sum((mu_me_t - mu_hc_t) ** 2, axis=1)
    ss_err_gxt = np.sum((Yc_me - mu_me_t[:, :, None]) ** 2, axis=(1, 2)) + np.sum((Yc_hc - mu_hc_t[:, :, None]) ** 2, axis=(1, 2))
    dfd_gxt = 2 * (n_me_donors - 1) + 2 * (n_hc_donors - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F_gxt = (ss_gxt / 2.0) / (ss_err_gxt / dfd_gxt)
    F_gxt = np.where(ss_err_gxt == 0, np.where(ss_gxt == 0, 0.0, np.inf), F_gxt)
    p_gxt = stats.f.sf(F_gxt, 2, dfd_gxt)
    q_gxt = bh_fdr(p_gxt)
    print(f"Split-plot Group x Time across {n_shared:,} shared fragments: p < 0.05 = {int((p_gxt < 0.05).sum()):,} ({(p_gxt < 0.05).mean():.2%}), BH q < 0.05 = {int((q_gxt < 0.05).sum())}, min q = {q_gxt.min():.4f}")

    for lbl, t1, t0_i in [("24h vs 0h", 1, 0), ("48h vs 24h", 2, 1), ("48h vs 0h", 2, 0)]:
        d_me = Y_me[shared_me_idx, t1, :] - Y_me[shared_me_idx, t0_i, :]
        d_hc = Y_hc[shared_hc_idx, t1, :] - Y_hc[shared_hc_idx, t0_i, :]
        _, p_did = stats.ttest_ind(d_me, d_hc, axis=1, equal_var=True)
        p_did = np.where(np.isnan(p_did), 1.0, p_did)
        q_did = bh_fdr(p_did)
        print(f"  Pairwise DiD ({lbl:10s}): BH q < 0.05 = {int((q_did < 0.05).sum())}/{n_shared:,}, min q = {q_did.min():.4f}")

    # Free control arrays immediately to minimize peak RSS
    del hc_data, Y_hc, Yc_me, Yc_hc, hc_keys, hc_idx_map, shared_me_idx, shared_hc_idx, hc_pr, hc_max_diff
    gc.collect()

    print("\n=== 3. Variance Decomposition & Unsupervised vs Circular Filtered PCA ===")
    nz = ss_tot_me > 1e-12
    glob_donor = float(ss_d_me.sum() / ss_tot_me.sum())
    glob_time = float(ss_t_me.sum() / ss_tot_me.sum())
    glob_err = float(ss_e_me.sum() / ss_tot_me.sum())
    med_donor = float(np.median(ss_d_me[nz] / ss_tot_me[nz]))
    med_time = float(np.median(ss_t_me[nz] / ss_tot_me[nz]))
    ms_d = ss_d_me[nz] / 4.0
    ms_w = (ss_t_me[nz] + ss_e_me[nz]) / 10.0
    icc_donor = (ms_d - ms_w) / (ms_d + 2.0 * ms_w)
    print(f"Global SS share across 188,343 ME fragments: Donor = {glob_donor:.2%}, Residual = {glob_err:.2%}, Timepoint = {glob_time:.2%}")
    print(f"Per-fragment median SS share: Donor = {med_donor:.2%}, Timepoint = {med_time:.2%}; median Donor ICC(1) = {float(np.median(icc_donor)):.4f} ({float((icc_donor > 0.5).mean()):.2%} with ICC > 0.50)")

    X_me_all = Y_me.reshape(-1, 15).T  # (15, 188343)
    time_labels = np.array([0] * 5 + [1] * 5 + [2] * 5)
    donor_labels = np.array([0, 1, 2, 3, 4] * 3)

    Xc_all = X_me_all - X_me_all.mean(axis=0, keepdims=True)
    U_all, s_all, _ = np.linalg.svd(Xc_all, full_matrices=False)
    vr_all = (s_all ** 2) / np.sum(s_all ** 2)
    pc12_all = U_all[:, :2] * s_all[:2]
    pc14_all = U_all[:, :4] * s_all[:4]
    u_sil_time = float(silhouette_score(pc12_all, time_labels))
    u_sil_donor = float(silhouette_score(pc12_all, donor_labels))
    u_sil_donor_4d = float(silhouette_score(pc14_all, donor_labels))
    u_sil_time_4d = float(silhouette_score(pc14_all, time_labels))
    del Xc_all
    gc.collect()

    print(f"Unsupervised PCA (ALL 188,343 fragments): PC1+PC2 = {float(vr_all[0]+vr_all[1]):.2%}, Timepoint silhouette = {u_sil_time:+.4f}, Donor silhouette = {u_sil_donor:+.4f} (PC1-4: Donor = {u_sil_donor_4d:+.4f}, Timepoint = {u_sil_time_4d:+.4f})")

    fz_pc1, fz_pc2, fz_pc12, fz_sil, fz_f = pca_timepoint_metrics(X_me_all[:, sig_dmap], time_labels, zscale=True)
    print(f"Circular z-scaled PCA (DMAP2 5,272 hits): PC1 = {fz_pc1:.2%}, PC2 = {fz_pc2:.2%}, PC1+PC2 = {fz_pc12:.2%} (paper Fig 3A: 49.2%), Timepoint silhouette = {fz_sil:+.4f}, F = {fz_f:.1f}")

    obs_unp_mask = p_me_unp < 0.05
    _, _, ouz_pc12, ouz_sil, ouz_f = pca_timepoint_metrics(X_me_all[:, obs_unp_mask], time_labels, zscale=True)
    del X_me_all
    gc.collect()

    m0, m24, m48 = Y_me[:, 0, :].mean(axis=1), Y_me[:, 1, :].mean(axis=1), Y_me[:, 2, :].mean(axis=1)
    max_diff_me = np.maximum.reduce([np.abs(m24 - m0), np.abs(m48 - m24), np.abs(m48 - m0)])
    obs_unp_n = int(obs_unp_mask.sum())
    obs_unp10_n = int((obs_unp_mask & (max_diff_me > 0.10)).sum())
    obs_rm_n = int((p_me_rm < 0.05).sum())
    obs_rm10_n = int(((p_me_rm < 0.05) & (max_diff_me > 0.10)).sum())

    print("\n=== 4. Within-Donor Timepoint Permutation Test (B = 200 Random Shuffles) ===")
    rng = np.random.default_rng(20261223)
    all_perms_3 = np.array([[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]])
    n_perm = 200
    perm_stats = {k: np.empty(n_perm, dtype=np.float64) for k in ("unp", "unp10", "rm", "rm10", "pc12", "sil", "f_rat")}
    Yp = np.empty_like(Y_me)
    for pi in range(n_perm):
        choices = rng.integers(0, 6, size=5)
        for d in range(5):
            Yp[:, :, d] = Y_me[:, all_perms_3[choices[d]], d]
        _, pp_unp = vectorized_unpaired_anova_3g(Yp)
        _, pp_rm, _, _, _, _ = vectorized_rm_anova_3t(Yp)
        pm0, pm24, pm48 = Yp[:, 0, :].mean(axis=1), Yp[:, 1, :].mean(axis=1), Yp[:, 2, :].mean(axis=1)
        pmaxd = np.maximum.reduce([np.abs(pm24 - pm0), np.abs(pm48 - pm24), np.abs(pm48 - pm0)])
        m_u = pp_unp < 0.05
        perm_stats["unp"][pi] = float(m_u.sum())
        perm_stats["unp10"][pi] = float((m_u & (pmaxd > 0.10)).sum())
        perm_stats["rm"][pi] = float((pp_rm < 0.05).sum())
        perm_stats["rm10"][pi] = float(((pp_rm < 0.05) & (pmaxd > 0.10)).sum())
        Xp_sel = Yp[m_u].reshape(-1, 15).T
        _, _, pz_pc12, pz_sil, pz_f = pca_timepoint_metrics(Xp_sel, time_labels, zscale=True)
        perm_stats["pc12"][pi] = pz_pc12
        perm_stats["sil"][pi] = pz_sil
        perm_stats["f_rat"][pi] = pz_f
    del Yp
    gc.collect()

    for key, obs, label in [
        ("unp", obs_unp_n, "Unpaired F(2,12) p < 0.05 count"),
        ("unp10", obs_unp10_n, "Unpaired F(2,12) p < 0.05 & >10%"),
        ("rm", obs_rm_n, "RM-ANOVA F(2,8) p < 0.05 count"),
        ("rm10", obs_rm10_n, "RM-ANOVA F(2,8) p < 0.05 & >10%"),
        ("pc12", ouz_pc12, "Circular z-PCA PC1+PC2 variance"),
        ("sil", ouz_sil, "Circular z-PCA Timepoint silhouette"),
        ("f_rat", ouz_f, "Circular z-PCA Timepoint F-ratio"),
    ]:
        arr = perm_stats[key]
        emp_p = (1.0 + float(np.sum(arr >= obs))) / (n_perm + 1.0)
        print(f"  {label:<38s}: obs = {obs:8.4f} | perm median = {float(np.median(arr)):8.4f} (IQR {float(np.percentile(arr, 25)):.4f}-{float(np.percentile(arr, 75)):.4f}) | emp_p = {emp_p:.3f}")

    print("\n=== 5. All-Female chrX Hemimethylation Bias & Supplementary Workbook Curation ===")
    chr_bg = pd.Series(me_data["Chr"]).astype(str).str.upper().str.replace("CHR", "", regex=False).to_numpy()
    is_x_bg = chr_bg == "X"
    mean_me_all = Y_me.mean(axis=(1, 2))
    hemi_x = float(((mean_me_all[is_x_bg] >= 0.20) & (mean_me_all[is_x_bg] <= 0.80)).mean())
    hemi_auto = float(((mean_me_all[~is_x_bg] >= 0.20) & (mean_me_all[~is_x_bg] <= 0.80)).mean())
    sd_x = float(np.sqrt(ss_tot_me[is_x_bg] / 14.0).mean())
    sd_auto = float(np.sqrt(ss_tot_me[~is_x_bg] / 14.0).mean())
    d10_x = float((max_diff_me[is_x_bg] > 0.10).mean())
    d10_auto = float((max_diff_me[~is_x_bg] > 0.10).mean())
    print(f"Intermediate methylation (20-80%): chrX = {hemi_x:.2%} vs autosomes = {hemi_auto:.2%} (mean SD {sd_x:.4f} vs {sd_auto:.4f})")
    print(f"Unfiltered >10% max timepoint swing: chrX = {d10_x:.2%} vs autosomes = {d10_auto:.2%} ({d10_x / d10_auto:.2f}x rate)")

    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws1 = wb["Table S1"]
    s1_rows = list(ws1.iter_rows(values_only=True))
    df_s1 = pd.DataFrame(s1_rows[2:], columns=s1_rows[1]).dropna(how="all")
    s1_chrx = int((df_s1["Chr"].astype(str).str.upper().str.replace("CHR", "", regex=False) == "X").sum())
    bg_chrx = int(is_x_bg.sum())
    or_s1, p_s1 = stats.fisher_exact([[s1_chrx, len(df_s1) - s1_chrx], [bg_chrx, n_me_comp - bg_chrx]])
    print(f"Background chrX share: {bg_chrx:,}/{n_me_comp:,} ({bg_chrx/n_me_comp:.2%}); Table S1 chrX: {s1_chrx}/{len(df_s1)} ({s1_chrx/len(df_s1):.2%}), OR = {or_s1:.2f}, Fisher p = {p_s1:.2e}")

    t2_coords = parse_table2_promoters(xml_path)
    t2_chrx = sum(1 for c, _, _, _ in t2_coords if c == "X")
    t2_keys = {f"{c}:{s}-{e}" for c, s, e, _ in t2_coords}
    t2_idx = np.where(np.isin(me_keys, list(t2_keys)))[0]
    enddist_num = pd.to_numeric(pd.Series(me_data["Enddist"]), errors="coerce").to_numpy()
    prom_mask = (enddist_num >= -1000) & (enddist_num <= 5000)
    or_t2_bg, p_t2_bg = stats.fisher_exact([[t2_chrx, len(t2_coords) - t2_chrx], [bg_chrx, n_me_comp - bg_chrx]])
    or_t2_pr, p_t2_pr = stats.fisher_exact([[t2_chrx, len(t2_coords) - t2_chrx], [int(is_x_bg[prom_mask].sum()), int((~is_x_bg[prom_mask]).sum())]])
    print(f"Table 2 promoters ({len(t2_coords)} total, {len(t2_idx)} matched in GEO): chrX = {t2_chrx}/{len(t2_coords)} ({t2_chrx/len(t2_coords):.2%}), OR = {or_t2_bg:.2f} (p = {p_t2_bg:.2e}) vs genome; OR = {or_t2_pr:.2f} (p = {p_t2_pr:.2e}) vs {int(prom_mask.sum()):,} promoters ({is_x_bg[prom_mask].mean():.2%} chrX)")
    print(f"Table 2 promoters adjusted significance: min DMAP2 q = {q_me_dmap[t2_idx].min():.4f}, min RM-ANOVA q = {q_me_rm[t2_idx].min():.4f}; nominal RM p < 0.05 = {int((p_me_rm[t2_idx] < 0.05).sum())}/{len(t2_idx)}")

    s5_rows = list(wb["Table S5"].iter_rows(values_only=True))
    s6_rows = list(wb["Table S6"].iter_rows(values_only=True))
    s9_title = list(wb["Table S9"].iter_rows(values_only=True))[0][0]
    exact_dup = (s5_rows[1:] == s6_rows[1:])
    print(f"Table S5 title: {s5_rows[0][0]!r} ({len(s5_rows) - 2} data rows)")
    print(f"Table S6 title: {s6_rows[0][0]!r} ({len(s6_rows) - 2} data rows) | identical body to Table S5: {exact_dup}")
    print(f"Table S9 title: {s9_title!r} (text describes Table S9 as the 67 Gradual-response genes; Table S8 is Late response)")
    wb.close()

    print("\n=== 6. Exact Statistical Power (Within-ME MDE80 at 80% Power, alpha = 0.05) ===")
    dz_05 = exact_mde80_paired(5, alpha=0.05)
    dz_bonf = exact_mde80_paired(5, alpha=0.05 / n_me_comp)
    f_rm_05 = exact_mde80_f(2, 8, 15, alpha=0.05)
    print(f"Paired within-ME change (n = 5, df = 4): nominal MDE80 d_z = {dz_05:.3f} SD; Bonferroni ({n_me_comp:,} tests) d_z = {dz_bonf:.2f} SD")
    print(f"Within-ME RM-ANOVA F(2, 8): nominal MDE80 Cohen's f = {f_rm_05:.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
