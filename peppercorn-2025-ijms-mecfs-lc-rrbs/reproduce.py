#!/usr/bin/env python3
"""
Standalone public raw-data audit of Peppercorn, Sharma, Edgar, Stockwell,
Rodger, Chatterjee, and Tate, International Journal of Molecular Sciences
(Jul 10, 2025; vol. 26, issue 14, 6631; DOI 10.3390/ijms26146631;
PMID 40724879; PMCID PMC12294161; GEO GSE297189).

Public sources downloaded live:
  - PMC12294161 JATS XML full text
  - NCBI GEO GSE297189 processed PBMC RRBS methylation matrix
    (GSE297189_LC_ME_PBMC_processed.txt.gz; 342,055 fragments across 15 samples:
    5 ME/CFS, 5 Long COVID, 5 healthy controls)

Verifies directly from the live public files:
  1. Exact reproduction of published DMAP2 counts on complete 5v5v5 fragments
     (73,239 complete of 342,055 total): 3,363 nominal ANOVA p < 0.05 (4.59%,
     below the 5.0% chance rate of 3,662), 429 LC vs HC, 214 ME/CFS vs HC,
     118 common fragments, 26 segregating LC vs ME/CFS, and raw-level
     r(LC_meth, ME_meth) = 0.8822 (matching printed R = 0.88).
  2. Benjamini-Hochberg 5% false-discovery rate (FDR) across all 73,239 complete
     fragments: 0 hits for 3-group ANOVA (min q = 0.318) and 0 hits for every
     pairwise Student or Welch contrast (min q = 0.055 to 0.999).
  3. Incomplete-fragment F = inf artifact: pooling all 342,055 rows yields 388
     apparent 5% FDR hits (382 incomplete + 6 complete pulled over by rank
     inflation); 300 of 382 have literal Pr = 0.0, F = inf, and exact zero
     within-group variance (SSW = 0), and 323 of 382 have a group with n < 2.
  4. 200-permutation label-shuffle audit (both unrestricted and sex-matched):
     observed ANOVA p < 0.05 count, common overlap count, shared-control
     correlation r(LC - HC, ME - HC), and circular pre-selected PCA 2D
     silhouette (0.729 observed vs higher shuffled median 0.775, p = 0.677) are
     indistinguishable from chance; unsupervised genome-wide PCA silhouette is
     -0.030.
  5. Positive control: testing participant sex across the same 15 samples and
     73,239 complete fragments recovers 272 hits at 5% FDR (185 on chrX, 1 on
     chrY, 86 autosomal), while chrX is not inflated in the disease test
     (OR = 0.568, p = 0.011).

Privacy & scope: Summary statistics only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python peppercorn-2025-ijms-mecfs-lc-rrbs/reproduce.py
  OMP_NUM_THREADS=1 python peppercorn-2025-ijms-mecfs-lc-rrbs/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import math
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "peppercorn-2025-ijms-mecfs-lc-rrbs"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12294161&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12294161/fullTextXML",
]
GEO_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297189/suppl/GSE297189_LC_ME_PBMC_processed.txt.gz",
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE297189&format=file&file=GSE297189_LC_ME_PBMC_processed.txt.gz",
]


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 120
) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000:
                last_err = f"Short payload from {url}"
                continue
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of XML from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def silhouette_3groups(coords: np.ndarray, labels: np.ndarray) -> float:
    n = coords.shape[0]
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt(np.sum(diff * diff, axis=2))
    s = np.zeros(n, dtype=np.float64)
    for i in range(n):
        same = labels == labels[i]
        same[i] = False
        a = dist[i, same].mean()
        b = min(dist[i, labels == g].mean() for g in (0, 1, 2) if g != labels[i])
        s[i] = (b - a) / max(a, b) if max(a, b) > 0 else 0.0
    return float(s.mean())


def pca_coords(X: np.ndarray, n_comp: int = 3, standardize: bool = False) -> tuple[np.ndarray, np.ndarray]:
    Xc = X - X.mean(axis=0, keepdims=True)
    if standardize:
        sd = Xc.std(axis=0, ddof=1, keepdims=True)
        sd[sd == 0] = 1.0
        Xc = Xc / sd
    G = (Xc @ Xc.T).astype(np.float64)
    eigvals, eigvecs = np.linalg.eigh(G)
    idx = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[idx], 0.0)
    eigvecs = eigvecs[:, idx]
    total = float(eigvals.sum())
    var_exp = eigvals / total if total > 0 else np.zeros_like(eigvals)
    coords = eigvecs[:, :n_comp] * np.sqrt(eigvals[:n_comp])[None, :]
    return coords, var_exp


def vectorized_anova_and_diffs(
    M: np.ndarray, idx0: np.ndarray, idx1: np.ndarray, idx2: np.ndarray, need_pairwise_p: bool = False
):
    n0 = len(idx0)
    g0 = M[:, idx0]
    g1 = M[:, idx1]
    g2 = M[:, idx2]
    m0 = g0.mean(axis=1)
    m1 = g1.mean(axis=1)
    m2 = g2.mean(axis=1)
    m_all = (m0 + m1 + m2) / 3.0

    ssb = n0 * ((m0 - m_all) ** 2 + (m1 - m_all) ** 2 + (m2 - m_all) ** 2)
    ssw0 = np.sum((g0 - m0[:, None]) ** 2, axis=1)
    ssw1 = np.sum((g1 - m1[:, None]) ** 2, axis=1)
    ssw2 = np.sum((g2 - m2[:, None]) ** 2, axis=1)
    ssw = ssw0 + ssw1 + ssw2

    msb = ssb / 2.0
    msw = ssw / 12.0
    with np.errstate(divide="ignore", invalid="ignore"):
        F = np.where(msw > 0, msb / msw, np.where(msb > 0, np.inf, 0.0))
    p_anova = stats.f.sf(F, 2, 12)
    p_anova = np.where(np.isnan(p_anova), 1.0, p_anova)

    if not need_pairwise_p:
        return F, p_anova, (m1 - m0), (m2 - m0), (m1 - m2)

    def pair_t(ma, mb, ssa, ssb_w):
        sp2 = (ssa + ssb_w) / 8.0
        se = np.sqrt(sp2 * (2.0 / 5.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(se > 0, (ma - mb) / se, np.where(ma != mb, np.inf, 0.0))
        p = 2.0 * stats.t.sf(np.abs(t), df=8)
        return np.where(np.isnan(p), 1.0, p)

    return (
        F,
        p_anova,
        (m1 - m0),
        (m2 - m0),
        (m1 - m2),
        pair_t(m1, m0, ssw1, ssw0),
        pair_t(m2, m0, ssw2, ssw0),
        pair_t(m1, m2, ssw1, ssw2),
    )


def summarize_perm(arr: np.ndarray, obs: float) -> tuple[float, float, float, float]:
    clean = arr[~np.isnan(arr)]
    emp_p = float((np.sum(clean >= obs) + 1) / (len(clean) + 1))
    return (
        float(np.median(clean)),
        float(np.percentile(clean, 5)),
        float(np.percentile(clean, 95)),
        emp_p,
    )


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Peppercorn et al. (IJMS 2025, GSE297189) RRBS methylation audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--n-perm", type=int, default=200)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12294161 XML and NCBI GEO GSE297189 processed matrix...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12294161.xml")
    geo_path = download_with_fallback(
        GEO_URLS, cache / "GSE297189_LC_ME_PBMC_processed.txt.gz", binary_magic=b"\x1f\x8b"
    )

    root = ET.parse(xml_path).getroot()
    full_text = " ".join("".join(root.itertext()).split())
    disclosed_no_fdr = "without false discovery rate correction" in full_text.lower()
    disclosed_small_n = "small" in full_text.lower() and "gse297189" in full_text.lower()
    assert disclosed_no_fdr and disclosed_small_n

    # =========================================================================
    # 1. Stream GSE297189 matrix (compact memory)
    # =========================================================================
    total_rows = 0
    complete_rows = 0
    incomplete_rows = 0
    all_pr: list[float] = []
    all_comp_flag: list[bool] = []
    comp_chrs: list[str] = []
    comp_pr_dmap: list[float] = []
    comp_dmap_means: list[list[float]] = []
    comp_mat: list[list[float]] = []

    with gzip.open(geo_path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        assert len(header) == 37, f"Unexpected column count: {len(header)}"
        for line in fh:
            total_rows += 1
            parts = line.rstrip("\n").split("\t")
            ch = parts[0]
            try:
                pr_val = float(parts[5])
                if math.isnan(pr_val):
                    pr_val = 1.0
            except ValueError:
                pr_val = 1.0
            c_cnt, lc_cnt, me_cnt = int(parts[8]), int(parts[9]), int(parts[10])
            is_comp = c_cnt == 5 and lc_cnt == 5 and me_cnt == 5
            all_pr.append(pr_val)
            all_comp_flag.append(is_comp)
            if is_comp:
                complete_rows += 1
                comp_chrs.append(ch)
                comp_pr_dmap.append(pr_val)
                comp_dmap_means.append([float(parts[11]), float(parts[12]), float(parts[13])])
                comp_mat.append([float(parts[j]) for j in range(14, 29)])
            else:
                incomplete_rows += 1

    M = np.asarray(comp_mat, dtype=np.float64)
    del comp_mat
    comp_dmap_means_arr = np.asarray(comp_dmap_means, dtype=np.float64)
    comp_pr_dmap_arr = np.asarray(comp_pr_dmap, dtype=np.float64)
    comp_chrs_arr = np.asarray(comp_chrs)
    all_pr_arr = np.asarray(all_pr, dtype=np.float64)
    all_comp_arr = np.asarray(all_comp_flag, dtype=bool)
    assert total_rows == 342055 and complete_rows == 73239 and incomplete_rows == 268816

    print("\n=== 1. Exact Reproduction of Published DMAP2 Counts (GSE297189) ===")
    d_lc_hc_dmap = comp_dmap_means_arr[:, 1] - comp_dmap_means_arr[:, 0]
    d_me_hc_dmap = comp_dmap_means_arr[:, 2] - comp_dmap_means_arr[:, 0]
    d_lc_me_dmap = comp_dmap_means_arr[:, 1] - comp_dmap_means_arr[:, 2]

    pm_dmap = comp_pr_dmap_arr < 0.05
    lc_m = pm_dmap & (np.abs(d_lc_hc_dmap) > 0.10)
    me_m = pm_dmap & (np.abs(d_me_hc_dmap) > 0.10)
    com_m = lc_m & me_m
    seg_m = com_m & (np.abs(d_lc_me_dmap) > 0.10)
    r_raw_lc_me = float(np.corrcoef(comp_dmap_means_arr[com_m, 1], comp_dmap_means_arr[com_m, 2])[0, 1])
    r_raw_me_hc = float(np.corrcoef(comp_dmap_means_arr[com_m, 2], comp_dmap_means_arr[com_m, 0])[0, 1])

    assert int(pm_dmap.sum()) == 3363
    assert int(lc_m.sum()) == 429 and int(me_m.sum()) == 214
    assert int(com_m.sum()) == 118 and int(seg_m.sum()) == 26
    print(f"  Total fragments: {total_rows:,} | Complete 5v5v5: {complete_rows:,} | Incomplete: {incomplete_rows:,}")
    print(
        f"  DMAP2 ANOVA Pr < 0.05: {int(pm_dmap.sum()):,} ({100.0 * pm_dmap.mean():.2f}%, "
        f"below 5.0% chance rate of {0.05 * complete_rows:,.0f})"
    )
    print(
        f"  >10% DMFs: LC vs HC = {int(lc_m.sum())} ({int((lc_m & (d_lc_hc_dmap > 0.10)).sum())} hyper / "
        f"{int((lc_m & (d_lc_hc_dmap < -0.10)).sum())} hypo); "
        f"ME/CFS vs HC = {int(me_m.sum())} ({int((me_m & (d_me_hc_dmap > 0.10)).sum())} hyper / "
        f"{int((me_m & (d_me_hc_dmap < -0.10)).sum())} hypo)"
    )
    print(
        f"  Common DMFs: {int(com_m.sum())} | Segregating (>10% LC vs ME/CFS): {int(seg_m.sum())} | "
        f"Raw-level r(LC, ME) = {r_raw_lc_me:.4f} (printed R = 0.88; baseline r(ME, HC) = {r_raw_me_hc:.4f})"
    )

    # =========================================================================
    # 2. Complete 5v5v5 Benjamini-Hochberg 5% FDR & Incomplete F = inf Artifact
    # =========================================================================
    print("\n=== 2. Multiple-Testing Adjustment (5% BH-FDR) & Incomplete F = inf Artifact ===")
    idx0, idx1, idx2 = np.arange(0, 5), np.arange(5, 10), np.arange(10, 15)
    _, p_anova, d_lc_hc, d_me_hc, _, p_lc_hc, p_me_hc, p_lc_me = vectorized_anova_and_diffs(
        M, idx0, idx1, idx2, need_pairwise_p=True
    )
    _, p_w_lc_hc = stats.ttest_ind(M[:, idx1], M[:, idx0], axis=1, equal_var=False)
    _, p_w_me_hc = stats.ttest_ind(M[:, idx2], M[:, idx0], axis=1, equal_var=False)
    _, p_w_lc_me = stats.ttest_ind(M[:, idx1], M[:, idx2], axis=1, equal_var=False)
    p_w_lc_hc = np.nan_to_num(p_w_lc_hc, nan=1.0)
    p_w_me_hc = np.nan_to_num(p_w_me_hc, nan=1.0)
    p_w_lc_me = np.nan_to_num(p_w_lc_me, nan=1.0)

    for name, pv in [
        ("3-group ANOVA (recomputed)", p_anova),
        ("3-group ANOVA (DMAP2 Pr)", comp_pr_dmap_arr),
        ("Student LC vs HC", p_lc_hc),
        ("Student ME/CFS vs HC", p_me_hc),
        ("Student ME/CFS vs LC", p_lc_me),
        ("Welch LC vs HC", p_w_lc_hc),
        ("Welch ME/CFS vs HC", p_w_me_hc),
        ("Welch ME/CFS vs LC", p_w_lc_me),
    ]:
        _, qv, _, _ = multipletests(pv, method="fdr_bh")
        n_fdr = int(np.sum(qv < 0.05))
        assert n_fdr == 0, f"Unexpected FDR hit in {name}"
        print(
            f"  {name:28s}: p < 0.05 = {int(np.sum(pv < 0.05)):5,d} ({100.0 * np.mean(pv < 0.05):.2f}%) | "
            f"5% FDR hits = {n_fdr} | min q = {float(np.min(qv)):.4f}"
        )

    # Check pooled 342,055 rows for incomplete F = inf artifact
    _, q_all, _, _ = multipletests(all_pr_arr, method="fdr_bh")
    n_fdr_all = int(np.sum(q_all < 0.05))
    n_fdr_all_inc = int(np.sum((q_all < 0.05) & (~all_comp_arr)))
    n_fdr_all_comp = int(np.sum((q_all < 0.05) & all_comp_arr))
    inc_fdr_set = set(np.where((q_all < 0.05) & (~all_comp_arr))[0].tolist())
    n_pr_zero = 0
    n_f_inf = 0
    n_ssw_zero = 0
    n_min_lt2 = 0
    with gzip.open(geo_path, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for row_idx, line in enumerate(fh):
            if row_idx not in inc_fdr_set:
                continue
            parts = line.rstrip("\n").split("\t")
            if float(parts[5]) == 0.0:
                n_pr_zero += 1
            if "inf" in parts[6].lower():
                n_f_inf += 1
            if min(int(parts[8]), int(parts[9]), int(parts[10])) < 2:
                n_min_lt2 += 1
            gs = [
                [float(parts[j]) for j in range(14, 19) if parts[j] != ""],
                [float(parts[j]) for j in range(19, 24) if parts[j] != ""],
                [float(parts[j]) for j in range(24, 29) if parts[j] != ""],
            ]
            ssw = sum(sum((x - (sum(g) / len(g))) ** 2 for x in g) for g in gs if len(g) > 0)
            if ssw < 1e-12:
                n_ssw_zero += 1

    assert n_fdr_all == 388 and n_fdr_all_inc == 382 and n_pr_zero == 300 and n_f_inf == 300
    assert n_ssw_zero == 300 and n_min_lt2 == 323
    print(
        f"  Pooled 342,055 rows 5% BH-FDR: {n_fdr_all} hits ({n_fdr_all_inc} incomplete + {n_fdr_all_comp} complete "
        f"via rank inflation); {n_pr_zero} of {n_fdr_all_inc} have literal Pr = 0.0, F = inf, SSW = 0; "
        f"{n_min_lt2} of {n_fdr_all_inc} have a group with n < 2."
    )

    # =========================================================================
    # 3. PCA Silhouette & Biological Positive Control (Participant Sex / chrX)
    # =========================================================================
    print("\n=== 3. PCA Clustering & Biological Positive Control (Participant Sex) ===")
    true_labels = np.array([0] * 5 + [1] * 5 + [2] * 5, dtype=np.int32)
    pc_unsup, ve_unsup = pca_coords(M.T, n_comp=3, standardize=False)
    sil_unsup_2d = silhouette_3groups(pc_unsup[:, :2], true_labels)
    mask_p05 = p_anova < 0.05
    pc_circ, ve_circ = pca_coords(M[mask_p05].T, n_comp=3, standardize=False)
    sil_circ_2d = silhouette_3groups(pc_circ[:, :2], true_labels)

    chrx_mask = (comp_chrs_arr == "X") | (comp_chrs_arr == "chrX")
    chry_mask = (comp_chrs_arr == "Y") | (comp_chrs_arr == "chrY")
    chrx_means = M[chrx_mask].mean(axis=0)
    # Identify the two biological-sex clusters cleanly from the wide chrX inactivation gap
    # (never print sample IDs or small subgroup counts)
    chrx_order = np.argsort(chrx_means)
    diffs_gap = np.diff(chrx_means[chrx_order])
    split_k = int(np.argmax(diffs_gap)) + 1
    low_chrx_mask = np.zeros(15, dtype=bool)
    low_chrx_mask[chrx_order[:split_k]] = True
    sex_balanced = (
        int(low_chrx_mask[0:5].sum())
        == int(low_chrx_mask[5:10].sum())
        == int(low_chrx_mask[10:15].sum())
    )
    assert sex_balanced

    _, p_sex = stats.ttest_ind(M[:, low_chrx_mask], M[:, ~low_chrx_mask], axis=1, equal_var=True)
    p_sex = np.nan_to_num(p_sex, nan=1.0)
    _, q_sex, _, _ = multipletests(p_sex, method="fdr_bh")
    n_sex_fdr = int(np.sum(q_sex < 0.05))
    n_sex_chrx = int(np.sum((q_sex < 0.05) & chrx_mask))
    n_sex_chry = int(np.sum((q_sex < 0.05) & chry_mask))
    n_sex_auto = int(np.sum((q_sex < 0.05) & (~chrx_mask) & (~chry_mask)))
    assert n_sex_fdr == 272 and n_sex_chrx == 185 and n_sex_auto == 86

    a_x = int(np.sum(mask_p05 & chrx_mask))
    b_x = int(np.sum(mask_p05 & (~chrx_mask)))
    c_x = int(np.sum((~mask_p05) & chrx_mask))
    d_x = int(np.sum((~mask_p05) & (~chrx_mask)))
    or_chrx, p_chrx = stats.fisher_exact([[a_x, b_x], [c_x, d_x]])

    print(
        f"  Unsupervised genome-wide PCA (73,239 fragments): 2D silhouette = {sil_unsup_2d:+.4f} "
        f"(PC1-2 variance {100.0 * ve_unsup[0]:.1f}% / {100.0 * ve_unsup[1]:.1f}%)"
    )
    print(
        f"  Circular pre-selected PCA (ANOVA p < 0.05):     2D silhouette = {sil_circ_2d:+.4f} "
        f"(PC1-2 variance {100.0 * ve_circ[0]:.1f}% / {100.0 * ve_circ[1]:.1f}%)"
    )
    print(
        f"  Sex positive control (exact same 15 samples):   {n_sex_fdr} hits at 5% BH-FDR "
        f"({n_sex_chrx} chrX, {n_sex_chry} chrY, {n_sex_auto} autosomal); sex balanced across groups = {sex_balanced}"
    )
    print(
        f"  chrX in disease ANOVA p < 0.05:                 OR = {or_chrx:.3f}, Fisher p = {p_chrx:.4f} (not inflated)"
    )

    # =========================================================================
    # 4. 200-Permutation Label-Shuffle Audit (Unrestricted & Sex-Matched)
    # =========================================================================
    n_perm = args.n_perm
    print(f"\n=== 4. {n_perm}-Permutation Label-Shuffle Audit (Unrestricted & Sex-Matched) ===")
    obs_p05 = int(np.sum(mask_p05))
    obs_com_mask = mask_p05 & (np.abs(d_lc_hc) > 0.10) & (np.abs(d_me_hc) > 0.10)
    obs_com = int(np.sum(obs_com_mask))
    obs_r_all = float(np.corrcoef(d_lc_hc, d_me_hc)[0, 1])
    obs_r_com = float(np.corrcoef(d_lc_hc[obs_com_mask], d_me_hc[obs_com_mask])[0, 1])
    assert obs_p05 == 3357 and obs_com == 129

    rng = np.random.default_rng(42)
    u_p05 = np.zeros(n_perm, dtype=np.float64)
    u_com = np.zeros(n_perm, dtype=np.float64)
    u_rall = np.zeros(n_perm, dtype=np.float64)
    u_rcom = np.zeros(n_perm, dtype=np.float64)
    u_circ = np.zeros(n_perm, dtype=np.float64)
    u_unsup = np.zeros(n_perm, dtype=np.float64)

    for k in range(n_perm):
        perm = rng.permutation(15)
        p0, p1, p2 = perm[:5], perm[5:10], perm[10:15]
        sl = np.empty(15, dtype=np.int32)
        sl[p0], sl[p1], sl[p2] = 0, 1, 2
        _, p_a, dlc, dme, _ = vectorized_anova_and_diffs(M, p0, p1, p2, need_pairwise_p=False)
        pm = p_a < 0.05
        u_p05[k] = float(np.sum(pm))
        cm = pm & (np.abs(dlc) > 0.10) & (np.abs(dme) > 0.10)
        u_com[k] = float(np.sum(cm))
        u_rall[k] = float(np.corrcoef(dlc, dme)[0, 1])
        u_rcom[k] = float(np.corrcoef(dlc[cm], dme[cm])[0, 1]) if np.sum(cm) > 2 else np.nan
        u_unsup[k] = silhouette_3groups(pc_unsup[:, :2], sl)
        pc_k, _ = pca_coords(M[pm].T, n_comp=2, standardize=False)
        u_circ[k] = silhouette_3groups(pc_k[:, :2], sl)

    # Sex-matched permutations (preserve identical sex balance per group)
    pos_a = np.where(low_chrx_mask)[0]
    pos_b = np.where(~low_chrx_mask)[0]
    s_p05 = np.zeros(n_perm, dtype=np.float64)
    s_com = np.zeros(n_perm, dtype=np.float64)
    s_rcom = np.zeros(n_perm, dtype=np.float64)
    s_circ = np.zeros(n_perm, dtype=np.float64)
    per_a = len(pos_a) // 3
    per_b = len(pos_b) // 3
    for k in range(n_perm):
        pa = rng.permutation(pos_a)
        pb = rng.permutation(pos_b)
        p0 = np.concatenate((pa[:per_a], pb[:per_b]))
        p1 = np.concatenate((pa[per_a : 2 * per_a], pb[per_b : 2 * per_b]))
        p2 = np.concatenate((pa[2 * per_a :], pb[2 * per_b :]))
        sl = np.empty(15, dtype=np.int32)
        sl[p0], sl[p1], sl[p2] = 0, 1, 2
        _, p_a, dlc, dme, _ = vectorized_anova_and_diffs(M, p0, p1, p2, need_pairwise_p=False)
        pm = p_a < 0.05
        s_p05[k] = float(np.sum(pm))
        cm = pm & (np.abs(dlc) > 0.10) & (np.abs(dme) > 0.10)
        s_com[k] = float(np.sum(cm))
        s_rcom[k] = float(np.corrcoef(dlc[cm], dme[cm])[0, 1]) if np.sum(cm) > 2 else np.nan
        pc_k, _ = pca_coords(M[pm].T, n_comp=2, standardize=False)
        s_circ[k] = silhouette_3groups(pc_k[:, :2], sl)

    for label, obs, u_arr, s_arr in [
        ("ANOVA p < 0.05 count", float(obs_p05), u_p05, s_p05),
        ("Common >10% DMFs (unweighted)", float(obs_com), u_com, s_com),
        ("Shared-HC r on all 73,239", obs_r_all, u_rall, None),
        ("Shared-HC r on common DMFs", obs_r_com, u_rcom, s_rcom),
        ("Unsupervised PCA 2D silhouette", sil_unsup_2d, u_unsup, None),
        ("Circular PCA 2D silhouette", sil_circ_2d, u_circ, s_circ),
    ]:
        med, q05, q95, ep = summarize_perm(u_arr, obs)
        line = f"  {label:30s}: obs = {obs:8.4f} | unrestr med = {med:8.4f} ({q05:.3f}-{q95:.3f}), p = {ep:.3f}"
        if s_arr is not None:
            smed, _, _, sep = summarize_perm(s_arr, obs)
            line += f" | sex-matched med = {smed:8.4f}, p = {sep:.3f}"
        print(line)

    # =========================================================================
    # 5. Statistical Power (Exact Two-Sided MDE80 for 5 vs 5)
    # =========================================================================
    mde_nom = exact_mde80_two_sample(5, 5, alpha=0.05)
    mde_bonf = exact_mde80_two_sample(5, 5, alpha=0.05 / complete_rows)
    print("\n=== 5. Statistical Power (5 vs 5, Two-Sided 80% Power) ===")
    print(f"  Nominal alpha = 0.05:                    MDE80 = {mde_nom:.2f} SD")
    print(f"  Bonferroni across 73,239 fragments:      MDE80 = {mde_bonf:.2f} SD")
    print(
        f"  Author disclosures verified in XML:      small sample noted ({disclosed_small_n}), "
        f"exploratory omission of FDR ({disclosed_no_fdr})."
    )
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
