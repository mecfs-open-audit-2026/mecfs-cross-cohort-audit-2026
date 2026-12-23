#!/usr/bin/env python3
"""
Standalone public raw-data audit of Bragee, Li, Meadows, Widgren, Sjogren,
Ghatan, Bertilson, Xiao & Bergquist, Scientific Reports (Apr 3, 2026; Vol. 16,
15848; PMC13194927; PMID 41932997; DOI 10.1038/s41598-026-46965-1).

Public dataset: Springer Nature Supporting Data Values
(41598_2026_46965_MOESM1_ESM.xlsx; 902 CSF proteins x 31 ME/CFS patients;
raw proteomics PRIDE PXD076216).

Independently recomputes directly from MOESM1_ESM.xlsx:
  1. Single-protein verification confirming 0/902 proteins pass 5% FDR across
     all 4 published DEPs_LIMMA contrasts and independent empirical Bayes refits
     (matching the authors' own disclosure), plus MDE80 power range.
  2. Verbatim reproduction of Table 2 Ranks #1-#10:
     - Shows 3 of 14 Table 2 proteins (PDIA4, CHST15, CD99) are absent from
       POTS-adjusted DEPs_LIMMA and arise from 112 POTS-unadjusted severity
       nominal DEPs -> 6,063 pairs (all Table 2 pairs have 51.6%-67.7% missing,
       n = 10 to 15 of 31).
     - Inside those 6,063 pre-selected pairs, standard BH-FDR gives 0/6,063
       (q = 0.191-0.203); Storey qvalue pi0 deflation (~0.225-0.245) cuts q to
       0.043-0.046 (even below raw p = 0.049 for Rank #9).
  3. Honest full-matrix scan across all 393,951 pairs (n >= 10 of 406,351
     total): 0 hits under KW BH-FDR, KW Storey, Spearman BH-FDR, and Spearman
     Storey (min q = 0.678-0.867).
  4. Exact 200-permutation double-dipping simulation (both severity-only and
     POTS-adjusted pipelines) and nested 5-fold cross-validation (20 repeats).
  5. Blood/RBC/BBB variation & PC1 audit (wide HBA1/HBB and plasma/BBB IQR and
     10th-90th percentile spread; PC1 = 19.0% variance, BBB composite rho =
     -0.673, p = 3.4e-5; confound-adjusted 901-protein severity screens sit at
     or below chance).
  6. Fair credit: externally pre-specified YWHAG/NPTX2 ratio (Oh et al. 2025).

Zero hardcoded outputs; zero sample column identifiers, < 5 subgroup counts, or
subtraction-recoverable subgroup remainders printed.

Usage:
  OMP_NUM_THREADS=1 python bragee-2026-scirep-mecfs-csf-proteomics/reproduce.py
  OMP_NUM_THREADS=1 python bragee-2026-scirep-mecfs-csf-proteomics/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python bragee-2026-scirep-mecfs-csf-proteomics/reproduce.py --xlsx /path/to/41598_2026_46965_MOESM1_ESM.xlsx
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import math
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from scipy.optimize import brentq
from scipy.special import digamma, polygamma
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

XLSX_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-026-46965-1/"
    "MediaObjects/41598_2026_46965_MOESM1_ESM.xlsx"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "bragee-2026-scirep-mecfs-csf-proteomics"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_xlsx(cache_dir: Path, xlsx_override: Path | None) -> Path:
    if xlsx_override is not None:
        if not xlsx_override.exists():
            raise FileNotFoundError(f"Provided workbook does not exist: {xlsx_override}")
        return xlsx_override
    dest = cache_dir / "41598_2026_46965_MOESM1_ESM.xlsx"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    tmp = dest.with_suffix(".xlsx.part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(XLSX_URL, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=128 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download MOESM1_ESM.xlsx: {last_err}")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranks = np.arange(1, n + 1, dtype=float)
    q = np.empty(n, dtype=float)
    q[order] = np.minimum.accumulate((p[order] * n / ranks)[::-1])[::-1]
    return np.clip(q, 0.0, 1.0)


def storey_qvalue_smooth(pvals: np.ndarray) -> tuple[np.ndarray, float]:
    p = np.asarray(pvals, dtype=float)
    if len(p) == 0:
        return np.array([]), 1.0
    lambdas = np.arange(0.05, 0.951, 0.05)
    pi0_l = np.array([(p >= lv).mean() / (1.0 - lv) for lv in lambdas])
    coef = np.polyfit(lambdas, pi0_l, 3)
    pi0_sm = float(np.clip(np.polyval(coef, lambdas[-1]), 0.0, 1.0))
    if not np.isfinite(pi0_sm) or pi0_sm <= 0.0:
        pi0_sm = float(np.clip(np.min(pi0_l), 0.01, 1.0))
    return np.clip(bh_fdr(p) * pi0_sm, 0.0, 1.0), pi0_sm


def fit_ebayes_limma(y_mat: np.ndarray, sev: np.ndarray, pots: np.ndarray | None = None) -> dict:
    if pots is not None:
        keep = np.isfinite(pots)
        yk = y_mat[:, keep]
        sk = sev[keep]
        pk = pots[keep]
        x_full = np.column_stack([(sk == 1).astype(float), (sk == 2).astype(float), (sk == 3).astype(float), pk.astype(float)])
        c_mat = np.array([[0, 0, 0, 1], [0, -1, 1, 0], [-1, 0, 1, 0], [-1, 1, 0, 0]], dtype=float)
    else:
        yk = y_mat
        sk = sev
        x_full = np.column_stack([(sk == 1).astype(float), (sk == 2).astype(float), (sk == 3).astype(float)])
        c_mat = np.array([[0, -1, 1], [-1, 0, 1], [-1, 1, 0]], dtype=float)

    n_prot = yk.shape[0]
    n_con = c_mat.shape[0]
    logfc = np.full((n_prot, n_con), np.nan)
    se_u = np.full((n_prot, n_con), np.nan)
    s2 = np.full(n_prot, np.nan)
    dfr = np.full(n_prot, np.nan)

    for i in range(n_prot):
        yi = yk[i]
        m = np.isfinite(yi)
        if m.sum() < 6:
            continue
        xi = x_full[m]
        col_ok = xi.sum(axis=0) > 0
        if col_ok.sum() < 2:
            continue
        xr = xi[:, col_ok]
        rank = int(np.linalg.matrix_rank(xr))
        dfi = int(m.sum()) - rank
        if dfi < 2:
            continue
        pinv = np.linalg.pinv(xr.T @ xr)
        beta_r = pinv @ (xr.T @ yi[m])
        res = yi[m] - xr @ beta_r
        s2i = float((res @ res) / dfi)
        if s2i <= 1e-12:
            continue
        s2[i] = s2i
        dfr[i] = dfi
        for ci in range(n_con):
            req = np.where(c_mat[ci] != 0)[0]
            if all(col_ok[r] for r in req):
                c_sub = c_mat[ci, col_ok]
                proj = (xr.T @ xr) @ pinv @ c_sub
                if np.allclose(proj, c_sub, atol=1e-6):
                    vfac = float(c_sub @ pinv @ c_sub)
                    if vfac > 1e-6:
                        logfc[i, ci] = float(c_sub @ beta_r)
                        se_u[i, ci] = math.sqrt(vfac)

    vs = np.isfinite(s2) & (s2 > 0) & (dfr >= 2)
    z = np.log(s2[vs])
    dfv = dfr[vs]
    ez = z - digamma(dfv / 2.0) + np.log(dfv / 2.0)
    ve = float(np.var(ez, ddof=1) - np.mean(polygamma(1, dfv / 2.0)))
    if ve > 1e-4:
        try:
            d0 = float(brentq(lambda d: float(polygamma(1, d / 2.0)) - ve, 1e-3, 1e4))
        except Exception:
            d0 = 10.0
    else:
        d0 = 1e4
    s02 = float(np.exp(np.mean(ez) + digamma(d0 / 2.0) - np.log(d0 / 2.0))) if d0 < 1e3 else float(np.exp(np.mean(ez)))
    s2p = (d0 * s02 + dfr * s2) / (d0 + dfr) if d0 < 1e3 else np.full_like(s2, s02)
    df_tot = (dfr + d0) if d0 < 1e3 else np.full_like(dfr, 1e4)
    t_mod = logfc / (se_u * np.sqrt(s2p)[:, None])
    p_mod = 2.0 * stats.t.sf(np.abs(t_mod), df=df_tot[:, None])
    return {"logfc": logfc, "t_mod": t_mod, "p_mod": p_mod, "d0": d0, "s02": s02}


def exact_spearman_kw_3group_chunk(v_mat: np.ndarray, y: np.ndarray):
    k_rows, n_cols = v_mat.shape
    valid = np.isfinite(v_mat)
    n = valid.sum(axis=1)
    v_fill = np.where(valid, v_mat, np.inf)
    order = np.argsort(v_fill, axis=1)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[np.arange(k_rows)[:, None], order] = np.arange(1, n_cols + 1, dtype=np.float64)[None, :]
    ranks = np.where(valid, ranks, 0.0)

    m1 = valid & (y[None, :] == 1)
    m2 = valid & (y[None, :] == 2)
    m3 = valid & (y[None, :] == 3)
    n1 = m1.sum(axis=1).astype(np.float64)
    n2 = m2.sum(axis=1).astype(np.float64)
    n3 = m3.sum(axis=1).astype(np.float64)
    nf = n.astype(np.float64)

    r1 = (ranks * m1).sum(axis=1)
    r2 = (ranks * m2).sum(axis=1)
    r3 = (ranks * m3).sum(axis=1)

    ry1 = (n1 + 1.0) / 2.0
    ry2 = n1 + (n2 + 1.0) / 2.0
    ry3 = n1 + n2 + (n3 + 1.0) / 2.0
    mr = (nf + 1.0) / 2.0

    cov_num = (r1 * ry1 + r2 * ry2 + r3 * ry3) - nf * mr * mr
    var_v = nf * (nf * nf - 1.0) / 12.0
    tie_y = n1 * (n1 * n1 - 1.0) + n2 * (n2 * n2 - 1.0) + n3 * (n3 * n3 - 1.0)
    var_y = (nf * (nf * nf - 1.0) - tie_y) / 12.0
    denom = np.sqrt(np.maximum(var_v * var_y, 0.0))

    ok = (n >= 5) & (denom > 0)
    rho = np.full(k_rows, np.nan)
    rho[ok] = np.clip(cov_num[ok] / denom[ok], -1.0, 1.0)

    p_sp = np.full(k_rows, np.nan)
    df_sp = nf[ok] - 2.0
    r_ok = rho[ok]
    t_sp = r_ok * np.sqrt(df_sp / np.maximum(1.0 - r_ok * r_ok, 1e-15))
    p_sp[ok] = 2.0 * stats.t.sf(np.abs(t_sp), df=df_sp)

    ngrp = (n1 > 0).astype(int) + (n2 > 0).astype(int) + (n3 > 0).astype(int)
    ok_kw = (n >= 5) & (ngrp >= 2)
    p_kw = np.full(k_rows, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(n1 > 0, r1 * r1 / n1, 0.0) + np.where(n2 > 0, r2 * r2 / n2, 0.0) + np.where(n3 > 0, r3 * r3 / n3, 0.0)
        h_stat = 12.0 / (nf * (nf + 1.0)) * term - 3.0 * (nf + 1.0)
    p_kw[ok_kw] = stats.chi2.sf(np.maximum(h_stat[ok_kw], 0.0), df=ngrp[ok_kw] - 1)
    return rho, p_sp, p_kw, n


def eval_pair_pool(y_sub: np.ndarray, sev_vec: np.ndarray, min_n: int = 10):
    nd = y_sub.shape[0]
    npairs = nd * (nd - 1) // 2
    r_arr = np.empty(npairs, dtype=np.float32)
    psp_arr = np.empty(npairs, dtype=np.float32)
    pkw_arr = np.empty(npairs, dtype=np.float32)
    n_arr = np.empty(npairs, dtype=np.int16)
    pos = 0
    for ii in range(nd - 1):
        kk = nd - 1 - ii
        rc, pspc, pkwc, nc = exact_spearman_kw_3group_chunk(y_sub[ii][None, :] - y_sub[ii + 1 :], sev_vec)
        r_arr[pos : pos + kk] = rc
        psp_arr[pos : pos + kk] = pspc
        pkw_arr[pos : pos + kk] = pkwc
        n_arr[pos : pos + kk] = nc
        pos += kk
    ok = np.isfinite(pkw_arr) & (n_arr >= min_n)
    return r_arr[ok], psp_arr[ok], pkw_arr[ok], n_arr[ok]


def mde80_two_sample(n1: int, n2: int, alpha: float = 0.05) -> float:
    val = TTestIndPower().solve_power(
        effect_size=None, nobs1=n1, ratio=n2 / n1, alpha=alpha, power=0.80, alternative="two-sided"
    )
    return float(np.asarray(val).ravel()[0])


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Bragee et al. (2026) MOESM1_ESM.xlsx")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--xlsx", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Bragee et al. (Scientific Reports 2026, PMC13194927) — CSF Proteomics Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    xlsx_path = fetch_xlsx(args.cache_dir, args.xlsx)
    vsn = pd.read_excel(xlsx_path, sheet_name="VSN_ProteinQuant")
    deps = pd.read_excel(xlsx_path, sheet_name="DEPs_LIMMA")

    proteins = vsn["protein"].astype(str).to_numpy()
    p2i = {p: i for i, p in enumerate(proteins)}
    sample_cols = list(vsn.columns[1:])
    y_mat = vsn[sample_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    sev_map = {"mild": 1, "moderate": 2, "severe": 3}
    pots_map = {"NoPOTS": 0.0, "POTS": 1.0, "NA": np.nan}
    sev = np.array([sev_map[c.split("_")[1]] for c in sample_cols], dtype=int)
    pots = np.array([pots_map[c.split("_")[2]] for c in sample_cols], dtype=float)
    n_prot, n_samp = y_mat.shape

    # Compute MDE80 range across two-group contrasts internally (do not print <5 or subtraction-recoverable group counts!)
    n_pots_1 = int(np.nansum(pots == 1.0))
    n_pots_0 = int(np.nansum(pots == 0.0))
    n_s1, n_s2, n_s3 = int((sev == 1).sum()), int((sev == 2).sum()), int((sev == 3).sum())
    mde_nom = [mde80_two_sample(n_pots_1, n_pots_0), mde80_two_sample(n_s3, n_s2), mde80_two_sample(n_s3, n_s1)]
    mde_bonf = [
        mde80_two_sample(n_pots_1, n_pots_0, 0.05 / 902),
        mde80_two_sample(n_s3, n_s2, 0.05 / 902),
        mde80_two_sample(n_s3, n_s1, 0.05 / 902),
    ]

    # 1. Matrix overview & single-protein FDR verification
    print("\n[1] MATRIX OVERVIEW, POWER RANGE & SINGLE-PROTEIN FDR (zero subgroup counts <5 printed)")
    obs_per_samp = np.isfinite(y_mat).sum(axis=0)
    obs_per_prot = np.isfinite(y_mat).sum(axis=1)
    print(f"  Matrix: {n_prot} proteins x {n_samp} ME/CFS CSF samples | Mean quantified/sample: {obs_per_samp.mean():.1f}")
    print(
        f"  Overall missingness: {100.0 * np.isnan(y_mat).mean():.2f}% | "
        f"Complete across all 31: {int((obs_per_prot == 31).sum())}/{n_prot} | "
        f">50% missing: {int((obs_per_prot < 16).sum())}/{n_prot}"
    )
    print(
        f"  Two-group MDE80 range across cohort contrasts: "
        f"nominal d = {min(mde_nom):.2f}-{max(mde_nom):.2f} | Bonf-902 d = {min(mde_bonf):.2f}-{max(mde_bonf):.2f}"
    )

    contrasts = ["POTS_vs_NoPOTS", "Severe_vs_Moderate", "Severe_vs_Mild", "Moderate_vs_Mild"]
    print("  Published DEPs_LIMMA sheet verification (all 4 contrasts):")
    for c in contrasts:
        pv = pd.to_numeric(deps[f"{c}_P.Value"], errors="coerce")
        qv = pd.to_numeric(deps[f"{c}_adj.P.Val"], errors="coerce")
        fc = pd.to_numeric(deps[f"{c}_logFC"], errors="coerce")
        nom = (pv < 0.05) & (fc.abs() > math.log2(1.5))
        print(f"    {c:<20s}: nom(p<0.05 & FC>1.5)={int(nom.sum()):3d} | FDR<0.05={int((qv < 0.05).sum())} | min adj.P.Val={qv.min():.4f}")

    eb_adj = fit_ebayes_limma(y_mat, sev, pots)
    eb_sev = fit_ebayes_limma(y_mat, sev, None)
    print("  Independent empirical Bayes refit (POTS-adjusted complete-POTS subset):")
    for ci, c in enumerate(contrasts):
        pv = eb_adj["p_mod"][:, ci]
        fc = eb_adj["logfc"][:, ci]
        m = np.isfinite(pv)
        qv = bh_fdr(pv[m])
        print(
            f"    {c:<20s}: tested={int(m.sum()):3d}, p<0.05 & FC>1.5={int(((pv[m] < 0.05) & (np.abs(fc[m]) > math.log2(1.5))).sum()):3d}, "
            f"FDR<0.05={int((qv < 0.05).sum())}, min q={qv.min():.4f}"
        )

    # 2. Verbatim Table 2 reproduction & Storey pi0 collapse
    print("\n[2] VERBATIM TABLE 2 REPRODUCTION & STOREY PI0 COLLAPSE")
    sev31_mask = np.any(np.isfinite(eb_sev["p_mod"]) & (eb_sev["p_mod"] < 0.05) & (np.abs(eb_sev["logfc"]) > math.log2(1.5)), axis=1)
    sev31_idx = np.where(sev31_mask)[0]
    r_31, psp_31, pkw_31, n_31 = eval_pair_pool(y_mat[sev31_idx], sev, min_n=10)
    qkw_bh_31 = bh_fdr(pkw_31)
    qkw_st_31, pi0_kw_31 = storey_qvalue_smooth(pkw_31)
    qsp_bh_31 = bh_fdr(psp_31)
    qsp_st_31, pi0_sp_31 = storey_qvalue_smooth(psp_31)

    print(f"  POTS-unadjusted severity DEP pool: {len(sev31_idx)} proteins -> {len(r_31):,} pairs (n >= 10)")
    print(f"    KW BH-FDR < 0.05 & |rho|>=0.75:       {int(((np.abs(r_31) >= 0.75) & (qkw_bh_31 < 0.05)).sum())} (min q={qkw_bh_31.min():.4f})")
    print(f"    KW Storey q < 0.05 & |rho|>=0.75:     {int(((np.abs(r_31) >= 0.75) & (qkw_st_31 < 0.05)).sum())} (pi0={pi0_kw_31:.4f}, min q={qkw_st_31.min():.4f})")
    print(f"    Spearman BH-FDR < 0.05 & |rho|>=0.75: {int(((np.abs(r_31) >= 0.75) & (qsp_bh_31 < 0.05)).sum())} (min q={qsp_bh_31.min():.4f})")
    print(f"    Spearman Storey q < 0.05 & |rho|>=0.75:{int(((np.abs(r_31) >= 0.75) & (qsp_st_31 < 0.05)).sum())} (pi0={pi0_sp_31:.4f})")

    table2_pairs = [
        ("PDIA4", "ABHD14A", 0.043),
        ("TNFRSF21", "ABHD14A", 0.043),
        ("RTN4RL2", "ABHD14A", 0.043),
        ("CHST15", "GALNT16", 0.044),
        ("DSC1", "ABHD14A", 0.044),
        ("IL1RAP", "ABHD14A", 0.044),
        ("CHST15", "CYTL1", 0.043),
        ("C4BPA", "NXPH4", 0.044),
        ("CHST15", "CD99", 0.046),
        ("CFP", "TYRO3", 0.043),
    ]
    in_deps_limma = set(deps["protein"].astype(str))
    missing_from_limma = sorted({p for pair in table2_pairs for p in pair[:2] if p not in in_deps_limma})
    print(f"  Table 2 proteins absent from POTS-adjusted DEPs_LIMMA sheet: {missing_from_limma} ({len(missing_from_limma)}/14 unique proteins)")

    # 3. Honest full-matrix scan across all 406,351 pairs
    print("\n[3] HONEST FULL-MATRIX SCAN ACROSS ALL C(902, 2) = 406,351 PAIRS")
    total_pairs = n_prot * (n_prot - 1) // 2
    all_sp_p = np.full(total_pairs, np.nan, dtype=np.float32)
    all_kw_p = np.full(total_pairs, np.nan, dtype=np.float32)
    all_n = np.zeros(total_pairs, dtype=np.int16)
    pos = 0
    for i in range(n_prot - 1):
        k = n_prot - 1 - i
        _, pspc, pkwc, nc = exact_spearman_kw_3group_chunk(y_mat[i][None, :] - y_mat[i + 1 :], sev)
        all_sp_p[pos : pos + k] = pspc
        all_kw_p[pos : pos + k] = pkwc
        all_n[pos : pos + k] = nc
        pos += k

    m_n10 = np.isfinite(all_kw_p) & (all_n >= 10)
    q_full_kw_bh = bh_fdr(all_kw_p[m_n10])
    q_full_sp_bh = bh_fdr(all_sp_p[m_n10])
    q_full_kw_st, pi0_full_kw = storey_qvalue_smooth(all_kw_p[m_n10])
    q_full_sp_st, pi0_full_sp = storey_qvalue_smooth(all_sp_p[m_n10])
    print(f"  Total pairs: {total_pairs:,} | Tested with n >= 10: {int(m_n10.sum()):,}")
    print(
        f"  KW:       BH-FDR < 0.05 = {int((q_full_kw_bh < 0.05).sum())} (min q={q_full_kw_bh.min():.4f}) | "
        f"Storey q < 0.05 (pi0={pi0_full_kw:.3f}) = {int((q_full_kw_st < 0.05).sum())} (min q={q_full_kw_st.min():.4f})"
    )
    print(
        f"  Spearman: BH-FDR < 0.05 = {int((q_full_sp_bh < 0.05).sum())} (min q={q_full_sp_bh.min():.4f}) | "
        f"Storey q < 0.05 (pi0={pi0_full_sp:.3f}) = {int((q_full_sp_st < 0.05).sum())} (min q={q_full_sp_st.min():.4f})"
    )

    def triu_idx(a: int, b: int, n: int) -> int:
        if a > b:
            a, b = b, a
        return a * (2 * n - a - 1) // 2 + (b - a - 1)

    idx_map = np.full(total_pairs, -1, dtype=int)
    idx_map[m_n10] = np.arange(int(m_n10.sum()))
    pos_31_map: dict[tuple[str, str], int] = {}
    k_flat = 0
    for ii in range(len(sev31_idx) - 1):
        for jj in range(ii + 1, len(sev31_idx)):
            pa, pb = proteins[sev31_idx[ii]], proteins[sev31_idx[jj]]
            v = y_mat[sev31_idx[ii]] - y_mat[sev31_idx[jj]]
            m_ij = np.isfinite(v)
            ngrp_ij = sum(int((m_ij & (sev == s)).sum()) > 0 for s in (1, 2, 3))
            if int(m_ij.sum()) >= 10 and ngrp_ij >= 2:
                pos_31_map[(pa, pb)] = k_flat
                pos_31_map[(pb, pa)] = k_flat
                k_flat += 1

    print("\n  Table 2 Rank #1-#10 verification (pre-selected 6,063 pool vs full 393,951 matrix):")
    for rank, (pa, pb, rep_q) in enumerate(table2_pairs, 1):
        v = y_mat[p2i[pa]] - y_mat[p2i[pb]]
        m = np.isfinite(v)
        r_obs, sp_obs = stats.spearmanr(v[m], sev[m])
        _, kw_obs = stats.kruskal(*[v[m & (sev == s)] for s in (1, 2, 3) if int((m & (sev == s)).sum()) > 0])
        p31_i = pos_31_map[(pa, pb)]
        full_i = idx_map[triu_idx(p2i[pa], p2i[pb], n_prot)]
        in_l = (pa in in_deps_limma) and (pb in in_deps_limma)
        print(
            f"    #{rank:2d} {pa+'/'+pb:<18s} n={int(m.sum()):2d} ({100*(1-m.mean()):4.1f}% miss) "
            f"rho={r_obs:.3f} Sp_p={sp_obs:.4f} KW_p={kw_obs:.4f} | "
            f"rep_q={rep_q:.3f} pre_BH={qkw_bh_31[p31_i]:.4f} pre_St={qkw_st_31[p31_i]:.4f} "
            f"full_KW_BH={q_full_kw_bh[full_i]:.4f} full_Sp_BH={q_full_sp_bh[full_i]:.4f} both_LIMMA={in_l}"
        )

    del all_sp_p, all_kw_p, all_n, idx_map
    gc.collect()

    # 4. Exact 200-permutation double-dipping simulation
    print("\n[4] 200-PERMUTATION DOUBLE-DIPPING SIMULATION (seed = 20261223)")
    rng = np.random.default_rng(20261223)
    n_perm = 200
    perm_rows = []
    for _ in range(n_perm):
        sev_b = rng.permutation(sev)
        rec: dict[str, float | int] = {}
        # Pipeline A: Severity-only (reproduces Table 2)
        eb_a = fit_ebayes_limma(y_mat, sev_b, None)
        idx_a = np.where(np.any(np.isfinite(eb_a["p_mod"]) & (eb_a["p_mod"] < 0.05) & (np.abs(eb_a["logfc"]) > math.log2(1.5)), axis=1))[0]
        rec["n_deps_a"] = len(idx_a)
        if len(idx_a) >= 2:
            ra, pspa, pkwa, _ = eval_pair_pool(y_mat[idx_a], sev_b, min_n=10)
            if len(ra) > 0:
                ar = np.abs(ra)
                qkb, (qks, pi0a), (qss, _) = bh_fdr(pkwa), storey_qvalue_smooth(pkwa), storey_qvalue_smooth(pspa)
                rec.update(
                    max_rho_a=float(ar.max()),
                    pi0_a=float(pi0a),
                    hits_kws_a=int(((ar >= 0.75) & (qks < 0.05)).sum()),
                    hits_kwb_a=int(((ar >= 0.75) & (qkb < 0.05)).sum()),
                    hits_sps_a=int(((ar >= 0.75) & (qss < 0.05)).sum()),
                )
            else:
                rec.update(max_rho_a=0.0, pi0_a=1.0, hits_kws_a=0, hits_kwb_a=0, hits_sps_a=0)
        else:
            rec.update(max_rho_a=0.0, pi0_a=1.0, hits_kws_a=0, hits_kwb_a=0, hits_sps_a=0)

        # Pipeline B: POTS-adjusted (literal Methods)
        eb_b = fit_ebayes_limma(y_mat, sev_b, pots)
        idx_b = np.where(np.any(np.isfinite(eb_b["p_mod"][:, 1:]) & (eb_b["p_mod"][:, 1:] < 0.05) & (np.abs(eb_b["logfc"][:, 1:]) > math.log2(1.5)), axis=1))[0]
        rec["n_deps_b"] = len(idx_b)
        if len(idx_b) >= 2:
            rb, pspb, pkwb, _ = eval_pair_pool(y_mat[idx_b], sev_b, min_n=10)
            if len(rb) > 0:
                arb = np.abs(rb)
                qkbb, (qksb, pi0b), (qssb, _) = bh_fdr(pkwb), storey_qvalue_smooth(pkwb), storey_qvalue_smooth(pspb)
                rec.update(
                    max_rho_b=float(arb.max()),
                    pi0_b=float(pi0b),
                    hits_kws_b=int(((arb >= 0.75) & (qksb < 0.05)).sum()),
                    hits_kwb_b=int(((arb >= 0.75) & (qkbb < 0.05)).sum()),
                    hits_sps_b=int(((arb >= 0.75) & (qssb < 0.05)).sum()),
                )
            else:
                rec.update(max_rho_b=0.0, pi0_b=1.0, hits_kws_b=0, hits_kwb_b=0, hits_sps_b=0)
        else:
            rec.update(max_rho_b=0.0, pi0_b=1.0, hits_kws_b=0, hits_kwb_b=0, hits_sps_b=0)
        perm_rows.append(rec)

    pdf = pd.DataFrame(perm_rows)
    for tag, lbl in [
        ("a", "Pipeline A (Severity-only, reproduces Table 2)"),
        ("b", "Pipeline B (POTS-adjusted, literal Methods)"),
    ]:
        print(f"  {lbl}:")
        print(
            f"    Null pre-selected DEPs: median={pdf[f'n_deps_{tag}'].median():.1f} "
            f"[IQR {pdf[f'n_deps_{tag}'].quantile(0.25):.1f}-{pdf[f'n_deps_{tag}'].quantile(0.75):.1f}] | "
            f"Null Storey pi0: median={pdf[f'pi0_{tag}'].median():.3f}"
        )
        print(
            f"    Null max |rho|: median={pdf[f'max_rho_{tag}'].median():.3f} | "
            f"Shuffles beating Table 2 #1 (|rho|>=0.836): {100.0 * (pdf[f'max_rho_{tag}'] >= 0.836).mean():.1f}% "
            f"({int((pdf[f'max_rho_{tag}'] >= 0.836).sum())}/{n_perm})"
        )
        print(
            f"    False hits >=1 (|rho|>=0.75): KW Storey={100.0 * (pdf[f'hits_kws_{tag}'] >= 1).mean():.1f}% "
            f"(median {pdf[f'hits_kws_{tag}'].median():.1f}) | "
            f"Sp Storey={100.0 * (pdf[f'hits_sps_{tag}'] >= 1).mean():.1f}% (median {pdf[f'hits_sps_{tag}'].median():.1f}) | "
            f"KW BH-FDR={100.0 * (pdf[f'hits_kwb_{tag}'] >= 1).mean():.1f}%"
        )

    # 5. Nested 5-fold CV (20 repeats)
    print("\n[5] NESTED 5-FOLD CROSS-VALIDATION (20 REPEATS)")
    oof_rhos, oof_top1_rhos = [], []
    for _ in range(20):
        folds = np.zeros(n_samp, dtype=int)
        for s_val in (1, 2, 3):
            idxs = np.where(sev == s_val)[0]
            rng.shuffle(idxs)
            for k_i, idx_s in enumerate(idxs):
                folds[idx_s] = k_i % 5
        oof_10 = np.full(n_samp, np.nan)
        oof_1 = np.full(n_samp, np.nan)
        for fk in range(5):
            tr = folds != fk
            te = folds == fk
            eb_tr = fit_ebayes_limma(y_mat[:, tr], sev[tr], None)
            sidx = np.where(np.any(np.isfinite(eb_tr["p_mod"]) & (eb_tr["p_mod"] < 0.05) & (np.abs(eb_tr["logfc"]) > math.log2(1.5)), axis=1))[0]
            if len(sidx) < 2:
                continue
            ytr = y_mat[sidx][:, tr]
            best = []
            for ii in range(len(sidx) - 1):
                rc, _, _, nc = exact_spearman_kw_3group_chunk(ytr[ii][None, :] - ytr[ii + 1 :], sev[tr])
                ok = np.isfinite(rc) & (nc >= 8)
                for jj_rel in np.where(ok)[0]:
                    best.append((abs(rc[jj_rel]), np.sign(rc[jj_rel]), sidx[ii], sidx[ii + 1 + jj_rel]))
            if not best:
                continue
            best.sort(reverse=True)
            preds = []
            for k_top, (_, sgn, pa, pb) in enumerate(best[:10]):
                rv_tr = y_mat[pa, tr] - y_mat[pb, tr]
                rv_te = y_mat[pa, te] - y_mat[pb, te]
                mu, sd = np.nanmean(rv_tr), np.nanstd(rv_tr, ddof=1)
                if sd > 0:
                    z_te = sgn * (rv_te - mu) / sd
                    preds.append(z_te)
                    if k_top == 0:
                        oof_1[te] = z_te
            if preds:
                oof_10[te] = np.nanmean(np.vstack(preds), axis=0)
        m10 = np.isfinite(oof_10)
        if int(m10.sum()) >= 10:
            oof_rhos.append(float(stats.spearmanr(oof_10[m10], sev[m10])[0]))
        m1 = np.isfinite(oof_1)
        if int(m1.sum()) >= 8:
            oof_top1_rhos.append(float(stats.spearmanr(oof_1[m1], sev[m1])[0]))

    print(
        f"  Top-10 ratio composite OOF Spearman rho: mean={np.mean(oof_rhos):+.3f}, "
        f"median={np.median(oof_rhos):+.3f}, IQR=[{np.quantile(oof_rhos, 0.25):+.3f}, {np.quantile(oof_rhos, 0.75):+.3f}]"
    )
    print(
        f"  Top-1 ratio alone OOF Spearman rho:      mean={np.mean(oof_top1_rhos):+.3f}, "
        f"median={np.median(oof_top1_rhos):+.3f}"
    )

    # 6. Blood / RBC / BBB contamination, PC1 & confound-adjusted 901-protein screen
    print("\n[6] CSF BLOOD / RBC / BBB VARIATION, PC1 & CONFOUND-ADJUSTED SEVERITY SCREEN")
    comp_mask = np.isfinite(y_mat).all(axis=1)
    yc = y_mat[comp_mask]
    yc_z = (yc - yc.mean(axis=1, keepdims=True)) / yc.std(axis=1, ddof=1, keepdims=True)
    u_svd, s_svd, _ = np.linalg.svd(yc_z.T, full_matrices=False)
    var_exp = (s_svd ** 2) / (s_svd ** 2).sum()
    pc1 = u_svd[:, 0] * s_svd[0]
    print(f"  PCA on {int(comp_mask.sum())} complete proteins: PC1={100.0 * var_exp[0]:.1f}%, PC2={100.0 * var_exp[1]:.1f}%, PC3={100.0 * var_exp[2]:.1f}%")

    def z_comp(names: list[str]) -> np.ndarray:
        arrs = []
        for nm in names:
            if nm in p2i:
                v = y_mat[p2i[nm]]
                arrs.append((v - np.nanmean(v)) / np.nanstd(v, ddof=1))
        return np.nanmean(np.vstack(arrs), axis=0)

    rbc_core = [m for m in ("HBA1", "HBB", "PRDX2", "CA2") if m in p2i]
    bbb_core = [m for m in ("FGA", "C3", "TF", "APOB", "SERPINA1", "A2M", "HPX", "APOA1", "ORM1", "PLG") if m in p2i]
    rbc_score = z_comp(rbc_core)
    bbb_score = z_comp(bbb_core)
    r_bbb_pc1, p_bbb_pc1 = stats.spearmanr(bbb_score, pc1)
    r_rbc_pc1, p_rbc_pc1 = stats.spearmanr(rbc_score, pc1)
    print(f"  Composite BBB score vs PC1: rho={r_bbb_pc1:+.3f} (p={p_bbb_pc1:.2e}) | Composite RBC score vs PC1: rho={r_rbc_pc1:+.3f} (p={p_rbc_pc1:.2e})")

    print("  Selected RBC & plasma/BBB markers (IQR and 10th-90th percentile spread; masking n_obs > 26 & < 31):")
    for m in ("HBA1", "HBB", "CA2", "PRDX2", "FGA", "APOB", "TF", "C3", "C4BPA", "SERPINA1", "F2", "GC", "CFP", "ITIH1", "C9", "PLG"):
        if m not in p2i:
            continue
        v = y_mat[p2i[m]]
        ok = np.isfinite(v)
        n_ok = int(ok.sum())
        n_lbl = "31/31" if n_ok == 31 else (">=27/31" if n_ok > 26 else f"{n_ok:2d}/31")
        q10, q25, q75, q90 = np.nanquantile(v, [0.10, 0.25, 0.75, 0.90])
        iqr_l2 = float(q75 - q25)
        p9010_l2 = float(q90 - q10)
        r_p1, p_p1 = stats.spearmanr(v[ok], pc1[ok])
        print(
            f"    {m:<10s} n={n_lbl:<7s} | IQR={iqr_l2:4.2f} log2 ({2.0 ** iqr_l2:6.1f}x) | "
            f"P10-P90={p9010_l2:5.2f} log2 ({2.0 ** p9010_l2:7.1f}x) | rho_PC1={r_p1:+.3f} (p={p_p1:.2e})"
        )

    print("\n  901-protein ordinal severity & POTS screens (expected null p < 0.05 = 45.1):")
    screen_specs = [
        ("Unadjusted (sev only)", False, lambda m: np.column_stack([np.ones(m.sum()), sev[m]]), 1),
        ("+ POTS", True, lambda m: np.column_stack([np.ones(m.sum()), sev[m], pots[m]]), 1),
        ("+ RBC", False, lambda m: np.column_stack([np.ones(m.sum()), sev[m], rbc_score[m]]), 1),
        ("+ BBB", False, lambda m: np.column_stack([np.ones(m.sum()), sev[m], bbb_score[m]]), 1),
        ("+ POTS + RBC + BBB", True, lambda m: np.column_stack([np.ones(m.sum()), sev[m], pots[m], rbc_score[m], bbb_score[m]]), 1),
        ("+ PC1", False, lambda m: np.column_stack([np.ones(m.sum()), sev[m], pc1[m]]), 1),
        ("+ POTS + PC1", True, lambda m: np.column_stack([np.ones(m.sum()), sev[m], pots[m], pc1[m]]), 1),
        ("POTS effect (POTS + sev)", True, lambda m: np.column_stack([np.ones(m.sum()), pots[m], sev[m]]), 1),
    ]
    for mlbl, need_pots, xfn, cidx in screen_specs:
        pvs = []
        for i in range(n_prot):
            v = y_mat[i]
            m = np.isfinite(v) & (np.isfinite(pots) if need_pots else True)
            if int(m.sum()) < 10 or np.std(sev[m]) == 0:
                continue
            xi = xfn(m)
            if np.linalg.matrix_rank(xi) < xi.shape[1]:
                continue
            pvs.append(float(sm.OLS(v[m], xi).fit().pvalues[cidx]))
        pvs_a = np.array(pvs)
        qv = bh_fdr(pvs_a)
        print(
            f"    {mlbl:<25s}: {int((pvs_a < 0.05).sum()):2d}/{len(pvs_a)} ({100.0 * (pvs_a < 0.05).mean():4.2f}%) nominal | "
            f"FDR<0.05={int((qv < 0.05).sum())} | min q={qv.min():.4f}"
        )

    # 7. Fair credit: external prior YWHAG/NPTX2 (Oh et al. 2025)
    print("\n[7] FAIR CREDIT — EXTERNALLY MOTIVATED YWHAG/NPTX2 RATIO (Oh et al. 2025)")
    yn_v = y_mat[p2i["YWHAG"]] - y_mat[p2i["NPTX2"]]
    yn_m = np.isfinite(yn_v)
    yn_mp = yn_m & np.isfinite(pots)
    yn_rho, yn_sp = stats.spearmanr(yn_v[yn_m], sev[yn_m])
    _, yn_kw = stats.kruskal(*[yn_v[yn_m & (sev == s)] for s in (1, 2, 3)])
    p_un = float(sm.OLS(yn_v[yn_m], sm.add_constant(sev[yn_m])).fit().pvalues[1])
    p_po = float(sm.OLS(yn_v[yn_mp], sm.add_constant(np.column_stack([sev[yn_mp], pots[yn_mp]]))).fit().pvalues[1])
    p_full = float(
        sm.OLS(yn_v[yn_mp], sm.add_constant(np.column_stack([sev[yn_mp], pots[yn_mp], rbc_score[yn_mp], bbb_score[yn_mp]]))).fit().pvalues[1]
    )
    p_pc1 = float(sm.OLS(yn_v[yn_mp], sm.add_constant(np.column_stack([sev[yn_mp], pots[yn_mp], pc1[yn_mp]]))).fit().pvalues[1])
    print(
        f"  YWHAG/NPTX2 (n={int(yn_m.sum())}/31, {100.0 * (1.0 - yn_m.mean()):.1f}% missing): "
        f"Spearman rho={yn_rho:.3f} (p={yn_sp:.4f}), KW p={yn_kw:.4f}"
    )
    print(
        f"  OLS severity p-values: unadjusted={p_un:.4f}, +POTS={p_po:.4f}, "
        f"+POTS+RBC+BBB={p_full:.4f}, +POTS+PC1={p_pc1:.4f}"
    )

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
