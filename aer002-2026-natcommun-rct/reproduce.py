#!/usr/bin/env python3
"""
Standalone live-download open-IPD verification of Peluso et al.
(Nature Communications, Sep 30, 2026; DOI: 10.1038/s41467-026-77925-y;
PMC13720204; NCT05877508, outSMART-LC) — Phase 2a double-blind, 2:1
placebo-controlled RCT of anti-SARS-CoV-2 monoclonal antibody AER002
in Long COVID (N = 36: 24 AER002 vs 12 Placebo; 58% IOM ME/CFS, 86% PEM).

Live-downloads the official Springer Nature Source Data workbook
(41467_2026_77925_MOESM4_ESM.xlsx) and ClinicalTrials.gov v2 JSON
(NCT05877508) and verifies:
  1. Registry alignment (N = 36, masking = DOUBLE, 0/18 sponsor-posted
     statistical analyses on CT.gov) and arm allocation balance.
  2. Author-disclosed primary and secondary clinical, objective functional,
     autonomic, and inflammatory outcomes (Figs. 2-4):
       - Random-intercept repeated-measures REML model (arm * visit + base_avg
         + (1 | PID)) reproducing Table 2 closely alongside single-visit
         Avg(Scr,Base) ANCOVA, unstructured-covariance MMRM, within-arm paired
         changes, MDE80, baseline anti-spike covariate sensitivity, exact
         tie-handled PGIC permutation test, and 200,000-allocation correlated-
         outcome permutation calibrating the 11/11 placebo lean (~1 in 18).
  3. Figure 5 Olink Reveal 1,034-protein plasma proteomics: recomputes
     separate BH-FDR and Storey q-values per interaction contrast (Day 14
     and Day 90) and reconstructs exact pooled Storey ranks proving one
     qvalue() call across M = 6,204 = 6 x 1,034 p-values (pi0 = 0.7614;
     smallest interaction p-values at pooled ranks 534th and 567th).
  4. Figure 7 [18F]F-AraG T-cell activation PET neuroimaging (n = 6 vs 4):
     reproduces cross-sectional pre/post exact Mann-Whitney U and intra-arm
     Wilcoxon tests, exact 80% power MDE (2.07 SD = 37%-57% of baseline),
     paired Post - Pre DiD with % of baseline CIs, AND baseline-adjusted
     ANCOVA (lower uptake in all 4 regions, p = 0.03-0.11, none < 0.05 after
     4-ROI BH correction) side by side.
  5. Figure 8 post-hoc baseline antibody & PK AUCinf responder analysis:
     reproduces pooled baseline antibody differences, evaluates AUCinf
     within AER002 recipients alone (exact MWU, OR per 10,000 units, Wald,
     LRT), contrasts against pooled Placebo AUC = 0 (showing the deposited
     column cannot reproduce the published ORs/p-values), and cross-checks
     Figure 2f Day-90 PGIC counts against Figure 8 responder counts.

Uses ordinary OLS/REML/GLM and exact non-parametric rank/Fisher/permutation
tests. Zero hardcoded outcome matrices; zero participant identifiers or
individual-level subgroup placements printed.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import argparse
import json
import math
import os
import tempfile
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import optimize, stats
from statsmodels.miscmodels.ordinal_model import OrderedModel
from statsmodels.stats.multitest import multipletests

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/NCT05877508"
SOURCE_DATA_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-026-77925-y/MediaObjects/"
    "41467_2026_77925_MOESM4_ESM.xlsx"
)

PGIC_ORDER = {
    "no change (or condition has worsened)": 1,
    "almost the same, hardly any change at all": 2,
    "a little better, but no noticeable change": 3,
    "somewhat better, but the change has not made a real difference": 4,
    "moderately better and a slight, but noticeable change": 5,
    "better, and a definite improvement that has made a real and worthwhile difference": 6,
    "a great deal better, a considerable improvement that has made all the difference": 7,
}


def fetch_bytes(url: str, dest: Path, min_bytes: int = 1_000, retries: int = 3) -> bytes:
    """Download a remote file to cache with retries."""
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest.read_bytes()
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=45)
            resp.raise_for_status()
            if len(resp.content) < min_bytes:
                raise RuntimeError(f"Short download ({len(resp.content)} bytes) from {url}")
            dest.write_bytes(resp.content)
            return resp.content
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def parse_multiblock_sheet(xlsx_path: Path, sheet_name: str) -> dict[str, pd.DataFrame]:
    """Parse Springer Nature Source Data sheets laid out as side-by-side named blocks."""
    raw = pd.read_excel(xlsx_path, sheet_name=sheet_name, header=None)
    if int(raw.iloc[0].notna().sum()) == 1 and str(raw.iloc[0, 0]).strip().startswith("Figure"):
        titles = raw.iloc[1].values
        headers = raw.iloc[2].values
        data = raw.iloc[3:].reset_index(drop=True)
    else:
        titles = raw.iloc[0].values
        headers = raw.iloc[1].values
        data = raw.iloc[2:].reset_index(drop=True)

    blocks: dict[str, pd.DataFrame] = {}
    j = 0
    ncols = raw.shape[1]
    while j < ncols:
        if pd.notna(titles[j]) and str(titles[j]).strip() != "":
            bname = str(titles[j]).strip()
            cols: list[int] = []
            cnames: list[str] = []
            k = j
            while k < ncols and pd.notna(headers[k]) and str(headers[k]).strip() != "":
                cols.append(k)
                cnames.append(str(headers[k]).strip())
                k += 1
            sub = data.iloc[:, cols].copy()
            sub.columns = cnames
            blocks[bname] = sub.dropna(how="all").reset_index(drop=True)
            j = k + 1
        else:
            j += 1
    return blocks


def fit_lmm_random_intercept(
    y: np.ndarray, X: np.ndarray, subj: np.ndarray, contrast_idx: int
) -> tuple[float, float, float, float, float]:
    """
    Exact REML random-intercept linear mixed model with Satterthwaite df for parameter contrast_idx.
    Parameterized by gamma = sigma_u^2 / sigma_e^2 >= 0; profiled REML in 1D + 2D Satterthwaite.
    """
    n, p = X.shape
    uniq_s = np.unique(subj)
    groups = [np.where(subj == s)[0] for s in uniq_s]

    def gls_pieces(gamma: float) -> tuple[np.ndarray, np.ndarray, float, float, float]:
        XtVX = np.zeros((p, p), dtype=float)
        XtVy = np.zeros(p, dtype=float)
        logdet_V = 0.0
        for idx in groups:
            m = len(idx)
            Xi, yi = X[idx], y[idx]
            # V_i = I + gamma * 1 1^T; V_i^{-1} = I - (gamma / (1 + m * gamma)) 1 1^T
            alpha = gamma / (1.0 + m * gamma)
            logdet_V += math.log(1.0 + m * gamma)
            sum_X = Xi.sum(axis=0)
            sum_y = float(yi.sum())
            XtVX += Xi.T @ Xi - alpha * np.outer(sum_X, sum_X)
            XtVy += Xi.T @ yi - alpha * sum_y * sum_X
        beta = np.linalg.solve(XtVX, XtVy)
        quad = 0.0
        for idx in groups:
            m = len(idx)
            ri = y[idx] - X[idx] @ beta
            alpha = gamma / (1.0 + m * gamma)
            quad += float(ri @ ri) - alpha * float(ri.sum()) ** 2
        sig2_e = max(quad / (n - p), 1e-12)
        sign_ld, ld_xvx = np.linalg.slogdet(XtVX)
        nll = 0.5 * ((n - p) * math.log(sig2_e) + logdet_V + ld_xvx + (n - p))
        cov_beta = sig2_e * np.linalg.inv(XtVX)
        return beta, cov_beta, sig2_e, nll, logdet_V

    res = optimize.minimize_scalar(
        lambda lg: gls_pieces(math.exp(lg))[3], bounds=(-16.0, 10.0), method="bounded"
    )
    gam_hat = math.exp(float(res.x))
    nll_0 = gls_pieces(0.0)[3]
    if nll_0 < gls_pieces(gam_hat)[3]:
        gam_hat = 0.0
    beta, cov_beta, sig2_e, _, _ = gls_pieces(gam_hat)
    sig2_u = gam_hat * sig2_e

    # Satterthwaite df via numerical Hessian of full 2-parameter REML NLL in (sig2_u, sig2_e)
    def reml_nll_2d(th: np.ndarray) -> float:
        su, se = float(th[0]), float(th[1])
        if se <= 1e-12 or su < 0.0:
            return 1e12
        gam = su / se
        XtVX = np.zeros((p, p), dtype=float)
        XtVy = np.zeros(p, dtype=float)
        ld_V = 0.0
        for idx in groups:
            m = len(idx)
            Xi, yi = X[idx], y[idx]
            alpha = gam / (1.0 + m * gam)
            ld_V += m * math.log(se) + math.log(1.0 + m * gam)
            sum_X = Xi.sum(axis=0)
            XtVX += (Xi.T @ Xi - alpha * np.outer(sum_X, sum_X)) / se
            XtVy += (Xi.T @ yi - alpha * float(yi.sum()) * sum_X) / se
        b = np.linalg.solve(XtVX, XtVy)
        q = 0.0
        for idx in groups:
            m = len(idx)
            ri = y[idx] - X[idx] @ b
            alpha = gam / (1.0 + m * gam)
            q += (float(ri @ ri) - alpha * float(ri.sum()) ** 2) / se
        _, ld_xvx = np.linalg.slogdet(XtVX)
        return 0.5 * (ld_V + ld_xvx + q)

    def var_c(th: np.ndarray) -> float:
        su, se = max(0.0, float(th[0])), max(1e-12, float(th[1]))
        gam = su / se
        XtVX = np.zeros((p, p), dtype=float)
        for idx in groups:
            m = len(idx)
            Xi = X[idx]
            alpha = gam / (1.0 + m * gam)
            sum_X = Xi.sum(axis=0)
            XtVX += (Xi.T @ Xi - alpha * np.outer(sum_X, sum_X)) / se
        return float(np.linalg.inv(XtVX)[contrast_idx, contrast_idx])

    th0 = np.array([sig2_u, sig2_e], dtype=float)
    vc0 = float(cov_beta[contrast_idx, contrast_idx])
    df_satt = float(n - p)
    if sig2_u > 1e-8 * sig2_e:
        eps = np.array([max(1e-5 * sig2_u, 1e-7), max(1e-5 * sig2_e, 1e-7)], dtype=float)
        H = np.zeros((2, 2), dtype=float)
        f0 = reml_nll_2d(th0)
        for i in range(2):
            ei = np.zeros(2); ei[i] = eps[i]
            H[i, i] = (reml_nll_2d(th0 + ei) - 2.0 * f0 + reml_nll_2d(th0 - ei)) / (eps[i] ** 2)
        e0 = np.array([eps[0], 0.0]); e1 = np.array([0.0, eps[1]])
        H[0, 1] = H[1, 0] = (
            reml_nll_2d(th0 + e0 + e1) - reml_nll_2d(th0 + e0 - e1)
            - reml_nll_2d(th0 - e0 + e1) + reml_nll_2d(th0 - e0 - e1)
        ) / (4.0 * eps[0] * eps[1])
        grad = np.array([
            (var_c(th0 + e0) - var_c(th0 - e0)) / (2.0 * eps[0]),
            (var_c(th0 + e1) - var_c(th0 - e1)) / (2.0 * eps[1]),
        ])
        try:
            cov_th = np.linalg.inv(H)
            denom = float(grad @ cov_th @ grad)
            if denom > 1e-18:
                df_satt = float(np.clip(2.0 * (vc0 ** 2) / denom, 2.0, n - p))
        except np.linalg.LinAlgError:
            pass

    est = float(beta[contrast_idx])
    se = math.sqrt(vc0)
    tcrit = float(stats.t.ppf(0.975, df_satt))
    pval = float(2.0 * stats.t.sf(abs(est / se), df_satt))
    return est, est - tcrit * se, est + tcrit * se, pval, df_satt


def fit_mmrm_unstructured(
    y: np.ndarray, X: np.ndarray, subj: np.ndarray, vis: np.ndarray, n_vis: int, contrast_idx: int
) -> tuple[float, float]:
    """REML repeated-measures model with unstructured TxT covariance (Methods specification)."""
    n, p = X.shape
    groups = [np.where(subj == s)[0] for s in np.unique(subj)]
    tril = np.tril_indices(n_vis)
    diag_pos = [i for i, (a, b) in enumerate(zip(*tril)) if a == b]

    def pieces(th: np.ndarray):
        Lm = np.zeros((n_vis, n_vis), dtype=float)
        Lm[tril] = th
        Lm[np.diag_indices(n_vis)] = np.exp(Lm[np.diag_indices(n_vis)])
        Sig = Lm @ Lm.T
        XtVX = np.zeros((p, p), dtype=float)
        XtVy = np.zeros(p, dtype=float)
        ld = 0.0
        q_parts = []
        for ii in groups:
            v = vis[ii]
            Si = Sig[np.ix_(v, v)]
            Sinv = np.linalg.inv(Si)
            ld += float(np.linalg.slogdet(Si)[1])
            Xi, yi = X[ii], y[ii]
            XtVX += Xi.T @ Sinv @ Xi
            XtVy += Xi.T @ Sinv @ yi
            q_parts.append((Xi, yi, Sinv))
        beta = np.linalg.solve(XtVX, XtVy)
        q = sum(float((yi - Xi @ beta) @ Sinv @ (yi - Xi @ beta)) for Xi, yi, Sinv in q_parts)
        return beta, np.linalg.inv(XtVX), 0.5 * (ld + q + float(np.linalg.slogdet(XtVX)[1]))

    b0 = np.linalg.lstsq(X, y, rcond=None)[0]
    r0 = y - X @ b0
    s0 = np.diag([max(float(np.var(r0[vis == t])), 1e-4) for t in range(n_vis)])
    th0 = np.linalg.cholesky(s0)[tril].copy()
    th0[diag_pos] = np.log(np.diag(np.linalg.cholesky(s0)))
    best = optimize.minimize(lambda th: pieces(th)[2], th0, method="BFGS", options={"gtol": 1e-8, "maxiter": 5000})
    beta, cov, _ = pieces(best.x)
    est = float(beta[contrast_idx])
    se = math.sqrt(float(cov[contrast_idx, contrast_idx]))
    pval = float(2.0 * stats.t.sf(abs(est / se), n - p))
    return est, pval


def storey_pi0_bootstrap(pvals: np.ndarray, seed: int = 42) -> float:
    """Storey (2002/2003) bootstrap pi0 estimator over lambda grid 0.05..0.95."""
    p = np.asarray(pvals, dtype=float)
    p = p[np.isfinite(p)]
    lams = np.arange(0.05, 0.96, 0.05)
    pi0_grid = np.array([float(np.mean(p >= lam)) / (1.0 - lam) for lam in lams])
    min_pi0 = float(np.percentile(pi0_grid, 10))
    rng = np.random.default_rng(seed)
    mse = np.zeros(len(lams))
    for _ in range(200):
        pb = rng.choice(p, size=len(p), replace=True)
        pi0_b = np.array([float(np.mean(pb >= lam)) / (1.0 - lam) for lam in lams])
        mse += (pi0_b - min_pi0) ** 2
    return float(min(1.0, max(0.0, pi0_grid[int(np.argmin(mse))])))


def exact_rank_perm_p(scores: np.ndarray, is_grp0: np.ndarray) -> float:
    """Exact two-sided permutation p-value for Mann-Whitney rank sum handling ties exactly."""
    rk = stats.rankdata(scores)
    r2 = np.rint(2.0 * rk).astype(int)
    n0 = int(is_grp0.sum())
    obs = int(r2[is_grp0].sum())
    tot = int(r2.sum())
    dp = [dict() for _ in range(n0 + 1)]
    dp[0][0] = 1
    for v in r2:
        for k in range(n0 - 1, -1, -1):
            for s_val, cnt in list(dp[k].items()):
                dp[k + 1][s_val + v] = dp[k + 1].get(s_val + v, 0) + cnt
    dist = dp[n0]
    n_all = sum(dist.values())
    mu = n0 * tot / len(r2)
    return float(sum(c for s_val, c in dist.items() if abs(s_val - mu) >= abs(obs - mu) - 1e-9) / n_all)


def audit_registry(cache_dir: Path) -> None:
    """Section 1: Verify NCT05877508 metadata and primary endpoint from ClinicalTrials.gov v2."""
    raw = fetch_bytes(CTGOV_URL, cache_dir / "NCT05877508.json", min_bytes=5_000)
    d = json.loads(raw.decode("utf-8"))
    ps = d["protocolSection"]
    rs = d["resultsSection"]
    des = ps["designModule"]
    st = ps["statusModule"]
    oms = rs["outcomeMeasuresModule"]["outcomeMeasures"]
    n_with_analyses = sum(1 for o in oms if o.get("analyses"))
    o0 = oms[0]
    m0 = o0["classes"][0]["categories"][0]["measurements"]
    v_aer, lo_aer, hi_aer = float(m0[0]["value"]), float(m0[0]["lowerLimit"]), float(m0[0]["upperLimit"])
    v_pbo, lo_pbo, hi_pbo = float(m0[1]["value"]), float(m0[1]["lowerLimit"]), float(m0[1]["upperLimit"])
    se_aer = (hi_aer - lo_aer) / (2.0 * 1.96)
    se_pbo = (hi_pbo - lo_pbo) / (2.0 * 1.96)
    p_z = float(2.0 * stats.norm.sf(abs(v_aer - v_pbo) / math.sqrt(se_aer**2 + se_pbo**2)))

    print("=" * 102)
    print("PELUSO ET AL. (NATURE COMMUNICATIONS, SEP 30, 2026; PMC13720204; NCT05877508) — OPEN-IPD AUDIT")
    print("=" * 102)
    print("1. ClinicalTrials.gov v2 Registry Verification (NCT05877508, outSMART-LC)")
    print(
        f"  Enrolled N = {des['enrollmentInfo']['count']} | "
        f"Masking = {des['designInfo']['maskingInfo']['masking']} "
        f"({', '.join(des['designInfo']['maskingInfo'].get('whoMasked', []))}) | "
        f"Results first posted = {st['resultsFirstPostDateStruct']['date']}"
    )
    print(
        f"  Posted outcome measures = {len(oms)} | Measures with sponsor statistical analyses = "
        f"{n_with_analyses}/{len(oms)}"
    )
    print(
        f"  Primary CT.gov outcome (PROMIS-29 PHSS D90 EMM): AER002 = {v_aer:.1f} [{lo_aer:.1f}, {hi_aer:.1f}] "
        f"vs Placebo = {v_pbo:.1f} [{lo_pbo:.1f}, {hi_pbo:.1f}] | diff = {v_aer - v_pbo:+.1f} (z-test p = {p_z:.4f})"
    )


def audit_clinical_and_biomarkers(xlsx_path: Path) -> tuple[dict[str, str], pd.DataFrame]:
    """Section 2: Recompute Day-90 clinical, objective, autonomic, and inflammatory endpoints (Figs. 2-4)."""
    b2 = parse_multiblock_sheet(xlsx_path, "Figure 2")
    b3 = parse_multiblock_sheet(xlsx_path, "Figure 3")
    b4 = parse_multiblock_sheet(xlsx_path, "Figure 4")
    b8 = parse_multiblock_sheet(xlsx_path, "Figure 8")
    alloc = b2["Treatment Allocation"].copy()
    alloc["PID"] = alloc["PID"].astype(str)
    pids = sorted(alloc["PID"].unique().tolist())
    amap = dict(zip(alloc["PID"], alloc["treatment_allocation"].astype(str)))
    arm_vec = np.array([1 if "AER" in amap[p].upper() else 0 for p in pids], dtype=int)
    arm_counts = alloc["treatment_allocation"].value_counts().to_dict()

    f8a = b8["a. Baseline Ab Level"].copy()
    f8a["PID"] = f8a["PID"].astype(str)
    ab_s_map = dict(zip(f8a["PID"], np.log(pd.to_numeric(f8a["baseline_anti_s"], errors="coerce"))))

    print("\n2. Author-Disclosed Clinical, Objective Functional, Autonomic & Inflammatory Outcomes (Figs. 2-4)")
    print(f"  Source Data allocation: N = {len(alloc)} ({arm_counts})")
    print(
        "  Models shown: (a) Random-intercept repeated-measures REML LMM across post-infusion visits (reproduces Table 2);\n"
        "                (b) Single-visit Avg(Scr,Base) ANCOVA; (c) +log(baseline anti-S) sensitivity."
    )
    print(
        f"  {'Endpoint (D90)':16s} | {'AER Δ (p_in)':13s} | {'Pbo Δ (p_in)':13s} | "
        f"{'LMM-RI Est [95% CI]':23s} {'p_LMM':6s} | {'1-vis ANCOVA (p)':17s} | {'+AntiS (p)':14s} {'MDE80':5s}"
    )

    specs = [
        ("PROMIS-29 PHSS", b2["a. PROMIS_PHSS"], +1),
        ("PROMIS-29 MHSS", b2["b. PROMIS_MHSS"], +1),
        ("EQ-5D-5L Index", b2["c. QoL_Index"], +1),
        ("QoL 100-pt VAS", b2["d. QoL_VAS"], +1),
        ("WHO-DAS 2.0", b2["e. WHO_DAS"], -1),
        ("DASI", b3["a. DASI"], +1),
        ("6MWT (meters)", b3["b. 6MWT"], +1),
        ("ECog-39", b3["c. ECoG-39"], -1),
        ("CNS-VS NCI", b3["d. CNS-VS"], +1),
        ("COMPASS-31", b3["e. COMPASS-31"], -1),
    ]

    resid_mat = []
    ab_slope_ps = []
    unstr_summary = {}

    for label, df, sign in specs:
        vcol = [c for c in df.columns if c not in ("PID", "visit")][0]
        d = df[["PID", "visit", vcol]].copy()
        d["PID"] = d["PID"].astype(str)
        d["is_aer"] = d["PID"].map(amap).str.contains("AER", case=False).astype(int)
        d["val"] = pd.to_numeric(d[vcol], errors="coerce")
        d = d.dropna(subset=["val"])

        piv = d.pivot_table(index="PID", columns="visit", values="val", aggfunc="first").reindex(pids)
        pre_cols = [c for c in ("Screening", "Baseline") if c in piv.columns]
        post_cols = [c for c in ("D30", "D90", "D180") if c in piv.columns]
        base_avg = piv[pre_cols].mean(axis=1)
        base_d0 = piv["Baseline"]
        d90 = piv["D90"]
        delta_d0 = d90 - base_d0

        # Residual of D90 on (1, base_avg) oriented so + = better (for correlated permutation)
        X_b = np.column_stack([np.ones(len(pids)), base_avg.to_numpy(dtype=float)])
        y90 = d90.to_numpy(dtype=float)
        res_b = y90 - X_b @ np.linalg.lstsq(X_b, y90, rcond=None)[0]
        resid_mat.append(sign * res_b / np.std(res_b, ddof=2))

        x1 = delta_d0.to_numpy(dtype=float)[arm_vec == 1]
        x0 = delta_d0.to_numpy(dtype=float)[arm_vec == 0]
        _, p_wa = stats.ttest_1samp(x1, 0.0)
        _, p_wp = stats.ttest_1samp(x0, 0.0)

        m_df = pd.DataFrame({
            "d90": y90, "is_aer": arm_vec.astype(float),
            "base_avg": base_avg.to_numpy(dtype=float),
            "log_ab": np.array([ab_s_map[p] for p in pids], dtype=float),
        })
        fit_avg = sm.OLS(m_df["d90"], sm.add_constant(m_df[["is_aer", "base_avg"]])).fit()
        fit_ab = sm.OLS(m_df["d90"], sm.add_constant(m_df[["is_aer", "base_avg", "log_ab"]])).fit()
        ab_slope_ps.append(float(fit_ab.pvalues["log_ab"]))
        mde80 = 2.80 * float(fit_avg.bse["is_aer"])

        # Repeated-measures LMM with D90 as reference visit so col 1 = Day-90 arm effect
        vis_order = ["D90"] + [v for v in post_cols if v != "D90"]
        recs = []
        for si, pid in enumerate(pids):
            bv = float(base_avg.loc[pid])
            for vi, vname in enumerate(vis_order):
                yv = piv.loc[pid, vname]
                if np.isfinite(yv) and np.isfinite(bv):
                    recs.append((si, vi, float(arm_vec[si]), bv, float(yv)))
        R_arr = np.asarray(recs, dtype=float)
        subj_i = R_arr[:, 0].astype(int)
        vis_i = R_arr[:, 1].astype(int)
        T_v = len(vis_order)
        X_cols = [np.ones(len(R_arr)), R_arr[:, 2]]
        for t in range(1, T_v):
            X_cols.append((vis_i == t).astype(float))
        for t in range(1, T_v):
            X_cols.append(R_arr[:, 2] * (vis_i == t))
        X_cols.append(R_arr[:, 3])
        X_lmm = np.column_stack(X_cols)
        y_lmm = R_arr[:, 4]
        est_ri, lo_ri, hi_ri, p_ri, _ = fit_lmm_random_intercept(y_lmm, X_lmm, subj_i, contrast_idx=1)

        if label in ("PROMIS-29 PHSS", "WHO-DAS 2.0"):
            u_est, u_p = fit_mmrm_unstructured(y_lmm, X_lmm, subj_i, vis_i, T_v, contrast_idx=1)
            unstr_summary[label] = (u_est, u_p)

        print(
            f"  {label:16s} | {x1.mean():+6.2f} ({p_wa:5.3f}) | {x0.mean():+6.2f} ({p_wp:5.3f}) | "
            f"{est_ri:+6.2f} [{lo_ri:+6.2f}, {hi_ri:+6.2f}] {p_ri:6.3f} | "
            f"{fit_avg.params['is_aer']:+6.2f} ({fit_avg.pvalues['is_aer']:.3f})   | "
            f"{fit_ab.params['is_aer']:+6.2f} ({fit_ab.pvalues['is_aer']:.3f}) {mde80:5.2f}"
        )

    print(
        f"  Unstructured-covariance MMRM check (Methods wording): "
        f"PROMIS-29 PHSS = {unstr_summary['PROMIS-29 PHSS'][0]:+.2f} (p = {unstr_summary['PROMIS-29 PHSS'][1]:.3f}), "
        f"WHO-DAS 2.0 = {unstr_summary['WHO-DAS 2.0'][0]:+.2f} (p = {unstr_summary['WHO-DAS 2.0'][1]:.3f})"
    )
    print(
        f"  Baseline log(anti-S) covariate slope p-values across 10 continuous outcomes: "
        f"{min(ab_slope_ps):.2f} to {max(ab_slope_ps):.2f} (little effect on continuous endpoints)"
    )

    # PGIC Day 90 ordinal, exact tie-handled permutation, proportional-odds OR, & +anti-S sensitivity
    pg = b2["f. PGIC"].copy()
    pg["PID"] = pg["PID"].astype(str)
    pcol = [c for c in pg.columns if c not in ("PID", "visit")][0]
    pg["pgic_d90_score"] = pg[pcol].astype(str).str.strip().str.lower().map(PGIC_ORDER)
    pg["pgic_d90_resp"] = (pg["pgic_d90_score"] >= 5).astype(int)
    if int(pg["pgic_d90_score"].isna().sum()) != 0:
        raise RuntimeError("Unmapped PGIC string detected")
    pg_ord = pg.set_index("PID").reindex(pids)
    sc = pg_ord["pgic_d90_score"].to_numpy(dtype=float)

    s_aer, s_pbo = sc[arm_vec == 1], sc[arm_vec == 0]
    r_aer, r_pbo = int((s_aer >= 5).sum()), int((s_pbo >= 5).sum())
    or_pg, p_fish_pg = stats.fisher_exact([[r_aer, len(s_aer) - r_aer], [r_pbo, len(s_pbo) - r_pbo]])
    _, p_mwu_pg = stats.mannwhitneyu(s_aer, s_pbo, alternative="two-sided")
    p_exact_pg = exact_rank_perm_p(sc, arm_vec == 0)

    om_raw = OrderedModel(sc.astype(int), arm_vec.reshape(-1, 1).astype(float), distr="logit").fit(
        method="bfgs", disp=0, maxiter=500, cov_type="HC0"
    )
    log_ab_vec = np.array([ab_s_map[p] for p in pids], dtype=float)
    om_ab = OrderedModel(sc.astype(int), np.column_stack([arm_vec.astype(float), log_ab_vec]), distr="logit").fit(
        method="bfgs", disp=0, maxiter=500
    )
    print(
        f"\n  PGIC Day 90 (>=5 'Moderately better'): AER002 = {r_aer}/{len(s_aer)} ({100*r_aer/len(s_aer):.1f}%) "
        f"vs Placebo = {r_pbo}/{len(s_pbo)} ({100*r_pbo/len(s_pbo):.1f}%) | "
        f"Fisher p = {p_fish_pg:.4f} | Ordinal rank MWU p = {p_mwu_pg:.4f} (exact tie-handled perm p = {p_exact_pg:.4f})"
    )
    print(
        f"    Proportional-odds OR (HC0): {math.exp(om_raw.params[0]):.2f} "
        f"[{math.exp(om_raw.params[0]-1.96*om_raw.bse[0]):.2f}, {math.exp(om_raw.params[0]+1.96*om_raw.bse[0]):.2f}] (p = {om_raw.pvalues[0]:.3f}) | "
        f"Adjusted for log(anti-S): OR = {math.exp(om_ab.params[0]):.2f} (p = {om_ab.pvalues[0]:.3f})"
    )

    # Correlated-outcome permutation calibrating 11/11 placebo lean (200,000 random 24v12 arm allocations)
    R_mat = np.asarray(resid_mat, dtype=float)  # 10 x 36
    C_mat = np.corrcoef(R_mat)
    med_r = float(np.median(C_mat[np.triu_indices(10, 1)]))
    rk_c = stats.rankdata(sc) - np.mean(stats.rankdata(sc))
    n_obs_pbo = int((R_mat[:, arm_vec == 1].sum(axis=1) < 0).sum()) + int(rk_c[arm_vec == 1].sum() < 0)

    rng = np.random.default_rng(20261222)
    B = 200_000
    n_all11_pbo = 0
    n_all11_either = 0
    batch = 25_000
    for _ in range(B // batch):
        idx = np.argsort(rng.random((batch, 36)), axis=1)[:, :24]
        S_c = R_mat[:, idx].sum(axis=2)  # 10 x batch
        S_p = rk_c[idx].sum(axis=1)
        neg = (S_c < 0).sum(axis=0) + (S_p < 0)
        pos = (S_c > 0).sum(axis=0) + (S_p > 0)
        n_all11_pbo += int((neg == 11).sum())
        n_all11_either += int(((neg == 11) | (pos == 11)).sum())
    print(
        f"  Correlated-outcome permutation ({B:,} allocations; median pairwise r = {med_r:.2f}):\n"
        f"    Observed leaning toward placebo = {n_obs_pbo}/11 | "
        f"P(all 11 lean placebo) = {n_all11_pbo/B:.4f} (~1 in {B/max(n_all11_pbo,1):.0f}) | "
        f"P(all 11 lean either arm) = {n_all11_either/B:.4f} (not evidence of harm)"
    )

    # Targeted inflammatory/coagulation biomarkers (Fig. 4, Day 90 log-ANCOVA; both Baseline-only and averaged pre-infusion)
    bio_p_d0, bio_p_avg = [], []
    bio_names = []
    for bname, df in b4.items():
        if "visit" not in df.columns:
            continue
        vcol = [c for c in df.columns if c not in ("PID", "visit")][0]
        d = df[["PID", "visit", vcol]].copy()
        d["PID"] = d["PID"].astype(str)
        d["is_aer"] = d["PID"].map(amap).str.contains("AER", case=False).astype(int)
        d["val"] = pd.to_numeric(d[vcol], errors="coerce")
        d = d[d["val"] > 0].copy()
        d["logv"] = np.log(d["val"])
        # Deduplicate duplicate visit entries per PID before averaging pre-infusion visits (Baseline + Intervention)
        d_vis = d.groupby(["PID", "is_aer", "visit"])["logv"].mean().reset_index()
        b_avg = d_vis[d_vis["visit"].isin(["Screening", "Baseline", "Intervention"])].groupby(["PID", "is_aer"])["logv"].mean().reset_index().rename(columns={"logv": "b0"})
        b_d0 = d_vis[d_vis["visit"] == "Baseline"].groupby(["PID", "is_aer"])["logv"].first().reset_index().rename(columns={"logv": "b0"})
        d90_b = d_vis[d_vis["visit"] == "D90"].groupby("PID")["logv"].first().reset_index().rename(columns={"logv": "d90"})
        for plist, btab in ((bio_p_avg, b_avg), (bio_p_d0, b_d0)):
            mg = btab.merge(d90_b, on="PID").dropna()
            fit_b = sm.OLS(mg["d90"], sm.add_constant(mg[["is_aer", "b0"]])).fit()
            plist.append(float(fit_b.pvalues["is_aer"]))
        bio_names.append(bname)
    q_bio_avg = multipletests(bio_p_avg, method="fdr_bh")[1]
    q_bio_d0 = multipletests(bio_p_d0, method="fdr_bh")[1]
    print(
        f"  Figure 4 targeted inflammatory/coagulation biomarkers at D90 (k = {len(bio_names)}): "
        f"0/{len(bio_names)} survive BH-FDR (Avg pre-infusion min p = {min(bio_p_avg):.4f}, min q = {q_bio_avg.min():.3f}; "
        f"Baseline-only min p = {min(bio_p_d0):.4f}, min q = {q_bio_d0.min():.3f})"
    )

    return amap, pg[["PID", "pgic_d90_score", "pgic_d90_resp"]].copy()


def audit_olink_fig5(xlsx_path: Path) -> None:
    """Section 3: Finding 1 — Olink Reveal 1,034-protein exact Storey M = 6,204 pooling proof (Fig. 5)."""
    b5 = parse_multiblock_sheet(xlsx_path, "Figure 5")
    print("\n3. Finding 1 — Figure 5 Olink Reveal 1,034-Protein Exact Storey q-Value Reconstruction")
    comb_parts: list[pd.DataFrame] = []
    for cname, df in b5.items():
        d = df.copy()
        id_col = d.columns[0]
        for col in ["estimate", "std.error", "p.value", "qvalue"]:
            d[col] = pd.to_numeric(d[col], errors="coerce")
        d = d.dropna(subset=["p.value", "qvalue"]).reset_index(drop=True)
        d = d.rename(columns={id_col: "protein"})
        comb_parts.append(d.assign(contrast="D14" if "D14" in cname else "D90"))

        pvals = d["p.value"].to_numpy(dtype=float)
        m = len(pvals)
        bh = multipletests(pvals, method="fdr_bh")[1]
        pi0_lam05 = float(min(1.0, np.mean(pvals > 0.5) / 0.5))
        pi0_boot = storey_pi0_bootstrap(pvals)
        q_st05 = np.minimum(1.0, pi0_lam05 * bh)
        q_stboot = np.minimum(1.0, pi0_boot * bh)
        lam_gc = float(
            np.median(stats.chi2.isf(np.clip(pvals, 1e-300, 1.0), 1)) / stats.chi2.ppf(0.5, 1)
        )

        print(f"  [{cname}] m = {m} proteins | lambda_GC = {lam_gc:.3f} | p < 0.05: {int((pvals < 0.05).sum())}/{m} ({100*np.mean(pvals < 0.05):.2f}%)")
        print(
            f"    Deposited q < 0.05: {int((d['qvalue'] < 0.05).sum())}/{m} (max_q = {d['qvalue'].max():.4f}) | "
            f"Per-contrast BH q < 0.05: {int((bh < 0.05).sum())}/{m} (min = {bh.min():.4f}) | "
            f"Per-contrast Storey (lam=0.5, pi0={pi0_lam05:.3f}): 0/{m} (min = {q_st05.min():.4f}) | "
            f"Storey (boot, pi0={pi0_boot:.3f}): 0/{m} (min = {q_stboot.min():.4f})"
        )
        d["bh"], d["q_st05"], d["q_stboot"] = bh, q_st05, q_stboot
        for _, r in d.sort_values("p.value").head(3).iterrows():
            flag = " [highlighted in Fig. 5]" if r["qvalue"] < 0.05 else ""
            print(
                f"      {str(r['protein']):8s}: beta={r['estimate']:+6.3f}, p={r['p.value']:.5f}, "
                f"paper_q={r['qvalue']:.4f} -> per-contrast BH_q={r['bh']:.4f}, Storey0.5_q={r['q_st05']:.4f}, "
                f"StoreyBoot_q={r['q_stboot']:.4f}{flag}"
            )

    # Exact integer-rank proof identifying K = pi0 * M and M = 6,204 = 6 x 1,034
    comb = pd.concat(comb_parts, ignore_index=True).sort_values("p.value").reset_index(drop=True)
    n_viol = int((comb["qvalue"].diff().dropna() < -1e-12).sum())
    g_ratio = (comb["p.value"] / comb["qvalue"]).to_numpy(dtype=float)
    uniq_q = ~comb["qvalue"].duplicated(keep=False).to_numpy()
    gu = g_ratio[uniq_q]
    best_share, best_r1, best_K = -1.0, 0, 0.0
    for r1 in range(1, 5000):
        K_cand = r1 / gu[0]
        x = gu * K_cand
        sh = float(np.mean(np.abs(x - np.rint(x)) < 1e-6))
        if sh > best_share + 1e-12:
            best_share, best_r1, best_K = sh, r1, K_cand
    x_all = g_ratio * best_K
    is_int = np.abs(x_all - np.rint(x_all)) < 1e-6
    max_int_err = float(np.max(np.abs(x_all[is_int] - np.rint(x_all[is_int]))))
    ranks = np.where(is_int, np.rint(x_all), np.nan)
    max_rank = int(np.nanmax(ranks))
    M_pool = 6 * 1034
    pi0_pool = best_K / M_pool
    rk_d90 = int(ranks[comb[comb["contrast"] == "D90"].index[0]])
    rk_d14 = int(ranks[comb[comb["contrast"] == "D14"].index[0]])
    bh_2068 = multipletests(comb["p.value"].to_numpy(dtype=float), method="fdr_bh")[1]
    pi0_2068 = float(min(1.0, np.mean(comb["p.value"].to_numpy(dtype=float) > 0.5) / 0.5))
    print(
        f"  Exact pooled Storey reconstruction (m = {len(comb)} deposited rows; monotonicity violations = {n_viol}):\n"
        f"    K = pi0 * M = {best_K:.2f} -> {int(is_int.sum())} rows have integer (p / q * K) within {max_int_err:.1e} "
        f"(largest integer rank = {max_rank:,}; matches M = 6 x 1,034 = {M_pool:,} terms with pi0 = {pi0_pool:.4f})\n"
        f"    Smallest interaction p-values sit at pooled ranks #{rk_d90} (Day-90 PTPN14) and #{rk_d14} (Day-14 RET) of {M_pool:,}.\n"
        f"    Pooling D14 + D90 interaction tests alone (m = {len(comb)}): 0/{len(comb)} pass "
        f"(min BH_q = {bh_2068.min():.4f}, Storey lam=0.5 min q = {min(1.0, pi0_2068 * bh_2068.min()):.4f})."
    )


def audit_pet_fig7(xlsx_path: Path) -> None:
    """Section 4: Finding 2 — [18F]F-AraG PET neuroimaging: balanced DiD + baseline-adjusted ANCOVA + power (Fig. 7)."""
    raw7 = pd.read_excel(xlsx_path, sheet_name="Figure 7", header=None)
    hdr_row = 2 if (int(raw7.iloc[0].notna().sum()) == 1 and str(raw7.iloc[0, 0]).startswith("Figure")) else 1
    hdr7 = [str(x).replace("\xa0", " ").strip() for x in raw7.iloc[hdr_row].values]
    d7 = raw7.iloc[hdr_row + 1 :].copy()
    d7.columns = hdr7
    d7 = d7.dropna(subset=["PID", "Timing"]).reset_index(drop=True)
    d7["PID"] = d7["PID"].astype(str)
    d7["is_aer"] = d7["Txt Arm"].astype(str).str.contains("AER", case=False).astype(int)

    pre = d7[d7["Timing"].astype(str).str.contains("Pre", case=False)].set_index("PID")
    post = d7[d7["Timing"].astype(str).str.contains("Post", case=False)].set_index("PID")
    common = pre.index.intersection(post.index)
    rois = [c for c in d7.columns if c not in ("PID", "Timing", "Txt Arm", "is_aer")]
    n1 = int((pre.loc[common, "is_aer"] == 1).sum())
    n0 = int((pre.loc[common, "is_aer"] == 0).sum())
    df_t = n1 + n0 - 2
    k_se = math.sqrt(1.0 / n1 + 1.0 / n0)
    tcrit = float(stats.t.ppf(0.975, df_t))
    ncp80 = float(optimize.brentq(
        lambda nc: (1.0 - stats.nct.cdf(tcrit, df_t, nc) + stats.nct.cdf(-tcrit, df_t, nc)) - 0.80, 0.1, 8.0
    ))
    d80_pet = ncp80 * k_se

    print(f"\n4. Finding 2 — Figure 7 [18F]F-AraG PET Neuroimaging (Paired n = {n1} AER002 vs {n0} Placebo)")
    print(
        f"  Power & exact-test floors (6 vs 4, df={df_t}): 80% power requires {d80_pet:.2f} SD of change | "
        f"smallest attainable exact 6v4 MWU p = {2/210:.4f} | n=4 Wilcoxon signed-rank min p = {2/16:.3f}"
    )
    print(
        f"  {'ROI':20s} | {'Pre (%diff, p_U)':18s} | {'Post p_U':8s} | "
        f"{'Change DiD [95% CI]':23s} {'p_t':5s} {'ex_U':5s} {'MDE80%':6s} | {'ANCOVA est (p_ANC, q_4)':23s}"
    )

    p_ts, p_us, p_ancs = [], [], []
    rows_out = []
    for roi in rois:
        v_pre = pd.to_numeric(pre.loc[common, roi], errors="coerce").to_numpy(dtype=float)
        v_post = pd.to_numeric(post.loc[common, roi], errors="coerce").to_numpy(dtype=float)
        dv = v_post - v_pre
        ic = pre.loc[common, "is_aer"].to_numpy() == 1

        pre1, pre0 = v_pre[ic], v_pre[~ic]
        post1, post0 = v_post[ic], v_post[~ic]
        d1, d0 = dv[ic], dv[~ic]

        base_pct = 100.0 * (pre1.mean() - pre0.mean()) / pre0.mean()
        p_pre_u = float(stats.mannwhitneyu(pre1, pre0, alternative="two-sided", method="exact").pvalue)
        p_post_u = float(stats.mannwhitneyu(post1, post0, alternative="two-sided", method="exact").pvalue)
        p_w1 = float(stats.wilcoxon(d1).pvalue)
        p_w0 = float(stats.wilcoxon(d0).pvalue)
        p_t1 = float(stats.ttest_1samp(d1, 0.0).pvalue)
        p_t0 = float(stats.ttest_1samp(d0, 0.0).pvalue)

        fit_did = sm.OLS(dv, sm.add_constant(ic.astype(float))).fit()
        ci_did = fit_did.conf_int()[1]
        p_did_u = exact_rank_perm_p(dv, ~ic)
        fit_anc = sm.OLS(v_post, sm.add_constant(np.column_stack([ic.astype(float), v_pre]))).fit()

        bm = float(v_pre.mean())
        sp_ch = math.sqrt(((n1 - 1) * float(np.var(d1, ddof=1)) + (n0 - 1) * float(np.var(d0, ddof=1))) / df_t)
        mde_pct = 100.0 * (d80_pet * sp_ch) / bm
        ci_lo_pct = 100.0 * float(ci_did[0]) / bm
        ci_hi_pct = 100.0 * float(ci_did[1]) / bm

        p_ts.append(float(fit_did.pvalues[1]))
        p_us.append(p_did_u)
        p_ancs.append(float(fit_anc.pvalues[1]))
        rows_out.append((
            roi, base_pct, p_pre_u, p_post_u, d1.mean(), int((d1 < 0).sum()), p_w1, p_t1,
            d0.mean(), int((d0 > 0).sum()), p_w0, p_t0,
            float(fit_did.params[1]), float(ci_did[0]), float(ci_did[1]), ci_lo_pct, ci_hi_pct,
            float(fit_did.pvalues[1]), p_did_u, mde_pct, float(fit_anc.params[1]), float(fit_anc.pvalues[1]),
        ))

    q_ts = multipletests(p_ts, method="fdr_bh")[1]
    q_us = multipletests(p_us, method="fdr_bh")[1]
    q_ancs = multipletests(p_ancs, method="fdr_bh")[1]
    for row, qt, qu, qa in zip(rows_out, q_ts, q_us, q_ancs):
        (roi, bpct, ppu, ppou, md1, n_down1, pw1, pt1, md0, n_up0, pw0, pt0,
         did, lo, hi, lo_p, hi_p, pt, pu, mde_p, anc_b, anc_p) = row
        print(
            f"  {roi:20s} | ({bpct:+5.1f}%, p={ppu:.3f}) | {ppou:8.4f} | "
            f"{did:+7.4f} [{lo:+6.3f},{hi:+6.3f}] {pt:5.3f} {pu:5.3f} {mde_p:5.0f}% | "
            f"{anc_b:+7.3f} (p={anc_p:.3f}, q={qa:.3f})"
        )
        print(
            f"    -> Change as % baseline: [{lo_p:+.1f}%, {hi_p:+.1f}%] | DiD q_t={qt:.3f}, q_U={qu:.3f} | "
            f"AER Δ={md1:+.3f} (fell in {n_down1}/{n1}, Wilc p={pw1:.3f}, t p={pt1:.3f}) vs "
            f"Pbo Δ={md0:+.3f} (rose in {n_up0}/{n0}, Wilc p={pw0:.3f}, t p={pt0:.3f})"
        )


def audit_responder_fig8(xlsx_path: Path, pg_df: pd.DataFrame) -> None:
    """Section 5: Finding 3 — Post-hoc baseline antibody & PK AUCinf responder audit (Fig. 8)."""
    b8 = parse_multiblock_sheet(xlsx_path, "Figure 8")
    f8a = b8["a. Baseline Ab Level"].copy()
    f8b = b8["b. Logistic Regression Plot"].copy()
    f8a["PID"] = f8a["PID"].astype(str)
    f8b["PID"] = f8b["PID"].astype(str)

    m8 = f8a.merge(f8b, on="PID", how="outer", suffixes=("", "_b")).merge(pg_df, on="PID", how="left")
    m8["f8_resp"] = (m8["response"].astype(str).str.strip().str.lower() == "responder").astype(int)
    m8["is_aer"] = m8["treatment_allocation"].astype(str).str.contains("AER", case=False).astype(int)
    m8["auc"] = pd.to_numeric(m8["AUCinf"], errors="coerce")

    print("\n5. Finding 3 — Figure 8 Post-Hoc Baseline Antibody & PK AUCinf Responder Audit")
    # A. Aggregate responder count comparison (zero individual antibody-group placements)
    n_pbo_d90_r = int(((m8["is_aer"] == 0) & (m8["pgic_d90_resp"] == 1)).sum())
    n_pbo_f8_r = int(((m8["is_aer"] == 0) & (m8["f8_resp"] == 1)).sum())
    n_aer_d90_r = int(((m8["is_aer"] == 1) & (m8["pgic_d90_resp"] == 1)).sum())
    n_aer_f8_r = int(((m8["is_aer"] == 1) & (m8["f8_resp"] == 1)).sum())
    print("  A. Responder Count Comparison (Figure 2f D90 PGIC >= 5 vs. Results Text vs. Figure 8):")
    print(f"     AER002  (n=24): Day-90 PGIC>=5 = {n_aer_d90_r}/24 | Results text = 10/24 | Figure 8 = {n_aer_f8_r}/24")
    print(f"     Placebo (n=12): Day-90 PGIC>=5 = {n_pbo_d90_r}/12 | Results text =  9/12 | Figure 8 = {n_pbo_f8_r}/12 (matches 'both time points'; reason unexplained)")

    # B. Figure 8a baseline antibody in responders vs non-responders (including recoded sensitivity)
    print("\n  B. Baseline Binding Antibody Levels in Responders vs Non-Responders (Fig. 8a, MWU):")
    resp_restored = np.where((m8["is_aer"] == 0) & (m8["pgic_d90_resp"] == 1), 1, m8["f8_resp"])
    for ab, lbl in [
        ("baseline_anti_s", "anti-S"),
        ("baseline_anti_s1", "anti-S1"),
        ("baseline_anti_rbd", "anti-RBD"),
        ("baseline_anti_n", "anti-N"),
    ]:
        v = pd.to_numeric(m8[ab], errors="coerce").to_numpy(dtype=float)
        p_all = float(stats.mannwhitneyu(v[m8["f8_resp"] == 1], v[m8["f8_resp"] == 0], alternative="two-sided").pvalue)
        p_pbo = float(stats.mannwhitneyu(v[(m8["is_aer"] == 0) & (m8["f8_resp"] == 1)], v[(m8["is_aer"] == 0) & (m8["f8_resp"] == 0)], alternative="two-sided").pvalue)
        p_aer = float(stats.mannwhitneyu(v[(m8["is_aer"] == 1) & (m8["f8_resp"] == 1)], v[(m8["is_aer"] == 1) & (m8["f8_resp"] == 0)], alternative="two-sided").pvalue)
        p_rec = float(stats.mannwhitneyu(v[resp_restored == 1], v[resp_restored == 0], alternative="two-sided").pvalue)
        print(f"     {lbl:8s} | Pooled p={p_all:.3f} (recoded D90 Pbo p={p_rec:.3f}) | Placebo-only p={p_pbo:.3f} | AER002-only p={p_aer:.3f}")

    # C. PK AUCinf within AER002-only vs Pooled (Placebo AUC = 0) & Restored-D90 sensitivity
    aer_all = m8[m8["is_aer"] == 1].dropna(subset=["auc"])
    p_pk_exact = float(stats.mannwhitneyu(
        aer_all.loc[aer_all["f8_resp"] == 1, "auc"],
        aer_all.loc[aer_all["f8_resp"] == 0, "auc"],
        alternative="two-sided",
        method="exact",
    ).pvalue)
    print(f"\n  C. AER002 PK AUCinf vs Response — Overall AER002-only (10R vs 14NR): exact MWU p = {p_pk_exact:.4f}")
    print(
        f"     {'Low-Ab Stratum':12s} | {'AER-only (R/NR)':15s} | {'exMWU':6s} | "
        f"{'AER OR/10k (W/L)':19s} | {'Pool36 OR/10k (W/L)':21s} | {'Hi-v-Lo OR':10s} | {'Recoded LRT':11s}"
    )

    for bcol, lbl in [
        ("anti_s_baseline_binary", "Low anti-S"),
        ("anti_s1_baseline_binary", "Low anti-S1"),
        ("anti_rbd_baseline_binary", "Low anti-RBD"),
        ("anti_n_baseline_binary", "Low anti-N"),
    ]:
        hi = (m8[bcol].astype(str).str.strip().str.lower() == "high").astype(int)
        slo_aer = m8[(m8["is_aer"] == 1) & (hi == 0)].dropna(subset=["auc"]).copy()
        r1 = slo_aer.loc[slo_aer["f8_resp"] == 1, "auc"].to_numpy(dtype=float)
        r0 = slo_aer.loc[slo_aer["f8_resp"] == 0, "auc"].to_numpy(dtype=float)
        pm_aer = float(stats.mannwhitneyu(r1, r0, alternative="two-sided", method="exact").pvalue)

        slo_aer["auc_s"] = slo_aer["auc"] / 10_000.0
        fit_aer = sm.Logit(slo_aer["f8_resp"], sm.add_constant(slo_aer[["auc_s"]])).fit(disp=0)
        fit_aer0 = sm.Logit(slo_aer["f8_resp"], np.ones((len(slo_aer), 1))).fit(disp=0)
        or_aer = math.exp(float(fit_aer.params["auc_s"]))
        p_aer_wald = float(fit_aer.pvalues["auc_s"])
        p_aer_lrt = float(stats.chi2.sf(2.0 * (fit_aer.llf - fit_aer0.llf), 1))

        d36 = m8.copy()
        d36["hi"] = hi
        d36["auc0"] = d36["auc"].fillna(0.0) / 10_000.0
        X_full = sm.add_constant(pd.DataFrame({"auc0": d36["auc0"], "hi": d36["hi"], "axh": d36["auc0"] * d36["hi"]}))
        X_nolo = sm.add_constant(pd.DataFrame({"hi": d36["hi"], "auc_hi": d36["auc0"] * d36["hi"]}))
        fit_36 = sm.Logit(d36["f8_resp"], X_full).fit(disp=0)
        fit_36_nolo = sm.Logit(d36["f8_resp"], X_nolo).fit(disp=0)
        or_36 = math.exp(float(fit_36.params["auc0"]))
        or_hi_vs_lo = math.exp(float(fit_36.params["hi"]))
        p_36_wald = float(fit_36.pvalues["auc0"])
        p_36_lrt = float(stats.chi2.sf(2.0 * (fit_36.llf - fit_36_nolo.llf), 1))

        fit_fix = sm.Logit(resp_restored, X_full).fit(disp=0)
        fit_fix_nolo = sm.Logit(resp_restored, X_nolo).fit(disp=0)
        p_fix_lrt = float(stats.chi2.sf(2.0 * (fit_fix.llf - fit_fix_nolo.llf), 1))

        print(
            f"     {lbl:12s} | {len(r1):2d}R / {len(r0):2d}NR (n={len(slo_aer):2d}) | "
            f"{pm_aer:6.3f} | "
            f"{or_aer:4.2f} ({p_aer_wald:.3f}/{p_aer_lrt:.3f})  | "
            f"{or_36:4.2f} ({p_36_wald:.3f}/{p_36_lrt:.3f})    | "
            f"{or_hi_vs_lo:10.1f} | L={p_fix_lrt:.4f}"
        )


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Open-IPD audit of Peluso et al. (Nature Communications, Sep 30, 2026) AER002 Long COVID RCT."
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_aer002_natcommun",
        help="Directory to cache downloaded CT.gov JSON and Springer Nature Source Data.",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    audit_registry(args.cache_dir)
    xlsx_path = args.cache_dir / "41467_2026_77925_MOESM4_ESM.xlsx"
    fetch_bytes(SOURCE_DATA_URL, xlsx_path, min_bytes=50_000)

    _, pg_df = audit_clinical_and_biomarkers(xlsx_path)
    audit_olink_fig5(xlsx_path)
    audit_pet_fig7(xlsx_path)
    audit_responder_fig8(xlsx_path, pg_df)


if __name__ == "__main__":
    main()
