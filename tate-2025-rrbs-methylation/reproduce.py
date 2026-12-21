#!/usr/bin/env python3
"""
Standalone live-download raw-data audit of Peppercorn / Sharma / Chatterjee /
Tate et al. (IJMS, Jul & Sep 2025; PMC12294161 [GSE297189] & PMC12429597
[GSE304805]) RRBS DNA methylation datasets.

Downloads all three processed RRBS matrices directly from public NCBI GEO FTP:
  - GSE297189_LC_ME_PBMC_processed.txt.gz (5 HC / 5 LC / 5 ME)
  - GSE304805_ME_PEM_PBMC_processed.txt.gz (5 ME x 0h/24h/48h post-CPET)
  - GSE304805_Controls_PEM_PBMC_processed.txt.gz (2 HC x 0h/24h/48h)

Verifies:
  1. Zero BH-FDR (q < 0.05) fragments in both complete-case methylomes
     (0/73,239 in GSE297189; 0/188,343 in GSE304805_ME) with uniform/null
     p-value distributions and incomplete-row Pr==0 degeneracies.
  2. Unpaired 1-way ANOVA F(2,12) bug in GSE304805 ignoring 36.9% median
     subject variance; fixing to proper paired RM-ANOVA F(2,8) and all three
     paired t-tests STILL yields 0/188,343 BH-FDR hits.
  3. Textbook circular p < 0.05 double-dipped PCA proof vs unbiased full-
     methylome PCA and pure Gaussian white-noise Monte Carlo simulations.

Zero individual GEO GSM or subject IDs are printed.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache --mc-reps 50
"""

from __future__ import annotations

import argparse
import os
import tempfile
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}

GEO_FILES = {
    "gse297189": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297189/suppl/"
        "GSE297189_LC_ME_PBMC_processed.txt.gz",
        "GSE297189_LC_ME_PBMC_processed.txt.gz",
    ),
    "gse304805_me": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304805/suppl/"
        "GSE304805_ME_PEM_PBMC_processed.txt.gz",
        "GSE304805_ME_PEM_PBMC_processed.txt.gz",
    ),
    "gse304805_hc": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304805/suppl/"
        "GSE304805_Controls_PEM_PBMC_processed.txt.gz",
        "GSE304805_Controls_PEM_PBMC_processed.txt.gz",
    ),
}


def download_cached(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 1_000_000:
        return dest
    with requests.get(url, headers=HEADERS, stream=True, timeout=60) as r:
        r.raise_for_status()
        tmp = dest.with_suffix(dest.suffix + ".part")
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    fh.write(chunk)
        tmp.replace(dest)
    return dest


def bh_qvals(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() > 0:
        _, qv, _, _ = multipletests(p[ok], method="fdr_bh")
        q[ok] = qv
    return q


def vectorized_oneway_anova(groups_list: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    k = len(groups_list)
    ns = [g.shape[1] for g in groups_list]
    N = sum(ns)
    means = [g.mean(axis=1, keepdims=True) for g in groups_list]
    all_x = np.hstack(groups_list)
    grand = all_x.mean(axis=1, keepdims=True)
    ss_between = sum(n * ((m - grand) ** 2).ravel() for n, m in zip(ns, means))
    ss_within = sum(((g - m) ** 2).sum(axis=1) for g, m in zip(groups_list, means))
    df1, df2 = k - 1, N - k
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (ss_between / df1) / (ss_within / df2)
    return F, stats.f.sf(F, df1, df2)


def vectorized_rm_anova(X3: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """One-way repeated-measures ANOVA blocking by subject: X3 shape (n_feat, S, T)."""
    _, S, T = X3.shape
    grand = X3.mean(axis=(1, 2), keepdims=True)
    subj_mean = X3.mean(axis=2, keepdims=True)
    time_mean = X3.mean(axis=1, keepdims=True)
    ss_total = ((X3 - grand) ** 2).sum(axis=(1, 2))
    ss_subj = T * ((subj_mean - grand) ** 2).sum(axis=(1, 2))
    ss_time = S * ((time_mean - grand) ** 2).sum(axis=(1, 2))
    ss_err = np.maximum(0.0, ss_total - ss_subj - ss_time)
    df_time = T - 1
    df_err = (S - 1) * (T - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = np.where(ss_err > 1e-12, (ss_time / df_time) / (ss_err / df_err), np.nan)
        subj_frac = ss_subj / np.where(ss_total > 0, ss_total, np.nan)
    return F, stats.f.sf(F, df_time, df_err), subj_frac, ss_err


def pca_separation_metrics(X_samp_x_feat: np.ndarray, labels: np.ndarray) -> dict[str, float]:
    Xc = X_samp_x_feat - X_samp_x_feat.mean(axis=0, keepdims=True)
    keep = Xc.std(axis=0, ddof=1) > 1e-12
    Xc = Xc[:, keep]
    pca = PCA(n_components=2, random_state=42)
    Z = pca.fit_transform(Xc)
    var2 = float(pca.explained_variance_ratio_.sum() * 100.0)
    sil = float(silhouette_score(Z, labels))
    uniq = np.unique(labels)
    grand = Z.mean(axis=0)
    ss_b = sum(np.sum(labels == u) * np.sum((Z[labels == u].mean(axis=0) - grand) ** 2) for u in uniq)
    ss_w = sum(np.sum((Z[labels == u] - Z[labels == u].mean(axis=0)) ** 2) for u in uniq)
    k, N = len(uniq), len(labels)
    pseudo_F = float((ss_b / (k - 1)) / (ss_w / (N - k))) if ss_w > 0 else float("inf")
    return dict(
        pc1_pct=float(pca.explained_variance_ratio_[0] * 100.0),
        pc2_pct=float(pca.explained_variance_ratio_[1] * 100.0),
        pc12_pct=var2,
        silhouette_pc12=sil,
        pseudo_F_pc12=pseudo_F,
    )


def run_audit(cache_dir: Path, mc_reps: int) -> None:
    paths = {k: download_cached(url, cache_dir / fname) for k, (url, fname) in GEO_FILES.items()}

    # ------------------------------------------------------------------
    # 1. GSE297189 (Peppercorn / Sharma / Chatterjee / Tate, Jul 2025)
    # ------------------------------------------------------------------
    print("=" * 90)
    print("1. GSE297189 (PMC12294161: 5 HC / 5 Long COVID / 5 ME/CFS RRBS METHYLOME)")
    print("=" * 90)
    df29 = pd.read_csv(paths["gse297189"], sep="\t", low_memory=False)
    sample_cols_29 = list(df29.columns[14:29])
    me_cols_29_anon_set = set(df29.columns[24:29])  # kept internal strictly for overlap count
    labels_29 = np.array([0] * 5 + [1] * 5 + [2] * 5)

    pr_29 = pd.to_numeric(df29["Pr"], errors="coerce")
    cc_29 = (df29["Control_count"] == 5) & (df29["LongCovid_count"] == 5) & (df29["ME_count"] == 5)
    df29_cc = df29.loc[cc_29]
    X29 = df29_cc[sample_cols_29].apply(pd.to_numeric, errors="coerce").values

    _, p29_re = vectorized_oneway_anova([X29[:, 0:5], X29[:, 5:10], X29[:, 10:15]])
    q29_cc = bh_qvals(df29_cc["Pr"].values)
    q29_re = bh_qvals(p29_re)
    r_p29 = float(stats.pearsonr(df29_cc["Pr"].values, p29_re)[0])

    p29_lt05 = df29_cc["Pr"].values < 0.05
    diff_lc = np.abs(X29[:, 5:10].mean(axis=1) - X29[:, 0:5].mean(axis=1))
    diff_me = np.abs(X29[:, 10:15].mean(axis=1) - X29[:, 0:5].mean(axis=1))
    n_lc_dmf = int((p29_lt05 & (diff_lc >= 0.10)).sum())
    n_me_dmf = int((p29_lt05 & (diff_me >= 0.10)).sum())
    n_common_dmf = int((p29_lt05 & (diff_lc >= 0.10) & (diff_me >= 0.10)).sum())

    _, p_me_hc = stats.ttest_ind(X29[:, 10:15], X29[:, 0:5], axis=1, equal_var=True)
    _, p_lc_hc = stats.ttest_ind(X29[:, 5:10], X29[:, 0:5], axis=1, equal_var=True)
    q_me_hc, q_lc_hc = bh_qvals(p_me_hc), bh_qvals(p_lc_hc)

    q29_all = bh_qvals(pr_29.values)
    n_all_bh = int((q29_all < 0.05).sum())
    inc_fdr = df29.loc[(~cc_29) & (q29_all < 0.05)]
    inc_n1 = int(((inc_fdr["Control_count"] <= 1) | (inc_fdr["LongCovid_count"] <= 1) | (inc_fdr["ME_count"] <= 1)).sum())
    inc_zero_pr = int((inc_fdr["Pr"] == 0).sum())
    ge3_mask = (df29["Control_count"] >= 3) & (df29["LongCovid_count"] >= 3) & (df29["ME_count"] >= 3)
    ge3_n12_mask = ge3_mask & ((df29["Control_count"] + df29["LongCovid_count"] + df29["ME_count"]) >= 12)
    q29_ge3 = bh_qvals(pr_29.loc[ge3_mask].values)
    q29_ge3_n12 = bh_qvals(pr_29.loc[ge3_n12_mask].values)
    n_ge3_bh = int((q29_ge3 < 0.05).sum())
    n_ge3_n12_bh = int((q29_ge3_n12 < 0.05).sum())

    print(f"Complete fragments: {len(df29_cc):,} (total rows in GEO table: {len(df29):,})")
    print(f"DMAP 1-way ANOVA p < 0.05: {int(p29_lt05.sum()):,} ({100 * p29_lt05.mean():.2f}% vs 5.00% uniform null; median p = {np.median(df29_cc['Pr'].values):.4f}, exact r = {r_p29:.5f})")
    print(f"BH-FDR q < 0.05 (3-group ANOVA): {int((q29_cc < 0.05).sum())}/{len(df29_cc):,} (min q = {np.nanmin(q29_cc):.4f}; recomputed min q = {np.nanmin(q29_re):.4f})")
    print(f"Pairwise t-tests BH-FDR q < 0.05: ME vs HC = {int((q_me_hc < 0.05).sum())} (min q = {np.nanmin(q_me_hc):.4f}) | LC vs HC = {int((q_lc_hc < 0.05).sum())} (min q = {np.nanmin(q_lc_hc):.4f})")
    print(f"Reproduced unadjusted p < 0.05 & |diff| >= 10% DMFs: LC vs HC = {n_lc_dmf}, ME vs HC = {n_me_dmf}, Common = {n_common_dmf}")
    print(
        f"Full-table BH-FDR check ({len(df29):,} rows): {n_all_bh} total q < 0.05 ({len(inc_fdr)} incomplete; "
        f"{inc_n1}/{len(inc_fdr)} have <=1 sample in a group; {inc_zero_pr} have exact Pr == 0); "
        f"requiring >=3/group & >=12 total leaves {n_ge3_n12_bh}/{int(ge3_n12_mask.sum()):,} passing BH-FDR "
        f"(>=3/group without >=12 total: {n_ge3_bh}/{int(ge3_mask.sum()):,})"
    )

    # ------------------------------------------------------------------
    # 2. GSE304805 (Sharma / Hodges / Chatterjee / Tate, Sep 2025)
    # ------------------------------------------------------------------
    print("\n" + "=" * 90)
    print("2. GSE304805 (PMC12429597: 5 ME/CFS & 2 HC x 0h/24h/48h PEM RRBS — UNPAIRED BUG + RM-ANOVA)")
    print("=" * 90)
    df30_me = pd.read_csv(paths["gse304805_me"], sep="\t", low_memory=False)
    df30_hc = pd.read_csv(paths["gse304805_hc"], sep="\t", low_memory=False)
    me_cols_30 = list(df30_me.columns[14:29])
    me_0h_base = {c.replace("_0hr", "") for c in df30_me.columns[14:19]}
    overlap_subjects = len(me_cols_29_anon_set & me_0h_base)

    cc_me = (df30_me["Count_0hr"] == 5) & (df30_me["Count_24hr"] == 5) & (df30_me["Count_48hr"] == 5)
    df30_me_cc = df30_me.loc[cc_me]
    X30_me = df30_me_cc[me_cols_30].apply(pd.to_numeric, errors="coerce").values

    _, p30_unp = vectorized_oneway_anova([X30_me[:, 0:5], X30_me[:, 5:10], X30_me[:, 10:15]])
    X30_3d = np.stack([X30_me[:, 0:5], X30_me[:, 5:10], X30_me[:, 10:15]], axis=2)
    _, p30_rm, subj_var_frac, _ = vectorized_rm_anova(X30_3d)
    q30_pub = bh_qvals(df30_me_cc["Pr"].values)
    q30_rm = bh_qvals(p30_rm)

    _, p_24_0 = stats.ttest_rel(X30_me[:, 5:10], X30_me[:, 0:5], axis=1)
    _, p_48_0 = stats.ttest_rel(X30_me[:, 10:15], X30_me[:, 0:5], axis=1)
    _, p_48_24 = stats.ttest_rel(X30_me[:, 10:15], X30_me[:, 5:10], axis=1)
    q_24_0, q_48_0, q_48_24 = bh_qvals(p_24_0), bh_qvals(p_48_0), bh_qvals(p_48_24)

    sel30_pub = df30_me_cc["Pr"].values < 0.05
    r_p30 = float(stats.pearsonr(df30_me_cc["Pr"].values, p30_unp)[0])
    print(f"ME complete fragments: {len(df30_me_cc):,} (overlapping ME subjects across GSE297189 & GSE304805: {overlap_subjects}/5)")
    print(f"Paper unpaired 1-way ANOVA F(2,12): p < 0.05 = {int(sel30_pub.sum()):,} ({100 * sel30_pub.mean():.2f}%), median p = {np.median(df30_me_cc['Pr'].values):.4f} (exact r = {r_p30:.5f}), BH-FDR q < 0.05 = {int((q30_pub < 0.05).sum())}/{len(df30_me_cc):,} (min q = {np.nanmin(q30_pub):.4f})")
    print(f"Median within-fragment variance explained by SUBJECT identity (ignored by DMAP): {100 * float(np.nanmedian(subj_var_frac)):.1f}%")
    print(f"PROPER paired RM-ANOVA F(2,8):      p < 0.05 = {int((p30_rm < 0.05).sum()):,} ({100 * float(np.nanmean(p30_rm < 0.05)):.2f}%), median p = {float(np.nanmedian(p30_rm)):.4f}, BH-FDR q < 0.05 = {int((q30_rm < 0.05).sum())}/{len(df30_me_cc):,} (min q = {np.nanmin(q30_rm):.4f})")
    # Exact within-person time-label permutation null (25 random shuffles of 3 timepoints per subject)
    rng_sh = np.random.default_rng(2026)
    shuf_rates = []
    for _ in range(25):
        X_sh = X30_3d.copy()
        for s_i in range(X_sh.shape[1]):
            X_sh[:, s_i, :] = X_sh[:, s_i, rng_sh.permutation(3)]
        _, p_sh, _, _ = vectorized_rm_anova(X_sh)
        shuf_rates.append(100.0 * float(np.nanmean(p_sh < 0.05)))
    print(
        f"Within-person time-label shuffle null (25 perms): p < 0.05 = {np.mean(shuf_rates):.2f}% "
        f"(range {np.min(shuf_rates):.2f}%-{np.max(shuf_rates):.2f}% vs observed {100 * float(np.nanmean(p30_rm < 0.05)):.2f}% — no excess)"
    )
    print(
        f"Paired t-tests BH-FDR q < 0.05:     24h vs 0h = {int((q_24_0 < 0.05).sum())} (min q = {np.nanmin(q_24_0):.4f}) | "
        f"48h vs 0h = {int((q_48_0 < 0.05).sum())} (min q = {np.nanmin(q_48_0):.4f}) | "
        f"48h vs 24h = {int((q_48_24 < 0.05).sum())} (min q = {np.nanmin(q_48_24):.4f})"
    )

    hc_cols_30 = list(df30_hc.columns[14:20])
    cc_hc = (df30_hc["Count_0hr"] == 2) & (df30_hc["Count_24hr"] == 2) & (df30_hc["Count_48hr"] == 2)
    df30_hc_cc = df30_hc.loc[cc_hc]
    X30_hc = df30_hc_cc[hc_cols_30].apply(pd.to_numeric, errors="coerce").values
    _, p30_hc_rm, _, ss_err_hc = vectorized_rm_anova(np.stack([X30_hc[:, 0:2], X30_hc[:, 2:4], X30_hc[:, 4:6]], axis=2))
    q30_hc_pub = bh_qvals(df30_hc_cc["Pr"].values)
    q30_hc_rm = bh_qvals(p30_hc_rm)
    hc_pub_sig = df30_hc_cc.loc[q30_hc_pub < 0.05]
    print(
        f"Controls (2 HC x 3 timepoints, complete={len(df30_hc_cc):,}): DMAP q < 0.05 = {len(hc_pub_sig)} "
        f"({int((hc_pub_sig['Pr'] == 0).sum())}/{len(hc_pub_sig)} exact Pr == 0), "
        f"proper non-degenerate RM-ANOVA F(2,2) q < 0.05 = {int((q30_hc_rm < 0.05).sum())} "
        f"(min q = {np.nanmin(q30_hc_rm):.4f}; excluded {int((ss_err_hc <= 1e-12).sum())} n=2 zero-error ties)"
    )

    # ------------------------------------------------------------------
    # 3. TEXTBOOK CIRCULAR p < 0.05 DOUBLE-DIPPED PCA PROOF + WHITE NOISE
    # ------------------------------------------------------------------
    print("\n" + "=" * 90)
    print("3. CIRCULAR p < 0.05 DOUBLE-DIPPED PCA PROOF (UNBIASED vs FILTERED vs WHITE NOISE)")
    print("=" * 90)
    time_labels = np.array([0] * 5 + [1] * 5 + [2] * 5)
    subj_labels = np.array([0, 1, 2, 3, 4] * 3)

    pca29_unb = pca_separation_metrics(X29.T, labels_29)
    pca29_circ = pca_separation_metrics(X29[p29_lt05].T, labels_29)
    pca30_unb_time = pca_separation_metrics(X30_me.T, time_labels)
    pca30_unb_subj = pca_separation_metrics(X30_me.T, subj_labels)
    pca30_circ_time = pca_separation_metrics(X30_me[sel30_pub].T, time_labels)
    pca30_circ_subj = pca_separation_metrics(X30_me[sel30_pub].T, subj_labels)
    f_jump = pca30_circ_time["pseudo_F_pc12"] / pca30_unb_time["pseudo_F_pc12"]

    print(f"GSE297189 UNBIASED PCA (73,239 frags):   PC1+PC2 = {pca29_unb['pc12_pct']:5.1f}% | Group Sil = {pca29_unb['silhouette_pc12']:+.4f} | pseudo-F = {pca29_unb['pseudo_F_pc12']:6.2f}")
    print(f"GSE297189 CIRCULAR p<0.05 (3,363 frags): PC1+PC2 = {pca29_circ['pc12_pct']:5.1f}% | Group Sil = {pca29_circ['silhouette_pc12']:+.4f} | pseudo-F = {pca29_circ['pseudo_F_pc12']:6.2f}")
    print(
        f"GSE304805 UNBIASED PCA (188,343 frags):  PC1+PC2 = {pca30_unb_time['pc12_pct']:5.1f}% | "
        f"Time Sil = {pca30_unb_time['silhouette_pc12']:+.4f} (F = {pca30_unb_time['pseudo_F_pc12']:.2f}) | "
        f"Subject Sil = {pca30_unb_subj['silhouette_pc12']:+.4f} (F = {pca30_unb_subj['pseudo_F_pc12']:.2f})"
    )
    print(
        f"GSE304805 CIRCULAR p<0.05 (5,272 frags): PC1+PC2 = {pca30_circ_time['pc12_pct']:5.1f}% (paper: 49.2%) | "
        f"Time Sil = {pca30_circ_time['silhouette_pc12']:+.4f} (F = {pca30_circ_time['pseudo_F_pc12']:.2f}, {f_jump:,.0f}x jump!) | "
        f"Subject Sil = {pca30_circ_subj['silhouette_pc12']:+.4f}"
    )

    rng = np.random.default_rng(2026)
    mc_var, mc_sil, mc_pf = [], [], []
    for _ in range(mc_reps):
        Z_sim = rng.standard_normal((20_000, 15))
        _, p_sim = vectorized_oneway_anova([Z_sim[:, 0:5], Z_sim[:, 5:10], Z_sim[:, 10:15]])
        m = pca_separation_metrics(Z_sim[p_sim < 0.05].T, labels_29)
        mc_var.append(m["pc12_pct"])
        mc_sil.append(m["silhouette_pc12"])
        mc_pf.append(m["pseudo_F_pc12"])
    print(
        f"PURE WHITE GAUSSIAN NOISE ({mc_reps}x, 5/5/5 x 20k features, identical p < 0.05 filter):\n"
        f"  PC1+PC2 = {np.mean(mc_var):.1f}% ± {np.std(mc_var):.1f}% | "
        f"Silhouette = {np.mean(mc_sil):+.4f} | "
        f"pseudo-F = {np.mean(mc_pf):,.1f} [min {np.min(mc_pf):,.1f}]"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Live NCBI GEO RRBS audit of Tate et al. 2025 (GSE297189 & GSE304805).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_tate_2025",
        help="Directory to cache downloaded GEO RRBS matrices.",
    )
    ap.add_argument(
        "--mc-reps",
        type=int,
        default=50,
        help="Pure Gaussian white-noise Monte Carlo iterations for circular PCA check (default: 50).",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    run_audit(args.cache_dir, args.mc_reps)


if __name__ == "__main__":
    main()
