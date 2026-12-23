#!/usr/bin/env python3
"""
Standalone public raw-data audit of Baik, Yeom, Lee, Jeong, Lee, Seo, Choi,
Jo, Park, Kim & Paik, Translational Psychiatry (Oct 10, 2025; Vol. 15, 389;
PMC12514250; PMID 41073392; DOI 10.1038/s41398-025-03590-2).

Public data downloaded live from Springer Nature:
  - 41398_2025_3590_MOESM3_ESM.xlsx (607 proteins x 51 dried blood spots:
    16 Psychiatric PASC, 18 General PASC, 17 Recovered controls)

Independently recomputes directly from MOESM3_ESM.xlsx:
  1. Exact one-way ANOVA replication on log2 intensities (r = 1.000000, 17
     BH-FDR < 0.05 proteins).
  2. Pairwise Psychiatric (16) vs General (18) PASC tests across four methods
     (0/607 pass FDR < 0.05) and MDE80 power bounds.
  3. Fibrinogen/clotting gap in PASC vs Recovered (FGA/FGB/FGG 12.9x-18.3x
     median higher alongside F2, SERPINF2, tubulins, and SNCA), contrasted
     with unchanged whole-blood hemoglobins (HBA2/HBB/HBD/CA1, 0.96x-1.08x).
  4. Figure 4 printed threshold check (PKM = 6.3556 far below raw quartiles
     and lowest tenth; reported via median and IQR only, without individual
     min-max ranges, single-sample quantiles, or 0/N bounds).
  5. Panel 2 (FLNA + VTA1) & top-2-of-607-by-p nested 5-fold CV vs 500
     random-label full-sample-selected permutations, plus DBS Platelet/RBC axis
     and in-fold residualization.
  6. PASC vs Recovered nested 5-fold CV with and without the 17 ANOVA proteins.
  7. 3-class Decision Tree accuracy across 500 stratified 40/11 splits.

Zero hardcoded results; zero raw participant/sample IDs, individual min-max
ranges, or < 5 demographic cells printed.

Usage:
  OMP_NUM_THREADS=1 python baik-2025-transl-psych-pasc-proteomics/reproduce.py
  OMP_NUM_THREADS=1 python baik-2025-transl-psych-pasc-proteomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "baik-2025-transl-psych-pasc-proteomics"
MOESM3_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41398-025-03590-2/"
    "MediaObjects/41398_2025_3590_MOESM3_ESM.xlsx"
)


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_xlsx(cache_dir: Path, override: Path | None) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Workbook not found: {override}")
        return override
    dest = cache_dir / "41398_2025_3590_MOESM3_ESM.xlsx"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    tmp = dest.with_suffix(".xlsx.part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(MOESM3_URL, headers=HEADERS, stream=True, timeout=60) as resp:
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
    raise RuntimeError(f"Failed to download MOESM3_ESM.xlsx: {last_err}")


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    adj = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def mde80_two_sample_t(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    s_hi = max(np.sqrt(max(df - 1, 1)) + 15.0, 30.0)
    gx, gw = np.polynomial.legendre.leggauss(200)
    s = 0.5 * s_hi * (gx + 1.0)
    w = 0.5 * s_hi * gw * stats.chi.pdf(s, df)
    ts = tcrit * s / np.sqrt(df)
    scale = np.sqrt((n1 * n2) / (n1 + n2))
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


def nested_cv_auc(X, y, clf_factory, k_features=None, dep_filter=False, cov_mat=None, n_splits=5, n_repeats=10, seed=42):
    aucs = []
    for rep in range(n_repeats):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed + rep)
        oof = np.zeros(len(y), dtype=float)
        for tr, te in skf.split(X, y):
            Xtr, ytr = X[tr], y[tr]
            Xte = X[te]
            if cov_mat is not None:
                beta = np.linalg.lstsq(cov_mat[tr], Xtr, rcond=None)[0]
                Xtr = Xtr - cov_mat[tr] @ beta
                Xte = Xte - cov_mat[te] @ beta
            g1, g0 = Xtr[ytr == 1], Xtr[ytr == 0]
            _, pv = stats.ttest_ind(g1, g0, axis=0, equal_var=True)
            pv = np.where(np.isfinite(pv), pv, 1.0)
            if dep_filter:
                fc = 2.0 ** (g1.mean(axis=0) - g0.mean(axis=0))
                sel = np.where((pv <= 0.05) & ((fc >= 1.3) | (fc <= 0.8)))[0]
                if len(sel) == 0:
                    sel = np.argsort(pv)[:2]
            elif k_features is not None:
                sel = np.argsort(pv)[:k_features]
            else:
                sel = np.arange(Xtr.shape[1])
            clf = clf_factory()
            clf.fit(Xtr[:, sel], ytr)
            oof[te] = clf.predict_proba(Xte[:, sel])[:, 1] if hasattr(clf, "predict_proba") else clf.decision_function(Xte[:, sel])
        aucs.append(roc_auc_score(y, oof))
    return float(np.mean(aucs)), float(np.std(aucs))


def fixed_panel_cv_auc(X_panel, y, clf_factory, n_splits=5, n_repeats=10, seed=42):
    aucs = []
    for rep in range(n_repeats):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed + rep)
        oof = np.zeros(len(y), dtype=float)
        for tr, te in skf.split(X_panel, y):
            clf = clf_factory()
            clf.fit(X_panel[tr], y[tr])
            oof[te] = clf.predict_proba(X_panel[te])[:, 1] if hasattr(clf, "predict_proba") else clf.decision_function(X_panel[te])
        aucs.append(roc_auc_score(y, oof))
    clf_all = clf_factory()
    clf_all.fit(X_panel, y)
    scores = clf_all.predict_proba(X_panel)[:, 1] if hasattr(clf_all, "predict_proba") else clf_all.decision_function(X_panel)
    return float(roc_auc_score(y, scores)), float(np.mean(aucs)), float(np.std(aucs))


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Baik et al. (2025) Translational Psychiatry DBS proteomics")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--xlsx", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Baik et al. (Translational Psychiatry 2025, PMC12514250) — DBS Proteomics Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    xlsx_path = fetch_xlsx(args.cache_dir, args.xlsx)
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    rows1 = list(wb["Supplement table1"].iter_rows(values_only=True))
    rows2 = list(wb["Supplement table2"].iter_rows(values_only=True))
    wb.close()

    grp1 = list(rows1[2])
    samp_idx = [j for j, g in enumerate(grp1) if g in ("N", "B", "P")]
    groups = np.array([grp1[j] for j in samp_idx])
    data_rows = [r for r in rows1[3:] if r and r[0] is not None]
    n_prot = len(data_rows)

    X_raw = np.zeros((n_prot, len(samp_idx)), dtype=np.float64)
    meta = []
    for i, r in enumerate(data_rows):
        X_raw[i, :] = [float(r[j]) for j in samp_idx]
        gene = str(r[53]).lstrip("`").strip() if r[53] is not None else ""
        meta.append({
            "accession": str(r[0]).strip(),
            "gene": gene,
            "anova_sig": str(r[55]).strip() if r[55] is not None else "",
            "pub_F": float(r[56]) if r[56] is not None else np.nan,
            "pub_FDR": float(r[59]) if r[59] is not None else np.nan,
        })
    df_meta = pd.DataFrame(meta)
    X_log2 = np.log2(np.maximum(X_raw, 1e-12))
    df_st2 = pd.DataFrame([r for r in rows2[2:] if r and r[0] is not None], columns=rows2[1])

    idx_N = np.where(groups == "N")[0]
    idx_B = np.where(groups == "B")[0]
    idx_P = np.where(groups == "P")[0]
    gene_to_idx: dict[str, int] = {}
    for i, g in enumerate(df_meta["gene"]):
        if g and g not in gene_to_idx:
            gene_to_idx[g] = i

    # 1. One-way ANOVA replication
    print("\n[1] ONE-WAY ANOVA REPLICATION (607 PROTEINS x 51 DBS SAMPLES)")
    print(f"  Groups: Psychiatric PASC = {len(idx_P)}, General PASC = {len(idx_B)}, Recovered = {len(idx_N)} (Total = {len(groups)})")
    F_log, p_log = stats.f_oneway(X_log2[:, idx_N], X_log2[:, idx_B], X_log2[:, idx_P], axis=1)
    fdr_log = bh_adjust(p_log)
    ok_f = np.isfinite(F_log) & np.isfinite(df_meta["pub_F"].to_numpy())
    r_log, _ = stats.pearsonr(F_log[ok_f], df_meta["pub_F"].to_numpy()[ok_f])
    max_f_diff = float(np.max(np.abs(F_log[ok_f] - df_meta["pub_F"].to_numpy()[ok_f])))
    print(f"  log2 ANOVA F vs published F (n={int(ok_f.sum())} published F rows): r = {r_log:.8f} (max |diff| = {max_f_diff:.5f}) | BH-FDR < 0.05 = {int((fdr_log < 0.05).sum())} (published '+' = {int((df_meta['anova_sig'] == '+').sum())})")

    # 2. Pairwise FDR & MDE80
    print("\n[2] PAIRWISE DIFFERENTIAL PROTEINS & POWER (MDE80)")
    print(
        f"  Power Psych(16) vs Gen(18): MDE80(alpha=0.05) = {mde80_two_sample_t(16, 18, 0.05):.3f} SD | "
        f"Bonf-607 = {mde80_two_sample_t(16, 18, 0.05 / 607):.3f} SD"
    )
    print(
        f"  Power Psych(16) vs Rec(17): MDE80(alpha=0.05) = {mde80_two_sample_t(16, 17, 0.05):.3f} SD | "
        f"Bonf-607 = {mde80_two_sample_t(16, 17, 0.05 / 607):.3f} SD"
    )
    for cname, i1, i0 in [
        ("Psychiatric(16)_vs_General(18)", idx_P, idx_B),
        ("Psychiatric(16)_vs_Recovered(17)", idx_P, idx_N),
        ("General(18)_vs_Recovered(17)", idx_B, idx_N),
    ]:
        for mname, pv in [
            ("Student_log2", stats.ttest_ind(X_log2[:, i1], X_log2[:, i0], axis=1, equal_var=True).pvalue),
            ("Welch_log2", stats.ttest_ind(X_log2[:, i1], X_log2[:, i0], axis=1, equal_var=False).pvalue),
            ("Student_raw", stats.ttest_ind(X_raw[:, i1], X_raw[:, i0], axis=1, equal_var=True).pvalue),
            ("MannWhitney", np.array([stats.mannwhitneyu(X_raw[g, i1], X_raw[g, i0]).pvalue for g in range(n_prot)])),
        ]:
            qv = bh_adjust(pv)
            print(f"  {cname:32s} | {mname:12s}: p<0.05={int((pv < 0.05).sum()):3d} | FDR<0.05={int((qv < 0.05).sum()):2d} | min_FDR={qv.min():.4f}")
    p_st2 = 10.0 ** (-pd.to_numeric(df_st2.iloc[:, 6], errors="coerce").to_numpy())
    q_st2 = bh_adjust(p_st2)
    print(f"  Published Supplement table2 Psych vs Gen: BH-FDR < 0.05 = {int((q_st2 < 0.05).sum())}/607 (min FDR = {q_st2.min():.4f})")

    # 3. Fibrinogen/clotting gap vs unchanged whole-blood hemoglobins
    print("\n[3] FIBRINOGEN / CLOTTING GAP vs UNCHANGED WHOLE-BLOOD HEMOGLOBINS")
    for g in ["FGB", "FGG", "FGA", "F2", "SNCA", "TUBB4B", "SERPINF2", "TUBA4A", "HBA2", "HBB", "HBD", "CA1"]:
        if g not in gene_to_idx:
            continue
        i = gene_to_idx[g]
        v = X_raw[i]
        m_pn = np.median(v[idx_P]) / np.median(v[idx_N])
        m_bn = np.median(v[idx_B]) / np.median(v[idx_N])
        mu_pn = v[idx_P].mean() / v[idx_N].mean()
        mu_bn = v[idx_B].mean() / v[idx_N].mean()
        print(f"  {g:9s}: med P/N={m_pn:5.2f}x, B/N={m_bn:5.2f}x | mean P/N={mu_pn:5.2f}x, B/N={mu_bn:5.2f}x | ANOVA FDR={df_meta.loc[i, 'pub_FDR']:.2e}")

    def panel_z(glist: list[str], exclude: list[str] | None = None):
        exc = set(exclude or [])
        idxs = [i for i, g in enumerate(df_meta["gene"]) if g in glist and g not in exc]
        sub = X_log2[idxs, :]
        z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        return z.mean(axis=0), len(idxs)

    fib_z, _ = panel_z(["FGA", "FGB", "FGG"])
    plt_z, _ = panel_z(["PPBP", "PF4", "THBS1", "ITGA2B", "ITGB3", "TUBB1", "MYH9", "TLN1", "VCL", "ACTB", "TPM4", "MYL9"], exclude=["FLNA"])
    rbc_z, _ = panel_z(["HBA1", "HBA2", "HBB", "HBD", "CA1", "CA2", "CAT", "PRDX2", "SLC4A1", "ANK1", "SPTA1", "SPTB"], exclude=["SNCA"])
    for tgt, lbl, zvec in [
        ("SNCA", "Fibrinogen (FGA/B/G)", fib_z),
        ("SNCA", "RBC score (excl SNCA)", rbc_z),
        ("FLNA", "DBS Platelet score (excl FLNA)", plt_z),
    ]:
        r, p = stats.pearsonr(X_log2[gene_to_idx[tgt], :], zvec)
        print(f"  {tgt:5s} vs {lbl:30s} (N=51): r = {r:+.4f} (p = {p:.2e})")

    # 4. Figure 4 printed thresholds (median & IQR quartiles only; ZERO min-max, P10/P90 values, or 0/N bounds!)
    print("\n[4] FIGURE 4 PRINTED THRESHOLDS (MEDIAN & IQR ONLY; ZERO MIN-MAX OR 0/N BOUNDS)")
    for g, thr in [("SNCA", 838.4), ("PKM", 6.3556), ("SORD", 58.4462)]:
        i = gene_to_idx[g]
        rv, lv = X_raw[i], X_log2[i]
        q25, q50, q75 = np.quantile(rv, [0.25, 0.50, 0.75])
        l25, l50, l75 = np.quantile(lv, [0.25, 0.50, 0.75])
        below_p10 = bool(thr < np.quantile(rv, 0.10))
        raw_pos = "far below raw Q25 & lowest tenth" if (thr < 0.25 * q25 and below_p10) else ("inside raw IQR" if q25 <= thr <= q75 else "outside raw IQR")
        log_pos = "inside log2 IQR" if l25 <= thr <= l75 else ("just above log2 Q75 (on log2 scale)" if l75 < thr <= l75 + 0.5 else ("far above log2 Q75" if thr > 2.0 * l75 else "outside log2 IQR"))
        print(
            f"  {g:5s} (thr={thr:7.4f}): RAW med={q50:7.2f} [IQR {q25:6.2f}-{q75:6.2f}] ({raw_pos}) | "
            f"LOG2 med={l50:.2f} [IQR {l25:.2f}-{l75:.2f}] ({log_pos})"
        )

    # 5. Panel 2 (FLNA + VTA1) & top-2-of-607-by-p nested CV + 500 random-label permutations + blood-composition axis
    print("\n[5] PANEL 2 (FLNA + VTA1) & TOP-2-OF-607-BY-P NESTED CV, 500 PERMS & BLOOD-COMPOSITION AXIS")
    idx_PB = np.concatenate([idx_P, idx_B])
    y_PB = np.array([1] * len(idx_P) + [0] * len(idx_B))
    X_PB_log = X_log2[:, idx_PB].T
    p2_idx = [gene_to_idx["FLNA"], gene_to_idx["VTA1"]]

    clf_defs = {
        "LogReg": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=1000)),
        "LogReg_unreg": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1e4, max_iter=1000)),
        "LDA": lambda: make_pipeline(StandardScaler(), LinearDiscriminantAnalysis()),
        "LinearSVM": lambda: make_pipeline(StandardScaler(), SVC(kernel="linear", C=1.0, probability=True, random_state=42)),
        "RF": lambda: RandomForestClassifier(n_estimators=200, max_depth=3, random_state=42),
    }
    for cname, cf in clf_defs.items():
        app_l, cv_l, _ = fixed_panel_cv_auc(X_PB_log[:, p2_idx], y_PB, cf)
        n2, n2_sd = nested_cv_auc(X_PB_log, y_PB, cf, k_features=2)
        nd, nd_sd = nested_cv_auc(X_PB_log, y_PB, cf, dep_filter=True)
        na, na_sd = nested_cv_auc(X_PB_log, y_PB, cf, k_features=None)
        print(
            f"  {cname:12s}: full-sample apparent={app_l:.3f}, full-sample-5CV={cv_l:.3f} | "
            f"nested 5CV (top-2-by-p): top-2={n2:.3f}+/-{n2_sd:.3f}, DEP-filt={nd:.3f}+/-{nd_sd:.3f}, all-607={na:.3f}+/-{na_sd:.3f}"
        )

    rng = np.random.default_rng(2026)
    perm_app = np.zeros(500)
    perm_cv = np.zeros(500)
    skf5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for b in range(500):
        yp = rng.permutation(y_PB)
        _, pv = stats.ttest_ind(X_PB_log[yp == 1], X_PB_log[yp == 0], axis=0, equal_var=True)
        top2 = np.argsort(np.where(np.isfinite(pv), pv, 1.0))[:2]
        Xp = X_PB_log[:, top2]
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=500))
        clf.fit(Xp, yp)
        perm_app[b] = roc_auc_score(yp, clf.predict_proba(Xp)[:, 1])
        oof = np.zeros(len(yp))
        for tr, te in skf5.split(Xp, yp):
            c2 = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=500))
            c2.fit(Xp[tr], yp[tr])
            oof[te] = c2.predict_proba(Xp[te])[:, 1]
        perm_cv[b] = roc_auc_score(yp, oof)
    print(
        f"  500 random-label full-sample-selected perms (top-2 of 607 by p): apparent median={np.median(perm_app):.3f} | "
        f"5CV median={np.median(perm_cv):.3f} [IQR {np.percentile(perm_cv, 25):.3f}-{np.percentile(perm_cv, 75):.3f}], "
        f"p vs published 0.831 = {(1 + np.sum(perm_cv >= 0.831)) / 501.0:.3f}"
    )

    t_plt, p_plt = stats.ttest_ind(plt_z[idx_P], plt_z[idx_B], equal_var=True)
    t_rbc, p_rbc = stats.ttest_ind(rbc_z[idx_P], rbc_z[idx_B], equal_var=True)
    auc_axis = roc_auc_score(y_PB, (plt_z - rbc_z)[idx_PB])
    print(f"  DBS composition axis (Psych vs Gen): Plt_z t={t_plt:+.3f} (p={p_plt:.4f}) | RBC_z t={t_rbc:+.3f} (p={p_rbc:.4f}) | (Plt_z - RBC_z) AUC={auc_axis:.3f}")
    C_PB = np.column_stack([np.ones(len(idx_PB)), plt_z[idx_PB], rbc_z[idx_PB]])
    for lbl, karg, depf in [("top-2", 2, False), ("DEP-filt", None, True), ("all-607", None, False)]:
        m_res, sd_res = nested_cv_auc(X_PB_log, y_PB, clf_defs["LogReg"], k_features=karg, dep_filter=depf, cov_mat=C_PB)
        print(f"  In-fold Plt_z + RBC_z residualized nested 5CV (LogReg, {lbl:8s}): {m_res:.3f} +/- {sd_res:.3f}")

    # 6. PASC vs Recovered nested CV with vs without 17 ANOVA clotting proteins
    print("\n[6] PASC vs RECOVERED NESTED 5-FOLD CV: ALL 607 vs EXCLUDING 17 ANOVA PROTEINS")
    non17 = (df_meta["anova_sig"] != "+").to_numpy()
    for tname, ipos, ineg in [("Psych(16)_vs_Rec(17)", idx_P, idx_N), ("AllPASC(34)_vs_Rec(17)", idx_PB, idx_N)]:
        idxs = np.concatenate([ipos, ineg])
        yy = np.array([1] * len(ipos) + [0] * len(ineg))
        for klbl, karg in [("top-4", 4), ("all", None)]:
            m_a, sd_a = nested_cv_auc(X_log2[:, idxs].T, yy, clf_defs["LogReg"], k_features=karg)
            m_n, sd_n = nested_cv_auc(X_log2[non17, :][:, idxs].T, yy, clf_defs["LogReg"], k_features=karg)
            print(f"  {tname:24s} ({klbl:5s}): ALL 607 = {m_a:.3f}+/-{sd_a:.3f} | EXCL 17 ANOVA = {m_n:.3f}+/-{sd_n:.3f} (delta={m_n - m_a:+.3f})")

    # 7. 3-Class Decision Tree across 500 stratified 40/11 splits
    print("\n[7] 3-CLASS DECISION TREE ACROSS 500 STRATIFIED 40/11 SPLITS")
    y3 = np.array([0 if g == "N" else (1 if g == "B" else 2) for g in groups])
    sss = StratifiedShuffleSplit(n_splits=500, test_size=11, random_state=2026)
    X3_all, X3_no17 = X_raw.T, X_raw[non17, :].T
    dt3_idx = [gene_to_idx["SNCA"], gene_to_idx["PKM"], gene_to_idx["SORD"]]
    acc_d3, acc_free, acc_fix, acc_no17 = [], [], [], []
    for tr, te in sss.split(X3_all, y3):
        acc_d3.append(accuracy_score(y3[te], DecisionTreeClassifier(max_depth=3, random_state=42).fit(X3_all[tr], y3[tr]).predict(X3_all[te])))
        acc_free.append(accuracy_score(y3[te], DecisionTreeClassifier(random_state=42).fit(X3_all[tr], y3[tr]).predict(X3_all[te])))
        acc_fix.append(accuracy_score(y3[te], DecisionTreeClassifier(max_depth=3, random_state=42).fit(X3_all[tr][:, dt3_idx], y3[tr]).predict(X3_all[te][:, dt3_idx])))
        acc_no17.append(accuracy_score(y3[te], DecisionTreeClassifier(max_depth=3, random_state=42).fit(X3_no17[tr], y3[tr]).predict(X3_no17[te])))
    for lbl, arr in [
        ("Cross-val DT (all 607, depth=3)", np.array(acc_d3)),
        ("Cross-val DT (all 607, free)", np.array(acc_free)),
        ("Fixed 3-prot (SNCA+PKM+SORD, d=3)", np.array(acc_fix)),
        ("Cross-val DT (excl 17 ANOVA, d=3)", np.array(acc_no17)),
    ]:
        print(
            f"  {lbl:34s}: mean={100.0 * arr.mean():4.1f}%, med={100.0 * np.median(arr):4.1f}% "
            f"[IQR {100.0 * np.percentile(arr, 25):4.1f}-{100.0 * np.percentile(arr, 75):4.1f}%] | "
            f"frac >= 9/11 (81.8%) = {100.0 * np.mean(arr >= 9 / 11 - 1e-9):4.1f}%"
        )

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
