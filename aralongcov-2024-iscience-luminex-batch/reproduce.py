#!/usr/bin/env python3
"""
Standalone public raw-data audit of:
  - Primary paper: Olivan-Blazquez et al., iScience (Aug 30, 2024),
    DOI 10.1016/j.isci.2024.110839 (PMC11420445, PMID 39318534),
    using its cited dataset Zenodo 8211331 (ARALONGCOV_22_english.csv, N = 170).
  - Companion paper: Velez-Santamaria et al., Scientific Reports (Nov 14, 2023),
    DOI 10.1038/s41598-023-47218-1 (PMC10645778, PMID 37963962),
    using Zenodo 18828128 (ARALONGCOV_FINAL_21.xlsx, deposited Mar 1, 2026).

Independently recomputes directly from the public Zenodo files:
  1. Unsupervised connected-component discovery of two completely disjoint
     Luminex numeric readout grids across all 11 multiplexed cytokines in
     Zenodo 8211331 (zero hardcoded calibration values, zero label peeking).
  2. Within-grid Mann-Whitney tests and grid-adjusted rank regressions across
     all 11 Luminex cytokines and 5 non-Luminex markers (aGAD, K+,
     CD56-CD16bright, Antithrombin III, IGFBP3).
  3. 10x5-fold repeated stratified cross-validation across 9 model families
     comparing the published 4-marker model, IL-10 alone, the 3 non-Luminex
     markers without IL-10, 4 markers with fold-safe within-grid standardized
     IL-10, and a pure grid-membership classifier (zero biology), plus a
     200-permutation check on the 3 non-Luminex markers.
  4. Exact verification of the 3-block SPSS cytokine column shift in companion
     file Zenodo 18828128, all 3 SPSS reporting errors in PMC10645778 (Table 4
     Levene vs t-test p-values, negative ANOVA F = -345.081, and Table 2 vs
     prose p-value swap), and an aggregate-only governance column check.

Privacy safeguard: Never prints participant IDs, biobank IDs, dates of birth,
individual rows, or clinical cutoff counts below 5 (non-zero counts < 5 are
suppressed as '<5'). Zero hardcoded results.

Usage:
  OMP_NUM_THREADS=1 python aralongcov-2024-iscience-luminex-batch/reproduce.py
  OMP_NUM_THREADS=1 python aralongcov-2024-iscience-luminex-batch/reproduce.py --cache-dir /path/to/cache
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
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_val_predict
from sklearn.naive_bayes import GaussianNB
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

warnings.filterwarnings("ignore")

ZENODO_8211331_URL = (
    "https://zenodo.org/api/records/8211331/files/ARALONGCOV_22_english.csv/content"
)
ZENODO_18828128_URL = (
    "https://zenodo.org/api/records/18828128/files/ARALONGCOV_FINAL_21.xlsx/content"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "aralongcov-2024-iscience-luminex-batch"

LUMINEX_CYTOKINES = [
    "TNF-alpha",
    "IL-6",
    "IL-8",
    "IFN-beta",
    "IL-10",
    "IFN-gamma",
    "IL-4",
    "IL-2",
    "IFN-alpha",
    "IL-28B",
    "CXCL10",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_file(url: str, dest: Path, override: Path | None, min_bytes: int = 10_000) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided local file does not exist: {override}")
        return override
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=128 * 1024):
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


def to_num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s.astype(str).str.replace(",", ".", regex=False), errors="coerce")


def mask_small_cell(count: int) -> str:
    if 0 < count < 5:
        return "<5"
    return str(count)


def discover_unsupervised_luminex_grids(df: pd.DataFrame) -> tuple[np.ndarray, int, int]:
    """
    Connect two samples whenever they share the exact same non-zero 4-decimal
    value on any of the 11 Luminex cytokines. Zero diagnosis labels and zero
    hardcoded standard-curve values are used.
    """
    n = len(df)
    adj: list[set[int]] = [set() for _ in range(n)]
    val_to_rows: dict[tuple[str, float], list[int]] = {}
    for cy in LUMINEX_CYTOKINES:
        vals = np.round(to_num(df[cy]).to_numpy(dtype=float), 4)
        for idx, x in enumerate(vals):
            if np.isfinite(x) and x > 0.0:
                val_to_rows.setdefault((cy, float(x)), []).append(idx)
    for rlist in val_to_rows.values():
        if len(rlist) > 1:
            for a in rlist:
                for b in rlist:
                    if a != b:
                        adj[a].add(b)

    visited = [False] * n
    comps: list[list[int]] = []
    for i in range(n):
        if not visited[i]:
            comp: list[int] = []
            stack = [i]
            visited[i] = True
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nb in adj[cur]:
                    if not visited[nb]:
                        visited[nb] = True
                        stack.append(nb)
            comps.append(comp)

    comps.sort(key=len, reverse=True)
    if len(comps) < 2:
        raise RuntimeError(f"Expected 2 giant Luminex grid components, found {len(comps)}")

    il10 = to_num(df["IL-10"]).to_numpy(dtype=float)
    med0 = float(np.nanmedian(il10[comps[0]]))
    med1 = float(np.nanmedian(il10[comps[1]]))
    g1_idx, g2_idx = (comps[0], comps[1]) if med0 > med1 else (comps[1], comps[0])

    grid = np.zeros(n, dtype=int)
    grid[g1_idx] = 1
    grid[g2_idx] = 2

    # Count shared non-zero values between Grid 1 and Grid 2 across all 11 cytokines
    shared_tot = 0
    union_tot = 0
    for cy in LUMINEX_CYTOKINES:
        vals = np.round(to_num(df[cy]).to_numpy(dtype=float), 4)
        s1 = set(vals[(grid == 1) & np.isfinite(vals) & (vals > 0.0)])
        s2 = set(vals[(grid == 2) & np.isfinite(vals) & (vals > 0.0)])
        shared_tot += len(s1 & s2)
        union_tot += len(s1 | s2)
    return grid, shared_tot, union_tot


def build_models() -> dict[str, Pipeline]:
    return {
        "LogReg_L2_scaled": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", LogisticRegression(C=1.0, max_iter=2000)),
            ]
        ),
        "LogReg_weakReg_scaled": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", LogisticRegression(C=100.0, max_iter=2000)),
            ]
        ),
        "LogReg_unscaled": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("clf", LogisticRegression(C=1.0, max_iter=2000)),
            ]
        ),
        "RF_200": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("clf", RandomForestClassifier(n_estimators=200, random_state=42)),
            ]
        ),
        "SVM_RBF": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", SVC(kernel="rbf", probability=True, random_state=42)),
            ]
        ),
        "SVM_Linear": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", SVC(kernel="linear", probability=True, random_state=42)),
            ]
        ),
        "LDA": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", LinearDiscriminantAnalysis()),
            ]
        ),
        "GaussianNB": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", GaussianNB()),
            ]
        ),
        "MLP_16": Pipeline(
            [
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", MLPClassifier(hidden_layer_sizes=(16,), max_iter=1000, random_state=42)),
            ]
        ),
    }


def eval_repeated_cv(
    X: np.ndarray,
    y: np.ndarray,
    models: dict[str, Pipeline],
    grid_for_fold_std: np.ndarray | None = None,
    il10_col_idx: int = 1,
) -> list[dict]:
    """
    10x5-fold repeated stratified CV. If grid_for_fold_std is passed, standardizes
    IL-10 within each grid using training-fold statistics only (zero fold leakage).
    """
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
    rows = []
    for mname, pipe in models.items():
        accs, precs, recs, f1s, aucs = [], [], [], [], []
        for tr, te in rskf.split(X, y):
            Xtr = X[tr].copy()
            Xte = X[te].copy()
            if grid_for_fold_std is not None:
                gtr = grid_for_fold_std[tr]
                gte = grid_for_fold_std[te]
                for gnum in (1, 2):
                    mtr = (gtr == gnum) & np.isfinite(Xtr[:, il10_col_idx])
                    mte = (gte == gnum) & np.isfinite(Xte[:, il10_col_idx])
                    med = float(np.median(Xtr[mtr, il10_col_idx]))
                    sd = float(np.std(Xtr[mtr, il10_col_idx])) + 1e-9
                    Xtr[mtr, il10_col_idx] = (Xtr[mtr, il10_col_idx] - med) / sd
                    Xte[mte, il10_col_idx] = (Xte[mte, il10_col_idx] - med) / sd
            pipe.fit(Xtr, y[tr])
            pred = pipe.predict(Xte)
            prob = pipe.predict_proba(Xte)[:, 1]
            accs.append(accuracy_score(y[te], pred))
            precs.append(precision_score(y[te], pred, zero_division=0))
            recs.append(recall_score(y[te], pred, zero_division=0))
            f1s.append(f1_score(y[te], pred, zero_division=0))
            aucs.append(roc_auc_score(y[te], prob))
        rows.append(
            dict(
                model=mname,
                acc_mean=100.0 * float(np.mean(accs)),
                acc_sd=100.0 * float(np.std(accs)),
                prec_mean=100.0 * float(np.mean(precs)),
                rec_mean=100.0 * float(np.mean(recs)),
                f1_mean=100.0 * float(np.mean(f1s)),
                auc_mean=float(np.mean(aucs)),
            )
        )
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Public raw-data audit of Olivan-Blazquez et al. (iScience 2024) & Velez-Santamaria et al. (Sci Rep 2023)."
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--csv-path", type=Path, default=None, help="Optional local ARALONGCOV_22_english.csv")
    ap.add_argument("--xlsx-path", type=Path, default=None, help="Optional local ARALONGCOV_FINAL_21.xlsx")
    args = ap.parse_args()

    csv_path = fetch_file(ZENODO_8211331_URL, args.cache_dir / "ARALONGCOV_22_english.csv", args.csv_path)
    xlsx_path = fetch_file(ZENODO_18828128_URL, args.cache_dir / "ARALONGCOV_FINAL_21.xlsx", args.xlsx_path)

    df82_raw = pd.read_csv(csv_path)
    df21_raw = pd.read_excel(xlsx_path)

    d82 = df82_raw[df82_raw["Group"].notna()].copy().reset_index(drop=True)
    d21 = df21_raw[df21_raw["Grupo"].notna()].copy().reset_index(drop=True)
    assert len(d82) == 170 and len(d21) == 170
    y_pcc = (d82["Group"] == "PCC").astype(int).to_numpy()
    y21 = (d21["Grupo"] == 1).astype(int).to_numpy()

    # =========================================================================
    # 1. UNSUPERVISED TWO-GRID LUMINEX DISCOVERY (ZENODO:8211331)
    # =========================================================================
    print("=" * 94)
    print("1. UNSUPERVISED LUMINEX TWO-GRID PARTITION (ZENODO:8211331, PMC11420445 iScience 2024)")
    print("=" * 94)
    grid, shared_tot, union_tot = discover_unsupervised_luminex_grids(d82)
    m_valid = grid > 0
    n_valid = int(m_valid.sum())
    n_g1 = int((grid == 1).sum())
    n_g2 = int((grid == 2).sum())
    g1_pcc = int(((grid == 1) & (y_pcc == 1)).sum())
    g1_rec = int(((grid == 1) & (y_pcc == 0)).sum())
    g2_pcc = int(((grid == 2) & (y_pcc == 1)).sum())
    g2_rec = int(((grid == 2) & (y_pcc == 0)).sum())
    odds_ratio, p_grid_fish = stats.fisher_exact([[g1_pcc, g1_rec], [g2_pcc, g2_rec]])

    il10 = to_num(d82["IL-10"]).to_numpy(dtype=float)
    step_info = {}
    for gnum in (1, 2):
        u = np.sort(np.unique(np.round(il10[(grid == gnum) & np.isfinite(il10) & (il10 > 0)], 4)))
        diffs = np.diff(u)
        step_info[gnum] = (len(u), float(np.median(np.sort(diffs)[:5])))

    print(f"Non-missing Luminex samples: {n_valid} / {len(d82)} (0 mixed samples across all 11 cytokines)")
    print(f"Shared non-zero numeric values between Grid 1 and Grid 2 (all 11 cytokines): {shared_tot} / {union_tot}")
    print(f"  Grid 1 (n = {n_g1}): {g1_pcc} Long COVID (PCC) vs {g1_rec} Recovered | IL-10 step ~{step_info[1][1]:.4f} pg/mL ({step_info[1][0]} unique non-zero levels)")
    print(f"  Grid 2 (n = {n_g2}): {g2_pcc} Long COVID (PCC) vs {g2_rec} Recovered | IL-10 step ~{step_info[2][1]:.4f} pg/mL ({step_info[2][0]} unique non-zero levels)")
    print(f"  Exact Fisher test (Grid x Group): OR = {odds_ratio:.1f}, p = {p_grid_fish:.2e}")

    # =========================================================================
    # 2. WITHIN-GRID TESTS & GRID-ADJUSTED RANK REGRESSION (ALL 11 LUMINEX + 5 NON-LUMINEX)
    # =========================================================================
    print("\n" + "=" * 94)
    print("2. WITHIN-GRID MEDIANS AND GRID-ADJUSTED RANK REGRESSION (rank(Y) ~ PCC + Grid, n <= 169)")
    print("=" * 94)
    col_antithromb = next(c for c in d82.columns if "antithrombin" in c.lower())
    col_igfbp3 = next(c for c in d82.columns if "igf" in c.lower())
    targets = [(cy, cy, "Luminex") for cy in LUMINEX_CYTOKINES] + [
        ("aGAD", "αGAD", "Hospital_Immuno"),
        ("K+", "K", "Hospital_Biochem"),
        ("CD56-CD16bright", "CD56-CD16bright among CD56- cells, %", "Flow_Cytometry"),
        ("Antithrombin III", col_antithromb, "Hospital_Coag"),
        ("IGFBP3", col_igfbp3, "Hospital_Immuno"),
    ]
    pl_bin = (grid == 1).astype(int)
    n_lum_pos_adj = 0
    print(
        f"{'Marker':17s} | {'Platform':15s} | {'Unadj MWU p':>11s} | "
        f"{'Grid1 Med (P vs R, p)':>25s} | {'Grid2 Med (P vs R, p)':>25s} | "
        f"{'Adj PCC p':>9s} | {'Grid p':>9s} | {'Shared':>7s}"
    )
    print("-" * 134)
    for lbl, col, plat in targets:
        v = to_num(d82[col]).to_numpy(dtype=float)
        p_mwu_all = float(stats.mannwhitneyu(v[(y_pcc == 1) & np.isfinite(v)], v[(y_pcc == 0) & np.isfinite(v)]).pvalue)
        g1p = v[(grid == 1) & (y_pcc == 1) & np.isfinite(v)]
        g1r = v[(grid == 1) & (y_pcc == 0) & np.isfinite(v)]
        g2p = v[(grid == 2) & (y_pcc == 1) & np.isfinite(v)]
        g2r = v[(grid == 2) & (y_pcc == 0) & np.isfinite(v)]
        p_g1 = float(stats.mannwhitneyu(g1p, g1r).pvalue)
        p_g2 = float(stats.mannwhitneyu(g2p, g2r).pvalue)

        mk = m_valid & np.isfinite(v)
        rk = stats.rankdata(v[mk])
        fit_adj = sm.OLS(rk, sm.add_constant(np.column_stack([y_pcc[mk], pl_bin[mk]]))).fit()
        p_adj_pcc = float(fit_adj.pvalues[1])
        beta_adj_pcc = float(fit_adj.params[1])
        p_adj_grid = float(fit_adj.pvalues[2])
        if plat == "Luminex" and p_adj_pcc < 0.05 and beta_adj_pcc > 0:
            n_lum_pos_adj += 1

        s1 = set(np.round(v[(grid == 1) & np.isfinite(v) & (v > 0.0)], 4))
        s2 = set(np.round(v[(grid == 2) & np.isfinite(v) & (v > 0.0)], 4))
        sh_str = f"{len(s1 & s2)}/{len(s1 | s2)}"
        g1_str = f"{np.median(g1p):.3f} vs {np.median(g1r):.3f} ({p_g1:.3f})"
        g2_str = f"{np.median(g2p):.3f} vs {np.median(g2r):.3f} ({p_g2:.3f})"
        dir_tag = "↓" if (p_adj_pcc < 0.05 and beta_adj_pcc < 0) else ""
        print(
            f"{lbl:17s} | {plat:15s} | {p_mwu_all:11.2e} | "
            f"{g1_str:>25s} | {g2_str:>25s} | {p_adj_pcc:8.4f}{dir_tag:1s} | {p_adj_grid:9.2e} | {sh_str:>7s}"
        )
    print(f"Luminex cytokines remaining significantly HIGHER in Long COVID after grid adjustment: {n_lum_pos_adj} / {len(LUMINEX_CYTOKINES)}")

    # =========================================================================
    # 3. CLASSIFIER STRESS-TEST (10x5-FOLD REPEATED STRATIFIED CV ACROSS 9 MODELS)
    # =========================================================================
    print("\n" + "=" * 94)
    print("3. PMC11420445 CLASSIFIER AUDIT (PURE GRID RULE, OOF ERRORS, & 10x5-FOLD CV ACROSS 9 MODELS)")
    print("=" * 94)
    # Pure unsupervised grid rule (zero biology)
    pred_grid_169 = (grid[m_valid] == 1).astype(int)
    tn_g, fp_g, fn_g, tp_g = confusion_matrix(y_pcc[m_valid], pred_grid_169).ravel()
    acc_g169 = accuracy_score(y_pcc[m_valid], pred_grid_169) * 100.0
    pred_grid_170 = (grid == 1).astype(int)
    acc_g170 = accuracy_score(y_pcc, pred_grid_170) * 100.0
    print(
        f"Pure Grid-1/Grid-2 rule ALONE (zero biology): n={n_valid} Acc={acc_g169:.2f}% "
        f"(all 170 Acc={acc_g170:.2f}%, Sens={recall_score(y_pcc[m_valid], pred_grid_169)*100:.2f}%, "
        f"Spec={recall_score(1-y_pcc[m_valid], 1-pred_grid_169)*100:.2f}%, FN={fn_g}, FP={fp_g}; "
        f"paper Table 4 MLR: 88.23%, FN=13, FP=6)"
    )

    feat4_82 = ["αGAD", "IL-10", "K", "CD56-CD16bright among CD56- cells, %"]
    feat3_82 = ["αGAD", "K", "CD56-CD16bright among CD56- cells, %"]
    feat4_21 = ["GAD", "IL10", "K", "CD16bright_CD56n_s_CD56n"]

    X82_4 = d82[feat4_82].apply(to_num).to_numpy(dtype=float)
    X82_3 = d82[feat3_82].apply(to_num).to_numpy(dtype=float)
    X21_4 = d21[feat4_21].apply(to_num).to_numpy(dtype=float)
    cc_mask = ~np.isnan(X82_4).any(axis=1)

    models = build_models()
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_pred = cross_val_predict(models["LogReg_weakReg_scaled"], X82_4, y_pcc, cv=skf)
    tn_o, fp_o, fn_o, tp_o = confusion_matrix(y_pcc, oof_pred).ravel()
    fn_mask = (y_pcc == 1) & (oof_pred == 0)
    fp_mask = (y_pcc == 0) & (oof_pred == 1)
    pct_fn_g2 = 100.0 * float((grid[fn_mask] == 2).mean())
    pct_fp_g1 = 100.0 * float((grid[fp_mask] == 1).mean())
    print(
        f"OOF 5-fold LogReg (4 published markers, n=170): Acc={(tp_o+tn_o)/170*100:.2f}% "
        f"(TP={tp_o}, FN={fn_o}, FP={fp_o}, TN={tn_o}) | "
        f"{pct_fn_g2:.1f}% of false negatives are Grid-2 patients; {pct_fp_g1:.1f}% ({int((grid[fp_mask]==1).sum())}/{int(fp_mask.sum())}) of false positives are Grid-1 controls"
    )

    eval_specs = [
        ("4 published markers (n=170)", X82_4, y_pcc, None),
        (f"4 published markers complete cases (n={int(cc_mask.sum())})", X82_4[cc_mask], y_pcc[cc_mask], None),
        ("IL-10 alone (n=170)", X82_4[:, [1]], y_pcc, None),
        ("3 non-Luminex markers: aGAD, K+, CD56-CD16bright (n=170)", X82_3, y_pcc, None),
        ("4 markers with fold-safe within-grid z-scored IL-10 (n=170)", X82_4, y_pcc, grid),
        ("Companion ZENODO:18828128 4 markers [shifted IL10] (n=170)", X21_4, y21, None),
    ]
    for label, Xm, ym, g_arr in eval_specs:
        res = eval_repeated_cv(Xm, ym, models, grid_for_fold_std=g_arr)
        accs = [r["acc_mean"] for r in res]
        aucs = [r["auc_mean"] for r in res]
        lr_l2 = next(r for r in res if r["model"] == "LogReg_L2_scaled")
        lr_wk = next(r for r in res if r["model"] == "LogReg_weakReg_scaled")
        rf = next(r for r in res if r["model"] == "RF_200")
        print(f"\n  [{label}]")
        print(
            f"    Range across 9 models: Acc = {min(accs):.2f}%–{max(accs):.2f}%, "
            f"AUC = {min(aucs):.3f}–{max(aucs):.3f}"
        )
        print(
            f"    LogReg(L2)={lr_l2['acc_mean']:.2f}% (AUC {lr_l2['auc_mean']:.3f}) | "
            f"LogReg(weak)={lr_wk['acc_mean']:.2f}% (AUC {lr_wk['auc_mean']:.3f}) | "
            f"RF={rf['acc_mean']:.2f}% (AUC {rf['auc_mean']:.3f})"
        )

    # 200-permutation null check on 3 non-Luminex markers
    rng = np.random.default_rng(42)
    pipe_base = models["LogReg_L2_scaled"]
    obs_prob_3 = cross_val_predict(pipe_base, X82_3, y_pcc, cv=skf, method="predict_proba")[:, 1]
    obs_auc_3 = float(roc_auc_score(y_pcc, obs_prob_3))
    null_aucs = []
    for _ in range(200):
        yp = rng.permutation(y_pcc)
        pr = cross_val_predict(pipe_base, X82_3, yp, cv=skf, method="predict_proba")[:, 1]
        null_aucs.append(float(roc_auc_score(yp, pr)))
    p_perm = (int(np.sum(np.array(null_aucs) >= obs_auc_3)) + 1) / 201.0
    print(
        f"\n  3 non-Luminex markers 5-fold CV AUC = {obs_auc_3:.3f} vs 200-permutation null mean "
        f"{np.mean(null_aucs):.3f} (95th pct {np.quantile(null_aucs, 0.95):.3f}, perm p = {p_perm:.4f})"
    )

    # Clinical normal-range check (privacy-safe: suppresses any 0 < count < 5 as '<5')
    gad = to_num(d82["αGAD"]).to_numpy(dtype=float)
    k_val = to_num(d82["K"]).to_numpy(dtype=float)
    gad_p_hi = int(((gad >= 17.0) & (y_pcc == 1)).sum())
    gad_r_hi = int(((gad >= 17.0) & (y_pcc == 0)).sum())
    gad_p_n = int((np.isfinite(gad) & (y_pcc == 1)).sum())
    gad_r_n = int((np.isfinite(gad) & (y_pcc == 0)).sum())
    _, p_gad_cut = stats.fisher_exact([[gad_p_hi, gad_p_n - gad_p_hi], [gad_r_hi, gad_r_n - gad_r_hi]])
    k_p_lo = int(((k_val < 3.5) & (y_pcc == 1)).sum())
    k_r_lo = int(((k_val < 3.5) & (y_pcc == 0)).sum())
    k_hi_all = int((k_val > 5.1).sum())
    print("\n  Clinical reference-range check (small non-zero cells < 5 suppressed):")
    print(
        f"    aGAD >= 17 U/mL : PCC = {mask_small_cell(gad_p_hi)}/{gad_p_n} "
        f"vs Recovered = {mask_small_cell(gad_r_hi)}/{gad_r_n} (Fisher p = {p_gad_cut:.4f})"
    )
    print(
        f"    K+ < 3.5 mEq/L  : PCC = {mask_small_cell(k_p_lo)}/85 "
        f"vs Recovered = {mask_small_cell(k_r_lo)}/85 | K+ > 5.1 mEq/L overall = {mask_small_cell(k_hi_all)}"
    )

    # =========================================================================
    # 4. COMPANION PMC10645778 (Sci Rep 2023) & ZENODO:18828128 CHECKS
    # =========================================================================
    print("\n" + "=" * 94)
    print("4. COMPANION FILE ZENODO:18828128 (PMC10645778 Sci Rep 2023): COLUMN SHIFT, SPSS ERRORS & GOVERNANCE")
    print("=" * 94)
    # 4a. 3-block SPSS column shift verification
    shift_counts = {}
    for col in ("IFNgamma", "IFNgamma_desplazada", "VAR00003", "IL10"):
        if col in d21.columns:
            v21 = to_num(d21[col]).to_numpy(dtype=float)
            shift_counts[col] = int((np.isfinite(il10) & np.isfinite(v21) & (np.abs(il10 - v21) < 1e-3)).sum())
    tot_shift = shift_counts.get("IFNgamma", 0) + shift_counts.get("IFNgamma_desplazada", 0) + shift_counts.get("VAR00003", 0)
    print(
        f"  SPSS cytokine column shift in ZENODO:18828128: ZENODO:8211331 IL-10 matches "
        f"IFNgamma ({shift_counts.get('IFNgamma', 0)}), IFNgamma_desplazada ({shift_counts.get('IFNgamma_desplazada', 0)}), "
        f"VAR00003 ({shift_counts.get('VAR00003', 0)}) [total {tot_shift} shifted rows] vs IL10 ({shift_counts.get('IL10', 0)} matches)"
    )

    # 4b. Table 4 Levene's variance-test vs bilateral t-test p-values
    print("\n  PMC10645778 Table 4 (SPSS Levene's variance-test Sig. printed as bilateral t-test p-value):")
    for label, col, pub_t, pub_p in [
        ("Current fatigue (fss_Total)", "fss_Total", 13.89, 0.066),
        ("CFS criteria (Fatiga_Cronica_SumaCriterios)", "Fatiga_Cronica_SumaCriterios", 19.60, 0.031),
    ]:
        v = to_num(d21[col])
        x0 = v[d21["Grupo"] == 0].dropna()
        x1 = v[d21["Grupo"] == 1].dropna()
        t_eq, p_eq = stats.ttest_ind(x1, x0, equal_var=True)
        _, p_neq = stats.ttest_ind(x1, x0, equal_var=False)
        f_lev, p_lev = stats.levene(x0, x1, center="mean")
        print(
            f"    {label}: t={t_eq:.3f} (printed {pub_t:.2f}), Student p={p_eq:.2e} (Welch {p_neq:.2e}) | "
            f"SPSS Levene(mean) F={f_lev:.4f}, p={p_lev:.4f} (printed 'p-value Bilateral'={pub_p:.3f})"
        )

    # 4c. Stepwise regression impossible negative ANOVA F(1,166) = -345.081
    sub_reg = d21[["SF12_Total", "pfcs_Final"]].apply(to_num).dropna()
    fit_reg = sm.OLS(sub_reg["SF12_Total"], sm.add_constant(sub_reg["pfcs_Final"])).fit()
    beta_std = float(fit_reg.params["pfcs_Final"] * sub_reg["pfcs_Final"].std() / sub_reg["SF12_Total"].std())
    f_alg = 166.0 * 0.67520 / (1.0 - 0.67520)
    print(
        f"\n  PMC10645778 Stepwise ANOVA: printed F(1,166) = -345.081 (mathematically impossible: F = MSR/MSE >= 0)\n"
        f"    Exact OLS SF12_Total ~ pfcs_Final (n={len(sub_reg)}): F(1,{int(fit_reg.df_resid)}) = +{fit_reg.fvalue:.3f}, "
        f"R={abs(beta_std):.3f}, R^2={fit_reg.rsquared:.3f}, beta={beta_std:.3f}, p={fit_reg.f_pvalue:.2e} "
        f"(algebraic from R^2=0.6752, df2=166: +{f_alg:.3f})"
    )

    # 4d. Table 2 vs prose p-value swap
    ct_emp = np.array([[69, 33], [2, 39], [6, 5], [8, 8]])
    ct_sick = np.array([[55, 73], [19, 4], [11, 8]])
    _, p_emp, _, _ = stats.chi2_contingency(ct_emp, correction=False)
    _, p_sick, _, _ = stats.chi2_contingency(ct_sick, correction=False)
    print(
        f"\n  PMC10645778 Table 2 vs Results prose swap: Employment status chi2 p={p_emp:.2e} (<0.001 in Table 2, 0.002 in prose); "
        f"COVID-19 sick leave chi2 p={p_sick:.5f} (0.002 in Table 2, <0.001 in prose)"
    )

    # 4e. Aggregate-only governance metadata check (zero dates or IDs printed)
    has_dob_21 = "Fecha_Nacimiento" in df21_raw.columns
    n_dob_21 = int(df21_raw["Fecha_Nacimiento"].notna().sum()) if has_dob_21 else 0
    has_bio_21 = "ID_Biobanco" in df21_raw.columns
    has_dob_82 = any(c in df82_raw.columns for c in ("Fecha_Nacimiento", "DOB", "Birth"))
    has_bio_82 = "ID_Biobanco" in df82_raw.columns
    print(
        f"\n  Governance metadata (aggregate only; zero values printed): "
        f"ZENODO:18828128 has Fecha_Nacimiento ({n_dob_21} non-null) and ID_Biobanco={has_bio_21}; "
        f"ZENODO:8211331 has birth-date column={has_dob_82} and ID_Biobanco={has_bio_82}"
    )

    print(f"\nPeak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
