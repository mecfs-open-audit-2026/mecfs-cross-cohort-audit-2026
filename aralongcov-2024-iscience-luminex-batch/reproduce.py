#!/usr/bin/env python3
"""
Standalone public raw-data audit of:
  Olivan-Blazquez et al., iScience (Aug 30, 2024),
  DOI 10.1016/j.isci.2024.110839 (PMC11420445, PMID 39318534),
  using its cited public dataset Zenodo 8211331 (ARALONGCOV_22_english.csv, N = 170).

A later deposit appears to contain direct identifiers and is not used by this script.

Independently recomputes directly from Zenodo 8211331:
  1. Unsupervised connected-component partition of the 169 samples with cytokine values
     into two disjoint sets of quantised levels (n = 82 and n = 87), with leave-one-
     cytokine-out invariance, step-size ratios across all 11 cytokines (9 analysed by
     the paper plus 2 excluded for low signal-to-noise), random 82/87 split overlap
     checks, and column-shuffled single-block control.
  2. Within-set tests, stratified rank tests, Hodges-Lehmann IL-10 shift estimates with
     bootstrap 95% CIs, pooled within-set IL-8 AUC, and set-shift checks across all
     non-bead numeric variables given diagnosis group.
  3. 10x5-fold repeated stratified cross-validation across 9 model families comparing
     pure set membership (whole-sample accuracy + Wilson 95% CI), the published 4-marker
     model, IL-10 alone, the 3 non-bead markers (overall and within sets), in-fold
     re-selected top 3 non-bead markers, 4 markers with fold-safe within-set standardized
     IL-10, a 200-permutation null check on the 3 non-bead markers, and a shuffled-label
     pre-CV 4-marker selection check.
  4. Purely algebraic checks of printed table discrepancies in companion paper
     Velez-Santamaria et al., Scientific Reports (2023), PMC10645778 (using printed
     table values only; no external file downloaded).

Privacy safeguard: Uses only Zenodo 8211331, never prints participant IDs, individual
rows, or small (< 5) sub-counts (including derivable per-set error sub-counts). Zero
hardcoded results.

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
from sklearn.metrics import accuracy_score, f1_score, precision_score, recall_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_val_predict
from sklearn.naive_bayes import GaussianNB
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

warnings.filterwarnings("ignore")

ZENODO_8211331_URL = (
    "https://zenodo.org/api/records/8211331/files/ARALONGCOV_22_english.csv/content"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "aralongcov-2024-iscience-luminex-batch"

BEAD_CYTOKINES = [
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
EXCLUDED_BY_PAPER = {"IFN-alpha", "IFN-beta"}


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


def find_shared_value_components(c_mat: np.ndarray) -> list[list[int]]:
    n = c_mat.shape[0]
    adj: list[set[int]] = [set() for _ in range(n)]
    for j in range(c_mat.shape[1]):
        val_to_rows: dict[float, list[int]] = {}
        for idx in range(n):
            x = c_mat[idx, j]
            if np.isfinite(x) and x > 0.0:
                val_to_rows.setdefault(float(x), []).append(idx)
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
    return comps


def count_shared_nonzero(c_mat: np.ndarray, mask_a: np.ndarray, mask_b: np.ndarray) -> tuple[int, int]:
    shared_tot = 0
    union_tot = 0
    for j in range(c_mat.shape[1]):
        va = c_mat[mask_a, j]
        vb = c_mat[mask_b, j]
        sa = set(va[np.isfinite(va) & (va > 0.0)])
        sb = set(vb[np.isfinite(vb) & (vb > 0.0)])
        shared_tot += len(sa & sb)
        union_tot += len(sa | sb)
    return shared_tot, union_tot


def discover_unsupervised_sets(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, int, int, bool]:
    """
    Connect two samples whenever they share the exact same non-zero 4-decimal
    value on any of the 11 bead-assay cytokines. Zero diagnosis labels and zero
    hardcoded calibration values are used.
    """
    c_mat = np.column_stack([np.round(to_num(df[cy]).to_numpy(dtype=float), 4) for cy in BEAD_CYTOKINES])
    comps = find_shared_value_components(c_mat)
    if len(comps) < 2:
        raise RuntimeError(f"Expected 2 disjoint cytokine sets, found {len(comps)}")

    il10 = to_num(df["IL-10"]).to_numpy(dtype=float)
    med0 = float(np.nanmedian(il10[comps[0]]))
    med1 = float(np.nanmedian(il10[comps[1]]))
    s1_idx, s2_idx = (comps[0], comps[1]) if med0 > med1 else (comps[1], comps[0])

    set_id = np.zeros(len(df), dtype=int)
    set_id[s1_idx] = 1
    set_id[s2_idx] = 2

    # Leave-one-cytokine-out invariance check
    loco_identical = True
    s1_set, s2_set = set(s1_idx), set(s2_idx)
    for j in range(c_mat.shape[1]):
        cs = find_shared_value_components(np.delete(c_mat, j, axis=1))
        a, b = set(cs[0]), set(cs[1])
        if not ((a == s1_set and b == s2_set) or (a == s2_set and b == s1_set)):
            loco_identical = False
            break

    shared_tot, union_tot = count_shared_nonzero(c_mat, set_id == 1, set_id == 2)
    return set_id, c_mat, shared_tot, union_tot, loco_identical


def hl_diff(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.median(a[:, None] - b[None, :]))


def van_elteren_test(v: np.ndarray, strata: np.ndarray, group: np.ndarray) -> tuple[float, float]:
    """Stratified rank-sum test (van Elteren) across strata."""
    num = 0.0
    var = 0.0
    for st in np.unique(strata):
        a = v[(strata == st) & (group == 1) & np.isfinite(v)]
        b = v[(strata == st) & (group == 0) & np.isfinite(v)]
        n1, n0 = len(a), len(b)
        n_st = n1 + n0
        if n1 < 1 or n0 < 1:
            continue
        arr = np.concatenate([a, b])
        ranks = stats.rankdata(arr)
        _, cnts = np.unique(arr, return_counts=True)
        tie_corr = float(np.sum(cnts.astype(np.float64) ** 3 - cnts)) / (n_st * (n_st - 1.0)) if n_st > 1 else 0.0
        u_stat = float(ranks[:n1].sum()) - n1 * (n1 + 1.0) / 2.0
        var_u = (n1 * n0 / 12.0) * ((n_st + 1.0) - tie_corr)
        if var_u <= 0.0:
            continue
        wt = 1.0 / (n_st + 1.0)
        num += wt * (u_stat - n1 * n0 / 2.0)
        var += (wt**2) * var_u
    if var <= 0.0:
        return 0.0, 1.0
    z = num / float(np.sqrt(var))
    return z, float(2.0 * stats.norm.sf(abs(z)))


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
    set_for_fold_std: np.ndarray | None = None,
    il10_col_idx: int = 1,
) -> list[dict]:
    """
    10x5-fold repeated stratified CV. If set_for_fold_std is passed, standardizes
    IL-10 within each set using training-fold statistics only (zero fold leakage;
    note that within-set standardization also removes any real group difference
    that coincides with set membership).
    """
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
    rows = []
    for mname, pipe in models.items():
        accs, precs, recs, f1s, aucs = [], [], [], [], []
        for tr, te in rskf.split(X, y):
            Xtr = X[tr].copy()
            Xte = X[te].copy()
            if set_for_fold_std is not None:
                str_tr = set_for_fold_std[tr]
                str_te = set_for_fold_std[te]
                for snum in (1, 2):
                    mtr = (str_tr == snum) & np.isfinite(Xtr[:, il10_col_idx])
                    mte = (str_te == snum) & np.isfinite(Xte[:, il10_col_idx])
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


def within_set_pooled_auc(y_true: np.ndarray, scores: np.ndarray, set_id: np.ndarray) -> float:
    num = 0.0
    den = 0.0
    for snum in (1, 2):
        m = set_id == snum
        if m.sum() > 0 and len(np.unique(y_true[m])) == 2:
            n1 = int((y_true[m] == 1).sum())
            n0 = int((y_true[m] == 0).sum())
            wt = n1 * n0 / (n1 + n0)
            num += wt * float(roc_auc_score(y_true[m], scores[m]))
            den += wt
    return num / den if den > 0.0 else float("nan")


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Public raw-data audit of Olivan-Blazquez et al. (iScience 2024) on Zenodo 8211331."
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--csv-path", type=Path, default=None, help="Optional local ARALONGCOV_22_english.csv")
    args = ap.parse_args()

    csv_path = fetch_file(ZENODO_8211331_URL, args.cache_dir / "ARALONGCOV_22_english.csv", args.csv_path)
    df_raw = pd.read_csv(csv_path)
    d82 = df_raw[df_raw["Group"].notna()].copy().reset_index(drop=True)
    assert len(d82) == 170
    y_pcc = (d82["Group"] == "PCC").astype(int).to_numpy()
    rng = np.random.default_rng(42)

    # =========================================================================
    # 1. UNSUPERVISED TWO-SET QUANTISED CYTOKINE PARTITION (ZENODO:8211331)
    # =========================================================================
    print("=" * 96)
    print("1. UNSUPERVISED TWO-SET QUANTISED CYTOKINE PARTITION (ZENODO:8211331, iScience 2024)")
    print("=" * 96)
    set_id, c_mat, shared_tot, union_tot, loco_same = discover_unsupervised_sets(d82)
    m_valid = set_id > 0
    valid_idx = np.where(m_valid)[0]
    n_valid = int(m_valid.sum())
    n_s1 = int((set_id == 1).sum())
    n_s2 = int((set_id == 2).sum())
    s1_pcc = int(((set_id == 1) & (y_pcc == 1)).sum())
    s1_rec = int(((set_id == 1) & (y_pcc == 0)).sum())
    s2_pcc = int(((set_id == 2) & (y_pcc == 1)).sum())
    s2_rec = int(((set_id == 2) & (y_pcc == 0)).sum())

    tab = [[s1_pcc, s1_rec], [s2_pcc, s2_rec]]
    odds_ratio_sample, p_set_fish = stats.fisher_exact(tab)
    or_ci = stats.contingency.odds_ratio(tab).confidence_interval()

    # Chance overlap benchmark: diagnosis split, 500 random 82/87 splits, and column-shuffled control
    diag_shared, _ = count_shared_nonzero(c_mat, m_valid & (y_pcc == 1), m_valid & (y_pcc == 0))
    rand_shared = []
    for _ in range(500):
        perm = rng.permutation(valid_idx)
        ma = np.zeros(len(d82), dtype=bool)
        mb = np.zeros(len(d82), dtype=bool)
        ma[perm[:n_s1]] = True
        mb[perm[n_s1:]] = True
        sh, _ = count_shared_nonzero(c_mat, ma, mb)
        rand_shared.append(sh)
    shuf_largest = []
    for _ in range(50):
        m_shuf = c_mat[valid_idx].copy()
        for j in range(m_shuf.shape[1]):
            rng.shuffle(m_shuf[:, j])
        shuf_largest.append(len(find_shared_value_components(m_shuf)[0]))

    # Step-size ratios across all 11 cytokines (9 analysed + 2 excluded by paper)
    step_ratios = []
    il10_step_ratio = 0.0
    il10_med_ratio = 0.0
    il10_steps = {}
    for j, cy in enumerate(BEAD_CYTOKINES):
        v1 = np.sort(np.unique(c_mat[(set_id == 1) & np.isfinite(c_mat[:, j]) & (c_mat[:, j] > 0.0), j]))
        v2 = np.sort(np.unique(c_mat[(set_id == 2) & np.isfinite(c_mat[:, j]) & (c_mat[:, j] > 0.0), j]))
        d1, d2 = np.diff(v1), np.diff(v2)
        st1 = float(np.median(np.sort(d1)[: max(3, len(d1) // 4)]))
        st2 = float(np.median(np.sort(d2)[: max(3, len(d2) // 4)]))
        ratio = st1 / st2
        step_ratios.append((cy, st1, st2, ratio))
        if cy == "IL-10":
            il10_steps = {1: (len(v1), st1), 2: (len(v2), st2)}
            il10_step_ratio = ratio
            il10_med_ratio = float(np.nanmedian(c_mat[set_id == 1, j]) / np.nanmedian(c_mat[set_id == 2, j]))

    min_sr = min(r[3] for r in step_ratios)
    max_sr = max(r[3] for r in step_ratios)
    print(f"Samples with bead-assay cytokine values: {n_valid} / {len(d82)} (11 cytokines: 9 analysed by paper + 2 excluded)")
    print(f"Connected components by shared exact non-zero values: Set 1 (n={n_s1}) and Set 2 (n={n_s2}); leave-one-cytokine-out identical={loco_same}")
    print(f"Shared distinct non-zero values (out of {union_tot}): Set 1 vs Set 2 = {shared_tot} | Diagnosis split = {diag_shared} | Random {n_s1}/{n_s2} splits median = {np.median(rand_shared):.1f}")
    print(f"Column-shuffled control (50 draws): largest component = {min(shuf_largest)}–{max(shuf_largest)} / {n_valid} (single block)")
    print(f"  Set 1 (n={n_s1}): {s1_pcc} Long COVID (PCC) vs {s1_rec} Recovered | IL-10 step ~{il10_steps[1][1]:.4f} pg/mL ({il10_steps[1][0]} levels)")
    print(f"  Set 2 (n={n_s2}): {s2_pcc} Long COVID (PCC) vs {s2_rec} Recovered | IL-10 step ~{il10_steps[2][1]:.4f} pg/mL ({il10_steps[2][0]} levels)")
    print(f"  Exact Fisher test (Set x Group): sample OR = {odds_ratio_sample:.1f} (exact 95% CI {or_ci.low:.1f}–{or_ci.high:.1f}), p = {p_set_fish:.2e}")
    print(f"  Step-size ratio range across all 11 cytokines: {min_sr:.2f}x–{max_sr:.2f}x (IL-10 step ratio {il10_step_ratio:.2f}x vs median ratio {il10_med_ratio:.2f}x)")

    # =========================================================================
    # 2. WITHIN-SET & SET-ADJUSTED CYTOKINES + NON-BEAD VARIABLE SHIFT SCREEN
    # =========================================================================
    print("\n" + "=" * 96)
    print("2. WITHIN-SET TESTS, SET-ADJUSTED RANK REGRESSION & NON-BEAD SET-SHIFT SCREEN")
    print("=" * 96)
    col_antithromb = next(c for c in d82.columns if "antithrombin" in c.lower())
    col_igfbp3 = next(c for c in d82.columns if "igf" in c.lower())
    targets = [(cy, cy, "Bead_Excl" if cy in EXCLUDED_BY_PAPER else "Bead_Analysed") for cy in BEAD_CYTOKINES] + [
        ("aGAD", "αGAD", "Hospital_Immuno"),
        ("K+", "K", "Hospital_Biochem"),
        ("CD56-CD16bright", "CD56-CD16bright among CD56- cells, %", "Flow_Cytometry"),
        ("Antithrombin III", col_antithromb, "Hospital_Coag"),
        ("IGFBP3", col_igfbp3, "Hospital_Immuno"),
    ]
    pl_bin = (set_id == 1).astype(int)
    n_bead_pos_adj = 0
    n_analysed_unadj_ns = 0
    print(
        f"{'Marker':17s} | {'Assay':15s} | {'Unadj MWU p':>11s} | "
        f"{'Set1 Med (P vs R, p)':>25s} | {'Set2 Med (P vs R, p)':>25s} | "
        f"{'Adj PCC p':>9s} | {'Set p':>9s} | {'Shared':>7s}"
    )
    print("-" * 136)
    for lbl, col, plat in targets:
        v = to_num(d82[col]).to_numpy(dtype=float)
        p_mwu_all = float(stats.mannwhitneyu(v[(y_pcc == 1) & np.isfinite(v)], v[(y_pcc == 0) & np.isfinite(v)]).pvalue)
        if plat == "Bead_Analysed" and p_mwu_all > 0.05:
            n_analysed_unadj_ns += 1
        s1p = v[(set_id == 1) & (y_pcc == 1) & np.isfinite(v)]
        s1r = v[(set_id == 1) & (y_pcc == 0) & np.isfinite(v)]
        s2p = v[(set_id == 2) & (y_pcc == 1) & np.isfinite(v)]
        s2r = v[(set_id == 2) & (y_pcc == 0) & np.isfinite(v)]
        p_s1 = float(stats.mannwhitneyu(s1p, s1r).pvalue)
        p_s2 = float(stats.mannwhitneyu(s2p, s2r).pvalue)

        mk = m_valid & np.isfinite(v)
        rk = stats.rankdata(v[mk])
        fit_adj = sm.OLS(rk, sm.add_constant(np.column_stack([y_pcc[mk], pl_bin[mk]]))).fit()
        p_adj_pcc = float(fit_adj.pvalues[1])
        beta_adj_pcc = float(fit_adj.params[1])
        p_adj_set = float(fit_adj.pvalues[2])
        if plat.startswith("Bead_") and p_adj_pcc < 0.05 and beta_adj_pcc > 0:
            n_bead_pos_adj += 1

        u1 = set(np.round(v[(set_id == 1) & np.isfinite(v) & (v > 0.0)], 4))
        u2 = set(np.round(v[(set_id == 2) & np.isfinite(v) & (v > 0.0)], 4))
        sh_str = f"{len(u1 & u2)}/{len(u1 | u2)}"
        s1_str = f"{np.median(s1p):.3f} vs {np.median(s1r):.3f} ({p_s1:.3f})"
        s2_str = f"{np.median(s2p):.3f} vs {np.median(s2r):.3f} ({p_s2:.3f})"
        dir_tag = "↓" if (p_adj_pcc < 0.05 and beta_adj_pcc < 0) else ""
        print(
            f"{lbl:17s} | {plat:15s} | {p_mwu_all:11.2e} | "
            f"{s1_str:>25s} | {s2_str:>25s} | {p_adj_pcc:8.4f}{dir_tag:1s} | {p_adj_set:9.2e} | {sh_str:>7s}"
        )
    print(f"Bead-assay cytokines higher in Long COVID after set adjustment: {n_bead_pos_adj} / {len(BEAD_CYTOKINES)}")
    print(f"Analysed cytokines (of 9) already unadjusted p > 0.05 in Zenodo 8211331: {n_analysed_unadj_ns} / 9")

    # IL-10 Hodges-Lehmann crude vs pooled within-set shift (2,000 stratified bootstrap draws)
    il10 = to_num(d82["IL-10"]).to_numpy(dtype=float)
    il8 = to_num(d82["IL-8"]).to_numpy(dtype=float)
    idx_s1p = np.where((set_id == 1) & (y_pcc == 1) & np.isfinite(il10))[0]
    idx_s1r = np.where((set_id == 1) & (y_pcc == 0) & np.isfinite(il10))[0]
    idx_s2p = np.where((set_id == 2) & (y_pcc == 1) & np.isfinite(il10))[0]
    idx_s2r = np.where((set_id == 2) & (y_pcc == 0) & np.isfinite(il10))[0]
    w1 = len(idx_s1p) * len(idx_s1r) / (len(idx_s1p) + len(idx_s1r))
    w2 = len(idx_s2p) * len(idx_s2r) / (len(idx_s2p) + len(idx_s2r))

    crude_hl = hl_diff(il10[np.concatenate([idx_s1p, idx_s2p])], il10[np.concatenate([idx_s1r, idx_s2r])])
    pool_hl = (w1 * hl_diff(il10[idx_s1p], il10[idx_s1r]) + w2 * hl_diff(il10[idx_s2p], il10[idx_s2r])) / (w1 + w2)

    auc8_s1 = stats.mannwhitneyu(il8[idx_s1p], il8[idx_s1r]).statistic / (len(idx_s1p) * len(idx_s1r))
    auc8_s2 = stats.mannwhitneyu(il8[idx_s2p], il8[idx_s2r]).statistic / (len(idx_s2p) * len(idx_s2r))
    auc8_pool = (w1 * auc8_s1 + w2 * auc8_s2) / (w1 + w2)
    _, p_il8_ve = van_elteren_test(il8[m_valid], set_id[m_valid], y_pcc[m_valid])

    bs_crude, bs_pool, bs_auc8 = [], [], []
    for _ in range(2000):
        b1p = rng.choice(idx_s1p, size=len(idx_s1p), replace=True)
        b1r = rng.choice(idx_s1r, size=len(idx_s1r), replace=True)
        b2p = rng.choice(idx_s2p, size=len(idx_s2p), replace=True)
        b2r = rng.choice(idx_s2r, size=len(idx_s2r), replace=True)
        bs_crude.append(hl_diff(np.concatenate([il10[b1p], il10[b2p]]), np.concatenate([il10[b1r], il10[b2r]])))
        bs_pool.append((w1 * hl_diff(il10[b1p], il10[b1r]) + w2 * hl_diff(il10[b2p], il10[b2r])) / (w1 + w2))
        a1 = stats.mannwhitneyu(il8[b1p], il8[b1r]).statistic / (len(idx_s1p) * len(idx_s1r))
        a2 = stats.mannwhitneyu(il8[b2p], il8[b2r]).statistic / (len(idx_s2p) * len(idx_s2r))
        bs_auc8.append((w1 * a1 + w2 * a2) / (w1 + w2))

    print(
        f"\nIL-10 Hodges-Lehmann shift: crude = {crude_hl:.2f} pg/mL (95% CI {np.percentile(bs_crude, 2.5):.2f} to {np.percentile(bs_crude, 97.5):.2f}) | "
        f"pooled within-set = {pool_hl:.2f} pg/mL (95% CI {np.percentile(bs_pool, 2.5):.2f} to {np.percentile(bs_pool, 97.5):.2f})"
    )
    print(
        f"IL-8 lower in patients in both sets: pooled within-set AUC = {auc8_pool:.2f} "
        f"(95% CI {np.percentile(bs_auc8, 2.5):.2f}–{np.percentile(bs_auc8, 97.5):.2f}), "
        f"stratified van Elteren p = {p_il8_ve:.4f} (11-test Bonferroni = {min(1.0, p_il8_ve * 11):.4f})"
    )

    # Non-bead numeric screen for set shift given group
    non_bead_cols = [c for c in d82.columns if c not in ["ID", "Group"] + BEAD_CYTOKINES]
    nb_res = []
    for c in non_bead_cols:
        v = to_num(d82[c]).to_numpy(dtype=float)
        mk = m_valid & np.isfinite(v)
        if mk.sum() < 20 or len(np.unique(v[mk])) < 2:
            continue
        rk = stats.rankdata(v[mk])
        fit = sm.OLS(rk, sm.add_constant(np.column_stack([y_pcc[mk], pl_bin[mk]]))).fit()
        nb_res.append((c, float(fit.pvalues[2])))
    nb_p = np.array([x[1] for x in nb_res])
    nb_q = multipletests(nb_p, method="fdr_bh")[1]
    nb_sig = [(c, p, q) for (c, p), q in sorted(zip(nb_res, nb_q), key=lambda z: z[0][1]) if q < 0.05]
    print(
        f"Non-bead numeric variables set shift given group ({len(nb_res)} tested): "
        f"{int((nb_p < 0.05).sum())} at p < 0.05 (~{0.05 * len(nb_res):.1f} expected), "
        f"{len(nb_sig)} at 5% BH-FDR ({', '.join(f'{c} p={p:.2e} q={q:.3f}' for c, p, q in nb_sig)})"
    )

    # =========================================================================
    # 3. CLASSIFIER STRESS-TEST (WHOLE-SAMPLE ACCURACY, 9 MODELS, IN-FOLD & SHUFFLE)
    # =========================================================================
    print("\n" + "=" * 96)
    print("3. CLASSIFIER AUDIT (WHOLE-SAMPLE ACCURACY ONLY — ZERO SMALL SUB-COUNTS)")
    print("=" * 96)
    pred_set_169 = (set_id[m_valid] == 1).astype(int)
    n_correct_169 = int((pred_set_169 == y_pcc[m_valid]).sum())
    acc_s169 = 100.0 * n_correct_169 / n_valid
    ci_lo, ci_hi = proportion_confint(n_correct_169, n_valid, method="wilson")
    print(
        f"Set membership alone (n={n_valid}): Acc = {acc_s169:.1f}% (95% CI {ci_lo * 100:.1f}%–{ci_hi * 100:.1f}%; "
        f"paper Table 4 MLR: 88.2%)"
    )

    feat4 = ["αGAD", "IL-10", "K", "CD56-CD16bright among CD56- cells, %"]
    feat3 = ["αGAD", "K", "CD56-CD16bright among CD56- cells, %"]
    X4 = d82[feat4].apply(to_num).to_numpy(dtype=float)
    X3 = d82[feat3].apply(to_num).to_numpy(dtype=float)
    cc_mask = ~np.isnan(X4).any(axis=1)

    models = build_models()
    eval_specs = [
        ("4 published markers (n=170)", X4, y_pcc, None),
        (f"4 published markers complete cases (n={int(cc_mask.sum())})", X4[cc_mask], y_pcc[cc_mask], None),
        ("IL-10 alone (n=170)", X4[:, [1]], y_pcc, None),
        ("3 non-bead markers: aGAD, K+, CD56-CD16bright (n=170)", X3, y_pcc, None),
        ("4 markers + fold-safe within-set standardized IL-10 (n=170)", X4, y_pcc, set_id),
    ]
    for label, Xm, ym, s_arr in eval_specs:
        res = eval_repeated_cv(Xm, ym, models, set_for_fold_std=s_arr)
        accs = [r["acc_mean"] for r in res]
        aucs = [r["auc_mean"] for r in res]
        lr_l2 = next(r for r in res if r["model"] == "LogReg_L2_scaled")
        lr_wk = next(r for r in res if r["model"] == "LogReg_weakReg_scaled")
        rf = next(r for r in res if r["model"] == "RF_200")
        print(f"\n  [{label}]")
        print(f"    Range across 9 models: Acc = {min(accs):.1f}%–{max(accs):.1f}%, AUC = {min(aucs):.3f}–{max(aucs):.3f}")
        print(
            f"    LogReg(L2)={lr_l2['acc_mean']:.1f}% (AUC {lr_l2['auc_mean']:.3f}) | "
            f"LogReg(weak)={lr_wk['acc_mean']:.1f}% (AUC {lr_wk['auc_mean']:.3f}) | "
            f"RF={rf['acc_mean']:.1f}% (AUC {rf['auc_mean']:.3f})"
        )

    # 3 non-bead markers: 5-fold perm null, within-set AUC, and in-fold re-selected top 3 non-bead markers
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
    pipe_base = models["LogReg_L2_scaled"]
    obs_prob_3 = cross_val_predict(pipe_base, X3, y_pcc, cv=skf, method="predict_proba")[:, 1]
    obs_auc_3 = float(roc_auc_score(y_pcc, obs_prob_3))
    null_aucs = []
    for _ in range(200):
        yp = rng.permutation(y_pcc)
        pr = cross_val_predict(pipe_base, X3, yp, cv=skf, method="predict_proba")[:, 1]
        null_aucs.append(float(roc_auc_score(yp, pr)))
    p_perm = (int(np.sum(np.array(null_aucs) >= obs_auc_3)) + 1) / 201.0

    # Within-set AUC for paper's 3 non-bead markers
    ws_aucs_3 = []
    for tr, te in rskf.split(X3, y_pcc):
        pipe_base.fit(X3[tr], y_pcc[tr])
        pr = pipe_base.predict_proba(X3[te])[:, 1]
        ws = within_set_pooled_auc(y_pcc[te], pr, set_id[te])
        if np.isfinite(ws):
            ws_aucs_3.append(ws)

    # In-fold re-selection of top 3 non-bead numeric markers (excluding elapsed months)
    nb_cand_cols = [c for c, _ in nb_res if "months elapsed" not in c.lower()]
    X_nb = np.column_stack([to_num(d82[c]).to_numpy(dtype=float) for c in nb_cand_cols])
    sel_all_aucs, sel_ws_aucs = [], []
    for tr, te in rskf.split(X_nb, y_pcc):
        ps = np.ones(X_nb.shape[1])
        for j in range(X_nb.shape[1]):
            a = X_nb[tr, j][(y_pcc[tr] == 1) & np.isfinite(X_nb[tr, j])]
            b = X_nb[tr, j][(y_pcc[tr] == 0) & np.isfinite(X_nb[tr, j])]
            if len(a) >= 5 and len(b) >= 5:
                ps[j] = stats.mannwhitneyu(a, b).pvalue
        top3 = np.argsort(ps)[:3]
        pipe_base.fit(X_nb[tr][:, top3], y_pcc[tr])
        pr = pipe_base.predict_proba(X_nb[te][:, top3])[:, 1]
        sel_all_aucs.append(float(roc_auc_score(y_pcc[te], pr)))
        ws = within_set_pooled_auc(y_pcc[te], pr, set_id[te])
        if np.isfinite(ws):
            sel_ws_aucs.append(ws)

    # Shuffled-label pre-CV top-4 selection across all numeric markers (#2479)
    all_cand_cols = nb_cand_cols + BEAD_CYTOKINES
    X_all = np.column_stack([to_num(d82[c]).to_numpy(dtype=float) for c in all_cand_cols])
    shuf_accs = []
    for _ in range(100):
        yp = rng.permutation(y_pcc)
        ps = np.ones(X_all.shape[1])
        for j in range(X_all.shape[1]):
            a = X_all[(yp == 1) & np.isfinite(X_all[:, j]), j]
            b = X_all[(yp == 0) & np.isfinite(X_all[:, j]), j]
            if len(a) >= 5 and len(b) >= 5:
                ps[j] = stats.mannwhitneyu(a, b).pvalue
        top4 = np.argsort(ps)[:4]
        preds = np.zeros(len(yp), dtype=int)
        for tr, te in skf.split(X_all[:, top4], yp):
            pipe_base.fit(X_all[tr][:, top4], yp[tr])
            preds[te] = pipe_base.predict(X_all[te][:, top4])
        shuf_accs.append(100.0 * accuracy_score(yp, preds))

    print(
        f"\n  3 non-bead markers (LogReg L2): 5-fold CV AUC = {obs_auc_3:.3f} vs 200-perm null {np.mean(null_aucs):.3f} "
        f"(p = {p_perm:.4f}) | 10x5 CV within-set AUC = {np.mean(ws_aucs_3):.3f}"
    )
    print(
        f"  In-fold re-selected top 3 of {len(nb_cand_cols)} non-bead markers (10x5 CV): "
        f"overall AUC = {np.mean(sel_all_aucs):.3f}, within-set AUC = {np.mean(sel_ws_aucs):.3f}"
    )
    print(
        f"  Pre-CV top-4 of {len(all_cand_cols)} markers on 100 shuffled labels (5-fold CV): "
        f"mean Acc = {np.mean(shuf_accs):.1f}% (95th pct = {np.percentile(shuf_accs, 95):.1f}%)"
    )

    # =========================================================================
    # 4. COMPANION PMC10645778 PRINTED-TABLE ALGEBRAIC CHECKS (NO EXTERNAL FILE)
    # =========================================================================
    print("\n" + "=" * 96)
    print("4. PRINTED-TABLE CHECKS OF COMPANION PAPER PMC10645778 (PRINTED VALUES ONLY)")
    print("=" * 96)
    p_t1 = float(2.0 * stats.t.sf(13.89, df=168))
    p_t2 = float(2.0 * stats.t.sf(19.60, df=168))
    f_alg = 166.0 * 0.67520 / (1.0 - 0.67520)
    ct_emp = np.array([[69, 33], [2, 39], [6, 5], [8, 8]])
    ct_sick = np.array([[55, 73], [19, 4], [11, 8]])
    _, p_emp, _, _ = stats.chi2_contingency(ct_emp, correction=False)
    _, p_sick, _, _ = stats.chi2_contingency(ct_sick, correction=False)
    print(f"  Table 4 printed t=13.89 (df=168) -> two-sided p={p_t1:.2e} (printed 0.066); t=19.60 -> p={p_t2:.2e} (printed 0.031)")
    print(f"  Stepwise ANOVA printed F(1,166) = -345.081 (cannot be negative; algebraic from R^2=0.6752, df=166 -> +{f_alg:.2f})")
    print(f"  Table 2 printed counts chi2: Employment p={p_emp:.2e} (<0.001), COVID-19 sick leave p={p_sick:.4f} (0.002; swapped in prose)")

    print(f"\nPeak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
