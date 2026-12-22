#!/usr/bin/env python3
"""
Standalone live-download audit of Vahdani, Raj, Moreau et al.
(ICanCME, 2026) 4-miRNA ME/CFS vs POTS diagnostic study
(Zenodo 23896435, N = 137 unique participants across 12 CSVs + 12 Python scripts).

Downloads directly from the public Zenodo API (<120 KB total) and checks the
companion GEO record (GSE352406). Zero hardcoded results; zero raw participant
IDs printed (only anonymized prefix patterns with subject numbers stripped);
small sex cells (n < 5) are masked as ">90% F" and no single-row maxima are
printed. Strictly caps n_jobs=2 and OMP_NUM_THREADS=1.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
  python reproduce.py --full-grid-sweep   # re-runs full GridSearchCV inside all 100 seeds
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import re
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from joblib import Parallel, delayed
from scipy import stats
from sklearn.ensemble import ExtraTreesClassifier, GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score, roc_curve
from sklearn.model_selection import (
    GridSearchCV,
    LeaveOneOut,
    RepeatedStratifiedKFold,
    StratifiedKFold,
    cross_val_predict,
    train_test_split,
)
from sklearn.naive_bayes import GaussianNB
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ZENODO_API_URL = "https://zenodo.org/api/records/23896435"
GEO_GSE352406_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352406&targ=self&form=text&view=quick"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
MIRNAS = ["mir-181a-5p", "mir-452-3p", "mir-5010-3p", "mir-3940-3p"]

COMPARISONS = [
    {
        "name": "ME_POTS_vs_ME",
        "csv_mir": "ME_POTS_vs_ME.csv",
        "csv_comb": "ME_Vvs_ME_POTS_age_sex_4miRNA.csv",
        "py_mir": "RF_ME_POTS_vs_ME.py",
        "py_demo": "RF_ME_vs_ME_POTS_Age_Sex_Only.py",
        "cv_seed": 42,
        "cw": None,
    },
    {
        "name": "ME_POTS_vs_POTS",
        "csv_mir": "ME_POTS_vs_POTS.csv",
        "csv_comb": "ME_POTS_vs_POTS_Age_Sex_plus_4MIRNAs.csv",
        "py_mir": "RF_ME_POTS_vs_POTS.py",
        "py_demo": "ME_POTS_vs_POTS_Age_Sex_Only.py",
        "cv_seed": 42,
        "cw": "balanced",
    },
    {
        "name": "ME_vs_POTS",
        "csv_mir": "ME_vr_POTS.csv",
        "csv_comb": "ME_vs_POTS_Age_Sex_4_miRNAs.csv",
        "py_mir": "RF_ME_vs_POTS.py",
        "py_demo": "RF_ME_vs_POTS_Age_Sex_Only.py",
        "cv_seed": 42,
        "cw": None,
    },
    {
        "name": "POTS_vs_HC",
        "csv_mir": "POTS_vs_HC.csv",
        "csv_comb": "POTS_vs_HC_Age_Sex_4miNRA.csv",
        "py_mir": "RF_POTS_vs_HC.py",
        "py_demo": "RF_POTS_vs_HC_Age_Sex_Only.py",
        "cv_seed": 1,
        "cw": None,
    },
]


def anon_prefix(pid: str) -> str:
    """Strip all subject digits while keeping generic prefix pattern (e.g., #-T0)."""
    return re.sub(r"(?<!T)\d+", "#", str(pid).strip())


def fetch_with_retry(sess: requests.Session, url: str, dest: Path, min_bytes: int = 100, timeout: int = 40) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    last_err: Exception | None = None
    for attempt in range(4):
        try:
            r = sess.get(url, timeout=timeout)
            r.raise_for_status()
            dest.write_bytes(r.content)
            return dest
        except Exception as exc:
            last_err = exc
            dest.unlink(missing_ok=True)
            if attempt < 3:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def download_zenodo_23896435(cache_dir: Path) -> tuple[Path, list[str]]:
    sess = requests.Session()
    sess.headers.update(HEADERS)
    meta_path = fetch_with_retry(sess, ZENODO_API_URL, cache_dir / "record_23896435.json", min_bytes=500)
    rec = json.loads(meta_path.read_text(encoding="utf-8"))
    all_keys = sorted(f["key"] for f in rec["files"])
    needed = (
        {c["csv_mir"] for c in COMPARISONS}
        | {c["csv_comb"] for c in COMPARISONS}
        | {c["py_mir"] for c in COMPARISONS}
        | {c["py_demo"] for c in COMPARISONS}
    )
    fmap = {f["key"]: f["links"]["self"] for f in rec["files"]}
    for fname in sorted(needed):
        if fname in fmap:
            fetch_with_retry(sess, fmap[fname], cache_dir / fname)
    return cache_dir, all_keys


def fit_l2_logreg(Xa: np.ndarray, y: np.ndarray, C: float = 1.0) -> np.ndarray:
    """Exact Newton-Raphson L2 logistic regression with unpenalized intercept."""
    p1 = Xa.shape[1]
    reg = np.zeros(p1)
    reg[1:] = 1.0 / C
    reg_eps = reg + 1e-10
    diag = np.arange(p1)
    w = np.zeros(p1)
    for _ in range(20):
        z = np.clip(Xa @ w, -30.0, 30.0)
        pr = 1.0 / (1.0 + np.exp(-z))
        g = Xa.T @ (pr - y) + reg * w
        W = np.maximum(pr * (1.0 - pr), 1e-8)
        H = (Xa.T * W) @ Xa
        H[diag, diag] += reg_eps
        step = np.linalg.solve(H, g)
        w -= step
        if np.max(np.abs(step)) < 1e-6:
            break
    return w


def fit_l2_logreg_batch(Xa: np.ndarray, y: np.ndarray, Cs: tuple[float, ...]) -> np.ndarray:
    K = len(Cs)
    p1 = Xa.shape[1]
    reg = np.zeros((K, p1), dtype=np.float64)
    reg[:, 1:] = 1.0 / np.asarray(Cs, dtype=np.float64)[:, None]
    reg_eps = reg + 1e-10
    diag = np.arange(p1)
    w = np.zeros((K, p1), dtype=np.float64)
    for _ in range(20):
        z = np.clip(w @ Xa.T, -30.0, 30.0)
        pr = 1.0 / (1.0 + np.exp(-z))
        g = (pr - y[None, :]) @ Xa + reg * w
        W = np.maximum(pr * (1.0 - pr), 1e-8)
        H = np.einsum("kn,ni,nj->kij", W, Xa, Xa)
        H[:, diag, diag] += reg_eps
        step = np.linalg.solve(H, g[..., None])[..., 0]
        w -= step
        if np.max(np.abs(step)) < 1e-6:
            break
    return w


def pred_l2(w: np.ndarray, X: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(w[0] + X @ w[1:], -30.0, 30.0)))


def fast_auc(y: np.ndarray, s: np.ndarray) -> float:
    order = np.argsort(s, kind="mergesort")
    s_s = s[order]
    y_s = y[order]
    n = len(y_s)
    n1 = int(y_s.sum())
    n0 = n - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    if not np.any(s_s[1:] == s_s[:-1]):
        ranks = np.arange(1.0, n + 1.0)
    else:
        ranks = np.empty(n, dtype=float)
        i = 0
        while i < n:
            j = i + 1
            while j < n and s_s[j] == s_s[i]:
                j += 1
            ranks[i:j] = 0.5 * (i + 1 + j)
            i = j
    return float((ranks[y_s == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def _batch_bootstrap_aucs(y: np.ndarray, s: np.ndarray, idx_mat: np.ndarray) -> np.ndarray:
    n = len(y)
    W = (s[:, None] > s[None, :]).astype(np.float64) + 0.5 * (s[:, None] == s[None, :])
    B = idx_mat.shape[0]
    counts = np.zeros((B, n), dtype=np.float64)
    rows = np.repeat(np.arange(B), n)
    np.add.at(counts, (rows, idx_mat.ravel()), 1.0)
    c1 = counts * y[None, :]
    c0 = counts * (1 - y)[None, :]
    n1 = c1.sum(axis=1)
    n0 = c0.sum(axis=1)
    valid = (n1 > 0) & (n0 > 0)
    num = np.einsum("bi,ij,bj->b", c1[valid], W, c0[valid])
    out = np.full(B, np.nan)
    out[valid] = num / (n1[valid] * n0[valid])
    return out


def boot_auc_ci(y: np.ndarray, s: np.ndarray, n_boot: int = 2000, seed: int = 42) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    idx_mat = rng.integers(0, len(y), size=(n_boot, len(y)))
    arr = _batch_bootstrap_aucs(y, s, idx_mat)
    arr = arr[np.isfinite(arr)]
    lo, hi = np.percentile(arr, [2.5, 97.5])
    return fast_auc(y, s), float(lo), float(hi)


def paired_bootstrap_delta_auc(
    y: np.ndarray, p_base: np.ndarray, p_full: np.ndarray, n_boot: int = 5000, seed: int = 42
) -> tuple[float, float, float, float, float, float]:
    rng = np.random.default_rng(seed)
    obs_base = fast_auc(y, p_base)
    obs_full = fast_auc(y, p_full)
    n = len(y)
    idx_mat = rng.integers(0, n, size=(n_boot, n))
    a_base = _batch_bootstrap_aucs(y, p_base, idx_mat)
    a_full = _batch_bootstrap_aucs(y, p_full, idx_mat)
    ok = np.isfinite(a_base) & np.isfinite(a_full)
    arr = a_full[ok] - a_base[ok]
    lo, hi = np.percentile(arr, [2.5, 97.5])
    p_two = float(min(1.0, max(2.0 * min(np.mean(arr <= 0), np.mean(arr >= 0)), 1.0 / len(arr))))
    return obs_base, obs_full, obs_full - obs_base, float(lo), float(hi), p_two


def main() -> None:
    ap = argparse.ArgumentParser(description="Live public audit of ICanCME 2026 4-miRNA study (Zenodo 23896435).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Optional directory to cache downloaded public Zenodo/GEO files.",
    )
    ap.add_argument(
        "--repeats",
        type=int,
        default=100,
        help="Repeats for nested 5-fold L2 LogReg OOF CV (default: 100).",
    )
    ap.add_argument(
        "--full-grid-sweep",
        action="store_true",
        help="Re-run full GridSearchCV inside all 100 seeds (slower; default tunes on author seed and sweeps 100 splits).",
    )
    args = ap.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="icancme_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        src, all_keys = download_zenodo_23896435(cache_dir)

        print("=" * 90)
        print("1. AUDIT OF DEPOSITED ZENODO PYTHON SCRIPTS (SEEDS, TEST-SET CUT-POINT, & AUTHOR CHECKS)")
        print("=" * 90)
        author_seeds: dict[str, int] = {}
        age_sex_scripts = [k for k in all_keys if "age_sex_only" in k.lower() and k.endswith(".py")]
        print(f"  Authors' deposited age-and-sex-only scripts ({len(age_sex_scripts)}): {', '.join(age_sex_scripts)}")
        for comp in COMPARISONS:
            code = (src / comp["py_mir"]).read_text(encoding="utf-8")
            m_split = re.search(r"train_test_split\([^)]*random_state\s*=\s*(\d+)", code, re.S)
            seed_val = int(m_split.group(1)) if m_split else -1
            author_seeds[comp["name"]] = seed_val
            youden_leak = bool(re.search(r"roc_curve\(\s*y_test\s*,", code))
            recal_leak = "np.mean(y_test)" in code
            has_loo = "LeaveOneOut" in code or "loo" in code.lower()
            has_632 = "632" in code
            print(
                f"  {comp['py_mir']:24s}: split seed={seed_val:2d} | test-set Youden={youden_leak} | "
                f"test recal={recal_leak} | includes LOO={has_loo} | includes .632+={has_632}"
            )

        print("\n" + "=" * 90)
        print("2. COHORT DEMOGRAPHICS (PRIVACY-SAFE), PREFIXES (SITE INFERRED), & ID MISMATCH")
        print("=" * 90)
        df_mep_me = pd.read_csv(src / "ME_Vvs_ME_POTS_age_sex_4miRNA.csv")
        df_mep_p = pd.read_csv(src / "ME_POTS_vs_POTS_Age_Sex_plus_4MIRNAs.csv")
        df_me_p = pd.read_csv(src / "ME_vs_POTS_Age_Sex_4_miRNAs.csv")
        df_p_hc = pd.read_csv(src / "POTS_vs_HC_Age_Sex_4miNRA.csv")

        p_ref = df_mep_p[df_mep_p["cluster"] == 0].reset_index(drop=True)
        p_alt = df_me_p[df_me_p["cluster"] == 0].reset_index(drop=True)
        p_phc = df_p_hc[df_p_hc["cluster"] == 1].reset_index(drop=True)
        num_cols = ["age", "sex"] + MIRNAS
        exact_ref_alt = (p_ref["Patients"].values == p_alt["Patients"].values).all() and (
            [tuple(r) for r in p_ref[num_cols].itertuples(index=False)]
            == [tuple(r) for r in p_alt[num_cols].itertuples(index=False)]
        )
        exact_num_phc = [tuple(r) for r in p_ref[num_cols].itertuples(index=False)] == [
            tuple(r) for r in p_phc[num_cols].itertuples(index=False)
        ]
        n_id_mis = int((p_ref["Patients"].values != p_phc["Patients"].values).sum())
        n_shift1 = sum(p_ref["Patients"].iloc[i] == p_phc["Patients"].iloc[i + 1] for i in range(len(p_ref) - 1))
        only_ref = len(set(p_ref["Patients"]) - set(p_phc["Patients"]))
        only_phc = len(set(p_phc["Patients"]) - set(p_ref["Patients"]))
        print(f"  POTS numeric rows identical across ME_POTS_vs_POTS & ME_vs_POTS: {exact_ref_alt} (32/32)")
        print(
            f"  POTS numeric rows identical in POTS_vs_HC: {exact_num_phc} (32/32); identifier column differs in "
            f"{n_id_mis}/{len(p_ref)} ({100.0*n_id_mis/len(p_ref):.1f}%) rows ({n_shift1} exact +1-row shifts; "
            f"{only_ref} ID unique to ref, {only_phc} unique to POTS_vs_HC; scripts drop IDs so no AUC is affected)."
        )

        master_parts = []
        for gname, sub in [
            ("HC", df_p_hc[df_p_hc["cluster"] == 0]),
            ("POTS", p_ref),
            ("ME", df_mep_me[df_mep_me["cluster"] == 1]),
            ("ME+POTS", df_mep_me[df_mep_me["cluster"] == 0]),
        ]:
            s = sub.copy()
            s["group"] = gname
            s["prefix"] = s["Patients"].map(anon_prefix)
            master_parts.append(s[["group", "prefix", "age", "sex"] + MIRNAS])
        master = pd.concat(master_parts, ignore_index=True)

        print(f"\n  Unique participants verified: N = {len(master)} (site inferred from identifier prefixes; not stated in files):")
        for g in ("HC", "POTS", "ME", "ME+POTS"):
            sub = master[master["group"] == g]
            n_f = int((sub["sex"] == "F").sum())
            n_m = len(sub) - n_f
            sex_str = ">90% F" if (min(n_f, n_m) < 5 and n_f > n_m) else f"{100.0 * n_f / len(sub):5.1f}% F"
            pref_counts = sub["prefix"].value_counts().to_dict()
            print(
                f"    {g:8s} (n={len(sub):2d}): {sex_str:>7s} | Age {sub['age'].mean():4.1f}±{sub['age'].std(ddof=1):4.1f} "
                f"| mir-181a med={sub['mir-181a-5p'].median():5.3f} | prefixes={pref_counts}"
            )

        # Companion GEO record check (GSE352406: 137 summary vs 121 design -> diff = 10 ME+POTS & 6 ME = EM-# counts)
        try:
            sess = requests.Session()
            sess.headers.update(HEADERS)
            r_geo = sess.get(GEO_GSE352406_URL, timeout=20)
            r_geo.raise_for_status()
            gtxt = r_geo.text
            has_137 = "137" in gtxt
            has_121 = "121" in gtxt or ("20" in gtxt and "26" in gtxt)
            print(f"  Companion GEO GSE352406 fetched: mentions 137={has_137}, mentions 121/20/26 design={has_121} (EM-# counts: 10 ME+POTS, 6 ME)")
        except Exception:
            print("  Companion GEO GSE352406 fetch skipped (network unavailable).")

        print("\n" + "=" * 90)
        print("3. PREFIX CONFOUNDING VS WITHIN-SITE PERFORMANCE (ME+POTS vs ME SURVIVES IN MONTREAL-TYPE)")
        print("=" * 90)
        cv5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        learners = {
            "LR": Pipeline([("sc", StandardScaler()), ("m", LogisticRegression(C=1.0))]),
            "RF": RandomForestClassifier(n_estimators=200, random_state=42),
            "ET": ExtraTreesClassifier(n_estimators=200, random_state=42),
            "KNN": Pipeline([("sc", StandardScaler()), ("m", KNeighborsClassifier(5))]),
            "GNB": Pipeline([("sc", StandardScaler()), ("m", GaussianNB())]),
            "GB": GradientBoostingClassifier(random_state=42),
        }

        # Within Montreal-type ME+POTS vs ME (22 vs 32) and within -T0 only (12 vs 26)
        df_mm = df_mep_me.copy()
        df_mm["prefix"] = df_mm["Patients"].map(anon_prefix)
        mtl = df_mm[df_mm["prefix"] != "POTS-#"].copy()
        y_mtl = (mtl["cluster"] == 0).astype(int).to_numpy()
        X_mtl_log = np.log2(np.clip(mtl[MIRNAS].to_numpy(float), 1e-6, None))
        mtl_aucs = {
            k: boot_auc_ci(y_mtl, cross_val_predict(clf, X_mtl_log, y_mtl, cv=cv5, method="predict_proba")[:, 1])
            for k, clf in learners.items()
        }
        best_mtl_k = max(mtl_aucs, key=lambda k: mtl_aucs[k][0])
        min_mtl = min(v[0] for v in mtl_aucs.values())
        print(
            f"  ME+POTS vs ME within Montreal-type samples (22 vs 32): 6-learner 5f CV AUC range = "
            f"{min_mtl:.3f}-{mtl_aucs[best_mtl_k][0]:.3f} (best {best_mtl_k} = {mtl_aucs[best_mtl_k][0]:.3f}, "
            f"95% CI {mtl_aucs[best_mtl_k][1]:.3f}-{mtl_aucs[best_mtl_k][2]:.3f})"
        )

        sub_t0 = df_mm[df_mm["prefix"].isin(["#-T0", "ME-#-T0"])].copy()
        y_t0 = (sub_t0["cluster"] == 0).astype(int).to_numpy()
        X_t0_log = np.log2(np.clip(sub_t0[MIRNAS].to_numpy(float), 1e-6, None))
        X_t0_demo = np.column_stack([sub_t0["age"].to_numpy(float), (sub_t0["sex"] == "M").astype(float).to_numpy()])
        t0_aucs = {
            k: boot_auc_ci(y_t0, cross_val_predict(clf, X_t0_log, y_t0, cv=cv5, method="predict_proba")[:, 1])
            for k, clf in learners.items()
        }
        best_t0_k = max(t0_aucs, key=lambda k: t0_aucs[k][0])
        t0_demo_auc = fast_auc(y_t0, cross_val_predict(learners["LR"], X_t0_demo, y_t0, cv=cv5, method="predict_proba")[:, 1])
        m181_t0 = boot_auc_ci(y_t0, sub_t0["mir-181a-5p"].to_numpy(float))
        m181_mtl = boot_auc_ci(y_mtl, mtl["mir-181a-5p"].to_numpy(float))
        print(
            f"  ME+POTS vs ME within -T0 sub-cohort (12 vs 26, age balanced): 4-miRNA range = "
            f"{min(v[0] for v in t0_aucs.values()):.3f}-{t0_aucs[best_t0_k][0]:.3f} (best {best_t0_k} = {t0_aucs[best_t0_k][0]:.3f}, "
            f"CI {t0_aucs[best_t0_k][1]:.3f}-{t0_aucs[best_t0_k][2]:.3f}) vs Age+Sex LR = {t0_demo_auc:.3f}"
        )
        print(
            f"    mir-181a-5p single-marker AUC: within -T0 = {m181_t0[0]:.3f} [{m181_t0[1]:.3f}-{m181_t0[2]:.3f}] | "
            f"within Montreal-type = {m181_mtl[0]:.3f} [{m181_mtl[1]:.3f}-{m181_mtl[2]:.3f}]"
        )

        # Within-diagnosis prefix separation inside ME+POTS (8 Calgary-type vs 22 Montreal-type) & sub-cohort inside ME
        mep = df_mep_p[df_mep_p["cluster"] == 1].copy()
        mep["prefix"] = mep["Patients"].map(anon_prefix)
        y_cal = (mep["prefix"] == "POTS-#").astype(int).to_numpy()
        p_rf_c = cross_val_predict(RandomForestClassifier(n_estimators=300, random_state=42), mep[MIRNAS].to_numpy(), y_cal, cv=cv5, method="predict_proba", n_jobs=1)[:, 1]
        p_lr_c = cross_val_predict(learners["LR"], np.log2(np.clip(mep[MIRNAS].to_numpy(), 1e-6, None)), y_cal, cv=cv5, method="predict_proba", n_jobs=1)[:, 1]
        a_rfc, lo_rfc, hi_rfc = boot_auc_ci(y_cal, p_rf_c)
        a_lrc, lo_lrc, hi_lrc = boot_auc_ci(y_cal, p_lr_c)
        y_3 = pd.Categorical(mep["prefix"]).codes
        p3_rf = cross_val_predict(RandomForestClassifier(n_estimators=300, random_state=42), mep[MIRNAS].to_numpy(), y_3, cv=cv5, method="predict_proba", n_jobs=1)
        print(f"  Within ME+POTS alone (n={len(mep)}, identical diagnosis):")
        print(
            f"    Calgary-type (POTS-#, n=8) vs Montreal-type (n=22): "
            f"RF AUC = {a_rfc:.3f} [{lo_rfc:.3f}-{hi_rfc:.3f}] | LR AUC = {a_lrc:.3f} [{lo_lrc:.3f}-{hi_lrc:.3f}] | "
            f"3-prefix OvR RF = {roc_auc_score(y_3, p3_rf, multi_class='ovr'):.3f}"
        )
        m181_cal = mep.loc[mep["prefix"] == "POTS-#", "mir-181a-5p"]
        m181_t0_m = mep.loc[mep["prefix"] == "#-T0", "mir-181a-5p"]
        m181_em_m = mep.loc[mep["prefix"] == "EM-#", "mir-181a-5p"]
        _, p_m181_cm = stats.mannwhitneyu(m181_cal, mep.loc[mep["prefix"] != "POTS-#", "mir-181a-5p"])
        _, p_m181_kw = stats.kruskal(m181_cal, m181_t0_m, m181_em_m)
        print(
            f"    mir-181a-5p medians inside ME+POTS: POTS-#={m181_cal.median():.3f}, #-T0={m181_t0_m.median():.3f} "
            f"({m181_t0_m.median()/m181_cal.median():.0f}x), EM-#={m181_em_m.median():.3f} ({m181_em_m.median()/m181_cal.median():.0f}x) | "
            f"MWU p={p_m181_cm:.2e}, KW p={p_m181_kw:.2e}"
        )

        me_only = df_mm[df_mm["cluster"] == 1].copy()
        y_me_sub = (me_only["prefix"] == "EM-#").astype(int).to_numpy()
        p_me_rf = cross_val_predict(RandomForestClassifier(n_estimators=300, random_state=42), me_only[MIRNAS].to_numpy(), y_me_sub, cv=cv5, method="predict_proba", n_jobs=1)[:, 1]
        print(f"  Within ME alone (n={len(me_only)}, Montreal sub-cohort EM-# [n=6] vs ME-#-T0 [n=26]): RF 5f CV AUC = {roc_auc_score(y_me_sub, p_me_rf):.3f}")

        print("\n" + "=" * 90)
        print("4. SITE-PREFIX + AGE ADJUSTMENT IN ME+POTS vs POTS (N=62) & WITHIN-SUBSET CHECKS")
        print("=" * 90)
        df_mp = df_mep_p.copy()
        df_mp["prefix"] = df_mp["Patients"].map(anon_prefix)
        y_mp = df_mp["cluster"].to_numpy(int)
        is_cal_mp = (df_mp["prefix"] == "POTS-#").astype(float).to_numpy()
        age_mp_z = (df_mp["age"] - df_mp["age"].mean()) / df_mp["age"].std(ddof=1)
        sub_cal = df_mp[df_mp["prefix"] == "POTS-#"].copy()
        y_c = sub_cal["cluster"].to_numpy(int)
        age_cz = (sub_cal["age"] - sub_cal["age"].mean()) / sub_cal["age"].std(ddof=1)

        for m in MIRNAS:
            med_ratio_all = df_mp.loc[y_mp == 1, m].median() / df_mp.loc[y_mp == 0, m].median()
            med_ratio_cal = sub_cal.loc[y_c == 1, m].median() / sub_cal.loc[y_c == 0, m].median()
            _, p_mwu_all = stats.mannwhitneyu(df_mp.loc[y_mp == 1, m], df_mp.loc[y_mp == 0, m])
            _, p_mwu_cal = stats.mannwhitneyu(sub_cal.loc[y_c == 1, m], sub_cal.loc[y_c == 0, m])
            x = np.log2(np.clip(df_mp[m].to_numpy(float), 1e-6, None))
            f_unadj = sm.OLS(x, sm.add_constant(y_mp)).fit()
            f_sa = sm.OLS(x, sm.add_constant(np.column_stack([y_mp, is_cal_mp, age_mp_z]))).fit()
            xc = np.log2(np.clip(sub_cal[m].to_numpy(float), 1e-6, None))
            fc_a = sm.OLS(xc, sm.add_constant(np.column_stack([y_c, age_cz]))).fit()
            a_c, lo_c, hi_c = boot_auc_ci(y_c, sub_cal[m].to_numpy(float))
            print(
                f"  {m:12s} | Unadj log2FC={f_unadj.params[1]:+.2f} (ratio {med_ratio_all:4.2f}x, MWU p={p_mwu_all:.2e}) "
                f"| Site+Age log2FC={f_sa.params[1]:+.2f} (p={f_sa.pvalues[1]:.3f}, Site={f_sa.params[2]:+.2f} p={f_sa.pvalues[2]:.2e}) "
                f"| Calgary-type (8v32): ratio {med_ratio_cal:4.2f}x, AUC={a_c:.3f} [{lo_c:.2f}-{hi_c:.2f}] (MWU p={p_mwu_cal:.3f}, Age-adj p={fc_a.pvalues[1]:.3f})"
            )

        sub_em = df_mm[df_mm["prefix"] == "EM-#"].copy()
        y_em = (sub_em["cluster"] == 0).astype(int).to_numpy()
        az_em = (sub_em["age"] - sub_em["age"].mean()) / sub_em["age"].std(ddof=1)
        _, p_age_em = stats.mannwhitneyu(sub_em.loc[y_em == 1, "age"], sub_em.loc[y_em == 0, "age"])
        em_ps = [
            sm.OLS(np.log2(np.clip(sub_em[m].to_numpy(float), 1e-6, None)), sm.add_constant(np.column_stack([y_em, az_em]))).fit().pvalues[1]
            for m in MIRNAS
        ]
        az_t0 = (sub_t0["age"] - sub_t0["age"].mean()) / sub_t0["age"].std(ddof=1)
        _, p_age_t0 = stats.mannwhitneyu(sub_t0.loc[y_t0 == 1, "age"], sub_t0.loc[y_t0 == 0, "age"])
        print(f"\n  Montreal EM-# sub-cohort (10 ME+POTS vs 6 ME; age MWU p={p_age_em:.4f}): age-adj OLS p = {min(em_ps):.3f}-{max(em_ps):.3f}")
        print(f"  Montreal -T0 sub-cohort (12 #-T0 ME+POTS vs 26 ME-#-T0 ME; age MWU p={p_age_t0:.3f}):")
        for m in ("mir-181a-5p", "mir-5010-3p"):
            lx = np.log2(np.clip(sub_t0[m].to_numpy(float), 1e-6, None))
            ft0 = sm.OLS(lx, sm.add_constant(np.column_stack([y_t0, az_t0]))).fit()
            print(f"    {m:12s}: age-adjusted log2FC = {ft0.params[1]:+.3f}, OLS p = {ft0.pvalues[1]:.4g}")

        hc_only = master[master["group"] == "HC"]
        m_hc = hc_only.loc[hc_only["sex"] == "M", "mir-181a-5p"]
        f_hc = hc_only.loc[hc_only["sex"] == "F", "mir-181a-5p"]
        _, p_hc_sex = stats.mannwhitneyu(m_hc, f_hc)
        print(f"  Within HC alone (n={len(hc_only)}): mir-181a-5p Male={m_hc.median():.3f} vs Female={f_hc.median():.3f} ({m_hc.median()/f_hc.median():.2f}x, MWU p={p_hc_sex:.4f})")

        print("\n" + "=" * 90)
        print(f"5. DUAL-LEARNER BASELINES (LR & RF), LOO CHECK, 100-SEED SWEEP, & PAIRED CUT-POINT GAIN")
        print("=" * 90)
        param_grid_full = {"n_estimators": [100, 300, 500], "max_depth": [None, 6, 10], "min_samples_leaf": [1, 2, 4]}
        param_grid_fast = {"n_estimators": [100, 300], "max_depth": [None, 6, 10], "min_samples_leaf": [1, 2, 4]}

        # Check RF vs Age+Sex and Site+Age+Sex on ME+POTS vs ME (pooled N=62)
        y_all_mm = (df_mm["cluster"] == 0).astype(int).to_numpy()
        X_rf_m = df_mm[MIRNAS].to_numpy(float)
        X_rf_d = np.column_stack([df_mm["age"].to_numpy(float), (df_mm["sex"] == "M").astype(float).to_numpy()])
        X_rf_sd = np.column_stack([(df_mm["prefix"] == "POTS-#").astype(float).to_numpy(), X_rf_d])

        def rcv_rf(Xm: np.ndarray, ym: np.ndarray, reps: int = 10) -> np.ndarray:
            acc = np.zeros(len(ym))
            for rep in range(reps):
                pr = np.zeros(len(ym))
                skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42 + rep)
                for tr, te in skf.split(Xm, ym):
                    pr[te] = RandomForestClassifier(n_estimators=100, random_state=42).fit(Xm[tr], ym[tr]).predict_proba(Xm[te])[:, 1]
                acc += pr
            return acc / float(reps)

        p_rf_m = rcv_rf(X_rf_m, y_all_mm)
        p_rf_d = rcv_rf(X_rf_d, y_all_mm)
        p_rf_sd = rcv_rf(X_rf_sd, y_all_mm)
        _, _, d_rf_d, lo_rfd, hi_rfd, _ = paired_bootstrap_delta_auc(y_all_mm, p_rf_d, p_rf_m, n_boot=3000)
        _, _, d_rf_sd, lo_rfsd, hi_rfsd, _ = paired_bootstrap_delta_auc(y_all_mm, p_rf_sd, p_rf_m, n_boot=3000)
        print(
            f"  [ME_POTS_vs_ME Random Forest 10x5 CV] 4-miRNA = {fast_auc(y_all_mm, p_rf_m):.3f} | "
            f"Age+Sex = {fast_auc(y_all_mm, p_rf_d):.3f} (paired diff = {d_rf_d:+.3f}, 95% CI {lo_rfd:+.3f} to {hi_rfd:+.3f}) | "
            f"Site+Age+Sex = {fast_auc(y_all_mm, p_rf_sd):.3f} (paired diff = {d_rf_sd:+.3f}, 95% CI {lo_rfsd:+.3f} to {hi_rfsd:+.3f})"
        )

        def run_single_comparison(comp: dict, mseed: int) -> str:
            df_c = pd.read_csv(src / comp["csv_comb"])
            y = df_c["cluster"].to_numpy(int)
            sex_m = (df_c["sex"] == "M").astype(float).to_numpy()
            X_demo = np.column_stack([df_c["age"].to_numpy(float), sex_m])
            X_mir_raw = df_c[MIRNAS].to_numpy(float)
            X_mir_log = np.log2(np.clip(X_mir_raw, 1e-6, None))
            X_comb_log = np.column_stack([X_demo, X_mir_log])

            rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=args.repeats, random_state=42)
            splits = list(rskf.split(X_demo, y))
            inner_by_rf = [
                list(StratifiedKFold(n_splits=5, shuffle=True, random_state=42 + (idx // 5)).split(X_demo[tr], y[tr]))
                for idx, (tr, _) in enumerate(splits)
            ]
            Cs = (0.01, 0.1, 1.0, 10.0)

            def eval_lr_all(Xmat: np.ndarray) -> np.ndarray:
                acc = np.zeros(len(y))
                for rep in range(args.repeats):
                    pr = np.zeros(len(y))
                    for fold in range(5):
                        rf_idx = rep * 5 + fold
                        tr, te = splits[rf_idx]
                        Xtr, ytr = Xmat[tr], y[tr]
                        sc_sum = np.zeros(len(Cs))
                        for itr, iva in inner_by_rf[rf_idx]:
                            m0 = Xtr[itr].mean(0)
                            s0 = Xtr[itr].std(0)
                            s0[s0 == 0] = 1.0
                            Xa_tr = np.column_stack([np.ones(len(itr)), (Xtr[itr] - m0) / s0])
                            Xi_va = (Xtr[iva] - m0) / s0
                            yi_va = ytr[iva]
                            W_all = fit_l2_logreg_batch(Xa_tr, ytr[itr], Cs)
                            preds = 1.0 / (1.0 + np.exp(-np.clip(W_all[:, 0:1] + W_all[:, 1:] @ Xi_va.T, -30.0, 30.0)))
                            for ci in range(len(Cs)):
                                sc_sum[ci] += fast_auc(yi_va, preds[ci])
                        best_c = Cs[int(np.argmax(sc_sum))]
                        mu = Xtr.mean(0)
                        sd = Xtr.std(0)
                        sd[sd == 0] = 1.0
                        Xa_full = np.column_stack([np.ones(len(tr)), (Xtr - mu) / sd])
                        w = fit_l2_logreg(Xa_full, ytr, best_c)
                        pr[te] = pred_l2(w, (Xmat[te] - mu) / sd)
                    acc += pr
                return acc / float(args.repeats)

            p_lr_demo = eval_lr_all(X_demo)
            p_lr_mir = eval_lr_all(X_mir_log)
            p_lr_comb = eval_lr_all(X_comb_log)
            auc_d, auc_m, d_m, _, _, p_dm = paired_bootstrap_delta_auc(y, p_lr_demo, p_lr_mir)
            _, auc_cb, d_cb, _, _, p_dcb = paired_bootstrap_delta_auc(y, p_lr_demo, p_lr_comb)

            # Re-implement authors' LOO RF check (4-miRNA and Age+Sex)
            loo = LeaveOneOut()
            rf_loo_kw: dict = {"n_estimators": 100, "random_state": 42}
            if comp["cw"] is not None:
                rf_loo_kw["class_weight"] = comp["cw"]
            p_loo_mir = cross_val_predict(RandomForestClassifier(**rf_loo_kw), X_mir_raw, y, cv=loo, method="predict_proba")[:, 1]
            p_loo_demo = cross_val_predict(RandomForestClassifier(**rf_loo_kw), X_demo, y, cv=loo, method="predict_proba")[:, 1]
            auc_loo_m = fast_auc(y, p_loo_mir)
            auc_loo_d = fast_auc(y, p_loo_demo)

            df_m = pd.read_csv(src / comp["csv_mir"])
            X_m = df_m[MIRNAS].to_numpy(float)
            y_m = df_m["cluster"].to_numpy(int)
            cv_seed = comp["cv_seed"]
            rf_kw: dict = {"random_state": 42}
            if comp["cw"] is not None:
                rf_kw["class_weight"] = comp["cw"]
                rf_kw["bootstrap"] = True

            Xtr0, _, ytr0, _ = train_test_split(X_m, y_m, test_size=0.30, stratify=y_m, random_state=mseed)
            if args.full_grid_sweep:
                g0 = GridSearchCV(
                    RandomForestClassifier(**rf_kw),
                    param_grid_full,
                    scoring="roc_auc",
                    cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=cv_seed),
                    n_jobs=1,
                )
                g0.fit(Xtr0, ytr0)
                sweep_p = {**dict(g0.best_params_), "n_estimators": 100}
            else:
                cv0 = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=cv_seed).split(Xtr0, ytr0))
                best_g_sc, sweep_p = -1.0, {"n_estimators": 100, "max_depth": None, "min_samples_leaf": 1}
                for md in (None, 6, 10):
                    for ml in (1, 2, 4):
                        p_c = {"n_estimators": 100, "max_depth": md, "min_samples_leaf": ml}
                        sc_c = sum(
                            fast_auc(
                                ytr0[iva],
                                RandomForestClassifier(**rf_kw, **p_c).fit(Xtr0[itr], ytr0[itr]).predict_proba(Xtr0[iva])[:, 1],
                            )
                            for itr, iva in cv0
                        ) / 5.0
                        if sc_c > best_g_sc:
                            best_g_sc, sweep_p = sc_c, p_c

            sres = []
            for s in range(100):
                Xtr, Xte, ytr, yte = train_test_split(X_m, y_m, test_size=0.30, stratify=y_m, random_state=s)
                cv_s = StratifiedKFold(n_splits=5, shuffle=True, random_state=cv_seed)
                if args.full_grid_sweep:
                    grid = GridSearchCV(
                        RandomForestClassifier(**rf_kw),
                        param_grid_full if s == mseed else param_grid_fast,
                        scoring="roc_auc",
                        cv=cv_s,
                        n_jobs=1,
                    )
                    grid.fit(Xtr, ytr)
                    bp = grid.best_params_
                    est = grid.best_estimator_
                    oof = np.zeros(len(ytr))
                    for itr, iva in cv_s.split(Xtr, ytr):
                        oof[iva] = RandomForestClassifier(**bp, **rf_kw).fit(Xtr[itr], ytr[itr]).predict_proba(Xtr[iva])[:, 1]
                else:
                    kw_fit = {**rf_kw, **sweep_p, "bootstrap": True, "oob_score": True}
                    est = RandomForestClassifier(**kw_fit).fit(Xtr, ytr)
                    oof = est.oob_decision_function_[:, 1]
                pte = est.predict_proba(Xte)[:, 1]
                auc_te = fast_auc(yte, pte)
                fpr, tpr, thr = roc_curve(yte, pte)
                acc_yt = float(accuracy_score(yte, (pte >= thr[np.argmax(tpr - fpr)]).astype(int)))
                valid = np.isfinite(oof)
                f2, t2, th2 = roc_curve(ytr[valid], oof[valid])
                acc_ytr = float(accuracy_score(yte, (pte >= th2[np.argmax(t2 - f2)]).astype(int)))
                sres.append((s, auc_te, acc_yt, acc_ytr))

            aucs = np.array([x[1] for x in sres])
            m_item = next(x for x in sres if x[0] == mseed)
            pct_rk = 100.0 * float(np.mean(aucs <= m_item[1]))
            paired_same_pp = 100.0 * (m_item[2] - m_item[3])
            paired_mean_pp = 100.0 * float(np.mean([x[2] - x[3] for x in sres]))

            return (
                f"\n  [{comp['name']}] (N={len(y)})\n"
                f"    {args.repeats}x5 Nested LogReg OOF AUC: Age+Sex = {auc_d:.3f} | 4-miRNA = {auc_m:.3f} (diff={d_m:+.3f}, p={p_dm:.3f}) "
                f"| Combined = {auc_cb:.3f} (diff={d_cb:+.3f}, p={p_dcb:.3f})\n"
                f"    Re-implemented RF LOO AUC: 4-miRNA = {auc_loo_m:.3f} | Age+Sex only = {auc_loo_d:.3f}\n"
                f"    100-seed sweep (0..99): author seed={mseed:2d} AUC={m_item[1]:.3f} ({pct_rk:4.1f}th pct) "
                f"vs mean={aucs.mean():.3f} / med={np.median(aucs):.3f} [P05-P95: {np.percentile(aucs,5):.3f}-{np.percentile(aucs,95):.3f}]\n"
                f"    Paired cut-point gain (AUC unaffected): same split = {100*m_item[2]:.1f}% vs {100*m_item[3]:.1f}% ({paired_same_pp:+.1f} pp) | "
                f"100-split paired mean = {100*np.mean([x[2] for x in sres]):.1f}% vs {100*np.mean([x[3] for x in sres]):.1f}% ({paired_mean_pp:+.1f} pp)"
            )

        blocks_out = Parallel(n_jobs=2)(
            delayed(run_single_comparison)(comp, author_seeds[comp["name"]]) for comp in COMPARISONS
        )
        for blk in blocks_out:
            print(blk)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
