#!/usr/bin/env python3
"""
Standalone public raw-data and code audit of Yagin, Korkmaz, Colak, Alzakari,
Alkhalifa, Al-Hashem & Aghaei, International Journal of Molecular Sciences
(Jun 30, 2026; DOI 10.3390/ijms27135920; PMC13362375).

Public data (downloaded live):
  - PMC13362375 JATS XML full text (Table 2 performance metrics and disclosures).
  - MDPI supplementary PDF (ijms-27-05920-s001.zip -> Table S1: 22 metabolites).
  - Authors' GitHub repository (github.com/drhilal/ME-CFS-study: code.py).
  - Source Columbia/Che et al. (2022) Metabolomics Workbench cohort on the
    identical N = 197 plasma samples (106 ME/CFS, 91 healthy controls):
    ST002000 (GC-TOF MS primary metabolites), ST002001 (oxylipins),
    ST002002 (complex lipids), and ST002003 (biogenic amines).

Recomputes live:
  1. Exact 22/22 Table S1 parity (medians and two-sided Mann-Whitney U p-values)
     against ST002000 alone, plus univariate BH-FDR across ST002000 and all 4
     panels (0/884 known and 0/1,063 total features pass 5% FDR), and stark
     single-panel provenance (ST002002 holds 58/83 nominal hits and 17/20 top
     hits, yet 22/22 Table S1 features come exclusively from ST002000).
  2. Mathematical audit of Table 2's 95% confidence intervals: 11 of 12 non-AUC
     intervals match single-confusion-matrix N = 197 Wald (Accuracy & F1) and
     n = 106 / 91 Clopper-Pearson (Sensitivity & Specificity) binomial CIs to
     0.000, contradicting the stated 50-repeat percentile method in code.py.
  3. Live code audit of github.com/drhilal/ME-CFS-study/code.py: missing
     'df.xlsx', unconditional ValueError crash in figure2_pr (label_binarize
     returns shape (N, 1) for binary labels), missing feature_names causing
     cross-fold 'feature_0000' index scrambling, log2(X + 1) vs Methods half-min
     mismatch, and binary MLPClassifier Pareto degeneracy (Spearman rho = 1.0,
     max front size = 1).
  4. Leak-free 50-repeat 80/20 stratified hold-out benchmarks on ST002000 and
     all 4 panels combined (XGBoost, LightGBM, HistGradientBoostingClassifier
     depth 1 & depth 2 as additive/pairwise surrogates because InterpretML is
     not installed, L2 logistic regression, and Random Forest), plus Table S1
     cherry-picked and leaky pre-split PRNN diagnostics and top-8 pairwise
     interaction tests.
  5. Exact noncentral-t MDE80 power for N = 197 (106 vs 91).

Privacy & scope: Zero Metabolomics Workbench sample IDs and zero Table 1
small-cell (< 5) control counts are printed. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python yagin-2026-ijms-mecfs-ebm-ml/reproduce.py
  OMP_NUM_THREADS=1 python yagin-2026-ijms-mecfs-ebm-ml/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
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
import pandas as pd
import pdfplumber
import statsmodels.api as sm
from scipy import optimize, stats
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, precision_recall_curve, recall_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import MinMaxScaler, StandardScaler, label_binarize
from sklearn.svm import SVC

try:
    from lightgbm import LGBMClassifier
except ImportError:
    LGBMClassifier = None
try:
    from xgboost import XGBClassifier
except ImportError:
    XGBClassifier = None

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "yagin-2026-ijms-mecfs-ebm-ml"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13362375.1/PMC13362375.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=13362375&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13362375/fullTextXML",
]
ZIP_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13362375.1/ijms-27-05920-s001.zip",
    "https://www.mdpi.com/1422-0067/27/13/5920/s1",
]
CODE_URLS = [
    "https://raw.githubusercontent.com/drhilal/ME-CFS-study/main/code.py",
]
MW_STUDIES = [
    ("ST002000", "PM_GCTOF"),
    ("ST002001", "Oxylipins"),
    ("ST002002", "ComplexLipids"),
    ("ST002003", "BiogenicAmines"),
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


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 200:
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


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg_raw = float(stats.nct.cdf(-tc, df, nc))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def is_known_metabolite(name: str) -> bool:
    s = name.strip()
    if re.fullmatch(r"\d+", s):
        return False
    low = s.lower()
    return not (low.startswith("unknown") or low.startswith("unidentified") or "istd" in low)


def load_mw_panel(json_path: Path) -> tuple[pd.DataFrame, np.ndarray]:
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    raw = payload[0] if isinstance(payload, list) else payload
    subj = raw["SUBJECT_SAMPLE_FACTORS"]
    sample_ids = [s["Sample ID"] for s in subj]
    labels = np.array([1 if s["Factors"].get("treatment", "").lower() == "case" else 0 for s in subj], dtype=int)
    rows = raw["MS_METABOLITE_DATA"]["Data"]
    names, mat = [], []
    for r in rows:
        names.append(str(r["Metabolite"]).strip())
        vals = []
        for sid in sample_ids:
            v = r.get(sid, None)
            if v is None or v == "" or str(v).lower() in ("na", "nan", "null", "n/a", "-"):
                vals.append(np.nan)
            else:
                vals.append(float(v))
        mat.append(vals)
    # Keep internal index only for panel alignment; never print sample IDs
    df = pd.DataFrame(np.array(mat, dtype=np.float64).T, index=sample_ids, columns=names)
    return df, labels


def parse_table_s1(pdf_path: Path) -> list[tuple[str, float, float, float, float, float, float, float]]:
    """Parse Supplementary Table S1 (22 metabolites) directly from MDPI PDF."""
    rows_out = []
    with pdfplumber.open(pdf_path) as pdf:
        tbl = pdf.pages[0].extract_tables()[0]
    num_pat = re.compile(r"(\d+(?:\.\d+)?)\s*\(\s*(\d+(?:\.\d+)?)\s*[–\-]\s*(\d+(?:\.\d+)?)\s*\)")
    for raw_row in tbl[1:]:
        name = re.sub(r"\s+", " ", raw_row[0] or "").strip()
        m_me = num_pat.search(re.sub(r"\s+", " ", raw_row[1] or ""))
        m_hc = num_pat.search(re.sub(r"\s+", " ", raw_row[2] or ""))
        p_s = re.sub(r"[^\d.]", "", raw_row[5] or "")
        if name and m_me and m_hc and p_s:
            rows_out.append((
                name,
                float(m_me.group(1)), float(m_me.group(2)), float(m_me.group(3)),
                float(m_hc.group(1)), float(m_hc.group(2)), float(m_hc.group(3)),
                float(p_s),
            ))
    return rows_out


def is_pareto_efficient(costs: np.ndarray) -> np.ndarray:
    is_eff = np.arange(costs.shape[0])
    n_pts = costs.shape[0]
    i = 0
    while i < len(costs):
        nondom = np.any(costs > costs[i], axis=1)
        nondom[i] = True
        is_eff = is_eff[nondom]
        costs = costs[nondom]
        i = int(np.sum(nondom[:i])) + 1
    mask = np.zeros(n_pts, dtype=bool)
    mask[is_eff] = True
    return mask


def pnn_feature_selection_exact(X_train: np.ndarray, y_train: np.ndarray, p: float, feat_names: list[str], diag: list | None = None) -> list[str]:
    mlp = MLPClassifier(
        hidden_layer_sizes=(64, 32), activation="relu", solver="adam",
        max_iter=100, early_stopping=True, n_iter_no_change=10, random_state=42,
    )
    mlp.fit(X_train, y_train)
    W = mlp.coefs_[0]
    for w in mlp.coefs_[1:]:
        W = W @ w
    P_W = np.abs(W)
    P_W_norm = MinMaxScaler().fit_transform(P_W)
    Obj_max = P_W_norm.max(axis=1)
    P_W_rank = P_W_norm.copy()
    for j in range(P_W_norm.shape[1]):
        idx = np.argsort(-P_W_norm[:, j])
        P_W_rank[:, j] = np.argsort(idx) + 1
    Obj_rank_max = (1.0 / P_W_rank).max(axis=1)

    if diag is not None or P_W.shape[1] > 1:
        Obj = np.column_stack([Obj_max, Obj_rank_max])
        rem = Obj.copy()
        rem_g = list(feat_names)
        fronts = []
        while len(rem) > 0:
            m = is_pareto_efficient(rem)
            fronts.append([g for g, fl in zip(rem_g, m) if fl])
            rem_g = [g for g, fl in zip(rem_g, m) if not fl]
            rem = rem[~m]
        n_take = max(1, int(len(fronts) * p))
        sel = []
        for k in range(n_take):
            sel.extend(fronts[k])
        if diag is not None:
            rho = float(stats.spearmanr(Obj_max, Obj_rank_max)[0])
            fast_ord = [feat_names[i] for i in np.argsort(-Obj_max, kind="mergesort")[: max(1, int(len(feat_names) * p))]]
            diag.append({
                "W_shape": P_W.shape,
                "spearman_obj1_obj2": rho,
                "n_fronts": len(fronts),
                "max_front_size": max(len(f) for f in fronts),
                "exact_1d_sort_match": sel == fast_ord,
            })
        return sel

    # When W has 1 column (binary MLPClassifier), Obj_max and 1/rank are strictly
    # monotonic (verified on fold 0 above), so each Pareto front has size 1.
    order = np.argsort(-Obj_max, kind="mergesort")
    n_take = max(1, int(len(feat_names) * p))
    return [feat_names[i] for i in order[:n_take]]


def run_prnn_exact(X_scaled: np.ndarray, y: np.ndarray, feat_names: list[str], p: float = 0.5, diag: list | None = None) -> np.ndarray:
    n_orig = X_scaled.shape[1]
    skf_splits = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=111).split(X_scaled, y))
    curr = np.arange(n_orig, dtype=int)
    p_curr = p
    best_acc = 0.0
    best_idx = None
    for depth in range(20):
        n_curr = len(curr)
        if p_curr < 0.9:
            p_curr = 0.5 + (math.tan((9 * math.pi / 40) * (1 - (n_curr / n_orig)))) / 2
        curr_names = [feat_names[i] for i in curr]
        sel_names = pnn_feature_selection_exact(
            X_scaled[:, curr], y, p_curr, curr_names,
            diag=diag if depth == 0 else None,
        )
        if not sel_names:
            break
        n2i = {feat_names[i]: i for i in curr}
        curr = np.array([n2i[g] for g in sel_names], dtype=int)
        if len(curr) < 200:
            Xc = X_scaled[:, curr]
            accs = []
            for tr, te in skf_splits:
                svm = SVC(random_state=42)
                svm.fit(Xc[tr], y[tr])
                accs.append(accuracy_score(y[te], svm.predict(Xc[te])))
            mean_acc = float(np.mean(accs))
            if mean_acc > best_acc:
                best_acc = mean_acc
                best_idx = curr.copy()
        if len(curr) <= 10:
            break
    return best_idx if best_idx is not None else curr


def impute_train_test(X_tr_raw: np.ndarray, X_te_raw: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    X_tr = X_tr_raw.copy()
    X_te = X_te_raw.copy()
    for j in range(X_tr.shape[1]):
        col = X_tr[:, j]
        pos = col[np.isfinite(col) & (col > 0)]
        fill = 0.5 * float(pos.min()) if pos.size > 0 else 1e-6
        X_tr[(~np.isfinite(col)) | (col <= 0), j] = fill
        col_te = X_te[:, j]
        X_te[(~np.isfinite(col_te)) | (col_te <= 0), j] = fill
    return X_tr, X_te


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def wald_ci_prop(p: float, n: int, alpha: float = 0.05) -> tuple[float, float]:
    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    se = math.sqrt(p * (1.0 - p) / n)
    return p - z * se, p + z * se


def evaluate_50repeat(X_raw: np.ndarray, y: np.ndarray, feat_names: list[str], use_prnn: bool, label: str, track_jaccard: bool = False, include_xgb: bool = True, include_hgb: bool = True):
    sss = StratifiedShuffleSplit(n_splits=50, test_size=0.20, random_state=42)
    models_cfg = {}
    if include_xgb and XGBClassifier is not None:
        models_cfg["XGBoost"] = lambda: XGBClassifier(
            n_estimators=100, max_depth=3, learning_rate=0.05, subsample=0.8,
            reg_alpha=0.1, reg_lambda=1.0, tree_method="exact", random_state=42,
            eval_metric="logloss", verbosity=0, n_jobs=1,
        )
    if LGBMClassifier is not None:
        models_cfg["LightGBM"] = lambda: LGBMClassifier(
            n_estimators=100, max_depth=3, learning_rate=0.05, subsample=0.8,
            reg_alpha=0.1, reg_lambda=1.0, max_bin=63, random_state=42, verbose=-1, n_jobs=1,
        )
    if include_hgb:
        models_cfg["HGB_depth1_add"] = lambda: HistGradientBoostingClassifier(max_iter=100, max_depth=1, learning_rate=0.05, max_bins=63, random_state=42)
        models_cfg["HGB_depth2_pair"] = lambda: HistGradientBoostingClassifier(max_iter=100, max_depth=2, learning_rate=0.05, max_bins=63, random_state=42)
    models_cfg["L2_LogReg"] = lambda: LogisticRegression(C=0.1, max_iter=1000, random_state=42)

    res = {m: {"auc": [], "acc": [], "tr_auc": []} for m in models_cfg}
    sel_counts = []
    sel_sets = []
    first_feats = []
    prnn_diag: list[dict] = []

    for fold, (tr_idx, te_idx) in enumerate(sss.split(X_raw, y)):
        X_tr_imp, X_te_imp = impute_train_test(X_raw[tr_idx], X_raw[te_idx])
        scaler = StandardScaler()
        X_tr = scaler.fit_transform(np.log2(X_tr_imp + 1.0))
        X_te = scaler.transform(np.log2(X_te_imp + 1.0))
        y_tr, y_te = y[tr_idx], y[te_idx]

        if use_prnn:
            sel_idx = run_prnn_exact(X_tr, y_tr, feat_names, p=0.5, diag=prnn_diag if fold == 0 else None)
            sel_counts.append(len(sel_idx))
            if track_jaccard:
                sel_sets.append(set(sel_idx.tolist()))
                first_feats.append(int(sel_idx[0]))
            X_tr_s, X_te_s = X_tr[:, sel_idx], X_te[:, sel_idx]
        else:
            sel_counts.append(X_tr.shape[1])
            X_tr_s, X_te_s = X_tr, X_te

        for mname, fn in models_cfg.items():
            clf = fn()
            clf.fit(X_tr_s, y_tr)
            p_te = clf.predict_proba(X_te_s)[:, 1]
            p_tr = clf.predict_proba(X_tr_s)[:, 1]
            res[mname]["auc"].append(roc_auc_score(y_te, p_te))
            res[mname]["tr_auc"].append(roc_auc_score(y_tr, p_tr))
            res[mname]["acc"].append(accuracy_score(y_te, clf.predict(X_te_s)))

    print(f"\n--- Leak-Free 50-Repeat 80/20 Benchmark: {label} (features/fold = {min(sel_counts)}-{max(sel_counts)}, mean {np.mean(sel_counts):.1f}) ---")
    if prnn_diag:
        d0 = prnn_diag[0]
        print(f"  PRNN fold-0 Pareto check: W_shape={d0['W_shape']}, Spearman(Obj1,Obj2)={d0['spearman_obj1_obj2']:.6f}, n_fronts={d0['n_fronts']}, max_front_size={d0['max_front_size']}, exact_1D_sort_match={d0['exact_1d_sort_match']}")
    if track_jaccard and len(sel_sets) >= 2:
        j_vals = []
        for a in range(len(sel_sets)):
            for b in range(a + 1, len(sel_sets)):
                j_vals.append(len(sel_sets[a] & sel_sets[b]) / len(sel_sets[a] | sel_sets[b]))
        print(f"  PRNN stability across 50 folds: mean pairwise Jaccard = {np.mean(j_vals):.3f}; unique metabolites mapped to 'feature_0000' = {len(set(first_feats))}/50")
    for mname, d in res.items():
        auc_a, acc_a, tr_a = np.array(d["auc"]), np.array(d["acc"]), np.array(d["tr_auc"])
        print(
            f"  {mname:<16s}: AUC = {auc_a.mean():.3f} ({np.percentile(auc_a, 2.5):.3f}-{np.percentile(auc_a, 97.5):.3f}) | "
            f"Acc = {acc_a.mean():.3f} ({np.percentile(acc_a, 2.5):.3f}-{np.percentile(acc_a, 97.5):.3f}) | TrainAUC = {tr_a.mean():.3f}"
        )


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Yagin & Aghaei (IJMS 2026) EBM/PRNN metabolomics audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13362375 XML, MDPI Table S1 PDF, GitHub code.py, and ST002000-ST002003...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13362375.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "ijms-27-05920-s001.zip", magic=b"PK")
    code_path = download_with_fallback(CODE_URLS, cache / "code.py")

    si_pdf = cache / "ijms-4339894-supplementary.pdf"
    if not si_pdf.exists():
        with zipfile.ZipFile(zip_path) as zf:
            pdfs = [nm for nm in zf.namelist() if nm.lower().endswith(".pdf")]
            si_pdf.write_bytes(zf.read(pdfs[0]))

    panels = {}
    y_ref = None
    idx_ref = None
    for st, desc in MW_STUDIES:
        mw_path = download_with_fallback(
            [f"https://www.metabolomicsworkbench.org/rest/study/study_id/{st}/mwtab"],
            cache / f"{st}_mwtab.json",
        )
        df, y = load_mw_panel(mw_path)
        if y_ref is None:
            y_ref = y
            idx_ref = df.index
        else:
            df = df.loc[idx_ref]
        known_cols = [c for c in df.columns if is_known_metabolite(c)]
        panels[st] = (df, known_cols, desc)
        print(f"  {st} ({desc:<14s}): N = {len(df)} ({int(y.sum())} ME/CFS, {int((y == 0).sum())} HC) | total = {df.shape[1]}, known = {len(known_cols)}")

    total_all = sum(p[0].shape[1] for p in panels.values())
    total_known = sum(len(p[1]) for p in panels.values())
    print(f"Combined ST002000-ST002003: total = {total_all}, known = {total_known} (paper reports 888 analytes / 821 known)")

    print("\n=== 1. Table S1 (22 Metabolites) Parity vs ST002000 & Panel Provenance ===")
    t_s1 = parse_table_s1(si_pdf)
    xml_txt = "".join(ET.parse(xml_path).getroot().itertext())
    mentions_20 = "all 20 metabolites" in xml_txt.lower()
    print(f"Parsed {len(t_s1)} metabolites from Supplementary Table S1 PDF (main text mentions 'all 20 metabolites': {mentions_20})")

    df_pm = panels["ST002000"][0]
    pm_low = {c.lower(): c for c in df_pm.columns}
    exact_med = 0
    exact_p = 0
    for name, m_med, _, _, c_med, _, _, p_rep in t_s1:
        col = pm_low[name.lower()]
        v_me = df_pm.loc[y_ref == 1, col].dropna().to_numpy()
        v_hc = df_pm.loc[y_ref == 0, col].dropna().to_numpy()
        _, p_mw = stats.mannwhitneyu(v_me, v_hc, alternative="two-sided")
        if abs(round(float(np.median(v_me)), 1) - m_med) < 1e-6 and abs(round(float(np.median(v_hc)), 1) - c_med) < 1e-6:
            exact_med += 1
        if abs(round(float(p_mw), 3) - p_rep) < 1e-6:
            exact_p += 1
    print(f"Table S1 vs ST002000: exact ME & HC median match = {exact_med}/{len(t_s1)}, exact Mann-Whitney U p (3dp) match = {exact_p}/{len(t_s1)}")

    print("\n=== 2. Univariate Mann-Whitney U + BH-FDR Across Panels ===")
    all4_known_df = pd.concat([panels[st][0][panels[st][1]].add_prefix(st + "::") for st, _ in MW_STUDIES], axis=1)
    all4_total_df = pd.concat([panels[st][0].add_prefix(st + "::") for st, _ in MW_STUDIES], axis=1)
    panel_nom_hits = {}
    all4_known_rows = []
    for label, cdf in [
        ("ST002000_all_278", df_pm),
        ("ST002000_known_99", df_pm[panels["ST002000"][1]]),
        ("All4_known_884", all4_known_df),
        ("All4_total_1063", all4_total_df),
    ]:
        pvals = []
        for col in cdf.columns:
            v1 = cdf.loc[y_ref == 1, col].dropna().to_numpy()
            v0 = cdf.loc[y_ref == 0, col].dropna().to_numpy()
            _, pv = stats.mannwhitneyu(v1, v0, alternative="two-sided")
            pvals.append(float(pv))
            if label == "All4_known_884":
                all4_known_rows.append((col.split("::")[0], col.split("::")[1], float(pv)))
        pa = np.array(pvals)
        qa = bh_fdr(pa)
        print(f"  {label:<18s} (M={len(pa):4d}): p < 0.05 = {int((pa < 0.05).sum()):3d} ({(pa < 0.05).mean():.2%}), BH q < 0.05 = {int((qa < 0.05).sum())}, min p = {pa.min():.3e}, min q = {qa.min():.4f}")

    all4_known_rows.sort(key=lambda x: x[2])
    nom_by_panel = {}
    for st, _, pv in all4_known_rows:
        if pv < 0.05:
            nom_by_panel[st] = nom_by_panel.get(st, 0) + 1
    top20_st2 = sum(1 for st, _, _ in all4_known_rows[:20] if st == "ST002002")
    pm_first_rank = next(i + 1 for i, (st, _, _) in enumerate(all4_known_rows) if st == "ST002000")
    print(f"  Nominal p < 0.05 known features by panel: {nom_by_panel} | Top-20 known hits from ST002002 (complex lipids) = {top20_st2}/20; strongest ST002000 hit ranks #{pm_first_rank} overall")

    print("\n=== 3. Table 2 Confidence-Interval Forensics (Single N = 197 Confusion Matrix vs 50-Repeat Percentiles) ===")
    cm_checks = [
        ("EBM",      95, 11, 84, 7, (0.909, 0.868, 0.949), (0.913, 0.874, 0.953), (0.896, 0.822, 0.947), (0.923, 0.848, 0.969)),
        ("XGBoost",  93, 13, 84, 7, (0.898, 0.856, 0.941), (0.900, 0.862, 0.944), (0.877, 0.799, 0.933), (0.920, 0.837, 0.956)),
        ("LightGBM", 92, 14, 82, 9, (0.883, 0.838, 0.928), (0.889, 0.845, 0.933), (0.868, 0.788, 0.926), (0.901, 0.821, 0.954)),
    ]
    exact_ci_matches = 0
    for mdl, tp, fn, tn, fp, acc_r, f1_r, sens_r, spec_r in cm_checks:
        acc_p = (tp + tn) / 197.0
        f1_p = 2.0 * tp / (2.0 * tp + fp + fn)
        w_acc = wald_ci_prop(acc_p, 197)
        w_f1 = wald_ci_prop(f1_p, 197)
        cp_sens = clopper_pearson_ci(tp, 106)
        cp_spec = clopper_pearson_ci(tn, 91)
        for mname, rep, calc in [
            ("Accuracy (Wald N=197)", acc_r, w_acc),
            ("F1-Score (Wald N=197)", f1_r, w_f1),
            ("Sensitivity (CP n=106)", sens_r, cp_sens),
            ("Specificity (CP n=91)", spec_r, cp_spec),
        ]:
            err = max(abs(round(calc[0], 3) - rep[1]), abs(round(calc[1], 3) - rep[2]))
            if err < 1e-6:
                exact_ci_matches += 1
            print(f"  {mdl:<8s} {mname:<22s}: paper {rep[0]:.3f} [{rep[1]:.3f}-{rep[2]:.3f}] vs exact [{calc[0]:.3f}-{calc[1]:.3f}] (err={err:.3f})")
    print(f"Exact 0.000-error binomial CI matches to single N=197 confusion matrix: {exact_ci_matches}/12 non-AUC cells")

    print("\n=== 4. Live Code Audit of github.com/drhilal/ME-CFS-study/code.py ===")
    code_txt = code_path.read_text(encoding="utf-8", errors="replace")
    has_df_xlsx = "df.xlsx" in code_txt
    has_log2_p1 = "np.log2(X_train_raw + 1)" in code_txt
    has_pct_ci = "np.percentile(" in code_txt and "2.5" in code_txt and "97.5" in code_txt
    has_ebm_feat_names = "feature_names=" in code_txt
    print(f"  code.py length = {len(code_txt.splitlines())} lines | references unshared 'df.xlsx': {has_df_xlsx}")
    print(f"  uses np.log2(X + 1) (Methods states half-min + log2): {has_log2_p1} | computes CIs via np.percentile(2.5, 97.5): {has_pct_ci}")
    print(f"  passes feature_names= to ExplainableBoostingClassifier: {has_ebm_feat_names} (False => generic 'feature_0000' scrambled across folds)")

    y_dum = np.array([0, 1, 0, 1, 1, 0])
    y_bin = label_binarize(y_dum, classes=[0, 1])
    y_sc = np.column_stack([1.0 - np.array([0.2, 0.8, 0.3, 0.7, 0.9, 0.1]), np.array([0.2, 0.8, 0.3, 0.7, 0.9, 0.1])])
    try:
        precision_recall_curve(y_bin.ravel(), y_sc.ravel())
        crash = "NO CRASH"
    except Exception as exc:
        crash = f"{type(exc).__name__}: {exc}"
    print(f"  figure2_pr lines 521-523 live reproduction: y_bin={y_bin.shape}, y_score={y_sc.shape} -> {crash}")

    print("\n=== 5. Claimed Top-8 Pairwise Interaction Checks in ST002000 ===")
    top_pairs = [
        ("proline", "indole-3-lactate"),
        ("tyrosine", "N-acetylornithine"),
        ("maleic acid", "arachidic acid"),
        ("lyxitol", "leucine"),
        ("proline", "glucuronic acid"),
        ("urea", "3-hydroxybutyric acid"),
        ("creatine", "arachidic acid"),
        ("ornithine", "glucose"),
    ]
    skf5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for a, b in top_pairs:
        xa = np.log2(df_pm[pm_low[a.lower()]].to_numpy() + 1.0)
        xb = np.log2(df_pm[pm_low[b.lower()]].to_numpy() + 1.0)
        xa = (xa - xa.mean()) / xa.std()
        xb = (xb - xb.mean()) / xb.std()
        m0 = sm.Logit(y_ref, sm.add_constant(np.column_stack([xa, xb]))).fit(disp=False)
        m1 = sm.Logit(y_ref, sm.add_constant(np.column_stack([xa, xb, xa * xb]))).fit(disp=False)
        p_int = float(stats.chi2.sf(2.0 * (m1.llf - m0.llf), 1))
        X2 = np.column_stack([xa, xb])
        a1, a2 = [], []
        for tr, te in skf5.split(X2, y_ref):
            c1 = HistGradientBoostingClassifier(max_depth=1, max_iter=100, random_state=42).fit(X2[tr], y_ref[tr])
            c2 = HistGradientBoostingClassifier(max_depth=2, max_iter=100, random_state=42).fit(X2[tr], y_ref[tr])
            a1.append(roc_auc_score(y_ref[te], c1.predict_proba(X2[te])[:, 1]))
            a2.append(roc_auc_score(y_ref[te], c2.predict_proba(X2[te])[:, 1]))
        print(f"  {a:<18s} x {b:<22s}: logit int p = {p_int:.4f} | 5-fold CV AUC depth-1 = {np.mean(a1):.3f}, depth-2 = {np.mean(a2):.3f}")

    print("\n=== 6. Leak-Free 50-Repeat 80/20 Benchmarks on Exact Source Cohort (N = 197) ===")
    df_pm_k = df_pm[panels["ST002000"][1]]
    evaluate_50repeat(df_pm_k.to_numpy(dtype=np.float64), y_ref, list(df_pm_k.columns), use_prnn=False, label="ST002000_PMknown99_AllFeats")
    evaluate_50repeat(all4_known_df.to_numpy(dtype=np.float64), y_ref, list(all4_known_df.columns), use_prnn=True, label="All4Panels_known884_PRNN", track_jaccard=True)
    evaluate_50repeat(all4_known_df.to_numpy(dtype=np.float64), y_ref, list(all4_known_df.columns), use_prnn=False, label="All4Panels_known884_AllFeats", include_xgb=False, include_hgb=False)

    s1_cols = [pm_low[m[0].lower()] for m in t_s1]
    evaluate_50repeat(df_pm[s1_cols].to_numpy(dtype=np.float64), y_ref, s1_cols, use_prnn=False, label="TableS1_22metabs_only")

    X_all_imp, _ = impute_train_test(all4_known_df.to_numpy(dtype=np.float64), all4_known_df.to_numpy(dtype=np.float64))
    X_all_sc = StandardScaler().fit_transform(np.log2(X_all_imp + 1.0))
    leaky_sel = run_prnn_exact(X_all_sc, y_ref, list(all4_known_df.columns), p=0.5)
    evaluate_50repeat(
        all4_known_df.iloc[:, leaky_sel].to_numpy(dtype=np.float64), y_ref,
        [all4_known_df.columns[i] for i in leaky_sel], use_prnn=False,
        label=f"LEAKY_FullData_PRNN_{len(leaky_sel)}feats",
    )

    print("\n=== 7. Exact Statistical Power (Univariate Two-Sample MDE80, 106 vs 91) ===")
    d_nom = exact_mde80_two_sample(106, 91, alpha=0.05)
    d_bonf_pm = exact_mde80_two_sample(106, 91, alpha=0.05 / 99)
    d_bonf_884 = exact_mde80_two_sample(106, 91, alpha=0.05 / 884)
    print(f"  106 ME/CFS vs 91 HC (df = 195): nominal alpha = 0.05 -> MDE80 d = {d_nom:.3f} SD | Bonf(99) = {d_bonf_pm:.3f} SD | Bonf(884) = {d_bonf_884:.3f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
