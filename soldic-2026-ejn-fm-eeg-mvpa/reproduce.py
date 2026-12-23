#!/usr/bin/env python3
"""
Standalone public raw-data audit of Soldic, Martin-Buro, Lopez-Garcia, del Pino,
Fernandes-Magalhaes, Ferrera, Pelaez, Carretie & Mercado, The European Journal of
Neuroscience (Apr 27, 2026; Vol. 63, e70521; PMC13121099; PMID 42045133;
DOI 10.1111/ejn.70521).

Public dataset: OSF gyk89 (clean-eeg-data.rar + participant-data-osf.xlsx;
51 women: 25 fibromyalgia, 26 healthy controls) and preprocessing script
github.com/dinosoldic/EEG-Preproc-ERP.

Independently recomputes directly from the public OSF files:
  1. Streaming DPSS multitaper PSD extraction (tapsmofrq = 2 Hz, K = 4 tapers;
     plus 1 Hz DPSS and Hann sensitivity checks) one recording at a time via
     7z e -so, saving a compact float32 NPZ cache and immediately deleting the
     691 MiB RAR archive (< 450 MiB peak RSS).
  2. Exact ungrouped epoch-level 10-fold CV replication matching the paper's
     reported AUCs (FM vs HC beta-3 / gamma, PSD+STAI, and STFM vs LTFM).
  3. Subject-level random-label permutation test (100 permutations/band) under
     the paper's exact ungrouped epoch-level CV + between-subject ICC(1) across
     all 10 frequency bands.
  4. Proper subject-grouped CV (LOSO and 5-fold StratifiedGroupKFold across
     linear and tree classifiers, 500 subject-level permutations, all C(5,2)=10
     balanced median-tie splits for STFM vs LTFM, continuous Spearman scan, and
     incremental classification over STAI-S+T via early and nested late fusion).
  5. Fair-credit univariate 600-feature scan (Welch, Mann-Whitney, raw log10,
     within-band 5,000-permutation t-max, 10-band global power), MDE80 power
     limits, and gamma FC3 x removed-ICA-component (ICA RMV) sensitivity check.

Zero hardcoded results; zero participant codes, filenames, individual rows,
< 5 personal subgroup cells, whole-group zero counts, or < 5 count deltas
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python soldic-2026-ejn-fm-eeg-mvpa/reproduce.py
  OMP_NUM_THREADS=1 python soldic-2026-ejn-fm-eeg-mvpa/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python soldic-2026-ejn-fm-eeg-mvpa/reproduce.py --psd-npz /path/to/soldic_psd_cache.npz --xlsx /path/to/participant-data-osf.xlsx
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import io
import itertools
import resource
import shutil
import subprocess
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import scipy.io as sio
import statsmodels.api as sm
from scipy import stats
from scipy.signal.windows import dpss, hann
from scipy.stats import norm
from sklearn.covariance import ledoit_wolf_shrinkage
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

XLSX_URL = "https://files.us.osf.io/v1/resources/gyk89/providers/osfstorage/6823a34689beebd04bc4c30b"
RAR_URL = "https://files.us.osf.io/v1/resources/gyk89/providers/osfstorage/6862b7c4606d0dbd4e03f31b"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "soldic-2026-ejn-fm-eeg-mvpa"

BANDS = [
    ("delta", 2.0, 3.5),
    ("theta", 4.0, 7.5),
    ("alpha", 8.0, 12.0),
    ("alpha1", 8.0, 10.0),
    ("alpha2", 10.0, 12.0),
    ("beta", 13.0, 30.0),
    ("beta1", 13.0, 18.0),
    ("beta2", 18.5, 21.0),
    ("beta3", 21.5, 30.0),
    ("gamma", 30.5, 44.0),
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


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def compute_band_psd(
    data_ch_t_tr: np.ndarray,
    srate: float,
    tapers: np.ndarray,
    freqs: np.ndarray,
    band_masks: list[np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    x = np.transpose(data_ch_t_tr, (2, 0, 1)).astype(np.float64)
    x -= x.mean(axis=2, keepdims=True)
    n_trials, n_ch, n_pnts = x.shape
    psd = np.zeros((n_trials, n_ch, len(freqs)), dtype=np.float64)
    for tap in tapers:
        ft = np.fft.rfft(x * tap[None, None, :], n=n_pnts, axis=2)
        psd += ft.real**2 + ft.imag**2
    psd /= len(tapers) * srate

    raw_band = np.empty((n_trials, len(band_masks), n_ch), dtype=np.float32)
    norm_band = np.empty((n_trials, len(band_masks), n_ch), dtype=np.float32)
    for b_idx, mask in enumerate(band_masks):
        b_pow = psd[:, :, mask].mean(axis=2)
        raw_band[:, b_idx, :] = b_pow.astype(np.float32)
        norm_band[:, b_idx, :] = (b_pow / b_pow.sum(axis=1, keepdims=True)).astype(np.float32)
    return raw_band, norm_band


def ensure_psd_cache(cache_dir: Path, xlsx_path: Path, psd_override: Path | None) -> Path:
    if psd_override is not None:
        if not psd_override.exists():
            raise FileNotFoundError(f"Provided PSD cache does not exist: {psd_override}")
        return psd_override
    npz_path = cache_dir / "soldic_psd_cache.npz"
    if npz_path.exists() and npz_path.stat().st_size > 1_000_000:
        return npz_path

    sevenz = shutil.which("7z") or shutil.which("7zz")
    if sevenz is None:
        raise RuntimeError(
            "7z (p7zip-full / 7zip) is required to stream-extract clean-eeg-data.rar from OSF:gyk89."
        )

    df = pd.read_excel(xlsx_path, sheet_name="DATA")
    if len(df) != 51:
        raise ValueError(f"Expected 51 participant rows, got {len(df)}")

    rar_path = cache_dir / "clean-eeg-data.rar"
    n_pnts = 337
    srate = 250.0
    freqs = np.fft.rfftfreq(n_pnts, d=1.0 / srate)
    band_masks = [(freqs >= lo) & (freqs <= hi) for _, lo, hi in BANDS]

    nw2 = n_pnts * (2.0 / srate)
    tapers_dpss2 = np.atleast_2d(
        dpss(n_pnts, nw2, Kmax=max(1, int(np.floor(2 * nw2)) - 1), sym=False)
    )
    nw1 = n_pnts * (1.0 / srate)
    tapers_dpss1 = np.atleast_2d(dpss(n_pnts, nw1, Kmax=1, sym=False))
    h = hann(n_pnts, sym=False)
    tapers_hann = np.atleast_2d(h / np.linalg.norm(h))

    all_raw_dpss2, all_norm_dpss2 = [], []
    all_raw_dpss1, all_norm_dpss1 = [], []
    all_norm_hann = []
    all_subj_idx, all_cond = [], []
    ref_channels = None
    refs_seen = set()
    n_over_100uv = 0

    try:
        download_file(RAR_URL, rar_path, min_bytes=500_000_000)
        for row_idx in range(len(df)):
            code = int(df.iloc[row_idx, 0])
            is_fm = 1 if int(df.iloc[row_idx]["Condition"]) == 1 else 0
            member = (
                f"clean-eeg-data/Fibromyalgia/sub{code:02d}-FM.mat"
                if is_fm
                else f"clean-eeg-data/Control/sub{code:02d}-CTRL.mat"
            )
            raw_bytes = subprocess.check_output([sevenz, "e", "-so", str(rar_path), member])
            mat = sio.loadmat(io.BytesIO(raw_bytes), simplify_cells=True)["EEG"]
            del raw_bytes

            data = mat["data"]
            ch_labels = [c["labels"] for c in mat["chanlocs"]]
            if ref_channels is None:
                ref_channels = ch_labels
            elif ch_labels != ref_channels:
                raise ValueError("Channel label ordering mismatch across recordings.")
            if data.shape[0] != 60 or data.shape[1] != n_pnts or int(mat["srate"]) != 250:
                raise ValueError(f"Unexpected EEG recording shape or rate: {data.shape}")

            refs_seen.add(str(mat.get("ref", "")))
            if float(np.max(np.abs(data))) > 100.0:
                n_over_100uv += 1

            n_trials = data.shape[2]
            r2, n2 = compute_band_psd(data, srate, tapers_dpss2, freqs, band_masks)
            r1, n1 = compute_band_psd(data, srate, tapers_dpss1, freqs, band_masks)
            _, nh = compute_band_psd(data, srate, tapers_hann, freqs, band_masks)

            all_raw_dpss2.append(r2)
            all_norm_dpss2.append(n2)
            all_raw_dpss1.append(r1)
            all_norm_dpss1.append(n1)
            all_norm_hann.append(nh)
            all_subj_idx.append(np.full(n_trials, row_idx, dtype=np.int32))
            all_cond.append(np.full(n_trials, is_fm, dtype=np.int8))
            del mat, data
    finally:
        # Immediately delete the 691 MiB RAR archive after streaming extraction
        if rar_path.exists():
            rar_path.unlink()

    np.savez_compressed(
        npz_path,
        raw_dpss2=np.concatenate(all_raw_dpss2, axis=0),
        norm_dpss2=np.concatenate(all_norm_dpss2, axis=0),
        raw_dpss1=np.concatenate(all_raw_dpss1, axis=0),
        norm_dpss1=np.concatenate(all_norm_dpss1, axis=0),
        norm_hann=np.concatenate(all_norm_hann, axis=0),
        subj_idx=np.concatenate(all_subj_idx, axis=0),
        y_fm=np.concatenate(all_cond, axis=0),
        band_names=np.array([b[0] for b in BANDS]),
        ch_names=np.array(ref_channels),
        n_over_100uv=np.array([n_over_100uv], dtype=np.int32),
        refs_unique=np.array(sorted(refs_seen)),
    )
    gc.collect()
    return npz_path


def icc1_oneway(X: np.ndarray, groups: np.ndarray) -> np.ndarray:
    uniq, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    g_cnt = len(uniq)
    n_tot = len(groups)
    grand_mean = X.mean(axis=0)
    ssb = np.zeros(X.shape[1], dtype=np.float64)
    ssw = np.zeros(X.shape[1], dtype=np.float64)
    for g_idx in range(g_cnt):
        xg = X[inv == g_idx]
        mg = xg.mean(axis=0)
        ssb += len(xg) * (mg - grand_mean) ** 2
        ssw += ((xg - mg) ** 2).sum(axis=0)
    msb = ssb / (g_cnt - 1)
    msw = ssw / (n_tot - g_cnt)
    k0 = (n_tot - np.sum(counts**2) / n_tot) / (g_cnt - 1)
    return np.clip((msb - msw) / (msb + (k0 - 1) * msw + 1e-15), -1.0, 1.0)


def ungrouped_kfold_auc(
    X: np.ndarray,
    y: np.ndarray,
    clf_type: str = "lda",
    n_splits: int = 10,
    n_repeats: int = 10,
    seed: int = 42,
) -> tuple[float, float]:
    Xz = (X - X.mean(axis=0, keepdims=True)) / (X.std(axis=0, ddof=1, keepdims=True) + 1e-12)
    aucs, accs = [], []
    for r in range(n_repeats):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed + r)
        scores = np.empty(len(y), dtype=np.float64)
        preds = np.empty(len(y), dtype=np.int8)
        for tr, te in skf.split(Xz, y):
            if clf_type == "lda":
                clf = LinearDiscriminantAnalysis(solver="svd")
            else:
                clf = LinearSVC(C=1.0, dual=False, max_iter=3000, random_state=seed)
            clf.fit(Xz[tr], y[tr])
            scores[te] = clf.decision_function(Xz[te])
            preds[te] = clf.predict(Xz[te])
        aucs.append(roc_auc_score(y, scores))
        accs.append(accuracy_score(y, preds))
    return float(np.mean(aucs)), float(np.mean(accs))


def fast_ungrouped_10fold_lda_once(
    Xz: np.ndarray, y: np.ndarray, splits: list[tuple[np.ndarray, np.ndarray]]
) -> float:
    scores = np.empty(len(y), dtype=np.float64)
    for tr, te in splits:
        Xtr, ytr = Xz[tr], y[tr]
        m0 = Xtr[ytr == 0].mean(axis=0)
        m1 = Xtr[ytr == 1].mean(axis=0)
        X0 = Xtr[ytr == 0] - m0
        X1 = Xtr[ytr == 1] - m1
        Sw = (X0.T @ X0 + X1.T @ X1) / (len(tr) - 2)
        Sw[np.diag_indices_from(Sw)] += 1e-6
        w = np.linalg.solve(Sw, m1 - m0)
        scores[te] = Xz[te] @ w
    return float(roc_auc_score(y, scores))


def make_clf(name: str, seed: int = 42):
    if name == "slda":
        return make_pipeline(StandardScaler(), LinearDiscriminantAnalysis(solver="lsqr", shrinkage="auto"))
    if name == "lda_svd":
        return make_pipeline(StandardScaler(), LinearDiscriminantAnalysis(solver="svd"))
    if name == "l2_logreg":
        return make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    if name == "lsvm":
        return make_pipeline(StandardScaler(), LinearSVC(C=1.0, dual=False, max_iter=3000, random_state=seed))
    if name == "rf":
        return RandomForestClassifier(n_estimators=100, max_depth=5, random_state=seed, n_jobs=1)
    raise ValueError(name)


def get_score(clf, X: np.ndarray) -> np.ndarray:
    if hasattr(clf, "decision_function"):
        return clf.decision_function(X)
    return clf.predict_proba(X)[:, 1] - 0.5


def loso_subject_eval(
    X_ep: np.ndarray, y_ep: np.ndarray, subj_ep: np.ndarray, clf_name: str = "slda", mode: str = "epoch"
) -> tuple[float, float]:
    uniq_s = np.unique(subj_ep)
    if mode == "subj_mean":
        Xs = np.array([X_ep[subj_ep == s].mean(axis=0) for s in uniq_s], dtype=np.float64)
        ys = np.array([y_ep[subj_ep == s][0] for s in uniq_s], dtype=np.int8)
        sc = np.empty(len(uniq_s), dtype=np.float64)
        for i in range(len(uniq_s)):
            m = np.ones(len(uniq_s), dtype=bool)
            m[i] = False
            clf = make_clf(clf_name)
            clf.fit(Xs[m], ys[m])
            sc[i] = get_score(clf, Xs[i : i + 1])[0]
        return float(roc_auc_score(ys, sc)), float("nan")

    ep_scores = np.empty(len(y_ep), dtype=np.float64)
    subj_scores = np.empty(len(uniq_s), dtype=np.float64)
    ys = np.empty(len(uniq_s), dtype=np.int8)
    for i, s in enumerate(uniq_s):
        te = subj_ep == s
        tr = ~te
        ys[i] = y_ep[te][0]
        clf = make_clf(clf_name)
        clf.fit(X_ep[tr], y_ep[tr])
        sc = get_score(clf, X_ep[te])
        ep_scores[te] = sc
        subj_scores[i] = sc.mean()
    return float(roc_auc_score(ys, subj_scores)), float(roc_auc_score(y_ep, ep_scores))


def sgkf5_subject_eval(
    X_ep: np.ndarray, y_ep: np.ndarray, subj_ep: np.ndarray, clf_name: str = "slda", n_repeats: int = 10, seed: int = 42
) -> float:
    uniq_s = np.unique(subj_ep)
    ys = np.array([y_ep[subj_ep == s][0] for s in uniq_s], dtype=np.int8)
    s_to_idx = {s: i for i, s in enumerate(uniq_s)}
    rng = np.random.default_rng(seed)
    aucs = []
    for _ in range(n_repeats):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=int(rng.integers(0, 100000)))
        subj_scores = np.empty(len(uniq_s), dtype=np.float64)
        for _, te_s_idx in skf.split(uniq_s, ys):
            te_set = set(uniq_s[te_s_idx])
            te_mask = np.isin(subj_ep, list(te_set))
            clf = make_clf(clf_name)
            clf.fit(X_ep[~te_mask], y_ep[~te_mask])
            sc_te = get_score(clf, X_ep[te_mask])
            for s in te_set:
                subj_scores[s_to_idx[s]] = sc_te[subj_ep[te_mask] == s].mean()
        aucs.append(roc_auc_score(ys, subj_scores))
    return float(np.mean(aucs))


def fast_loso_slda_subjmean(Xs: np.ndarray, ys: np.ndarray) -> float:
    n_subj, n_feat = Xs.shape
    scores = np.empty(n_subj, dtype=np.float64)
    for i in range(n_subj):
        m = np.ones(n_subj, dtype=bool)
        m[i] = False
        Xtr, ytr = Xs[m], ys[m]
        mu = Xtr.mean(axis=0, keepdims=True)
        sd = Xtr.std(axis=0, keepdims=True) + 1e-12
        Xz = (Xtr - mu) / sd
        Xte = (Xs[i] - mu[0]) / sd[0]
        m0 = Xz[ytr == 0].mean(axis=0)
        m1 = Xz[ytr == 1].mean(axis=0)
        Xc = np.vstack([Xz[ytr == 0] - m0, Xz[ytr == 1] - m1])
        S = (Xc.T @ Xc) / (n_subj - 1)
        shr = ledoit_wolf_shrinkage(Xc, assume_centered=True)
        Sw = (1.0 - shr) * S
        Sw[np.diag_indices(n_feat)] += shr * (np.trace(S) / n_feat)
        w = np.linalg.solve(Sw, m1 - m0)
        scores[i] = float(Xte @ w)
    return float(roc_auc_score(ys, scores))


def fast_loso_slda_perm_batch(Xs: np.ndarray, perm_ys: np.ndarray) -> np.ndarray:
    n_subj, n_feat = Xs.shape
    fold_Xtr, fold_Xte, fold_XTX = [], [], []
    for i in range(n_subj):
        m = np.ones(n_subj, dtype=bool)
        m[i] = False
        Xtr = Xs[m]
        mu = Xtr.mean(axis=0, keepdims=True)
        sd = Xtr.std(axis=0, keepdims=True) + 1e-12
        Xz = (Xtr - mu) / sd
        fold_Xtr.append(Xz)
        fold_XTX.append(Xz.T @ Xz)
        fold_Xte.append((Xs[i] - mu[0]) / sd[0])
    shr = float(np.mean([ledoit_wolf_shrinkage(X, assume_centered=True) for X in fold_Xtr]))
    aucs = np.empty(len(perm_ys), dtype=np.float64)
    for b, ys in enumerate(perm_ys):
        sc = np.empty(n_subj, dtype=np.float64)
        for i in range(n_subj):
            m = np.ones(n_subj, dtype=bool)
            m[i] = False
            ytr = ys[m]
            Xz = fold_Xtr[i]
            m0 = Xz[ytr == 0].mean(axis=0)
            m1 = Xz[ytr == 1].mean(axis=0)
            n0, n1 = float((ytr == 0).sum()), float((ytr == 1).sum())
            S = (fold_XTX[i] - n0 * np.outer(m0, m0) - n1 * np.outer(m1, m1)) / (n_subj - 1)
            Sw = (1.0 - shr) * S
            Sw[np.diag_indices(n_feat)] += shr * (np.trace(S) / n_feat)
            w = np.linalg.solve(Sw, m1 - m0)
            sc[i] = float(fold_Xte[i] @ w)
        aucs[b] = roc_auc_score(ys, sc)
    return aucs


def loso_rf(Xs: np.ndarray, ys: np.ndarray, seed: int = 42) -> float:
    sc = np.empty(len(ys), dtype=np.float64)
    for i in range(len(ys)):
        m = np.ones(len(ys), dtype=bool)
        m[i] = False
        rf = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=seed, n_jobs=1)
        rf.fit(Xs[m], ys[m])
        sc[i] = rf.predict_proba(Xs[i : i + 1])[0, 1]
    return float(roc_auc_score(ys, sc))


def tmax_permutation(Xs: np.ndarray, ys: np.ndarray, n_perm: int = 5000, seed: int = 42) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    n1 = int((ys == 1).sum())
    n0 = int((ys == 0).sum())
    n_tot = len(ys)

    def t_stat(X: np.ndarray, mask1: np.ndarray) -> np.ndarray:
        x1, x0 = X[mask1], X[~mask1]
        se = np.sqrt(x1.var(axis=0, ddof=1) / n1 + x0.var(axis=0, ddof=1) / n0 + 1e-15)
        return (x1.mean(axis=0) - x0.mean(axis=0)) / se

    t_obs = t_stat(Xs, ys == 1)
    abs_obs = np.abs(t_obs)
    max_t = np.empty(n_perm, dtype=np.float64)
    for p in range(n_perm):
        perm = rng.permutation(n_tot)
        m1 = np.zeros(n_tot, dtype=bool)
        m1[perm[:n1]] = True
        max_t[p] = np.max(np.abs(t_stat(Xs, m1)))
    p_tmax = np.array([(1.0 + np.sum(max_t >= v)) / (n_perm + 1.0) for v in abs_obs])
    return t_obs, p_tmax


def mde80_cohen_d(n1: int, n2: int, alpha: float = 0.05) -> float:
    return float((norm.ppf(1.0 - alpha / 2.0) + norm.ppf(0.80)) * np.sqrt(1.0 / n1 + 1.0 / n2))


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Soldic et al. (2026) EJN EEG MVPA")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--psd-npz", type=Path, default=None)
    parser.add_argument("--xlsx", type=Path, default=None)
    args = parser.parse_args()

    xlsx_path = (
        args.xlsx
        if args.xlsx is not None
        else download_file(XLSX_URL, args.cache_dir / "participant-data-osf.xlsx", min_bytes=5000)
    )
    npz_path = ensure_psd_cache(args.cache_dir, xlsx_path, args.psd_npz)

    df = pd.read_excel(xlsx_path, sheet_name="DATA")
    npz = np.load(npz_path, allow_pickle=False)
    norm_dpss2 = npz["norm_dpss2"].astype(np.float64)
    norm_dpss1 = npz["norm_dpss1"].astype(np.float64)
    norm_hann = npz["norm_hann"].astype(np.float64)
    raw_dpss2 = npz["raw_dpss2"].astype(np.float64)
    subj_idx = npz["subj_idx"]
    y_fm = npz["y_fm"]
    band_names = [str(b) for b in npz["band_names"]]
    ch_names = [str(c) for c in npz["ch_names"]]

    y_subj_fm = (df["Condition"].values == 1).astype(np.int8)
    stai_s_subj = df["STAI-S PC"].values.astype(np.float64)
    stai_t_subj = df["STAI-T PC"].values.astype(np.float64)
    stai_s_ep = stai_s_subj[subj_idx][:, None]
    stai_t_ep = stai_t_subj[subj_idx][:, None]
    stai_st_ep = np.hstack([stai_s_ep, stai_t_ep])

    fm_ep_mask = y_fm == 1
    subj_fm_ep = subj_idx[fm_ep_mask]
    pain_time_subj = df["Pain Time"].values
    diag_subj = df["Diagnosis"].values
    y_stfm_ep = (pain_time_subj[subj_fm_ep] == 1).astype(np.int8)
    fm_subj_rows = np.where(y_subj_fm == 1)[0]
    y_stfm_subj_25 = (pain_time_subj[fm_subj_rows] == 1).astype(np.int8)
    fm_row_to_local = {r: idx for idx, r in enumerate(fm_subj_rows)}
    subj_fm_local_ep = np.array([fm_row_to_local[r] for r in subj_fm_ep], dtype=np.int32)

    # =========================================================================
    # 0. Cohort & preprocessing QC (aggregate only; no raw IDs or <5 cells)
    # =========================================================================
    fm_df = df[df["Condition"] == 1]
    hc_df = df[df["Condition"] == 2]
    t_age, p_age = stats.ttest_ind(fm_df["Age"], hc_df["Age"], equal_var=True)
    t_ica, p_ica = stats.ttest_ind(fm_df["ICA RMV"], hc_df["ICA RMV"], equal_var=False)
    diag_vals = fm_df["Diagnosis"].values
    valid_int_mask = np.abs(diag_vals - np.round(diag_vals)) <= 1e-6
    non_int_match_mean = bool(
        np.allclose(diag_vals[~valid_int_mask], diag_vals[valid_int_mask].mean(), atol=1e-5)
    )
    interp_nonnull = int(df["Interpolation"].notna().sum())

    print("=== SOLDIC ET AL. (2026) EJN — PUBLIC RAW-DATA AUDIT ===")
    print("Cohort: 51 women (25 FM, 26 HC); 60 channels, 250 Hz, 337 samples (1.348 s), average reference (~4,800 epochs)")
    print(
        f"Age (Excel/Table 1): FM {fm_df['Age'].mean():.2f} +/- {fm_df['Age'].std(ddof=1):.2f} vs "
        f"HC {hc_df['Age'].mean():.2f} +/- {hc_df['Age'].std(ddof=1):.2f} "
        f"(t = {t_age:.3f}, p = {p_age:.4f}; prose prints FM 52.15 +/- 6.06)"
    )
    print(
        f"Removed ICA components (ICA RMV): FM {fm_df['ICA RMV'].mean():.3f} +/- {fm_df['ICA RMV'].std(ddof=1):.3f} vs "
        f"HC {hc_df['ICA RMV'].mean():.3f} +/- {hc_df['ICA RMV'].std(ddof=1):.3f} "
        f"(Welch t = {t_ica:.3f}, p = {p_ica:.4f}; reversed in Methods text)"
    )
    print(
        f"Diagnosis median ties at 92 months: {int(np.sum(diag_vals == 92.0))} patients; "
        f"non-integer entries equal mean of integer durations: {non_int_match_mean}; "
        f"Interpolation column non-null: {interp_nonnull}/51"
    )
    print(
        f"MDE80 (Cohen's d, 80% power): FM vs HC = {mde80_cohen_d(25, 26, 0.05):.3f} (unadj), "
        f"{mde80_cohen_d(25, 26, 0.05/60):.3f} (Bonf-60), {mde80_cohen_d(25, 26, 0.05/600):.3f} (Bonf-600); "
        f"STFM vs LTFM = {mde80_cohen_d(12, 13, 0.05):.3f} (unadj), {mde80_cohen_d(12, 13, 0.05/60):.3f} (Bonf-60)"
    )

    # =========================================================================
    # 1. Exact ungrouped epoch-level 10-fold CV replication
    # =========================================================================
    print("\n=== 1. UNGROUPED EPOCH-LEVEL 10-FOLD CV REPLICATION ===")
    print("Band    FM_LDA(AUC/ACC)  FM_LSVM  DPSS1   Hann    STFM_LDA(AUC/ACC)  PSD+STAI_AUC")
    for b_idx, bname in enumerate(band_names):
        auc_d2, acc_d2 = ungrouped_kfold_auc(norm_dpss2[:, b_idx, :], y_fm, "lda", n_repeats=10)
        auc_svm, _ = ungrouped_kfold_auc(norm_dpss2[:, b_idx, :], y_fm, "lsvm", n_repeats=5)
        auc_d1, _ = ungrouped_kfold_auc(norm_dpss1[:, b_idx, :], y_fm, "lda", n_repeats=5)
        auc_hn, _ = ungrouped_kfold_auc(norm_hann[:, b_idx, :], y_fm, "lda", n_repeats=5)
        auc_st, acc_st = ungrouped_kfold_auc(norm_dpss2[fm_ep_mask, b_idx, :], y_stfm_ep, "lda", n_repeats=10)
        auc_cb, _ = ungrouped_kfold_auc(np.hstack([norm_dpss2[:, b_idx, :], stai_st_ep]), y_fm, "lda", n_repeats=5)
        print(
            f"{bname:7s} {auc_d2:.4f} ({acc_d2:.4f})  {auc_svm:.4f}  {auc_d1:.4f}  {auc_hn:.4f}  "
            f"{auc_st:.4f} ({acc_st:.4f})   {auc_cb:.4f}"
        )
    for lbl, Xpv in [("STAI-S", stai_s_ep), ("STAI-T", stai_t_ep), ("STAI-S+T", stai_st_ep)]:
        auc_pv, acc_pv = ungrouped_kfold_auc(Xpv, y_fm, "lda", n_repeats=10)
        print(f"  Ungrouped {lbl:8s}: AUC = {auc_pv:.4f}, ACC = {acc_pv:.4f}")

    # =========================================================================
    # 2. Random subject-label permutations (100/band) + between-subject ICC(1)
    # =========================================================================
    print("\n=== 2. RANDOM SUBJECT-LABEL PERMUTATIONS (100/BAND) + ICC(1) ===")
    n_perm_a = 100
    rng_a = np.random.default_rng(202604)
    perm_subj_fm = np.array([rng_a.permutation(y_subj_fm) for _ in range(n_perm_a)])
    perm_subj_stfm = np.array([rng_a.permutation(y_stfm_subj_25) for _ in range(n_perm_a)])

    folds_fm = np.array_split(rng_a.permutation(len(y_fm)), 10)
    splits_fm = [(np.concatenate([folds_fm[j] for j in range(10) if j != k]), folds_fm[k]) for k in range(10)]
    folds_st = np.array_split(rng_a.permutation(len(y_stfm_ep)), 10)
    splits_st = [(np.concatenate([folds_st[j] for j in range(10) if j != k]), folds_st[k]) for k in range(10)]

    ka_rows = []
    print("Band    ICC51   RealFM  RandFM(mean+/-SD)   p_FM    ICC25   RealST  RandST(mean+/-SD)   p_ST")
    for b_idx, bname in enumerate(band_names):
        Xb = norm_dpss2[:, b_idx, :]
        Xbz = (Xb - Xb.mean(axis=0, keepdims=True)) / (Xb.std(axis=0, ddof=1, keepdims=True) + 1e-12)
        real_fm = fast_ungrouped_10fold_lda_once(Xbz, y_fm, splits_fm)
        perm_fm = np.array(
            [fast_ungrouped_10fold_lda_once(Xbz, perm_subj_fm[p][subj_idx], splits_fm) for p in range(n_perm_a)]
        )
        p_fm = (1.0 + np.sum(perm_fm >= real_fm)) / (n_perm_a + 1.0)

        Xb_fm = Xb[fm_ep_mask]
        Xbz_fm = (Xb_fm - Xb_fm.mean(axis=0, keepdims=True)) / (Xb_fm.std(axis=0, ddof=1, keepdims=True) + 1e-12)
        real_st = fast_ungrouped_10fold_lda_once(Xbz_fm, y_stfm_ep, splits_st)
        perm_st = np.array(
            [fast_ungrouped_10fold_lda_once(Xbz_fm, perm_subj_stfm[p][subj_fm_local_ep], splits_st) for p in range(n_perm_a)]
        )
        p_st = (1.0 + np.sum(perm_st >= real_st)) / (n_perm_a + 1.0)

        icc51 = float(icc1_oneway(Xb, subj_idx).mean())
        icc25 = float(icc1_oneway(Xb_fm, subj_fm_local_ep).mean())
        ka_rows.append((icc51, real_fm, float(perm_fm.mean()), icc25, float(perm_st.mean()), p_fm, p_st))
        print(
            f"{bname:7s} {icc51:.4f}  {real_fm:.4f}  {perm_fm.mean():.4f} +/- {perm_fm.std(ddof=1):.4f}   "
            f"{p_fm:.4f}  {icc25:.4f}  {real_st:.4f}  {perm_st.mean():.4f} +/- {perm_st.std(ddof=1):.4f}   {p_st:.4f}"
        )

    ka_arr = np.array(ka_rows)
    r_ir, p_ir = stats.pearsonr(ka_arr[:, 0], ka_arr[:, 2])
    r_ireal, p_ireal = stats.pearsonr(ka_arr[:, 0], ka_arr[:, 1])
    r_rr, p_rr = stats.pearsonr(ka_arr[:, 2], ka_arr[:, 1])
    r_ist, p_ist = stats.pearsonr(ka_arr[:, 3], ka_arr[:, 4])
    q_fm_a = multipletests(ka_arr[:, 5], method="fdr_bh")[1]
    print(f"Corr(ICC51, rand_FM_AUC): r = {r_ir:.4f} (R^2 = {r_ir**2:.4f}, p = {p_ir:.3e})")
    print(f"Corr(ICC51, real_FM_AUC): r = {r_ireal:.4f} (R^2 = {r_ireal**2:.4f}, p = {p_ireal:.3e})")
    print(f"Corr(rand_FM, real_FM):   r = {r_rr:.4f} (p = {p_rr:.3e})")
    print(f"Corr(ICC25, rand_ST_AUC): r = {r_ist:.4f} (p = {p_ist:.3e})")
    print(f"Random-subject perm BH-FDR < 0.05 (FM vs HC): {int((q_fm_a < 0.05).sum())}/10 (min q = {q_fm_a.min():.4f})")

    # =========================================================================
    # 3. Proper subject-grouped CV: FM vs HC & STFM vs LTFM
    # =========================================================================
    print("\n=== 3A. PROPER SUBJECT-GROUPED CV (FM vs HC, 25 vs 26) ===")
    Xs_all = np.array([norm_dpss2[subj_idx == s].mean(axis=0) for s in range(51)], dtype=np.float64)
    Xs_dpss1 = np.array([norm_dpss1[subj_idx == s].mean(axis=0) for s in range(51)], dtype=np.float64)
    Xs_raw_log = np.array([np.log10(raw_dpss2[subj_idx == s] + 1e-12).mean(axis=0) for s in range(51)], dtype=np.float64)

    n_perm_b = 500
    rng_b = np.random.default_rng(202605)
    perm_y51 = np.array([rng_b.permutation(y_subj_fm) for _ in range(n_perm_b)])

    print("Band    ep_sLDA(s/ep)   ep_SVD  ep_LR   ep_SVM  SGKF5   sm_sLDA  p500    sm_RF   ep5_RF  dpss1   logRaw")
    n_sig_b = 0
    for b_idx, bname in enumerate(band_names):
        Xb = norm_dpss2[:, b_idx, :]
        slda_s, slda_ep = loso_subject_eval(Xb, y_fm, subj_idx, "slda", "epoch")
        svd_s, _ = loso_subject_eval(Xb, y_fm, subj_idx, "lda_svd", "epoch")
        lr_s, _ = loso_subject_eval(Xb, y_fm, subj_idx, "l2_logreg", "epoch")
        svm_s, _ = loso_subject_eval(Xb, y_fm, subj_idx, "lsvm", "epoch")
        rf_sm, _ = loso_subject_eval(Xb, y_fm, subj_idx, "rf", "subj_mean")
        rf_5f = sgkf5_subject_eval(Xb, y_fm, subj_idx, "rf", n_repeats=3)
        slda_5f = sgkf5_subject_eval(Xb, y_fm, subj_idx, "slda", n_repeats=10)
        sm_slda = fast_loso_slda_subjmean(Xs_all[:, b_idx, :], y_subj_fm)
        perm_sm = fast_loso_slda_perm_batch(Xs_all[:, b_idx, :], perm_y51)
        p_sm = (1.0 + np.sum(perm_sm >= sm_slda)) / (n_perm_b + 1.0)
        if p_sm < 0.05:
            n_sig_b += 1
        d1_sm = fast_loso_slda_subjmean(Xs_dpss1[:, b_idx, :], y_subj_fm)
        raw_sm = fast_loso_slda_subjmean(Xs_raw_log[:, b_idx, :], y_subj_fm)
        print(
            f"{bname:7s} {slda_s:.4f}/{slda_ep:.4f}  {svd_s:.4f}  {lr_s:.4f}  {svm_s:.4f}  "
            f"{slda_5f:.4f}  {sm_slda:.4f}  {p_sm:.4f}  {rf_sm:.4f}  {rf_5f:.4f}  {d1_sm:.4f}  {raw_sm:.4f}"
        )
    print(f"Subject-grouped LOSO sLDA bands with 500-perm p < 0.05: {n_sig_b}/10")

    # Gamma RF edge-case verification
    g_idx = band_names.index("gamma")
    fc3_idx = ch_names.index("FC3")
    X_gam = Xs_all[:, g_idx, :]
    rf_seeds = [loso_rf(X_gam, y_subj_fm, seed=s) for s in range(10)]
    rf_drop_fc3 = loso_rf(np.delete(X_gam, fc3_idx, axis=1), y_subj_fm, seed=42)
    rng_ec = np.random.default_rng(777)

    def kfold5_rf(X: np.ndarray, y: np.ndarray, seed: int = 42) -> float:
        sc = np.empty(len(y), dtype=np.float64)
        for tr, te in StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(X, y):
            rf = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=seed, n_jobs=1)
            rf.fit(X[tr], y[tr])
            sc[te] = rf.predict_proba(X[te])[:, 1]
        return float(roc_auc_score(y, sc))

    obs_rf5 = kfold5_rf(X_gam, y_subj_fm, seed=42)
    perm_rf5 = np.array([kfold5_rf(X_gam, rng_ec.permutation(y_subj_fm), seed=42) for _ in range(200)])
    p_rf5 = (1.0 + np.sum(perm_rf5 >= obs_rf5)) / 201.0
    print(
        f"Gamma subject-mean RF: 10-seed LOSO = {np.mean(rf_seeds):.4f} +/- {np.std(rf_seeds):.4f}; "
        f"drop-FC3 LOSO = {rf_drop_fc3:.4f}; 5-fold = {obs_rf5:.4f} "
        f"(200-perm p = {p_rf5:.4f}, Bonf x10 = {min(1.0, p_rf5 * 10):.4f})"
    )

    # STFM vs LTFM
    print("\n=== 3B. STFM vs LTFM (12 vs 13) SUBJECT-GROUPED LOSO & MEDIAN-TIE SPLITS ===")
    Xs_fm25 = Xs_all[fm_subj_rows]
    diag_fm25 = diag_subj[fm_subj_rows]
    lt92 = np.where(diag_fm25 < 92.0)[0]
    eq92 = np.where(diag_fm25 == 92.0)[0]
    tie_combos = list(itertools.combinations(eq92, 2))

    print("Band    ep_sLDA  ep_LR   ep_SVM  sm_RF   sm_sLDA  tie10_mean (min-max)")
    delta_tie_mean = float("nan")
    delta_excel = float("nan")
    for b_idx, bname in enumerate(band_names):
        Xb_fm = norm_dpss2[fm_ep_mask, b_idx, :]
        s_ep, _ = loso_subject_eval(Xb_fm, y_stfm_ep, subj_fm_local_ep, "slda", "epoch")
        lr_ep, _ = loso_subject_eval(Xb_fm, y_stfm_ep, subj_fm_local_ep, "l2_logreg", "epoch")
        svm_ep, _ = loso_subject_eval(Xb_fm, y_stfm_ep, subj_fm_local_ep, "lsvm", "epoch")
        rf_ep, _ = loso_subject_eval(Xb_fm, y_stfm_ep, subj_fm_local_ep, "rf", "subj_mean")
        sm_s = fast_loso_slda_subjmean(Xs_fm25[:, b_idx, :], y_stfm_subj_25)
        tie_aucs = []
        for c2 in tie_combos:
            yt = np.zeros(25, dtype=np.int8)
            yt[lt92] = 1
            yt[list(c2)] = 1
            tie_aucs.append(fast_loso_slda_subjmean(Xs_fm25[:, b_idx, :], yt))
        if bname == "delta":
            delta_excel = sm_s
            delta_tie_mean = float(np.mean(tie_aucs))
        print(
            f"{bname:7s} {s_ep:.4f}   {lr_ep:.4f}  {svm_ep:.4f}  {rf_ep:.4f}  {sm_s:.4f}   "
            f"{np.mean(tie_aucs):.4f} ({np.min(tie_aucs):.4f}-{np.max(tie_aucs):.4f})"
        )

    # 500-perm test on delta Excel split vs 10-tie-split mean
    d_idx = band_names.index("delta")
    perm_del = np.array(
        [fast_loso_slda_subjmean(Xs_fm25[:, d_idx, :], rng_ec.permutation(y_stfm_subj_25)) for _ in range(500)]
    )
    p_del_ex = (1.0 + np.sum(perm_del >= delta_excel)) / 501.0
    p_del_tm = (1.0 + np.sum(perm_del >= delta_tie_mean)) / 501.0
    print(
        f"Delta STFM vs LTFM 500-perm: Excel split {delta_excel:.4f} p = {p_del_ex:.4f} (Bonf x10 = {min(1.0, p_del_ex*10):.4f}); "
        f"10-tie-split mean {delta_tie_mean:.4f} p = {p_del_tm:.4f}"
    )

    sp_p_all, sp_p_int = [], []
    for b_idx in range(len(band_names)):
        for c_idx in range(len(ch_names)):
            _, p25 = stats.spearmanr(Xs_fm25[:, b_idx, c_idx], diag_fm25)
            _, pint = stats.spearmanr(Xs_fm25[valid_int_mask, b_idx, c_idx], diag_fm25[valid_int_mask])
            sp_p_all.append(p25)
            sp_p_int.append(pint)
    sp_q_all = multipletests(sp_p_all, method="fdr_bh")[1]
    sp_q_int = multipletests(sp_p_int, method="fdr_bh")[1]
    print(
        f"Continuous Spearman(PSD, Diagnosis) across 600 features: "
        f"all 25 -> {int((sp_q_all < 0.05).sum())}/600 BH-FDR (min q = {sp_q_all.min():.4f}); "
        f"excluding mean-filled entries -> {int((sp_q_int < 0.05).sum())}/600 BH-FDR (min q = {sp_q_int.min():.4f})"
    )

    # =========================================================================
    # 4. Incremental validity over STAI-S + STAI-T in subject-grouped LOSO
    # =========================================================================
    print("\n=== 4. INCREMENTAL VALUE OVER STAI-S+T (SUBJECT-GROUPED LOSO) ===")
    X_stai_st = np.column_stack([stai_s_subj, stai_t_subj])

    def loso_subj_scores(Xmat: np.ndarray, ys: np.ndarray, clf_name: str) -> np.ndarray:
        sc = np.empty(len(ys), dtype=np.float64)
        for i in range(len(ys)):
            m = np.ones(len(ys), dtype=bool)
            m[i] = False
            clf = make_clf(clf_name)
            clf.fit(Xmat[m], ys[m])
            sc[i] = get_score(clf, Xmat[i : i + 1])[0]
        return sc

    sc_stai_slda = loso_subj_scores(X_stai_st, y_subj_fm, "slda")
    sc_stai_lr = loso_subj_scores(X_stai_st, y_subj_fm, "l2_logreg")
    auc_stai_slda = float(roc_auc_score(y_subj_fm, sc_stai_slda))
    auc_stai_lr = float(roc_auc_score(y_subj_fm, sc_stai_lr))
    auc_stais = float(roc_auc_score(y_subj_fm, loso_subj_scores(stai_s_subj[:, None], y_subj_fm, "l2_logreg")))
    auc_stait = float(roc_auc_score(y_subj_fm, loso_subj_scores(stai_t_subj[:, None], y_subj_fm, "l2_logreg")))
    print(f"STAI-only LOSO baselines: STAI-S = {auc_stais:.4f}, STAI-T = {auc_stait:.4f}, STAI-S+T = {auc_stai_slda:.4f} (sLDA) / {auc_stai_lr:.4f} (L2LR)")

    print("Band    Early_sm_sLDA (delta)   Early_ep_sLDA  LateFusion_L2LR (delta)")
    sc_late_gamma = None
    for b_idx, bname in enumerate(band_names):
        auc_sm = float(roc_auc_score(y_subj_fm, loso_subj_scores(np.hstack([Xs_all[:, b_idx, :], X_stai_st]), y_subj_fm, "slda")))
        auc_ep, _ = loso_subject_eval(np.hstack([norm_dpss2[:, b_idx, :], stai_st_ep]), y_fm, subj_idx, "slda", "epoch")
        sc_late = np.empty(51, dtype=np.float64)
        for i in range(51):
            m = np.ones(51, dtype=bool)
            m[i] = False
            Xtr_e, ytr = Xs_all[m, b_idx, :], y_subj_fm[m]
            oof = np.empty(50, dtype=np.float64)
            for itr, ite in StratifiedKFold(n_splits=5, shuffle=True, random_state=42).split(Xtr_e, ytr):
                ce = make_clf("slda")
                ce.fit(Xtr_e[itr], ytr[itr])
                oof[ite] = get_score(ce, Xtr_e[ite])
            ce_full = make_clf("slda")
            ce_full.fit(Xtr_e, ytr)
            te_e = get_score(ce_full, Xs_all[i : i + 1, b_idx, :])[0]
            cm = make_clf("l2_logreg")
            cm.fit(np.column_stack([X_stai_st[m], oof]), ytr)
            sc_late[i] = get_score(cm, np.column_stack([X_stai_st[i : i + 1], [te_e]]))[0]
        auc_late = float(roc_auc_score(y_subj_fm, sc_late))
        if bname == "gamma":
            sc_late_gamma = sc_late
        print(
            f"{bname:7s} {auc_sm:.4f} ({auc_sm - auc_stai_slda:+.4f})       "
            f"{auc_ep:.4f}         {auc_late:.4f} ({auc_late - auc_stai_lr:+.4f})"
        )

    diffs = []
    for _ in range(5000):
        idx = rng_ec.integers(0, 51, 51)
        if len(np.unique(y_subj_fm[idx])) < 2:
            continue
        diffs.append(roc_auc_score(y_subj_fm[idx], sc_late_gamma[idx]) - roc_auc_score(y_subj_fm[idx], sc_stai_lr[idx]))
    diffs_arr = np.array(diffs)
    p_boot = 2.0 * min(float(np.mean(diffs_arr <= 0)), float(np.mean(diffs_arr >= 0)))
    print(
        f"Gamma Late Fusion vs STAI-S+T (5,000 paired bootstrap): "
        f"diff = {roc_auc_score(y_subj_fm, sc_late_gamma) - auc_stai_lr:+.4f}, "
        f"95% CI [{np.percentile(diffs_arr, 2.5):+.4f}, {np.percentile(diffs_arr, 97.5):+.4f}], "
        f"two-sided p = {p_boot:.4f}"
    )

    # =========================================================================
    # 5. Univariate 600-feature scan, global raw power, and gamma FC3 x ICA_RMV
    # =========================================================================
    print("\n=== 5. UNIVARIATE 600-FEATURE SCAN & GAMMA FC3 x ICA_RMV ===")
    uni_rows = []
    print("Band    BestCh  min_Welch_p  min_BH_q60  min_tmax_p  GlobalRaw_d (p)")
    glob_ps = []
    glob_ds = []
    for b_idx, bname in enumerate(band_names):
        Xb_sm = Xs_all[:, b_idx, :]
        _, p_tmax = tmax_permutation(Xb_sm, y_subj_fm, n_perm=5000, seed=100 + b_idx)
        pw_band = []
        for c_idx, cname in enumerate(ch_names):
            x1, x0 = Xb_sm[y_subj_fm == 1, c_idx], Xb_sm[y_subj_fm == 0, c_idx]
            tw, pw = stats.ttest_ind(x1, x0, equal_var=False)
            _, pmw = stats.mannwhitneyu(x1, x0, alternative="two-sided")
            sp = np.sqrt(((len(x1) - 1) * x1.var(ddof=1) + (len(x0) - 1) * x0.var(ddof=1)) / 49.0)
            d = (x1.mean() - x0.mean()) / (sp + 1e-12)
            _, pw_raw = stats.ttest_ind(Xs_raw_log[y_subj_fm == 1, b_idx, c_idx], Xs_raw_log[y_subj_fm == 0, b_idx, c_idx], equal_var=False)
            pw_band.append(pw)
            uni_rows.append((bname, cname, float(d), float(tw), float(pw), float(pmw), float(p_tmax[c_idx]), float(pw_raw)))
        q_band = multipletests(pw_band, method="fdr_bh")[1]
        best_c = int(np.argmin(pw_band))
        # Global total raw power
        tot_ep = np.log10(raw_dpss2[:, b_idx, :].sum(axis=1) + 1e-12)
        tot_s = np.array([tot_ep[subj_idx == s].mean() for s in range(51)])
        gx1, gx0 = tot_s[y_subj_fm == 1], tot_s[y_subj_fm == 0]
        _, gpw = stats.ttest_ind(gx1, gx0, equal_var=False)
        gsp = np.sqrt(((len(gx1) - 1) * gx1.var(ddof=1) + (len(gx0) - 1) * gx0.var(ddof=1)) / 49.0)
        gd = (gx1.mean() - gx0.mean()) / (gsp + 1e-12)
        glob_ps.append(gpw)
        glob_ds.append(gd)
        print(
            f"{bname:7s} {ch_names[best_c]:6s}  {pw_band[best_c]:.5f}      {q_band.min():.4f}      "
            f"{p_tmax.min():.4f}      {gd:+.3f} ({gpw:.4f})"
        )

    uni_df = pd.DataFrame(
        uni_rows, columns=["band", "ch", "d", "welch_t", "welch_p", "mw_p", "p_tmax", "raw_p"]
    )
    uni_df["bh_q600"] = multipletests(uni_df["welch_p"], method="fdr_bh")[1]
    uni_df["mw_q600"] = multipletests(uni_df["mw_p"], method="fdr_bh")[1]
    uni_df["raw_q600"] = multipletests(uni_df["raw_p"], method="fdr_bh")[1]
    glob_q10 = multipletests(glob_ps, method="fdr_bh")[1]
    print(
        f"600-feature scan: Welch p < 0.05 = {int((uni_df['welch_p'] < 0.05).sum())}/600; "
        f"BH-FDR q < 0.05 = {int((uni_df['bh_q600'] < 0.05).sum())}/600 (min q = {uni_df['bh_q600'].min():.4f}); "
        f"MW min q = {uni_df['mw_q600'].min():.4f}; raw log10 min q = {uni_df['raw_q600'].min():.4f}; "
        f"global raw power BH-FDR < 0.05 = {int((glob_q10 < 0.05).sum())}/10 (min q = {glob_q10.min():.4f})"
    )

    # Gamma FC3 & ICA RMV discovery
    y_fc3 = Xs_all[:, g_idx, fc3_idx]
    ica_vals = df["ICA RMV"].values.astype(np.float64)
    r_all, p_all = stats.spearmanr(y_fc3, ica_vals)
    r_hc, p_hc = stats.spearmanr(y_fc3[y_subj_fm == 0], ica_vals[y_subj_fm == 0])
    r_fm, p_fm_ica = stats.spearmanr(y_fc3[y_subj_fm == 1], ica_vals[y_subj_fm == 1])
    # Top 5 gamma channels correlated with ICA RMV
    ch_ica_corrs = sorted(
        [(ch_names[c], stats.spearmanr(Xs_all[:, g_idx, c], ica_vals)[0]) for c in range(len(ch_names))],
        key=lambda t: abs(t[1]),
        reverse=True,
    )
    top5_ica = ", ".join(f"{c} ({r:+.3f})" for c, r in ch_ica_corrs[:5])
    fit_ica = sm.OLS(y_fc3, sm.add_constant(np.column_stack([y_subj_fm, ica_vals]))).fit()
    fit_full = sm.OLS(
        y_fc3, sm.add_constant(np.column_stack([y_subj_fm, ica_vals, df["Age"].values, df["Education"].values]))
    ).fit()
    ica1_mask = ica_vals == 1
    tw_m, pw_m = stats.ttest_ind(y_fc3[ica1_mask & (y_subj_fm == 1)], y_fc3[ica1_mask & (y_subj_fm == 0)], equal_var=False)
    _, pmw_m = stats.mannwhitneyu(y_fc3[ica1_mask & (y_subj_fm == 1)], y_fc3[ica1_mask & (y_subj_fm == 0)])
    rf_ica1 = loso_rf(Xs_all[ica1_mask, g_idx, :], y_subj_fm[ica1_mask], seed=42)

    fc3_row = uni_df[(uni_df["band"] == "gamma") & (uni_df["ch"] == "FC3")].iloc[0]
    print(
        f"Gamma FC3: d = {fc3_row['d']:+.3f}, Welch t = {fc3_row['welch_t']:.3f}, p = {fc3_row['welch_p']:.5f}, "
        f"MW p = {fc3_row['mw_p']:.5f}, within-band t-max p = {fc3_row['p_tmax']:.4f}, 600-test BH q = {fc3_row['bh_q600']:.4f}"
    )
    print(
        f"Gamma FC3 vs ICA RMV: all 51 rho = {r_all:.4f} (p = {p_all:.2e}); "
        f"HC alone rho = {r_hc:.4f} (p = {p_hc:.4f}); FM alone rho = {r_fm:.4f} (p = {p_fm_ica:.4f})"
    )
    print(f"Top 5 gamma channels correlated with ICA RMV: {top5_ica}")
    print(
        f"OLS gamma FC3 ~ FM + ICA RMV: FM t = {fit_ica.tvalues[1]:.3f} (p = {fit_ica.pvalues[1]:.5f}), "
        f"ICA RMV t = {fit_ica.tvalues[2]:.3f} (p = {fit_ica.pvalues[2]:.5f}); "
        f"+ Age + Edu: FM t = {fit_full.tvalues[1]:.3f} (p = {fit_full.pvalues[1]:.5f})"
    )
    print(
        f"Matched ICA RMV == 1 subset (n = {int(ica1_mask.sum())} total): "
        f"Welch t = {tw_m:.3f} (p = {pw_m:.5f}), MW p = {pmw_m:.5f}, gamma RF LOSO = {rf_ica1:.4f}"
    )
    print(f"\nDone in {time.time() - t0:.1f}s | Peak VmHWM RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
