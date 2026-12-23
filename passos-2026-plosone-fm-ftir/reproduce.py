#!/usr/bin/env python3
"""
Standalone public raw-data audit of Passos, Alves, Cavalcante, Moura, Lima &
Pegado, PLOS ONE (Dec 10, 2026; DOI 10.1371/journal.pone.0364428; PMC13856971;
PMID 43165525).

Public dataset: Zenodo 18841478 (CONTROL.rar, CASE.rar; 666 ATR-FTIR spectra
across 222 unique donors: 108 Controls, 114 Fibromyalgia cases; ~3 technical
replicates/donor; 467 biofingerprint wavenumbers 900-1800 cm^-1).

Independently recomputes directly from the live Zenodo archives:
  1. Streams spectra out of CONTROL.rar and CASE.rar via 7z (with libarchive
     fallback) into a compact float32 NPZ cache using anonymous integer donor
     indices, immediately deleting both .rar archives in a finally block.
  2. Between-donor ICC(1) and 1-NN same-donor match across preprocessing
     pipelines (SG+WLSpoly+VN, SG+AsLS+VN, SG 2nd Deriv+VN, VN-only, Raw).
  3. Replicate-leakage verification: spectrum-level Kennard-Stone 70/15/15
     donor overlap + ungrouped 10-fold CV & KS on real vs 60 coin-flip random
     donor-label permutations (SG+WLSpoly+VN and SG+AsLS+VN).
  4. Proper donor-averaged (n=222) and donor-grouped (StratifiedGroupKFold)
     10-fold CV + 200 donor permutations across linear and nonlinear models.
  5. Univariate donor-level wavenumber scan (467 wavenumbers, Welch t &
     Mann-Whitney U, BH-FDR) across preprocessing pipelines.
  6. Table 2 internal consistency & CI-denominator verification (printed strictly
     as aggregate counts and large-subgroup N>=20 examples; zero < 5 cells).
  7. Exact MDE80 power bounds (n=108 vs 114).

Zero raw filenames, donor IDs, individual rows, or < 5 clinical subgroup counts
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python passos-2026-plosone-fm-ftir/reproduce.py
  OMP_NUM_THREADS=1 python passos-2026-plosone-fm-ftir/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import ctypes
import gc
import math
import re
import resource
import shutil
import subprocess
import time
import warnings
from pathlib import Path

import numpy as np
import requests
from scipy import sparse, stats
from scipy.signal import savgol_filter
from scipy.sparse.linalg import spsolve
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CONTROL_RAR_URL = "https://zenodo.org/api/records/18841478/files/CONTROL.rar/content"
CASE_RAR_URL = "https://zenodo.org/api/records/18841478/files/CASE.rar/content"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "passos-2026-plosone-fm-ftir"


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
                    for chunk in resp.iter_content(chunk_size=1024 * 512):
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


def _iter_rar_txt_members_7z(rar_path: Path, sevenz: str) -> list[tuple[str, bytes]]:
    out = subprocess.check_output([sevenz, "l", "-slt", str(rar_path)], text=True, errors="replace")
    members = []
    for line in out.splitlines():
        if line.startswith("Path = "):
            name = line[len("Path = ") :].strip()
            if name.lower().endswith(".txt") and name != str(rar_path):
                members.append(name)
    members.sort()
    results = []
    for m in members:
        raw = subprocess.check_output([sevenz, "e", "-so", str(rar_path), m])
        results.append((os.path.basename(m), raw))
    return results


def _iter_rar_txt_members_libarchive(rar_path: Path) -> list[tuple[str, bytes]]:
    la = ctypes.CDLL("libarchive.so.13")
    la.archive_read_new.restype = ctypes.c_void_p
    la.archive_read_support_format_all.argtypes = [ctypes.c_void_p]
    la.archive_read_support_filter_all.argtypes = [ctypes.c_void_p]
    la.archive_read_open_filename.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t]
    la.archive_read_next_header.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_void_p)]
    la.archive_entry_pathname.argtypes = [ctypes.c_void_p]
    la.archive_entry_pathname.restype = ctypes.c_char_p
    la.archive_read_data.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t]
    la.archive_read_data.restype = ctypes.c_ssize_t
    la.archive_read_free.argtypes = [ctypes.c_void_p]

    a = la.archive_read_new()
    la.archive_read_support_format_all(a)
    la.archive_read_support_filter_all(a)
    if la.archive_read_open_filename(a, str(rar_path).encode(), 65536) != 0:
        la.archive_read_free(a)
        raise RuntimeError("libarchive failed to open RAR archive")
    entry = ctypes.c_void_p()
    buf = ctypes.create_string_buffer(65536)
    items = []
    try:
        while la.archive_read_next_header(a, ctypes.byref(entry)) == 0:
            name = os.path.basename(la.archive_entry_pathname(entry).decode("utf-8", errors="replace"))
            chunks = []
            while True:
                n = la.archive_read_data(a, buf, 65536)
                if n <= 0:
                    break
                chunks.append(buf.raw[:n])
            if name.lower().endswith(".txt"):
                items.append((name, b"".join(chunks)))
    finally:
        la.archive_read_free(a)
    items.sort(key=lambda t: t[0])
    return items


def _iter_rar_txt_members(rar_path: Path) -> list[tuple[str, bytes]]:
    try:
        return _iter_rar_txt_members_libarchive(rar_path)
    except OSError:
        pass
    sevenz = shutil.which("7z") or shutil.which("7zz")
    if sevenz is not None:
        return _iter_rar_txt_members_7z(rar_path, sevenz)
    raise RuntimeError("Either libarchive.so.13 or 7z with RAR5 support is required to extract Zenodo 18841478 .rar archives.")


def ensure_spectra_cache(cache_dir: Path) -> Path:
    npz_path = cache_dir / "passos_ftir_biofingerprint.npz"
    if npz_path.exists() and npz_path.stat().st_size > 100_000:
        return npz_path

    ctrl_rar = cache_dir / "CONTROL.rar"
    case_rar = cache_dir / "CASE.rar"
    rows_X, labels, donor_keys = [], [], []
    wns_ref = None

    try:
        download_file(CONTROL_RAR_URL, ctrl_rar, min_bytes=4_000_000)
        download_file(CASE_RAR_URL, case_rar, min_bytes=4_000_000)
        for rar_p, y_val in [(ctrl_rar, 0), (case_rar, 1)]:
            members = _iter_rar_txt_members(rar_p)
            for fname, raw_bytes in members:
                m = re.match(r"^(.+)_(\d+)\.txt$", fname)
                if not m:
                    raise ValueError("Unexpected spectrum filename pattern inside RAR archive.")
                donor_key = f"{y_val}_{m.group(1)}"
                wns, ys = [], []
                for line in raw_bytes.decode("latin-1", errors="replace").splitlines():
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        try:
                            wns.append(float(parts[0]))
                            ys.append(float(parts[1]))
                        except ValueError:
                            pass
                wns_a = np.asarray(wns, dtype=np.float64)
                ys_a = np.asarray(ys, dtype=np.float64)
                mask = (wns_a >= 900.0) & (wns_a <= 1800.0)
                if wns_ref is None:
                    wns_ref = wns_a[mask]
                rows_X.append(ys_a[mask].astype(np.float32))
                labels.append(y_val)
                donor_keys.append(donor_key)
    finally:
        for p in (ctrl_rar, case_rar):
            if p.exists():
                p.unlink()

    _, donor_int = np.unique(np.array(donor_keys), return_inverse=True)
    np.savez_compressed(
        npz_path,
        X_raw=np.vstack(rows_X).astype(np.float32),
        y_spec=np.asarray(labels, dtype=np.int8),
        donor_idx=donor_int.astype(np.int32),
        wavenumbers=wns_ref.astype(np.float64),
    )
    gc.collect()
    return npz_path


def baseline_wls_poly(y: np.ndarray, order: int = 2, niter: int = 20, asym: float = 0.01) -> np.ndarray:
    L = len(y)
    x = np.linspace(-1.0, 1.0, L)
    V = np.vander(x, N=order + 1)
    w = np.ones(L)
    for _ in range(niter):
        VtW = V.T * w
        coef = np.linalg.lstsq(VtW @ V, VtW @ y, rcond=None)[0]
        z = V @ coef
        w = np.where(y > z, asym, 1.0 - asym)
    return z


def baseline_asls(y: np.ndarray, lam: float = 1e5, p: float = 0.01, niter: int = 10) -> np.ndarray:
    L = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(L, L - 2), dtype=float)
    D = lam * D.dot(D.transpose())
    w = np.ones(L)
    for _ in range(niter):
        W = sparse.spdiags(w, 0, L, L)
        z = spsolve((W + D).tocsc(), w * y)
        w = p * (y > z) + (1.0 - p) * (y < z)
    return z


def preprocess_spectra(X_raw: np.ndarray, mode: str) -> np.ndarray:
    X = X_raw.astype(np.float64).copy()
    if mode == "sg_wls_vn":
        X = savgol_filter(X, window_length=15, polyorder=2, axis=1)
        for i in range(X.shape[0]):
            X[i] = X[i] - baseline_wls_poly(X[i], order=2, niter=20, asym=0.01)
    elif mode == "sg_asls_vn":
        X = savgol_filter(X, window_length=11, polyorder=2, axis=1)
        for i in range(X.shape[0]):
            X[i] = X[i] - baseline_asls(X[i], lam=1e5, p=0.01, niter=10)
    elif mode == "sg_d2_vn":
        X = savgol_filter(X, window_length=11, polyorder=3, deriv=2, axis=1)
    elif mode == "vn_only":
        pass
    else:
        raise ValueError(mode)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    return X / np.clip(norms, 1e-12, None)


def kennard_stone_split(X: np.ndarray, n_train: int, n_val: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = X.shape[0]
    D = cdist(X, X, metric="euclidean")
    i0, j0 = np.unravel_index(np.argmax(D), D.shape)
    selected = [int(i0), int(j0)]
    remaining = set(range(n)) - set(selected)
    min_d = np.minimum(D[:, i0], D[:, j0])
    while len(selected) < n_train:
        rem_idx = np.array(sorted(remaining))
        pick = int(rem_idx[np.argmax(min_d[rem_idx])])
        selected.append(pick)
        remaining.remove(pick)
        min_d = np.minimum(min_d, D[:, pick])
    train_idx = np.array(selected, dtype=int)

    rem_list = np.array(sorted(remaining), dtype=int)
    D_rem = D[np.ix_(rem_list, rem_list)]
    r0, r1 = np.unravel_index(np.argmax(D_rem), D_rem.shape)
    val_loc = [int(r0), int(r1)]
    rem_loc = set(range(len(rem_list))) - set(val_loc)
    min_dr = np.minimum(D_rem[:, r0], D_rem[:, r1])
    while len(val_loc) < n_val:
        rl = np.array(sorted(rem_loc))
        pk = int(rl[np.argmax(min_dr[rl])])
        val_loc.append(pk)
        rem_loc.remove(pk)
        min_dr = np.minimum(min_dr, D_rem[:, pk])
    val_idx = rem_list[np.array(val_loc, dtype=int)]
    test_idx = rem_list[np.array(sorted(rem_loc), dtype=int)]
    return train_idx, val_idx, test_idx


def compute_icc1(X: np.ndarray, donor_ids: np.ndarray) -> np.ndarray:
    unique_d, inv = np.unique(donor_ids, return_inverse=True)
    k_groups = len(unique_d)
    N = X.shape[0]
    counts = np.bincount(inv).astype(float)
    k0 = (N - np.sum(counts**2) / N) / (k_groups - 1)
    grand_mean = X.mean(axis=0)
    group_means = np.zeros((k_groups, X.shape[1]))
    for g in range(k_groups):
        group_means[g] = X[inv == g].mean(axis=0)
    ss_between = np.sum(counts[:, None] * (group_means - grand_mean[None, :]) ** 2, axis=0)
    ss_within = np.sum((X - group_means[inv]) ** 2, axis=0)
    ms_between = ss_between / (k_groups - 1)
    ms_within = ss_within / (N - k_groups)
    return (ms_between - ms_within) / (ms_between + (k0 - 1) * ms_within)


def eval_cv(X: np.ndarray, y: np.ndarray, groups: np.ndarray, model_fn, grouped: bool = True, n_splits: int = 10, seed: int = 42):
    if grouped:
        splits = list(StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(X, y, groups))
    else:
        splits = list(StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(X, y))
    oof_score = np.zeros(len(y))
    oof_pred = np.zeros(len(y), dtype=int)
    for tr, te in splits:
        clf = model_fn()
        clf.fit(X[tr], y[tr])
        oof_score[te] = clf.decision_function(X[te]) if hasattr(clf, "decision_function") else clf.predict_proba(X[te])[:, 1]
        oof_pred[te] = clf.predict(X[te])
    return float(roc_auc_score(y, oof_score)), float(accuracy_score(y, oof_pred)), float(balanced_accuracy_score(y, oof_pred))


def wilson_ci(p: float, n: int) -> tuple[float, float]:
    z = 1.959963984540054
    d = 1.0 + z**2 / n
    c = (p + z**2 / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z**2 / (4.0 * n)) / n) / d
    return 100.0 * (c - h), 100.0 * (c + h)


def cp_ci(p: float, n: int) -> tuple[float, float]:
    k = int(round(p * n))
    lo = 0.0 if k == 0 else stats.beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(0.975, k + 1, n - k)
    return 100.0 * lo, 100.0 * hi


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Passos et al. (2026) PLOS ONE Fibromyalgia ATR-FTIR")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    npz_path = ensure_spectra_cache(args.cache_dir)
    npz = np.load(npz_path, allow_pickle=False)
    X_raw = npz["X_raw"].astype(np.float64)
    y_spec = npz["y_spec"].astype(int)
    donors_spec = npz["donor_idx"].astype(int)
    wns = npz["wavenumbers"].astype(np.float64)

    uniq_d, first_idx = np.unique(donors_spec, return_index=True)
    y_donor = y_spec[first_idx]
    n_ctrl_d = int((y_donor == 0).sum())
    n_case_d = int((y_donor == 1).sum())

    print("=== PASSOS ET AL. (2026) PLOS ONE — PUBLIC RAW-DATA AUDIT ===")
    print(f"Spectra: {len(y_spec)} (Control={int((y_spec==0).sum())}, Case={int((y_spec==1).sum())})")
    print(f"Unique donors: {len(uniq_d)} (Control={n_ctrl_d}, Case={n_case_d}) vs published Table 1 N=252 (126 vs 126)")
    print(f"Biofingerprint region [900-1800 cm^-1]: {len(wns)} wavenumbers ({wns[0]:.2f} to {wns[-1]:.2f} cm^-1)")

    X_wls = preprocess_spectra(X_raw, "sg_wls_vn")
    X_asls = preprocess_spectra(X_raw, "sg_asls_vn")
    X_d2 = preprocess_spectra(X_raw, "sg_d2_vn")
    X_vn = preprocess_spectra(X_raw, "vn_only")

    # -------------------------------------------------------------------------
    # 1. Between-donor ICC(1) & 1-NN same-donor rate
    # -------------------------------------------------------------------------
    print("\n=== 1. BETWEEN-DONOR ICC(1) & REPLICATE FINGERPRINTING ===")
    for name, Xm in [
        ("SG+AsLS+VN", X_asls),
        ("SG+WLSpoly+VN", X_wls),
        ("SG 2nd Deriv+VN", X_d2),
        ("VN only", X_vn),
        ("Raw cropped", X_raw),
    ]:
        icc = compute_icc1(Xm, donors_spec)
        D = cdist(Xm, Xm, metric="euclidean")
        np.fill_diagonal(D, np.inf)
        same_d = float(np.mean(donors_spec[np.argmin(D, axis=1)] == donors_spec))
        print(
            f"  {name:16s}: median ICC(1)={np.median(icc):.4f} "
            f"(IQR {np.percentile(icc, 25):.4f}-{np.percentile(icc, 75):.4f}), "
            f"frac ICC>0.8={100*np.mean(icc>0.8):.1f}%, 1-NN same-donor={100*same_d:.1f}%"
        )

    # -------------------------------------------------------------------------
    # 2. Spectrum-level Kennard-Stone leakage & 60 coin-flip donor permutations
    # -------------------------------------------------------------------------
    print("\n=== 2. SPECTRUM-LEVEL KENNARD-STONE LEAKAGE & COIN-FLIP DONOR LABELS (60 PERMS) ===")
    n_tot = len(y_spec)
    n_tr, n_va = int(round(0.70 * n_tot)), int(round(0.15 * n_tot))
    tr_j, va_j, te_j = kennard_stone_split(X_wls, n_tr, n_va)
    tr_d_j = set(donors_spec[tr_j])
    print(
        f"  Joint KS (SG+WLSpoly+VN, 70/15/15={len(tr_j)}/{len(va_j)}/{len(te_j)}): "
        f"test donor in train={sum(d in tr_d_j for d in donors_spec[te_j])}/{len(te_j)} "
        f"({100*np.mean([d in tr_d_j for d in donors_spec[te_j]]):.1f}%), "
        f"val overlap={100*np.mean([d in tr_d_j for d in donors_spec[va_j]]):.1f}%"
    )

    tr_s_l, va_s_l, te_s_l = [], [], []
    for cls in (0, 1):
        idx_c = np.where(y_spec == cls)[0]
        tl, vl, el = kennard_stone_split(X_wls[idx_c], int(round(0.70 * len(idx_c))), int(round(0.15 * len(idx_c))))
        tr_s_l.append(idx_c[tl])
        va_s_l.append(idx_c[vl])
        te_s_l.append(idx_c[el])
    tr_s, va_s, te_s = np.concatenate(tr_s_l), np.concatenate(va_s_l), np.concatenate(te_s_l)
    tr_d_s = set(donors_spec[tr_s])
    print(
        f"  Per-class KS (SG+WLSpoly+VN): test donor in train={sum(d in tr_d_s for d in donors_spec[te_s])}/{len(te_s)} "
        f"({100*np.mean([d in tr_d_s for d in donors_spec[te_s]]):.1f}%), "
        f"val overlap={100*np.mean([d in tr_d_s for d in donors_spec[va_s]]):.1f}%"
    )

    tr_a, va_a, te_a = kennard_stone_split(X_asls, n_tr, n_va)
    tr_d_a = set(donors_spec[tr_a])
    print(
        f"  Joint KS (SG+AsLS+VN): test donor in train={sum(d in tr_d_a for d in donors_spec[te_a])}/{len(te_a)} "
        f"({100*np.mean([d in tr_d_a for d in donors_spec[te_a]]):.1f}%), "
        f"val overlap={100*np.mean([d in tr_d_a for d in donors_spec[va_a]]):.1f}%"
    )

    models_a = {
        "PCA(30)-SVM (MC)": lambda: Pipeline(
            [("mc", StandardScaler(with_std=False)), ("pca", PCA(n_components=30, random_state=42)), ("clf", SVC(kernel="rbf", C=10.0, random_state=42))]
        ),
        "L2-LogReg (SC)": lambda: Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=1.0, max_iter=1000))]),
    }
    rng = np.random.default_rng(2026)
    n_perm_a = 60
    perm_y_a = np.array([rng.permutation(y_donor) for _ in range(n_perm_a)])

    for pname, Xm, tr_k, te_k in [
        ("SG+WLSpoly+VN", X_wls, tr_j, te_j),
        ("SG+AsLS+VN", X_asls, tr_a, te_a),
    ]:
        print(f"  -- Pipeline: {pname} --")
        for mname, mfn in models_a.items():
            auc_u, acc_u, _ = eval_cv(Xm, y_spec, donors_spec, mfn, grouped=False, n_splits=10, seed=42)
            p_aucs, p_ks = [], []
            for k in range(n_perm_a):
                yk = perm_y_a[k][donors_spec]
                p_aucs.append(eval_cv(Xm, yk, donors_spec, mfn, grouped=False, n_splits=10, seed=42)[0])
                cp = mfn().fit(Xm[tr_k], yk[tr_k])
                scp = cp.decision_function(Xm[te_k]) if hasattr(cp, "decision_function") else cp.predict_proba(Xm[te_k])[:, 1]
                p_ks.append(roc_auc_score(yk[te_k], scp))
            print(
                f"    {mname:18s}: ungrouped real AUC={auc_u:.4f} (acc={100*acc_u:.1f}%) "
                f"| coin-flip ungrouped AUC={np.mean(p_aucs):.4f}+/-{np.std(p_aucs, ddof=1):.4f} "
                f"| coin-flip KS AUC={np.mean(p_ks):.4f}+/-{np.std(p_ks, ddof=1):.4f}"
            )

    # -------------------------------------------------------------------------
    # 3. Proper donor-averaged (n=222) & donor-grouped 10-fold CV (+200 perms)
    # -------------------------------------------------------------------------
    print("\n=== 3. PROPER DONOR-AVERAGED (n=222) & DONOR-GROUPED 10-FOLD CV (+200 PERMS) ===")
    X_d_wls = np.vstack([X_wls[donors_spec == d].mean(axis=0) for d in uniq_d])
    X_d_asls = np.vstack([X_asls[donors_spec == d].mean(axis=0) for d in uniq_d])
    X_d_d2 = np.vstack([X_d2[donors_spec == d].mean(axis=0) for d in uniq_d])
    X_d_vn = np.vstack([X_vn[donors_spec == d].mean(axis=0) for d in uniq_d])

    n_perm_b = 200
    perm_y_b = np.array([rng.permutation(y_donor) for _ in range(n_perm_b)])

    donor_checks = [
        ("PCA(10)-LDA (WLS)", X_d_wls, X_wls, lambda: Pipeline([("mc", StandardScaler(with_std=False)), ("pca", PCA(n_components=10, random_state=42)), ("clf", LinearDiscriminantAnalysis())]), 200),
        ("PCA(10)-LDA (AsLS)", X_d_asls, X_asls, lambda: Pipeline([("mc", StandardScaler(with_std=False)), ("pca", PCA(n_components=10, random_state=42)), ("clf", LinearDiscriminantAnalysis())]), 0),
        ("PCA(20)-LDA (WLS)", X_d_wls, X_wls, lambda: Pipeline([("mc", StandardScaler(with_std=False)), ("pca", PCA(n_components=20, random_state=42)), ("clf", LinearDiscriminantAnalysis())]), 200),
        ("PCA(15)-SVM (WLS)", X_d_wls, X_wls, lambda: Pipeline([("mc", StandardScaler(with_std=False)), ("pca", PCA(n_components=15, random_state=42)), ("clf", SVC(kernel="rbf", C=1.0, random_state=42))]), 200),
        ("L2-LogReg (WLS)", X_d_wls, X_wls, lambda: Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=0.1, max_iter=1000))]), 200),
        ("L2-LogReg (AsLS)", X_d_asls, X_asls, lambda: Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=0.1, max_iter=1000))]), 200),
        ("RF(100, d=6) (WLS)", X_d_wls, X_wls, lambda: RandomForestClassifier(n_estimators=100, max_depth=6, random_state=42, n_jobs=1), 100),
        ("RF(100, d=6) (AsLS)", X_d_asls, X_asls, lambda: RandomForestClassifier(n_estimators=100, max_depth=6, random_state=42, n_jobs=1), 200),
        ("RF(200, d=8) (AsLS)", X_d_asls, X_asls, lambda: RandomForestClassifier(n_estimators=200, max_depth=8, random_state=42, n_jobs=1), 0),
        ("SVM-RBF (SG 2nd Deriv)", X_d_d2, X_d2, lambda: Pipeline([("sc", StandardScaler()), ("clf", SVC(kernel="rbf", C=1.0, random_state=42))]), 200),
    ]
    for lbl, Xd, Xsp, mfn, n_p in donor_checks:
        auc_d, acc_d, _ = eval_cv(Xd, y_donor, uniq_d, mfn, grouped=False, n_splits=10, seed=42)
        auc_g, acc_g, _ = eval_cv(Xsp, y_spec, donors_spec, mfn, grouped=True, n_splits=10, seed=42)
        if n_p > 0:
            p_aucs = np.array([eval_cv(Xd, perm_y_b[k], uniq_d, mfn, grouped=False, n_splits=10, seed=42)[0] for k in range(n_p)])
            p_val = float((1.0 + np.sum(p_aucs >= auc_d)) / (1.0 + n_p))
            p_str = f"perm{n_p} p={p_val:.4f}"
        else:
            p_str = "CV only"
        print(
            f"  {lbl:22s}: donor-avg AUC={auc_d:.4f} (acc={100*acc_d:.1f}%, {p_str}) "
            f"| grouped-666 AUC={auc_g:.4f} (acc={100*acc_g:.1f}%)"
        )

    # -------------------------------------------------------------------------
    # 4. Univariate donor-level wavenumber scan (467 wavenumbers, n=222)
    # -------------------------------------------------------------------------
    print("\n=== 4. UNIVARIATE DONOR-LEVEL WAVENUMBER SCAN (467 WAVENUMBERS, n=222) ===")
    for lbl, Xd in [
        ("SG+AsLS+VN", X_d_asls),
        ("SG+WLSpoly+VN", X_d_wls),
        ("SG 2nd Deriv+VN", X_d_d2),
        ("VN only", X_d_vn),
    ]:
        x0, x1 = Xd[y_donor == 0], Xd[y_donor == 1]
        t_v, p_v = stats.ttest_ind(x1, x0, equal_var=False, axis=0)
        mw_p = np.array([stats.mannwhitneyu(x1[:, j], x0[:, j], alternative="two-sided").pvalue for j in range(Xd.shape[1])])
        q_t = multipletests(p_v, method="fdr_bh")[1]
        q_mw = multipletests(mw_p, method="fdr_bh")[1]
        d_v = (x1.mean(axis=0) - x0.mean(axis=0)) / np.sqrt(0.5 * (x1.var(axis=0, ddof=1) + x0.var(axis=0, ddof=1)))
        top = int(np.argmin(p_v))
        print(
            f"  {lbl:16s}: Welch BH-FDR q<0.05 = {int((q_t<0.05).sum()):2d}/467 (MW q<0.05 = {int((q_mw<0.05).sum())}/467) "
            f"| peak {wns[top]:.1f} cm^-1 (d={d_v[top]:+.3f}, p={p_v[top]:.3e}, q={q_t[top]:.4f})"
        )

    # -------------------------------------------------------------------------
    # 5. Table 2 internal consistency & CI-denominator audit (aggregate & N>=20)
    # -------------------------------------------------------------------------
    print("\n=== 5. TABLE 2 INTERNAL CONSISTENCY & CI-DENOMINATOR AUDIT (AGGREGATE + N>=20 ONLY) ===")
    # Published Table 2 summary entries (PMC13856971); stdout prints ONLY aggregate counts and N>=20 examples.
    t2_rows = [
        ("VAS", "No pain", 45, 3, 80.0, (62.5, 89.5), 100.0, (54.1, 100.0), 80.0, (62.5, 89.5), 100.0, (54.1, 100.0), 80.0, (62.5, 89.5), 100.0, (54.1, 100.0)),
        ("VAS", "Mild", 41, 22, 83.3, (60.8, 94.2), 40.0, (21.9, 61.4), 82.5, (68.0, 91.2), 56.7, (21.9, 61.3), 82.9, (67.3, 91.9), 48.4, (21.9, 61.3)),
        ("VAS", "Moderate", 20, 62, 60.0, (38.7, 78.1), 82.1, (70.2, 90.0), 60.0, (38.7, 78.1), 82.1, (70.2, 90.0), 60.0, (38.7, 78.1), 82.1, (70.2, 90.0)),
        ("VAS", "Severe", 1, 25, 100.0, (34.2, 100.0), 100.0, (86.1, 100.0), 100.0, (34.2, 100.0), 100.0, (86.1, 100.0), 100.0, (34.2, 100.0), 100.0, (86.1, 100.0)),
        ("TSK", "Mild", 25, 3, 91.7, (74.2, 97.7), 100.0, (54.1, 100.0), 91.7, (74.2, 97.7), 100.0, (54.1, 100.0), 91.7, (74.2, 97.7), 100.0, (54.1, 100.0)),
        ("TSK", "Moderate", 71, 56, 38.2, (27.6, 50.1), 84.6, (72.5, 92.0), 38.2, (27.6, 50.1), 84.6, (72.5, 92.0), 38.2, (27.6, 50.1), 84.6, (72.5, 92.0)),
        ("TSK", "Severe", 11, 55, 100.0, (76.7, 100.0), 76.4, (68.1, 89.3), 72.2, (42.3, 91.2), 85.2, (68.1, 89.3), 86.1, (55.2, 96.3), 80.8, (68.1, 89.3)),
        ("PCS", "Mild", 36, 48, 36.7, (25.1, 49.8), 83.3, (55.2, 95.3), 36.7, (25.1, 49.8), 83.3, (55.2, 95.3), 36.7, (25.1, 49.8), 83.3, (55.2, 95.3)),
        ("PCS", "Moderate", 67, 13, 62.5, (44.7, 77.5), 87.5, (75.3, 94.2), 62.5, (44.7, 77.5), 87.5, (75.3, 94.2), 62.5, (44.7, 77.5), 87.5, (75.3, 94.2)),
        ("PCS", "Severe", 5, 49, 100.0, (51.0, 100.0), 81.8, (68.1, 90.5), 100.0, (51.0, 100.0), 81.8, (68.1, 90.5), 100.0, (51.0, 100.0), 81.8, (68.1, 90.5)),
        ("FIQ", "Moderate", 22, 10, 87.4, (65.7, 96.6), 68.7, (50.5, 89.9), 75.3, (52.4, 90.0), 80.9, (50.5, 89.9), 81.4, (59.6, 92.6), 74.8, (50.5, 89.9)),
        ("FIQ", "Severe", 10, 99, 88.9, (57.8, 98.4), 77.7, (67.5, 84.8), 57.9, (29.5, 81.8), 77.8, (67.5, 84.8), 73.4, (42.4, 91.4), 77.8, (67.5, 84.8)),
        ("SF-36", "Mild", 50, 3, 100.0, (54.1, 100.0), 91.9, (83.2, 97.9), 91.7, (64.6, 98.5), 94.5, (83.2, 97.9), 95.8, (78.3, 99.3), 93.2, (83.2, 97.9)),
        ("SF-36", "Regular", 46, 63, 51.7, (37.1, 67.1), 81.4, (68.2, 88.7), 51.3, (37.1, 67.1), 81.3, (68.2, 88.7), 51.5, (37.1, 67.1), 81.4, (68.2, 88.7)),
        ("HAM-A", "Mild", 61, 2, 100.0, (94.0, 100.0), 55.6, (15.0, 85.0), 94.9, (85.7, 98.8), 66.7, (15.1, 84.9), 97.5, (90.0, 99.5), 61.2, (15.1, 84.9)),
        ("HAM-A", "Moderate", 25, 16, 41.7, (24.4, 61.1), 100.0, (78.5, 100.0), 41.7, (24.4, 61.1), 100.0, (78.5, 100.0), 41.7, (24.4, 61.1), 100.0, (78.5, 100.0)),
        ("HAM-A", "Severe", 22, 94, 54.6, (34.2, 74.2), 76.2, (67.1, 85.3), 74.0, (34.2, 74.2), 79.8, (67.1, 85.3), 64.3, (34.2, 74.2), 78.0, (67.1, 85.3)),
    ]
    n_bacc = sum(1 for r in t2_rows if abs(r[12] - 0.5 * (r[4] + r[8])) <= 0.1 and abs(r[14] - 0.5 * (r[6] + r[10])) <= 0.1)
    n_eq = sum(1 for r in t2_rows if r[4] == r[8] == r[12] and r[6] == r[10] == r[14])
    n_copy = sum(1 for r in t2_rows if (abs(r[4] - r[8]) > 1.0 and r[5] == r[9]) or (abs(r[6] - r[10]) > 1.0 and r[7] == r[11]))

    w_errs, cp_errs, n_ge80, n_gt3x = [], [], 0, 0
    examples = []
    for r in t2_rows:
        for grp, ng, est, (clo, chi) in [("G1", r[2], r[12], r[13]), ("G2", r[3], r[14], r[15])]:
            p = est / 100.0
            bw = min(range(1, 200), key=lambda n: abs(wilson_ci(p, n)[0] - clo) + abs(wilson_ci(p, n)[1] - chi))
            we = abs(wilson_ci(p, bw)[0] - clo) + abs(wilson_ci(p, bw)[1] - chi)
            bc = min(range(1, 200), key=lambda n: abs(cp_ci(p, n)[0] - clo) + abs(cp_ci(p, n)[1] - chi))
            ce = abs(cp_ci(p, bc)[0] - clo) + abs(cp_ci(p, bc)[1] - chi)
            w_errs.append(we)
            cp_errs.append(ce)
            if bw >= 0.80 * ng:
                n_ge80 += 1
            if bw > 3.0 * (0.15 * ng):
                n_gt3x += 1
            if (r[0], r[1], grp) in {("VAS", "Moderate", "G1"), ("TSK", "Moderate", "G1"), ("TSK", "Moderate", "G2")}:
                examples.append((r[0], r[1], grp, ng, est, clo, chi, bw, we))
    print(f"  Rows with Acc == (Sens+Spec)/2 within 0.1 pp (both G1 & G2): {n_bacc}/17")
    print(f"  Rows with exact Sens == Spec == Acc in both G1 & G2:         {n_eq}/17")
    print(f"  Rows copying identical 95% CIs across differing metrics:     {n_copy}/17")
    print(f"  34 accuracy CIs: median |err| Wilson={np.median(w_errs):.2f} pp vs Clopper-Pearson={np.median(cp_errs):.2f} pp")
    print(f"  Implied Wilson n >= 80% of full subgroup N:                  {n_ge80}/34 (>3x stated 15% test split: {n_gt3x}/34)")
    for v, lv, g, ng, est, clo, chi, bw, we in examples:
        print(f"    Example (N>=20): {v} {lv} {g} (full N={ng}, 15%={0.15*ng:.1f}) Acc={est:.1f}% [{clo:.1f}-{chi:.1f}] -> Wilson n={bw} (err={we:.2f} pp)")
    print("  Table 2 vs S1 Table count mismatch: FIQ Moderate G2 = 10 (Table 2) vs 15 (S1 Table).")

    # -------------------------------------------------------------------------
    # 6. Exact MDE80 power bounds (n=108 vs 114)
    # -------------------------------------------------------------------------
    print(f"\n=== 6. EXACT MDE80 POWER BOUNDS (n1={n_ctrl_d}, n2={n_case_d}) ===")

    def mde80_d(alpha: float) -> float:
        df_t = n_ctrl_d + n_case_d - 2
        tcrit = stats.t.ppf(1.0 - alpha / 2.0, df=df_t)
        lo, hi = 0.0, 2.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            ncp = mid * math.sqrt((n_ctrl_d * n_case_d) / (n_ctrl_d + n_case_d))
            pw = stats.nct.sf(tcrit, df_t, ncp) + stats.nct.cdf(-tcrit, df_t, ncp)
            if pw < 0.80:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    for lbl, alpha in [("Single wavenumber (alpha=0.05)", 0.05), ("Bonferroni 467 wavenumbers", 0.05 / 467)]:
        d_mde = mde80_d(alpha)
        print(f"  {lbl:32s}: MDE80 d = {d_mde:.3f} (equiv Gaussian AUC = {stats.norm.cdf(d_mde / math.sqrt(2)):.3f})")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
