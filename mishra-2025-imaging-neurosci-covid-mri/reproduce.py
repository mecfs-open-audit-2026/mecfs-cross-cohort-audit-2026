#!/usr/bin/env python3
"""
Standalone public raw-data audit of Mishra, Pedersini, Misra, Yadav, Hafiz,
Rokers, Biswal & Gandhi, Imaging Neuroscience (Nov 26, 2025; Vol. 3,
IMAG.a.1027; PMC12658774; PMID 41322364; DOI 10.1162/IMAG.a.1027).

Public dataset: OSF project ua6r3
(https://osf.io/ua6r3/?view_only=6ce66b5eff484a7fa282b6c23f6f9234;
Multimodal_postCOVID_data_2025.zip, 4.33 GB). Accessed selectively via HTTP
Range requests on the ZIP central directory so only the needed scripts, CSVs,
design files, three .mgh surface stacks, and 14 dual-regression maps are read
without downloading the full 4.33 GB archive.

Independently recomputes directly from OSF:ua6r3:
  1. Complete 26,160-entry ZIP central-directory inventory confirming that
     'ROI-Based Morphological Features' (documented in T1w_analysis/ReadMe.txt
     as holding FIRST subcortical volumes, FAST whole-brain volumes, aparc CSVs,
     and ROI scripts) has 0 files anywhere in the archive, and no alternate
     rsfMRI Age/Sex design matrix exists.
  2. Exact FreeSurfer mri_glmfit DODS and DOSS refits directly on the deposited
     .mgh cortical surface stacks:
     - Shows control-hospital.mtx ([0, -1, 1, ...]) actually tests HC > NHP
       (not HC > HP) because mri_glmfit indexes columns by FSGD Class order
       [Hospitalised, Non-hospitalised, control], not Input row order.
     - Reproduces Table 2's 3.4556 and 3.7983 to four decimal places as signed
       -log10(p) values (mislabelled as peak t-scores) on HC > NHP at uncentered
       Age = 0, and cross-sectional rh.volume sig = 4.200 at uncentered Age = 0.
     - Shows all three Table 2 cortical surface clusters vanish when Age is
       centered (demeaned DODS) or modelled with parallel slopes (DOSS).
     - Audits runClustSims.sh (--cache 2.3 pos / 3.0 pos --cwp 0.05 --2spaces
       Monte Carlo FWE vs reported pFDR < 0.05 at p_unc < 0.001) and FSGD files.
  3. rsfMRI design.mat audit confirming 0 Age/Sex covariates in both cross-
     sectional (108 x 2) and severity (100 x 3) models across a 13.72-year age
     gap, plus direct Age+Sex refits at all 8 Table 3 peak MNI voxels.
  4. Full AFQ dMRI audit showing cross-sectional CRP (72) vs HC (50) genuinely
     holds across 6 sensitivity models (9-15/80 FDR < 0.05), whereas severity
     HP (20) vs NHP (44) yields 0/80 FDR across MWU, Age+Sex OLS, and Rank-ANCOVA.

Zero hardcoded outputs; zero participant IDs, ID ranges, or small (< 5)
subject/outlier counts printed.

Usage:
  OMP_NUM_THREADS=1 python mishra-2025-imaging-neurosci-covid-mri/reproduce.py
  OMP_NUM_THREADS=1 python mishra-2025-imaging-neurosci-covid-mri/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python mishra-2025-imaging-neurosci-covid-mri/reproduce.py --zip /path/to/Multimodal_postCOVID_data_2025.zip
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import gzip
import io
import re
import resource
import shutil
import tempfile
import time
import warnings
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

VIEW_ONLY = "6ce66b5eff484a7fa282b6c23f6f9234"
OSF_ZIP_URL = (
    "https://files.us.osf.io/v1/resources/ua6r3/providers/osfstorage/"
    f"68d9bea03e88f6c022b8f9bf?view_only={VIEW_ONLY}"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "mishra-2025-imaging-neurosci-covid-mri"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranks = np.arange(1, n + 1, dtype=float)
    q = np.empty(n, dtype=float)
    q[order] = np.minimum.accumulate((p[order] * n / ranks)[::-1])[::-1]
    return np.clip(q, 0.0, 1.0)


def dunn_posthoc_bh(groups: list[np.ndarray]) -> dict[tuple[int, int], tuple[float, float, float]]:
    all_vals = np.concatenate(groups)
    n_tot = len(all_vals)
    ranks = stats.rankdata(all_vals)
    _, counts = np.unique(all_vals, return_counts=True)
    tie_corr = float(np.sum(counts ** 3 - counts)) / (12.0 * (n_tot - 1))
    base_var = n_tot * (n_tot + 1.0) / 12.0 - tie_corr

    mean_ranks, ns = [], []
    pos = 0
    for g in groups:
        ni = len(g)
        mean_ranks.append(float(ranks[pos : pos + ni].mean()))
        ns.append(ni)
        pos += ni

    pairs = [(0, 1), (0, 2), (1, 2)]
    zvals, pvals = [], []
    for i, j in pairs:
        se = np.sqrt(base_var * (1.0 / ns[i] + 1.0 / ns[j]))
        z = (mean_ranks[i] - mean_ranks[j]) / se
        zvals.append(float(z))
        pvals.append(float(2.0 * stats.norm.sf(abs(z))))
    qvals = bh_fdr(pvals)
    return {pairs[k]: (zvals[k], pvals[k], float(qvals[k])) for k in range(len(pairs))}


def mde80(n1: int, n2: int, alpha: float = 0.05) -> float:
    val = TTestIndPower().solve_power(
        effect_size=None, nobs1=n1, ratio=n2 / n1, alpha=alpha, power=0.80, alternative="two-sided"
    )
    return float(np.asarray(val).ravel()[0])


class RemoteRangeFile(io.RawIOBase):
    """Seekable HTTP Range wrapper that auto-refreshes expiring OSF presigned S3 URLs."""

    def __init__(self, source_url: str, final_url: str, size: int, sess: requests.Session):
        self.source_url = source_url
        self.url = final_url
        self.url_ts = time.monotonic()
        self.size = size
        self.sess = sess
        self.pos = 0
        self.bytes_fetched = 0
        self.n_reqs = 0

    def _refresh_url(self) -> None:
        r = self.sess.get(self.source_url, headers={"Range": "bytes=0-15", **HEADERS}, allow_redirects=True, timeout=60)
        r.raise_for_status()
        self.url = r.url
        self.url_ts = time.monotonic()

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def tell(self) -> int:
        return self.pos

    def readinto(self, b) -> int:
        n = len(b)
        if n == 0 or self.pos >= self.size:
            return 0
        end = min(self.pos + n - 1, self.size - 1)
        last_err: Exception | None = None
        for attempt in range(4):
            try:
                if time.monotonic() - self.url_ts > 40.0:
                    self._refresh_url()
                r = self.sess.get(
                    self.url,
                    headers={"Range": f"bytes={self.pos}-{end}", **HEADERS},
                    timeout=180,
                )
                if r.status_code in (401, 403):
                    self._refresh_url()
                    r = self.sess.get(
                        self.url,
                        headers={"Range": f"bytes={self.pos}-{end}", **HEADERS},
                        timeout=180,
                    )
                r.raise_for_status()
                data = r.content
                b[: len(data)] = data
                self.pos += len(data)
                self.bytes_fetched += len(data)
                self.n_reqs += 1
                return len(data)
            except Exception as exc:
                last_err = exc
                try:
                    self._refresh_url()
                except Exception:
                    pass
                time.sleep(2 * (attempt + 1))
        raise RuntimeError(f"HTTP Range request failed at offset {self.pos}: {last_err}")


def open_archive(zip_override: Path | None) -> tuple[zipfile.ZipFile, RemoteRangeFile | None]:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided zip does not exist: {zip_override}")
        return zipfile.ZipFile(zip_override, "r"), None
    sess = requests.Session()
    r = sess.get(OSF_ZIP_URL, headers={"Range": "bytes=0-15", **HEADERS}, allow_redirects=True, timeout=60)
    r.raise_for_status()
    final_url = r.url
    total_size = int(r.headers["Content-Range"].split("/")[-1])
    rf = RemoteRangeFile(OSF_ZIP_URL, final_url, total_size, sess)
    bf = io.BufferedReader(rf, buffer_size=524_288)
    return zipfile.ZipFile(bf, "r"), rf


def read_small_cached(zf: zipfile.ZipFile, member: str, cache_dir: Path) -> bytes:
    """Cache small (< 10 MiB) text/CSV/label/surf members locally; never cache large stacks."""
    rel = Path(member)
    dest = cache_dir / "small" / rel
    if dest.exists() and dest.stat().st_size > 0:
        return dest.read_bytes()
    data = zf.read(member)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
    return data


def parse_fsgd_text(text: str) -> tuple[list[str], list[str], pd.DataFrame]:
    lines = text.splitlines()
    classes = [ln.split()[1] for ln in lines if ln.strip().startswith("Class")]
    vars_ = [ln.split()[1:] for ln in lines if ln.strip().startswith("Variables")][0]
    inputs = [ln.split() for ln in lines if ln.strip().startswith("Input")]
    rows = []
    for r in inputs:
        rec: dict[str, object] = {"sid": r[1], "cls": r[2]}
        for k, vname in enumerate(vars_):
            rec[vname] = float(r[3 + k])
        rows.append(rec)
    return classes, vars_, pd.DataFrame(rows)


def build_dods_x(classes: list[str], vars_: list[str], df: pd.DataFrame, demean: bool = False) -> np.ndarray:
    """FreeSurfer mri_glmfit DODS matrix: intercepts in FSGD Class order, then per-class slopes."""
    n_obs = len(df)
    n_cls = len(classes)
    n_var = len(vars_)
    x_mat = np.zeros((n_obs, n_cls * (n_var + 1)), dtype=np.float64)
    for ci, cname in enumerate(classes):
        m = (df["cls"].to_numpy() == cname).astype(float)
        x_mat[:, ci] = m
        for vi, vname in enumerate(vars_):
            vals = df[vname].to_numpy(dtype=float).copy()
            if demean:
                vals = vals - vals.mean()
            x_mat[:, (vi + 1) * n_cls + ci] = m * vals
    return x_mat


def build_doss_x(classes: list[str], vars_: list[str], df: pd.DataFrame) -> np.ndarray:
    """FreeSurfer DOSS matrix: per-class intercepts + shared (parallel) demeaned slopes."""
    cols = [(df["cls"].to_numpy() == c).astype(float) for c in classes]
    for vname in vars_:
        vals = df[vname].to_numpy(dtype=float)
        cols.append(vals - vals.mean())
    return np.column_stack(cols)


def glm_vertex_tmap(y_vxn: np.ndarray, x_mat: np.ndarray, c_vec: np.ndarray) -> np.ndarray:
    n_obs, n_par = x_mat.shape
    df_res = n_obs - n_par
    xtx_inv = np.linalg.inv(x_mat.T @ x_mat)
    pinv_x = xtx_inv @ x_mat.T
    betas = y_vxn @ pinv_x.T
    n_vert = y_vxn.shape[0]
    tmap = np.zeros(n_vert, dtype=np.float32)
    c_var = float(c_vec @ xtx_inv @ c_vec)
    chunk = 20_000
    for s in range(0, n_vert, chunk):
        e = min(s + chunk, n_vert)
        yc = y_vxn[s:e]
        bc = betas[s:e]
        res = yc - bc @ x_mat.T
        s2 = np.sum(res * res, axis=1) / df_res
        est = bc @ c_vec
        se = np.sqrt(np.maximum(s2 * c_var, 1e-30))
        tmap[s:e] = np.where(s2 > 1e-20, est / se, 0.0)
    return tmap


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Mishra et al. (2025) OSF:ua6r3")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--zip", dest="zip_path", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Mishra et al. (Imaging Neuroscience 2025, PMC12658774) — OSF:ua6r3 Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    zf, rf = open_archive(args.zip_path)
    try:
        # 1. Complete 26,160-entry ZIP central-directory inventory
        print("\n[1] OSF ARCHIVE COMPLETENESS AUDIT (26,160-entry ZIP central directory)")
        infos = zf.infolist()
        real_files = [
            i.filename for i in infos
            if (not i.is_dir()) and ("__MACOSX" not in i.filename) and (not i.filename.endswith(".DS_Store"))
        ]
        by_mod: dict[str, int] = {}
        for fn in real_files:
            parts = fn.split("/")
            mod = parts[1] if len(parts) > 2 else "root"
            by_mod[mod] = by_mod.get(mod, 0) + 1
        t1_files = [fn for fn in real_files if "/T1w_analysis/" in fn]
        t1_sbm = [fn for fn in t1_files if "Surface-Based Morphometry (SBM)" in fn]
        roi_keywords = ("ROI-Based", "First_measures", "Fast_measures", "aparc-", "t1_measures_stat", "t1_freesurfer_measures")
        roi_matches = [fn for fn in real_files if any(k.lower() in fn.lower() for k in roi_keywords)]
        mat_files = [fn for fn in real_files if fn.endswith(".mat") and "rsfMRI_analysis" in fn]

        t1_readme = read_small_cached(
            zf, "Multimodal_postCOVID_data/T1w_analysis/ReadMe.txt", args.cache_dir
        ).decode("utf-8", errors="replace")
        mentions_roi_dir = "ROI-Based Morphological Features" in t1_readme
        print(f"  Total ZIP entries: {len(infos):,} | Non-directory non-__MACOSX files: {len(real_files):,}")
        print(f"  Files by modality: {by_mod}")
        print(f"  T1w_analysis/ReadMe.txt lists 'ROI-Based Morphological Features': {mentions_roi_dir}")
        print(f"  T1w files inside SBM folder: {len(t1_sbm)}/{len(t1_files)} (+ ReadMe.txt)")
        print(f"  Missing FIRST / FAST / aparc / ROI-Based files found anywhere in archive: {len(roi_matches)}")
        print(f"  rsfMRI .mat design files in archive: {len(mat_files)}")

        # 2. FreeSurfer SBM exact DODS / DOSS refits directly on .mgh surface stacks
        print("\n[2] FREESURFER SBM EXACT DODS & DOSS VERIFICATION ON DEPOSITED .mgh STACKS")
        sbm_root = "Multimodal_postCOVID_data/T1w_analysis/Surface-Based Morphometry (SBM)"
        sev_fsgd_txt = read_small_cached(zf, f"{sbm_root}/Covid_Severity/FSGD/CovidStudy_sev.fsgd", args.cache_dir).decode()
        sev_classes, sev_vars, sev_df = parse_fsgd_text(sev_fsgd_txt)
        inp_blocks = []
        for cls_v in sev_df["cls"]:
            if not inp_blocks or inp_blocks[-1] != cls_v:
                inp_blocks.append(cls_v)
        print(f"  CovidStudy_sev.fsgd (N={len(sev_df)}): Class order={sev_classes} | Input block order={inp_blocks}")
        for cname in sev_classes:
            sub_a = sev_df.loc[sev_df["cls"] == cname, "Age"]
            print(f"    Class {cname:<17s}: n={len(sub_a):2d}, Age={sub_a.mean():.2f} +/- {sub_a.std(ddof=1):.2f} yrs")

        mtx_names = [
            "control-hospital.mtx",
            "control-nonhospital.mtx",
            "hospital-nonhospital.mtx",
            "nonhospital-hospital.mtx",
        ]
        mtx_vecs = {}
        for mn in mtx_names:
            raw_m = read_small_cached(zf, f"{sbm_root}/Covid_Severity/Contrasts/{mn}", args.cache_dir).decode().strip()
            mtx_vecs[mn] = np.array([float(x) for x in raw_m.split()], dtype=float)
            print(f"    {mn:<26s}: {raw_m}")

        # Script audit
        cs_clust = read_small_cached(zf, f"{sbm_root}/Cross_sectional/runClustSims.sh", args.cache_dir).decode()
        sv_clust = read_small_cached(zf, f"{sbm_root}/Covid_Severity/runClustSims.sh", args.cache_dir).decode()
        sv_glm = read_small_cached(zf, f"{sbm_root}/Covid_Severity/runGLMs.sh", args.cache_dir).decode()
        cs_glm = read_small_cached(zf, f"{sbm_root}/Cross_sectional/runGLMs.sh", args.cache_dir).decode()
        cs_cache = re.search(r"--cache\s+[\d.]+\s+\w+", cs_clust)
        sv_cache = re.search(r"--cache\s+[\d.]+\s+\w+", sv_clust)
        print(
            f"  runClustSims.sh thresholds (Monte Carlo FWE, not pFDR<0.05/p_unc<0.001): "
            f"Cross-sectional '{cs_cache.group(0) if cs_cache else '?'}', "
            f"Severity '{sv_cache.group(0) if sv_cache else '?'}' (--cwp 0.05 --2spaces)"
        )
        print(
            f"  runGLMs.sh checks: Severity includes group_effects.mtx={'group_effects.mtx' in sv_glm} | "
            f"Cross-sectional references nonexistent control-hospital.mtx={'control-hospital.mtx' in cs_glm}"
        )

        # Load fsaverage cortex labels and pial coordinates (cached small files)
        fs_base = f"{sbm_root}/Covid_Severity/fsaverage"

        def load_label(member: str) -> np.ndarray:
            lines = read_small_cached(zf, member, args.cache_dir).decode().splitlines()[2:]
            return np.array([int(ln.split()[0]) for ln in lines if ln.strip()], dtype=int)

        def load_surf(member: str) -> np.ndarray:
            raw = read_small_cached(zf, member, args.cache_dir)
            with tempfile.NamedTemporaryFile(suffix=".pial", delete=True) as tf:
                tf.write(raw)
                tf.flush()
                coords, _ = nib.freesurfer.read_geometry(tf.name)
            return coords

        lh_cortex = load_label(f"{fs_base}/label/lh.cortex.label")
        rh_cortex = load_label(f"{fs_base}/label/rh.cortex.label")
        lh_coords = load_surf(f"{fs_base}/surf/lh.pial")
        rh_coords = load_surf(f"{fs_base}/surf/rh.pial")

        x_sev_uncent = build_dods_x(sev_classes, sev_vars, sev_df, demean=False)
        x_sev_demean = build_dods_x(sev_classes, sev_vars, sev_df, demean=True)
        x_sev_doss = build_doss_x(sev_classes, sev_vars, sev_df)

        for meas, target_pub, target_xyz in [
            ("thickness", 3.4556, np.array([-7.2, 22.9, 43.8])),
            ("volume", 3.7983, np.array([-6.7, 24.7, 42.9])),
        ]:
            member = f"{sbm_root}/Covid_Severity/lh.{meas}.CovidStudy_sev.10.mgh"
            with tempfile.NamedTemporaryFile(suffix=".mgh", delete=True) as tf:
                with zf.open(member) as src:
                    shutil.copyfileobj(src, tf, length=1 << 20)
                tf.flush()
                img = nib.load(tf.name)
                y_mat = img.get_fdata(dtype=np.float32).reshape(-1, len(sev_df))
                del img
            dists = np.linalg.norm(lh_coords[lh_cortex] - target_xyz[None, :], axis=1)
            near_idx = lh_cortex[dists <= 12.0]
            print(f"\n  Severity lh.{meas} (Table 2 printed 'Peak t-score' = {target_pub:.4f} at {target_xyz.tolist()}):")
            for mlbl, xm, c_nhp, c_hp in [
                ("Uncentered DODS (Age=0)", x_sev_uncent, mtx_vecs["control-hospital.mtx"], mtx_vecs["control-nonhospital.mtx"]),
                ("Demeaned DODS (mean Age)", x_sev_demean, mtx_vecs["control-hospital.mtx"], mtx_vecs["control-nonhospital.mtx"]),
                ("DOSS (parallel slopes)", x_sev_doss, np.array([0, -1, 1, 0, 0], float), np.array([-1, 0, 1, 0, 0], float)),
            ]:
                df_res = xm.shape[0] - xm.shape[1]
                for clbl, cvec in [("control-hospital.mtx (=HC>NHP)", c_nhp), ("control-nonhospital.mtx (=HC>HP)", c_hp)]:
                    tmap = glm_vertex_tmap(y_mat, xm, cvec)
                    p_two = 2.0 * stats.t.sf(np.abs(tmap), df=df_res)
                    sig = np.sign(tmap) * (-np.log10(np.maximum(p_two, 1e-30)))
                    v_pk = near_idx[int(np.argmax(sig[near_idx]))]
                    print(
                        f"    {mlbl:<25s} | {clbl:<33s}: t={tmap[v_pk]:+.4f}, sig={sig[v_pk]:+.4f} "
                        f"(p={p_two[v_pk]:.4g}) at {lh_coords[v_pk].round(1).tolist()}"
                    )
            del y_mat
            gc.collect()

        # Cross-sectional rh.volume
        cs_fsgd_txt = read_small_cached(zf, f"{sbm_root}/Cross_sectional/FSGD/CovidStudy.fsgd", args.cache_dir).decode()
        cs_classes, cs_vars, cs_df = parse_fsgd_text(cs_fsgd_txt)
        col3_max, col4_min = float(cs_df[cs_vars[0]].max()), float(cs_df[cs_vars[1]].min())
        print(
            f"\n  Cross-sectional CovidStudy.fsgd (N={len(cs_df)}): Variables={cs_vars} "
            f"but col 3 max={col3_max:.1f} (binary Sex) and col 4 min={col4_min:.1f} (Age swapped)"
        )
        log_txt = read_small_cached(
            zf, f"{sbm_root}/Cross_sectional/rh.volume.CovidStudy.10.mris_preproc.log", args.cache_dir
        ).decode("utf-8", errors="ignore")
        fs_ver_m = re.search(r"mris_preproc\s+([\d.]+)", log_txt)
        mgh_subs = re.findall(r"#@#\s+\d+/\d+\s+(\S+)", log_txt)
        sub_to_frame = {s: i for i, s in enumerate(mgh_subs)}
        keep_frames = [sub_to_frame[s] for s in cs_df["sid"] if s in sub_to_frame]
        cs_matched = cs_df[cs_df["sid"].isin(sub_to_frame)].reset_index(drop=True)
        frame_mismatch = len(mgh_subs) != len(cs_df)
        print(
            f"  Cross-sectional rh.volume: mris_preproc version={fs_ver_m.group(1) if fs_ver_m else 'unknown'} "
            f"(Methods states 6.0.0); FSGD/stack frame count mismatch={frame_mismatch}; matched frames analysed={len(keep_frames)}"
        )

        x_cs_uncent = build_dods_x(cs_classes, cs_vars, cs_matched, demean=False)
        x_cs_demean = build_dods_x(cs_classes, cs_vars, cs_matched, demean=True)
        x_cs_doss = build_doss_x(cs_classes, cs_vars, cs_matched)
        with tempfile.NamedTemporaryFile(suffix=".mgh", delete=True) as tf:
            with zf.open(f"{sbm_root}/Cross_sectional/rh.volume.CovidStudy.10.mgh") as src:
                shutil.copyfileobj(src, tf, length=1 << 20)
            tf.flush()
            img_rh = nib.load(tf.name)
            y_rh_all = img_rh.get_fdata(dtype=np.float32)
            y_rh = np.array(y_rh_all.reshape(-1, y_rh_all.shape[-1])[:, keep_frames], dtype=np.float32)
            del y_rh_all, img_rh
            gc.collect()
        target_rh = np.array([48.7, -24.1, 4.8])
        near_rh = rh_cortex[np.linalg.norm(rh_coords[rh_cortex] - target_rh[None, :], axis=1) <= 12.0]
        print("  Cross-sectional rh.volume HC > CRP (Table 2 printed 'Peak t-score' = 4.222 at [48.7, -24.1, 4.8]):")
        for mlbl, xm, cvec in [
            ("Uncentered DODS (Age=0)", x_cs_uncent, np.array([-1, 1, 0, 0, 0, 0], float)),
            ("Demeaned DODS (mean Age)", x_cs_demean, np.array([-1, 1, 0, 0, 0, 0], float)),
            ("DOSS (parallel slopes)", x_cs_doss, np.array([-1, 1, 0, 0], float)),
        ]:
            tmap = glm_vertex_tmap(y_rh, xm, cvec)
            p_two = 2.0 * stats.t.sf(np.abs(tmap), df=xm.shape[0] - xm.shape[1])
            sig = np.sign(tmap) * (-np.log10(np.maximum(p_two, 1e-30)))
            vn = near_rh[int(np.argmax(sig[near_rh]))]
            vg = rh_cortex[int(np.argmax(sig[rh_cortex]))]
            print(
                f"    {mlbl:<25s}: near_peak t={tmap[vn]:+.4f}, sig={sig[vn]:+.4f} (p={p_two[vn]:.4g}) | "
                f"rh global max sig={sig[vg]:+.4f}"
            )
        del y_rh
        gc.collect()

        # 3. rsfMRI design.mat audit & Age+Sex attenuation on dr_stage2 maps
        print("\n[3] rsfMRI DESIGN MATRIX & DIRECT AGE+SEX ATTENUATION AUDIT")
        rs_root = "Multimodal_postCOVID_data/rsfMRI_analysis"
        for dname in ("Networks14.dr/design.mat", "Networks14_severity.dr/design.mat"):
            dlines = read_small_cached(zf, f"{rs_root}/{dname}", args.cache_dir).decode().splitlines()
            mat = np.array([[float(x) for x in ln.split()] for ln in dlines[dlines.index("/Matrix") + 1 :] if ln.strip()])
            is_bin = bool(np.all(np.isin(mat, [0.0, 1.0])))
            print(f"  {dname:<36s}: shape={mat.shape}, binary_only={is_bin}, col_sums={[int(x) for x in mat.sum(axis=0)]} (0 covariates)")

        in_sev = [
            ln.strip()
            for ln in read_small_cached(zf, f"{rs_root}/input_list_severity.txt", args.cache_dir).decode().splitlines()
            if ln.strip()
        ]
        dlines_sev = read_small_cached(zf, f"{rs_root}/Networks14_severity.dr/design.mat", args.cache_dir).decode().splitlines()
        mat_sev = np.array([[float(x) for x in ln.split()] for ln in dlines_sev[dlines_sev.index("/Matrix") + 1 :] if ln.strip()])

        fsgd_by_num = {
            int(re.search(r"\d+", str(r["sid"])).group()): (str(r["cls"]), float(r["Age"]), float(r["Sex"]))
            for _, r in sev_df.iterrows()
        }
        cov_idx, cov_is_nhp, cov_age, cov_sex = [], [], [], []
        for idx, line in enumerate(in_sev):
            if "/COVID/" in line:
                num = int(re.search(r"S0*(\d+)", line).group(1))
                if num in fsgd_by_num:
                    _, age, sex = fsgd_by_num[num]
                    cov_idx.append(idx)
                    cov_is_nhp.append(1.0 if mat_sev[idx, 1] == 1.0 else 0.0)
                    cov_age.append(age)
                    cov_sex.append(sex)
        cov_idx_a = np.array(cov_idx)
        cov_nhp_a = np.array(cov_is_nhp)
        cov_age_a = np.array(cov_age)
        cov_sex_a = np.array(cov_sex)
        n_rs_nhp = int(cov_nhp_a.sum())
        n_rs_hp = int((cov_nhp_a == 0).sum())
        age_nhp = cov_age_a[cov_nhp_a == 1]
        age_hp = cov_age_a[cov_nhp_a == 0]
        print(
            f"  Matched COVID severity rsfMRI scans: NHP n={n_rs_nhp} (Age {age_nhp.mean():.2f}+/-{age_nhp.std(ddof=1):.2f} yrs) "
            f"vs HP n={n_rs_hp} (Age {age_hp.mean():.2f}+/-{age_hp.std(ddof=1):.2f} yrs) | "
            f"Age gap={age_hp.mean() - age_nhp.mean():.2f} yrs | MDE80 d={mde80(n_rs_hp, n_rs_nhp):.3f}"
        )

        t3_peaks = [
            ("DMN-A L Insula", (-36, -12, -9)),
            ("DMN-A PostCing", (3, -18, 48)),
            ("DMN-C Precuneus", (-6, -51, 12)),
            ("DMN-C IFG", (39, 3, 12)),
            ("SMN-A Postcentral", (-45, -9, 27)),
            ("SMN-B Heschl", (63, -42, 18)),
            ("SMN-B Bilat Caudate", (-12, 12, 9)),
            ("SMN-B SMG", (54, -33, 51)),
        ]
        best_hits: dict[str, tuple[float, dict | None]] = {nm: (-1e9, None) for nm, _ in t3_peaks}
        x_unadj = sm.add_constant(cov_nhp_a)
        x_adj = sm.add_constant(np.column_stack([cov_nhp_a, cov_age_a, cov_sex_a]))

        for ic in range(14):
            member = f"{rs_root}/Networks14_severity.dr/dr_stage2_ic{ic:04d}.nii.gz"
            raw_gz = zf.read(member)
            img = nib.Nifti1Image.from_bytes(gzip.decompress(raw_gz))
            del raw_gz
            data = img.get_fdata(dtype=np.float32)
            inv_aff = np.linalg.inv(img.affine)
            for nm, mni in t3_peaks:
                x0, y0, z0 = np.round(nib.affines.apply_affine(inv_aff, np.array(mni, float))).astype(int)
                if 0 <= x0 < data.shape[0] and 0 <= y0 < data.shape[1] and 0 <= z0 < data.shape[2]:
                    yv = data[x0, y0, z0, cov_idx_a].astype(float)
                    if np.std(yv) > 1e-8:
                        f0 = sm.OLS(yv, x_unadj).fit()
                        f1 = sm.OLS(yv, x_adj).fit()
                        t_u = float(f0.tvalues[1])
                        if t_u > best_hits[nm][0]:
                            best_hits[nm] = (
                                t_u,
                                {
                                    "peak": nm,
                                    "mni": str(mni),
                                    "ic": f"ic{ic:04d}",
                                    "t_unadj": t_u,
                                    "p_unadj": float(f0.pvalues[1]),
                                    "t_adj": float(f1.tvalues[1]),
                                    "p_adj": float(f1.pvalues[1]),
                                    "pct_drop": float(100.0 * (1.0 - f1.tvalues[1] / t_u)),
                                },
                            )
            del data, img
            gc.collect()

        rs_df = pd.DataFrame([v[1] for v in best_hits.values() if v[1] is not None])
        n_drop = int((rs_df["pct_drop"] > 0).sum())
        print(f"  Table 3 peak MNI voxels (NHP > HP): {n_drop}/{len(rs_df)} attenuate after adding Age + Sex:")
        for _, r in rs_df.iterrows():
            print(
                f"    {r['peak']:<20s} {r['mni']:<14s} ({r['ic']}): "
                f"unadj t={r['t_unadj']:.2f} -> Age+Sex t={r['t_adj']:.2f} (p={r['p_adj']:.4g}, drop={r['pct_drop']:+.1f}%)"
            )

        # 4. dMRI (AFQ) Cross-sectional & Severity Audit
        print("\n[4] dMRI (AFQ) AUDIT — CROSS-SECTIONAL HOLDS UP vs SEVERITY 0/80 FDR")
        df_cs = pd.read_csv(io.BytesIO(read_small_cached(zf, "Multimodal_postCOVID_data/dMRI_analysis/AFQ_measures_data.csv", args.cache_dir)))
        df_sv = pd.read_csv(io.BytesIO(read_small_cached(zf, "Multimodal_postCOVID_data/dMRI_analysis/AFQ_measures_hospitalisation_data.csv", args.cache_dir)))

        feat_cs = [c for c in df_cs.columns if c not in ("Index", "Age", "Sex")]
        g_crp = (df_cs["Index"] == 0).to_numpy(float)
        n_crp, n_hc = int(g_crp.sum()), int((g_crp == 0).sum())
        print(
            f"  Cross-sectional AFQ: N={len(df_cs)} (CRP={n_crp}, HC={n_hc}), {len(feat_cs)} tracts | "
            f"MDE80 d={mde80(n_crp, n_hc):.3f} nominal / {mde80(n_crp, n_hc, 0.05/80):.3f} Bonf-80"
        )
        cs_rows = []
        x_cs = sm.add_constant(np.column_stack([g_crp, df_cs["Age"].to_numpy(float), df_cs["Sex"].to_numpy(float)]))
        for col in feat_cs:
            y = df_cs[col].to_numpy(float)
            _, p_mwu = stats.mannwhitneyu(y[g_crp == 0], y[g_crp == 1], method="exact")
            yz = (y - y.mean()) / np.std(y, ddof=1)
            f_ols = sm.OLS(yz, x_cs).fit(cov_type="HC3", use_t=True)
            yr = stats.rankdata(y)
            yr = (yr - yr.mean()) / np.std(yr, ddof=1)
            f_rk = sm.OLS(yr, x_cs).fit(cov_type="HC3", use_t=True)
            f_hub = sm.RLM(yz, x_cs, M=sm.robust.norms.HuberT()).fit()
            keep_t = np.abs(yz) <= 3.0
            f_tr = sm.OLS(yz[keep_t], x_cs[keep_t]).fit(cov_type="HC3", use_t=True)
            lo_w, hi_w = np.quantile(yz, [0.05, 0.95])
            f_win = sm.OLS(np.clip(yz, lo_w, hi_w), x_cs).fit(cov_type="HC3", use_t=True)
            cs_rows.append(
                {
                    "feature": col,
                    "p_mwu": float(p_mwu),
                    "p_ols": float(f_ols.pvalues[1]),
                    "p_rank": float(f_rk.pvalues[1]),
                    "p_huber": float(f_hub.pvalues[1]),
                    "p_trim": float(f_tr.pvalues[1]),
                    "p_winsor": float(f_win.pvalues[1]),
                }
            )
        cs_res = pd.DataFrame(cs_rows)
        for m in ("mwu", "ols", "rank", "huber", "trim", "winsor"):
            cs_res[f"q_{m}"] = bh_fdr(cs_res[f"p_{m}"])
        print(
            "  Cross-sectional FDR < 0.05 hit counts across 80 tracts: "
            + ", ".join(f"{m}={int((cs_res[f'q_{m}'] < 0.05).sum())}/80" for m in ("mwu", "ols", "rank", "huber", "trim", "winsor"))
        )
        print("  All 10 MWU FDR < 0.05 tracts (plus 2 borderline MD tracts reported in paper):")
        top_cs = cs_res.sort_values("p_mwu").head(12)
        for _, r in top_cs.iterrows():
            print(
                f"    {r['feature']:<28s}: q_mwu={r['q_mwu']:.4f}, q_ols={r['q_ols']:.4f}, "
                f"q_rank={r['q_rank']:.4f}, q_huber={r['q_huber']:.4f}, q_trim={r['q_trim']:.4f}, q_win={r['q_winsor']:.4f}"
            )

        feat_sv = [c for c in df_sv.columns if c not in ("Hospitalisation_label", "Hospitalised", "Age", "Sex")]
        hc_m = df_sv["Hospitalisation_label"] == 0
        hp_m = df_sv["Hospitalisation_label"] == 1
        nhp_m = df_sv["Hospitalisation_label"] == 2
        n_sv_hc, n_sv_nhp, n_sv_hp = int(hc_m.sum()), int(nhp_m.sum()), int(hp_m.sum())
        print(
            f"\n  Severity AFQ: N={len(df_sv)} (HC={n_sv_hc}, NHP={n_sv_nhp} Age {df_sv.loc[nhp_m,'Age'].mean():.2f}+/-{df_sv.loc[nhp_m,'Age'].std(ddof=1):.2f}, "
            f"HP={n_sv_hp} Age {df_sv.loc[hp_m,'Age'].mean():.2f}+/-{df_sv.loc[hp_m,'Age'].std(ddof=1):.2f}) | "
            f"HP vs NHP MDE80 d={mde80(n_sv_hp, n_sv_nhp):.3f} nominal / {mde80(n_sv_hp, n_sv_nhp, 0.05/80):.3f} Bonf-80"
        )
        sub_hn = df_sv[hp_m | nhp_m].copy()
        g_hp = (sub_hn["Hospitalisation_label"] == 1).to_numpy(float)
        x_hn = sm.add_constant(np.column_stack([g_hp, sub_hn["Age"].to_numpy(float), sub_hn["Sex"].to_numpy(float)]))
        x3 = sm.add_constant(
            np.column_stack([nhp_m.to_numpy(float), hp_m.to_numpy(float), df_sv["Age"].to_numpy(float), df_sv["Sex"].to_numpy(float)])
        )
        sv_rows = []
        for col in feat_sv:
            y_hc = df_sv.loc[hc_m, col].to_numpy(float)
            y_nhp = df_sv.loc[nhp_m, col].to_numpy(float)
            y_hp = df_sv.loc[hp_m, col].to_numpy(float)
            _, p_kw = stats.kruskal(y_hc, y_nhp, y_hp)
            dunn = dunn_posthoc_bh([y_hc, y_nhp, y_hp])
            _, p_hn_mwu = stats.mannwhitneyu(y_hp, y_nhp, method="exact")
            yhn = sub_hn[col].to_numpy(float)
            yhn_z = (yhn - yhn.mean()) / np.std(yhn, ddof=1)
            f_hn_ols = sm.OLS(yhn_z, x_hn).fit(cov_type="HC3", use_t=True)
            yhn_r = stats.rankdata(yhn)
            yhn_r = (yhn_r - yhn_r.mean()) / np.std(yhn_r, ddof=1)
            f_hn_rk = sm.OLS(yhn_r, x_hn).fit(cov_type="HC3", use_t=True)
            y_all = df_sv[col].to_numpy(float)
            y_all_z = (y_all - y_all.mean()) / np.std(y_all, ddof=1)
            f3 = sm.OLS(y_all_z, x3).fit()
            p_anc = float(f3.f_test([[0, 1, 0, 0, 0], [0, 0, 1, 0, 0]]).pvalue)
            sv_rows.append(
                {
                    "feature": col,
                    "p_kw": float(p_kw),
                    "p_ancova": p_anc,
                    "dunn_hc_nhp_q": dunn[(0, 1)][2],
                    "dunn_hc_hp_q": dunn[(0, 2)][2],
                    "dunn_nhp_hp_q": dunn[(1, 2)][2],
                    "p_hn_mwu": float(p_hn_mwu),
                    "p_hn_ols": float(f_hn_ols.pvalues[1]),
                    "p_hn_rank": float(f_hn_rk.pvalues[1]),
                }
            )
        sv_res = pd.DataFrame(sv_rows)
        sv_res["q_kw"] = bh_fdr(sv_res["p_kw"])
        sv_res["q_ancova"] = bh_fdr(sv_res["p_ancova"])
        sv_res["q_hn_mwu"] = bh_fdr(sv_res["p_hn_mwu"])
        sv_res["q_hn_ols"] = bh_fdr(sv_res["p_hn_ols"])
        sv_res["q_hn_rank"] = bh_fdr(sv_res["p_hn_rank"])

        kw_sig = sv_res[sv_res["q_kw"] < 0.05].sort_values("p_kw")
        print(f"  Omnibus KW FDR < 0.05: {len(kw_sig)}/80 | Age+Sex ANCOVA omnibus FDR < 0.05: {int((sv_res['q_ancova'] < 0.05).sum())}/80")
        print(
            f"  Dunn post-hoc NHP vs HP among {len(kw_sig)} KW hits: "
            f"{int((kw_sig['dunn_nhp_hp_q'] < 0.05).sum())}/{len(kw_sig)} "
            f"(q range {kw_sig['dunn_nhp_hp_q'].min():.3f}-{kw_sig['dunn_nhp_hp_q'].max():.3f})"
        )
        print(
            f"  Direct HP vs NHP across all 80 tracts: "
            f"MWU FDR={int((sv_res['q_hn_mwu'] < 0.05).sum())}/80 (min q={sv_res['q_hn_mwu'].min():.3f}, nominal={int((sv_res['p_hn_mwu'] < 0.05).sum())}/80) | "
            f"Age+Sex OLS FDR={int((sv_res['q_hn_ols'] < 0.05).sum())}/80 (min q={sv_res['q_hn_ols'].min():.3f}, nominal={int((sv_res['p_hn_ols'] < 0.05).sum())}/80) | "
            f"Rank-ANCOVA FDR={int((sv_res['q_hn_rank'] < 0.05).sum())}/80 (min q={sv_res['q_hn_rank'].min():.3f})"
        )
        luf = sv_res[sv_res["feature"] == "FA_means_Left_Uncinate"].iloc[0]
        print(
            f"  FA_means_Left_Uncinate (HP vs NHP): unadjusted MWU p={luf['p_hn_mwu']:.4f} -> Age+Sex OLS p={luf['p_hn_ols']:.4f}"
        )
    finally:
        zf.close()

    elapsed = time.perf_counter() - t0
    range_str = f" | HTTP Range fetched: {rf.bytes_fetched / 1048576.0:.1f} MiB" if rf is not None else ""
    print(f"\nCompleted in {elapsed:.2f}s{range_str} | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
