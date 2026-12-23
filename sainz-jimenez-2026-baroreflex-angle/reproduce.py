#!/usr/bin/env python3
"""
Standalone public raw-data audit of Sainz-Jimenez, Romero Fragoso, Salazar
Calderon, ..., Estanol & Aceves-Buendia, Frontiers in Cardiovascular Medicine
(Jul 14, 2026; Vol. 13, 1830347; PMC13410891; PMID 42524295;
DOI 10.3389/fcvm.2026.1830347).

Public dataset: OSF project hb6mn (https://osf.io/hb6mn/; 50 paired supine and
active-standing Finapres beat-to-beat sequence CSVs analysed: 36 Long COVID
patients and 14 controls).

Independently recomputes directly from the public OSF archive:
  1. Archive format inventory (50 paired recordings analysed; 100% CSV format
     separation between the 14 two-column seconds-formatted control exports and
     36 multi-column millisecond patient exports, plus quantization step sizes).
  2. Reproduction of the geometric baroreflex angle theta (leading PCA
     eigenvector / 95% confidence ellipse major-axis angle on (dSBP, dIBI/10),
     algebraically identical to conic cot(2*theta) = (A* - C*) / B* when
     Cov > 0) and Table 1 subgroup means and HRV correlations.
  3. Zero-covariance spread-ratio check: gamma = SD(dIBI) / (10 * SD(dSBP))
     tracks theta (Spearman rho = 0.958 supine, 0.968 standing), matches
     50/50 supine < 40 deg and < 45 deg classifications, and gives standing
     AUROC 0.921 vs theta 0.901.
  4. Beat-to-beat decoupling stress tests (half-window circular shift, 50
     random circular shifts >= 30 beats, and 50 beat shuffles) reporting both
     folded [0, 90] deg and unfolded (-45, 135] deg theta alongside
     covariance-based measures (OLS regression BRS, lag-0 r(dSBP, dIBI),
     Baroreflex Effectiveness Index) and Sequence BRS slope.
  5. Distribution check for log(gamma) and theta in the 36 paired patients
     (Shapiro-Wilk tests + 10,000-draw unimodal log-normal simulation).
  6. Unshifted beat-to-beat correlation, raw resting HR / HRV / BRS
     differences in the deposited files, and two-sample MDE80 power.

Zero hardcoded outputs; zero folder IDs, filenames, individual rows, or small
(< 5) clinical subgroup counts printed.

Usage:
  OMP_NUM_THREADS=1 python sainz-jimenez-2026-baroreflex-angle/reproduce.py
  OMP_NUM_THREADS=1 python sainz-jimenez-2026-baroreflex-angle/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python sainz-jimenez-2026-baroreflex-angle/reproduce.py --zip /path/to/hb6mn-osfstorage-archive.zip
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import resource
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")

OSF_ZIP_URL = "https://files.osf.io/v1/resources/hb6mn/providers/osfstorage/?zip="
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "sainz-jimenez-2026-baroreflex-angle"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_osf_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided zip does not exist: {zip_override}")
        return zip_override
    dest = cache_dir / "hb6mn-osfstorage-archive.zip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000 and zipfile.is_zipfile(dest):
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(OSF_ZIP_URL, headers=HEADERS, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            if not zipfile.is_zipfile(tmp):
                raise ValueError("Downloaded file is not a valid zip archive")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download OSF:hb6mn archive: {last_err}")


def parse_sequence_csv(raw_bytes: bytes) -> tuple[np.ndarray, np.ndarray, str, bool, float]:
    """Parse supine or active-standing sequence CSV across schemas."""
    text = raw_bytes.decode("utf-8", errors="replace")
    lines = text.splitlines()
    hdr_raw = lines[0].lstrip("\ufeff").strip()
    cols = [c.strip() for c in hdr_raw.split(",")]
    skip = [1] if (len(lines) > 1 and any(u in lines[1] for u in ("mmHg", "bpm", "_TPSROD2"))) else None
    df = pd.read_csv(io.BytesIO(raw_bytes), skiprows=skip, encoding="utf-8-sig")
    df.columns = [c.strip() for c in df.columns]

    sbp_col = next((c for c in df.columns if "resys" in c.lower()), None)
    ibi_cols = [c for c in df.columns if c.lower().startswith("ibi")]
    if sbp_col is None or not ibi_cols:
        raise ValueError("Missing required reSYS or IBI columns in sequence CSV")

    best_ibi = None
    for ic in ibi_cols:
        s = pd.to_numeric(df[ic], errors="coerce")
        if s.notna().sum() > 10:
            if s.median() > 100.0:
                best_ibi = s
                break
            if best_ibi is None:
                best_ibi = s

    sbp = pd.to_numeric(df[sbp_col], errors="coerce")
    valid = sbp.notna() & best_ibi.notna()
    sbp_arr = sbp[valid].to_numpy(dtype=np.float64)
    ibi_arr = best_ibi[valid].to_numpy(dtype=np.float64)
    stored_in_sec = bool(np.median(ibi_arr) < 10.0)
    if stored_in_sec:
        ibi_arr = ibi_arr * 1000.0

    d_nz = np.abs(np.diff(ibi_arr))
    d_nz = d_nz[d_nz > 1e-6]
    q_step = float(np.min(d_nz)) if len(d_nz) > 0 else np.nan
    schema = "2col_reSYS_IBI" if len(cols) == 2 else ("6col_Time" if len(cols) <= 7 else "BeatScope_full")
    return sbp_arr, ibi_arr, schema, stored_in_sec, q_step


def theta_pca_cov(dx: np.ndarray, dy: np.ndarray, k: float = 10.0) -> tuple[float, float, float, float, float, float]:
    """Leading PCA eigenvector angle: folded [0, 90] deg and unfolded (-45, 135] deg."""
    ys = dy / k
    cov = np.cov(dx, ys, ddof=1)
    vx, vy, cxy = float(cov[0, 0]), float(cov[1, 1]), float(cov[0, 1])
    vals, vecs = np.linalg.eigh(cov)
    v_maj = vecs[:, int(np.argmax(vals))]
    ang = float(np.degrees(np.arctan2(v_maj[1], v_maj[0]))) % 180.0
    ang_abs90 = ang if ang <= 90.0 else 180.0 - ang
    ang_unfolded = ang if ang <= 135.0 else ang - 180.0
    ratio = abs(2.0 * cxy) / abs(vy - vx) if abs(vy - vx) > 1e-12 else float("inf")
    return ang_abs90, ang_unfolded, ratio, vx, vy, cxy


def theta_conic_arccot(dx: np.ndarray, dy: np.ndarray, k: float = 10.0) -> float:
    """Published conic formula cot(2*theta) = (A* - C*) / B* with A*=A, B*=kB, C*=k^2 C."""
    cov_raw = np.cov(dx, dy, ddof=1)
    a_s = float(cov_raw[1, 1])
    b_s = -2.0 * k * float(cov_raw[0, 1])
    c_s = (k ** 2) * float(cov_raw[0, 0])
    if abs(b_s) < 1e-15:
        return 90.0 if a_s > c_s else 0.0
    u = (a_s - c_s) / b_s
    return float(np.degrees(0.5 * (np.pi / 2.0 - np.arctan(u))))


def sequence_brs(sbp: np.ndarray, ibi: np.ndarray, min_dsbp: float = 1.0, min_dibi: float = 4.0) -> tuple[float, int]:
    """Standard 3-beat sequence method BRS (>=3 consecutive beats, r >= 0.80)."""
    dsbp = np.diff(sbp)
    dibi = np.diff(ibi)
    n = len(dsbp)
    slopes: list[float] = []
    for sign in (1.0, -1.0):
        cond = (sign * dsbp >= min_dsbp) & (sign * dibi >= min_dibi)
        i = 0
        while i < n:
            if cond[i]:
                j = i
                while j < n and cond[j]:
                    j += 1
                if (j - i) >= 2:
                    sx = sbp[i : j + 1]
                    sy = ibi[i : j + 1]
                    r, _ = stats.pearsonr(sx, sy)
                    if r >= 0.80:
                        slope = float(np.polyfit(sx, sy, 1)[0])
                        if slope > 0.0:
                            slopes.append(slope)
                i = j
            else:
                i += 1
    return (float(np.mean(slopes)) if slopes else np.nan), len(slopes)


def count_sbp_ramps(dx: np.ndarray, min_dsbp: float = 1.0) -> int:
    cnt = 0
    for sign in (1.0, -1.0):
        c = (sign * dx) >= min_dsbp
        i = 0
        while i < len(c):
            if c[i]:
                j = i
                while j < len(c) and c[j]:
                    j += 1
                if (j - i) >= 2:
                    cnt += 1
                i = j
            else:
                i += 1
    return max(1, cnt)


def hrv_metrics(ibi_ms: np.ndarray) -> tuple[float, float, float, float, float]:
    d = np.diff(ibi_ms)
    hr = 60000.0 / ibi_ms
    sdnn = float(np.std(ibi_ms, ddof=1))
    rmssd = float(np.sqrt(np.mean(d ** 2)))
    pnn50 = float(100.0 * np.mean(np.abs(d) > 50.0))
    sd1 = float(np.sqrt(0.5 * np.var(d, ddof=1)))
    sd2 = float(np.sqrt(max(0.0, 2.0 * np.var(ibi_ms, ddof=1) - 0.5 * np.var(d, ddof=1))))
    return float(np.mean(hr)), sdnn, rmssd, pnn50, (sd2 / sd1 if sd1 > 0 else np.nan)


def load_paired_series(zip_path: Path | None, data_dir: Path | None) -> tuple[int, list[dict]]:
    """Read paired recordings from OSF zip or extracted directory without logging folder names."""
    folders_map: dict[str, list[tuple[str, bytes]]] = {}
    if data_dir is not None:
        for d in sorted(p for p in data_dir.iterdir() if p.is_dir()):
            entries = [(f.name, f.read_bytes()) for f in sorted(d.iterdir()) if f.is_file()]
            if entries:
                folders_map[d.name] = entries
    else:
        assert zip_path is not None
        with zipfile.ZipFile(zip_path, "r") as zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                parts = [p for p in info.filename.split("/") if p]
                if len(parts) < 2 or not parts[-1].lower().endswith(".csv"):
                    continue
                folder = parts[-2]
                folders_map.setdefault(folder, []).append((parts[-1], zf.read(info)))

    n_folders = len(folders_map)
    paired: list[dict] = []
    for folder_key in sorted(folders_map):
        files = sorted(folders_map[folder_key], key=lambda x: x[0])
        sup = [b for nm, b in files if "supine" in nm.lower()]
        act = [b for nm, b in files if "active" in nm.lower() or "ortho" in nm.lower()]
        if not (sup and act):
            continue
        sbp_s, ibi_s, sch_s, sec_s, q_s = parse_sequence_csv(sup[0])
        sbp_o, ibi_o, sch_o, sec_o, q_o = parse_sequence_csv(act[0])
        paired.append(
            {
                "is_ctrl": sch_s == "2col_reSYS_IBI",
                "schema_seq": sch_s,
                "stored_sec": sec_s,
                "q_sup": q_s,
                "q_act": q_o,
                "sbp_s": sbp_s,
                "ibi_s": ibi_s,
                "sbp_o": sbp_o,
                "ibi_o": ibi_o,
            }
        )
    return n_folders, paired


def eval_pair_metrics(pair_list: list[tuple[bool, np.ndarray, np.ndarray, np.ndarray, np.ndarray]]) -> pd.DataFrame:
    rows = []
    for is_ctrl, ss, is_, so, io_ in pair_list:
        dxs, dys = np.diff(ss), np.diff(is_)
        dxo, dyo = np.diff(so), np.diff(io_)
        ths, thus, rats, _, _, cxys = theta_pca_cov(dxs, dys, 10.0)
        tho, thuo, rato, _, _, cxyo = theta_pca_cov(dxo, dyo, 10.0)
        cots = theta_conic_arccot(dxs, dys, 10.0)
        coto = theta_conic_arccot(dxo, dyo, 10.0)
        gam_s = float((np.std(dys, ddof=1) / 10.0) / np.std(dxs, ddof=1))
        gam_o = float((np.std(dyo, ddof=1) / 10.0) / np.std(dxo, ddof=1))
        ols_s = float(np.cov(dxs, dys, ddof=1)[0, 1] / np.var(dxs, ddof=1))
        ols_o = float(np.cov(dxo, dyo, ddof=1)[0, 1] / np.var(dxo, ddof=1))
        rs = float(stats.pearsonr(dxs, dys)[0])
        ro = float(stats.pearsonr(dxo, dyo)[0])
        rs1 = float(stats.pearsonr(dxs[:-1], dys[1:])[0])
        ro1 = float(stats.pearsonr(dxo[:-1], dyo[1:])[0])
        seq_s, nseq_s = sequence_brs(ss, is_)
        seq_o, nseq_o = sequence_brs(so, io_)
        bei_s = nseq_s / count_sbp_ramps(dxs)
        bei_o = nseq_o / count_sbp_ramps(dxo)
        hr_s, sdnn_s, rmssd_s, pnn50_s, sd21_s = hrv_metrics(is_)
        hr_o, sdnn_o, rmssd_o, pnn50_o, sd21_o = hrv_metrics(io_)
        rows.append(
            {
                "is_ctrl": is_ctrl,
                "sbp_s": float(np.mean(ss)),
                "sbp_o": float(np.mean(so)),
                "hr_s": hr_s,
                "hr_o": hr_o,
                "sdnn_s": sdnn_s,
                "sdnn_o": sdnn_o,
                "rmssd_s": rmssd_s,
                "rmssd_o": rmssd_o,
                "pnn50_s": pnn50_s,
                "pnn50_o": pnn50_o,
                "sd21_s": sd21_s,
                "sd21_o": sd21_o,
                "th_s": ths,
                "th_o": tho,
                "thu_s": thus,
                "thu_o": thuo,
                "cot_s": cots,
                "cot_o": coto,
                "cxy_s": cxys,
                "cxy_o": cxyo,
                "rat_s": rats,
                "rat_o": rato,
                "gam_s": gam_s,
                "gam_o": gam_o,
                "ols_s": ols_s,
                "ols_o": ols_o,
                "r_s": rs,
                "r_o": ro,
                "r1_s": rs1,
                "r1_o": ro1,
                "seq_s": seq_s,
                "seq_o": seq_o,
                "nseq_s": nseq_s,
                "nseq_o": nseq_o,
                "bei_s": bei_s,
                "bei_o": bei_o,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Sainz-Jimenez et al. (2026) OSF:hb6mn")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--zip", dest="zip_path", type=Path, default=None)
    parser.add_argument("--data-dir", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Sainz-Jimenez et al. (Front Cardiovasc Med 2026, PMC13410891) — OSF:hb6mn Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    zip_path = None if args.data_dir is not None else fetch_osf_zip(args.cache_dir, args.zip_path)
    n_folders, paired = load_paired_series(zip_path, args.data_dir)
    n_paired = len(paired)
    n_ctrl = sum(1 for x in paired if x["is_ctrl"])
    n_pat = n_paired - n_ctrl

    ctrl_q = np.array([x["q_sup"] for x in paired if x["is_ctrl"]])
    pat_q = np.array([x["q_sup"] for x in paired if not x["is_ctrl"]])
    ctrl_sec = sum(1 for x in paired if x["is_ctrl"] and x["stored_sec"])
    pat_sec = sum(1 for x in paired if (not x["is_ctrl"]) and x["stored_sec"])

    print("\n[1] ARCHIVE INVENTORY & CSV FORMAT SEPARATION (zero IDs printed)")
    print(f"  Paired supine+standing recordings analysed: {n_paired}")
    print(f"  Two-column seconds-formatted sequence CSVs (controls): {n_ctrl} ({ctrl_sec}/{n_ctrl} stored in seconds)")
    print(f"  Multi-column millisecond sequence CSVs (patients):     {n_pat} ({n_pat - pat_sec}/{n_pat} stored in milliseconds)")
    print(
        f"  Supine IBI quantization step (min nonzero |dIBI|): "
        f"Controls median {np.median(ctrl_q):.1f} ms ({int((ctrl_q >= 5.0).sum())}/{n_ctrl} at 5-10 ms, "
        f"{int((ctrl_q < 5.0).sum())}/{n_ctrl} at 1 ms) | "
        f"Patients median {np.median(pat_q):.1f} ms ({100.0 * np.mean(pat_q <= 1.01):.1f}% at 1 ms; cause not recorded)"
    )

    pair_tuples = [(x["is_ctrl"], x["sbp_s"], x["ibi_s"], x["sbp_o"], x["ibi_o"]) for x in paired]
    obs = eval_pair_metrics(pair_tuples)
    y_true = (~obs["is_ctrl"]).astype(int).to_numpy()  # 1 = Long COVID (36), 0 = Control (14)
    ctrl = obs[obs["is_ctrl"]]
    pat = obs[~obs["is_ctrl"]]

    # Check exact conic-vs-PCA algebraic identity wherever Cov(dSBP, dIBI) > 0
    pos_s = obs["cxy_s"] > 0
    pos_o = obs["cxy_o"] > 0
    max_diff_conic = float(
        max(
            np.max(np.abs(obs.loc[pos_s, "th_s"] - obs.loc[pos_s, "cot_s"])),
            np.max(np.abs(obs.loc[pos_o, "th_o"] - obs.loc[pos_o, "cot_o"])),
        )
    )

    print("\n[2] THETA FORMULA & TABLE 1 REPRODUCTION")
    print(f"  Max |PCA_theta - conic_arccot_theta| (Cov > 0): {max_diff_conic:.2e} deg (exact algebraic identity)")
    print(f"  Controls (n={len(ctrl)}):")
    print(f"    theta_sup   = {ctrl['th_s'].mean():5.2f} +/- {ctrl['th_s'].std(ddof=1):5.2f} deg (pub 76.71 +/- 4.66)")
    print(f"    theta_ortho = {ctrl['th_o'].mean():5.2f} +/- {ctrl['th_o'].std(ddof=1):5.2f} deg (pub 57.32 +/- 11.68)")
    print(f"    SBP_sup     = {ctrl['sbp_s'].mean():5.1f} +/- {ctrl['sbp_s'].std(ddof=1):4.1f} mmHg (pub 102.0 +/- 11.2)")
    print(f"    HR_sup      = {ctrl['hr_s'].mean():5.1f} +/- {ctrl['hr_s'].std(ddof=1):4.1f} bpm  (pub 57.6 +/- 6.7)")
    print(f"    RMSSD_sup   = {ctrl['rmssd_s'].mean():5.1f} +/- {ctrl['rmssd_s'].std(ddof=1):4.1f} ms   (pub 77.4 +/- 20.3)")
    print(f"    SD2/SD1_ort = {ctrl['sd21_o'].mean():5.2f} +/- {ctrl['sd21_o'].std(ddof=1):4.2f}      (pub 3.13 +/- 0.85)")

    ps, po = pat["th_s"].to_numpy(), pat["th_o"].to_numpy()
    g_lt40 = (ps <= 40.0) & (po <= 40.0)
    g_d40 = (~g_lt40) & (np.abs(po - ps) >= 40.0)
    g_mps = (~g_lt40) & (~g_d40)
    print(f"  Paired Patients (n={len(pat)}): theta_sup = {ps.mean():.2f} +/- {ps.std(ddof=1):.2f} deg (pub 51.09 +/- 26.43)")
    print(f"    MP-S     (n={int(g_mps.sum()):2d}): theta_sup = {ps[g_mps].mean():.2f} +/- {ps[g_mps].std(ddof=1):.2f} deg (pub 62.91 +/- 11.54), theta_ortho = {po[g_mps].mean():.2f} deg (pub 40.92)")
    print(f"    MP dT>40 (n={int(g_d40.sum()):2d}): theta_sup = {ps[g_d40].mean():.2f} +/- {ps[g_d40].std(ddof=1):.2f} deg (pub 73.66 +/- 15.33), theta_ortho = {po[g_d40].mean():.2f} deg (pub 14.49)")
    print(f"    MP T<40  (n={int(g_lt40.sum()):2d}): theta_sup = {ps[g_lt40].mean():.2f} +/- {ps[g_lt40].std(ddof=1):.2f} deg (pub 19.81 +/- 12.11), theta_ortho = {po[g_lt40].mean():.2f} deg (pub 10.38)")
    print(
        f"  Cross-cohort HRV correlations (n={n_paired}): "
        f"rho(theta_sup, RMSSD)={stats.spearmanr(obs['th_s'], obs['rmssd_s'])[0]:.3f} (pub 0.90), "
        f"pNN50={stats.spearmanr(obs['th_s'], obs['pnn50_s'])[0]:.3f} (pub 0.85), "
        f"SDNN={stats.spearmanr(obs['th_s'], obs['sdnn_s'])[0]:.3f} (pub 0.83)"
    )

    print("\n[3] ZERO-COVARIANCE SPREAD RATIO gamma = SD(dIBI) / (10 * SD(dSBP))")
    print(
        f"  Coupling-to-anisotropy ratio |2*Cov| / |Var(dIBI/10) - Var(dSBP)|:\n"
        f"    Supine:   median={obs['rat_s'].median():.3f} [IQR {obs['rat_s'].quantile(0.25):.3f}-{obs['rat_s'].quantile(0.75):.3f}], "
        f"<1.0 in {int((obs['rat_s'] < 1.0).sum())}/{n_paired}, <0.5 in {int((obs['rat_s'] < 0.5).sum())}/{n_paired}\n"
        f"    Standing: median={obs['rat_o'].median():.3f} [IQR {obs['rat_o'].quantile(0.25):.3f}-{obs['rat_o'].quantile(0.75):.3f}], "
        f"<1.0 in {int((obs['rat_o'] < 1.0).sum())}/{n_paired}, <0.5 in {int((obs['rat_o'] < 0.5).sum())}/{n_paired}"
    )
    rho_gs = float(stats.spearmanr(obs["gam_s"], obs["th_s"])[0])
    rho_go = float(stats.spearmanr(obs["gam_o"], obs["th_o"])[0])
    m45_s = int(((obs["gam_s"] < 1.0) == (obs["th_s"] < 45.0)).sum())
    m45_o = int(((obs["gam_o"] < 1.0) == (obs["th_o"] < 45.0)).sum())
    m40_s = int(((obs["gam_s"] < 1.0) == (obs["th_s"] < 40.0)).sum())
    m40_o = int(((obs["gam_o"] < 1.0) == (obs["th_o"] < 40.0)).sum())
    auc_th_s = float(roc_auc_score(y_true, -obs["th_s"]))
    auc_th_o = float(roc_auc_score(y_true, -obs["th_o"]))
    auc_thu_s = float(roc_auc_score(y_true, -obs["thu_s"]))
    auc_thu_o = float(roc_auc_score(y_true, -obs["thu_o"]))
    auc_gm_s = float(roc_auc_score(y_true, -obs["gam_s"]))
    auc_gm_o = float(roc_auc_score(y_true, -obs["gam_o"]))
    print(f"  Supine:   Spearman(gamma, theta)={rho_gs:.4f} | gamma<1 matches theta<45: {m45_s}/{n_paired}, theta<40: {m40_s}/{n_paired}")
    print(f"  Standing: Spearman(gamma, theta)={rho_go:.4f} | gamma<1 matches theta<45: {m45_o}/{n_paired}, theta<40: {m40_o}/{n_paired}")
    print(
        f"  Zero-cov gamma AUROC: Supine={auc_gm_s:.3f} (theta folded={auc_th_s:.3f}, unfolded={auc_thu_s:.3f}) | "
        f"Standing={auc_gm_o:.3f} (theta folded={auc_th_o:.3f}, unfolded={auc_thu_o:.3f})"
    )

    print("\n[4] BEAT-TO-BEAT DECOUPLING STRESS TESTS (folded [0, 90] and unfolded (-45, 135] deg)")
    half_list = [
        (is_c, ss, np.roll(is_, max(30, len(is_) // 2)), so, np.roll(io_, max(30, len(io_) // 2)))
        for is_c, ss, is_, so, io_ in pair_tuples
    ]
    half_df = eval_pair_metrics(half_list)
    half_same40_s = int(((obs["th_s"] < 40.0) == (half_df["th_s"] < 40.0)).sum())
    half_same40_o = int(((obs["th_o"] < 40.0) == (half_df["th_o"] < 40.0)).sum())
    print(
        f"  Half-window circular shift (deterministic, folded): "
        f"Supine <40 match {half_same40_s}/{n_paired} (rho={stats.spearmanr(obs['th_s'], half_df['th_s'])[0]:.3f}, "
        f"AUC={roc_auc_score(y_true, -half_df['th_s']):.3f} vs obs {auc_th_s:.3f}) | "
        f"Standing <40 match {half_same40_o}/{n_paired} (rho={stats.spearmanr(obs['th_o'], half_df['th_o'])[0]:.3f}, "
        f"AUC={roc_auc_score(y_true, -half_df['th_o']):.3f} vs obs {auc_th_o:.3f})"
    )
    print(
        f"  Half-window circular shift (deterministic, unfolded): "
        f"Supine AUC={roc_auc_score(y_true, -half_df['thu_s']):.3f} vs obs {auc_thu_s:.3f} "
        f"(rho={stats.spearmanr(obs['thu_s'], half_df['thu_s'])[0]:.3f}) | "
        f"Standing AUC={roc_auc_score(y_true, -half_df['thu_o']):.3f} vs obs {auc_thu_o:.3f} "
        f"(rho={stats.spearmanr(obs['thu_o'], half_df['thu_o'])[0]:.3f})"
    )

    rng = np.random.default_rng(42)
    circ_dfs: list[pd.DataFrame] = []
    for _ in range(50):
        c_list = []
        for is_c, ss, is_, so, io_ in pair_tuples:
            sh_s = int(rng.integers(30, max(31, len(is_) - 30)))
            sh_o = int(rng.integers(30, max(31, len(io_) - 30)))
            c_list.append((is_c, ss, np.roll(is_, sh_s), so, np.roll(io_, sh_o)))
        circ_dfs.append(eval_pair_metrics(c_list))

    # Difference-level (dIBI) shuffle preserving exact marginal SD(dIBI) and SD(dSBP)
    shuf_rows_all: list[pd.DataFrame] = []
    for _ in range(50):
        s_rows = []
        for _, ss, is_, so, io_ in pair_tuples:
            dxs, dys = np.diff(ss), np.diff(is_)
            dxo, dyo = np.diff(so), np.diff(io_)
            dys_p = dys[rng.permutation(len(dys))]
            dyo_p = dyo[rng.permutation(len(dyo))]
            ths, thus = theta_pca_cov(dxs, dys_p, 10.0)[:2]
            tho, thuo = theta_pca_cov(dxo, dyo_p, 10.0)[:2]
            ols_s = float(np.cov(dxs, dys_p, ddof=1)[0, 1] / np.var(dxs, ddof=1))
            ols_o = float(np.cov(dxo, dyo_p, ddof=1)[0, 1] / np.var(dxo, ddof=1))
            rs = float(stats.pearsonr(dxs, dys_p)[0])
            ro = float(stats.pearsonr(dxo, dyo_p)[0])
            s_rows.append(
                {
                    "th_s": ths,
                    "th_o": tho,
                    "thu_s": thus,
                    "thu_o": thuo,
                    "ols_s": ols_s,
                    "ols_o": ols_o,
                    "r_s": rs,
                    "r_o": ro,
                }
            )
        shuf_rows_all.append(pd.DataFrame(s_rows))

    for mode_name, dfs, metric_cols in [
        (
            "50 random circular shifts on IBI (>=30 beats)",
            circ_dfs,
            [
                ("th_s", "theta_sup folded [0,90]"),
                ("th_o", "theta_ortho folded"),
                ("thu_s", "theta_sup unfolded"),
                ("thu_o", "theta_ortho unfolded"),
                ("ols_s", "OLS BRS_sup (ms/mmHg)"),
                ("ols_o", "OLS BRS_ortho (ms/mmHg)"),
                ("r_s", "Lag-0 r_sup"),
                ("r_o", "Lag-0 r_ortho"),
                ("bei_s", "BEI_sup"),
                ("bei_o", "BEI_ortho"),
                ("seq_s", "Seq BRS_sup slope"),
            ],
        ),
        (
            "50 random dIBI shuffles (exact marginal SD preserved)",
            shuf_rows_all,
            [
                ("th_s", "theta_sup folded [0,90]"),
                ("th_o", "theta_ortho folded"),
                ("thu_s", "theta_sup unfolded"),
                ("thu_o", "theta_ortho unfolded"),
                ("ols_s", "OLS BRS_sup (ms/mmHg)"),
                ("ols_o", "OLS BRS_ortho (ms/mmHg)"),
                ("r_s", "Lag-0 r_sup"),
                ("r_o", "Lag-0 r_ortho"),
            ],
        ),
    ]:
        print(f"\n  --- {mode_name} ---")
        for col, lbl in metric_cols:
            om = float(obs[col].mean())
            oa = float(roc_auc_score(y_true[~obs[col].isna()], -obs[col].dropna()))
            dm = float(np.mean([d[col].mean() for d in dfs]))
            da = float(
                np.nanmean(
                    [
                        roc_auc_score(y_true[~d[col].isna()], -d[col].dropna())
                        if (d[col].notna().sum() >= 20 and len(np.unique(y_true[~d[col].isna()])) == 2)
                        else np.nan
                        for d in dfs
                    ]
                )
            )
            dr = float(
                np.nanmean(
                    [
                        stats.spearmanr(
                            obs[col][~d[col].isna() & ~obs[col].isna()],
                            d[col][~d[col].isna() & ~obs[col].isna()],
                        )[0]
                        if (~d[col].isna() & ~obs[col].isna()).sum() >= 10
                        else np.nan
                        for d in dfs
                    ]
                )
            )
            print(f"    {lbl:24s}: Obs {om:6.3f} (AUC {oa:.3f}) -> Dec {dm:6.3f} (AUC {da:.3f}, rho_vs_obs {dr:+.3f})")
        s40_s = float(np.mean([np.mean((obs["th_s"] < 40.0) == (d["th_s"] < 40.0)) for d in dfs]))
        s40_o = float(np.mean([np.mean((obs["th_o"] < 40.0) == (d["th_o"] < 40.0)) for d in dfs]))
        print(
            f"    <40 deg classification agreement (folded, avg across shuffles): "
            f"Supine {s40_s:.1%}, Standing {s40_o:.1%}"
        )

    print("\n[5] DISTRIBUTION CHECK FOR log(gamma) AND theta (n=36 paired patients)")
    pat_gam = obs.loc[y_true == 1, "gam_s"].to_numpy()
    pat_th = obs.loc[y_true == 1, "th_s"].to_numpy()
    w_lg, p_lg = stats.shapiro(np.log(pat_gam))
    w_th, p_th = stats.shapiro(pat_th)
    n_pat_lt40 = int((pat_th < 40.0).sum())
    n_pat_ge40 = int((pat_th >= 40.0).sum())
    mu_lg = float(np.mean(np.log(pat_gam)))
    sd_lg = float(np.std(np.log(pat_gam), ddof=1))
    r_med = float(np.median(obs.loc[y_true == 1, "r_s"]))
    sim_g = np.exp(rng.normal(mu_lg, sd_lg, size=10_000))
    lam_max = 0.5 * ((1.0 + sim_g ** 2) + np.sqrt((1.0 - sim_g ** 2) ** 2 + 4.0 * (abs(r_med) * sim_g) ** 2))
    th_sim = np.degrees(np.arctan2(lam_max - 1.0, abs(r_med) * sim_g))
    peak_jac = float(np.degrees(0.5 / abs(r_med)))
    print(f"  log(gamma) Shapiro-Wilk: W={w_lg:.4f}, p={p_lg:.4f} (consistent with unimodal log-normal)")
    print(f"  theta_sup  Shapiro-Wilk: W={w_th:.4f}, p={p_th:.4f} (patients <40 deg: {n_pat_lt40}, >=40 deg: {n_pat_ge40})")
    print(
        f"  Unimodal log-normal simulation (10,000 draws, fixed r={r_med:.2f}): "
        f"<30 deg={100.0 * np.mean(th_sim < 30):.1f}%, 30-50 deg={100.0 * np.mean((th_sim >= 30) & (th_sim <= 50)):.1f}%, "
        f">50 deg={100.0 * np.mean(th_sim > 50):.1f}% | peak |dtheta/d(log gamma)| at gamma=1: {peak_jac:.1f} deg/unit"
    )

    print("\n[6] UNSHIFTED CORRELATION, RAW PHYSIOLOGICAL DIFFERENCES & POWER (n=36 vs n=14)")
    mde80_d = float((stats.t.ppf(0.975, n_paired - 2) + stats.t.ppf(0.80, n_paired - 2)) * np.sqrt(1.0 / n_pat + 1.0 / n_ctrl))
    print(f"  Two-sample MDE80 (alpha=0.05, 80% power, n={n_pat} vs {n_ctrl}): Cohen's d = {mde80_d:.3f}")
    for lbl, col in [
        ("Lag-0 r(dSBP, dIBI) sup", "r_s"),
        ("Lag-1 r(dSBP, dIBI) sup", "r1_s"),
        ("Resting HR sup (bpm)", "hr_s"),
        ("SDNN sup (ms)", "sdnn_s"),
        ("RMSSD sup (ms)", "rmssd_s"),
        ("Seq BRS sup (ms/mmHg)", "seq_s"),
        ("OLS BRS sup (ms/mmHg)", "ols_s"),
        ("OLS BRS ortho (ms/mmHg)", "ols_o"),
    ]:
        a = pat[col].dropna().to_numpy()
        b = ctrl[col].dropna().to_numpy()
        _, p_mw = stats.mannwhitneyu(a, b, alternative="two-sided")
        sp = float(np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2)))
        d_eff = float((a.mean() - b.mean()) / sp) if sp > 0 else np.nan
        auc_val = float(roc_auc_score(y_true[~obs[col].isna()], obs[col].dropna() if d_eff > 0 else -obs[col].dropna()))
        print(
            f"  {lbl:24s}: Pat={a.mean():6.2f}+/-{a.std(ddof=1):5.2f} vs Ctrl={b.mean():6.2f}+/-{b.std(ddof=1):5.2f} "
            f"| d={d_eff:+.2f}, MW p={p_mw:.3g}, AUC={auc_val:.3f}"
        )

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
