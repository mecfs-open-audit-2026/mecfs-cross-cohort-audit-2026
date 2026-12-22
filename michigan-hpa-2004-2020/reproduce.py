#!/usr/bin/env python3
"""
Standalone public verification of the alternating two-hour boundary signature
in the Michigan 24-hour HPA-axis blood-sampling series (2004-2020: serum
cortisol, plasma ACTH), plus an independent free-living 20-minute comparator
(ULTRADIAN).

Default mode downloads ONLY 100%-public direct-HTTP sources:
  1. Pednekar et al. (2020) Supplemental Fig. 5 (vector PDF, 2.8 MB):
     https://drive.google.com/uc?export=download&id=1FtbImnF5Tb2MXz6KzXEJKSWLy25U07TW
  2. Pednekar et al. (2020) preprint PDF (557 KB, NSF PAR):
     https://par.nsf.gov/servlets/purl/10141525
  3. ULTRADIAN ambulatory 20-min interstitial fluid cortisol (1.7 MB, DataverseNO):
     DOI 10.18710/5TW8YF (file ID 185909, md_data_controls.csv)

Optional cross-publication figure checks (PMC/EuropePMC return HTTP 403 to
automated HTTP clients, so download the open PDFs in a browser and pass them):
  --liu2014-pdf PATH   Liu et al. (2014) JASA, PMC3979568 (Figs. 1-2)
  --acth2015-pdf PATH  2015 ACTH-only plot, PMC4592415 (Fig. 1)

Requires: numpy, pandas, scipy, requests, pdfplumber, Pillow (and pypdf if
using --liu2014-pdf or --acth2015-pdf).
No participant identifiers are printed.
"""

import argparse
import hashlib
import re
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pdfplumber
import requests
from scipy import ndimage as ndi
from scipy import stats
from scipy.signal import medfilt
from scipy.special import expit

HERE = Path(__file__).resolve().parent
CALIB_DIR = HERE / "calibration"

SOURCES = {
    "michigan2020_supp.pdf": (
        "https://drive.google.com/uc?export=download&id=1FtbImnF5Tb2MXz6KzXEJKSWLy25U07TW",
        "e55c2418aa2daeb88590d7f7bfca10fa098879dc1cb43b574d914caedbc13b40",
    ),
    "michigan2020.pdf": (
        "https://par.nsf.gov/servlets/purl/10141525",
        "40b006ab7547f54c0bd3c79a5438b8f52593cf48142e185d29864c85de9cb02d",
    ),
    "md_data_controls.csv": (
        "https://dataverse.no/api/access/datafile/185909",
        "40bbedf608bccda9af55abb33150f0277fd00791cd161112c22034dc07436433",
    ),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_file(cache_dir: Path, name: str, url: str, expected_sha: str) -> Path:
    dest = cache_dir / name
    if not dest.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {name}...")
        r = requests.get(url, timeout=90, headers={"User-Agent": "ResearchAudit/1.0"})
        r.raise_for_status()
        dest.write_bytes(r.content)
    digest = sha256_file(dest)
    if digest != expected_sha:
        raise RuntimeError(f"SHA-256 mismatch for {name}: got {digest}, expected {expected_sha}")
    return dest


def _is_gray_half(color) -> bool:
    if color is None:
        return False
    if isinstance(color, (int, float)):
        return 0.49 < float(color) < 0.51
    if isinstance(color, (tuple, list)) and len(color) > 0:
        return all(0.49 < float(c) < 0.51 for c in color)
    return False


def _is_black(color) -> bool:
    if color is None:
        return False
    if isinstance(color, (int, float)):
        return float(color) == 0.0
    if isinstance(color, (tuple, list)) and len(color) > 0:
        return all(float(c) == 0.0 for c in color)
    return False


def _is_light_shade(color) -> bool:
    if color is None:
        return False
    if isinstance(color, (int, float)):
        return 0.89 < float(color) < 0.91
    if isinstance(color, (tuple, list)) and len(color) > 0:
        return all(0.89 < float(c) < 0.91 for c in color)
    return False


def extract_2020_supp(pdf_path: Path) -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame]:
    """Extract all 62 panels' observed cortisol diamonds AND model-estimated pulse stems."""
    cort_rows = []
    pulse_rows = []
    pair_groups = {}

    with pdfplumber.open(pdf_path) as doc:
        for pg in range(3, 14):
            p = doc.pages[pg]
            words = p.extract_words()
            lines = p.lines
            rects = p.rects
            curves = p.curves

            # Observed diamond markers: pdfplumber emits fill+stroke polygons as two objects;
            # take the filled gray (~0.5) 4-edge polygons (5 pts closed).
            diamonds = []
            for c in curves:
                if c.get("fill") and not c.get("stroke") and _is_gray_half(c.get("non_stroking_color")) and len(c.get("pts", ())) in (4, 5):
                    diamonds.append(((c["x0"] + c["x1"]) / 2.0, (c["top"] + c["bottom"]) / 2.0))
            diamonds_arr = np.asarray(diamonds, dtype=float)

            # Collect panel labels ("Patient N" / "Healthy Subject N")
            for idx_w, w in enumerate(words):
                if w["text"] not in ("Patient", "Healthy"):
                    continue
                if pg == 13 and w["top"] > 300:
                    continue
                nums = [
                    (u, int(u["text"]))
                    for u in words
                    if abs(u["top"] - w["top"]) < 0.5 and w["x0"] < u["x0"] < w["x0"] + 100 and u["text"].isdigit()
                ]
                assert len(nums) == 1, (pg, w["text"], nums)
                pair = nums[0][1]
                role = 1 if w["text"] == "Healthy" else 0
                role_name = "Healthy Subject" if role == 1 else "Patient"
                grp = "FM" if pair <= 3 else ("CFS+FM" if pair <= 18 else "CFS")
                pair_groups[pair] = grp

                # Two shaded sleep panes per panel: upper = observed cortisol (~7-25 pt below title),
                # middle = model-estimated pulses (~70-105 pt below title).
                cand_rects = [
                    r for r in rects
                    if 70 < r["width"] < 94
                    and abs(r["x0"] - w["x0"]) < 130
                    and _is_light_shade(r.get("non_stroking_color"))
                ]
                top_regs = [r for r in cand_rects if w["bottom"] - 1 < r["top"] < w["bottom"] + 20]
                mid_regs = [r for r in cand_rects if 70 < r["top"] - w["top"] < 105]
                assert len(top_regs) == 1 and len(mid_regs) == 1, (pg, pair, role, len(top_regs), len(mid_regs))

                # ---- Upper pane: observed 10-min cortisol diamond markers ----
                reg = top_regs[0]
                lo, hi = reg["top"], reg["bottom"]
                ax = [
                    t for t in lines
                    if _is_black(t.get("stroking_color"))
                    and abs(t["top"] - hi) < 0.2
                    and abs(t["bottom"] - hi) < 0.2
                    and t["width"] > 100
                    and t["x0"] <= reg["x0"]
                    and reg["x1"] <= t["x1"] + 1
                ]
                assert len(ax) == 1, (pg, pair, role, len(ax))
                left, right = ax[0]["x0"], ax[0]["x1"]
                ticks = sorted({
                    round(t["top"], 3) for t in lines
                    if abs(t["x0"] - left) < 0.2 and 1 < t["width"] < 4 and t["height"] < 0.01 and lo - 0.2 <= t["top"] <= hi + 0.2
                })
                labs = [
                    ((u["top"] + u["bottom"]) / 2.0, float(u["text"]))
                    for u in words
                    if re.fullmatch(r"-?\d+(?:\.\d+)?", u["text"])
                    and left - 25 < u["x0"]
                    and left - 3.5 < u["x1"] < left - 0.05
                    and lo - 3 < (u["top"] + u["bottom"]) / 2.0 < hi + 3
                ]
                ly = np.array([min(ticks, key=lambda yy: abs(yy - h)) for h, _ in labs])
                lv = np.array([val for _, val in labs])
                assert len(labs) >= 2 and len(set(ly)) == len(ly), (pg, pair, role, labs)
                slope, intercept = np.polyfit(ly, lv, 1)
                assert max(abs(slope * ly + intercept - lv)) < 0.015 and slope < 0

                take = diamonds_arr[
                    (diamonds_arr[:, 0] >= left - 0.1)
                    & (diamonds_arr[:, 0] <= right + 0.1)
                    & (diamonds_arr[:, 1] >= lo - 0.3)
                    & (diamonds_arr[:, 1] <= hi + 0.3)
                ]
                k = (take[:, 0] - left) * 144.0 / (right - left)
                ik = np.rint(k).astype(int)
                assert len(set(ik)) == len(ik) and len(ik) > 125 and max(abs(k - ik)) < 0.03
                vals = take[:, 1] * slope + intercept
                for it, val in zip(ik, vals):
                    cort_rows.append((pair, grp, role_name, int(it), round(float(val), 5)))

                # ---- Middle pane: model-estimated pulse stems ----
                reg = mid_regs[0]
                lo, hi = reg["top"], reg["bottom"]
                ax = [
                    t for t in lines
                    if abs(t["top"] - hi) < 0.15
                    and abs(t["bottom"] - hi) < 0.15
                    and t["width"] > 180
                    and t["x0"] < reg["x0"]
                    and t["x1"] > reg["x1"] - 1
                ]
                assert ax and len({round(a["x0"], 3) for a in ax}) == 1
                x0, x1 = ax[0]["x0"], ax[0]["x1"]
                tick = sorted({
                    round(t["top"], 4) for t in lines
                    if abs(t["x0"] - x0) < 0.1 and 1 < t["width"] < 4 and t["height"] < 0.01 and lo - 0.2 < t["top"] < hi + 0.2
                })
                labs = sorted([
                    ((u["top"] + u["bottom"]) / 2.0, float(u["text"]))
                    for u in words
                    if x0 - 19 < u["x1"] < x0 - 0.05
                    and lo - 4 < (u["top"] + u["bottom"]) / 2.0 < hi + 3
                    and u["text"].replace(".", "", 1).isdigit()
                ])
                py = np.array([min(tick, key=lambda a: abs(a - m)) for m, _ in labs])
                pv = np.array([v for _, v in labs])
                assert len(labs) >= 2 and len(set(py)) == len(py)
                pslope, pintercept = np.polyfit(py, pv, 1)
                assert pslope < 0 and abs(hi * pslope + pintercept) < 0.02 and max(abs(py * pslope + pintercept - pv)) < 0.02
                stems = [
                    t for t in lines
                    if x0 - 0.01 < t["x0"] < x1 + 0.01
                    and abs(t["bottom"] - hi) < 0.15
                    and t["top"] >= lo - 0.1
                    and t["width"] < 0.03
                    and t["height"] > 0.002
                    and _is_black(t.get("stroking_color"))
                ]
                times = np.array([(t["x0"] - x0) / (x1 - x0) * 1440.0 for t in stems])
                amp = np.array([-pslope * t["height"] for t in stems])
                assert len(times) > 5 and len(set(np.rint(times))) == len(times)
                assert np.max(np.abs(times - np.rint(times))) < 0.1
                for tval, aval in zip(times, amp):
                    pulse_rows.append((pair, role, int(round(tval)), float(aval)))
            p.close()

    cort_df = pd.DataFrame(cort_rows, columns=["pair", "group", "role", "index_10min", "cortisol_ug_dl"])
    pulse_df = pd.DataFrame(pulse_rows, columns=["pair", "role", "time", "amplitude"])
    assert len(pulse_df[["pair", "role"]].drop_duplicates()) == 62
    assert set(pulse_df["pair"]) == set(range(1, 32))
    x = np.stack(
        [
            cort_df[cort_df["role"] == k]
            .pivot(index="pair", columns="index_10min", values="cortisol_ug_dl")
            .reindex(index=range(1, 32), columns=np.arange(145))
            .to_numpy(dtype=float)
            for k in ("Patient", "Healthy Subject")
        ],
        axis=1,
    )
    return x, cort_df, pulse_df


def ci_mean(q: np.ndarray) -> tuple[float, float, float, int, float]:
    q = np.asarray(q, dtype=float)
    q = q[np.isfinite(q)]
    m = float(q.mean())
    se = float(stats.sem(q))
    half = float(stats.t.ppf(0.975, len(q) - 1) * se)
    p = float(2.0 * stats.t.sf(abs(m / se), len(q) - 1))
    return m, m - half, m + half, int(np.sum(q > 0)), p


def held_hours() -> np.ndarray:
    h = np.arange(24)
    return (h + 1 < 2) | ((h > 4.5) & (h + 1 < 7.5)) | ((h > 10) & (h + 1 < 21)) | (h > 23.5)


def period_summary(x: np.ndarray, step: int, start_hour: float) -> dict:
    delta = np.diff(np.log(x), axis=-1)
    plain = np.diff(x, axis=-1)
    t = np.arange(1, x.shape[1]) * step + int(round(start_hour * 60))
    if step == 20:
        def collapse(d):
            g = np.full((x.shape[0], 1440 // step), np.nan)
            for i, j in enumerate((t % 1440) // step):
                good = np.isfinite(d[:, i])
                assert np.isnan(g[good, j]).all()
                g[good, j] = d[good, i]
            return g
        delta, plain = collapse(delta), collapse(plain)
        t = np.arange(1440 // step) * step
    alt = np.where((t // 60) % 2 == 0, 1.0, -1.0)
    i = (t % 60) == 0
    v = delta[:, i] * alt[i]
    raw = plain[:, i] * alt[i]
    person_mean = np.nanmean(v[np.isfinite(v).any(axis=1)], axis=1)
    pair_mean = np.nanmean(v.reshape(-1, 2, v.shape[1]), axis=(1, 2)) if len(v) == 62 else person_mean
    hr_mean = np.nanmean(v, axis=0)
    hr_med = np.nanmedian(v, axis=0)
    hr_raw = np.nanmean(raw, axis=0)
    return dict(
        people=len(v),
        intervals=int(np.isfinite(v).sum()),
        matched_mean=int(np.sum(hr_mean > 0)),
        matched_median=int(np.sum(hr_med > 0)),
        matched_raw=int(np.sum(hr_raw > 0)),
        clocks=len(hr_mean),
        mean=float(hr_mean.mean()),
        ci_lo=ci_mean(pair_mean)[1],
        ci_hi=ci_mean(pair_mean)[2],
        frac_positive=float(np.nanmean(v[np.isfinite(v)] > 0)),
    )


def example_ria_params() -> tuple[float, float]:
    # Competitive cortisol RIA example calibration curve (log-logit fit).
    x = np.array([1.0, 5.0, 10.0, 20.0, 50.0])
    q = np.array([37607.0, 26037.0, 19479.0, 13483.0, 7177.0]) / 46001.0
    h, b = np.polyfit(np.log(x), np.log(1.0 / q - 1.0), 1)
    return float(h), float(np.exp(-b / h))


def check_manuscript_fig6(pdf_path: Path) -> None:
    with pdfplumber.open(pdf_path) as doc:
        page = doc.pages[5]
        panels = []
        for left in (341.54, 463.44):
            box = [
                (a["x0"] - left, a["top"], a["width"], a["height"])
                for a in page.lines
                if left - 0.2 < a["x0"] < left + 91 and 312 < a["top"] < 378
            ]
            # Distinguish axis frame/tick lines (on outer frame x~0..91 or y~312..378, or tiny ticks)
            # from interior box-plot data segments (whiskers/medians inside the plot area)
            n_data = sum(
                1
                for xrel, top, w, h in box
                if (xrel > 5.0 and xrel + w < 86.0 and max(w, h) > 2.5)
            )
            labels = [w["text"] for w in page.extract_words() if left < w["x0"] < left + 91 and 290 < w["top"] < 386]
            print(f"  Fig 6 box-plot panel x={left:.2f}: labels={labels}, n_lines={len(box)} ({len(box) - n_data} frame/tick, {n_data} box-plot data)")
            panels.append(np.asarray(box, dtype=float))
        diff = float(np.max(np.abs(panels[0] - panels[1])))
        print(f"  Max abs box-plot geometry diff after horizontal translation: {diff:.6f} pt (both panels labelled 'Energy')")


def run_2020_audit(x: np.ndarray, cort_df: pd.DataFrame, pulse_df: pd.DataFrame, ultradian_csv: Path, ms_pdf: Path) -> None:
    print(f"\n=== Pednekar et al. (2020) Vector PDF Extraction ===")
    print(f"Observed cortisol markers extracted: {len(cort_df)} / {62 * 145} across 31 matched pairs")
    print(f"Model-estimated pulse stems extracted: {len(pulse_df)} (total amplitude {pulse_df['amplitude'].sum():.2f})")

    # 1. Held-12-hour boundary excess test
    a = np.diff(np.log(x), axis=2).reshape(len(x), 2, 24, 6)
    hmask = held_hours()
    q = a[:, :, hmask]
    q = np.where(np.isfinite(q).all(axis=3, keepdims=True), q, np.nan)
    abs_q = np.abs(q)
    avg_abs = np.nanmean(abs_q, axis=2)
    on_hr = float(avg_abs[:, :, 5].mean())
    in_hr = float(avg_abs[:, :, :5].mean())
    exc_m, exc_lo, exc_hi, _, _ = ci_mean((avg_abs[:, :, 5] - avg_abs[:, :, :5].mean(axis=-1)).mean(axis=1))
    print(f"\n=== Held 12 Hours Outside Event Windows ({int(np.isfinite(abs_q[:, :, :, 5]).sum())} complete person-hours) ===")
    print(f"Mean |Δlog cortisol| on-hour: {on_hr:.3f} vs inside-hour: {in_hr:.3f} | excess: {exc_m:.3f} [{exc_lo:.3f}, {exc_hi:.3f}]")

    # 2. All-24-hour alternating even-vs-odd boundaries + 20-min cadence + whole-hour contrast
    flat = x.reshape(-1, 145)
    p2020 = period_summary(flat, 10, 9.0)
    p2020_20 = period_summary(flat[:, ::2], 20, 9.0)
    print("\n=== Alternating Even (+up) vs Odd (-down) Hour Boundaries (Cortisol 2020) ===")
    print(
        f"10-min cadence: mean={p2020['matched_mean']}/{p2020['clocks']}, "
        f"median={p2020['matched_median']}/{p2020['clocks']}, raw={p2020['matched_raw']}/{p2020['clocks']}, "
        f"individual={100 * p2020['frac_positive']:.1f}% ({p2020['intervals']} boundaries), "
        f"signed mean={p2020['mean']:+.3f} [{p2020['ci_lo']:+.3f}, {p2020['ci_hi']:+.3f}] log units"
    )
    print(
        f"20-min subsample: mean={p2020_20['matched_mean']}/{p2020_20['clocks']}, "
        f"signed mean={p2020_20['mean']:+.3f}"
    )

    # Whole-hour contrast
    hr_means = np.nanmean(np.log(x[:, :, :144]).reshape(31, 2, 24, 6), axis=-1)
    wh = np.nanmean(hr_means[:, :, 1::2] - hr_means[:, :, ::2], axis=2)
    wh_m, wh_lo, wh_hi, _, _ = ci_mean(wh.mean(axis=1))
    print(f"Whole-hour alternating contrast (odd-even hour mean): {wh_m:+.3f} [{wh_lo:+.3f}, {wh_hi:+.3f}] log units")

    # 3. Matched-pair correlation, patient-vs-control equality, individual trace counts, and phase-shift nulls
    alt_sign = np.where(np.arange(24) % 2 == 0, 1.0, -1.0)
    dlog_all = np.diff(np.log(x), axis=2)  # shape (31, 2, 144)
    b_obs = dlog_all[:, :, 5::6] * alt_sign
    jlog = np.nanmean(b_obs, axis=2)
    r_pair = stats.pearsonr(jlog[:, 0], jlog[:, 1])
    pc_m, pc_lo, pc_hi, _, pc_p = ci_mean(jlog[:, 0] - jlog[:, 1])
    n_pairs_pos = int((jlog.mean(axis=1) > 0).sum())
    per_trace_all = np.all(np.where(np.isfinite(b_obs), b_obs > 0, True), axis=2)
    n_traces_all24 = int(per_trace_all.sum())
    print(f"\n=== Paired Patient-Control Alternating Shift & Phase-Shift Nulls ===")
    print(f"Log cortisol alternating jump r = {r_pair.statistic:.3f} (p = {r_pair.pvalue:.3e}, n = 31 pairs; {n_pairs_pos}/31 pairs positive)")
    print(f"Patient minus control alternating step: {pc_m:+.3f} [{pc_lo:+.3f}, {pc_hi:+.3f}] log units (p = {pc_p:.3f})")
    print(f"Individual traces showing every observed boundary in alternating direction: {n_traces_all24}/62")

    # Phase-shift nulls keeping each series intact
    off_counts, off_means = [], []
    for s in range(1, 6):  # 10 to 50 min off clock hours
        bs = np.stack([dlog_all[:, :, (6 * j + 5 + s) % 144] for j in range(24)], axis=2) * alt_sign
        hm = np.nanmean(bs.reshape(62, 24), axis=0)
        off_counts.append(int((hm > 0).sum()))
        off_means.append(float(hm.mean()))
    rng_null = np.random.default_rng(3)
    pair_cnts, pair_means = [], []
    for _ in range(5000):
        sh = rng_null.integers(0, 144, size=31)
        rolled = np.stack([np.roll(dlog_all[i], int(sh[i]), axis=1) for i in range(31)], axis=0)
        hm = np.nanmean((rolled[:, :, 5::6] * alt_sign).reshape(62, 24), axis=0)
        pair_cnts.append(int((hm > 0).sum()))
        pair_means.append(float(hm.mean()))
    pair_cnts_arr = np.asarray(pair_cnts)
    pair_means_arr = np.asarray(pair_means)
    print(
        f"Phase-shift null (10-50 min off hour grid): agree={min(off_counts)}-{max(off_counts)}/24, "
        f"max signed mean={max(off_means):+.3f} (vs observed {p2020['mean']:+.3f})"
    )
    print(
        f"Random per-pair clock shifts (5,000 runs): 24/24 in {100.0 * np.mean(pair_cnts_arr == 24):.1f}% of runs, "
        f"max |mean step|={np.max(np.abs(pair_means_arr)):.3f} (0/5000 >= {p2020['mean']:.3f})"
    )

    # 4. Competitive RIA curve vs constant linear/log/compressive transforms cross-member MAE
    h, K = example_ria_params()
    boundc = lambda v: expit(-h * np.log(v / K))
    scales = {
        "linear": (lambda v: v, lambda v: np.ones_like(v)),
        "log": (np.log, lambda v: 1.0 / v),
        "log_x_plus_1": (lambda v: np.log(v + 1.0), lambda v: 1.0 / (v + 1.0)),
        "gain_ria": (lambda v: -np.log(boundc(v)), lambda v: h * (1.0 - boundc(v)) / v),
        "log_x_plus_3": (lambda v: np.log(v + 3.0), lambda v: 1.0 / (v + 3.0)),
    }
    ref = np.diff(x, axis=2)[:, :, 5::6] * alt_sign
    mid = (x[:, :, 5::6][:, :, :24] + x[:, :, 6::6]) / 2.0
    print("\n=== Cross-Member Block-Withheld Shift Prediction (MAE, µg/dL) ===")
    for name, (f, df) in scales.items():
        d = np.diff(f(x), axis=2)[:, :, 5::6] * alt_sign
        partner = d[:, ::-1]
        u = np.stack([np.nanmean(partner[:, :, np.arange(24) // 2 != i // 2], axis=2) for i in range(24)], axis=2)
        mae = float(np.nanmean(np.abs(ref - u / df(mid))))
        print(f"  {name:14s}: MAE = {mae:.3f}")

    # 5. Orientation-reversal check on consecutive 6-sample blocks
    t_idx = np.arange(144).reshape(12, 2, 6)
    obs_abs = None
    worse = 0
    for rev in (False, True):
        for ra in (False, True):
            for rb in (False, True):
                ix = t_idx.copy()
                if ra:
                    ix[:, 0] = ix[:, 0, ::-1]
                if rb:
                    ix[:, 1] = ix[:, 1, ::-1]
                if rev:
                    ix = ix[:, ::-1]
                mabs = float(np.nanmean(np.abs(np.diff(np.log(x[:, :, ix.ravel()]), axis=2)[:, :, 5::6])))
                if not (rev or ra or rb):
                    obs_abs = mabs
                elif mabs > obs_abs:
                    worse += 1
    print(f"Block-orientation check: observed mean |Δlog|={obs_abs:.3f}; {worse}/7 alternative orientations have larger jumps")

    # 6. Published pulse stems before even vs odd hours + disjoint-clock link
    pf = pulse_df.copy()
    pf["slot"] = (pf["time"] % 120) // 10

    def get_share(df, use_amp):
        vals = df["amplitude"] if use_amp else 1.0
        z = df.assign(v=vals).groupby(["pair", "role", "slot"])["v"].sum().unstack().reindex(columns=np.arange(12)).fillna(0.0)
        arr = z.to_numpy().reshape(31, 2, 12)
        return arr / arr.sum(axis=2, keepdims=True)

    print("\n=== Model-Estimated Pulse Concentration (20 min before even vs odd hours, 31 pairs) ===")
    y_amp = get_share(pf, True)
    y_cnt = get_share(pf, False)
    for label, arr in (("Amplitude share", y_amp), ("Pulse count share", y_cnt)):
        even = arr[:, :, 4:6].sum(axis=2)
        odd = arr[:, :, 10:12].sum(axis=2)
        dm, dlo, dhi, _, _ = ci_mean((even - odd).mean(axis=1))
        print(f"  {label:18s}: even={100 * even.mean():.2f}%, odd={100 * odd.mean():.2f}%, diff={100 * dm:+.2f} pp [{100 * dlo:+.2f}, {100 * dhi:+.2f}]")

    # Gain-scale alternating jump vs pulse excess amplitude share
    f_gain = scales["gain_ria"][0]
    jgain = np.nanmean(np.diff(f_gain(x), axis=2)[:, :, 5::6] * alt_sign, axis=2)
    exc_amp = y_amp[:, :, 4:6].sum(axis=2) - y_amp[:, :, 10:12].sum(axis=2)
    r_cp = stats.pearsonr(exc_amp[:, 0], jgain[:, 1]).statistic
    r_pc = stats.pearsonr(exc_amp[:, 1], jgain[:, 0]).statistic
    print(f"  Cross-partner shift->pulse excess: control->patient r={r_cp:.3f}, patient->control r={r_pc:.3f}")

    # Disjoint 12-hour halves (exclude shared 21:00 boundary: day=hours 0..10, night=hours 12..23)
    j_h = np.diff(f_gain(x), axis=2)[:, :, 5::6] * alt_sign
    p_day = pf[pf["time"] < 720]
    p_ngt = pf[pf["time"] >= 720]
    def half_exc(df):
        z = df.groupby(["pair", "role", "slot"])["amplitude"].sum().unstack().reindex(
            index=pd.MultiIndex.from_product([range(1, 32), [0, 1]]), columns=np.arange(12)
        ).fillna(0.0)
        arr = z.to_numpy().reshape(31, 2, 12)
        sh = arr / np.maximum(arr.sum(axis=2, keepdims=True), 1e-12)
        return sh[:, :, 4:6].sum(axis=2) - sh[:, :, 10:12].sum(axis=2)
    e_day, e_ngt = half_exc(p_day), half_exc(p_ngt)
    j_day, j_ngt = np.nanmean(j_h[:, :, :11], axis=2), np.nanmean(j_h[:, :, 12:], axis=2)
    r_vals = [
        stats.pearsonr(e_ngt[:, 0], j_day[:, 1]).statistic,
        stats.pearsonr(e_day[:, 0], j_ngt[:, 1]).statistic,
        stats.pearsonr(e_ngt[:, 1], j_day[:, 0]).statistic,
        stats.pearsonr(e_day[:, 1], j_ngt[:, 0]).statistic,
    ]
    print(f"  Disjoint-clock control(day)->patient(night) r={r_vals[0]:.3f}; mean of 4 opposite-half r={np.mean(r_vals):.3f}")

    # 7. Drawn pulse counts vs paper's 15-22 range & 13 CFS-only pairs 04:00-09:00 pulse amplitude sign check (time >= 1140)
    pcnt = pulse_df.groupby(["pair", "role"]).size().reindex(
        pd.MultiIndex.from_product([range(1, 32), [0, 1]]), fill_value=0
    )
    print(
        f"\n=== Drawn Pulse Counts per Panel (Paper reports range 15-22) ===\n"
        f"Panels with <15 drawn pulses: {int((pcnt < 15).sum())}/62 | >22 drawn pulses: {int((pcnt > 22).sum())}/62"
    )
    cfs_ids = sorted(cort_df[cort_df["group"] == "CFS"]["pair"].unique().tolist())
    assert len(cfs_ids) == 13
    sub = pulse_df[pulse_df["pair"].isin(cfs_ids) & (pulse_df["time"] >= 1140)]
    w = sub.groupby(["pair", "role"])["amplitude"].sum().unstack().reindex(cfs_ids).fillna(0.0).to_numpy()
    e4 = sub.groupby(["pair", "role"])["amplitude"].apply(lambda s: float(np.sqrt(np.sum(s ** 2)))).unstack().reindex(cfs_ids).fillna(0.0).to_numpy()
    diff = w[:, 0] - w[:, 1]
    wsr = stats.wilcoxon(diff, method="asymptotic")
    wsr_ex = stats.wilcoxon(diff, method="exact")
    wsr_e = stats.wilcoxon(e4[:, 0] - e4[:, 1], method="asymptotic")
    print(f"\n=== 13 CFS-Only Pairs 04:00-09:00 Displayed Pulse Sums ===")
    print(
        f"Patient mean={w[:, 0].mean():.2f}, Control mean={w[:, 1].mean():.2f}, "
        f"patients higher={int((diff > 0).sum())}/13, median diff={np.median(diff):+.2f}, "
        f"W={wsr.statistic:.0f}, asymptotic p={wsr.pvalue:.8f}, exact p={wsr_ex.pvalue:.6f}"
    )
    print(f"CFS 04:00-09:00 displayed pulse energy (L2 norm): asymptotic p={wsr_e.pvalue:.4f} (printed p=0.0277)")

    # 8. Manuscript Fig 6 duplicated panel check
    print("\n=== Pednekar et al. (2020) Preprint Fig. 6 Panel Geometry ===")
    check_manuscript_fig6(ms_pdf)

    # 9. Independent ULTRADIAN 212-adult 20-min comparator
    u = pd.read_csv(ultradian_csv, usecols=["MasterID", "SampleNo", "SampleTime", "Cortisol"])
    u = u.groupby("MasterID").filter(lambda z: len(z) == z["SampleNo"].nunique() == 72).copy()
    u["t"] = (pd.to_datetime(u["SampleTime"], format="%d/%m/%Y %H:%M") - pd.Timestamp("2000-01-02")).dt.total_seconds() / 60.0
    full = np.arange(int(u["t"].min()), int(u["t"].max()) + 1, 20)
    mat = u.pivot(index="MasterID", columns="t", values="Cortisol").reindex(columns=full).to_numpy(dtype=float)
    mat = np.where(mat > 0, mat, np.nan)
    pu = period_summary(mat, 20, full[0] / 60.0)
    print(f"\n=== Independent Comparator: ULTRADIAN Free-Living 20-min Cortisol (DOI 10.18710/5TW8YF) ===")
    print(
        f"Participants={pu['people']}, boundaries={pu['intervals']}, "
        f"matched={pu['matched_mean']}/{pu['clocks']}, signed mean={pu['mean']:+.4f}"
    )


# ---------------------------------------------------------------------------
# Optional Liu et al. (2014) PMC3979568 and 2015 ACTH PMC4592415 checks
# ---------------------------------------------------------------------------

def _runs(mask: np.ndarray) -> list[np.ndarray]:
    ii = np.flatnonzero(mask)
    if len(ii) == 0:
        return []
    return [a for a in np.split(ii, np.flatnonzero(np.diff(ii) > 1) + 1) if len(a)]


def _axes(pic: np.ndarray) -> tuple[list[int], list[int]]:
    black = pic < 70
    xv = [int(np.median(g)) for g in _runs(black.sum(axis=0) > 2000)]
    yv = [int(np.median(g)) for g in _runs(black.sum(axis=1) > 1750)]
    return xv, yv


def _tickscale(s: pd.DataFrame, strict: bool = False):
    s = s.dropna(subset=["number"])
    if len(s) == 1 and not strict:
        r = s.iloc[0]
        return (r.tick - r.y) / r.number, r.y
    cand = []
    for i in s.itertuples():
        for j in s.itertuples():
            if not (i.number > j.number and 0 <= j.number < i.number < 120):
                continue
            slope = (i.tick - j.tick) / (i.number - j.number)
            if slope >= -1:
                continue
            zero = i.tick - slope * i.number
            good = np.abs(s.tick - (zero + slope * s.number)) < 3
            cand.append((-int(good.sum()), abs(zero - i.y), slope, zero))
    if not cand:
        return None
    n, dist, slope, zero = min(cand)
    if strict and (n > -2 or dist > 17):
        return None
    return slope, zero


def _split_panel(mask: np.ndarray, grid: np.ndarray, slope: float, zero: float) -> np.ndarray:
    p = mask.copy()
    p[:, :3] = False
    p[-3:, :] = False
    for f in (10.0 / 24.0, 20.0 / 24.0):
        u = round(f * (p.shape[1] - 1))
        p[-28:, u - 3 : u + 4] = False
    p[np.flatnonzero(p[:, :25].sum(1) > 14), :25] = False
    ll, _ = ndi.label(p, np.ones((3, 3)))
    boxes = ndi.find_objects(ll)
    dim = np.array([max(s[1].stop - s[1].start, (s[0].stop - s[0].start) * 0.12) for s in boxes])
    ruled = np.isin(ll, np.flatnonzero(dim >= 25) + 1)

    def extract(pix):
        y = np.array([np.median(np.flatnonzero(z)) if np.any(z) else np.nan for z in pix.T])
        ii = np.flatnonzero(np.isfinite(y))
        if len(ii) < 3:
            return grid + np.nan
        miss = np.min(np.abs(grid[:, None] - ii[None, :]), axis=1) > 7.5
        seq = (np.interp(grid, ii, y[ii]) - zero) / slope
        return np.where((seq > 0) & (~miss), seq, np.nan)

    return np.stack([extract(p & ~ruled), extract(ruled)])


def _filled(raw: np.ndarray) -> np.ndarray:
    return np.stack([np.interp(np.arange(len(z)), np.where(np.isfinite(z))[0], z[np.isfinite(z)]) for z in raw])


def _dephase(v: np.ndarray, m: int = 12) -> np.ndarray:
    return v - np.stack([np.mean(v[:, k::m], axis=1) for k in range(m)], axis=1)[:, np.arange(v.shape[1]) % m]


def _high(v: np.ndarray, m: int = 6) -> np.ndarray:
    kernel = np.ones(2 * m + 1) / (2 * m)
    kernel[[0, -1]] /= 2.0
    return v[:, m:-m] - np.stack([np.convolve(x, kernel, "valid") for x in v])


def _lead_metric(v: np.ndarray) -> float:
    a, c = v
    sig = np.sqrt(np.mean(a * a) * np.mean(c * c))
    ap = np.array([np.mean(a[:-i] * c[i:]) for i in range(1, 4)])
    cp = np.array([np.mean(c[:-i] * a[i:]) for i in range(1, 4)])
    return float(np.mean(ap - cp) / sig)


def _extract_embedded_gray(pdf_path: Path, page_1based: int, prefer_pdfimages: bool = True) -> np.ndarray:
    """Extract embedded figure image as grayscale uint8."""
    import shutil
    import subprocess
    from PIL import Image

    if prefer_pdfimages and shutil.which("pdfimages") is not None:
        with tempfile.TemporaryDirectory() as td:
            prefix = str(Path(td) / "fig")
            subprocess.check_call(["pdfimages", "-png", "-f", str(page_1based), "-l", str(page_1based), str(pdf_path), prefix])
            files = sorted(Path(td).glob("fig-*.png"))
            if files:
                return np.asarray(Image.open(files[0]).convert("L"))
    import pypdf

    reader = pypdf.PdfReader(str(pdf_path))
    return np.asarray(reader.pages[page_1based - 1].images[0].image.convert("L"))


def run_liu2014_audit(pdf_path: Path) -> None:
    imgs = {
        "patients": _extract_embedded_gray(pdf_path, 16),
        "controls": _extract_embedded_gray(pdf_path, 17),
    }
    data = []
    for lab in ("patients", "controls"):
        pic = imgs[lab]
        ticks = pd.read_csv(CALIB_DIR / f"ticks_{lab}.tsv", sep="\t")
        for _, s in ticks.groupby("panel"):
            q = _tickscale(s, strict=False)
            if q is None:
                continue
            slope, zero = q
            x, y, top = map(int, s.iloc[0][["x", "y", "top"]])
            end = next(g[-1] for g in _runs(pic[y] < 100) if g[0] < x + 4 and g[-1] > x + 300)
            grid = np.linspace(0, end - x, 145)
            data.append((lab, _split_panel(pic[top : y + 1, x : end + 1] < 100, grid, slope, zero - top)))

    z = np.stack([v for _, v in data])
    a_diff = np.diff(np.log(z), axis=-1).reshape(len(z), 2, 24, 6)
    alt = (-1.0) ** np.arange(24)
    u = a_diff[:, :, :, 5] * alt
    n_acth_opp = int((np.nanmean(u[:, 0], axis=0) < 0).sum())
    n_cort_pos = int((np.nanmean(u[:, 1], axis=0) > 0).sum())

    # Spectra: mean cosine of ACTH-cortisol phase gap at 11, 12, 13 cpd
    p_mask = np.array([lab == "patients" for lab, _ in data])
    w = np.log(np.stack([_filled(v) for _, v in data]))[:, :, :144]
    t = np.arange(144) - 71.5
    w = w - w.mean(axis=2, keepdims=True)
    w = w - ((w @ t) / (t @ t))[:, :, None] * t
    fft = np.fft.rfft(w, axis=2) / 144.0
    cross = fft[:, 0] * fft[:, 1].conj()
    cos_all = np.real(cross / np.maximum(np.abs(cross), 1e-12))

    print(f"\n=== Liu et al. (2014) PMC3979568 Figs. 1-2 (n={len(data)}: {int(p_mask.sum())} patients, {int((~p_mask).sum())} controls) ===")
    print(f"On-the-hour alternating means: cortisol={n_cort_pos}/24 positive, ACTH={n_acth_opp}/24 opposite-sign")
    print("Mean cosine of ACTH-cortisol phase gap (11 / 12 / 13 cycles per day):")
    for grp_name, gm in (("patients", p_mask), ("controls", ~p_mask), ("all", np.ones(len(data), bool))):
        print(f"  {grp_name:8s}: 11={cos_all[gm, 11].mean():+.3f}, 12={cos_all[gm, 12].mean():+.3f}, 13={cos_all[gm, 13].mean():+.3f}")

    # Honest directed-lag caveat: ACTH lead over cortisol before vs after removing 2h profile
    rng = np.random.default_rng(2026121807)
    for filt_name, fn in (("raw_highpass", lambda v: _high(v)), ("dephased_2h_highpass", lambda v: _high(_dephase(v)))):
        vals = np.array([_lead_metric(fn(np.log(_filled(v)))) for _, v in data])
        vp, vc = vals[p_mask], vals[~p_mask]
        bp = rng.multinomial(len(vp), np.ones(len(vp)) / len(vp), 10000) @ vp / len(vp)
        bc = rng.multinomial(len(vc), np.ones(len(vc)) / len(vc), 10000) @ vc / len(vc)
        ratio = vp.mean() / vc.mean()
        rlo, rhi = np.percentile(bp / bc, [2.5, 97.5])
        dlo, dhi = np.percentile(bp - bc, [2.5, 97.5])
        print(
            f"  ACTH lead ({filt_name}): patients={vp.mean():.3f}, controls={vc.mean():.3f}, "
            f"diff={vp.mean() - vc.mean():+.3f} [{dlo:+.3f}, {dhi:+.3f}], "
            f"ratio={ratio:.2f} [{rlo:.2f}, {rhi:.2f}]"
        )


def run_acth2015_audit(pdf_path: Path) -> None:
    img = _extract_embedded_gray(pdf_path, 16, prefer_pdfimages=False)
    ink = img < 100
    xx, yy = _axes(img)
    tab = pd.read_csv(CALIB_DIR / "axis_2015.tsv", sep="\t").dropna(subset=["number"])
    params = []
    for (r, c), ss in tab.groupby(["row", "col"]):
        s = ss[ss["number"].between(0, 150)]
        cand = []
        for i, aa in s.iterrows():
            for j, bb in s.iterrows():
                if aa.number <= bb.number:
                    continue
                scale = (aa.tick - bb.tick) / (aa.number - bb.number)
                if scale >= -1:
                    continue
                oz = aa.tick - scale * aa.number
                good = np.abs(s.tick - (oz + scale * s.number)) < 2.5
                cand.append((int(good.sum()), abs(oz - yy[r]), scale, oz))
        if not cand:
            continue
        cand.sort(key=lambda e: (-e[0], e[1]))
        if cand[0][0] < 2:
            continue
        params.append((r * 6 + c + 1, xx[c], yy[r], int(s["top"].iloc[0]), cand[0][2], cand[0][3]))
    # Five panels with clipped top labels or small 0 aligned on bottom axis (native tick coordinates).
    for panel, top_tick, top_val, bot_tick, bot_val in (
        (13, 1436, 10, 1683, 5),
        (15, 1436, 10, 1680, 5),
        (21, 2153, 10, 2397, 5),
        (23, 2352, 10, 2641, 0),
        (36, 3729, 5, 4069, 0),
    ):
        r, c = divmod(panel - 1, 6)
        sc = (top_tick - bot_tick) / (top_val - bot_val)
        params.append((panel, xx[c], yy[r], max(0, yy[r] - 505), sc, top_tick - top_val * sc))
    params.sort(key=lambda e: e[0])
    assert len(params) == 36

    out = [[], []]
    for panel, x, y, top, slope, zero in params:
        edges = [seg[-1] for seg in _runs(ink[y]) if seg[0] < x + 4 and seg[-1] > x + 270]
        if not edges and panel == 17:
            edges = [2935]
        edge = edges[0]
        pic = img[top : y + 1, x : edge + 1]
        black = pic < 48
        gray = (pic > 73) & (pic < 150) & (ndi.distance_transform_edt(~black) > 2)
        grid = np.linspace(0, edge - x, 145)
        for role, good in enumerate((gray, black)):
            g = good.copy()
            g[:, :4] = False
            g[-4:, :] = False
            for frac in (10.0 / 24.0, 20.0 / 24.0):
                pos = round(frac * (edge - x))
                g[-30:, pos - 4 : pos + 5] = False
            g[np.flatnonzero(g[:, :25].sum(1) > 13), :25] = False
            c = np.array([np.median(np.flatnonzero(w)) if w.any() else np.nan for w in g.T])
            ix = np.flatnonzero(np.isfinite(c))
            if len(ix) < 100:
                out[role].append(np.full(len(grid), np.nan))
            else:
                c[ix] = medfilt(c[ix], 3)
                dist = np.min(np.abs(grid[:, None] - ix[None, :]), axis=1)
                vals = (np.interp(grid, ix, c[ix]) - (zero - top)) / slope
                vals[(dist > 7.5) | (vals <= 0)] = np.nan
                out[role].append(vals)

    light, dark = np.asarray(out[0]), np.asarray(out[1])
    alt = (-1.0) ** np.arange(24)
    print(f"\n=== 2015 ACTH-Only Plot (PMC4592415 Fig. 1, 36 paired panels) ===")
    for name, arr in (("light (patients)", light), ("dark (controls)", dark), ("combined (72)", np.vstack([light, dark]))):
        j = np.diff(np.log(arr), axis=1)[:, 5::6] * alt
        opp = int((np.nanmean(j, axis=0) < 0).sum())
        pm = np.nanmean(j, axis=1)
        m, lo, hi, _, _ = ci_mean(pm)
        print(f"  {name:18s}: opposite-sign={opp}/24 boundaries, signed mean={m:+.3f} [{lo:+.3f}, {hi:+.3f}] log units")
    jl = np.nanmean(np.diff(np.log(light), axis=1)[:, 5::6] * alt, axis=1)
    jd = np.nanmean(np.diff(np.log(dark), axis=1)[:, 5::6] * alt, axis=1)
    r = stats.pearsonr(jl, jd)
    print(f"  Paired light-vs-dark alternating shift r = {r.statistic:.3f} (p = {r.pvalue:.3e})")


def main() -> None:
    ap = argparse.ArgumentParser(description="Verify Michigan 2004-2020 HPA-axis alternating-hour signature.")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "michigan_hpa_cache",
        help="Cache directory for downloaded public files (default: system temp dir)",
    )
    ap.add_argument("--liu2014-pdf", type=Path, default=None, help="Optional path to public Liu et al. 2014 PDF (PMC3979568)")
    ap.add_argument("--acth2015-pdf", type=Path, default=None, help="Optional path to public 2015 ACTH PDF (PMC4592415)")
    args = ap.parse_args()

    supp_pdf = ensure_file(args.cache_dir, "michigan2020_supp.pdf", *SOURCES["michigan2020_supp.pdf"])
    ms_pdf = ensure_file(args.cache_dir, "michigan2020.pdf", *SOURCES["michigan2020.pdf"])
    ultradian_csv = ensure_file(args.cache_dir, "md_data_controls.csv", *SOURCES["md_data_controls.csv"])

    x, cort_df, pulse_df = extract_2020_supp(supp_pdf)
    run_2020_audit(x, cort_df, pulse_df, ultradian_csv, ms_pdf)

    if args.liu2014_pdf is not None:
        run_liu2014_audit(args.liu2014_pdf)
    else:
        print("\n[Skipped optional Liu et al. 2014 (PMC3979568) check: pass --liu2014-pdf PATH after browser download]")

    if args.acth2015_pdf is not None:
        run_acth2015_audit(args.acth2015_pdf)
    else:
        print("[Skipped optional 2015 ACTH (PMC4592415) check: pass --acth2015-pdf PATH after browser download]")


if __name__ == "__main__":
    main()
