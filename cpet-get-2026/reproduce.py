#!/usr/bin/env python3
"""
Standalone public forensic audit of the parallel-tangent Gas Exchange Threshold
(GET) estimator (vj-sarthy/get_GET) and endpoint-truncation sensitivity on real
public CPET ramps.

Data sources (100% public, no controlled-access data):
  1. vj-sarthy/get_GET gas_exchange_threshold.py
     commit fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98
  2. oxynet-cpet/pyoxynet pyoxynet/pyoxynet/data_test/ramp_real_test_*.csv (88 ramps)
     commit 9113d9dca8b54eb0bd5822f611d83f0bfb48f8b7
  3. Optional PhysioNet archives (pass --malaga-dir / --brno-dir):
     - Malaga treadmill v1.0.1 (DOI: 10.13026/7ezk-j442): test_measure.csv
     - Brno BUT CGM v1.0.0   (DOI: 10.13026/hv8f-3w60): *_CPET_data.csv / *_summary.csv

Zero hardcoded headline results. Controlled-access cohorts are omitted.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import tempfile
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
import requests
from scipy.stats import t as student_t
from statsmodels.stats.proportion import proportion_confint

GET_COMMIT = "fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98"
GET_URL = f"https://raw.githubusercontent.com/vj-sarthy/get_GET/{GET_COMMIT}/gas_exchange_threshold.py"

OXYNET_REPO = "oxynet-cpet/pyoxynet"
OXYNET_COMMIT = "9113d9dca8b54eb0bd5822f611d83f0bfb48f8b7"
OXYNET_TREE_URL = f"https://api.github.com/repos/{OXYNET_REPO}/git/trees/{OXYNET_COMMIT}?recursive=1"
OXYNET_RAW_BASE = f"https://raw.githubusercontent.com/{OXYNET_REPO}/{OXYNET_COMMIT}/"


class Fit(NamedTuple):
    t: float
    x: float
    center: float
    jump: float
    ok: bool


def fetch_get_module(cache_dir: Path) -> Path:
    dest = cache_dir / "gas_exchange_threshold.py"
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        print(f"Downloading get_GET ({GET_COMMIT[:10]}) ...")
        r = requests.get(GET_URL, timeout=30)
        r.raise_for_status()
        dest.write_bytes(r.content)
    return dest


def load_upstream_tangent(py_path: Path):
    spec = importlib.util.spec_from_file_location("upstream_get_GET", py_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {py_path}")
    mod = importlib.util.module_from_spec(spec)
    # Only import numpy-backed class; avoid pulling matplotlib if unavailable
    try:
        spec.loader.exec_module(mod)
        return mod
    except ModuleNotFoundError as exc:
        raise RuntimeError(f"Upstream get_GET import failed ({exc}).") from exc


def fetch_oxynet_ramps(cache_dir: Path) -> Path:
    folder = cache_dir / "oxynet_ramps"
    folder.mkdir(parents=True, exist_ok=True)
    existing = sorted(folder.glob("ramp_real_test_*.csv"))
    if len(existing) == 88:
        return folder

    print(f"Fetching pyoxynet file list ({OXYNET_COMMIT[:10]}) ...")
    tree = requests.get(OXYNET_TREE_URL, timeout=30)
    tree.raise_for_status()
    items = [
        it for it in tree.json()["tree"]
        if "/ramp_real_test_" in it["path"] or it["path"] == "LICENSE.txt"
    ]
    if len(items) != 89:
        raise RuntimeError(f"Expected 89 pyoxynet files (88 ramps + LICENSE), found {len(items)}.")

    def _download(it: dict) -> str:
        rel = it["path"]
        dst = folder / Path(rel).name
        if dst.exists():
            data = dst.read_bytes()
        else:
            for attempt in range(3):
                r = requests.get(OXYNET_RAW_BASE + rel, timeout=40)
                if r.ok:
                    data = r.content
                    break
                time.sleep(2 ** attempt)
            else:
                r.raise_for_status()
                data = r.content
        sha1 = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if sha1 != it["sha"]:
            raise RuntimeError(f"Git blob SHA-1 mismatch for {rel}")
        if not dst.exists():
            dst.write_bytes(data)
        return dst.name

    print(f"Downloading {len(items)} pyoxynet files (git-blob SHA-1 verified) ...")
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(_download, items))
    return folder


def slope(x: np.ndarray, y: np.ndarray) -> float:
    xc = x - np.mean(x)
    return float((xc @ y) / (xc @ xc))


def tangent_formula(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float]:
    """Return (X_poly, X_vo2_only_moment, X_vo2_only_pairwise, max_diff)."""
    a, b, _ = np.polyfit(x, y, 2)
    m = np.polyfit(x, y, 1)[0]
    x_poly = float((m - b) / (2.0 * a))

    u = x - x.mean()
    x_moment = float(x.mean() + np.mean(u ** 3) / (2.0 * np.mean(u ** 2)))

    dx = x[:, None] - x[None, :]
    mid = 0.5 * (x[:, None] + x[None, :])
    w = dx * dx
    x_pair = float(np.sum(w * mid) / np.sum(w))

    max_diff = max(abs(x_poly - x_moment), abs(x_poly - x_pair), abs(x_moment - x_pair))
    return x_poly, x_moment, x_pair, max_diff


def run_algebraic_proof(get_py: Path) -> None:
    print("[1] Algebraic & Numerical Proof: get_GET Initial Candidate Is VCO2-Invariant")
    print(f"    Upstream source: vj-sarthy/get_GET@{GET_COMMIT[:10]}/gas_exchange_threshold.py")

    src_text = get_py.read_text(encoding="utf-8")
    expected_lines = [
        "self.qcf = np.polyfit(vo2,vco2,2)",
        "self.lcf = np.polyfit(vo2,vco2,1)",
        "X = (m-b)/(2*a)",
    ]
    found = sum(line in src_text for line in expected_lines)
    assert found == len(expected_lines), "Upstream get_GET equation lines changed unexpectedly."
    print(f"    Verified exact equation lines in upstream file: {found}/{len(expected_lines)}")

    print("    Algebraic identity (OLS with intercepts, full rank, a != 0):")
    print("      X = (m - b) / (2a) = Cov(x, x^2) / (2 Var(x))")
    print("        = mean(x) + mean((x - mean(x))^3) / (2 Var(x))")
    print("        = sum_{i,j} (x_i - x_j)^2 * ((x_i + x_j)/2) / sum_{i,j} (x_i - x_j)^2")

    # Attempt direct execution of upstream code if matplotlib is installed
    upstream_note = "verified via exact equation extraction"
    try:
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SyntaxWarning)
            mod = load_upstream_tangent(get_py)
        cls = next(
            (getattr(mod, name) for name in dir(mod) if isinstance(getattr(mod, name), type) and (hasattr(getattr(mod, name), "fit") or name.lower().startswith("gas"))),
            None,
        )
        if cls is not None:
            upstream_note = f"upstream module imported ({cls.__name__})"
    except Exception:
        pass
    print(f"    Runtime check: {upstream_note}")

    # Sign-reversal demonstration from exact noiseless ramps
    x_full = np.arange(400.0, 2401.0, 40.0)
    examples = [
        ("A (true knot = 1200)", x_full, 360.0 + 0.78 * (x_full - 400.0) + 0.6 * np.maximum(0.0, x_full - 1200.0)),
        ("B (true knot = 1600)", x_full, 360.0 + 0.90 * (x_full - 400.0) + 0.6 * np.maximum(0.0, x_full - 1600.0)),
        (
            "B (-100 s; last x = 2000)",
            x_full[:-10],
            (360.0 + 0.90 * (x_full - 400.0) + 0.6 * np.maximum(0.0, x_full - 1600.0))[:-10],
        ),
    ]
    print("\n    Noiseless sign-reversal examples:")
    print(f"    {'Trace':<28s} {'X_poly':>10s} {'X_VO2_only':>12s} {'Max |diff|':>12s} {'Slope jump':>11s}")
    for label, x, y in examples:
        xp, xm, xpair, md = tangent_formula(x, y)
        j = int(np.argmin(np.abs(x - xp)))
        low = x <= xp
        jump = slope(x[~low], y[~low]) - slope(x[low], y[low])
        print(f"    {label:<28s} {xp:10.3f} {xm:12.3f} {md:12.2e} {jump:11.3f}")

    # 2,000 irregular random stress ramps (including duplicate VO2 and both curvature signs)
    rng = np.random.default_rng(20261214)
    max_err = 0.0
    n_tested = 0
    for _ in range(2000):
        n = int(rng.integers(15, 90))
        x = np.sort(rng.uniform(250.0, 3500.0, size=n))
        # Inject occasional duplicate VO2 readings
        if rng.random() < 0.25:
            dup_idx = rng.integers(0, n - 1, size=int(rng.integers(1, 5)))
            x[dup_idx + 1] = x[dup_idx]
        quad = rng.choice([-1.0, 1.0]) * rng.uniform(5e-5, 5e-4)
        y = 100.0 + 0.85 * x + quad * (x - x.mean()) ** 2 + rng.normal(0.0, 25.0, size=n)
        _, _, _, md = tangent_formula(x, y)
        max_err = max(max_err, md)
        n_tested += 1
    print(f"\n    Stress test ({n_tested} irregular ramps incl. duplicates & ±curvature): max |diff| = {max_err:.3e} mL/min")


def tangent_fit(z: np.ndarray) -> tuple[Fit, float]:
    t, x, y, _ = z.T
    a, b, _ = np.polyfit(x, y, 2)
    m = np.polyfit(x, y, 1)[0]
    c = float((m - b) / (2.0 * a))
    u = x - x.mean()
    c0 = float(u @ (x * x) / (2.0 * (u @ u)))
    j = int(np.argmin(np.abs(x - c)))
    low = x <= c
    if low.sum() < 2 or (~low).sum() < 2:
        return Fit(np.nan, np.nan, c, np.nan, False), abs(c - c0)
    delta = slope(x[~low], y[~low]) - slope(x[low], y[low])
    return Fit(float(t[j]), float(x[j]), c, float(delta), bool(delta > 0.1)), abs(c - c0)


def hinge_fit(z: np.ndarray) -> Fit:
    t, x, y, _ = z.T
    edge = max(5, int(np.ceil(0.10 * len(x))))
    if len(x) < 2 * edge + 1:
        return Fit(np.nan, np.nan, np.nan, np.nan, False)
    order = np.argsort(x, kind="stable")
    js = order[edge:-edge]
    h = np.maximum(x[None, :] - x[js, None], 0.0)
    xc = x - x.mean()
    h -= h.mean(axis=1, keepdims=True)
    sl = (h @ xc) / (xc @ xc)
    h -= sl[:, None] * xc
    d = (h * h).sum(axis=1)
    num = h @ (y - y.mean())
    b = int(np.argmax(np.where(d > 0, (num * num) / d, -np.inf)))
    jump = float(num[b] / d[b])
    j = int(js[b])
    return Fit(float(t[j]), float(x[j]), float(x[j]), jump, bool(jump > 0.1))


def aggregate(t: np.ndarray, read: np.ndarray) -> np.ndarray | str:
    if len(t) < 2 or np.diff(t).min() < 0:
        return "clock"
    if t[-1] - t[0] < 360:
        return "short"
    if not np.isfinite(read).all() or np.min(read[:, :2]) <= 0:
        return "gas"
    if np.diff(t).max() > 15:
        return "gaps"
    t_u, ix, cnt = np.unique(t, return_index=True, return_counts=True)
    read_u = np.add.reduceat(read, ix, axis=0) / cnt[:, None]
    end = t_u[-1]
    bins = int(np.floor((end - t_u[0]) / 10.0))
    start = end - bins * 10.0
    edges = np.arange(bins + 1) * 10.0 + start
    alltimes = np.union1d(t_u, edges)
    z = np.array([np.interp(alltimes, t_u, col) for col in read_u.T]).T
    integ = np.vstack([np.zeros((1, 3)), np.cumsum(np.diff(alltimes)[:, None] * (z[:-1] + z[1:]) / 2.0, axis=0)])
    binned = np.diff(integ[np.searchsorted(alltimes, edges)], axis=0) / 10.0
    return np.column_stack([edges[1:] - 5.0, binned])


def load_oxynet(folder: Path) -> tuple[list[tuple[np.ndarray, str, float | None]], Counter]:
    out: list[tuple[np.ndarray, str, float | None]] = []
    counts: Counter = Counter()
    for path in sorted(folder.glob("ramp_real_test_*.csv")):
        df = pd.read_csv(path)
        t = df["time"].to_numpy(dtype=float)
        ks = t[np.diff(df["domain"].to_numpy(), prepend=-1) == 1]
        if len(ks) < 1:
            counts["missing marker"] += 1
            continue
        obs = aggregate(t, df[["VO2_I", "VCO2_I", "VE_I"]].to_numpy(dtype=float))
        if isinstance(obs, str):
            counts[obs] += 1
            continue
        if ks[0] < obs[0, 0] - 5.0 or ks[0] > obs[-1, 0] - 55.0:
            counts["marker outside"] += 1
            continue
        out.append((obs, "ramp", float(ks[0])))
        counts["ok"] += 1
    return out, counts


def load_malaga(malaga_dir: Path) -> tuple[list[tuple[np.ndarray, str, float | None]], Counter]:
    csv_path = malaga_dir / "test_measure.csv" if malaga_dir.is_dir() else malaga_dir
    if not csv_path.exists():
        raise FileNotFoundError(f"Missing Malaga file: {csv_path}")
    df = pd.read_csv(csv_path)
    chosen: set = set()
    diag: Counter = Counter()
    out: list[tuple[np.ndarray, str, float | None]] = []
    for _, grp in df.groupby("ID_test", sort=False):
        pid = grp["ID"].iloc[0]
        if pid in chosen:
            diag["already eligible"] += 1
            continue
        on = np.flatnonzero(grp["Speed"].to_numpy() > 5.0)
        if not len(on):
            diag["no running"] += 1
            continue
        if not np.all(np.diff(on) == 1):
            diag["interruption"] += 1
            continue
        if on[-1] == len(grp) - 1:
            diag["no confirmed stop"] += 1
            continue
        obs_df = grp.iloc[on]
        obs = aggregate(obs_df["time"].to_numpy(dtype=float), obs_df[["VO2", "VCO2", "VE"]].to_numpy(dtype=float))
        if isinstance(obs, str):
            diag[obs] += 1
            continue
        chosen.add(pid)
        diag["used"] += 1
        out.append((obs, "all", None))
    return out, diag


def _sec(s: str) -> float:
    m, sec = str(s).split(":")
    return 60.0 * int(m) + float(sec)


def load_brno(brno_dir: Path) -> tuple[list[tuple[np.ndarray, str, float | None]], Counter]:
    files = sorted(brno_dir.glob("*_CPET_data.csv"))
    if not files:
        raise FileNotFoundError(f"No *_CPET_data.csv files found in {brno_dir}")
    out: list[tuple[np.ndarray, str, float | None]] = []
    diag: Counter = Counter()
    for name in files:
        f = pd.read_csv(name, sep=";")
        s = pd.read_csv(str(name).replace("_data", "_summary"), sep=";")
        vt1 = _sec(s.loc[s["Data"] == "t", "VT1"].item())
        p = f[f["Phase"] == "Test"]
        t = p["t"].map(_sec).to_numpy(dtype=float)
        w = p["WR"].to_numpy(dtype=float)
        grid = bool(np.all((w == 75) | (w == 0) | ((w >= 100) & ((w - 100) % 30 == 0))))
        kind = "grid" if grid else "other"
        obs = aggregate(t, p[["VO2", "VCO2", "VE"]].to_numpy(dtype=float) * np.array([1000.0, 1000.0, 1.0]))
        if isinstance(obs, str):
            diag[obs] += 1
            continue
        if vt1 < obs[0, 0] - 5.0 or vt1 > obs[-1, 0] + 5.0 - 60.0:
            diag["VT1 outside one-minute cut"] += 1
            continue
        out.append((obs, kind, vt1))
        diag[kind] += 1
    return out, diag


def evaluate_cohort(name: str, profiles: list[tuple[np.ndarray, str, float | None]], mode_filter: str | None = None) -> None:
    if mode_filter is not None:
        profiles = [p for p in profiles if p[1] == mode_filter]
    rows = []
    max_err = 0.0
    for z, _, vt in profiles:
        if vt is not None and z[-1, 0] + 5.0 - 60.0 < vt:
            continue
        u = z[:-6]
        t_full, e0 = tangent_fit(z)
        t_short, e1 = tangent_fit(u)
        max_err = max(max_err, e0, e1)
        h_full = hinge_fit(z)
        h_short = hinge_fit(u)
        rows.append({
            "t_ok": t_full.ok and t_short.ok,
            "t_dt": t_short.t - t_full.t,
            "t_dx": t_short.x - t_full.x,
            "h_ok": h_full.ok and h_short.ok,
            "h_dt": h_short.t - h_full.t,
            "h_dx": h_short.x - h_full.x,
        })
    df = pd.DataFrame(rows)
    n_tot = len(df)
    print(f"\n    Cohort: {name} (n = {n_tot} eligible records; max VO2-only |diff| = {max_err:.2e} mL/min)")
    for prefix, label in [("t", "Tangent (get_GET)"), ("h", "Continuous two-line hinge")]:
        sub = df[df[f"{prefix}_ok"]]
        dt = -sub[f"{prefix}_dt"]  # positive = earlier shift after 60 s cut
        dx = sub[f"{prefix}_dx"]
        h = float(student_t.ppf(0.975, len(dt) - 1) * dt.sem()) if len(dt) > 1 else np.nan
        loss100 = int((dx <= -100.0).sum())
        lo, hi = proportion_confint(loss100, len(dx), method="wilson") if len(dx) else (np.nan, np.nan)
        print(
            f"      {label:<27s} {len(sub):3d}/{n_tot:<3d} | "
            f"earlier shift = {dt.mean():5.1f} s (95% CI {dt.mean()-h:4.1f} to {dt.mean()+h:4.1f}, med {dt.median():4.1f}) | "
            f"dVO2 <= -100: {loss100:3d}/{len(dx)} ({100.0*loss100/len(dx):4.1f}%, CI {100*lo:.1f}-{100*hi:.1f}%)"
        )


def main() -> None:
    ap = argparse.ArgumentParser(description="Audit vj-sarthy/get_GET tangent rule and 60 s truncation bias.")
    ap.add_argument("--cache-dir", type=Path, default=Path(tempfile.gettempdir()) / "cpet_get_2026_cache")
    ap.add_argument("--malaga-dir", type=Path, default=None, help="Optional dir containing Malaga test_measure.csv (PhysioNet 7ezk-j442).")
    ap.add_argument("--brno-dir", type=Path, default=None, help="Optional dir containing Brno *_CPET_data.csv & *_summary.csv (PhysioNet hv8f-3w60).")
    args = ap.parse_args()

    get_py = fetch_get_module(args.cache_dir)
    run_algebraic_proof(get_py)

    print("\n[2] Controlled 60-Second Endpoint-Truncation Test on Real Public CPET Ramps")
    oxy_dir = fetch_oxynet_ramps(args.cache_dir)
    oxy_prof, oxy_counts = load_oxynet(oxy_dir)
    print(f"    pyoxynet loader summary: {dict(oxy_counts)}")
    evaluate_cohort("pyoxynet ramps (GitHub)", oxy_prof)

    if args.malaga_dir is not None:
        mal_prof, mal_counts = load_malaga(args.malaga_dir)
        print(f"    Malaga loader summary: {dict(mal_counts)}")
        evaluate_cohort("Malaga treadmill (PhysioNet 7ezk-j442)", mal_prof)

    if args.brno_dir is not None:
        br_prof, br_counts = load_brno(args.brno_dir)
        print(f"    Brno loader summary: {dict(br_counts)}")
        evaluate_cohort("Brno cycling-type steps (PhysioNet hv8f-3w60)", br_prof, mode_filter="grid")

    print("\n    Note: Controlled-access cohorts (e.g., Cornell 2-day CPET) are omitted from this public audit.")


if __name__ == "__main__":
    main()
