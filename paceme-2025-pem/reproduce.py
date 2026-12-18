#!/usr/bin/env python3
"""
Standalone public forensic audit of the UK Pace Me long COVID trial workbook
(Sanal-Hayes et al., Nature Communications 2025; DOI: 10.1038/s41467-025-64831-y;
Figshare dataset: https://doi.org/10.6084/m9.figshare.30053614).

Recomputes directly from the released Excel workbook (zero hardcoded outputs):
  1. Baseline-to-month-6 DSQ-PEM screen transitions (complete pairs, n = 161),
     highlighting discordant negative screens where all 5 severity ratings are
     0 while at least 1 symptom has frequency >= 2 ("about half the time").
  2. First observed positive-to-negative DSQ-PEM transitions across consecutive
     follow-up surveys (months 1-6).
  3. Monthly-swing asymmetry on the reconstructed 0-80 DSQ-PEM scale
     (equal-person-weight mean absolute change, worsening, improvement, and
     consecutive reversals across triples).

Note: Automated requests to Figshare may return HTTP 403 depending on network.
If blocked, download PEM_stacked_FOR_SHARING.xlsx from the Figshare DOI manually
and pass --xlsx /path/to/PEM_stacked_FOR_SHARING.xlsx (or place it in --data-dir).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy.stats import binomtest
from statsmodels.stats.weightstats import CompareMeans

FIGSHARE_DOI = "https://doi.org/10.6084/m9.figshare.30053614"
FIGSHARE_API = "https://api.figshare.com/v2/articles/30053614"
EXPECTED_NAMES = ["PEM_stacked_FOR_SHARING.xlsx", "source.xlsx", "paceme.xlsx"]
DURATION_MAP = {"≤1hr": 0, "â‰¤1hr": 0, "2-3hr": 1, "4-10hr": 2, "11-13hr": 3, "14-23hr": 4, "≥25hrs": 5, "â‰¥25hrs": 5}


def resolve_workbook(explicit: Path | None, data_dir: Path, download: bool) -> Path:
    if explicit is not None:
        if not explicit.exists():
            raise FileNotFoundError(f"Workbook not found: {explicit}")
        return explicit
    for name in EXPECTED_NAMES:
        cand = data_dir / name
        if cand.exists():
            return cand
    if download:
        try:
            print(f"Resolving Figshare metadata from {FIGSHARE_API} ...")
            resp = requests.get(FIGSHARE_API, timeout=20, headers={"User-Agent": "Mozilla/5.0"})
            resp.raise_for_status()
            files = resp.json().get("files", [])
            xlsx_files = [f for f in files if f.get("name", "").lower().endswith(".xlsx")]
            if not xlsx_files:
                raise RuntimeError("No .xlsx file listed in Figshare article 30053614.")
            url = xlsx_files[0]["download_url"]
            target = data_dir / xlsx_files[0]["name"]
            target.parent.mkdir(parents=True, exist_ok=True)
            print(f"Downloading {target.name} ...")
            r = requests.get(url, timeout=60, headers={"User-Agent": "Mozilla/5.0"})
            r.raise_for_status()
            target.write_bytes(r.content)
            return target
        except Exception as exc:
            print(f"Automatic Figshare download failed: {exc}", file=sys.stderr)
    print(
        f"Missing UK Pace Me workbook.\n"
        f"Download PEM_stacked_FOR_SHARING.xlsx from:\n"
        f"  {FIGSHARE_DOI}\n"
        f"and re-run with:\n"
        f"  python {Path(__file__).name} --xlsx /path/to/PEM_stacked_FOR_SHARING.xlsx",
        file=sys.stderr,
    )
    sys.exit(2)


def load_workbook(xlsx_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    fields = [f"w{w}_q{q}_{k}" for w in range(1, 8) for q in range(1, 6) for k in ("frequency", "severity")]
    df = pd.read_excel(xlsx_path, usecols=["Group(1=int)", "Sex", *fields])
    data = df[fields].astype(float).to_numpy().reshape(len(df), 7, 5, 2)
    assert np.isin(data[np.isfinite(data)], np.arange(5)).all(), "Unexpected DSQ-PEM rating values."
    arm = (df["Group(1=int)"] == 1).to_numpy(dtype=int)  # 1 = app/intervention, 0 = control
    female = df["Sex"].eq("F").to_numpy(dtype=int)

    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    header, *rows = wb.active.values
    wb.close()
    assert len(rows) == len(data)
    hidx = {name: i for i, name in enumerate(header)}

    extra: dict[str, np.ndarray] = {}
    for j, label in [(6, "fast"), (7, "physical"), (8, "mental"), (9, "duration"), (10, "restriction")]:
        arr = np.full((len(rows), 7), np.nan, dtype=float)
        for i, row in enumerate(rows):
            for w in range(1, 8):
                val = row[hidx[f"w{w}_q{j}"]]
                if val in (None, "missing"):
                    continue
                arr[i, w - 1] = DURATION_MAP[val] if j == 9 else float(bool(val))
        extra[label] = arr
    return arm, female, data, extra


def wilson(k: int, n: int) -> tuple[float, float, float]:
    res = binomtest(k, n).proportion_ci(method="wilson")
    return k / n, float(res.low), float(res.high)


def run_pem_transitions(data: np.ndarray, extra: dict[str, np.ndarray]) -> None:
    f, s = data[:, :, :, 0], data[:, :, :, 1]
    obs = np.isfinite(f + s).all(axis=-1)
    pos = ((f >= 2) & (s >= 2)).any(axis=-1) & obs
    empty_s = (s == 0).all(axis=-1) & obs
    clash = empty_s & (f >= 2).any(axis=-1)
    strict = clash & (f > 0).all(axis=-1)
    long_dur = extra["duration"] >= 4
    restrict = extra["restriction"] == 1

    # 1. Baseline to Month 6
    valid = obs[:, 0] & obs[:, -1]
    improved = valid & pos[:, 0] & ~pos[:, -1]
    worsened = valid & ~pos[:, 0] & pos[:, -1]
    n_imp = int(improved.sum())
    n_disc = int((improved & clash[:, -1]).sum())
    n_all5 = int((improved & strict[:, -1]).sum())
    n_long_disc = int((improved & clash[:, -1] & long_dur[:, -1]).sum())
    n_long_other = int((improved & ~clash[:, -1] & long_dur[:, -1]).sum())
    p, lo, hi = wilson(n_disc, n_imp)

    print("[1] Baseline-to-Month-6 DSQ-PEM Transitions (both arms pooled)")
    print(f"    Complete baseline + M6 pairs:   n = {int(valid.sum())}")
    print(f"    Neg -> Pos (worsened):          {int(worsened.sum())}")
    print(f"    Pos -> Neg ('PEM-recovered'):   {n_imp}")
    print(f"    Discordant (all 5 sev=0, >=1 freq>=2): {n_disc}/{n_imp} ({100*p:.1f}%, 95% Wilson CI {100*lo:.1f}-{100*hi:.1f}%)")
    print(f"      - nonzero freq on all 5 items: {n_all5}/{n_disc}")
    print(f"      - duration >= 14 h:            {n_long_disc}/{n_disc} (vs {n_long_other}/{n_imp - n_disc} in other negatives)")
    print(
        f"    Marginal negative screens: entry {int((valid & ~pos[:,0]).sum())} "
        f"(discordant {int((valid & clash[:,0]).sum())}, other {int((valid & ~(pos[:,0]|clash[:,0])).sum())}) "
        f"-> M6 {int((valid & ~pos[:,-1]).sum())} "
        f"(discordant {int((valid & clash[:,-1]).sum())}, other {int((valid & ~(pos[:,-1]|clash[:,-1])).sum())})"
    )

    # Entry prevalence
    n_ent = int(obs[:, 0].sum())
    n_ent_clash = int((obs[:, 0] & clash[:, 0]).sum())
    print(f"    Baseline entry discordant rate: {n_ent_clash}/{n_ent} ({100*n_ent_clash/n_ent:.1f}%)")

    # 2. Consecutive-survey first observed positive-to-negative switches
    print("\n[2] Consecutive-Survey First Pos -> Neg Switches")
    for start, label in [(0, "All consecutive pairs (entry through M6)"), (1, "Follow-up pairs only (M1 through M6)")]:
        sw = np.zeros_like(pos, dtype=bool)
        sw[:, start + 1:] = pos[:, start:-1] & obs[:, start + 1:] & ~pos[:, start + 1:]
        first = sw & (sw.cumsum(axis=1) == 1)
        n_first = int(first.sum())
        n_f_disc = int((first & clash).sum())
        n_f_both = int((first & clash & long_dur & restrict).sum())
        pf, lof, hif = wilson(n_f_disc, n_first)
        print(f"    {label}:")
        print(f"      First switches: {n_first} people | discordant (all 5 sev=0, >=1 freq>=2): {n_f_disc}/{n_first} ({100*pf:.1f}%, 95% Wilson CI {100*lof:.1f}-{100*hif:.1f}%)")
        print(f"      Discordant + duration>=14h + exercise restriction: {n_f_both}/{n_f_disc}")


def run_monthly_swing(arm: np.ndarray, data: np.ndarray) -> None:
    scores = data.sum(axis=(2, 3)) * 2.0  # reconstructed 0-80 scale
    y = scores[:, 1:]  # months 1-6
    res = np.isfinite(y)
    pair = res[:, :-1] & res[:, 1:]
    cnt = pair.sum(axis=1)
    ok = cnt > 0
    diff = np.diff(y, axis=1)

    metrics = {
        "Absolute change": np.abs(diff),
        "Worsening (imp=0)": np.maximum(0.0, diff),
        "Improvement (wors=0)": np.maximum(0.0, -diff),
    }
    avg_mat = np.column_stack([
        np.divide(np.nansum(m, axis=1), cnt, out=np.full(len(arm), np.nan), where=ok)
        for m in metrics.values()
    ])

    v0, v1 = avg_mat[(arm == 0) & ok], avg_mat[(arm == 1) & ok]
    rng = np.random.default_rng(413100)
    B = 24999

    def boot_means(v: np.ndarray) -> np.ndarray:
        n = len(v)
        return np.vstack([v[rng.integers(0, n, (min(B - i, 200), n))].mean(axis=1) for i in range(0, B, 200)])

    b0, b1 = boot_means(v0), boot_means(v1)
    print(f"\n[3] Monthly-Swing Asymmetry (reconstructed 0-80 scale; {int(pair.sum())} consecutive pairs)")
    print(f"    Participants with >=1 pair:     app = {len(v1)}, control = {len(v0)}, all 7 surveys = {int((cnt == 5).sum())}")
    print(f"    {'Metric':<24s} {'App':>8s} {'Ctrl':>8s} {'Diff':>8s} {'Bootstrap 95% CI':>20s}")
    for j, label in enumerate(metrics):
        c0, c1 = float(v0[:, j].mean()), float(v1[:, j].mean())
        lo, hi = np.quantile(b1[:, j] - b0[:, j], [0.025, 0.975])
        print(f"    {label:<24s} {c1:8.2f} {c0:8.2f} {c1 - c0:+8.2f} ({lo:+.2f} to {hi:+.2f})")

    # Reversals across consecutive triples (matches swing100/reversals)
    d1, d2 = diff[:, :-1], diff[:, 1:]
    triple = np.isfinite(d1) & np.isfinite(d2)
    rev = np.where(triple, np.where(d1 * d2 < 0, np.minimum(np.abs(d1), np.abs(d2)), 0.0), np.nan)
    tc = triple.sum(axis=1)
    tok = tc > 0
    r_person = np.divide(np.nansum(rev, axis=1), tc, out=np.full(len(arm), np.nan), where=tok)
    r0, r1 = r_person[(arm == 0) & tok], r_person[(arm == 1) & tok]
    b0r = np.array([r0[rng.integers(0, len(r0), len(r0))].mean() for _ in range(B)])
    b1r = np.array([r1[rng.integers(0, len(r1), len(r1))].mean() for _ in range(B)])
    lor, hir = np.quantile(b1r - b0r, [0.025, 0.975])
    welch_lo, welch_hi = CompareMeans.from_data(r1, r0).tconfint_diff(usevar="unequal")
    print(
        f"    {'Reversal (' + str(int(triple.sum())) + ' triples)':<24s} "
        f"{r1.mean():8.2f} {r0.mean():8.2f} {r1.mean() - r0.mean():+8.2f} ({lor:+.2f} to {hir:+.2f})"
        f"  [n={int(tok.sum())}; Welch {welch_lo:+.2f}..{welch_hi:+.2f}]"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Audit UK Pace Me (Figshare 30053614) DSQ-PEM transitions and monthly swings.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    ap.add_argument("--xlsx", type=Path, default=None, help="Path to PEM_stacked_FOR_SHARING.xlsx.")
    ap.add_argument("--no-download", action="store_true", help="Skip Figshare API download attempt.")
    args = ap.parse_args()

    xlsx_path = resolve_workbook(args.xlsx, args.data_dir, download=not args.no_download)
    arm, _, data, extra = load_workbook(xlsx_path)
    print(f"Loaded workbook: {xlsx_path.name} ({len(data)} rows; app={int(arm.sum())}, control={int((1-arm).sum())})\n")
    run_pem_transitions(data, extra)
    run_monthly_swing(arm, data)


if __name__ == "__main__":
    main()
