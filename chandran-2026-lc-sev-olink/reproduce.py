#!/usr/bin/env python3
"""
Standalone public raw-data audit of Chandran, Chen, Ram, Spikes, Chalise &
Dhillon, Frontiers in Immunology (Jul 20, 2026; Vol. 17, 1805159; PMC13429443;
PMID 42548544; DOI 10.3389/fimmu.2026.1805159).

Public dataset: Zenodo 10.5281/zenodo.21283519
(d.limma.result.PASC.Pos_vs_PASC.Neg.csv; 5,415 Olink Explore HT small
extracellular vesicle proteins across the disclosed n = 13 PASC-positive vs
n = 10 PASC-negative subset). Targeted ELISA validation on 4 acute-COVID
proteins (FN1, CFH, HGF, IL17RA) in the overlapping n = 20 vs 11 cohort and
individual per-person Olink NPX values are not publicly deposited and are not
audited here.

Independently recomputes directly from the public Zenodo CSV:
  1. Exact protein counts, nominal p < 0.05 hit rate (268/5,415 = 4.95% vs
     5.00% = 270.8 chance expectation), BH-FDR verification (0/5,415 at 5%,
     10%, or 50% FDR; smallest adj.P.Val = 0.5074, present in the CSV but
     not reported in the paper), and limma B-statistics (all 5,415/5,415 <= -3.75).
  2. Exact inferred limma moderated degrees of freedom (total df = 23.05 ->
     residual df = 21 for n = 23, confirming an unadjusted two-group model with
     no adjustment for the disclosed 13.5-year median age gap).
  3. Abundance-dependent global positive shift (59.21% positive overall,
     rising to 71.2% in the highest-abundance quartile; Spearman rho = +0.1655
     between AveExpr and t-statistic) and median-centered rebalancing (122 up
     vs 111 down; 4.30% at p < 0.05).
  4. Exact Olink statistics, ranks, and abundance quartiles for the 4 targeted
     ELISA proteins (FN1, CFH, HGF, IL17RA) and other highlighted markers.

Zero hardcoded outputs; zero sample or participant IDs exist in the summary CSV.

Usage:
  OMP_NUM_THREADS=1 python chandran-2026-lc-sev-olink/reproduce.py
  OMP_NUM_THREADS=1 python chandran-2026-lc-sev-olink/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python chandran-2026-lc-sev-olink/reproduce.py --csv /path/to/d.limma.result.PASC.Pos_vs_PASC.Neg.csv
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import hashlib
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.optimize import brentq
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ZENODO_CSV_URLS = (
    "https://zenodo.org/api/records/21283519/files/d.limma.result.PASC.Pos_vs_PASC.Neg.csv/content",
    "https://zenodo.org/records/21283519/files/d.limma.result.PASC.Pos_vs_PASC.Neg.csv?download=1",
)
EXPECTED_CSV_MD5 = "b73d7f47c7e6204299aee8072cbea345"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "chandran-2026-lc-sev-olink"

ELISA_PROTEINS = ("FN1", "CFH", "HGF", "IL17RA")
HIGHLIGHTED_PROTEINS = (
    "AUNIP", "NOL4L", "WAPL", "RGS22", "MEX3D", "VEGFD", "RAB27B", "IL3",
    "IFIT1", "CFP", "FGA", "FGG", "PECAM1", "METTL16", "PPP3CA", "C4B",
    "STX4", "C3", "IL18", "IL13", "IL17F", "PRTN3", "STK24", "CSF2", "S100A12",
)


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def file_md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(256 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_csv(cache_dir: Path, csv_override: Path | None) -> Path:
    if csv_override is not None:
        if not csv_override.exists():
            raise FileNotFoundError(f"Provided CSV does not exist: {csv_override}")
        return csv_override
    dest = cache_dir / "d.limma.result.PASC.Pos_vs_PASC.Neg.csv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 500_000:
        return dest
    tmp = dest.with_suffix(".csv.part")
    last_err: Exception | None = None
    for url in ZENODO_CSV_URLS:
        for attempt in range(3):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                    resp.raise_for_status()
                    with tmp.open("wb") as fh:
                        for chunk in resp.iter_content(chunk_size=256 * 1024):
                            if chunk:
                                fh.write(chunk)
                if tmp.stat().st_size < 500_000:
                    raise RuntimeError(f"Downloaded CSV unexpectedly small ({tmp.stat().st_size} B)")
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                tmp.unlink(missing_ok=True)
                if attempt < 2:
                    time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 21283519 CSV: {last_err}")


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Chandran, Dhillon et al. (2026) Long COVID SEV Olink audit.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached Zenodo download")
    ap.add_argument("--csv", type=Path, default=None, help="Optional local path to d.limma.result.PASC.Pos_vs_PASC.Neg.csv")
    args = ap.parse_args()

    csv_path = fetch_csv(args.cache_dir, args.csv)
    md5 = file_md5(csv_path)
    df = pd.read_csv(csv_path).rename(columns={"Unnamed: 0": "Protein"})

    n = len(df)
    p = df["P.Value"].to_numpy(dtype=float)
    q_file = df["adj.P.Val"].to_numpy(dtype=float)
    q_bh = multipletests(p, method="fdr_bh")[1]
    logfc = df["logFC"].to_numpy(dtype=float)
    fc = df["FC"].to_numpy(dtype=float)
    ave = df["AveExpr"].to_numpy(dtype=float)
    t = df["t"].to_numpy(dtype=float)
    b_stat = df["B"].to_numpy(dtype=float)

    print("=" * 80)
    print("Chandran, Dhillon et al. (2026) Front Immunol — Long COVID SEV Olink Audit")
    print("=" * 80)
    print(f"File: {csv_path.name} (MD5={md5}, expected={EXPECTED_CSV_MD5}, match={md5 == EXPECTED_CSV_MD5})")

    # 1. Exact counts & BH-FDR verification
    sig = df[df["P.Value"] < 0.05]
    n_p05 = len(sig)
    binom_p05 = float(stats.binomtest(n_p05, n, 0.05).pvalue)
    closest_above = df[df["P.Value"] >= 0.05].sort_values("P.Value").iloc[0]
    pi0_05 = min(1.0, float((p > 0.5).mean() / 0.5))
    ks = stats.kstest(p, "uniform")

    print("\n[1] EXACT COUNTS, CHANCE EXPECTATION, & UNREPORTED BH-FDR")
    print(f"  Total proteins in Zenodo CSV: {n} (paper reports 5,416; 1-row difference)")
    print(f"  Nominal P < 0.05: {n_p05}/{n} ({100.0 * n_p05 / n:.2f}% vs 5.00% = {0.05 * n:.1f} chance; binomial p={binom_p05:.4f})")
    print(f"  Nominal P < 0.01: {(p < 0.01).sum()}/{n} (expected {0.01 * n:.1f}) | P < 0.001: {(p < 0.001).sum()}/{n} (expected {0.001 * n:.1f})")
    print(f"  Closest P >= 0.05: {closest_above['Protein']} (P={closest_above['P.Value']:.5f})")
    print(
        f"  Direction among P < 0.05: {(sig['logFC'] > 0).sum()} UP (paper: 210), {(sig['logFC'] < 0).sum()} DOWN (paper: 59) | "
        f"FC>2: {(sig['logFC'] > 1).sum()} (paper: 84), FC<0.5: {(sig['logFC'] < -1).sum()} (paper: 21)"
    )
    print(f"  FC>4 among P<0.05: {(sig['logFC'] > 2).sum()} (paper: 17) | FC<0.58: {(sig['FC'] < 0.58).sum()} (paper: 13; FC<0.35 / logFC<-1.5: {(sig['logFC'] < -1.5).sum()})")
    print(f"  Exact BH recomputation max abs diff vs adj.P.Val column: {np.max(np.abs(q_bh - q_file)):.2e}")
    print(
        f"  BH-FDR hits: q<0.05 = {(q_file < 0.05).sum()}/{n}, q<0.10 = {(q_file < 0.10).sum()}/{n}, "
        f"q<0.50 = {(q_file < 0.50).sum()}/{n} | min adj.P.Val = {q_file.min():.4f}"
    )
    print(f"  Limma B-statistics: max B = {b_stat.max():.4f} (all {int((b_stat < 0).sum())}/{n} negative)")
    print(f"  KS vs Uniform(0,1): D={ks.statistic:.4f} (p={ks.pvalue:.2e}) | Storey pi0 (lambda=0.5): {pi0_05:.4f}")

    # Infer exact limma moderated degrees of freedom
    df_limma = float(brentq(lambda d: 2.0 * stats.t.sf(abs(t[0]), df=d) - p[0], 5.0, 200.0))
    max_p_err = float(np.max(np.abs(2.0 * stats.t.sf(np.abs(t), df=df_limma) - p)))
    print(f"  Inferred exact limma moderated total df: {df_limma:.3f} (residual df=21 for n=13+10=23, prior df={df_limma - 21.0:.3f}, max p err={max_p_err:.2e})")

    # 2. Abundance-dependent global positive shift & median re-centering
    n_up_all = int((logfc > 0).sum())
    sign_p = float(stats.binomtest(n_up_all, n, 0.5).pvalue)
    r_ave_t = stats.spearmanr(ave, t)
    r_ave_lfc = stats.spearmanr(ave, logfc)
    med_t = float(np.median(t))
    p_centered = 2.0 * stats.t.sf(np.abs(t - med_t), df=df_limma)
    q_centered = multipletests(p_centered, method="fdr_bh")[1]
    n_cent_p05 = int((p_centered < 0.05).sum())
    n_cent_up = int(((p_centered < 0.05) & ((t - med_t) > 0)).sum())
    n_cent_dn = int(((p_centered < 0.05) & ((t - med_t) < 0)).sum())

    print("\n[2] ABUNDANCE-DEPENDENT GLOBAL POSITIVE SHIFT & MEDIAN RE-CENTERING")
    print(f"  All {n} proteins: {n_up_all}/{n} ({100.0 * n_up_all / n:.2f}%) have logFC > 0 (sign-test p={sign_p:.2e}), median t={med_t:+.4f}, median logFC={np.median(logfc):+.4f}")
    print(f"  Spearman(AveExpr, t-statistic) = {r_ave_t.statistic:+.4f} (p={r_ave_t.pvalue:.2e})")
    print(f"  Spearman(AveExpr, logFC)       = {r_ave_lfc.statistic:+.4f} (p={r_ave_lfc.pvalue:.2e})")

    df["ave_q"] = pd.qcut(df["AveExpr"], 4, labels=["Q1_low", "Q2", "Q3", "Q4_high"])
    for qn, grp in df.groupby("ave_q", observed=False):
        print(
            f"  Abundance {qn:7s} (n={len(grp):4d}): %UP={100.0 * (grp['logFC'] > 0).mean():.1f}%, "
            f"median logFC={grp['logFC'].median():+.3f}, P<0.05={(grp['P.Value'] < 0.05).sum():3d} ({100.0 * (grp['P.Value'] < 0.05).mean():.1f}%)"
        )
    print(
        f"  After subtracting median t-shift ({med_t:+.4f}): P<0.05 = {n_cent_p05}/{n} ({100.0 * n_cent_p05 / n:.2f}%), "
        f"{n_cent_up} UP vs {n_cent_dn} DOWN, min q={q_centered.min():.4f}"
    )

    # 3. 4 ELISA-tested proteins & highlighted markers in Olink table
    df["rank_p"] = df["P.Value"].rank().astype(int)
    print("\n[3] TARGETED ELISA PROTEINS & HIGHLIGHTED MARKERS IN OLINK TABLE")
    for gname in ELISA_PROTEINS:
        r = df[df["Protein"] == gname].iloc[0]
        print(
            f"  [ELISA] {r['Protein']:8s}: logFC={r['logFC']:+.3f} (FC={r['FC']:.2f}), AveExpr={r['AveExpr']:+.2f} ({r['ave_q']}), "
            f"t={r['t']:+.2f}, P={r['P.Value']:.5f}, adj.P={r['adj.P.Val']:.4f}, rank={r['rank_p']}/{n}"
        )
    print("  Top highlighted Olink markers (sorted by P.Value):")
    sub_h = df[df["Protein"].isin(HIGHLIGHTED_PROTEINS)].sort_values("P.Value")
    for _, r in sub_h.head(10).iterrows():
        print(
            f"    {r['Protein']:8s}: logFC={r['logFC']:+.3f} (FC={r['FC']:.2f}), AveExpr={r['AveExpr']:+.2f} ({r['ave_q']}), "
            f"P={r['P.Value']:.5f}, adj.P={r['adj.P.Val']:.4f}, B={r['B']:.2f}, rank={r['rank_p']}/{n}"
        )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
