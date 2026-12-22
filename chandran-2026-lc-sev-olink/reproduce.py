#!/usr/bin/env python3
"""
Standalone public raw-data audit of Chandran, Chen, Ram, Spikes, Chalise &
Dhillon, Frontiers in Immunology (Jul 20, 2026; Vol. 17, 1805159; PMC13429443;
PMID 42548544; DOI 10.3389/fimmu.2026.1805159).

Public dataset: Zenodo 10.5281/zenodo.21283519
(d.limma.result.PASC.Pos_vs_PASC.Neg.csv; 5,415 Olink Explore HT small
extracellular vesicle proteins across the disclosed n = 13 PASC-positive vs
n = 10 PASC-negative subset). Targeted ELISA measurements on 4 proteins
(FN1, CFH, HGF, IL17RA) in the n = 20 vs 11 groups and individual per-person
Olink NPX values are not publicly deposited and are not audited here.

Independently recomputes directly from the public Zenodo CSV:
  1. Exact protein counts, nominal p < 0.05 hit rate (268/5,415 = 4.95% vs
     270.8 expected with no group difference), BH-FDR verification (0/5,415 at
     5%, 10%, or 50% FDR; smallest adj.P.Val = 0.5074, present in the CSV and
     not reported in the paper), and limma B-statistics (all 5,415/5,415 <= -3.75,
     below 50% posterior odds under the software's preset 1% prior).
  2. Implied limma moderated degrees of freedom across all proteins (~75.7% at
     total df ~23.05 for n = 23 and ~24.3% at total df ~21.05 for n = 21,
     consistent with an unadjusted two-group model).
  3. Overall upward lean (59.2% logFC > 0) across mean-NPX (AveExpr) quartiles
     and arithmetic median centering (122 up vs 111 down; 4.30% at p < 0.05).
     Note: NPX is a relative scale per protein, not comparable across proteins,
     and the summary table cannot tell whether this lean is chance, technical,
     or biological.
  4. Exact Olink statistics, ranks, and mean-NPX quartiles for the 4 targeted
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
    ap = argparse.ArgumentParser(description="Reproduce Chandran et al. (2026) Long COVID SEV Olink audit.")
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
    ave = df["AveExpr"].to_numpy(dtype=float)
    t = df["t"].to_numpy(dtype=float)
    b_stat = df["B"].to_numpy(dtype=float)

    print("=" * 80)
    print("Chandran et al. (2026) Front Immunol — Long COVID SEV Olink Audit")
    print("=" * 80)
    print(f"File: {csv_path.name} (MD5={md5}, expected={EXPECTED_CSV_MD5}, match={md5 == EXPECTED_CSV_MD5})")

    # 1. Exact counts & BH-FDR verification
    sig = df[df["P.Value"] < 0.05]
    n_p05 = len(sig)
    closest_above = df[df["P.Value"] >= 0.05].sort_values("P.Value").iloc[0]
    pi0_05 = min(1.0, float((p > 0.5).mean() / 0.5))

    print("\n[1] EXACT COUNTS, NULL EXPECTATION, & UNREPORTED BH-FDR")
    print(f"  Total proteins in Zenodo CSV: {n} (paper reports 5,416; 1-row difference)")
    print(f"  Nominal P < 0.05: {n_p05}/{n} ({100.0 * n_p05 / n:.2f}% vs 5.00% = {0.05 * n:.1f} expected with no group difference; under correlated proteins random 13-vs-10 splits range widely)")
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
        f"q<0.50 = {(q_file < 0.50).sum()}/{n} | min adj.P.Val = {q_file.min():.4f} (paper does not report this)"
    )
    print(f"  Limma B-statistics: max B = {b_stat.max():.4f} (all {int((b_stat < 0).sum())}/{n} negative; below 50% posterior odds under preset 1% prior)")
    print(f"  Storey pi0 (lambda=0.5): {pi0_05:.4f}")

    # Infer implied limma moderated degrees of freedom across all proteins with |t| > 0.05
    inferred_dfs = []
    for ti, pi_v in zip(t, p):
        if abs(ti) > 0.05:
            try:
                inferred_dfs.append(float(brentq(lambda d: 2.0 * stats.t.sf(abs(ti), df=d) - pi_v, 2.0, 200.0)))
            except ValueError:
                pass
    inferred_dfs_arr = np.array(inferred_dfs)
    n_df23 = int(np.sum((inferred_dfs_arr >= 22.5) & (inferred_dfs_arr <= 23.5)))
    n_df21 = int(np.sum((inferred_dfs_arr >= 20.5) & (inferred_dfs_arr <= 21.5)))
    df_limma = float(np.median(inferred_dfs_arr[(inferred_dfs_arr >= 22.5) & (inferred_dfs_arr <= 23.5)]))
    print(
        f"  Implied limma total df (across {len(inferred_dfs_arr)} proteins with |t|>0.05): "
        f"{n_df23} ({100.0 * n_df23 / len(inferred_dfs_arr):.1f}%) at df~23.05 (n=23, resid df=21) | "
        f"{n_df21} ({100.0 * n_df21 / len(inferred_dfs_arr):.1f}%) at df~21.05 (n=21, two fewer participants)"
    )

    # 2. Overall upward lean across mean-NPX quartiles & arithmetic median centering
    n_up_all = int((logfc > 0).sum())
    r_ave_t = stats.spearmanr(ave, t)
    r_ave_lfc = stats.spearmanr(ave, logfc)
    med_t = float(np.median(t))
    p_centered = 2.0 * stats.t.sf(np.abs(t - med_t), df=df_limma)
    q_centered = multipletests(p_centered, method="fdr_bh")[1]
    n_cent_p05 = int((p_centered < 0.05).sum())
    n_cent_up = int(((p_centered < 0.05) & ((t - med_t) > 0)).sum())
    n_cent_dn = int(((p_centered < 0.05) & ((t - med_t) < 0)).sum())

    print("\n[2] OVERALL UPWARD LEAN ACROSS MEAN-NPX QUARTILES & ARITHMETIC MEDIAN CENTERING")
    print(f"  All {n} proteins: {n_up_all}/{n} ({100.0 * n_up_all / n:.2f}%) have logFC > 0, median t={med_t:+.4f}, median logFC={np.median(logfc):+.4f}")
    print("  Note: NPX is a relative scale per protein (not comparable across proteins); correlated random 13-vs-10 splits often show leans this large; summary table cannot tell chance vs technical vs biology.")
    print(f"  Spearman(AveExpr, t-statistic) = {r_ave_t.statistic:+.4f} | Spearman(AveExpr, logFC) = {r_ave_lfc.statistic:+.4f}")

    df["ave_q"] = pd.qcut(df["AveExpr"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    for qn, grp in df.groupby("ave_q", observed=False):
        print(
            f"  Mean-NPX {qn:2s} (n={len(grp):4d}): %UP={100.0 * (grp['logFC'] > 0).mean():.1f}%, "
            f"median logFC={grp['logFC'].median():+.3f}, P<0.05={(grp['P.Value'] < 0.05).sum():3d} ({100.0 * (grp['P.Value'] < 0.05).mean():.1f}%)"
        )
    print(
        f"  Arithmetic median-t centering ({med_t:+.4f}, not evidence of technical cause): P<0.05 = {n_cent_p05}/{n} ({100.0 * n_cent_p05 / n:.2f}%), "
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
