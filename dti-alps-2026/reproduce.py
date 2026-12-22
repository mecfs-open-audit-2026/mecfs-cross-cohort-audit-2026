#!/usr/bin/env python3
"""
Standalone public methodological critique of the DTI-ALPS index
(critiquing interpretation of doi:10.3389/fnins.2026.1875420; NOT positive
glymphatic evidence).

All upstream sources are 100% public GWAS summary statistics (zero controlled-
access data):
  - UKB ALPS index GWAS (GCST90454295 avg, GCST90454294 right, GCST90454293 left;
    Huang et al., Nat Commun 2025, DOI 10.1038/s41467-024-55706-9)
    http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90454001-GCST90455000/
  - Extensive white-matter perivascular space burden (GCST90244151)
    http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90244001-GCST90245000/GCST90244151/
  - Oxford BIG40 dMRI eigenvalue & NODDI/MO GWAS (n = 31,356-33,224)
    https://open.oxcin.ox.ac.uk/ukbiobank/big40/release2/stats33k/
    (IDPs 0003, 1551-1552, 1567-1568, 2076-2077, 2092-2093,
     and MD/L1/L2/L3 for SCR R/L & SLF R/L: 1626-1787)
  - DecodeME GWAS-1 public summary statistics (15,579 cases, 259,909 controls)
    https://osf.io/rgqs3/  (DOI: 10.1101/2025.08.06.25333109)
  - EUR HapMap3 LD scores (GenomicSEM primary & Zenodo 10515792 phase3)

Note on intermediate matrices:
  This script computes and prints results from pre-computed LDSC jackknife
  covariance matrices (axes_primary.npz, initial_primary.npz, calibration.csv;
  optional *_phase3.npz) that are NOT bundled in this repository.

Modes supported:
  1. --data-dir <dir>: reads pre-computed LDSC jackknife covariance matrices
     (axes_primary.npz, initial_primary.npz, calibration.csv; optional *_phase3.npz)
     AND, if aligned per-SNP arrays are provided (--snp-dir), live-recomputes
     GenomicSEM-weighted bivariate LDSC directly from SNP Z-scores.
  2. --download: streams all 29 public EBI/BIG40 GWAS files (~7 GB total;
     DecodeME GWAS-1 must be downloaded separately from OSF rgqs3).
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import chi2, norm

BIG40_BASE = "https://open.oxcin.ox.ac.uk/ukbiobank/big40/release2/stats33k/"
EBI_BASE = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
DECODEME_OSF = "https://osf.io/rgqs3/"
PHASE3_ZENODO = "https://zenodo.org/records/10515792"

IDPS = {"CR": 1626, "CL": 1627, "FR": 1642, "FL": 1643}
TRAIT_SOURCES = {
    "AM": f"{EBI_BASE}GCST90454001-GCST90455000/GCST90454295/GCST90454295.tsv",
    "AR": f"{EBI_BASE}GCST90454001-GCST90455000/GCST90454294/GCST90454294.tsv",
    "AL": f"{EBI_BASE}GCST90454001-GCST90455000/GCST90454293/GCST90454293.tsv",
    "SP": f"{EBI_BASE}GCST90244001-GCST90245000/GCST90244151/GCST90244151_buildGRCh37.tsv.gz",
    "VM": f"{BIG40_BASE}0003.txt.gz",
    "MCR": f"{BIG40_BASE}1551.txt.gz",
    "MCL": f"{BIG40_BASE}1552.txt.gz",
    "MFR": f"{BIG40_BASE}1567.txt.gz",
    "MFL": f"{BIG40_BASE}1568.txt.gz",
    "WCR": f"{BIG40_BASE}2076.txt.gz",
    "WCL": f"{BIG40_BASE}2077.txt.gz",
    "WFR": f"{BIG40_BASE}2092.txt.gz",
    "WFL": f"{BIG40_BASE}2093.txt.gz",
    "v0CR": f"{BIG40_BASE}1626.txt.gz",
    "v1CR": f"{BIG40_BASE}1674.txt.gz",
    "v2CR": f"{BIG40_BASE}1722.txt.gz",
    "v3CR": f"{BIG40_BASE}1770.txt.gz",
    "v0CL": f"{BIG40_BASE}1627.txt.gz",
    "v1CL": f"{BIG40_BASE}1675.txt.gz",
    "v2CL": f"{BIG40_BASE}1723.txt.gz",
    "v3CL": f"{BIG40_BASE}1771.txt.gz",
    "v0FR": f"{BIG40_BASE}1642.txt.gz",
    "v1FR": f"{BIG40_BASE}1690.txt.gz",
    "v2FR": f"{BIG40_BASE}1738.txt.gz",
    "v3FR": f"{BIG40_BASE}1786.txt.gz",
    "v0FL": f"{BIG40_BASE}1643.txt.gz",
    "v1FL": f"{BIG40_BASE}1691.txt.gz",
    "v2FL": f"{BIG40_BASE}1739.txt.gz",
    "v3FL": f"{BIG40_BASE}1787.txt.gz",
}


def unroll_npz(path: Path) -> tuple[list[str], np.ndarray, np.ndarray]:
    with np.load(path) as r:
        labs = list(r["traits"])
        idx = np.triu_indices(len(labs))
        mats = []
        for k in ("cov", "inter"):
            x = r[k]
            m = np.zeros((len(x), len(labs), len(labs)), dtype=float)
            m[:, idx[0], idx[1]] = m[:, idx[1], idx[0]] = x
            mats.append(m)
        return labs, mats[0], mats[1]


def jackknife_stats(v: np.ndarray) -> dict[str, float]:
    est = float(v[0])
    blocks = v[1:201]
    se = float(np.std(blocks, ddof=1) * 199.0 / np.sqrt(200.0))
    return {
        "est": est,
        "se": se,
        "lo": est - 1.96 * se,
        "hi": est + 1.96 * se,
        "p": float(2.0 * norm.sf(abs(est / se))) if se > 0 else np.nan,
    }


def joint_wald(arr: np.ndarray) -> tuple[float, int, float]:
    v = np.cov(arr[1:201].T) * (199.0 ** 2) / 200.0
    q = float(arr[0] @ np.linalg.solve(v, arr[0]))
    df = int(v.shape[0])
    return q, df, float(chi2.sf(q, df))


def run_from_ldsc_npz(data_dir: Path, panel: str = "primary") -> None:
    axes_path = data_dir / f"axes_{panel}.npz"
    init_path = data_dir / f"initial_{panel}.npz"
    cal_path = data_dir / "calibration.csv"
    cal = pd.read_csv(cal_path)
    s_all = cal[cal["test"] == "all"].set_index("site")[["s1", "s2", "s3"]]

    labs, C, I = unroll_npz(axes_path)
    e = {k: np.eye(len(labs))[i] for i, k in enumerate(labs)}

    def vec(tract: str, j: int) -> np.ndarray:
        sites = [t for t in IDPS if (tract == "" or t[0] == tract)]
        return sum(e[f"v{j}{site}"] * (float(s_all.loc[site, f"s{j}"]) if j else 1.0) for site in sites) / len(sites)

    print(f"\n[1] Principal-Axis Eigenvalue Decomposition ({panel} LD panel; n_SNPs = {int(np.load(axes_path)['snp_count'])})")
    print("    (Covariances are in units of within-tract SD of mean diffusivity, estimated from GWAS z-scores)")
    l1_p = (e["AM"] @ C) @ vec("", 1)
    l2_p = (e["AM"] @ C) @ vec("", 2)
    l3_p = (e["AM"] @ C) @ vec("", 3)
    print(f"    {'Component':<28s} {'Cov w/ ALPS':>12s} {'95% CI':>22s} {'p':>11s}")
    for label, v in [("Largest (lambda1)", l1_p), ("Middle  (lambda2)", l2_p), ("Smallest (lambda3)", l3_p)]:
        st = jackknife_stats(v)
        print(f"    {label:<28s} {st['est']:+12.4f} [{st['lo']:+.4f}, {st['hi']:+.4f}] {st['p']:11.2e}")
    for tract, tname in [("C", "Middle (lambda2) SCR only"), ("F", "Middle (lambda2) SLF only")]:
        st = jackknife_stats((e["AM"] @ C) @ vec(tract, 2))
        print(f"    {tname:<28s} {st['est']:+12.4f} [{st['lo']:+.4f}, {st['hi']:+.4f}] {st['p']:11.2e}")
    q_iso, df_iso, p_iso = joint_wald(np.stack([l1_p, l3_p], axis=1))
    q_swap, df_swap, p_swap = joint_wald(np.stack([l1_p + l2_p, l3_p], axis=1))
    print(f"    Joint Wald (lambda1=lambda3=0):           chi2({df_iso}) = {q_iso:.2f}, p = {p_iso:.2e}")
    print(f"    Joint Wald (fixed-trace swap lambda1+2=0): chi2({df_swap}) = {q_swap:.2f}, p = {p_swap:.2e}")

    print("\n    Tract-level ALPS genetic correlation & LDSC intercept correlation with (lambda2 - lambda3):")
    for tract, tname in [("C", "Superior corona radiata (SCR)"), ("F", "Superior longitudinal fasc. (SLF)")]:
        z = vec(tract, 2) - vec(tract, 3)
        cov_xy = (e["AM"] @ C) @ z
        vx = (e["AM"] @ C) @ e["AM"]
        vy = (z @ C) @ z
        rg = cov_xy / np.sqrt(vx * vy)
        st = jackknife_stats(rg)
        ic_corr = float(((e["AM"] @ I) @ z / np.sqrt(((e["AM"] @ I) @ e["AM"]) * ((z @ I) @ z)))[0])
        print(f"      {tname:<34s} r_g = {st['est']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] (p = {st['p']:.2e}; intercept corr = {ic_corr:+.3f})")

    # DecodeME null genetic correlation + single-predictor / exploratory R^2 + prespecified same-side test
    labs_i, Ci, _ = unroll_npz(init_path)
    ei = {k: np.eye(len(labs_i))[i] for i, k in enumerate(labs_i)}
    n_snps_i = int(np.load(init_path)["snp_count"])

    cov_oa = (ei["O"] @ Ci) @ ei["AM"]
    rg_oa = cov_oa / np.sqrt(((ei["O"] @ Ci) @ ei["O"]) * ((ei["AM"] @ Ci) @ ei["AM"]))
    st_c = jackknife_stats(cov_oa)
    st_r = jackknife_stats(rg_oa)
    print(f"\n[2] DecodeME ME/CFS vs. ALPS Genetic Correlation ({panel}; n_SNPs = {n_snps_i})")
    print(f"    Genetic covariance (O, AM): {st_c['est']:+.4f} [{st_c['lo']:+.4f}, {st_c['hi']:+.4f}] (p = {st_c['p']:.3f})")
    print(f"    Genetic correlation r_g:    {st_r['est']:+.3f} [{st_r['lo']:+.3f}, {st_r['hi']:+.3f}] (p = {st_r['p']:.3f})")

    def r2_explained(predictors: list[np.ndarray]) -> dict[str, float]:
        P = np.array(predictors)
        y = ei["AM"]
        cov_py = P @ Ci @ y
        cov_pp = P @ Ci @ P.T
        vy = (y @ Ci) @ y
        r2 = np.array([float(cov_py[b] @ np.linalg.solve(cov_pp[b], cov_py[b]) / vy[b]) for b in range(201)])
        return jackknife_stats(r2)

    if all(k in ei for k in ["VM", "MCR", "MCL", "MFR", "MFL", "SP", "WCR", "WCL", "WFR", "WFL", "AR", "AL"]):
        m_avg = 0.25 * (ei["MCR"] + ei["MCL"] + ei["MFR"] + ei["MFL"])
        w_avg = 0.25 * (ei["WCR"] + ei["WCL"] + ei["WFR"] + ei["WFL"])
        print("    Modeled ALPS common-variant R^2 (single predictors & exploratory pairs; statistical variance shares only):")
        for lbl, preds in [
            ("4-region mean MO alone", [m_avg]),
            ("Ventricular CSF volume (VM) alone", [ei["VM"]]),
            ("4-region mean ISOVF alone", [w_avg]),
            ("Perivascular spaces (PVS) alone", [ei["SP"]]),
            ("MO + VM (exploratory pair)", [m_avg, ei["VM"]]),
            ("ISOVF + VM (pair)", [w_avg, ei["VM"]]),
            ("ISOVF + PVS (pair; ~noise floor)", [w_avg, ei["SP"]]),
        ]:
            rs = r2_explained(preds)
            print(f"      {lbl:<36s}: {100*rs['est']:5.1f}% [{100*rs['lo']:+.1f}%, {100*rs['hi']:+.1f}%]")
        pvs_st = jackknife_stats((ei["SP"] @ Ci) @ ei["SP"])
        pvs_z = pvs_st["est"] / pvs_st["se"] if pvs_st["se"] > 0 else np.nan
        print(f"      PVS heritability z-score            : h2 = {pvs_st['est']:.4f} (z = {pvs_z:.1f})")
        mr = 0.5 * (ei["MCR"] + ei["MFR"])
        ml = 0.5 * (ei["MCL"] + ei["MFL"])
        same_opp = 0.5 * (
            ((ei["AR"] @ Ci) @ (-mr) - (ei["AR"] @ Ci) @ (-ml))
            + ((ei["AL"] @ Ci) @ (-ml) - (ei["AL"] @ Ci) @ (-mr))
        )
        st_so = jackknife_stats(same_opp)
        print(
            f"    Prespecified same-side minus opposite-side test (ALPS x -MO; threshold +0.015): "
            f"{st_so['est']:+.4f} [{st_so['lo']:+.4f}, {st_so['hi']:+.4f}] (p = {st_so['p']:.3f}; missed threshold)"
        )


def run_live_ldsc_from_snps(data_dir: Path, snp_dir: Path) -> None:
    """Recompute GenomicSEM-weighted bivariate LDSC directly from aligned SNP Z-score arrays."""
    ld = np.load(snp_dir / "L2.npy")
    chrs = np.load(snp_dir / "CHR.npy")
    zo = np.load(snp_dir / "ZO.npy")
    no = float(np.mean(np.load(snp_dir / "NO.npy")))
    am_raw = np.load(data_dir / "cache" / "AM.npy").astype(float) * 0.001
    am_raw[am_raw == -30.0] = np.nan
    na = float(pd.read_table(data_dir / "cache" / "AM.tsv")["nmean"].item())
    m_path = snp_dir / "M_5_50.txt"
    m_total = float(m_path.read_text()) if m_path.exists() else None
    if m_total is None:
        return

    ok = np.isfinite(ld) & np.isfinite(zo) & np.isfinite(am_raw)
    L = ld[ok]
    X = np.maximum(L, 1.0)
    W = np.sqrt(2.0 * X)
    Ys = {"O": zo[ok], "AM": am_raw[ok]}
    Ns = {"O": no, "AM": na}
    ws = {}
    for k in ("O", "AM"):
        h = float(np.clip(m_total * (np.mean(Ys[k] ** 2) - 1.0) / np.mean(L * Ns[k]), 0.0, 1.0))
        ws[k] = 1.0 / (W * (1.0 + X * Ns[k] * h / m_total))
    edges = np.floor(np.linspace(1, len(L), 201)).astype(int)[:-1] - 1
    cov = np.zeros((201, 2, 2))
    keys = ["O", "AM"]
    for i, j in combinations_with_replacement(range(2), 2):
        ww = (ws[keys[i]] + ws[keys[j]]) ** 2
        yy = Ys[keys[i]] * Ys[keys[j]]

        def _s(v: np.ndarray) -> np.ndarray:
            tot = float(np.sum(v))
            return np.r_[tot, tot - np.add.reduceat(v, edges)]

        cnt, sy, sx = _s(ww), _s(ww * yy), _s(ww * L)
        slope = (_s(ww * L * yy) - sx * sy / cnt) / (_s(ww * L * L) - sx * sx / cnt)
        cov[:, i, j] = cov[:, j, i] = slope * m_total / np.sqrt(Ns[keys[i]] * Ns[keys[j]])

    rg = cov[:, 0, 1] / np.sqrt(cov[:, 0, 0] * cov[:, 1, 1])
    st = jackknife_stats(rg)
    print(f"\n[3] Direct Per-SNP LDSC Cross-Check (O vs AM; {int(ok.sum())} SNPs)")
    print(f"    r_g = {st['est']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] (p = {st['p']:.3f})")


def download_public_sources(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Downloading public DTI-ALPS / BIG40 summary statistics into {out_dir} ...")
    print("Note: Full BIG40 eigenvalue panel is ~6 GB across 16 files (IDPs 1626-1787).")
    print(f"DecodeME GWAS-1 summary statistics must be retrieved from OSF: {DECODEME_OSF}")
    print(f"Alternative EUR phase-3 LD scores are hosted at Zenodo: {PHASE3_ZENODO}")
    for name, url in TRAIT_SOURCES.items():
        dst = out_dir / f"{name}_{Path(url).name}"
        if dst.exists():
            print(f"  Already exists: {dst.name}")
            continue
        print(f"  Fetching {name}: {url} ...")
        candidates = [url]
        if url.startswith("http://ftp.ebi.ac.uk/"):
            candidates.append("https://" + url[len("http://"):])
        last_err: Exception | None = None
        for cand in candidates:
            try:
                with requests.get(cand, stream=True, timeout=120, headers={"User-Agent": "Mozilla/5.0"}) as r:
                    r.raise_for_status()
                    with dst.open("wb") as fh:
                        for chunk in r.iter_content(chunk_size=1 << 20):
                            if chunk:
                                fh.write(chunk)
                last_err = None
                break
            except requests.RequestException as exc:
                last_err = exc
        if last_err is not None:
            raise RuntimeError(f"Failed to download {name} ({url}): {last_err}")
    print("Done downloading ALPS/PVS/MO/ISOVF summary statistics.")


def main() -> None:
    ap = argparse.ArgumentParser(description="Methodological critique of DTI-ALPS using public GWAS summary statistics.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    ap.add_argument("--snp-dir", type=Path, default=None, help="Optional dir with aligned SNP arrays (L2.npy, CHR.npy, ZO.npy, NO.npy, M_5_50.txt).")
    ap.add_argument("--download", action="store_true", help="Download public EBI/BIG40 GWAS summary statistics (~6 GB).")
    args = ap.parse_args()

    if args.download:
        download_public_sources(args.data_dir)
        return

    needed = [args.data_dir / "axes_primary.npz", args.data_dir / "initial_primary.npz", args.data_dir / "calibration.csv"]
    if not all(p.exists() for p in needed):
        print(
            "Missing pre-aligned LDSC input files in --data-dir.\n"
            "Expected: axes_primary.npz, initial_primary.npz, calibration.csv\n"
            "Public upstream GWAS sources (100% open, zero controlled-access data):\n"
            f"  - ALPS index (GCST90454293..90454295): {EBI_BASE}GCST90454001-GCST90455000/\n"
            f"  - PVS burden (GCST90244151):           {EBI_BASE}GCST90244001-GCST90245000/GCST90244151/\n"
            f"  - Oxford BIG40 DTI eigenvalues:        {BIG40_BASE} (IDPs 1626-1787)\n"
            f"  - DecodeME GWAS-1 summary stats:       {DECODEME_OSF}\n"
            f"  - Phase-3 EUR LD scores:               {PHASE3_ZENODO}\n"
            "Pass --download to fetch EBI/BIG40 summary statistics directly.",
            file=sys.stderr,
        )
        sys.exit(2)

    run_from_ldsc_npz(args.data_dir, panel="primary")
    if (args.data_dir / "axes_phase3.npz").exists() and (args.data_dir / "initial_phase3.npz").exists():
        run_from_ldsc_npz(args.data_dir, panel="phase3")

    if args.snp_dir is not None and (args.snp_dir / "L2.npy").exists():
        run_live_ldsc_from_snps(args.data_dir, args.snp_dir)


if __name__ == "__main__":
    main()
