#!/usr/bin/env python3
"""
Standalone live-download audit of Choudhury et al., eBioMedicine
(Aug 27, 2026, PMC13544345, DOI 10.1016/j.ebiom.2026.106455):
"Early HHV-6 IgG and IgA responses during acute SARS-CoV-2 infection in
relation to long COVID: a multicohort observational study".

Downloads the open Zenodo 20821345 Figure 4 IgG and IgA matrices directly
(N = 207 NIH RECOVER samples: 124 LC+ vs 83 LC-; 87 herpesvirus peptide
columns + 3 scrambled negative-control peptide columns) and independently
recomputes from scratch:
  1. Case-control comparisons on the 3 scrambled negative-control peptides
     (IRR 1 6, IRR 4 5, IRR 5 11), minimum scrambled signal, and median
     scrambled signal for both IgG and IgA.
  2. Residual nonspecific IgA polyreactivity correlations after the authors'
     minimum-scrambled (min_IRR) subtraction across HHV-6, HHV-4 (EBV),
     HHV-8 (KSHV), and all-HHV median signal.
  3. Exact replication of the IgG dispersion filter (floor = 3,000 MFI,
     n_pos >= 4, Neff >= 20, top_share <= 0.15 -> 63 of 87 peptides) and
     20,000-permutation virus-level upper-tail scores comparing min_IRR vs
     robust median_IRR subtraction and one-sided vs two-sided BH-FDR (plus
     standard subject-level mean log1p MFI Mann-Whitney tests).
  4. Full-panel (all 87 and all 63 filtered peptides) vs top-5 displayed-only
     BH-FDR across individual peptides (Mann-Whitney, log1p Welch t, and
     upper-tail >90th pct & >3,000 MFI exact Fisher tests).

Zero hardcoded results; zero participant identifiers printed; small cell counts
between 1 and 4 are masked as "<5".

Usage:
  OMP_NUM_THREADS=1 python choudhury-2026-recover-hhv6-iga/reproduce.py
  OMP_NUM_THREADS=1 python choudhury-2026-recover-hhv6-iga/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

IGG_URLS = (
    "https://zenodo.org/records/20821345/files/Figure%204%20-%20IgG%20data.csv?download=1",
    "https://zenodo.org/api/records/20821345/files/Figure%204%20-%20IgG%20data.csv/content",
)
IGA_URLS = (
    "https://zenodo.org/records/20821345/files/Figure%204%20-%20IgA%20data.csv?download=1",
    "https://zenodo.org/api/records/20821345/files/Figure%204%20-%20IgA%20data.csv/content",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def mask_count(n: int) -> str:
    return "<5" if 0 < n < 5 else str(n)


def fetch_zenodo_csv(urls: tuple[str, ...], dest: Path, override: Path | None) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided CSV does not exist: {override}")
        return override
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 50_000:
        return dest
    tmp = dest.with_suffix(".csv.part")
    last_err: Exception | None = None
    for attempt in range(4):
        url = urls[attempt % len(urls)]
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < 3:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 20821345 CSV: {last_err}")


def load_fig4(csv_path: Path) -> tuple[np.ndarray, list[str], list[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    df = pd.read_csv(csv_path)
    labels = df.iloc[:, 0].astype(str)
    y = labels.str.startswith("LC+").astype(int).to_numpy()
    if int(y.sum()) != 124 or int((y == 0).sum()) != 83:
        raise RuntimeError(f"Unexpected RECOVER counts: LC+={int(y.sum())}, LC-={int((y==0).sum())}")
    irr_cols = [c for c in df.columns[1:] if c.startswith("IRR")]
    hhv_cols = [c for c in df.columns[1:] if c.startswith("HHV")]
    X_raw = df[hhv_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    IRR = df[irr_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    X_min = np.clip(X_raw - np.nanmin(IRR, axis=1, keepdims=True), 0.0, None)
    X_med = np.clip(X_raw - np.nanmedian(IRR, axis=1, keepdims=True), 0.0, None)
    return y, irr_cols, hhv_cols, X_raw, X_min, X_med, IRR


def dispersion_filter_igg(X_bg_min: np.ndarray, hhv_cols: list[str], floor: float = 3000.0) -> np.ndarray:
    keep = []
    for j in range(len(hhv_cols)):
        w = np.clip(X_bg_min[:, j] - floor, 0.0, None)
        n_pos = int(np.sum(w > 0))
        sw = float(np.sum(w))
        neff = float((sw ** 2) / np.sum(w ** 2)) if sw > 0 else 0.0
        top_share = float(np.max(w) / sw) if sw > 0 else 1.0
        keep.append((n_pos >= 4) and (neff >= 20.0) and (top_share <= 0.15))
    return np.array(keep, dtype=bool)


def integrated_upper_tail_dq(v_lc: np.ndarray, v_ctrl: np.ndarray, q_lo: float = 0.80, q_hi: float = 0.97) -> float:
    qs = np.linspace(q_lo, q_hi, 35)
    return float(np.mean(np.quantile(v_lc, qs) - np.quantile(v_ctrl, qs)))


def main() -> None:
    ap = argparse.ArgumentParser(description="Live audit of Choudhury et al., eBioMedicine (2026) Zenodo 20821345.")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_choudhury_2026",
        help="Directory to cache downloaded Zenodo 20821345 CSV files.",
    )
    ap.add_argument("--igg-csv", type=Path, default=None, help="Optional local path to Figure 4 - IgG data.csv.")
    ap.add_argument("--iga-csv", type=Path, default=None, help="Optional local path to Figure 4 - IgA data.csv.")
    args = ap.parse_args()

    p_igg = fetch_zenodo_csv(IGG_URLS, args.cache_dir / "Figure_4_IgG_data.csv", args.igg_csv)
    p_iga = fetch_zenodo_csv(IGA_URLS, args.cache_dir / "Figure_4_IgA_data.csv", args.iga_csv)
    print(f"Using Zenodo 20821345 files: {p_igg.name} ({p_igg.stat().st_size / 1e3:.1f} KB), {p_iga.name} ({p_iga.stat().st_size / 1e3:.1f} KB)")

    y_g, irr_cols, hhv_cols, Xg_raw, Xg_min, Xg_med, IRR_g = load_fig4(p_igg)
    y_a, irr_cols_a, hhv_cols_a, Xa_raw, Xa_min, Xa_med, IRR_a = load_fig4(p_iga)
    if hhv_cols != hhv_cols_a or not np.array_equal(y_g, y_a):
        raise RuntimeError("IgG and IgA matrices are misaligned.")

    print("=" * 94)
    print("1. SCRAMBLED NEGATIVE-CONTROL PEPTIDES & RESIDUAL IgA POLYREACTIVITY (N = 207: 124 LC+ vs 83 LC-)")
    print("=" * 94)
    for iso, IRR in [("IgG", IRR_g), ("IgA", IRR_a)]:
        print(f"Scrambled negative controls ({iso}):")
        for idx, name in enumerate(irr_cols):
            vec = IRR[:, idx]
            _, pm = stats.mannwhitneyu(vec[y_g == 1], vec[y_g == 0], alternative="two-sided")
            print(f"  {name:14s}: LC+ med={np.median(vec[y_g==1]):7.1f} vs LC- med={np.median(vec[y_g==0]):7.1f} MFI | MWU p={pm:.4f}")
        for lbl, vec in [("min_IRR", np.nanmin(IRR, axis=1)), ("median_IRR", np.nanmedian(IRR, axis=1))]:
            _, pm = stats.mannwhitneyu(vec[y_g == 1], vec[y_g == 0], alternative="two-sided")
            print(f"  {lbl:14s}: LC+ med={np.median(vec[y_g==1]):7.1f} vs LC- med={np.median(vec[y_g==0]):7.1f} MFI | MWU p={pm:.4f}")

    bg_med_a = np.nanmedian(IRR_a, axis=1)
    hhv6_a = Xa_min[:, [j for j, c in enumerate(hhv_cols) if c.startswith("HHV 6")]].mean(axis=1)
    hhv4_a = Xa_min[:, [j for j, c in enumerate(hhv_cols) if c.startswith("HHV 4")]].mean(axis=1)
    hhv8_a = Xa_min[:, [j for j, c in enumerate(hhv_cols) if c.startswith("HHV 8")]].mean(axis=1)
    all_med_a = np.median(Xa_min, axis=1)
    print("\nResidual IgA polyreactivity after authors' min_IRR subtraction (Spearman across N = 207):")
    for lbl, v1, v2 in [
        ("median_IRR vs HHV-6 (minSub)", bg_med_a, hhv6_a),
        ("median_IRR vs HHV-4 (minSub)", bg_med_a, hhv4_a),
        ("median_IRR vs HHV-8/KSHV (minSub)", bg_med_a, hhv8_a),
        ("median_IRR vs All-HHV median (minSub)", bg_med_a, all_med_a),
        ("HHV-6 (minSub) vs HHV-8/KSHV (minSub)", hhv6_a, hhv8_a),
        ("HHV-6 (minSub) vs HHV-4/EBV (minSub)", hhv6_a, hhv4_a),
    ]:
        r, pv = stats.spearmanr(v1, v2)
        print(f"  {lbl:40s}: rho = {r:+.4f}, p = {pv:.2e}")

    keep_disp = dispersion_filter_igg(Xg_min, hhv_cols, floor=3000.0)
    viruses = sorted(set("_".join(c.split()[:2]) for c in hhv_cols))
    print("\n" + "=" * 94)
    print(f"2. VIRUS-LEVEL UPPER-TAIL ENRICHMENT (Dispersion filter: {int(keep_disp.sum())}/{len(hhv_cols)} peptides; 20,000 perms)")
    print("=" * 94)
    rng = np.random.default_rng(2026)
    n_perm = 20000
    chunk = 2000
    for iso, X_min, X_med in [("IgG", Xg_min, Xg_med), ("IgA", Xa_min, Xa_med)]:
        for bg_lbl, Xuse in [("MinIRR_Authors", X_min), ("MedIRR_Robust", X_med)]:
            p1_list, p2_list, recs = [], [], []
            for vir in viruses:
                idxs = [j for j, c in enumerate(hhv_cols) if "_".join(c.split()[:2]) == vir and keep_disp[j]]
                sub = Xuse[:, idxs]
                q90s = np.quantile(sub, 0.90, axis=0, keepdims=True)
                hits = (sub > q90s) & (sub > 3000.0)
                scores = hits.mean(axis=1)
                diff_obs = float(scores[y_g == 1].mean() - scores[y_g == 0].mean())
                total_sum = float(scores.sum())
                ge_1s, ge_2s = 0, 0
                for _ in range(n_perm // chunk):
                    p_idx = np.argsort(rng.random((chunk, len(y_g))), axis=1)[:, :124]
                    s_lc = scores[p_idx].sum(axis=1)
                    d_p = s_lc / 124.0 - (total_sum - s_lc) / 83.0
                    ge_1s += int(np.sum(d_p >= diff_obs - 1e-12))
                    ge_2s += int(np.sum(np.abs(d_p) >= abs(diff_obs) - 1e-12))
                p_1s = (ge_1s + 1.0) / (n_perm + 1.0)
                p_2s = (ge_2s + 1.0) / (n_perm + 1.0)
                any_lc = int((scores[y_g == 1] > 0).sum())
                any_co = int((scores[y_g == 0] > 0).sum())
                _, p_any = stats.fisher_exact([[any_lc, 124 - any_lc], [any_co, 83 - any_co]], alternative="two-sided")
                mean_log = np.log1p(sub).mean(axis=1)
                _, p_mean_mwu = stats.mannwhitneyu(mean_log[y_g == 1], mean_log[y_g == 0], alternative="two-sided")
                p1_list.append(p_1s)
                p2_list.append(p_2s)
                recs.append((vir, len(idxs), diff_obs * 100.0, any_lc, any_co, p_1s, p_2s, p_any, p_mean_mwu))
            q1 = multipletests(p1_list, method="fdr_bh")[1]
            q2 = multipletests(p2_list, method="fdr_bh")[1]
            print(f"\n  [{iso} | {bg_lbl} | 63 dispersion-filtered peptides]:")
            for (vir, np_, dp, alc, aco, p1, p2, pany, pmw), qq1, qq2 in zip(recs, q1, q2):
                print(
                    f"    {vir:5s} ({np_:2d} pep) | diff={dp:+5.2f} pp | any={mask_count(alc):>3s}/124 vs {mask_count(aco):>3s}/83 | "
                    f"1s p={p1:.4f} (FDR={qq1:.4f}) | 2s p={p2:.4f} (FDR={qq2:.4f}) | mean-log MWU p={pmw:.4f}"
                )

    print("\n" + "=" * 94)
    print("3. PEPTIDE-LEVEL FULL-PANEL (87 & 63) vs TOP-5 DISPLAYED-ONLY BH-FDR (counts 1-4 masked)")
    print("=" * 94)
    pep_rows = []
    for iso, X_min in [("IgG", Xg_min), ("IgA", Xa_min)]:
        for j, col in enumerate(hhv_cols):
            v = X_min[:, j]
            v_lc, v_co = v[y_g == 1], v[y_g == 0]
            _, p_mwu = stats.mannwhitneyu(v_lc, v_co, alternative="two-sided")
            _, p_logt = stats.ttest_ind(np.log1p(v_lc), np.log1p(v_co), equal_var=False)
            q90 = np.quantile(v, 0.90)
            hi = (v > q90) & (v > 3000.0)
            a_hi, b_hi = int(hi[y_g == 1].sum()), int(hi[y_g == 0].sum())
            _, p_f2 = stats.fisher_exact([[a_hi, 124 - a_hi], [b_hi, 83 - b_hi]], alternative="two-sided")
            _, p_f1 = stats.fisher_exact([[a_hi, 124 - a_hi], [b_hi, 83 - b_hi]], alternative="greater")
            pep_rows.append(
                {
                    "isotype": iso,
                    "peptide": col.strip(),
                    "virus": "_".join(col.split()[:2]),
                    "disp": int(keep_disp[j]),
                    "a_hi": a_hi,
                    "b_hi": b_hi,
                    "idq": integrated_upper_tail_dq(v_lc, v_co, 0.80, 0.97),
                    "p_mwu": float(p_mwu),
                    "p_logt": float(p_logt),
                    "p_f2": float(p_f2),
                    "p_f1": float(p_f1),
                }
            )
    pep_df = pd.DataFrame(pep_rows)
    for iso in ["IgG", "IgA"]:
        m_all = pep_df["isotype"] == iso
        m_disp = m_all & (pep_df["disp"] == 1)
        for cp, cq87, cq63 in [
            ("p_mwu", "q87_mwu", "q63_mwu"),
            ("p_logt", "q87_logt", "q63_logt"),
            ("p_f2", "q87_f2", "q63_f2"),
            ("p_f1", "q87_f1", "q63_f1"),
        ]:
            pep_df.loc[m_all, cq87] = multipletests(pep_df.loc[m_all, cp], method="fdr_bh")[1]
            pep_df.loc[m_disp, cq63] = multipletests(pep_df.loc[m_disp, cp], method="fdr_bh")[1]

        s_all = pep_df[m_all]
        s_disp = pep_df[m_disp]
        print(
            f"  {iso} (all 87 peptides): MWU 2s FDR<0.05 = {int((s_all['q87_mwu']<0.05).sum())}, "
            f"log1p Welch 2s = {int((s_all['q87_logt']<0.05).sum())}, "
            f"Fisher >90th&3k 2s = {int((s_all['q87_f2']<0.05).sum())}, "
            f"Fisher 1s = {int((s_all['q87_f1']<0.05).sum())}"
        )
        print(
            f"  {iso} (63 filtered):     MWU 2s FDR<0.05 = {int((s_disp['q63_mwu']<0.05).sum())}, "
            f"log1p Welch 2s = {int((s_disp['q63_logt']<0.05).sum())}, "
            f"Fisher >90th&3k 2s = {int((s_disp['q63_f2']<0.05).sum())}, "
            f"Fisher 1s = {int((s_disp['q63_f1']<0.05).sum())}"
        )

    for iso, X_med in [("IgG", Xg_med), ("IgA", Xa_med)]:
        pm_med = [stats.mannwhitneyu(X_med[y_g == 1, j], X_med[y_g == 0, j], alternative="two-sided")[1] for j in range(len(hhv_cols))]
        pl_med = [stats.ttest_ind(np.log1p(X_med[y_g == 1, j]), np.log1p(X_med[y_g == 0, j]), equal_var=False)[1] for j in range(len(hhv_cols))]
        qm_med = multipletests(pm_med, method="fdr_bh")[1]
        ql_med = multipletests(pl_med, method="fdr_bh")[1]
        print(
            f"  {iso} (MedIRR, all 87):  MWU 2s FDR<0.05 = {int((qm_med < 0.05).sum())}, "
            f"log1p Welch 2s = {int((ql_med < 0.05).sum())}"
        )

    print("\nTop 5 dispersion-filtered peptides by iDeltaQ (80-97%): displayed-5 FDR vs all-63 FDR:")
    for iso in ["IgG", "IgA"]:
        top5 = pep_df[(pep_df["isotype"] == iso) & (pep_df["disp"] == 1)].sort_values("idq", ascending=False).head(5)
        qt1 = multipletests(top5["p_f1"], method="fdr_bh")[1]
        qt2 = multipletests(top5["p_f2"], method="fdr_bh")[1]
        print(f"  [{iso}]:")
        for rank, ((_, r), f1_5, f2_5) in enumerate(zip(top5.iterrows(), qt1, qt2), 1):
            print(
                f"    #{rank} {r['peptide']:10s} ({r['virus']}) | top10&>3k={mask_count(int(r['a_hi'])):>2s} vs {mask_count(int(r['b_hi'])):>2s} | "
                f"MWU p={r['p_mwu']:.4f} (FDR63={r['q63_mwu']:.4f}) | "
                f"Fish 1s p={r['p_f1']:.4f}: top5-FDR={f1_5:.4f} -> all63-FDR={r['q63_f1']:.4f} | "
                f"Fish 2s all63-FDR={r['q63_f2']:.4f}"
            )


if __name__ == "__main__":
    main()
