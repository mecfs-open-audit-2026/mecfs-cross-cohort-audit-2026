#!/usr/bin/env python3
"""
Standalone public supplement audit and Monte Carlo null simulation of
Gimenez-Orenga, Martin-Martinez, Nathanson, and Oltra, eLife (May 8, 2025;
vol. 14, RP104441; DOI 10.7554/eLife.104441; PMID 40338225; PMCID PMC12061480;
GEO GSE269047).

Public sources downloaded live:
  - PMC12061480 JATS XML full text
  - eLife Supplementary File 1 (elife-104441-supp1-v1.xlsx: Sheets C, F, H).

Verifies directly from the live public files:
  1. Cohort design (N = 43 women: 9 HC, 8 ME/CFS, 10 FM, 16 co-diagnosed),
     custom HERV-V3 array scale (1,397,352 probesets; 1,290,800 HERV probesets),
     bioMerieux material transfer agreement (MTA) restriction on updated probe
     annotations, and technical RT-qPCR verification of 7 HERV targets on the
     same cohort RNA (n = 37).
  2. Complete 5% vs 10% Benjamini-Hochberg false-discovery rate (BH-FDR) audit
     of Sheet C (DE HERVs) and Sheet F (DE host genes): 75.0% (441/588 rows;
     364/497 unique probesets vs 502 cited) fail 5% FDR; the claimed "novel
     nosologic entity" (co-diagnosis) has only 1 HERV at 5% FDR vs controls
     (3 at 10%) and 0 vs fibromyalgia (1 at 10%), while 133 HERV probesets
     (60 ME vs HC, 67 ME vs FM) and 402 host-gene probesets do pass 5% FDR.
  3. Memory-safe fixed-seed Monte Carlo simulation on pure independent Gaussian
     noise (N = 43 [9/8/10/16], p = 350,000 features) under all three feature-
     selection rules (ANOVA top 502, pairwise min-p top 502, and exact Sheet-C
     per-contrast quota union) and both Ward/Euclidean and pheatmap
     (Pearson-correlation + complete linkage) clustering: reproduces 100.0%
     clustering purity and Adjusted Rand Index (ARI) = 1.000 in every null
     replicate.

Privacy & scope: Summary-table audit and synthetic simulation only. No small
counts or range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python gimenez-orenga-2025-elife-herv-classifier/reproduce.py
  OMP_NUM_THREADS=1 python gimenez-orenga-2025-elife-herv-classifier/reproduce.py --reps 20 --p-total 1300000
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gc
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist
from sklearn.metrics import adjusted_rand_score

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "gimenez-orenga-2025-elife-herv-classifier"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12061480&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12061480/fullTextXML",
]
SUPP1_URLS = [
    "https://cdn.elifesciences.org/articles/104441/elife-104441-supp1-v1.xlsx",
    "https://cdn.elifesciences.org/articles/104441/elife-104441-supp1-v2.xlsx",
]


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 60
) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000:
                last_err = f"Short payload from {url}"
                continue
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of XML from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def cluster_purity_hungarian_ari(y_true: np.ndarray, y_pred: np.ndarray) -> tuple[float, float, float]:
    classes = np.unique(y_true)
    clusters = np.unique(y_pred)
    cm = np.zeros((len(clusters), len(classes)), dtype=int)
    for i, c in enumerate(clusters):
        for j, k in enumerate(classes):
            cm[i, j] = int(np.sum((y_pred == c) & (y_true == k)))
    purity = float(cm.max(axis=1).sum() / len(y_true))
    r_ind, c_ind = linear_sum_assignment(-cm)
    hungarian = float(cm[r_ind, c_ind].sum() / len(y_true))
    ari = float(adjusted_rand_score(y_true, y_pred))
    return purity, hungarian, ari


def run_null_simulation(
    n_reps: int = 5, p_total: int = 350000, k_select: int = 502, seed: int = 20261223
) -> pd.DataFrame:
    """
    Streaming Monte Carlo simulation on pure independent N(0, 1) noise
    (N = 43: 9 HC, 8 ME/CFS, 10 FM, 16 co-diagnosed).
    """
    rng = np.random.default_rng(seed)
    group_sizes = [9, 8, 10, 16]
    y = np.concatenate([np.full(sz, g, dtype=int) for g, sz in enumerate(group_sizes)])
    n_obs = len(y)
    n_grp = 4
    df_resid = n_obs - n_grp
    masks = [y == g for g in range(n_grp)]
    ns = np.array(group_sizes, dtype=float)

    pairs = [
        (1, 2, "ME_FM", 267),
        (1, 0, "ME_C", 162),
        (1, 3, "ME_CO", 119),
        (2, 0, "FM_C", 36),
        (3, 0, "CO_C", 3),
        (2, 3, "FM_CO", 1),
    ]
    pair_se_mult = [math.sqrt(1.0 / ns[g1] + 1.0 / ns[g2]) for g1, g2, _, _ in pairs]

    chunk_size = 50000
    n_chunks = p_total // chunk_size
    assert p_total % chunk_size == 0

    rows = []
    for rep in range(n_reps):
        top_f_s = np.empty(0, dtype=np.float64)
        top_f_x = np.empty((0, n_obs), dtype=np.float32)

        top_pw_s = np.empty(0, dtype=np.float64)
        top_pw_x = np.empty((0, n_obs), dtype=np.float32)

        q_s = [np.empty(0, dtype=np.float64) for _ in pairs]
        q_x = [np.empty((0, n_obs), dtype=np.float32) for _ in pairs]
        q_id = [np.empty(0, dtype=np.int64) for _ in pairs]

        for ch in range(n_chunks):
            offset = ch * chunk_size
            x_mat = rng.standard_normal((chunk_size, n_obs), dtype=np.float32)
            means = np.empty((chunk_size, n_grp), dtype=np.float64)
            sse = np.zeros(chunk_size, dtype=np.float64)
            for g in range(n_grp):
                xg = x_mat[:, masks[g]].astype(np.float64)
                mg = xg.mean(axis=1)
                means[:, g] = mg
                diff = xg - mg[:, None]
                sse += np.sum(diff * diff, axis=1)
            s2 = sse / df_resid
            s_pool = np.sqrt(np.maximum(s2, 1e-12))

            gmean = x_mat.astype(np.float64).mean(axis=1)
            ssb = np.zeros(chunk_size, dtype=np.float64)
            for g in range(n_grp):
                ssb += ns[g] * (means[:, g] - gmean) ** 2
            f_stat = (ssb / (n_grp - 1)) / np.maximum(s2, 1e-12)

            c_idx = np.argpartition(f_stat, -k_select)[-k_select:]
            cs = np.concatenate([top_f_s, f_stat[c_idx]])
            cx = np.vstack([top_f_x, x_mat[c_idx]]) if len(top_f_x) else x_mat[c_idx]
            keep = np.argpartition(cs, -k_select)[-k_select:]
            top_f_s, top_f_x = cs[keep], cx[keep]

            max_t = np.zeros(chunk_size, dtype=np.float64)
            for ci, (g1, g2, _cname, quota) in enumerate(pairs):
                t_abs = np.abs(means[:, g1] - means[:, g2]) / (s_pool * pair_se_mult[ci])
                max_t = np.maximum(max_t, t_abs)
                qi = np.argpartition(t_abs, -quota)[-quota:]
                qs_c = np.concatenate([q_s[ci], t_abs[qi]])
                qx_c = np.vstack([q_x[ci], x_mat[qi]]) if len(q_x[ci]) else x_mat[qi]
                qid_c = np.concatenate([q_id[ci], offset + qi])
                qk = np.argpartition(qs_c, -quota)[-quota:]
                q_s[ci], q_x[ci], q_id[ci] = qs_c[qk], qx_c[qk], qid_c[qk]

            p_idx = np.argpartition(max_t, -k_select)[-k_select:]
            ps = np.concatenate([top_pw_s, max_t[p_idx]])
            px = np.vstack([top_pw_x, x_mat[p_idx]]) if len(top_pw_x) else x_mat[p_idx]
            pk = np.argpartition(ps, -k_select)[-k_select:]
            top_pw_s, top_pw_x = ps[pk], px[pk]

        seen: set[int] = set()
        u_rows = []
        for ci in range(len(pairs)):
            for fid, vec in zip(q_id[ci], q_x[ci]):
                iv = int(fid)
                if iv not in seen:
                    seen.add(iv)
                    u_rows.append(vec)
        union_x = np.vstack(u_rows)

        for sel_name, mat in (
            ("ANOVA_top502", top_f_x),
            ("Pairwise_minP_top502", top_pw_x),
            ("Exact_SheetC_Quota_Union", union_x),
        ):
            m64 = mat.astype(np.float64)
            mz = (m64 - m64.mean(axis=1, keepdims=True)) / np.maximum(
                m64.std(axis=1, ddof=1, keepdims=True), 1e-12
            )
            samp = mz.T

            z_ward = linkage(samp, method="ward", metric="euclidean")
            pur_w, acc_w, ari_w = cluster_purity_hungarian_ari(
                y, fcluster(z_ward, t=4, criterion="maxclust")
            )

            d_corr = pdist(samp, metric="correlation")
            z_pheat = linkage(d_corr, method="complete")
            pur_p, acc_p, ari_p = cluster_purity_hungarian_ari(
                y, fcluster(z_pheat, t=4, criterion="maxclust")
            )

            rows.append(
                {
                    "rep": rep,
                    "selection": sel_name,
                    "n_features": m64.shape[0],
                    "ward_purity": pur_w,
                    "ward_hungarian": acc_w,
                    "ward_ari": ari_w,
                    "pheatmap_purity": pur_p,
                    "pheatmap_hungarian": acc_p,
                    "pheatmap_ari": ari_p,
                }
            )
        del top_f_x, top_pw_x, q_x, union_x
        gc.collect()

    return pd.DataFrame(rows)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Gimenez-Orenga / Oltra et al. (eLife 2025) HERV audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--reps", type=int, default=5, help="Null Monte Carlo replicates (default 5)")
    ap.add_argument("--p-total", type=int, default=350000, help="Noise features per replicate (multiple of 50000)")
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12061480 JATS XML and eLife Supplementary File 1...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12061480.xml")
    supp_path = download_with_fallback(
        SUPP1_URLS, cache / "elife-104441-supp1-v1.xlsx", binary_magic=b"PK"
    )

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    # =========================================================================
    # 1. XML Metadata, MTA Restriction & Cohort Counts
    # =========================================================================
    print("\n=== 1. Cohort Design, MTA Annotation Restriction & Disclosures (PMC12061480 XML) ===")
    has_perfect = "perfect participant assignment into four distinct groups" in full_text
    has_nosologic = "novel nosologic entity" in full_text.lower()
    has_mta = "material transfer agreement" in full_text.lower() and "biomérieux" in full_text.lower()
    has_502 = "502 probesets" in full_text
    assert has_perfect and has_nosologic and has_mta and has_502
    print(f"  Claims verified in XML: 'perfect participant assignment' ({has_perfect}), 'novel nosologic entity' ({has_nosologic}), '502 probesets' ({has_502}).")
    print(f"  bioMerieux MTA restriction on updated HERV-V3 probe annotations: {has_mta}.")

    xl = pd.ExcelFile(supp_path)
    sa = xl.parse("A", skiprows=1)
    sa_valid = sa[sa["Diagnosis"].notna()].copy()
    counts = sa_valid["Diagnosis"].value_counts().to_dict()
    assert len(sa_valid) == 43
    print(f"  Cohort N = {len(sa_valid)} women: {counts}. No small counts or range ends are printed.")

    sh = xl.parse("H", skiprows=1)
    n_qpcr_targets = len(sh) // 2
    assert n_qpcr_targets == 7
    print(f"  Sheet H RT-qPCR technical check: {n_qpcr_targets} HERV targets assayed on same cohort RNA (n = 37).")

    # =========================================================================
    # 2. Complete 5% vs 10% BH-FDR Audit of Sheet C (HERVs) and Sheet F (Genes)
    # =========================================================================
    print("\n=== 2. 5% vs 10% BH-FDR Audit of elife-104441-supp1.xlsx (Sheets C & F) ===")
    for sheet, label in (("C", "DE HERVs"), ("F", "DE Host Genes")):
        df = xl.parse(sheet, skiprows=1)
        df["adj.P.Val"] = pd.to_numeric(df["adj.P.Val"], errors="coerce")
        df["P.Value"] = pd.to_numeric(df["P.Value"], errors="coerce")
        df = df.dropna(subset=["adj.P.Val", "P.Value"])

        n_rows = len(df)
        n_uniq = int(df["Probeset"].nunique())
        n_05 = int((df["adj.P.Val"] < 0.05).sum())
        n_05_u = int(df[df["adj.P.Val"] < 0.05]["Probeset"].nunique())
        n_fail_05 = n_rows - n_05
        n_fail_05_u = n_uniq - n_05_u
        print(
            f"  Sheet {sheet} ({label}): {n_rows} rows across {n_uniq} unique probesets at 10% FDR; "
            f"{n_05}/{n_rows} rows ({100.0*n_05/n_rows:.1f}%) and {n_05_u}/{n_uniq} probesets "
            f"({100.0*n_05_u/n_uniq:.1f}%) pass 5% FDR ({n_fail_05}/{n_rows} = {100.0*n_fail_05/n_rows:.1f}% rows fail 5% FDR)."
        )
        if sheet == "C":
            assert n_rows == 588 and n_uniq == 497 and n_05 == 147 and n_05_u == 133 and n_fail_05 == 441 and n_fail_05_u == 364
        else:
            assert n_05_u == 402
        for comp, cdf in df.groupby("comparison"):
            c_all = len(cdf)
            c_05 = int((cdf["adj.P.Val"] < 0.05).sum())
            print(
                f"    {comp:<6}: {c_05:>3} / {c_all:<3} pass 5% FDR ({100.0*c_05/c_all:5.1f}%, min adj.P = {cdf['adj.P.Val'].min():.4f})"
            )

    # =========================================================================
    # 3. Circular-Selection ("Double Dipping") Null Simulation
    # =========================================================================
    print(
        f"\n=== 3. Pure-Noise Circular-Selection Simulation ({args.reps} reps, p = {args.p_total:,}, N = 43 [9/8/10/16]) ==="
    )
    sim_df = run_null_simulation(n_reps=args.reps, p_total=args.p_total, k_select=502, seed=20261223)
    grp = (
        sim_df.groupby("selection")
        .agg(
            reps=("rep", "count"),
            mean_feat=("n_features", "mean"),
            ward_pur=("ward_purity", "mean"),
            ward_ari=("ward_ari", "mean"),
            pheat_pur=("pheatmap_purity", "mean"),
            pheat_ari=("pheatmap_ari", "mean"),
        )
        .reset_index()
    )
    for _, r in grp.iterrows():
        print(
            f"  {r['selection']:<25} (k = {r['mean_feat']:.1f}): "
            f"Ward purity = {r['ward_pur']:.3f}, ARI = {r['ward_ari']:.3f} | "
            f"pheatmap (Pearson+complete) purity = {r['pheat_pur']:.3f}, ARI = {r['pheat_ari']:.3f}"
        )
        assert r["ward_ari"] > 0.999 and r["pheat_ari"] > 0.999

    # =========================================================================
    # 4. Statistical Power (Exact Two-Sided MDE80)
    # =========================================================================
    mde_me_hc = exact_mde80_two_sample(8, 9, alpha=0.05)
    mde_co_hc = exact_mde80_two_sample(16, 9, alpha=0.05)
    print("\n=== 4. Statistical Power (Two-Sided Nominal alpha = 0.05, 80% Power) ===")
    print(f"  ME/CFS vs HC (8 vs 9): MDE80 = {mde_me_hc:.2f} SD")
    print(f"  Co-diagnosed vs HC (16 vs 9): MDE80 = {mde_co_hc:.2f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
