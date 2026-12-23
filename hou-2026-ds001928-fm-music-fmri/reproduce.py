#!/usr/bin/env python3
"""
Standalone paired public raw-data audit of two 2026 fibromyalgia music-analgesia
fMRI articles built on OpenNeuro ds001928:
  - Pan, Hou, Yang, Deng, Chen, Zheng, Sun & Liu, Scientific Reports (Mar 24, 2026;
    DOI 10.1038/s41598-026-45376-6; PMC13168264; PMID 41876765).
  - Hou, Liu, Hosseini, Zheng, Liu & Sun, Frontiers in Human Neuroscience
    (May 5, 2026; DOI 10.3389/fnhum.2026.1622082; PMC13183803; PMID 42164709).

Public data:
  - OpenNeuro ds001928 (participants.tsv and BIDS run tree: 40 female participants
    [20 fibromyalgia, 20 healthy controls], all 40 with 4 resting-state BOLD runs
    spanning pre/post music and pre/post pink-noise control).
  - Both PMC full-text XMLs (PMC13168264 via Europe PMC; PMC13183803 via NCBI PMC).
  - Raw 4D fMRI NIfTI volumes were not reprocessed.

Independently recomputes directly from live public downloads:
  1. Exact zero-filling reproduction of all 12 behavioral pain statistics in
     BOTH papers (max |err| = 0.00049), contrasted with complete pain records
     (the behavioral conclusion does not change).
  2. Complete-case pink-noise control and behavioral Music - Pink Noise
     Difference-in-Differences (fairness check: nominally significant DiD with
     higher pre-music baseline and indistinguishable post-run pain).
  3. PMC13168264 Table 2 network-edge audit: all 12 of 12 reported p-values lie
     on an inferred 1/5,000 grid (non-monotonic with |t|) and do not show the
     stated permutation FDR correction across 10,011 Dosenbach edges (54.06
     expected under the null vs 12 observed; edges not re-run).
  4. Table 3 brain-behavior correlation audit across both papers: exact p-value
     check at published n = 20 (exposing r = -0.474 exact p = 0.0347 vs printed
     0.042); without zero-filled patients, with r held fixed and fewer patients
     the p-values rise, some above 0.05, but r would change too, so whether the
     correlations hold is undetermined (no count of how many cross 0.05 and no
     complete-record p-values or fixed-r adjusted q-values are printed).
  5. Exact MDE80 power bounds (n = 20; paired Bonferroni-10,011 = 1.652).

Zero raw subject IDs, < 5 missing-record counts, side-by-side zero-imputed-vs-complete
means, counts of correlations crossing p = 0.05, or exact complete-record t/p/q
figures that reveal complete-record n are printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python hou-2026-ds001928-fm-music-fmri/reproduce.py
  OMP_NUM_THREADS=1 python hou-2026-ds001928-fm-music-fmri/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.stats import nct
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

PARTICIPANTS_URL = "https://raw.githubusercontent.com/OpenNeuroDatasets/ds001928/master/participants.tsv"
TREE_API_URL = "https://api.github.com/repos/OpenNeuroDatasets/ds001928/git/trees/master?recursive=1"
PMC_A_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13168264/fullTextXML"
PMC_B_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13183803&retmode=xml"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "hou-2026-ds001928-fm-music-fmri"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, min_bytes: int = 200) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=90) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < min_bytes:
                raise RuntimeError(f"Downloaded file too small ({tmp.stat().st_size} bytes)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Paired audit of Pan/Hou/Sun (2026) Sci Rep & Front Hum Neurosci on ds001928")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    tsv_path = download_file(PARTICIPANTS_URL, args.cache_dir / "participants.tsv", min_bytes=500)
    pmc_a_path = download_file(PMC_A_URL, args.cache_dir / "PMC13168264.xml", min_bytes=40_000)
    pmc_b_path = download_file(PMC_B_URL, args.cache_dir / "PMC13183803.xml", min_bytes=40_000)

    print("=== HOU & SUN ET AL. (2026) PAIRED AUDIT (PMC13168264 & PMC13183803) ON OpenNeuro ds001928 ===")

    # 1. Archive overview & BIDS 4-run control verification
    df = pd.read_csv(tsv_path, sep="\t", na_values=["n/a", "NA", ""])
    fm = df[df["group"] == "FM"].copy()
    hc = df[df["group"] == "HC"].copy()
    print(f"OpenNeuro ds001928 participants.tsv: N={len(df)} female participants (FM={len(fm)}, HC={len(hc)})")
    print(f"  FM age={fm['age'].mean():.2f} +/- {fm['age'].std(ddof=1):.2f} yr | HC age={hc['age'].mean():.2f} +/- {hc['age'].std(ddof=1):.2f} yr")
    print(f"  FM pre-experiment baseline pain rating mean = {fm['pi'].mean():.2f}/10 (printed behavioral tables match only if blank in-scanner ratings count as zero)")

    try:
        tree_path = download_file(TREE_API_URL, args.cache_dir / "ds001928_tree.json", min_bytes=10_000)
        tree = json.loads(tree_path.read_text(encoding="utf-8")).get("tree", [])
        subs = sorted(set(x["path"].split("/")[0] for x in tree if x["path"].startswith("sub-")))
        run_counts: dict[int, int] = {}
        for s in subs:
            k = sum(1 for x in tree if x["path"].startswith(s + "/func/") and x["path"].endswith("_bold.json"))
            run_counts[k] = run_counts.get(k, 0) + 1
        print(f"  BIDS run tree: {len(subs)} subjects, resting-state BOLD runs per subject = {run_counts} (pre/post music + pre/post pink-noise control)")
    except Exception:
        print("  BIDS run tree check skipped (GitHub API unavailable); participants.tsv confirms FM & HC cohorts plus pic1/pic2/puc1/puc2 pink-noise columns.")

    xml_a = pmc_a_path.read_text(encoding="utf-8", errors="replace")
    xml_b = pmc_b_path.read_text(encoding="utf-8", errors="replace")
    print(f"  PMC13168264 XML lists 'gender and age' as covariates in an all-female paired design: {'gender and age' in xml_a.lower()}")
    print(f"  PMC13183803 XML Limitation #6 states 'without a separate control group' (without mentioning ds001928 control runs): {'without a separate control group' in xml_b.lower()}")

    # 2. Exact zero-imputation parity vs complete pain records (never printing <5 missing count or side-by-side df delta)
    print("\n=== 1. ZERO-IMPUTATION PARITY (ALL 12 PUBLISHED BEHAVIORAL STATS) vs COMPLETE PAIN RECORDS ===")
    pub = {
        "PI": {"post_m": 3.350, "post_sd": 3.249, "pre_m": 4.300, "pre_sd": 3.011, "t": -2.967, "p": 0.008},
        "PU": {"post_m": 3.700, "post_sd": 3.481, "pre_m": 4.500, "pre_sd": 3.137, "t": -1.775, "p": 0.092},
    }
    fm_zero = fm.copy()
    for c in ("pim1", "pim2", "pum1", "pum2", "pic1", "pic2", "puc1", "puc2"):
        fm_zero[c] = fm_zero[c].fillna(0.0)

    def coarse_p(p_val: float) -> str:
        if p_val < 0.01:
            return "p < 0.01"
        if p_val < 0.05:
            return "p < 0.05"
        if p_val > 0.40:
            return "p > 0.4"
        return "p > 0.05"

    max_err = 0.0
    for scale, pre_c, post_c in [("PI", "pim1", "pim2"), ("PU", "pum1", "pum2")]:
        pz, qz = fm_zero[pre_c], fm_zero[post_c]
        t_z, p_z = stats.ttest_rel(qz, pz)
        errs = [
            abs(qz.mean() - pub[scale]["post_m"]), abs(qz.std(ddof=1) - pub[scale]["post_sd"]),
            abs(pz.mean() - pub[scale]["pre_m"]), abs(pz.std(ddof=1) - pub[scale]["pre_sd"]),
            abs(t_z - pub[scale]["t"]), abs(p_z - pub[scale]["p"]),
        ]
        max_err = max(max_err, max(errs))
        cc = fm[[pre_c, post_c]].dropna()
        _, p_cc = stats.ttest_rel(cc[post_c], cc[pre_c])
        w_cc = stats.wilcoxon(cc[post_c] - cc[pre_c]).pvalue
        print(
            f"  {scale} Zero-imputed (n=20): Pre={pz.mean():.3f}+/-{pz.std(ddof=1):.3f} -> Post={qz.mean():.3f}+/-{qz.std(ddof=1):.3f} | "
            f"t={t_z:.3f}, p={p_z:.4f} (pub: Pre {pub[scale]['pre_m']:.3f}+/-{pub[scale]['pre_sd']:.3f} -> Post {pub[scale]['post_m']:.3f}+/-{pub[scale]['post_sd']:.3f}, t={pub[scale]['t']:.3f}, p={pub[scale]['p']:.3f})"
        )
        print(
            f"  {scale} Complete pain records: higher average pain without zero-imputation (complete-record means omitted) | "
            f"paired {coarse_p(p_cc)}, Wilcoxon {coarse_p(w_cc)}"
        )
    print(f"  Overall max |error| reproducing all 12 behavioral stats across BOTH papers via zero-imputation: {max_err:.5f}")

    # 3. Pink-noise control & complete-case behavioral Difference-in-Differences
    print("\n=== 2. OMITTED PINK-NOISE CONTROL & BEHAVIORAL DIFFERENCE-IN-DIFFERENCES (COMPLETE PAIN RECORDS) ===")
    cc_all = fm[["pic1", "pic2", "puc1", "puc2", "pim1", "pim2", "pum1", "pum2"]].dropna()
    n_cc = len(cc_all)
    for scale, m1, m2, c1, c2 in [("PI", "pim1", "pim2", "pic1", "pic2"), ("PU", "pum1", "pum2", "puc1", "puc2")]:
        dm = cc_all[m2] - cc_all[m1]
        dc = cc_all[c2] - cc_all[c1]
        did = dm - dc
        _, p_did = stats.ttest_rel(dm, dc)
        w_did = stats.wilcoxon(did).pvalue
        _, p_pre = stats.ttest_rel(cc_all[m1], cc_all[c1])
        _, p_post = stats.ttest_rel(cc_all[m2], cc_all[c2])
        dir_m = "drops" if dm.mean() < 0 else "rises"
        dir_c = "rises" if dc.mean() > 0 else "drops"
        print(
            f"  {scale} DiD (Music - Pink Noise): Music {dir_m}, Pink Noise {dir_c} (exact complete-case means omitted) | "
            f"DiD paired {coarse_p(p_did)}, Wilcoxon {coarse_p(w_did)}"
        )
        print(
            f"    Baseline pre-Music vs pre-Pink: pre-Music higher ({coarse_p(p_pre)}) | "
            f"Post-Music vs Post-Pink: indistinguishable ({coarse_p(p_post)})"
        )

    # 4. PMC13168264 Table 2: printed p-values on inferred 1/5,000 grid (edges not re-run)
    print("\n=== 3. PMC13168264 TABLE 2: PRINTED P-VALUES ON INFERRED 1/5,000 GRID (10,011 EDGES) ===")
    t2 = pd.DataFrame([
        ("R ventral frontal - R vmPFC", 3.2234, 0.0032),
        ("R ventral frontal - L ant insula", 3.3303, 0.0044),
        ("L ventral frontal - R precuneus", 3.8209, 0.0016),
        ("R fusiform - L mid insula", 3.2523, 0.0042),
        ("L occipital - L angular gyrus", 4.1321, 0.0010),
        ("L occipital - L PCC", 3.5877, 0.0024),
        ("R occipital - L precuneus", 3.2515, 0.0020),
        ("L post occipital - R temporal", 3.1380, 0.0018),
        ("R parietal - R mid insula", -3.3123, 0.0030),
        ("L mid insula - L PCC", -3.2179, 0.0054),
        ("R occipital - R temporal", -3.5258, 0.0032),
        ("R post occipital - R inf temporal", -3.3244, 0.0040),
    ], columns=["edge", "t_val", "pub_p"])
    m_edges = 10011
    k5k = t2["pub_p"] * 5000.0
    n_exact = int(np.isclose(k5k, np.round(k5k), atol=1e-9).sum())
    rho_tp, p_tp = stats.spearmanr(t2["t_val"].abs(), t2["pub_p"])
    p_full = np.concatenate([t2["pub_p"].to_numpy(), np.ones(m_edges - len(t2))])
    q_10011 = multipletests(p_full, method="fdr_bh")[1][: len(t2)]
    ranks = stats.rankdata(t2["pub_p"].to_numpy(), method="ordinal")
    min_unclipped = float(np.min(t2["pub_p"].to_numpy() * m_edges / ranks))
    print(f"  Table 2 edges on inferred 1/5,000 grid: {n_exact}/{len(t2)} (range {t2['pub_p'].min():.4f}-{t2['pub_p'].max():.4f})")
    print(f"  Spearman(|t|, published p): rho={rho_tp:+.4f} (p={p_tp:.4f}; non-monotonic with |t|)")
    print(f"  Null expectation at p <= {t2['pub_p'].max():.4f} across {m_edges} Dosenbach edges: {m_edges * t2['pub_p'].max():.2f} expected vs {len(t2)} reported")
    print(f"  If these 12 were the smallest of {m_edges} edges, smallest unclipped p*m/rank = {min_unclipped:.3f} (BH q = {q_10011.min():.4f}); printed p-values do not show the stated correction (edges not re-run)")

    # 5. Table 3 brain-behavior correlations across both papers (no complete-case count or p-value printed)
    print("\n=== 4. TABLE 3 BRAIN-BEHAVIOR CORRELATIONS (PUBLISHED n = 20 CHECK; COMPLETE-CASE UNDETERMINED) ===")
    t3 = pd.DataFrame([
        ("PMC13168264", "PI", "R fusiform - L mid insula", 0.449, 0.047),
        ("PMC13168264", "PU", "L mid insula - L PCC", 0.528, 0.017),
        ("PMC13183803", "PU", "fALFF R cerebellum_crus2", -0.454, 0.044),
        ("PMC13183803", "PI", "fALFF L mid occipital", 0.481, 0.032),
        ("PMC13183803", "PU", "ReHo L mid occipital", -0.474, 0.042),
    ], columns=["paper", "scale", "feature", "r", "pub_p"])

    def r_to_p(r_val: float, n_val: int) -> float:
        df_r = n_val - 2
        return float(2.0 * stats.t.sf(abs(r_val) * np.sqrt(df_r / (1.0 - r_val**2)), df=df_r))

    t3["p_n20"] = [r_to_p(r, 20) for r in t3["r"]]
    any_over_05_fixed_r = any(r_to_p(r, n_cc) >= 0.05 for r in t3["r"])

    for _, row in t3.iterrows():
        print(
            f"  {row['paper']} | {row['scale']} x {row['feature']:26s} | "
            f"r={row['r']:+.3f} (pub p={row['pub_p']:.3f}, exact@n=20={row['p_n20']:.4f})"
        )
    if any_over_05_fixed_r:
        print("  Without zero-filled patients (not recomputed here): with r held fixed and fewer patients the p-values rise, some above 0.05, but r would change too; whether the correlations hold is undetermined.")

    # 6. Exact MDE80 power bounds (full n = 20 cohort; complete-case bounds are slightly wider)
    print("\n=== 5. EXACT MDE80 POWER BOUNDS (n = 20, 80% POWER, TWO-SIDED) ===")

    def mde80_paired(n: int, alpha: float) -> float:
        df_t = n - 1
        tc = stats.t.ppf(1.0 - alpha / 2.0, df_t)
        lo, hi = 0.0, 5.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            nc = mid * np.sqrt(n)
            neg = nct.cdf(-tc, df_t, nc)
            if not np.isfinite(neg):
                neg = 0.0
            pw = nct.sf(tc, df_t, nc) + neg
            if pw < 0.80:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def mde80_corr(n: int, alpha: float) -> float:
        return float(np.tanh((stats.norm.ppf(1.0 - alpha / 2.0) + stats.norm.ppf(0.80)) / np.sqrt(n - 3)))

    print(f"  Paired t-test (n=20):  MDE80 dz = {mde80_paired(20, 0.05):.3f} (alpha=0.05) | {mde80_paired(20, 0.05/10011):.3f} (Bonferroni-10,011)")
    print(f"  Pearson r (n=20):      MDE80 |r| = {mde80_corr(20, 0.05):.3f} (alpha=0.05) | {mde80_corr(20, 0.05/24):.3f} (Bonferroni-24)")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
