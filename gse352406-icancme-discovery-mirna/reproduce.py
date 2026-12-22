#!/usr/bin/env python3
"""
Plain-English Audit of GSE352406 (Dec 2026 Unfiltered ICanCME Discovery miRNA Microarray)
=========================================================================================
Target dataset:
  - NCBI GEO GSE352406 (released Dec 4, 2026; N = 20 female plasma samples:
    5 ME, 5 ME+POTS, 5 POTS, 5 HC; Agilent GPL25134 2,549 unfiltered miRNAs)
  - Companion validation qPCR deposit: Zenodo 23896435 (Dec 2, 2026; N = 137)
  - Nominated 4-miRNA diagnostic panel: hsa-miR-181a-5p, hsa-miR-452-3p,
    hsa-miR-5010-3p, hsa-miR-3940-3p.

What this script fetches (100% public upstream endpoints; ~4 seconds default):
  1. GSE352406_series_matrix.txt.gz (118 KB) from NCBI GEO HTTPS FTP.
  2. Zenodo 23896435 primary CSVs (< 120 KB) for exact discovery-vs-validation
     fold-change direction verification.
  3. Optional (--include-raw-fe, ~35 s): streams all 20 raw Agilent Feature
     Extraction files from NCBI GEO to verify pre-quantile detection rates,
     abundant-miRNA dropouts (4 of 5 POTS and 1 of 5 controls), unnormalized
     hsa-miR-452-3p group test, scan-date adjustment, and built-in control signal.

What each step tests:
  STEP 1 — Audit sample-title format structure (all 5 POTS arrays carry a
           distinct sample-title format from the 15 EM-/TEM- arrays; collection
           site is not recorded in GEO; zero raw titles or suffixes printed).
  STEP 2 — Quantify canonical plasma microRNA signal markers (miR-23a-3p,
           miR-16-5p, miR-451a, miR-223-3p) with exact group-median ratios and
           verify the quantile-normalization inversion across all 2,549 miRNAs.
  STEP 3 — Run genome-wide 4-group ANOVA, 3-group EM-/TEM- ANOVA, and pairwise
           tests (including POTS vs ME+POTS where 8 microRNAs pass BH q < 0.05)
           plus 80% power MDE and miR-181a-5p adjustment for miR-23a-3p.
  STEP 4 — Compare exact fold-change signs of all 4 nominated miRNAs across all
           6 pairwise contrasts between discovery (GSE352406) and qPCR
           validation (Zenodo 23896435), noting that the other 3 markers agree
           in direction across all 9 contrasts involving POTS.
  STEP 5 — (Optional --include-raw-fe) Verify raw pre-quantile Agilent Feature
           Extraction signal, scan dates, built-in positive controls, and
           unnormalized hsa-miR-452-3p group difference.

Privacy & reproducibility:
  Zero hardcoded expression values; zero raw participant, GSM, or sample-title
  suffixes printed.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import tempfile
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GEO_MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352406/matrix/GSE352406_series_matrix.txt.gz"
ZENODO_API_URL = "https://zenodo.org/api/records/23896435"
HEADLINE_MIRS = ["hsa-miR-181a-5p", "hsa-miR-452-3p", "hsa-miR-5010-3p", "hsa-miR-3940-3p"]
ABUNDANT_MIRS = ["hsa-miR-23a-3p", "hsa-miR-16-5p", "hsa-miR-223-3p", "hsa-miR-451a"]


def fetch_cached(url: str, dest: Path, timeout: int = 45, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            if dest.exists():
                dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def parse_series_matrix(gz_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GSE352406 series matrix into anonymized metadata and expression DataFrame."""
    meta_rows: dict[str, list[str]] = {}
    tbl_lines: list[str] = []
    in_tbl = False
    with gzip.open(gz_path, "rt", errors="replace") as handle:
        for line in handle:
            s = line.rstrip("\n")
            if s.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if s.startswith("!series_matrix_table_end"):
                in_tbl = False
                continue
            if in_tbl:
                tbl_lines.append(s)
            elif s.startswith("!Sample_"):
                parts = [p.strip('"') for p in s.split("\t")]
                key = parts[0]
                if key not in meta_rows:
                    meta_rows[key] = parts[1:]

    titles = meta_rows["!Sample_title"]
    groups = meta_rows["!Sample_source_name_ch1"]
    suppls = meta_rows["!Sample_supplementary_file"]
    n_samp = len(groups)

    # Reduce titles strictly to anonymized format categories (ZERO raw IDs or suffixes stored)
    title_format = []
    for title in titles:
        if title.startswith("EM-"):
            title_format.append("EM_T0_format")
        elif title.startswith("TEM-"):
            title_format.append("TEM_T0_format")
        else:
            title_format.append("Distinct_POTS_format")

    meta_df = pd.DataFrame(
        {
            "group": groups,
            "is_pots_format": [fmt == "Distinct_POTS_format" for fmt in title_format],
            "title_format": title_format,
            "suppl_https": [u.replace("ftp://", "https://") for u in suppls],
        }
    )

    mat: dict[str, list[float]] = {}
    for line in tbl_lines[1:]:
        parts = line.split("\t")
        mat[parts[0].strip('"')] = [float(x) for x in parts[1:]]
    expr_df = pd.DataFrame.from_dict(mat, orient="index", columns=range(n_samp))
    return meta_df, expr_df


def fetch_zenodo_group_medians(cache_dir: Path) -> dict[str, dict[str, float]]:
    """Fetch Zenodo 23896435 qPCR validation CSVs and return exact group medians."""
    rec_path = fetch_cached(ZENODO_API_URL, cache_dir / "zenodo_23896435.json")
    rec = json.loads(rec_path.read_text())
    files = {f["key"]: f["links"]["self"] for f in rec["files"] if f["key"].endswith(".csv")}

    targets = {
        "POTS_vs_HC": [k for k in files if "POTS_vs_HC" in k and "ME" not in k and "4mi" in k][0],
        "ME_POTS_vs_ME": "ME_POTS_vs_ME.csv",
    }
    medians: dict[str, dict[str, float]] = {}
    for tag, fname in targets.items():
        fpath = fetch_cached(files[fname], cache_dir / fname)
        df = pd.read_csv(fpath)
        mcols = [c for c in df.columns if any(h.split("miR-")[1] in c for h in HEADLINE_MIRS)]
        for _, sub in df.groupby("cluster"):
            n_c = len(sub)
            if tag == "POTS_vs_HC":
                lbl = "HC_T0" if n_c == 43 else "POTS"
            else:
                lbl = "ME+POTS_T0" if n_c == 30 else "ME_T0"
            medians[lbl] = {c: float(sub[c].median()) for c in mcols}
    return medians


def two_sample_mde_sd(n1: int, n2: int, alpha: float, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    scale = np.sqrt(1.0 / n1 + 1.0 / n2)
    lo, hi = 0.0, 25.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid / scale
        pw = float(stats.nct.sf(tcrit, df, ncp))
        if pw < power:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def audit_raw_fe_optional(meta_df: pd.DataFrame, cache_dir: Path) -> None:
    """Optionally stream raw Agilent Feature Extraction files to verify pre-quantile detection, scan dates & controls."""
    print(f"\n[STEP 5] Raw Pre-Quantile Agilent Feature Extraction QC ({len(meta_df)} Raw Array Files)")
    watch = set(HEADLINE_MIRS + ABUNDANT_MIRS)
    rows = []
    for idx, row in meta_df.iterrows():
        fe_path = fetch_cached(row["suppl_https"], cache_dir / f"raw_fe_{idx:02d}.txt.gz", timeout=35)
        lines = gzip.decompress(fe_path.read_bytes()).decode("utf-8", errors="replace").splitlines()
        fep_hdr, fep_vals = None, None
        hdr, start = None, None
        for i, ln in enumerate(lines):
            if ln.startswith("FEPARAMS\t"):
                fep_hdr = ln.split("\t")
                fep_vals = lines[i + 1].split("\t") if i + 1 < len(lines) else []
            elif ln.startswith("FEATURES\t"):
                hdr = ln.split("\t")
                start = i + 1
                break
        scan_date, scanner, protocol = "", "", ""
        if fep_hdr and fep_vals:
            fep_map = dict(zip(fep_hdr, fep_vals))
            scan_date = fep_map.get("Scan_Date", "").split(" ")[0]
            scanner = fep_map.get("Scan_ScannerName", "")
            protocol = fep_map.get("Protocol_Name", "")

        i_gene, i_ctrl, i_sig, i_ms, i_wabg = (
            hdr.index("GeneName"),
            hdr.index("ControlType"),
            hdr.index("gProcessedSignal"),
            hdr.index("gMeanSignal"),
            hdr.index("gIsWellAboveBG"),
        )
        wabg_all = []
        pos_ctrl_by_name: dict[str, list[float]] = {}
        sig_m = {m: [] for m in watch}
        det_m = {m: [] for m in watch}
        for ln in lines[start:]:
            p = ln.split("\t")
            if len(p) <= max(i_gene, i_sig, i_ms, i_wabg):
                continue
            ct = p[i_ctrl]
            if ct == "1":
                pos_ctrl_by_name.setdefault(p[i_gene], []).append(float(p[i_ms]))
                continue
            if ct != "0":
                continue
            g = p[i_gene]
            if not g.startswith("hsa-"):
                continue
            wabg_all.append(int(p[i_wabg]))
            if g in watch:
                sig_m[g].append(float(p[i_sig]))
                det_m[g].append(int(p[i_wabg]))
        pos_meds = [float(np.median(v)) for v in pos_ctrl_by_name.values()]
        rec = dict(
            group=row["group"],
            scan_date=scan_date,
            scanner=scanner,
            protocol=protocol,
            pct_well_above_bg=100.0 * float(np.mean(wabg_all)),
            pos_ctrl_p90=float(np.percentile(pos_meds, 90)) if pos_meds else np.nan,
        )
        for m in watch:
            rec[f"raw_{m}"] = float(np.mean(sig_m[m])) if sig_m[m] else np.nan
            rec[f"wabg_{m}"] = float(np.mean(det_m[m])) if det_m[m] else np.nan
        rows.append(rec)
    df_fe = pd.DataFrame(rows)
    print("  Raw well-above-background feature share (%) by group (median [min-max], mean):")
    for grp in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]:
        v = df_fe.loc[df_fe["group"] == grp, "pct_well_above_bg"]
        print(f"    {grp:12s}: median = {v.median():.2f}% [{v.min():.2f}%-{v.max():.2f}%], mean = {v.mean():.2f}%")

    # Count arrays with almost no signal in canonical plasma miRNAs (0% well above BG in both miR-23a & miR-16)
    low4 = (df_fe["wabg_hsa-miR-23a-3p"] == 0.0) & (df_fe["wabg_hsa-miR-16-5p"] == 0.0)
    by_grp_low = {g: int(low4[df_fe["group"] == g].sum()) for g in ["POTS", "HC_T0", "ME_T0", "ME+POTS_T0"]}
    print(f"  Arrays with almost no raw signal in abundant plasma miRNAs (0% WABG miR-23a/miR-16): {by_grp_low}")

    # Scanner, protocol, scan-date check, and built-in positive controls (gMeanSignal p90)
    n_scanners = df_fe["scanner"].nunique()
    n_protocols = df_fe["protocol"].nunique()
    n_dates = df_fe["scan_date"].nunique()
    pots_dates = set(df_fe.loc[df_fe["group"] == "POTS", "scan_date"])
    shared_dates = sum(
        1 for d in pots_dates if df_fe.loc[df_fe["scan_date"] == d, "group"].nunique() > 1
    )
    med_pos = float(df_fe["pos_ctrl_p90"].median())
    low_pos = df_fe["pos_ctrl_p90"] < 0.10 * med_pos
    low_pos_grps = df_fe.loc[low_pos, "group"].value_counts().to_dict()
    print(
        f"  Array technical metadata: {n_scanners} scanner, {n_protocols} protocol, {n_dates} scan dates "
        f"(POTS spans {len(pots_dates)} dates, {shared_dates}/{len(pots_dates)} shared with other groups)."
    )
    print(
        f"  Built-in positive control signal (<10% of cohort median p90={med_pos:.1f}): "
        f"{int(low_pos.sum())} arrays ({low_pos_grps})."
    )

    # Check if POTS abundant-miRNA gap persists after adjusting for scan date
    ab_score = np.log2(df_fe[[f"raw_{m}" for m in ABUNDANT_MIRS]].clip(lower=0.1)).mean(axis=1)
    d_x = pd.get_dummies(df_fe["scan_date"], drop_first=True, dtype=float)
    d_x["is_POTS"] = (df_fe["group"] == "POTS").astype(float)
    fit_date = sm.OLS(ab_score, sm.add_constant(d_x)).fit()
    print(
        f"  Abundant-miRNA log2 score (POTS vs others) adjusted for scan date: "
        f"beta = {fit_date.params['is_POTS']:+.2f}, p = {fit_date.pvalues['is_POTS']:.4f}"
    )

    # Unnormalized raw hsa-miR-452-3p 4-group ANOVA (linear & clipped-positive)
    g452 = [df_fe.loc[df_fe["group"] == g, "raw_hsa-miR-452-3p"].values for g in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]]
    _, p_raw_452 = stats.f_oneway(*g452)
    g452_pos = [np.log2(np.clip(v, 0.1, None)) for v in g452]
    _, p_raw_452_pos = stats.f_oneway(*g452_pos)
    print(
        f"  Unnormalized raw hsa-miR-452-3p 4-group ANOVA: raw p = {p_raw_452:.4f} "
        f"(clipped log2 p = {p_raw_452_pos:.4f}; no clear group difference without normalization)."
    )

    cols = [
        "pct_well_above_bg",
        "raw_hsa-miR-23a-3p",
        "raw_hsa-miR-16-5p",
        "raw_hsa-miR-181a-5p",
        "wabg_hsa-miR-181a-5p",
        "raw_hsa-miR-452-3p",
        "wabg_hsa-miR-452-3p",
        "raw_hsa-miR-5010-3p",
        "wabg_hsa-miR-5010-3p",
        "raw_hsa-miR-3940-3p",
        "wabg_hsa-miR-3940-3p",
    ]
    print("\n  Group means of raw background-subtracted signal & well-above-BG fraction:")
    print(df_fe.groupby("group")[cols].mean().round(3).T.to_string())
    n_zero_452 = int((df_fe["wabg_hsa-miR-452-3p"] == 0.0).sum())
    n_zero_5010 = int((df_fe["wabg_hsa-miR-5010-3p"] == 0.0).sum())
    print(
        f"  -> Arrays with 0.0% well-above-background probes: "
        f"hsa-miR-452-3p = {n_zero_452}/{len(df_fe)}, hsa-miR-5010-3p = {n_zero_5010}/{len(df_fe)}."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of GSE352406 unfiltered ICanCME miRNA array")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    parser.add_argument("--include-raw-fe", action="store_true", help="Also stream all 20 raw Agilent FE files (~35 s)")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="gse352406_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 88)
        print("AUDIT: GSE352406 (Dec 2026) Unfiltered ICanCME Discovery miRNA Array vs Zenodo 23896435")
        print("=" * 88)

        # STEP 1: Parse GSE352406 series matrix & sample-title format grouping (GEO has no site field)
        gz_path = fetch_cached(GEO_MATRIX_URL, cache_dir / "GSE352406_series_matrix.txt.gz")
        meta_df, expr_df = parse_series_matrix(gz_path)
        log_df = np.log2(expr_df.clip(lower=1e-4))
        print(f"\n[STEP 1] Cohort & Sample-Title Format Structure ({expr_df.shape[0]} miRNAs x {expr_df.shape[1]} female plasma samples)")
        print("  Note: Collection site is not recorded in GEO; the 5 POTS arrays carry a distinct title format.")
        print(pd.crosstab(meta_df["group"], meta_df["title_format"]).to_string())

        # STEP 2: Quantify plasma signal markers & quantile-normalization inversion (incl. disjoint-array check)
        print("\n[STEP 2] Canonical Plasma Signal Markers & Quantile-Normalization Inversion Check")
        qc_mirs = ABUNDANT_MIRS + HEADLINE_MIRS
        med_by_grp = pd.DataFrame(
            {g: expr_df.loc[qc_mirs, meta_df.index[meta_df["group"] == g]].median(axis=1) for g in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]}
        )
        print("  Group median quantile-normalized intensity:")
        print(med_by_grp.round(3).to_string())
        print("  Group-median ratios (each non-POTS group divided by POTS median):")
        for m in ABUNDANT_MIRS:
            rats = [float(med_by_grp.loc[m, g] / med_by_grp.loc[m, "POTS"]) for g in ["HC_T0", "ME_T0", "ME+POTS_T0"]]
            print(f"    {m:16s}: {min(rats):.0f}x to {max(rats):.0f}x (HC={rats[0]:.1f}x, ME={rats[1]:.1f}x, ME+POTS={rats[2]:.1f}x)")

        non_pots_idx = meta_df.index[~meta_df["is_pots_format"]].values
        pots_idx = meta_df.index[meta_df["is_pots_format"]].values
        non_pots_mean = log_df.iloc[:, non_pots_idx].mean(axis=1)
        lfc_pots = log_df.iloc[:, pots_idx].mean(axis=1) - non_pots_mean
        r_pear = float(stats.pearsonr(non_pots_mean, lfc_pots)[0])
        r_spear = float(stats.spearmanr(non_pots_mean, lfc_pots)[0])

        # Non-circular disjoint-array correlations: r(HC mean, POTS - ME) vs r(HC mean, ME+POTS - ME)
        hc_mean = log_df.iloc[:, meta_df.index[meta_df["group"] == "HC_T0"]].mean(axis=1)
        me_mean = log_df.iloc[:, meta_df.index[meta_df["group"] == "ME_T0"]].mean(axis=1)
        mep_mean = log_df.iloc[:, meta_df.index[meta_df["group"] == "ME+POTS_T0"]].mean(axis=1)
        pots_mean = log_df.iloc[:, pots_idx].mean(axis=1)
        r_disj_pots = float(stats.pearsonr(hc_mean, pots_mean - me_mean)[0])
        r_disj_mep = float(stats.pearsonr(hc_mean, mep_mean - me_mean)[0])

        top50 = lfc_pots.loc[non_pots_mean.nlargest(50).index]
        bot500 = lfc_pots.loc[non_pots_mean.nsmallest(500).index]
        ab_rank = non_pots_mean.rank(ascending=False).astype(int)
        print(
            f"\n  Quantile-normalization inversion across all {len(expr_df)} miRNAs "
            f"(no probe-independence p-value claimed because probes are correlated):"
        )
        print(f"    Overall (EM/TEM mean vs POTS - EM/TEM): Pearson r = {r_pear:+.4f} | Spearman rho = {r_spear:+.4f}")
        print(
            f"    Non-circular disjoint-array check:      r(HC mean, POTS - ME) = {r_disj_pots:+.4f} "
            f"vs r(HC mean, ME+POTS - ME) = {r_disj_mep:+.4f}"
        )
        print(
            f"    Top-50 abundant EM-/TEM- plasma miRNAs: {(top50 < 0).sum()}/50 DOWN in POTS "
            f"(median {top50.median():+.3f} log2FC)"
        )
        print(
            f"    Bottom-500 low-signal probes:           {(bot500 > 0).sum()}/500 UP in POTS "
            f"(median {bot500.median():+.3f} log2FC)"
        )
        print(
            f"    Nominated hsa-miR-452-3p EM-/TEM- abundance rank = #{ab_rank['hsa-miR-452-3p']}/{len(expr_df)} "
            f"(bottom {100.0 * (1 - ab_rank['hsa-miR-452-3p'] / len(expr_df)):.1f}%)"
        )

        # STEP 3: Genome-wide ANOVA, pairwise BH-FDR (incl. POTS vs ME+POTS), & power MDE
        print("\n[STEP 3] Genome-Wide Group & Pairwise BH-FDR Audit Across All 2,549 Unfiltered miRNAs (n = 5/group)")
        g_names = ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]
        g_mats = {g: log_df.iloc[:, meta_df.index[meta_df["group"] == g]].values for g in g_names}
        _, p_4g = stats.f_oneway(*(g_mats[g] for g in g_names), axis=1)
        _, p_3m = stats.f_oneway(*(g_mats[g] for g in g_names[:3]), axis=1)
        q_4g = multipletests(np.nan_to_num(p_4g, nan=1.0), method="fdr_bh")[1]
        q_3m = multipletests(np.nan_to_num(p_3m, nan=1.0), method="fdr_bh")[1]
        print(
            f"  4-group ANOVA (all 20 samples): BH-FDR q < 0.05 = {int((q_4g < 0.05).sum())}/{len(q_4g)} "
            f"(min q = {q_4g.min():.4f})"
        )
        print(
            f"  3-group EM-/TEM- ANOVA (HC vs ME vs ME+POTS, n = 15): BH-FDR q < 0.05 = {int((q_3m < 0.05).sum())}/{len(q_3m)} "
            f"(min q = {q_3m.min():.4f})"
        )

        # Pairwise Student t-test BH-FDR across all 6 contrasts
        print("  Pairwise two-tailed Student t-test BH-FDR across 2,549 miRNAs:")
        for g1, g2 in [("POTS", "ME+POTS_T0"), ("POTS", "HC_T0"), ("POTS", "ME_T0"), ("ME+POTS_T0", "ME_T0"), ("ME+POTS_T0", "HC_T0"), ("ME_T0", "HC_T0")]:
            _, pw_p = stats.ttest_ind(g_mats[g1], g_mats[g2], axis=1, equal_var=True)
            pw_q = multipletests(np.nan_to_num(pw_p, nan=1.0), method="fdr_bh")[1]
            n_hit = int((pw_q < 0.05).sum())
            dir_note = ""
            if n_hit > 0:
                lfc = g_mats[g1].mean(axis=1) - g_mats[g2].mean(axis=1)
                n_down = int((lfc[pw_q < 0.05] < 0).sum())
                dir_note = f" ({n_down}/{n_hit} lower in {g1})"
            extra = ""
            if (g1, g2) == ("POTS", "HC_T0"):
                idx452 = int(np.where(expr_df.index == "hsa-miR-452-3p")[0][0])
                rk452 = int(pd.Series(pw_p).rank(method="min").iloc[idx452])
                extra = f" | miR-452-3p rank=#{rk452} (p={pw_p[idx452]:.5f})"
            elif (g1, g2) in (("ME_T0", "HC_T0"), ("ME+POTS_T0", "HC_T0")):
                idx452 = int(np.where(expr_df.index == "hsa-miR-452-3p")[0][0])
                extra = f" | miR-452-3p p={pw_p[idx452]:.4f}"
            print(f"    {g1:10s} vs {g2:10s}: BH q < 0.05 = {n_hit:2d}/2,549 (min q = {pw_q.min():.4f}){dir_note}{extra}")

        mde_step1 = two_sample_mde_sd(5, 5, 0.05 / len(expr_df))
        print(f"  80% power MDE at first BH step (alpha = 0.05/2,549, 5 vs 5): {mde_step1:.1f} SD")

        an_df = pd.DataFrame(
            {
                "miRNA": expr_df.index,
                "p_4grp": p_4g,
                "q_4grp": q_4g,
                "rank_4grp": pd.Series(p_4g).rank(method="min").astype(int).values,
                "p_3grp": p_3m,
                "q_3grp": q_3m,
                "rank_3grp": pd.Series(p_3m).rank(method="min").astype(int).values,
            }
        )
        print("  4 Nominated biomarkers in genome-wide ANOVA:")
        print(an_df[an_df["miRNA"].isin(HEADLINE_MIRS)].round(4).to_string(index=False))

        # Check title biomarker hsa-miR-181a-5p adjusted for plasma housekeeping miR-23a-3p
        m23 = log_df.loc["hsa-miR-23a-3p"].values
        y181 = log_df.loc["hsa-miR-181a-5p"].values
        print("\n  Title marker hsa-miR-181a-5p unadjusted vs miR-23a-3p-adjusted OLS:")
        for g1, g2 in [("POTS", "HC_T0"), ("POTS", "ME+POTS_T0"), ("POTS", "ME_T0"), ("ME+POTS_T0", "ME_T0")]:
            idx = meta_df.index[meta_df["group"].isin([g1, g2])].values
            ind = (meta_df.loc[idx, "group"].values == g1).astype(float)
            m0 = sm.OLS(y181[idx], sm.add_constant(ind)).fit()
            m1 = sm.OLS(y181[idx], sm.add_constant(np.column_stack([ind, m23[idx]]))).fit()
            print(
                f"    {g1:10s} vs {g2:10s}: unadj b={m0.params[1]:+.3f} (p={m0.pvalues[1]:.4f}) "
                f"-> adj(miR-23a-3p) b={m1.params[1]:+.3f} (p={m1.pvalues[1]:.4f})"
            )

        # STEP 4: Direct sign-reversal audit between Discovery (GSE352406) and Validation qPCR (Zenodo 23896435)
        print("\n[STEP 4] Discovery Array (GSE352406) vs qPCR Validation (Zenodo 23896435) Sign Concordance")
        zen_meds = fetch_zenodo_group_medians(cache_dir)
        z_col_map = {
            h: [c for c in next(iter(zen_meds.values())) if h.split("miR-")[1] in c][0]
            for h in HEADLINE_MIRS
        }
        sign_rows = []
        for g1, g2 in [
            ("POTS", "HC_T0"),
            ("ME+POTS_T0", "POTS"),
            ("ME_T0", "POTS"),
            ("ME+POTS_T0", "ME_T0"),
            ("ME_T0", "HC_T0"),
            ("ME+POTS_T0", "HC_T0"),
        ]:
            i1 = meta_df.index[meta_df["group"] == g1].values
            i2 = meta_df.index[meta_df["group"] == g2].values
            same_fmt = g1 != "POTS" and g2 != "POTS"
            for h in HEADLINE_MIRS:
                disc_lfc = float(log_df.loc[h, i1].mean() - log_df.loc[h, i2].mean())
                val_lfc = float(np.log2(zen_meds[g1][z_col_map[h]] / zen_meds[g2][z_col_map[h]]))
                sign_rows.append(
                    dict(
                        contrast=f"{g1}_vs_{g2}",
                        em_tem_only=same_fmt,
                        miRNA=h,
                        disc_log2fc=disc_lfc,
                        val_qpcr_log2fc=val_lfc,
                        sign_match=(disc_lfc * val_lfc > 0),
                    )
                )
        df_sign = pd.DataFrame(sign_rows)
        n_flip_all = int((~df_sign["sign_match"]).sum())
        sub_same = df_sign[df_sign["em_tem_only"]]
        n_flip_same = int((~sub_same["sign_match"]).sum())
        n_flip_3940 = int((~df_sign.loc[df_sign["miRNA"] == "hsa-miR-3940-3p", "sign_match"]).sum())
        sub_pots_other3 = df_sign[(~df_sign["em_tem_only"]) & (df_sign["miRNA"] != "hsa-miR-3940-3p")]
        n_match_pots_other3 = int(sub_pots_other3["sign_match"].sum())
        print(df_sign.round(3).to_string(index=False))
        print(
            f"  -> Sign reversals: {n_flip_all}/{len(df_sign)} ({100.0 * n_flip_all / len(df_sign):.1f}%) overall; "
            f"{n_flip_same}/{len(sub_same)} ({100.0 * n_flip_same / len(sub_same):.1f}%) in EM-/TEM- contrasts; "
            f"{n_flip_3940}/6 ({100.0 * n_flip_3940 / 6:.1f}%) for hsa-miR-3940-3p; "
            f"the other 3 miRNAs agree in {n_match_pots_other3}/{len(sub_pots_other3)} contrasts involving POTS."
        )

        if args.include_raw_fe:
            audit_raw_fe_optional(meta_df, cache_dir)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
