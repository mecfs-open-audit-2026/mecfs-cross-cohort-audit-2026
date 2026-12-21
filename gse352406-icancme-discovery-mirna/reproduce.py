#!/usr/bin/env python3
"""
Plain-English Audit of GSE352406 (Dec 2026 Unfiltered ICanCME Discovery miRNA Microarray)
=========================================================================================
Target dataset:
  - NCBI GEO GSE352406 (released Dec 4, 2026; N = 20 female plasma samples:
    5 ME, 5 ME+POTS, 5 POTS, 5 HC; Agilent GPL25134 2,549 unfiltered miRNAs)
  - Companion validation qPCR deposit: Zenodo 23896435 (Dec 2, 2026; N = 137)
  - Headline 4-miRNA diagnostic panel: hsa-miR-181a-5p, hsa-miR-452-3p,
    hsa-miR-5010-3p, hsa-miR-3940-3p.

What this script fetches (100% public upstream endpoints; ~4 seconds default):
  1. GSE352406_series_matrix.txt.gz (118 KB) from NCBI GEO HTTPS FTP.
  2. Zenodo 23896435 primary CSVs (< 120 KB) for exact discovery-vs-validation
     fold-change direction verification.
  3. Optional (--include-raw-fe, ~35 s): streams all 20 raw Agilent Feature
     Extraction files from NCBI GEO to verify pre-quantile detection rates
     (gIsWellAboveBG) across all four groups and negative raw background signal
     of hsa-miR-452-3p.

What each step tests:
  STEP 1 — Audit sample-title format structure (all 5 POTS arrays carry a
           distinct sample-title format from the 15 EM-/TEM- arrays; collection
           site is not recorded in GEO; zero raw titles or suffixes printed).
  STEP 2 — Quantify canonical plasma/hemolysis/platelet markers (miR-23a-3p,
           miR-16-5p, miR-451a, miR-223-3p) and verify the quantile-normalization
           inversion across all 2,549 unfiltered miRNAs using both overall and
           non-circular disjoint-array correlations r(HC mean, POTS - ME) vs
           r(HC mean, ME+POTS - ME).
  STEP 3 — Run genome-wide 4-group ANOVA and 3-group EM-/TEM- ANOVA with BH-FDR
           across all 2,549 unfiltered miRNAs (noting that 0 FDR survivors is
           expected for an n = 5/group discovery screen), and evaluate the title
           marker hsa-miR-181a-5p before vs. after miR-23a-3p adjustment.
  STEP 4 — Compare exact fold-change signs of all 4 headline miRNAs across all
           6 pairwise contrasts between discovery (GSE352406) and qPCR
           validation (Zenodo 23896435).
  STEP 5 — (Optional --include-raw-fe) Verify raw pre-quantile Agilent Feature
           Extraction signal and well-above-background detection medians/ranges
           across all four groups.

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


def audit_raw_fe_optional(meta_df: pd.DataFrame, cache_dir: Path) -> None:
    """Optionally stream raw Agilent Feature Extraction files to verify pre-quantile detection."""
    print(f"\n[STEP 5] Raw Pre-Quantile Agilent Feature Extraction QC ({len(meta_df)} Raw Array Files)")
    watch = set(HEADLINE_MIRS + ["hsa-miR-23a-3p", "hsa-miR-16-5p", "hsa-miR-451a"])
    rows = []
    for idx, row in meta_df.iterrows():
        fe_path = fetch_cached(row["suppl_https"], cache_dir / f"raw_fe_{idx:02d}.txt.gz", timeout=35)
        lines = gzip.decompress(fe_path.read_bytes()).decode("utf-8", errors="replace").splitlines()
        hdr, start = None, None
        for i, ln in enumerate(lines):
            if ln.startswith("FEATURES\t"):
                hdr = ln.split("\t")
                start = i + 1
                break
        i_gene, i_ctrl, i_sig, i_wabg = (
            hdr.index("GeneName"),
            hdr.index("ControlType"),
            hdr.index("gProcessedSignal"),
            hdr.index("gIsWellAboveBG"),
        )
        wabg_all = []
        sig_m = {m: [] for m in watch}
        det_m = {m: [] for m in watch}
        for ln in lines[start:]:
            p = ln.split("\t")
            if len(p) <= max(i_gene, i_sig, i_wabg) or p[i_ctrl] != "0":
                continue
            g = p[i_gene]
            if not g.startswith("hsa-"):
                continue
            wabg_all.append(int(p[i_wabg]))
            if g in watch:
                sig_m[g].append(float(p[i_sig]))
                det_m[g].append(int(p[i_wabg]))
        rec = dict(group=row["group"], pct_well_above_bg=100.0 * float(np.mean(wabg_all)))
        for m in watch:
            rec[f"raw_{m}"] = float(np.mean(sig_m[m])) if sig_m[m] else np.nan
            rec[f"wabg_{m}"] = float(np.mean(det_m[m])) if det_m[m] else np.nan
        rows.append(rec)
    df_fe = pd.DataFrame(rows)
    print("  Raw well-above-background feature share (%) by group (median [min-max], mean):")
    for grp in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]:
        v = df_fe.loc[df_fe["group"] == grp, "pct_well_above_bg"]
        print(f"    {grp:12s}: median = {v.median():.2f}% [{v.min():.2f}%-{v.max():.2f}%], mean = {v.mean():.2f}%")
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

        # STEP 2: Quantify plasma-yield drop & quantile-normalization inversion (incl. disjoint-array check)
        print("\n[STEP 2] Canonical Plasma Yield Markers & Quantile-Normalization Inversion Check")
        qc_mirs = ["hsa-miR-23a-3p", "hsa-miR-16-5p", "hsa-miR-451a", "hsa-miR-223-3p"] + HEADLINE_MIRS
        med_by_grp = pd.DataFrame(
            {g: expr_df.loc[qc_mirs, meta_df.index[meta_df["group"] == g]].median(axis=1) for g in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]}
        )
        print("  Group median quantile-normalized intensity:")
        print(med_by_grp.round(3).to_string())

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
            f"    Headline hsa-miR-452-3p EM-/TEM- abundance rank = #{ab_rank['hsa-miR-452-3p']}/{len(expr_df)} "
            f"(bottom {100.0 * (1 - ab_rank['hsa-miR-452-3p'] / len(expr_df)):.1f}%)"
        )

        # STEP 3: Genome-wide ANOVA (4-group vs 3-group EM-/TEM-) & BH-FDR across all 2,549 miRNAs
        print("\n[STEP 3] Genome-Wide BH-FDR Audit Across All 2,549 Unfiltered miRNAs (n = 5/group discovery screen)")
        g_mats = [log_df.iloc[:, meta_df.index[meta_df["group"] == g]].values for g in ["HC_T0", "ME_T0", "ME+POTS_T0", "POTS"]]
        _, p_4g = stats.f_oneway(*g_mats, axis=1)
        _, p_3m = stats.f_oneway(*g_mats[:3], axis=1)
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
        print("  4 Headline biomarkers in genome-wide ANOVA:")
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
        print(df_sign.round(3).to_string(index=False))
        print(
            f"  -> Sign reversals: {n_flip_all}/{len(df_sign)} ({100.0 * n_flip_all / len(df_sign):.1f}%) overall; "
            f"{n_flip_same}/{len(sub_same)} ({100.0 * n_flip_same / len(sub_same):.1f}%) in EM-/TEM- contrasts; "
            f"{n_flip_3940}/6 ({100.0 * n_flip_3940 / 6:.1f}%) for hsa-miR-3940-3p."
        )

        if args.include_raw_fe:
            audit_raw_fe_optional(meta_df, cache_dir)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
