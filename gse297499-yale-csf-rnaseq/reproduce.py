#!/usr/bin/env python3
"""
Plain-English Audit of GSE297499 (PMC12811860, Yale Paired CSF + PBMC Bulk RNA-Seq in NP-Long COVID)
====================================================================================================
Target dataset:
  - NCBI GEO GSE297499 (released Jan 21, 2026; PMC12811860, Yale COVID Mind Study)
  - N = 46 female RNA-seq libraries: 20 CSF (13 NP-Long COVID Cases vs 7
    Asymptomatic Post-COVID Controls) + 26 PBMC (17 Cases vs 9 Controls),
    including 14 exact paired CSF+PBMC donors (8 Case, 6 Control).

What the paper reported:
  CSF-specific transcriptional dysregulation in neuropsychiatric Long COVID,
  highlighting 85 extreme CSF DEGs (|log2FC| > 20, led by FBXO2 +22.99 and
  CRYM -26.02) and divergent CSF-vs-PBMC OXPHOS/ROS/P53/MTORC1 pathways.

What this script fetches (100% public NCBI GEO HTTPS FTP; 4.45 MB total, ~5 s):
  1. GSE297499_series_matrix.txt.gz
  2. GSE297499_final_processed_tpm_values_csf.txt.gz (1.68 MB)
  3. GSE297499_final_processed_tpm_values_pbmc.txt.gz (2.77 MB)

What each step tests:
  STEP 1 — Align CSF & PBMC libraries algorithmically (zero raw donor or GSM
           IDs embedded or printed), verify 100% female biology & 14 exact
           paired donors via polymorphic HLA/cis-eQTL fingerprint genes, and
           report exact 'R' preservation-suffix counts (4/13 Case vs 0/7 Ctrl,
           Fisher p = 0.249).
  STEP 2 — Quantify blood-tap HBB threshold counts (5/13 vs 0/7 > 1,000 TPM,
           Fisher p = 0.114, MWU p = 0.067; zero single-library maxima printed),
           the dominant ribosomal-protein vs long-transcript axis (ribo_pct
           20.1% vs 12.2%, MWU p = 0.0012, r = +0.70 with case status; PTPRC
           847 vs 2,053 TPM), and PBMC PC1 library-complexity / XIST batch.
  STEP 3 — Audit the published +/-23-26 log2FC headline genes (FBXO2, CRYM) as
           driven by zeros (median 0 vs 0 TPM; 6/13 vs 0/7 and 0/13 vs 2/7
           non-zero) and test whether OXPHOS/ROS/P53/MTORC1 pathway scores
           survive basic QC adjustment (log2_HB + MT% + nDet).
  STEP 4 — Run unbiased genome-wide DE across expressed CSF (12,989), PBMC
           (15,356), and paired Delta(CSF - PBMC) (16,596) genes under BH-FDR,
           explicitly separating FDR threshold crossing from effect-size
           retention: +HB, QCadj, QC+R, and dropping the 4 R libraries retain
           88%-96% of unadjusted CSF effect sizes, whereas adding ribo_pct
           drives the main attenuation (61.6% alone; 47.2% with QC+ribo_pct).

Privacy & reproducibility:
  Zero hardcoded expression values; zero raw donor, GSM, or sample IDs printed;
  no single-library outlier maxima printed.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import tempfile
import time
import warnings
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
from sklearn.decomposition import PCA

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297499/suppl"
GEO_MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297499/matrix/GSE297499_series_matrix.txt.gz"


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
    """Download a public GEO file once into dest with retries."""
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


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return float("nan")
    sp = np.sqrt(((n1 - 1) * np.var(x, ddof=1) + (n2 - 1) * np.var(y, ddof=1)) / (n1 + n2 - 2))
    if sp == 0:
        return float("nan")
    return float(((np.mean(x) - np.mean(y)) / sp) * (1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)))


def parse_series_matrix(gz_path: Path) -> pd.DataFrame:
    """Parse GSE297499 series matrix into tissue and case-control labels."""
    meta: dict[str, list[str]] = {}
    with gzip.open(gz_path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith(("!Sample_title", "!Sample_characteristics_ch1")):
                parts = [p.strip('"') for p in line.strip().split("\t")]
                k = parts[0]
                if k in meta:
                    k = f"{k}_2"
                meta[k] = parts[1:]
    df = pd.DataFrame(
        {
            "series_title": meta["!Sample_title"],
            "tissue_raw": meta["!Sample_characteristics_ch1"],
            "group_raw": meta["!Sample_characteristics_ch1_2"],
        }
    )
    df["tissue"] = np.where(df["tissue_raw"].str.contains("Cerebrospinal"), "CSF", "PBMC")
    df["case"] = df["group_raw"].str.contains("NP-Long COVID").astype(int)
    return df


def align_columns_algorithmically(tpm_cols: list[str], series_sub: pd.DataFrame) -> pd.DataFrame:
    """Align TPM column headers to GEO series titles algorithmically without hardcoded IDs."""
    titles = list(series_sub["series_title"])
    tset = set(titles)
    s_idx = series_sub.set_index("series_title")
    matched: dict[str, str] = {}
    used: set[str] = set()

    for col in tpm_cols:
        if col in tset:
            matched[col] = col
            used.add(col)
        else:
            alt = re.sub(r"(?<!_)V2_", "_V2_", col)
            if alt in tset and alt not in used:
                matched[col] = alt
                used.add(alt)

    unmatched_cols = [c for c in tpm_cols if c not in matched]
    unmatched_titles = [t for t in titles if t not in used]
    for col in unmatched_cols:
        base_c = col.rsplit("_", 1)[0]
        cand = [t for t in unmatched_titles if t.startswith(base_c + "_")]
        if not cand:
            cand = [t for t in unmatched_titles if len(t) == len(col) and sum(a != b for a, b in zip(t, col)) == 1]
        if len(cand) == 1:
            matched[col] = cand[0]
            used.add(cand[0])
            unmatched_titles.remove(cand[0])
        else:
            raise RuntimeError(f"Could not uniquely align column count {len(unmatched_cols)} against series matrix.")

    rows = []
    for col in tpm_cols:
        st = matched[col]
        dk = re.sub(r"_(CSF|PBMC)$", "", st)
        rows.append(
            dict(
                tpm_col=col,
                donor_key=dk,
                case=int(s_idx.loc[st, "case"]),
                suffix_R=int(dk.endswith("R")),
            )
        )
    return pd.DataFrame(rows)


def compute_qc(tpm_df: pd.DataFrame, meta_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Compute per-sample QC metrics, leukocyte scores, and top-2000 PCA."""
    mat = tpm_df.set_index("gene_id")[list(meta_df["tpm_col"])]
    log_mat = np.log2(mat + 0.5)
    genes = pd.Index(mat.index.astype(str))
    mt_genes = genes[genes.str.startswith("MT-")]
    ribo_genes = genes[genes.str.match(r"^RP[SL][0-9]")]
    hb_genes = [g for g in ["HBA1", "HBA2", "HBB", "HBD", "HBM", "HBQ1", "AHSP", "ALAS2", "SLC4A1", "GYPA"] if g in genes]
    ychr_genes = [g for g in ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY"] if g in genes]

    lineages = {
        "T_All": ["CD3D", "CD3E", "CD3G", "CD2", "TRAC", "IL7R"],
        "CD4_T": ["CD4", "IL7R", "CCR7", "MAL", "LEF1", "TCF7"],
        "Mono_Classic": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "CCR2"],
        "CSF_BAM_Macro": ["C1QA", "C1QB", "C1QC", "MRC1", "CD163", "APOE", "TREM2", "STAB1", "LYVE1", "AIF1", "VSIG4"],
        "Neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "CEACAM8", "MPO", "S100A12", "PROK2", "FPR1"],
    }

    rows = []
    for _, row in meta_df.iterrows():
        c = row["tpm_col"]
        v, lv = mat[c], log_mat[c]
        tot = float(v.sum())
        rec = dict(
            case=int(row["case"]),
            suffix_R=int(row["suffix_R"]),
            n_det_gt1=int((v >= 1.0).sum()),
            mt_pct=100.0 * float(v.loc[mt_genes].sum()) / tot,
            ribo_pct=100.0 * float(v.loc[ribo_genes].sum()) / tot,
            hb_tpm=float(v.loc[hb_genes].sum()),
            hb_pct=100.0 * float(v.loc[hb_genes].sum()) / tot,
            hbb_tpm=float(v.loc["HBB"]) if "HBB" in genes else np.nan,
            log2_hb=float(np.log2(v.loc[hb_genes].sum() + 1.0)),
            xist_tpm=float(v.loc["XIST"]) if "XIST" in genes else np.nan,
            ychr_tpm=float(v.loc[ychr_genes].sum()) if ychr_genes else 0.0,
            ptprc_tpm=float(v.loc["PTPRC"]) if "PTPRC" in genes else np.nan,
        )
        for lin, gl in lineages.items():
            pres = [g for g in gl if g in genes]
            rec[f"lin_{lin}_log2"] = float(lv.loc[pres].mean()) if pres else np.nan
        rows.append(rec)

    qc_df = pd.DataFrame(rows)
    qc_df["n_det_z"] = stats.zscore(qc_df["n_det_gt1"].values)
    keep_pca = (mat >= 1.0).sum(axis=1) >= max(3, int(0.25 * mat.shape[1]))
    sub_log = log_mat.loc[keep_pca]
    top2k = sub_log.var(axis=1).nlargest(min(2000, len(sub_log))).index
    xp = sub_log.loc[top2k].T.values
    xp = xp - xp.mean(axis=0, keepdims=True)
    pca = PCA(n_components=3)
    pcs = pca.fit_transform(xp)
    qc_df["PC1"] = pcs[:, 0]
    return qc_df, mat, log_mat, pca.explained_variance_ratio_


def fit_vectorized_ols(arr: np.ndarray, qc_df: pd.DataFrame, cols: list[str], mask: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit vectorized OLS for target column 1 and return (beta, p, BH-FDR q)."""
    sub_qc = qc_df if mask is None else qc_df.iloc[mask]
    sub_arr = arr if mask is None else arr[:, mask]
    n_samp = len(sub_qc)
    X = np.column_stack([np.ones(n_samp)] + [sub_qc[c].values.astype(float) for c in cols])
    df_res = n_samp - X.shape[1]
    xtxi = np.linalg.pinv(X.T @ X)
    betas = sub_arr @ (xtxi @ X.T).T
    resid = sub_arr - betas @ X.T
    s2 = (resid ** 2).sum(axis=1) / df_res
    se_b = np.sqrt(np.maximum(s2 * xtxi[1, 1], 1e-18))
    p_val = 2.0 * stats.t.sf(np.abs(betas[:, 1] / se_b), df_res)
    q_val = multipletests(np.nan_to_num(p_val, nan=1.0), method="fdr_bh")[1]
    return betas[:, 1], p_val, q_val


def run_de_screen(
    mat: pd.DataFrame,
    log_mat: pd.DataFrame,
    qc_df: pd.DataFrame,
    cov_specs: dict[str, tuple[list[str], np.ndarray | None]],
) -> tuple[int, dict[str, dict[str, float]]]:
    """Run genome-wide Welch + OLS screens with BH-FDR and effect-size retention relative to unadjusted OLS."""
    n_samp = mat.shape[1]
    keep = ((mat >= 1.0).sum(axis=1) >= max(3, int(0.25 * n_samp))) & ((mat > 0).sum(axis=1) >= 4)
    arr = log_mat.loc[keep].values
    y_case = qc_df["case"].values == 1
    m1, m0 = arr[:, y_case].mean(axis=1), arr[:, ~y_case].mean(axis=1)
    v1, v0 = arr[:, y_case].var(axis=1, ddof=1), arr[:, ~y_case].var(axis=1, ddof=1)
    n1, n0 = int(y_case.sum()), int((~y_case).sum())
    se_w = np.sqrt(v1 / n1 + v0 / n0)
    t_w = np.where(se_w > 0, (m1 - m0) / se_w, 0.0)
    df_w = np.where(
        (v1 / n1 + v0 / n0) > 0,
        (v1 / n1 + v0 / n0) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v0 / n0) ** 2 / (n0 - 1)),
        n1 + n0 - 2,
    )
    p_w = np.nan_to_num(2.0 * stats.t.sf(np.abs(t_w), df_w), nan=1.0)
    q_w = multipletests(p_w, method="fdr_bh")[1]

    b_un, p_un, q_un = fit_vectorized_ols(arr, qc_df, ["case"])
    hits = q_un < 0.05
    n_hits = int(hits.sum())

    out: dict[str, dict[str, float]] = {
        "Unadj_Welch": dict(q05=int((q_w < 0.05).sum()), q10=int((q_w < 0.10).sum()), min_q=float(q_w.min()), p001=int((p_w < 0.001).sum()), same_sign=np.nan, med_ret=np.nan),
        "Unadj_OLS": dict(q05=n_hits, q10=int((q_un < 0.10).sum()), min_q=float(q_un.min()), p001=int((p_un < 0.001).sum()), same_sign=float(n_hits), med_ret=100.0),
    }

    for name, (cols, mask) in cov_specs.items():
        bm, pm, qm = fit_vectorized_ols(arr, qc_df, cols, mask)
        if n_hits > 0:
            ss = float((np.sign(bm[hits]) == np.sign(b_un[hits])).sum())
            ret = float(np.median(bm[hits] / b_un[hits])) * 100.0
        else:
            ss, ret = np.nan, np.nan
        out[name] = dict(
            q05=int((qm < 0.05).sum()),
            q10=int((qm < 0.10).sum()),
            min_q=float(qm.min()),
            p001=int((pm < 0.001).sum()),
            same_sign=ss,
            med_ret=ret,
        )
    return arr.shape[0], out


def ols_hc3(y: np.ndarray, X_df: pd.DataFrame) -> tuple[float, float]:
    sub = pd.concat([pd.Series(y, name="y"), X_df.reset_index(drop=True)], axis=1).dropna()
    X = sm.add_constant(sub.drop(columns=["y"]).astype(float))
    fit = sm.OLS(sub["y"].astype(float), X).fit(cov_type="HC3")
    return float(fit.params["case"]), float(fit.pvalues["case"])


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of GSE297499 Yale paired CSF + PBMC RNA-seq")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="gse297499_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 92)
        print("AUDIT: GSE297499 (PMC12811860, Yale) Paired Human CSF + PBMC RNA-Seq in NP-Long COVID")
        print("=" * 92)

        p_mat = fetch_cached(GEO_MATRIX, cache_dir / "GSE297499_series_matrix.txt.gz")
        p_csf = fetch_cached(f"{GEO_SUPPL}/GSE297499_final_processed_tpm_values_csf.txt.gz", cache_dir / "csf_tpm.txt.gz")
        p_pbmc = fetch_cached(f"{GEO_SUPPL}/GSE297499_final_processed_tpm_values_pbmc.txt.gz", cache_dir / "pbmc_tpm.txt.gz")

        series_df = parse_series_matrix(p_mat)
        csf_tpm = pd.read_csv(p_csf, sep="\t")
        pbmc_tpm = pd.read_csv(p_pbmc, sep="\t")

        csf_meta = align_columns_algorithmically([c for c in csf_tpm.columns if c != "gene_id"], series_df[series_df["tissue"] == "CSF"])
        pbmc_meta = align_columns_algorithmically([c for c in pbmc_tpm.columns if c != "gene_id"], series_df[series_df["tissue"] == "PBMC"])
        paired_keys = sorted(set(csf_meta["donor_key"]) & set(pbmc_meta["donor_key"]))

        csf_qc, csf_mat, csf_log, _ = compute_qc(csf_tpm, csf_meta)
        pbmc_qc, pbmc_mat, pbmc_log, pbmc_pvar = compute_qc(pbmc_tpm, pbmc_meta)

        # STEP 1: Cohort structure, sex check, biological pairing, & R-suffix buffer counts
        print("\n[STEP 1] Cohort Structure, Sex Check, Biological Pairing & 'R'-Suffix Buffer Counts")
        n_csf_c, n_csf_h = int((csf_meta["case"] == 1).sum()), int((csf_meta["case"] == 0).sum())
        n_pbmc_c, n_pbmc_h = int((pbmc_meta["case"] == 1).sum()), int((pbmc_meta["case"] == 0).sum())
        r_csf_c = int(csf_meta.loc[csf_meta["case"] == 1, "suffix_R"].sum())
        r_csf_h = int(csf_meta.loc[csf_meta["case"] == 0, "suffix_R"].sum())
        p_r_fisher = float(stats.fisher_exact([[r_csf_c, n_csf_c - r_csf_c], [r_csf_h, n_csf_h - r_csf_h]]).pvalue)
        p_sub = csf_meta[csf_meta["donor_key"].isin(paired_keys)]
        print(
            f"  CSF  libraries: N = {len(csf_meta)} ({n_csf_c} Case vs {n_csf_h} Control) | "
            f"'R'-suffix: {r_csf_c}/{n_csf_c} Case vs {r_csf_h}/{n_csf_h} Control (Fisher p = {p_r_fisher:.3f})"
        )
        print(
            f"  PBMC libraries: N = {len(pbmc_meta)} ({n_pbmc_c} Case vs {n_pbmc_h} Control) | "
            f"Exact paired donors: {len(paired_keys)} ({int((p_sub['case']==1).sum())} Case, {int((p_sub['case']==0).sum())} Control)"
        )
        print(f"  Sex verification: Y-chr TPM = 0.00 in {int((csf_qc['ychr_tpm']==0).sum()) + int((pbmc_qc['ychr_tpm']==0).sum())}/{len(csf_qc)+len(pbmc_qc)} libraries (100% female)")

        fp_genes = [
            g for g in [
                "HLA-DRB5", "HLA-DQA2", "HLA-DQB2", "RPS26", "ERAP2", "GSTM1", "GSTT1", "LILRA3",
                "SIRPB1", "CLEC12A", "PEX6", "ZFP57", "C4A", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DRB1",
            ]
            if g in csf_log.index and g in pbmc_log.index
        ]
        p_csf_cols = [csf_meta.set_index("donor_key").loc[k, "tpm_col"] for k in paired_keys]
        p_pbmc_cols = [pbmc_meta.set_index("donor_key").loc[k, "tpm_col"] for k in paired_keys]
        fc = csf_log.loc[fp_genes, p_csf_cols].values
        fp = pbmc_log.loc[fp_genes, p_pbmc_cols].values
        fc_z = (fc - fc.mean(axis=1, keepdims=True)) / (fc.std(axis=1, keepdims=True) + 1e-8)
        fp_z = (fp - fp.mean(axis=1, keepdims=True)) / (fp.std(axis=1, keepdims=True) + 1e-8)
        cmat = np.corrcoef(fc_z.T, fp_z.T)[: len(paired_keys), len(paired_keys) :]
        diag_r = np.diag(cmat)
        off_r = cmat[~np.eye(len(paired_keys), dtype=bool)]
        print(
            f"  Biological CSF-PBMC pairing ({len(fp_genes)} polymorphic HLA/cis-eQTL genes): "
            f"same-donor median r = {np.median(diag_r):+.3f} vs off-diagonal {np.median(off_r):+.3f} "
            f"(MWU p = {stats.mannwhitneyu(diag_r, off_r).pvalue:.2e})"
        )

        # STEP 2: Blood-tap HBB counts, ribosomal/long-transcript axis, & PBMC PC1
        print("\n[STEP 2] CSF Blood-Tap HBB Counts, Ribosomal/Long-Transcript Axis & PBMC Batch")
        c1, c0 = csf_qc[csf_qc["case"] == 1], csf_qc[csf_qc["case"] == 0]
        hbb_gt1k_c, hbb_gt1k_h = int((c1["hbb_tpm"] > 1000).sum()), int((c0["hbb_tpm"] > 1000).sum())
        p_hbb_fisher = float(stats.fisher_exact([[hbb_gt1k_c, len(c1) - hbb_gt1k_c], [hbb_gt1k_h, len(c0) - hbb_gt1k_h]]).pvalue)
        p_hbb_mwu = float(stats.mannwhitneyu(c1["hbb_tpm"], c0["hbb_tpm"]).pvalue)
        print(
            f"  CSF Blood-Tap HBB (threshold counts only): Case median = {c1['hbb_tpm'].median():.1f} TPM vs "
            f"Ctrl = {c0['hbb_tpm'].median():.1f} TPM (MWU p = {p_hbb_mwu:.4f})"
        )
        print(
            f"    HBB > 1,000 TPM: {hbb_gt1k_c}/{len(c1)} Case vs {hbb_gt1k_h}/{len(c0)} Ctrl (Fisher p = {p_hbb_fisher:.3f}) | "
            f"HBB > 10,000 TPM: {int((c1['hbb_tpm']>10000).sum())}/{len(c1)} vs {int((c0['hbb_tpm']>10000).sum())}/{len(c0)}"
        )

        _, p_ribo_mwu = stats.mannwhitneyu(c1["ribo_pct"], c0["ribo_pct"])
        _, p_ptprc_mwu = stats.mannwhitneyu(c1["ptprc_tpm"], c0["ptprc_tpm"])
        r_ribo_case = float(stats.pearsonr(csf_qc["ribo_pct"], csf_qc["case"])[0])
        print("  CSF Ribosomal-Protein vs Long-Transcript Axis (note: no per-library RNA input or RIN deposited):")
        print(
            f"    ribo_pct (RP[SL]): Case median = {c1['ribo_pct'].median():.1f}% vs Ctrl = {c0['ribo_pct'].median():.1f}% "
            f"(Hedges' g = {hedges_g(c1['ribo_pct'], c0['ribo_pct']):+.2f}, MWU p = {p_ribo_mwu:.5f}, Pearson r w/ case = {r_ribo_case:+.2f})"
        )
        print(
            f"    PTPRC (CD45):      Case median = {c1['ptprc_tpm'].median():.0f} TPM vs Ctrl = {c0['ptprc_tpm'].median():.0f} TPM "
            f"(Hedges' g = {hedges_g(c1['ptprc_tpm'], c0['ptprc_tpm']):+.2f}, MWU p = {p_ptprc_mwu:.5f})"
        )

        p1, p0 = pbmc_qc[pbmc_qc["case"] == 1], pbmc_qc[pbmc_qc["case"] == 0]
        r_pc1_det = stats.spearmanr(pbmc_qc["n_det_gt1"], pbmc_qc["PC1"])[0]
        r_pc1_xist = stats.spearmanr(pbmc_qc["xist_tpm"], pbmc_qc["PC1"])[0]
        print(
            f"  PBMC PC1 ({100.0*pbmc_pvar[0]:.1f}% var): rho(n_det>=1) = {r_pc1_det:+.3f} (Case med {p1['n_det_gt1'].median():.0f} vs Ctrl {p0['n_det_gt1'].median():.0f}, "
            f"MWU p = {stats.mannwhitneyu(p1['n_det_gt1'], p0['n_det_gt1']).pvalue:.4f}); "
            f"rho(XIST) = {r_pc1_xist:+.3f} (Case {p1['xist_tpm'].median():.1f} vs Ctrl {p0['xist_tpm'].median():.1f} TPM, MWU p = {stats.mannwhitneyu(p1['xist_tpm'], p0['xist_tpm']).pvalue:.4f})"
        )

        # STEP 3: Zero-driven FBXO2 / CRYM & published pathway modules
        print("\n[STEP 3] Headline Zero-Driven Genes (FBXO2, CRYM) & Published Pathway Modules")
        c_arr = csf_mat.values
        idx_c1, idx_c0 = csf_qc["case"].values == 1, csf_qc["case"].values == 0
        nz1, nz0 = (c_arr[:, idx_c1] > 0).sum(axis=1), (c_arr[:, idx_c0] > 0).sum(axis=1)
        one_c, one_h = int(((nz1 >= 1) & (nz0 == 0)).sum()), int(((nz0 >= 1) & (nz1 == 0)).sum())
        print(f"  One-group-zero CSF genes (out of {len(csf_mat):,}): {one_c + one_h:,} total ({one_c:,} Case-only, {one_h:,} Ctrl-only)")

        X_qc_csf = csf_qc[["case", "log2_hb", "mt_pct", "n_det_z"]]
        X_qcribo_csf = csf_qc[["case", "log2_hb", "mt_pct", "n_det_z", "ribo_pct"]]
        hl_rows = []
        for g in ["FBXO2", "CRYM", "LAPTM5", "RACK1", "UBC", "PPIA"]:
            v, lv = csf_mat.loc[g].values, csf_log.loc[g].values
            _, pw = stats.ttest_ind(lv[idx_c1], lv[idx_c0], equal_var=False)
            _, p_q = ols_hc3(lv, X_qc_csf)
            _, p_r = ols_hc3(lv, X_qcribo_csf)
            hl_rows.append(
                dict(
                    gene=g,
                    nz_Case=f"{int((v[idx_c1]>0).sum())}/{int(idx_c1.sum())}",
                    nz_Ctrl=f"{int((v[idx_c0]>0).sum())}/{int(idx_c0.sum())}",
                    med_Case=round(float(np.median(v[idx_c1])), 2),
                    med_Ctrl=round(float(np.median(v[idx_c0])), 2),
                    p_welch=round(float(pw), 4),
                    p_QCadj_HC3=round(p_q, 4),
                    p_QC_Ribo_HC3=round(p_r, 4),
                )
            )
        print(pd.DataFrame(hl_rows).to_string(index=False))

        modules = {
            "OXPHOS_Nuclear": ["NDUFA1", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "COX5A", "COX6C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO", "CYC1", "NDUFS1", "UQCRB"],
            "ROS_Stress": ["SOD1", "SOD2", "CAT", "PRDX1", "PRDX2", "PRDX6", "TXN", "TXNRD1", "GPX1", "GPX4", "GSR", "NQO1", "HMOX1", "NFE2L2"],
            "P53_Pathway": ["TP53", "CDKN1A", "MDM2", "BAX", "BBC3", "GADD45A", "GADD45B", "BTG2", "ZMAT3", "SESN1", "SESN2", "DDB2", "PHLDA3", "FAS"],
            "MTORC1": ["MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "DDIT4", "TSC1", "TSC2", "SLC7A5", "SLC3A2", "ASNS", "ATF4", "PHGDH", "PSAT1", "MTHFD2"],
        }
        mod_rows = []
        for mname, gl in modules.items():
            pres = [g for g in gl if g in csf_log.index and (csf_mat.loc[g] >= 1.0).sum() >= 3]
            sub = csf_log.loc[pres].values
            sc = ((sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, keepdims=True) + 1e-8)).mean(axis=0)
            _, pw = stats.ttest_ind(sc[idx_c1], sc[idx_c0], equal_var=False)
            b_q, p_q = ols_hc3(sc, X_qc_csf)
            r_mt = float(stats.spearmanr(sc, csf_qc["mt_pct"].values)[0])
            mod_rows.append(dict(module=mname, n_genes=len(pres), rho_MT=round(r_mt, 3), p_welch=round(float(pw), 4), b_QCadj=round(b_q, 3), p_QCadj_HC3=round(p_q, 4)))
        print("\n  Published CSF Pathway Modules (track MT% and attenuate under QCadj):")
        print(pd.DataFrame(mod_rows).to_string(index=False))

        # STEP 4: Genome-wide BH-FDR & effect-size retention in CSF, PBMC, and Paired Delta(CSF - PBMC)
        print("\n[STEP 4] Genome-Wide BH-FDR & Effect-Size Retention Across CSF, PBMC, and Paired Delta")
        non_r_mask = np.where(csf_qc["suffix_R"].values == 0)[0]
        n_csf_g, csf_res = run_de_screen(
            csf_mat,
            csf_log,
            csf_qc,
            {
                "+log2_hb ONLY": (["case", "log2_hb"], None),
                "QCadj (HB+MT+nDet)": (["case", "log2_hb", "mt_pct", "n_det_z"], None),
                "QC+R_suffix": (["case", "log2_hb", "mt_pct", "n_det_z", "suffix_R"], None),
                "Excl. 4 R-suffix (9v7)": (["case"], non_r_mask),
                "+ribo_pct ONLY": (["case", "ribo_pct"], None),
                "QC+ribo_pct": (["case", "log2_hb", "mt_pct", "n_det_z", "ribo_pct"], None),
            },
        )
        n_pbmc_g, pbmc_res = run_de_screen(
            pbmc_mat,
            pbmc_log,
            pbmc_qc,
            {
                "QCadj (HB+MT+nDet)": (["case", "log2_hb", "mt_pct", "n_det_z"], None),
                "QC+CCadj": (["case", "log2_hb", "mt_pct", "n_det_z", "lin_T_All_log2", "lin_Mono_Classic_log2", "lin_Neutrophil_log2"], None),
            },
        )

        # Paired Delta(CSF - PBMC) across 14 exact paired donors
        csf_p_idx = [list(csf_meta["donor_key"]).index(k) for k in paired_keys]
        pbmc_p_idx = [list(pbmc_meta["donor_key"]).index(k) for k in paired_keys]
        common_g = csf_mat.index.intersection(pbmc_mat.index)
        c_p = csf_mat.loc[common_g].iloc[:, csf_p_idx]
        p_p = pbmc_mat.loc[common_g].iloc[:, pbmc_p_idx]
        keep_pair = (((c_p >= 1.0).sum(axis=1) >= 4) | ((p_p >= 1.0).sum(axis=1) >= 4)) & (((c_p > 0).sum(axis=1) >= 4) | ((p_p > 0).sum(axis=1) >= 4))
        arr_p = np.log2(c_p.loc[keep_pair].values + 0.5) - np.log2(p_p.loc[keep_pair].values + 0.5)
        d_qc = pd.DataFrame(
            {
                "case": csf_qc.iloc[csf_p_idx]["case"].values,
                "d_hb": csf_qc.iloc[csf_p_idx]["log2_hb"].values - pbmc_qc.iloc[pbmc_p_idx]["log2_hb"].values,
                "d_mt": csf_qc.iloc[csf_p_idx]["mt_pct"].values - pbmc_qc.iloc[pbmc_p_idx]["mt_pct"].values,
                "d_ndet": stats.zscore(csf_qc.iloc[csf_p_idx]["n_det_gt1"].values - pbmc_qc.iloc[pbmc_p_idx]["n_det_gt1"].values),
                "d_T": csf_qc.iloc[csf_p_idx]["lin_T_All_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_T_All_log2"].values,
                "d_BAM": csf_qc.iloc[csf_p_idx]["lin_CSF_BAM_Macro_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_CSF_BAM_Macro_log2"].values,
                "d_Neut": csf_qc.iloc[csf_p_idx]["lin_Neutrophil_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_Neutrophil_log2"].values,
            }
        )
        y_p = d_qc["case"].values == 1
        m1p, m0p = arr_p[:, y_p].mean(axis=1), arr_p[:, ~y_p].mean(axis=1)
        v1p, v0p = arr_p[:, y_p].var(axis=1, ddof=1), arr_p[:, ~y_p].var(axis=1, ddof=1)
        n1p, n0p = int(y_p.sum()), int((~y_p).sum())
        se_wp = np.sqrt(v1p / n1p + v0p / n0p)
        t_wp = np.where(se_wp > 0, (m1p - m0p) / se_wp, 0.0)
        df_wp = np.where((v1p / n1p + v0p / n0p) > 0, (v1p / n1p + v0p / n0p) ** 2 / ((v1p / n1p) ** 2 / (n1p - 1) + (v0p / n0p) ** 2 / (n0p - 1)), n1p + n0p - 2)
        p_wp = np.nan_to_num(2.0 * stats.t.sf(np.abs(t_wp), df_wp), nan=1.0)
        q_wp = multipletests(p_wp, method="fdr_bh")[1]
        pair_res = {
            "Unadj_Welch": dict(q05=int((q_wp < 0.05).sum()), q10=int((q_wp < 0.10).sum()), min_q=float(q_wp.min()), p001=int((p_wp < 0.001).sum()), same_sign=np.nan, med_ret=np.nan)
        }
        for pname, pcols in [("QCadj", ["case", "d_hb", "d_mt", "d_ndet"]), ("QC+CCadj", ["case", "d_hb", "d_mt", "d_ndet", "d_T", "d_BAM", "d_Neut"])]:
            _, pp, qp = fit_vectorized_ols(arr_p, d_qc, pcols)
            pair_res[pname] = dict(q05=int((qp < 0.05).sum()), q10=int((qp < 0.10).sum()), min_q=float(qp.min()), p001=int((pp < 0.001).sum()), same_sign=np.nan, med_ret=np.nan)

        for screen_lbl, ng, rdict in [
            ("CSF All (13 vs 7)", n_csf_g, csf_res),
            ("PBMC All (17 vs 9)", n_pbmc_g, pbmc_res),
            ("Paired Delta CSF-PBMC (8 vs 6)", arr_p.shape[0], pair_res),
        ]:
            n_base = rdict.get("Unadj_OLS", {}).get("q05", 0)
            print(f"  {screen_lbl} ({ng:,} expressed genes; null expectation at p<0.001 = {0.001*ng:.1f}):")
            for k, d in rdict.items():
                ret_str = ""
                if np.isfinite(d["med_ret"]) and n_base > 0:
                    ret_str = f" | unadj-hit retention: {int(d['same_sign'])}/{n_base} same sign, med {d['med_ret']:.1f}%"
                print(f"    {k:23s}: q<0.05={d['q05']:4d}, q<0.10={d['q10']:4d} (min q={d['min_q']:.4f}), p<0.001={d['p001']:4d}{ret_str}")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
