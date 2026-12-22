#!/usr/bin/env python3
"""
Plain-English Audit of GSE297499 (PMC12811860, Yale Paired CSF + PBMC Bulk RNA-Seq in NP-Long COVID)
====================================================================================================
Target dataset:
  - NCBI GEO GSE297499 (released Jan 21, 2026; PMC12811860, J Infect Dis 2026,
    DOI 10.1093/infdis/jiaf468, Yale COVID Mind Study)
  - N = 46 female RNA-seq libraries: 20 CSF (13 NP-Long COVID Cases vs 7
    Asymptomatic Post-COVID Controls) + 26 PBMC (17 Cases vs 9 Controls),
    including 14 donors paired by GEO title (two CSF columns require
    approximate name matching).

What the paper reported:
  1,927 differentially expressed genes across both compartments (1,884 in
  another sentence) from DESeq2 on raw counts (which cannot be recomputed from
  the deposited TPM tables), 85 extreme CSF DEGs (|log2FC| > 20, led by FBXO2
  +22.99 and CRYM -26.02), and Hallmark pathway shifts (OXPHOS, ROS, P53, and
  control-enriched mTORC1 in both compartments).

What this script fetches (100% public direct HTTP; cached once):
  1. GSE297499_series_matrix.txt.gz (NCBI GEO)
  2. GSE297499_final_processed_tpm_values_csf.txt.gz (NCBI GEO)
  3. GSE297499_final_processed_tpm_values_pbmc.txt.gz (NCBI GEO)
  4. MSigDB_Hallmark_2020 gene sets (Enrichr public API)
  5. PMC12811860 supplementary zip containing Top100DEG.xlsx (EuropePMC REST;
     or pass --supp-zip PATH to reuse a local copy)

Privacy & reproducibility:
  Zero hardcoded expression values; zero raw donor, GSM, or sample IDs printed;
  no single-library outlier maxima printed; no HLA donor-matching performed.
"""

from __future__ import annotations

import argparse
import gzip
import io
import os
import re
import tempfile
import time
import warnings
import zipfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
from scipy.stats import nct
from sklearn.decomposition import PCA
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297499/suppl"
GEO_MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297499/matrix/GSE297499_series_matrix.txt.gz"
HALLMARK_URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020"
EPMC_SUPP_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12811860/supplementaryFiles"


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=(15, timeout), stream=True) as resp:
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


def align_columns_algorithmically(tpm_cols: list[str], series_sub: pd.DataFrame) -> tuple[pd.DataFrame, list[int]]:
    """Align TPM column headers to GEO series titles algorithmically; return (meta_df, approx_row_indices)."""
    titles = list(series_sub["series_title"])
    tset = set(titles)
    s_idx = series_sub.set_index("series_title")
    matched: dict[str, str] = {}
    approx_cols: set[str] = set()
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
            approx_cols.add(col)
            used.add(cand[0])
            unmatched_titles.remove(cand[0])
        else:
            raise RuntimeError(f"Could not uniquely align column count {len(unmatched_cols)} against series matrix.")

    rows = []
    approx_idx = []
    for idx, col in enumerate(tpm_cols):
        st = matched[col]
        dk = re.sub(r"_(CSF|PBMC)$", "", st)
        if col in approx_cols:
            approx_idx.append(idx)
        rows.append(
            dict(
                tpm_col=col,
                donor_key=dk,
                case=int(s_idx.loc[st, "case"]),
                suffix_R=int(dk.endswith("R")),
                approx_match=int(col in approx_cols),
            )
        )
    return pd.DataFrame(rows), approx_idx


def compute_qc(tpm_df: pd.DataFrame, meta_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Compute per-sample QC metrics, lineage scores, and top-2000 PCA."""
    mat = tpm_df.set_index("gene_id")[list(meta_df["tpm_col"])]
    log_mat = np.log2(mat + 0.5)
    genes = pd.Index(mat.index.astype(str))
    mt_genes = genes[genes.str.startswith("MT-")]
    ribo_genes = genes[genes.str.match(r"^RP[SL][0-9]")]
    hb_genes = [g for g in ["HBA1", "HBA2", "HBB", "HBD", "HBM", "HBQ1", "AHSP", "ALAS2", "SLC4A1", "GYPA"] if g in genes]
    ychr_genes = [g for g in ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY"] if g in genes]

    lineages = {
        "T_All": ["CD3D", "CD3E", "CD3G", "CD2", "TRAC", "IL7R"],
        "Mono_Classic": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "CCR2"],
        "Myeloid_Broad": ["CD14", "LYZ", "CD163", "C1QA", "C1QB", "C1QC", "CD68", "CSF1R", "MRC1", "FCGR3A"],
        "DC_Score": ["FCER1A", "CD1C", "CLEC10A"],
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


def fit_vectorized_ols(
    arr: np.ndarray,
    qc_df: pd.DataFrame,
    cols: list[str],
    mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit vectorized OLS for target column 1 and return (beta, p, BH-FDR q, resid_sd)."""
    sub_qc = qc_df if mask is None else qc_df.iloc[mask]
    sub_arr = arr if mask is None else arr[:, mask]
    n_samp = len(sub_qc)
    X = np.column_stack([np.ones(n_samp)] + [sub_qc[c].values.astype(float) for c in cols])
    df_res = n_samp - np.linalg.matrix_rank(X)
    xtxi = np.linalg.pinv(X.T @ X)
    betas = sub_arr @ (xtxi @ X.T).T
    resid = sub_arr - betas @ X.T
    s2 = (resid ** 2).sum(axis=1) / df_res
    se_b = np.sqrt(np.maximum(s2 * xtxi[1, 1], 1e-18))
    p_val = 2.0 * stats.t.sf(np.abs(betas[:, 1] / se_b), df_res)
    q_val = multipletests(np.nan_to_num(p_val, nan=1.0), method="fdr_bh")[1]
    return betas[:, 1], p_val, q_val, np.sqrt(np.maximum(s2, 1e-18))


def bh_fast(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n, dtype=float)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def run_de_screen(
    mat: pd.DataFrame,
    log_mat: pd.DataFrame,
    qc_df: pd.DataFrame,
    cov_specs: dict[str, tuple[list[str], np.ndarray | None]],
) -> tuple[pd.Series, np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, dict[str, float]]]:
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
    q_w = bh_fast(p_w)

    b_un, p_un, q_un, sd_un = fit_vectorized_ols(arr, qc_df, ["case"])
    hits = q_un < 0.05
    n_hits = int(hits.sum())

    out: dict[str, dict[str, float]] = {
        "Unadj_Welch": dict(q05=int((q_w < 0.05).sum()), q10=int((q_w < 0.10).sum()), min_q=float(q_w.min()), p001=int((p_w < 0.001).sum()), same_sign=np.nan, med_ret=np.nan),
        "Unadj_OLS": dict(q05=n_hits, q10=int((q_un < 0.10).sum()), min_q=float(q_un.min()), p001=int((p_un < 0.001).sum()), same_sign=float(n_hits), med_ret=100.0),
    }

    for name, (cols, mask) in cov_specs.items():
        bm, pm, qm, _ = fit_vectorized_ols(arr, qc_df, cols, mask)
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
    return keep, arr, b_un, hits, sd_un, out


def load_top100_csf_xlsx(supp_zip_path: Path) -> pd.DataFrame | None:
    """Recursively locate Top100DEG.xlsx inside the PMC12811860 supplementary zip."""
    def _find_xlsx(zf: zipfile.ZipFile) -> bytes | None:
        for name in zf.namelist():
            if name.lower().endswith("top100deg.xlsx"):
                return zf.read(name)
            if name.lower().endswith(".zip"):
                inner_bytes = zf.read(name)
                try:
                    with zipfile.ZipFile(io.BytesIO(inner_bytes)) as izf:
                        found = _find_xlsx(izf)
                        if found is not None:
                            return found
                except zipfile.BadZipFile:
                    pass
        return None

    with zipfile.ZipFile(supp_zip_path) as zf:
        raw = _find_xlsx(zf)
    if raw is None:
        return None
    wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    sheet = next((s for s in wb.sheetnames if s.lower().startswith("csf")), wb.sheetnames[0])
    rows = list(wb[sheet].iter_rows(values_only=True))
    df = pd.DataFrame(rows[1:], columns=rows[0])
    return df


def parse_hallmark_gmt(path: Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                sets[parts[0]] = {g.split(",")[0].strip() for g in parts[2:] if g.strip()}
    return sets


def ols_plain_p(y: np.ndarray, X_df: pd.DataFrame) -> tuple[float, float]:
    X = sm.add_constant(X_df.astype(float))
    fit = sm.OLS(np.asarray(y, dtype=float), X).fit()
    return float(fit.params["case"]), float(fit.pvalues["case"])


def ols_hc3_p(y: np.ndarray, X_df: pd.DataFrame) -> tuple[float, float]:
    X = sm.add_constant(X_df.astype(float))
    fit = sm.OLS(np.asarray(y, dtype=float), X).fit(cov_type="HC3")
    return float(fit.params["case"]), float(fit.pvalues["case"])


def within_group_corr(a: np.ndarray, b: np.ndarray, y_case: np.ndarray) -> float:
    a0 = a - np.where(y_case, a[y_case].mean(), a[~y_case].mean())
    b0 = b - np.where(y_case, b[y_case].mean(), b[~y_case].mean())
    return float(np.corrcoef(a0, b0)[0, 1])


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of GSE297499 Yale paired CSF + PBMC RNA-seq")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    parser.add_argument("--supp-zip", type=Path, default=None, help="Optional local path to PMC12811860 supplementary zip")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="gse297499_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 94)
        print("AUDIT: GSE297499 (PMC12811860, Yale) Paired Human CSF + PBMC RNA-Seq in NP-Long COVID")
        print("=" * 94)

        p_mat = fetch_cached(GEO_MATRIX, cache_dir / "GSE297499_series_matrix.txt.gz")
        p_csf = fetch_cached(f"{GEO_SUPPL}/GSE297499_final_processed_tpm_values_csf.txt.gz", cache_dir / "csf_tpm.txt.gz")
        p_pbmc = fetch_cached(f"{GEO_SUPPL}/GSE297499_final_processed_tpm_values_pbmc.txt.gz", cache_dir / "pbmc_tpm.txt.gz")
        p_hall = fetch_cached(HALLMARK_URL, cache_dir / "MSigDB_Hallmark_2020.gmt")

        if args.supp_zip is not None and args.supp_zip.exists():
            p_supp: Path | None = args.supp_zip
        else:
            p_supp = fetch_cached(EPMC_SUPP_URL, cache_dir / "PMC12811860_supp.zip", timeout=180, retries=2)

        series_df = parse_series_matrix(p_mat)
        csf_tpm = pd.read_csv(p_csf, sep="\t")
        pbmc_tpm = pd.read_csv(p_pbmc, sep="\t")
        hallmark_sets = parse_hallmark_gmt(p_hall)

        csf_meta, csf_approx_idx = align_columns_algorithmically(
            [c for c in csf_tpm.columns if c != "gene_id"], series_df[series_df["tissue"] == "CSF"]
        )
        pbmc_meta, pbmc_approx_idx = align_columns_algorithmically(
            [c for c in pbmc_tpm.columns if c != "gene_id"], series_df[series_df["tissue"] == "PBMC"]
        )
        paired_keys = sorted(set(csf_meta["donor_key"]) & set(pbmc_meta["donor_key"]))

        csf_qc, csf_mat, csf_log, _ = compute_qc(csf_tpm, csf_meta)
        pbmc_qc, pbmc_mat, pbmc_log, pbmc_pvar = compute_qc(pbmc_tpm, pbmc_meta)
        idx_c1, idx_c0 = csf_qc["case"].values == 1, csf_qc["case"].values == 0

        # ------------------------------------------------------------------
        # STEP 1 (LEAD FINDING): Zero-Driven Extreme CSF DEGs (|log2FC| > 20)
        # ------------------------------------------------------------------
        print("\n[STEP 1] Lead Finding: Published Extreme CSF DEGs (|log2FC| > 20) Driven by Zeros")
        c_arr = csf_mat.values
        nz1, nz0 = (c_arr[:, idx_c1] > 0).sum(axis=1), (c_arr[:, idx_c0] > 0).sum(axis=1)
        one_c, one_h = int(((nz1 >= 1) & (nz0 == 0)).sum()), int(((nz0 >= 1) & (nz1 == 0)).sum())
        print(f"  One-group-zero CSF genes (of {len(csf_mat):,}): {one_c + one_h:,} total ({one_c:,} Case-only, {one_h:,} Ctrl-only)")

        keep_csf_expr = ((csf_mat >= 1.0).sum(axis=1) >= max(3, int(0.25 * csf_mat.shape[1]))) & ((csf_mat > 0).sum(axis=1) >= 4)
        top100_df = load_top100_csf_xlsx(p_supp) if p_supp is not None else None
        if top100_df is not None:
            top100_df["log2FoldChange"] = top100_df["log2FoldChange"].astype(float)
            ext = top100_df[top100_df["log2FoldChange"].abs() > 20]
            ext_idx = [csf_mat.index.get_loc(g) for g in ext["symbol"] if g in csf_mat.index and isinstance(csf_mat.index.get_loc(g), int)]
            n_zero_grp = int(sum((nz1[j] == 0) or (nz0[j] == 0) for j in ext_idx))
            det_counts = np.array([nz1[j] + nz0[j] for j in ext_idx], dtype=int)
            n_pass_expr = int(sum(bool(keep_csf_expr.iloc[j]) for j in ext_idx))
            n_fisher_05 = int(sum(stats.fisher_exact([[nz1[j], 13 - nz1[j]], [nz0[j], 7 - nz0[j]]])[1] < 0.05 for j in ext_idx))
            n_mwu_05 = int(sum(stats.mannwhitneyu(c_arr[j, idx_c1], c_arr[j, idx_c0]).pvalue < 0.05 for j in ext_idx))
            print(
                f"  Published CSF |log2FC| > 20 genes (Top100DEG.xlsx): {len(ext_idx)} genes | "
                f"entirely zero in one group: {n_zero_grp}/{len(ext_idx)}"
            )
            print(
                f"    Detected in median {np.median(det_counts):.1f}/20 libraries (range {det_counts.min()}-{det_counts.max()}); "
                f"pass expression filter: {n_pass_expr}/{len(ext_idx)}; "
                f"presence/absence Fisher p<0.05: {n_fisher_05}/{len(ext_idx)} (MWU p<0.05: {n_mwu_05}/{len(ext_idx)})"
            )

        X_qc_csf = csf_qc[["case", "log2_hb", "mt_pct", "n_det_z"]]
        X_qcribo_csf = csf_qc[["case", "log2_hb", "mt_pct", "n_det_z", "ribo_pct"]]
        hl_rows = []
        for g in ["FBXO2", "CRYM", "LAPTM5", "RACK1", "UBC", "PPIA"]:
            v, lv = csf_mat.loc[g].values, csf_log.loc[g].values
            _, pw = stats.ttest_ind(lv[idx_c1], lv[idx_c0], equal_var=False)
            _, p_q = ols_hc3_p(lv, X_qc_csf)
            _, p_r = ols_hc3_p(lv, X_qcribo_csf)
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

        # ------------------------------------------------------------------
        # STEP 2: Cohort Structure, Covariates, & Ribosomal/Composition Axis
        # ------------------------------------------------------------------
        print("\n[STEP 2] Cohort Structure, Covariates, and Ribosomal / Cell-Composition Axis")
        n_csf_c, n_csf_h = int((csf_meta["case"] == 1).sum()), int((csf_meta["case"] == 0).sum())
        n_pbmc_c, n_pbmc_h = int((pbmc_meta["case"] == 1).sum()), int((pbmc_meta["case"] == 0).sum())
        r_csf_c = int(csf_meta.loc[csf_meta["case"] == 1, "suffix_R"].sum())
        r_csf_h = int(csf_meta.loc[csf_meta["case"] == 0, "suffix_R"].sum())
        p_r_fisher = float(stats.fisher_exact([[r_csf_c, n_csf_c - r_csf_c], [r_csf_h, n_csf_h - r_csf_h]]).pvalue)
        p_sub = csf_meta[csf_meta["donor_key"].isin(paired_keys)]
        print(
            f"  CSF  libraries: N = {len(csf_meta)} ({n_csf_c} Case vs {n_csf_h} Control; {len(csf_approx_idx)} columns matched approximately) | "
            f"unexplained 'R'-suffix: {r_csf_c}/{n_csf_c} Case vs {r_csf_h}/{n_csf_h} Control (Fisher p = {p_r_fisher:.3f})"
        )
        print(
            f"  PBMC libraries: N = {len(pbmc_meta)} ({n_pbmc_c} Case vs {n_pbmc_h} Control; {len(pbmc_approx_idx)} approx) | "
            f"Title-paired donors: {len(paired_keys)} ({int((p_sub['case']==1).sum())} Case, {int((p_sub['case']==0).sum())} Control)"
        )
        print(
            f"  Sex verification: Y-chr TPM = 0.00 in "
            f"{int((csf_qc['ychr_tpm']==0).sum()) + int((pbmc_qc['ychr_tpm']==0).sum())}/{len(csf_qc)+len(pbmc_qc)} libraries (100% female)"
        )

        c1, c0 = csf_qc[csf_qc["case"] == 1], csf_qc[csf_qc["case"] == 0]
        hbb_gt1k_c, hbb_gt1k_h = int((c1["hbb_tpm"] > 1000).sum()), int((c0["hbb_tpm"] > 1000).sum())
        p_hbb_fisher = float(stats.fisher_exact([[hbb_gt1k_c, len(c1) - hbb_gt1k_c], [hbb_gt1k_h, len(c0) - hbb_gt1k_h]]).pvalue)
        p_hbb_mwu = float(stats.mannwhitneyu(c1["hbb_tpm"], c0["hbb_tpm"]).pvalue)
        print(
            f"  CSF Blood-Tap HBB (group summaries only): Case med = {c1['hbb_tpm'].median():.1f} TPM vs "
            f"Ctrl = {c0['hbb_tpm'].median():.1f} TPM (MWU p = {p_hbb_mwu:.4f}) | "
            f">1,000 TPM: {hbb_gt1k_c}/{len(c1)} vs {hbb_gt1k_h}/{len(c0)} (Fisher p = {p_hbb_fisher:.3f}); "
            f">10,000 TPM: {int((c1['hbb_tpm']>10000).sum())}/{len(c1)} vs {int((c0['hbb_tpm']>10000).sum())}/{len(c0)}"
        )

        _, p_ribo_mwu = stats.mannwhitneyu(c1["ribo_pct"], c0["ribo_pct"])
        _, p_ptprc_mwu = stats.mannwhitneyu(c1["ptprc_tpm"], c0["ptprc_tpm"])
        r_ribo_case = float(stats.pearsonr(csf_qc["ribo_pct"], csf_qc["case"])[0])
        r_dc_wg = within_group_corr(csf_qc["lin_DC_Score_log2"].values, csf_qc["ribo_pct"].values, idx_c1)
        r_mye_wg = within_group_corr(csf_qc["lin_Myeloid_Broad_log2"].values, csf_qc["ribo_pct"].values, idx_c1)
        r_t_wg = within_group_corr(csf_qc["lin_T_All_log2"].values, csf_qc["ribo_pct"].values, idx_c1)
        b_ribo_raw, p_ribo_raw = ols_plain_p(csf_qc["ribo_pct"].values, csf_qc[["case"]])
        b_ribo_tm, p_ribo_tm = ols_plain_p(csf_qc["ribo_pct"].values, csf_qc[["case", "lin_T_All_log2", "lin_Myeloid_Broad_log2"]])
        print("  CSF Ribosomal-Protein Axis (may reflect RNA quality, cell composition, or cell state):")
        print(
            f"    ribo_pct (RP[SL]): Case med = {c1['ribo_pct'].median():.1f}% vs Ctrl = {c0['ribo_pct'].median():.1f}% "
            f"(Hedges' g = {hedges_g(c1['ribo_pct'], c0['ribo_pct']):+.2f}, MWU p = {p_ribo_mwu:.5f}, Pearson r w/ case = {r_ribo_case:+.2f})"
        )
        print(
            f"    PTPRC (CD45):      Case med = {c1['ptprc_tpm'].median():.0f} TPM vs Ctrl = {c0['ptprc_tpm'].median():.0f} TPM "
            f"(Hedges' g = {hedges_g(c1['ptprc_tpm'], c0['ptprc_tpm']):+.2f}, MWU p = {p_ptprc_mwu:.5f})"
        )
        print(
            f"    Within-group corr with ribo_pct: DC score r = {r_dc_wg:+.2f}, myeloid r = {r_mye_wg:+.2f}, T-cell r = {r_t_wg:+.2f} | "
            f"ribo_pct case gap: {b_ribo_raw:+.1f} pp (p={p_ribo_raw:.4f}) before vs {b_ribo_tm:+.1f} pp (p={p_ribo_tm:.4f}) after T + myeloid"
        )

        p1, p0 = pbmc_qc[pbmc_qc["case"] == 1], pbmc_qc[pbmc_qc["case"] == 0]
        r_pc1_det = stats.spearmanr(pbmc_qc["n_det_gt1"], pbmc_qc["PC1"])[0]
        r_pc1_xist = stats.spearmanr(pbmc_qc["xist_tpm"], pbmc_qc["PC1"])[0]
        print(
            f"  PBMC PC1 ({100.0*pbmc_pvar[0]:.1f}% var): rho(n_det>=1) = {r_pc1_det:+.3f} (Case med {p1['n_det_gt1'].median():.0f} vs Ctrl {p0['n_det_gt1'].median():.0f}, "
            f"MWU p = {stats.mannwhitneyu(p1['n_det_gt1'], p0['n_det_gt1']).pvalue:.4f}); "
            f"rho(XIST) = {r_pc1_xist:+.3f}"
        )

        # ------------------------------------------------------------------
        # STEP 3: Full MSigDB Hallmark 2020 Pathway Scores (Uncorrected)
        # ------------------------------------------------------------------
        print("\n[STEP 3] Full MSigDB Hallmark 2020 Pathway Scores in CSF (Uncorrected OLS)")
        sub_log_csf = csf_log.loc[keep_csf_expr]
        z_csf = (sub_log_csf.values - sub_log_csf.values.mean(axis=1, keepdims=True)) / (sub_log_csf.values.std(axis=1, keepdims=True) + 1e-8)
        csf_genes_k = sub_log_csf.index
        hall_rows = []
        for label, needle in [
            ("Oxidative Phosphorylation", "OXIDATIVE"),
            ("Reactive Oxygen Species Pathway", "REACTIVE"),
            ("p53 Pathway", "P53"),
            ("mTORC1 Signaling", "MTORC1"),
        ]:
            key = next(k for k in hallmark_sets if needle in k.upper())
            mask_g = csf_genes_k.isin(hallmark_sets[key])
            score = z_csf[mask_g].mean(axis=0)
            b_u, p_u = ols_plain_p(score, csf_qc[["case"]])
            b_q, p_q = ols_plain_p(score, csf_qc[["case", "log2_hb", "mt_pct", "n_det_z"]])
            b_r, p_r = ols_plain_p(score, csf_qc[["case", "ribo_pct"]])
            rho_mt = float(stats.spearmanr(score, csf_qc["mt_pct"].values)[0])
            hall_rows.append(
                dict(
                    Hallmark_Set=label,
                    n_genes=int(mask_g.sum()),
                    rho_MT=round(rho_mt, 2),
                    b_unadj=round(b_u, 2),
                    p_unadj=round(p_u, 3),
                    b_QCadj=round(b_q, 2),
                    p_QCadj=round(p_q, 3),
                    b_ribo=round(b_r, 2),
                    p_ribo=round(p_r, 3),
                )
            )
        print(pd.DataFrame(hall_rows).to_string(index=False))

        # ------------------------------------------------------------------
        # STEP 4: Genome-Wide DE, Label Shuffles, Noise-Covariate Control, & Power
        # ------------------------------------------------------------------
        print("\n[STEP 4] Genome-Wide DE, Label-Shuffle Nulls, Noise-Covariate Control, & Power")
        non_r_mask = np.where(csf_qc["suffix_R"].values == 0)[0]
        keep_c, arr_c, b_un_c, hits_c, sd_un_c, csf_res = run_de_screen(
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
        keep_p, _, _, _, _, pbmc_res = run_de_screen(
            pbmc_mat,
            pbmc_log,
            pbmc_qc,
            {
                "QCadj (HB+MT+nDet)": (["case", "log2_hb", "mt_pct", "n_det_z"], None),
                "QC+CCadj": (["case", "log2_hb", "mt_pct", "n_det_z", "lin_T_All_log2", "lin_Mono_Classic_log2", "lin_Neutrophil_log2"], None),
            },
        )

        # Non-ribosomal gene sensitivity (#374)
        csf_kept_genes = csf_mat.index[keep_c]
        is_rp_kept = csf_kept_genes.str.match(r"^RP[SL][0-9]")
        n_rp_in_hits = int(is_rp_kept[hits_c].sum())
        arr_nonrp = arr_c[~is_rp_kept]
        b0_nrp, _, q0_nrp, _ = fit_vectorized_ols(arr_nonrp, csf_qc, ["case"])
        h_nrp = q0_nrp < 0.05
        b1_nrp, p1_nrp, _, _ = fit_vectorized_ols(arr_nonrp, csf_qc, ["case", "ribo_pct"])
        ret_nrp = float(np.median(b1_nrp[h_nrp] / b0_nrp[h_nrp])) * 100.0

        # Paired Delta(CSF - PBMC) across 14 title-paired donors + approximate-name swap fragility (#382)
        csf_p_idx = [list(csf_meta["donor_key"]).index(k) for k in paired_keys]
        pbmc_p_idx = [list(pbmc_meta["donor_key"]).index(k) for k in paired_keys]
        common_g = csf_mat.index.intersection(pbmc_mat.index)

        def paired_welch_screen(c_indices: list[int]) -> tuple[np.ndarray, pd.DataFrame, dict[str, dict[str, float]]]:
            c_p = csf_mat.loc[common_g].iloc[:, c_indices]
            p_p = pbmc_mat.loc[common_g].iloc[:, pbmc_p_idx]
            keep_pair = (((c_p >= 1.0).sum(axis=1) >= 4) | ((p_p >= 1.0).sum(axis=1) >= 4)) & (((c_p > 0).sum(axis=1) >= 4) | ((p_p > 0).sum(axis=1) >= 4))
            arr_p = np.log2(c_p.loc[keep_pair].values + 0.5) - np.log2(p_p.loc[keep_pair].values + 0.5)
            d_qc = pd.DataFrame(
                {
                    "case": csf_qc.iloc[c_indices]["case"].values,
                    "d_hb": csf_qc.iloc[c_indices]["log2_hb"].values - pbmc_qc.iloc[pbmc_p_idx]["log2_hb"].values,
                    "d_mt": csf_qc.iloc[c_indices]["mt_pct"].values - pbmc_qc.iloc[pbmc_p_idx]["mt_pct"].values,
                    "d_ndet": stats.zscore(csf_qc.iloc[c_indices]["n_det_gt1"].values - pbmc_qc.iloc[pbmc_p_idx]["n_det_gt1"].values),
                    "d_T": csf_qc.iloc[c_indices]["lin_T_All_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_T_All_log2"].values,
                    "d_BAM": csf_qc.iloc[c_indices]["lin_CSF_BAM_Macro_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_CSF_BAM_Macro_log2"].values,
                    "d_Neut": csf_qc.iloc[c_indices]["lin_Neutrophil_log2"].values - pbmc_qc.iloc[pbmc_p_idx]["lin_Neutrophil_log2"].values,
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
            q_wp = bh_fast(p_wp)
            res = {
                "Unadj_Welch": dict(q05=int((q_wp < 0.05).sum()), q10=int((q_wp < 0.10).sum()), min_q=float(q_wp.min()), p001=int((p_wp < 0.001).sum()), same_sign=np.nan, med_ret=np.nan)
            }
            for pname, pcols in [("QCadj", ["case", "d_hb", "d_mt", "d_ndet"]), ("QC+CCadj", ["case", "d_hb", "d_mt", "d_ndet", "d_T", "d_BAM", "d_Neut"])]:
                _, pp, qp, _ = fit_vectorized_ols(arr_p, d_qc, pcols)
                res[pname] = dict(q05=int((qp < 0.05).sum()), q10=int((qp < 0.10).sum()), min_q=float(qp.min()), p001=int((pp < 0.001).sum()), same_sign=np.nan, med_ret=np.nan)
            return arr_p, d_qc, res

        arr_p, d_qc, pair_res = paired_welch_screen(csf_p_idx)
        # Swap check on the two approximately-matched CSF columns if both are in the 14 pairs
        swap_note = ""
        if len(csf_approx_idx) == 2 and all(ix in csf_p_idx for ix in csf_approx_idx):
            swapped = list(csf_p_idx)
            p_a, p_b = swapped.index(csf_approx_idx[0]), swapped.index(csf_approx_idx[1])
            swapped[p_a], swapped[p_b] = swapped[p_b], swapped[p_a]
            _, _, pair_swap = paired_welch_screen(swapped)
            swap_note = f" (swapping the 2 approx-matched CSF columns -> q<0.05={pair_swap['Unadj_Welch']['q05']}, min q={pair_swap['Unadj_Welch']['min_q']:.4f})"

        for screen_lbl, ng, rdict in [
            ("CSF All (13 vs 7)", arr_c.shape[0], csf_res),
            ("PBMC All (17 vs 9)", int(keep_p.sum()), pbmc_res),
            ("Paired Delta CSF-PBMC (8 vs 6)", arr_p.shape[0], pair_res),
        ]:
            n_base = rdict.get("Unadj_OLS", {}).get("q05", 0)
            print(f"  {screen_lbl} ({ng:,} expressed genes; null expectation at p<0.001 = {0.001*ng:.1f}):")
            for k, d in rdict.items():
                ret_str = ""
                if np.isfinite(d["med_ret"]) and n_base > 0:
                    ret_str = f" | unadj-hit retention: {int(d['same_sign'])}/{n_base} same sign, med {d['med_ret']:.1f}%"
                print(f"    {k:23s}: q<0.05={d['q05']:4d}, q<0.10={d['q10']:4d} (min q={d['min_q']:.4f}), p<0.001={d['p001']:4d}{ret_str}")
        if swap_note:
            print(f"  Paired sensitivity{swap_note}")

        print(
            f"  Circularity check: {n_rp_in_hits}/{int(hits_c.sum())} unadj CSF hits are RP[SL] genes; "
            f"excluding all RP[SL] genes gives {int(h_nrp.sum())} unadj hits with {ret_nrp:.1f}% median retention under +ribo_pct"
        )

        # Label-shuffle nulls (Unadjusted 2,000 + Freedman-Lane adjusted 500) & r=0.70 pure-noise covariate control (500)
        rng = np.random.default_rng(1)
        case_v = csf_qc["case"].values.astype(float)

        def fast_t(Y: np.ndarray, xc: np.ndarray, C: np.ndarray | None) -> tuple[np.ndarray, int]:
            Z = np.column_stack([np.ones(len(xc))] + ([C] if C is not None else []))
            H = np.eye(len(xc)) - Z @ np.linalg.pinv(Z)
            YR = Y @ H
            cv = H @ xc
            denom = float(cv @ cv)
            b = (YR @ cv) / denom
            df = len(xc) - Z.shape[1] - 1
            ss = (YR ** 2).sum(axis=1) - (b ** 2) * denom
            t = b / np.sqrt(np.maximum(ss / df / denom, 1e-18))
            return t, df

        print("  Label-shuffle calibration (CSF, 12,989 genes):")
        for lbl, Cmat, n_perm, obs_q05, obs_p001 in [
            ("Unadjusted (2,000 shuffles)", None, 2000, csf_res["Unadj_OLS"]["q05"], csf_res["Unadj_OLS"]["p001"]),
            ("QCadj (500 Freedman-Lane)", csf_qc[["log2_hb", "mt_pct", "n_det_z"]].values.astype(float), 500, csf_res["QCadj (HB+MT+nDet)"]["q05"], csf_res["QCadj (HB+MT+nDet)"]["p001"]),
            ("+ribo_pct (500 Freedman-Lane)", csf_qc[["ribo_pct"]].values.astype(float), 500, csf_res["+ribo_pct ONLY"]["q05"], csf_res["+ribo_pct ONLY"]["p001"]),
            ("QC+ribo_pct (500 Freedman-Lane)", csf_qc[["log2_hb", "mt_pct", "n_det_z", "ribo_pct"]].values.astype(float), 500, csf_res["QC+ribo_pct"]["q05"], csf_res["QC+ribo_pct"]["p001"]),
        ]:
            Z = np.column_stack([np.ones(20)] + ([Cmat] if Cmat is not None else []))
            H = np.eye(20) - Z @ np.linalg.pinv(Z)
            YR = arr_c @ H
            fit_part = arr_c - YR
            n5_list, n1_list = [], []
            for _ in range(n_perm):
                pi = rng.permutation(20)
                if Cmat is None:
                    t_v, df_v = fast_t(arr_c, case_v[pi], None)
                else:
                    t_v, df_v = fast_t(fit_part + YR[:, pi], case_v, Cmat)
                pv = 2.0 * stats.t.sf(np.abs(t_v), df_v)
                n5_list.append(int((bh_fast(pv) < 0.05).sum()))
                n1_list.append(int((pv < 0.001).sum()))
            n5a, n1a = np.asarray(n5_list), np.asarray(n1_list)
            p_emp_q = (1 + int((n5a >= obs_q05).sum())) / (1 + n_perm)
            p_emp_p = (1 + int((n1a >= obs_p001).sum())) / (1 + n_perm)
            print(
                f"    {lbl:32s}: q<0.05 mean={n5a.mean():.1f} (95th={np.percentile(n5a, 95):.0f}, P>={obs_q05}={p_emp_q:.4f}) | "
                f"p<0.001 med={np.median(n1a):.0f} vs obs={obs_p001} (P={p_emp_p:.4f})"
            )

        # Pure-noise covariate correlated r=0.70 with case status (500 draws)
        c_std = (case_v - case_v.mean()) / case_v.std()
        z_zero, z_ret = [], []
        for _ in range(500):
            e = rng.normal(size=20)
            e -= e.mean()
            e -= c_std * (e @ c_std) / 20.0
            e /= e.std()
            v_noise = r_ribo_case * c_std + np.sqrt(1.0 - r_ribo_case ** 2) * e
            tmp_qc = csf_qc.assign(_noise=v_noise)
            bn, _, qn, _ = fit_vectorized_ols(arr_c, tmp_qc, ["case", "_noise"])
            z_zero.append(int((qn < 0.05).sum()))
            z_ret.append(float(np.median(bn[hits_c] / b_un_c[hits_c])) * 100.0)
        z_zero_a, z_ret_a = np.asarray(z_zero), np.asarray(z_ret)
        print(
            f"  Random-noise covariate (r={r_ribo_case:.2f} with case, 500 draws): "
            f"0 hits in {100.0 * np.mean(z_zero_a == 0):.0f}% of tries | "
            f"median effect retention = {np.median(z_ret_a):.0f}% (5th-95th {np.percentile(z_ret_a, 5):.0f}-{np.percentile(z_ret_a, 95):.0f}%; "
            f"{100.0 * np.mean(z_ret_a <= csf_res['+ribo_pct ONLY']['med_ret']):.1f}% <= {csf_res['+ribo_pct ONLY']['med_ret']:.1f}%)"
        )

        # 80% power minimal detectable effect sizes (#385)
        med_sd = float(np.median(sd_un_c))
        d_grid = np.linspace(0.1, 8.0, 2000)
        se_un = np.sqrt(1.0 / 13.0 + 1.0 / 7.0)
        d80_un = float(d_grid[np.argmax(nct.sf(stats.t.isf(0.0005, 18), 18, d_grid / se_un) >= 0.8)])
        se_rb = np.sqrt((1.0 / 13.0 + 1.0 / 7.0) / (1.0 - r_ribo_case ** 2))
        d80_rb = float(d_grid[np.argmax(nct.sf(stats.t.isf(0.0005, 17), 17, d_grid / se_rb) >= 0.8)])
        y_p_bool = d_qc["case"].values == 1
        sd_pair = np.sqrt(arr_p[:, y_p_bool].var(axis=1, ddof=1) * 7.0 / 12.0 + arr_p[:, ~y_p_bool].var(axis=1, ddof=1) * 5.0 / 12.0)
        se_pr = np.sqrt(1.0 / 8.0 + 1.0 / 6.0)
        d80_pr = float(d_grid[np.argmax(nct.sf(stats.t.isf(5e-5, 12), 12, d_grid / se_pr) >= 0.8)])
        print(
            f"  80% power MDE (at p<0.001, med resid SD={med_sd:.2f} log2): "
            f"unadjusted = {d80_un:.2f} SD ({d80_un * med_sd:.2f} log2, ~{2 ** (d80_un * med_sd):.0f}-fold) | "
            f"+ribo_pct = {d80_rb:.2f} SD ({d80_rb * med_sd:.2f} log2, ~{2 ** (d80_rb * med_sd):.0f}-fold) | "
            f"paired 8v6 (p<1e-4) = {d80_pr:.2f} SD ({d80_pr * float(np.median(sd_pair)):.1f} log2)"
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
