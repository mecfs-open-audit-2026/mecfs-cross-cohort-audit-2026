#!/usr/bin/env python3
"""
Standalone public raw-data audit of Gardella, Eweis-LaBolle, Loy, Belcher, Lenz,
Franconi, Scofield, Grimson, Hanson, and De Vlaminck, Proceedings of the
National Academy of Sciences of the United States of America (Aug 19, 2025;
vol. 122, issue 33, e2507345122; DOI 10.1073/pnas.2507345122; PMID 40789036;
PMCID PMC12377778; GEO GSE293840).

Public sources downloaded live:
  - PMC12377778 JATS XML full text
  - NCBI GEO GSE293840 series matrix and raw count matrix (N = 168: 93 ME/CFS,
    75 sedentary healthy controls)
  - Authors' public GitHub repository (aegardella/cfRNA_MECFS):
    ml_outputs_all.tsv, ml_shuffle_outputs_all.tsv, deseq2_res.csv,
    decon_output_scrnaseq.tsv, sample_metadata.tsv, gencode.biotype.name.key.tsv

Verifies directly from the live public files:
  1. Single-split winner's curse on the authors' 1,500-model grid: GLMNETLasso
     averages 0.625 test area under the receiver operating characteristic curve
     (AUROC; median 0.626, SD 0.068) and 58.8% accuracy (vs 55.4% majority
     baseline) across 100 splits; the Abstract's 0.810 AUROC / 76.7% accuracy is
     the single highest split (seed_22_all, +0.185 / +2.73 SD above the mean),
     and the highest 100-split mean across all 15 models is 0.650. Independent
     100x 70/30 cross-validation (CV) on GSE293840 replicates this pattern.
  2. Experimental confounding across collection site, sequencing batch, and
     wet-lab library-prep date: Site x Diagnosis (p = 0.0036), Site x Batch
     (p = 3.5e-7; batch 2024.06.28 holds exclusively Ithaca samples),
     Batch x Diagnosis within Ithaca (p = 0.014), and library-prep date x
     Diagnosis (p = 4.15e-6). Site + Batch alone (zero RNA) reaches 0.656 mean
     AUROC (max 0.825), exceeding every cfRNA model; adding sex, library size,
     and platelet/RBC/mtRNA proxies reaches 0.687 (max 0.831).
  3. Strict Leave-One-Site-Out (LOSO) CV sits near chance (0.482-0.520 macro
     mean, 0.420-0.492 pooled; 0.47-0.59 even with per-site z-scoring).
  4. Differential expression drops from 5,088 unadjusted genes to 0 of 12,658 at
     5% Benjamini-Hochberg false-discovery rate (FDR) after adjusting for
     Site + Batch (min q = 0.085) or Site + Batch + Sex + LibrarySize
     (min q = 0.095; 0 of 436 tested from the 743 published genes). Ithaca vs
     Los Angeles log2 fold changes invert (r = -0.431, 32.4% sign agreement),
     whereas Ithaca vs NYC agrees positively (r = +0.493 on author DEGs).
  5. Fair credit: 2 of 28 BayesPrism cell types (Plasmacytoid dendritic cells
     q = 0.0060, Monocytes-3 q = 0.0273) survive GEO Site + Batch + Sex +
     LibrarySize adjustment (0 of 28 if also adjusting for 20 library-prep
     dates).

Privacy & scope: Summary statistics only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python gardella-2025-pnas-cfrna-classifier/reproduce.py
  OMP_NUM_THREADS=1 python gardella-2025-pnas-cfrna-classifier/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "gardella-2025-pnas-cfrna-classifier"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12377778&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12377778/fullTextXML",
]
GEO_SERIES_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293840/matrix/GSE293840_series_matrix.txt.gz",
]
GEO_COUNTS_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293840/suppl/GSE293840_raw_counts_all.csv.gz",
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE293840&format=file&file=GSE293840_raw_counts_all.csv.gz",
]
GH_BASE = "https://raw.githubusercontent.com/aegardella/cfRNA_MECFS/main/Scripts/Manuscript_files"
GH_FILES = [
    "ml_outputs_all.tsv",
    "ml_shuffle_outputs_all.tsv",
    "deseq2_res.csv",
    "decon_output_scrnaseq.tsv",
    "sample_metadata.tsv",
    "gencode.biotype.name.key.tsv",
]


def peak_memory_mib() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 120
) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                last_err = f"Short payload from {url}"
                continue
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of expected file from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def load_gse293840(cache_dir: Path):
    series_path = download_with_fallback(
        GEO_SERIES_URLS, cache_dir / "GSE293840_series_matrix.txt.gz", binary_magic=b"\x1f\x8b"
    )
    counts_path = download_with_fallback(
        GEO_COUNTS_URLS, cache_dir / "GSE293840_raw_counts_all.csv.gz", binary_magic=b"\x1f\x8b"
    )

    char_rows, desc_rows = [], []
    with gzip.open(series_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([v.strip('"') for v in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!Sample_description"):
                desc_rows.append([v.strip('"') for v in line.rstrip("\n").split("\t")[1:]])

    fields = {}
    for row in char_rows:
        prefix = row[0].split(": ", 1)[0].strip().lower()
        fields[prefix] = [x.split(": ", 1)[1].strip() for x in row]
    col_names = None
    for row in desc_rows:
        if row[0].startswith("Column name in raw_counts_all"):
            col_names = [x.split(": ", 1)[1].strip() for x in row]
    if col_names is None:
        raise RuntimeError("Count column mapping not found in GSE293840 series matrix")

    meta = pd.DataFrame(
        {
            "col_name": col_names,
            "phenotype": fields["phenotype"],
            "site": fields["test site"],
            "batch": fields["batch"],
            "sex": fields["sex"],
        }
    )
    meta["y"] = (meta["phenotype"] == "case").astype(int)
    meta["site_batch"] = meta["site"] + " | " + meta["batch"]

    counts_df = pd.read_csv(counts_path, index_col=0)
    counts_df = counts_df.loc[:, meta["col_name"].values]
    genes = counts_df.index.to_numpy()
    raw_mat = counts_df.to_numpy(dtype=np.float32)
    del counts_df
    return meta, genes, raw_mat


def fast_ols_de(Y_gxs: np.ndarray, X_design: np.ndarray, coef_idx: int = 1):
    n, p = X_design.shape
    df = n - p
    XtX_inv = np.linalg.pinv(X_design.T @ X_design)
    betas = Y_gxs @ (XtX_inv @ X_design.T).T
    resid = Y_gxs - betas @ X_design.T
    s2 = np.sum(resid * resid, axis=1) / df
    se = np.sqrt(np.maximum(s2 * XtX_inv[coef_idx, coef_idx], 1e-30))
    beta = betas[:, coef_idx]
    t_stat = beta / se
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df=df)
    _, q_val, _, _ = multipletests(p_val, method="fdr_bh")
    return beta, se, t_stat, p_val, q_val


def make_design(meta: pd.DataFrame, terms: list[str]) -> np.ndarray:
    cols = [np.ones(len(meta), dtype=np.float64), meta["y"].to_numpy(dtype=np.float64)]
    for term in terms:
        if term in ("site", "batch", "sex", "site_batch", "lib_prep_date"):
            d = pd.get_dummies(meta[term], drop_first=True, dtype=np.float64)
            cols.append(d.to_numpy())
        else:
            v = meta[term].to_numpy(dtype=np.float64)
            v = (v - v.mean()) / (v.std() + 1e-12)
            cols.append(v[:, None])
    return np.column_stack(cols)


def fold_select_features(
    logcpm_train: np.ndarray,
    y_train: np.ndarray,
    logcpm_test: np.ndarray,
    mean_raw_train: np.ndarray,
    p_thresh: float = 0.001,
    min_mean_raw: float = 50.0,
    top_k_fallback: int = 50,
):
    idx_keep = np.where(mean_raw_train > min_mean_raw)[0]
    Xtr_all = logcpm_train[idx_keep, :]
    Xte_all = logcpm_test[idx_keep, :]

    m1 = y_train == 1
    m0 = y_train == 0
    n1, n0 = int(m1.sum()), int(m0.sum())
    mu1 = Xtr_all[:, m1].mean(axis=1)
    mu0 = Xtr_all[:, m0].mean(axis=1)
    v1 = Xtr_all[:, m1].var(axis=1, ddof=1)
    v0 = Xtr_all[:, m0].var(axis=1, ddof=1)
    se = np.sqrt(v1 / n1 + v0 / n0 + 1e-15)
    t_vals = np.abs((mu1 - mu0) / se)
    # Pre-screen on |t| > 2.0 (at df >= 20, p < 0.001 requires |t| > 3.5); exact fallback if < 5 pass
    cand = np.where(t_vals > 2.0)[0]
    if len(cand) >= top_k_fallback:
        v1c, v0c = v1[cand], v0[cand]
        num = (v1c / n1 + v0c / n0) ** 2
        den = ((v1c / n1) ** 2) / (n1 - 1) + ((v0c / n0) ** 2) / (n0 - 1) + 1e-15
        p_cand = 2.0 * stats.t.sf(t_vals[cand], df=num / den)
        sub_sel = np.where(p_cand < p_thresh)[0]
        if len(sub_sel) >= 5:
            sel = cand[sub_sel]
        else:
            sel = cand[np.argsort(p_cand)[:top_k_fallback]]
    else:
        num = (v1 / n1 + v0 / n0) ** 2
        den = ((v1 / n1) ** 2) / (n1 - 1) + ((v0 / n0) ** 2) / (n0 - 1) + 1e-15
        p_vals = 2.0 * stats.t.sf(t_vals, df=num / den)
        sel = np.where(p_vals < p_thresh)[0]
        if len(sel) < 5:
            sel = np.argsort(p_vals)[:top_k_fallback]

    scaler = StandardScaler()
    Xtr = scaler.fit_transform(Xtr_all[sel, :].T)
    Xte = scaler.transform(Xte_all[sel, :].T)
    return Xtr, Xte, len(sel)


_SKL_GE_18 = tuple(int(x) for x in sklearn.__version__.split(".")[:2]) >= (1, 8)


def _make_logreg(model_type: str, c_val: float) -> LogisticRegression:
    solver = "liblinear" if model_type == "l1" else "lbfgs"
    if _SKL_GE_18:
        return LogisticRegression(
            l1_ratio=1.0 if model_type == "l1" else 0.0,
            C=c_val,
            solver=solver,
            max_iter=300,
            random_state=0,
        )
    return LogisticRegression(
        penalty=model_type, C=c_val, solver=solver, max_iter=300, random_state=0
    )


def fit_classifier_inner_cv(Xtr: np.ndarray, y_train: np.ndarray, Xte: np.ndarray, model_type: str = "l1"):
    inner_cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    if model_type in ("l1", "l2"):
        c_grid = [0.05, 0.2, 1.0] if model_type == "l1" else [0.02, 0.1, 0.5]
        best_c, best_auc = 0.1, -1.0
        for c in c_grid:
            aucs = []
            for itr, iva in inner_cv.split(Xtr, y_train):
                clf = _make_logreg(model_type, c)
                clf.fit(Xtr[itr], y_train[itr])
                aucs.append(roc_auc_score(y_train[iva], clf.predict_proba(Xtr[iva])[:, 1]))
            if np.mean(aucs) > best_auc:
                best_auc = float(np.mean(aucs))
                best_c = c
        clf = _make_logreg(model_type, best_c)
        clf.fit(Xtr, y_train)
        prob = clf.predict_proba(Xte)[:, 1]
        return prob, (prob >= 0.5).astype(int)
    if model_type == "svm":
        clf = LinearSVC(C=0.05, max_iter=1500, random_state=0, dual="auto")
        clf.fit(Xtr, y_train)
        score = clf.decision_function(Xte)
        return score, (score >= 0.0).astype(int)
    if model_type == "rf":
        clf = RandomForestClassifier(
            n_estimators=100, max_depth=5, min_samples_leaf=3, random_state=0, n_jobs=1
        )
        clf.fit(Xtr, y_train)
        prob = clf.predict_proba(Xte)[:, 1]
        return prob, (prob >= 0.5).astype(int)
    raise ValueError(f"Unsupported model type: {model_type}")


def eval_metadata_cv(X_df: pd.DataFrame, y: np.ndarray, splits: list):
    aucs, accs = [], []
    arr = X_df.to_numpy(dtype=np.float64)
    for tr, te in splits:
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(arr[tr])
        Xte = scaler.transform(arr[te])
        clf = LogisticRegression(C=1.0, max_iter=1000, random_state=0)
        clf.fit(Xtr, y[tr])
        prob = clf.predict_proba(Xte)[:, 1]
        aucs.append(roc_auc_score(y[te], prob))
        accs.append(accuracy_score(y[te], (prob >= 0.5).astype(int)))
    return {
        "mean_auc": float(np.mean(aucs)),
        "median_auc": float(np.median(aucs)),
        "sd_auc": float(np.std(aucs, ddof=1)),
        "max_auc": float(np.max(aucs)),
        "mean_acc": float(np.mean(accs)),
    }


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit of Gardella et al. (2025, PNAS) cfRNA ME/CFS classifier.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify PMC XML bibliographic metadata
    xml_path = download_with_fallback(XML_URLS, cache_dir / "PMC12377778.xml")
    xml_root = ET.parse(xml_path).getroot()
    doi = xml_root.findtext(".//article-meta/article-id[@pub-id-type='doi']", "")
    pmid = xml_root.findtext(".//article-meta/article-id[@pub-id-type='pmid']", "")

    # 2. Download public GEO + author GitHub files
    meta, genes, raw_mat = load_gse293840(cache_dir)
    gh_paths = {}
    for fname in GH_FILES:
        gh_paths[fname] = download_with_fallback([f"{GH_BASE}/{fname}"], cache_dir / fname)

    n_genes, n_samples = raw_mat.shape
    n_case = int((meta["y"] == 1).sum())
    n_ctrl = int((meta["y"] == 0).sum())
    n_fem = int((meta["sex"] == "female").sum())
    n_male = int((meta["sex"] == "male").sum())

    print("=== Gardella et al. (2025, PNAS) cfRNA ME/CFS Classifier Audit ===")
    print(f"Paper: PMC12377778 | PMID {pmid} | DOI {doi}")
    print(f"Cohort (GSE293840): N = {n_samples} ({n_case} ME/CFS, {n_ctrl} controls; {n_fem} female, {n_male} male)")
    print(f"Raw count matrix: {n_genes:,} genes x {n_samples} samples")
    print("No small counts or range ends are printed.\n")

    # 3. Gene annotation & technical/composition proxies
    gkey = pd.read_csv(gh_paths["gencode.biotype.name.key.tsv"], sep="\t").set_index("gene_id")
    gname = gkey.reindex(genes)["gene_name"].fillna("").to_numpy()
    lib_size = raw_mat.sum(axis=0).astype(np.float64)
    meta["log_lib"] = np.log2(lib_size + 1.0)

    platelet_markers = {
        "PPBP", "PF4", "TUBB1", "GP9", "ITGA2B", "TREML1", "NRGN",
        "SPARC", "SDPR", "CAVIN2", "MPIG6B", "CLU", "MYL9", "HIST1H2AC",
    }
    rbc_markers = {"HBA1", "HBA2", "HBB", "HBD", "ALAS2", "SLC4A1", "GYPA", "CA1"}
    is_plt = np.fromiter((x in platelet_markers for x in gname), dtype=bool, count=len(gname))
    is_rbc = np.fromiter((x in rbc_markers for x in gname), dtype=bool, count=len(gname))
    is_mt = np.fromiter((str(x).startswith("MT-") for x in gname), dtype=bool, count=len(gname))

    meta["platelet_frac"] = raw_mat[is_plt, :].sum(axis=0) / np.maximum(lib_size, 1.0)
    meta["rbc_frac"] = raw_mat[is_rbc, :].sum(axis=0) / np.maximum(lib_size, 1.0)
    meta["mt_frac"] = raw_mat[is_mt, :].sum(axis=0) / np.maximum(lib_size, 1.0)
    meta["log_platelet"] = np.log2(meta["platelet_frac"] * 1e6 + 1.0)
    meta["log_rbc"] = np.log2(meta["rbc_frac"] * 1e6 + 1.0)
    meta["log_mt"] = np.log2(meta["mt_frac"] * 1e6 + 1.0)

    # 4. Confounding audit (Site, Sequencing Batch, Library-Prep Date, Proxies)
    ct_site = pd.crosstab(meta["site"], meta["phenotype"])
    chi2_site, p_site, _, _ = stats.chi2_contingency(ct_site)
    ct_sb = pd.crosstab(meta["site"], meta["batch"])
    chi2_sb, p_sb, _, _ = stats.chi2_contingency(ct_sb)
    ith = meta[meta["site"] == "Ithaca, NY"]
    ct_ith_b = pd.crosstab(ith["batch"], ith["phenotype"])
    chi2_ib, p_ib, _, _ = stats.chi2_contingency(ct_ith_b)

    la_ith = meta[meta["site"].isin(["Los Angeles, CA", "Ithaca, NY"])]
    la_vs_ith_tbl = pd.crosstab(la_ith["site"], la_ith["phenotype"]).loc[
        ["Los Angeles, CA", "Ithaca, NY"], ["case", "control"]
    ]
    or_la_ith, p_la_ith = stats.fisher_exact(la_vs_ith_tbl)

    smeta_gh = pd.read_csv(gh_paths["sample_metadata.tsv"], sep="\t")
    smeta_gh["key"] = smeta_gh["sample_id_0"].astype(str).str.replace(
        r"_0*(\d+)$", lambda m: "_" + m.group(1), regex=True
    )
    meta_lpd = meta.merge(
        smeta_gh[["key", "lib_prep_date"]], left_on="col_name", right_on="key", how="inner"
    )
    ct_lpd = pd.crosstab(meta_lpd["lib_prep_date"], meta_lpd["phenotype"])
    chi2_lpd, p_lpd, dof_lpd, _ = stats.chi2_contingency(ct_lpd)
    pure_mask = (ct_lpd["case"] == 0) | (ct_lpd["control"] == 0)
    n_pure_days = int(pure_mask.sum())
    n_pure_samples = int(ct_lpd.loc[pure_mask].sum().sum())

    kw_lib_b = stats.kruskal(*[g["log_lib"].values for _, g in meta.groupby("batch")])[1]
    mw_lib_ith = stats.mannwhitneyu(ith.loc[ith["y"] == 1, "log_lib"], ith.loc[ith["y"] == 0, "log_lib"])[1]
    kw_rbc_s = stats.kruskal(*[g["rbc_frac"].values for _, g in meta.groupby("site")])[1]
    kw_rbc_b = stats.kruskal(*[g["rbc_frac"].values for _, g in meta.groupby("batch")])[1]
    kw_plt_s = stats.kruskal(*[g["platelet_frac"].values for _, g in meta.groupby("site")])[1]
    kw_plt_b = stats.kruskal(*[g["platelet_frac"].values for _, g in meta.groupby("batch")])[1]

    print("1. Experimental Confounding (GSE293840 & sample_metadata.tsv)")
    for s_name in ["Ithaca, NY", "New York City, NY", "Los Angeles, CA"]:
        nc = int(ct_site.loc[s_name, "case"])
        nk = int(ct_site.loc[s_name, "control"])
        tot = nc + nk
        print(f"   Site {s_name}: n = {tot} ({nc} cases, {nk} controls; {100.0 * nc / tot:.1f}% cases)")
    print(f"   Site x Diagnosis: chi2 = {chi2_site:.2f}, p = {p_site:.4f} (LA vs Ithaca OR = {or_la_ith:.2f}, Fisher p = {p_la_ith:.4f})")
    print(f"   Site x Sequencing Batch: chi2 = {chi2_sb:.2f}, p = {p_sb:.2e} (batch 2024.06.28 holds exclusively Ithaca samples, n = {int(ct_sb.loc['Ithaca, NY', '2024.06.28'])})")
    ith_rates = [
        f"{b}: {int(ct_ith_b.loc[b, 'case'])}/{int(ct_ith_b.loc[b].sum())} ({100.0 * ct_ith_b.loc[b, 'case'] / ct_ith_b.loc[b].sum():.1f}%)"
        for b in sorted(ct_ith_b.index)
    ]
    print(f"   Batch x Diagnosis within Ithaca (n = {len(ith)}): chi2 = {chi2_ib:.2f}, p = {p_ib:.4f} | " + "; ".join(ith_rates))
    print(f"   Library-prep date ({len(ct_lpd)} dates) x Diagnosis: chi2 = {chi2_lpd:.2f}, df = {dof_lpd}, p = {p_lpd:.2e}; {n_pure_days} of {len(ct_lpd)} dates ({n_pure_samples} of {n_samples} samples, {100.0 * n_pure_samples / n_samples:.1f}%) contain only one group")
    print(f"   Technical shifts: library size by batch p = {kw_lib_b:.2e} (within-Ithaca case vs ctrl p = {mw_lib_ith:.4f}); RBC fraction by site p = {kw_rbc_s:.2e}, batch p = {kw_rbc_b:.2e}; platelet fraction by site p = {kw_plt_s:.4f}, batch p = {kw_plt_b:.4f}\n")

    # 5. Audit authors' 1,500-model grid (ml_outputs_all.tsv & ml_shuffle_outputs_all.tsv)
    ml_all = pd.read_csv(gh_paths["ml_outputs_all.tsv"], sep="\t")
    sh_all = pd.read_csv(gh_paths["ml_shuffle_outputs_all.tsv"], sep="\t")
    ml_test = ml_all[ml_all["method"] == "test"]
    sh_test = sh_all[sh_all["method"] == "test"]
    lasso_t = ml_test[ml_test["model"] == "GLMNETLasso"]
    lasso_s22_test = lasso_t[lasso_t["split"] == "seed_22_all"].iloc[0]
    lasso_s22_val = ml_all[
        (ml_all["model"] == "GLMNETLasso") & (ml_all["split"] == "seed_22_all") & (ml_all["method"] == "val")
    ].iloc[0]
    by_model = ml_test.groupby("model")["auc"].mean()
    maj_acc = max(n_case, n_ctrl) / n_samples
    wc_gap = float(lasso_t["auc"].max() - lasso_t["auc"].mean())
    wc_z = wc_gap / float(lasso_t["auc"].std(ddof=1))
    second_best = float(lasso_t["auc"].nlargest(2).iloc[1])
    sh_lasso = sh_test[sh_test["model"] == "GLMNETLasso"]

    print("2. Authors' Public 1,500-Model Grid (ml_outputs_all.tsv)")
    print(f"   Completed test runs: {len(ml_test)} across {ml_test['model'].nunique()} models")
    print(f"   GLMNETLasso (100 splits): mean test AUROC = {lasso_t['auc'].mean():.3f} (median {lasso_t['auc'].median():.3f}, SD {lasso_t['auc'].std(ddof=1):.3f}, IQR {lasso_t['auc'].quantile(0.25):.3f}-{lasso_t['auc'].quantile(0.75):.3f})")
    print(f"   GLMNETLasso mean test accuracy = {100.0 * lasso_t['Accuracy'].mean():.1f}% (majority baseline = {100.0 * maj_acc:.1f}%)")
    print(f"   Headline seed_22_all: test AUROC = {lasso_s22_test['auc']:.3f}, accuracy = {100.0 * lasso_s22_test['Accuracy']:.1f}% (+{wc_gap:.3f} / +{wc_z:.2f} SD above mean; 2nd best = {second_best:.3f}; val row AUROC = {lasso_s22_val['auc']:.3f}, acc = {100.0 * lasso_s22_val['Accuracy']:.1f}%)")
    print(f"   Best 100-split mean across all 15 models: {by_model.idxmax()} = {by_model.max():.3f} (range across 15 models: {by_model.min():.3f}-{by_model.max():.3f})")
    print(f"   Shuffled GLMNETLasso (ml_shuffle_outputs_all.tsv): mean test AUROC = {sh_lasso['auc'].mean():.3f} (max {sh_lasso['auc'].max():.3f}), mean test accuracy = {100.0 * sh_lasso['Accuracy'].mean():.1f}%\n")

    # 6. Prepare filtered log2(CPM+1) expression matrix matching authors' DESeq2 gene universe
    deseq_author = pd.read_csv(gh_paths["deseq2_res.csv"], index_col=0)
    author_univ = set(deseq_author.index)
    keep_univ = np.fromiter((g in author_univ for g in genes), dtype=bool, count=len(genes))
    raw_filt = raw_mat[keep_univ, :]
    genes_filt = genes[keep_univ]
    lib_filt = raw_filt.sum(axis=0, dtype=np.float64)
    logcpm = np.log2((raw_filt / np.maximum(lib_filt[None, :], 1.0)) * 1e6 + 1.0).astype(np.float32)

    # 7. Independent leakage-free 100x 70/30 stratified CV + Metadata-only models
    # Pre-drop genes whose total cohort count cannot reach mean_raw_train > 50 in any split (>= 60 train samples)
    cv_cand = raw_filt.sum(axis=1) > (50.0 * 50.0)
    raw_cv = np.ascontiguousarray(raw_filt[cv_cand, :])
    logcpm_cv = np.ascontiguousarray(logcpm[cv_cand, :])

    y = meta["y"].to_numpy()
    splits_pheno = list(StratifiedShuffleSplit(n_splits=100, test_size=0.30, random_state=2025).split(np.zeros(n_samples), y))
    strat_ps = meta["phenotype"] + "_" + meta["site"]
    splits_ps = list(StratifiedShuffleSplit(n_splits=100, test_size=0.30, random_state=2025).split(np.zeros(n_samples), strat_ps))

    cv_res = {}
    for mtype in ["l1", "l2", "rf"]:
        cv_res[mtype] = {"aucs": [], "accs": []}
    for tr, te in splits_pheno:
        mr = raw_cv[:, tr].mean(axis=1)
        Xtr, Xte, _ = fold_select_features(logcpm_cv[:, tr], y[tr], logcpm_cv[:, te], mr)
        for mtype in ["l1", "l2", "rf"]:
            sc, pr = fit_classifier_inner_cv(Xtr, y[tr], Xte, model_type=mtype)
            cv_res[mtype]["aucs"].append(roc_auc_score(y[te], sc))
            cv_res[mtype]["accs"].append(accuracy_score(y[te], pr))

    # Also phenotype+site stratified L1 & RF check
    ps_res = {"l1": [], "rf": []}
    for tr, te in splits_ps:
        mr = raw_cv[:, tr].mean(axis=1)
        Xtr, Xte, _ = fold_select_features(logcpm_cv[:, tr], y[tr], logcpm_cv[:, te], mr)
        for mtype in ["l1", "rf"]:
            sc, _ = fit_classifier_inner_cv(Xtr, y[tr], Xte, model_type=mtype)
            ps_res[mtype].append(roc_auc_score(y[te], sc))

    # Metadata & technical proxies (zero RNA) on the exact same 100 splits
    X_site = pd.get_dummies(meta["site"], drop_first=False, dtype=float)
    X_batch = pd.get_dummies(meta["batch"], drop_first=False, dtype=float)
    X_sex = pd.get_dummies(meta["sex"], drop_first=True, dtype=float)
    X_tech = meta[["log_lib", "log_platelet", "log_rbc", "log_mt"]].copy()

    m_site = eval_metadata_cv(X_site, y, splits_pheno)
    m_sb = eval_metadata_cv(pd.concat([X_site, X_batch], axis=1), y, splits_pheno)
    m_tech = eval_metadata_cv(X_tech, y, splits_pheno)
    m_full = eval_metadata_cv(pd.concat([X_site, X_batch, X_sex, X_tech], axis=1), y, splits_pheno)

    # Permutation check (20 splits) verifying signed vs folded AUROC
    rng_perm = np.random.default_rng(12345)
    perm_signed = []
    for tr, te in splits_pheno[:20]:
        yp = rng_perm.permutation(y)
        mr = raw_cv[:, tr].mean(axis=1)
        Xtr, Xte, _ = fold_select_features(logcpm_cv[:, tr], yp[tr], logcpm_cv[:, te], mr)
        sc, _ = fit_classifier_inner_cv(Xtr, yp[tr], Xte, model_type="l1")
        perm_signed.append(roc_auc_score(yp[te], sc))
    perm_folded = [max(a, 1.0 - a) for a in perm_signed]

    # Within-Ithaca (n=108, 50 splits): Batch alone vs cfRNA L1 vs Batch+Sex+Lib residualized L1
    ith_idx = np.where(meta["site"].values == "Ithaca, NY")[0]
    y_ith = y[ith_idx]
    splits_ith = list(StratifiedShuffleSplit(n_splits=50, test_size=0.30, random_state=2025).split(np.zeros(len(ith_idx)), y_ith))
    ith_batch_only = eval_metadata_cv(pd.get_dummies(meta.iloc[ith_idx]["batch"], drop_first=False, dtype=float), y_ith, splits_ith)
    Z_ith = np.column_stack([
        np.ones(len(ith_idx)),
        pd.get_dummies(meta.iloc[ith_idx]["batch"], drop_first=True, dtype=float).to_numpy(),
        pd.get_dummies(meta.iloc[ith_idx]["sex"], drop_first=True, dtype=float).to_numpy(),
        meta.iloc[ith_idx]["log_lib"].to_numpy()[:, None],
    ])
    ith_l1, ith_l1_adj = [], []
    logcpm_ith, raw_ith = logcpm_cv[:, ith_idx], raw_cv[:, ith_idx]
    for tr, te in splits_ith:
        mr = raw_ith[:, tr].mean(axis=1)
        Xtr, Xte, _ = fold_select_features(logcpm_ith[:, tr], y_ith[tr], logcpm_ith[:, te], mr)
        sc, _ = fit_classifier_inner_cv(Xtr, y_ith[tr], Xte, "l1")
        ith_l1.append(roc_auc_score(y_ith[te], sc))
        B = logcpm_ith[:, tr] @ np.linalg.pinv(Z_ith[tr]).T
        Rtr = logcpm_ith[:, tr] - B @ Z_ith[tr].T
        Rte = logcpm_ith[:, te] - B @ Z_ith[te].T
        Xtr_a, Xte_a, _ = fold_select_features(Rtr, y_ith[tr], Rte, mr)
        sca, _ = fit_classifier_inner_cv(Xtr_a, y_ith[tr], Xte_a, "l1")
        ith_l1_adj.append(roc_auc_score(y_ith[te], sca))

    print("3. Independent 100x 70/30 CV: cfRNA vs Metadata & Technical Proxies Alone")
    for label, key in [("cfRNA L1 Logistic", "l1"), ("cfRNA L2 Logistic", "l2"), ("cfRNA Random Forest", "rf")]:
        aucs = cv_res[key]["aucs"]
        accs = cv_res[key]["accs"]
        print(f"   {label}: mean AUROC = {np.mean(aucs):.3f} (median {np.median(aucs):.3f}, SD {np.std(aucs, ddof=1):.3f}, max {np.max(aucs):.3f}), acc = {100.0 * np.mean(accs):.1f}%")
    print(f"   Phenotype+Site-stratified cfRNA: L1 mean = {np.mean(ps_res['l1']):.3f} (max {np.max(ps_res['l1']):.3f}); RF mean = {np.mean(ps_res['rf']):.3f} (max {np.max(ps_res['rf']):.3f})")
    print(f"   Metadata Site alone (zero RNA): mean AUROC = {m_site['mean_auc']:.3f} (max {m_site['max_auc']:.3f}), acc = {100.0 * m_site['mean_acc']:.1f}%")
    print(f"   Metadata Site + Batch alone (zero RNA): mean AUROC = {m_sb['mean_auc']:.3f} (median {m_sb['median_auc']:.3f}, max {m_sb['max_auc']:.3f}), acc = {100.0 * m_sb['mean_acc']:.1f}%")
    print(f"   Technical proxies alone (Lib+Plt+RBC+mtRNA): mean AUROC = {m_tech['mean_auc']:.3f} (max {m_tech['max_auc']:.3f}), acc = {100.0 * m_tech['mean_acc']:.1f}%")
    print(f"   Site + Batch + Sex + Tech proxies: mean AUROC = {m_full['mean_auc']:.3f} (median {m_full['median_auc']:.3f}, max {m_full['max_auc']:.3f}), acc = {100.0 * m_full['mean_acc']:.1f}%")
    print(f"   Shuffled L1 check (20 splits): signed mean AUROC = {np.mean(perm_signed):.3f} vs folded max(AUC, 1-AUC) = {np.mean(perm_folded):.3f}")
    print(f"   Within Ithaca (n = {len(ith_idx)}, 50 splits): Batch alone = {ith_batch_only['mean_auc']:.3f} (max {ith_batch_only['max_auc']:.3f}) vs cfRNA L1 = {np.mean(ith_l1):.3f} vs Batch+Sex+Lib residualized L1 = {np.mean(ith_l1_adj):.3f}\n")

    # 8. Strict Leave-One-Site-Out (LOSO), per-site z-scored LOSO, and Leave-One-Batch-Out (LOBO)
    sites = sorted(meta["site"].unique())
    print("4. Strict Leave-One-Site-Out (LOSO) & Leave-One-Batch-Out (LOBO) CV")
    for mtype, label in [("l1", "L1 Logistic"), ("l2", "L2 Logistic"), ("svm", "Linear SVM"), ("rf", "Random Forest")]:
        oof = np.zeros(n_samples, dtype=np.float64)
        site_aucs = {}
        for s in sites:
            te = np.where(meta["site"].values == s)[0]
            tr = np.where(meta["site"].values != s)[0]
            mr = raw_filt[:, tr].mean(axis=1)
            Xtr, Xte, _ = fold_select_features(logcpm[:, tr], y[tr], logcpm[:, te], mr)
            sc, _ = fit_classifier_inner_cv(Xtr, y[tr], Xte, model_type=mtype)
            oof[te] = sc
            site_aucs[s] = float(roc_auc_score(y[te], sc))
        macro_a = float(np.mean(list(site_aucs.values())))
        pooled_a = float(roc_auc_score(y, oof))
        rng_b = np.random.default_rng(777)
        boot = []
        for _ in range(2000):
            bi = rng_b.integers(0, n_samples, size=n_samples)
            if len(np.unique(y[bi])) == 2:
                boot.append(roc_auc_score(y[bi], oof[bi]))
        ci_lo, ci_hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
        print(
            f"   LOSO {label}: Ithaca {site_aucs['Ithaca, NY']:.3f}, LA {site_aucs['Los Angeles, CA']:.3f}, "
            f"NYC {site_aucs['New York City, NY']:.3f} | macro mean = {macro_a:.3f}, pooled = {pooled_a:.3f} (95% CI {ci_lo:.3f}-{ci_hi:.3f})"
        )

    # Per-site z-scored LOSO sensitivity check
    logcpm_z = np.zeros_like(logcpm, dtype=np.float32)
    for s in sites:
        idx = np.where(meta["site"].values == s)[0]
        mu = logcpm[:, idx].mean(axis=1, keepdims=True)
        sd = logcpm[:, idx].std(axis=1, ddof=1, keepdims=True) + 1e-8
        logcpm_z[:, idx] = (logcpm[:, idx] - mu) / sd
    for mtype, label in [("l1", "L1"), ("l2", "L2")]:
        z_aucs = {}
        for s in sites:
            te = np.where(meta["site"].values == s)[0]
            tr = np.where(meta["site"].values != s)[0]
            mr = raw_filt[:, tr].mean(axis=1)
            Xtr, Xte, _ = fold_select_features(logcpm_z[:, tr], y[tr], logcpm_z[:, te], mr)
            sc, _ = fit_classifier_inner_cv(Xtr, y[tr], Xte, model_type=mtype)
            z_aucs[s] = float(roc_auc_score(y[te], sc))
        print(
            f"   Per-site z-scored LOSO {label}: Ithaca {z_aucs['Ithaca, NY']:.3f}, LA {z_aucs['Los Angeles, CA']:.3f}, "
            f"NYC {z_aucs['New York City, NY']:.3f} | macro mean = {np.mean(list(z_aucs.values())):.3f}"
        )

    # LOBO check
    batches = sorted(meta["batch"].unique())
    for mtype, label in [("l1", "L1"), ("l2", "L2")]:
        oof_b = np.zeros(n_samples, dtype=np.float64)
        b_aucs = []
        for b in batches:
            te = np.where(meta["batch"].values == b)[0]
            tr = np.where(meta["batch"].values != b)[0]
            mr = raw_filt[:, tr].mean(axis=1)
            Xtr, Xte, _ = fold_select_features(logcpm[:, tr], y[tr], logcpm[:, te], mr)
            sc, _ = fit_classifier_inner_cv(Xtr, y[tr], Xte, model_type=mtype)
            oof_b[te] = sc
            b_aucs.append(float(roc_auc_score(y[te], sc)))
        print(f"   LOBO {label}: macro mean = {np.mean(b_aucs):.3f}, pooled = {roc_auc_score(y, oof_b):.3f}")
    print()

    # 9. Differential Expression & Cross-Site Concordance
    expr_mask_10 = raw_filt.mean(axis=1) >= 10.0
    Y10 = logcpm[expr_mask_10, :].astype(np.float64)
    g10 = genes_filt[expr_mask_10]
    m50_in_10 = raw_filt[expr_mask_10, :].mean(axis=1) >= 50.0

    de_models = [
        ("Unadjusted", []),
        ("Site", ["site"]),
        ("Batch", ["batch"]),
        ("Site + Batch", ["site", "batch"]),
        ("Site + Batch + Sex + LibSize", ["site", "batch", "sex", "log_lib"]),
        ("Site*Batch + Sex + LibSize", ["site_batch", "sex", "log_lib"]),
        ("Site + Batch + Sex + LibSize + Platelet", ["site", "batch", "sex", "log_lib", "log_platelet"]),
    ]
    de_store = {}
    print(f"5. Differential Expression ({len(g10):,} expressed genes, mean raw >= 10)")
    for label, terms in de_models:
        b, _, _, p, q = fast_ols_de(Y10, make_design(meta, terms))
        de_store[label] = (b, p, q)
        _, q50, _, _ = multipletests(p[m50_in_10], method="fdr_bh")
        print(
            f"   {label}: {(q < 0.05).sum():,} at 5% FDR (min q = {q.min():.3f}; "
            f"mean>=50: {(q50 < 0.05).sum()} of {int(m50_in_10.sum())}, min q = {q50.min():.3f})"
        )

    author_aligned = deseq_author.reindex(g10)
    valid_a = author_aligned["log2FoldChange"].notna().to_numpy()
    r_auth = stats.pearsonr(de_store["Unadjusted"][0][valid_a], author_aligned.loc[valid_a, "log2FoldChange"])[0]
    author_sig743 = set(
        deseq_author[(deseq_author["padj"] < 0.05) & (deseq_author["log2FoldChange"].abs() > 0.5)].index
    )
    in_sig743 = np.fromiter((g in author_sig743 for g in g10), dtype=bool, count=len(g10))
    q_full = de_store["Site + Batch + Sex + LibSize"][2]
    print(
        f"   Author DESeq2 cross-check: {len(author_sig743)} published DEGs (r = {r_auth:.3f} vs unadj OLS); "
        f"{(q_full[in_sig743] < 0.05).sum()} of {int(in_sig743.sum())} expressed author DEGs pass 5% FDR after Site+Batch+Sex+LibSize"
    )

    # Within-site DE & cross-site concordance
    site_betas_u, site_betas_a = {}, {}
    for s in sites:
        idx_s = np.where(meta["site"].values == s)[0]
        ms = meta.iloc[idx_s].reset_index(drop=True)
        bu, _, _, _, qu = fast_ols_de(Y10[:, idx_s], make_design(ms, []))
        ba, _, _, _, qa = fast_ols_de(Y10[:, idx_s], make_design(ms, ["batch", "sex", "log_lib"]))
        site_betas_u[s], site_betas_a[s] = bu, ba
        if s == "Ithaca, NY":
            print(f"   Within Ithaca (n = {len(idx_s)}): unadjusted {(qu < 0.05).sum():,} -> Batch+Sex+LibSize {(qa < 0.05).sum()} at 5% FDR (min q = {qa.min():.3f})")

    sub_in = meta["site"].isin(["Ithaca, NY", "New York City, NY"]).to_numpy()
    _, _, _, _, q_in = fast_ols_de(
        Y10[:, sub_in], make_design(meta[sub_in].reset_index(drop=True), ["site", "batch", "sex", "log_lib"])
    )
    print(f"   Ithaca + NYC pooled (n = {int(sub_in.sum())}), adj Site+Batch+Sex+LibSize: {(q_in < 0.05).sum()} at 5% FDR (min q = {q_in.min():.3f})")

    def corr_summary(v1, v2):
        pr = stats.pearsonr(v1, v2)[0]
        sr = stats.spearmanr(v1, v2)[0]
        sa = 100.0 * float(np.mean(np.sign(v1) == np.sign(v2)))
        return pr, sr, sa

    r_il_u, _, sa_il_u = corr_summary(site_betas_u["Ithaca, NY"], site_betas_u["Los Angeles, CA"])
    r_il_a, rho_il_a, sa_il_a = corr_summary(site_betas_a["Ithaca, NY"], site_betas_a["Los Angeles, CA"])
    r_il_deg, rho_il_deg, sa_il_deg = corr_summary(site_betas_a["Ithaca, NY"][in_sig743], site_betas_a["Los Angeles, CA"][in_sig743])
    r_in_all, _, sa_in_all = corr_summary(site_betas_a["Ithaca, NY"], site_betas_a["New York City, NY"])
    r_in_deg, p_in_deg = stats.pearsonr(site_betas_a["Ithaca, NY"][in_sig743], site_betas_a["New York City, NY"][in_sig743])
    sa_in_deg = 100.0 * float(np.mean(np.sign(site_betas_a["Ithaca, NY"][in_sig743]) == np.sign(site_betas_a["New York City, NY"][in_sig743])))

    print(f"   Cross-site log2FC Ithaca vs LA (all {len(g10):,} genes): unadj r = {r_il_u:.3f} ({sa_il_u:.1f}% sign), adj r = {r_il_a:.3f}, rho = {rho_il_a:.3f} ({sa_il_a:.1f}% sign)")
    print(f"   Cross-site log2FC Ithaca vs LA ({int(in_sig743.sum())} author DEGs, adj): r = {r_il_deg:.3f}, rho = {rho_il_deg:.3f} ({sa_il_deg:.1f}% sign)")
    print(f"   Cross-site log2FC Ithaca vs NYC (adj): all genes r = {r_in_all:+.3f} ({sa_in_all:.1f}% sign); {int(in_sig743.sum())} author DEGs r = {r_in_deg:+.3f} (p = {p_in_deg:.1e}, {sa_in_deg:.1f}% sign)\n")

    # 10. Fair Credit: BayesPrism Cell-Type Deconvolution (28 cell types)
    decon = pd.read_csv(gh_paths["decon_output_scrnaseq.tsv"], sep="\t")
    decon["key"] = decon.iloc[:, 0].astype(str).str.replace(
        r"_0*(\d+)$", lambda m: "_" + m.group(1), regex=True
    )
    mdec = meta_lpd.merge(decon, on="key", how="inner")
    cell_cols = [c for c in decon.columns if c not in (decon.columns[0], "key") and pd.api.types.is_numeric_dtype(decon[c])]
    Y_dec = mdec[cell_cols].to_numpy(dtype=np.float64).T

    _, _, _, p_da, q_da = fast_ols_de(Y_dec, make_design(mdec, ["site", "batch", "sex", "log_lib"]))
    _, _, _, p_dlpd, q_dlpd = fast_ols_de(Y_dec, make_design(mdec, ["site", "batch", "sex", "log_lib", "lib_prep_date"]))

    print(f"6. BayesPrism Deconvolution Sensitivity ({len(cell_cols)} cell types)")
    print(f"   Adjusted for Site + Batch (3 pools) + Sex + LibSize: {(q_da < 0.05).sum()} of {len(cell_cols)} pass 5% FDR")
    for idx in np.argsort(p_da)[:6]:
        print(f"     {cell_cols[idx]}: p = {p_da[idx]:.5f}, q = {q_da[idx]:.4f}")
    print(f"   Also adjusting for 20 library-prep dates: {(q_dlpd < 0.05).sum()} of {len(cell_cols)} pass 5% FDR (min q = {q_dlpd.min():.4f})")

    mde_nom = TTestIndPower().solve_power(effect_size=None, nobs1=n_case, alpha=0.05, power=0.80, ratio=n_ctrl / n_case)
    mde_bonf = TTestIndPower().solve_power(effect_size=None, nobs1=n_case, alpha=0.05 / len(g10), power=0.80, ratio=n_ctrl / n_case)
    print(f"\nPower (93 vs 75, two-sided 80% power): nominal MDE80 = {mde_nom:.2f} SD; Bonferroni ({len(g10):,} genes) MDE80 = {mde_bonf:.2f} SD")
    print(f"Runtime: {time.perf_counter() - t0:.1f} s | Peak memory: {peak_memory_mib():.1f} MiB")


if __name__ == "__main__":
    main()
