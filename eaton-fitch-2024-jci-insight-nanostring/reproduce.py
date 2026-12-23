#!/usr/bin/env python3
"""
Standalone public GEO and XML audit of Eaton-Fitch, Rudd, Er, Hool, Herrero,
and Marshall-Gradisnik, JCI Insight (Oct 22, 2024; vol. 9, issue 20, e183810;
DOI 10.1172/jci.insight.183810; PMID 39435656; PMCID PMC11529985; GEO GSE275334).

Public sources downloaded live:
  - PMC11529985 JATS XML full text
  - NCBI GEO GSE275334 series matrix and supplementary Excel files
    (GSE275334_series_matrix.txt.gz, GSE275334_File_1_Normalised.xlsx,
    GSE275334_File_2_GSA.xlsx, GSE275334_File_3_Cell_type.xlsx).

Verifies directly from the live public files:
  1. Asymmetric false-discovery rate (FDR) threshold reporting in File_2_GSA:
     for Long COVID vs controls (Table 3, 29 genes), 0 of 635 expressed genes
     pass 5% Benjamini-Hochberg FDR (min q = 0.0636; all 29 used unadjusted
     p < 0.05 and |FC| >= 1.5), whereas for ME/CFS vs controls (Table 4, 14
     genes), 23 genes pass 5% FDR in Rosalind (14 at |FC| >= 1.5, vs 46
     unadjusted). Also notes the IGHG1 text typo (0.000008 vs 0.000079).
  2. Fresh log2 differential expression on File_1 across 5 methods (Student t,
     Welch t, empirical-Bayes moderated t, OLS + Age + Sex, OLS + Age + Sex +
     QC): 0 of 635 genes pass 5% FDR for LC vs HC or ME vs LC across all 5
     methods, and 0 to 2 pass for ME vs HC (while excluding QC-flagged samples
     raises ME vs HC log2 5% FDR hits to 7-15 and leaves LC vs HC at 0).
  3. Cohort-level NanoString technical QC shifts between ME/CFS and controls:
     housekeepingGeneScalingFactor (median 0.905 vs 1.413, Mann-Whitney
     p = 0.0159) and Binding density (0.675 vs 0.550, p = 0.0275), correlating
     with 188 of 635 (29.6%) genes at p < 0.05 (103 at 5% FDR).
  4. Repeated 5-fold stratified cross-validation (20 repeats): those two QC
     metrics alone classify ME/CFS vs controls at AUROC = 0.707; residualizing
     QC inside each training fold shifts ME vs HC from 0.796 to 0.705, puts
     ME vs LC at chance (0.427), and leaves LC vs HC at 0.764.
  5. Single-gene Treg score verification: File_1 Summary & Annotations confirm
     the highlighted regulatory T-cell (Treg) abundance score derives from 1
     single gene (FOXP3).

Privacy & scope: Cohort-level aggregate checks only. No small counts or range
ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python eaton-fitch-2024-jci-insight-nanostring/reproduce.py
  OMP_NUM_THREADS=1 python eaton-fitch-2024-jci-insight-nanostring/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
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
from scipy.special import digamma, polygamma
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "eaton-fitch-2024-jci-insight-nanostring"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11529985&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11529985/fullTextXML",
]
GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275334"
GEO_FILES = {
    "series_matrix": (f"{GEO_BASE}/matrix/GSE275334_series_matrix.txt.gz", b"\x1f\x8b"),
    "file1": (f"{GEO_BASE}/suppl/GSE275334_File_1_Normalised.xlsx", b"PK"),
    "file2": (f"{GEO_BASE}/suppl/GSE275334_File_2_GSA.xlsx", b"PK"),
    "file3": (f"{GEO_BASE}/suppl/GSE275334_File_3_Cell_type.xlsx", b"PK"),
}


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
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 90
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


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    ok = np.isfinite(p)
    q = np.full_like(p, np.nan)
    if ok.sum() > 0:
        q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def ebayes_moderated_t(x1: np.ndarray, x2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Smyth (2004) empirical-Bayes moderated two-sample t-test (limma-equivalent)."""
    n1, n2 = x1.shape[1], x2.shape[1]
    df = n1 + n2 - 2
    m1 = np.mean(x1, axis=1)
    m2 = np.mean(x2, axis=1)
    lfc = m1 - m2
    s2 = (np.sum((x1 - m1[:, None]) ** 2, axis=1) + np.sum((x2 - m2[:, None]) ** 2, axis=1)) / df
    s2 = np.maximum(s2, 1e-12)

    z = np.log(s2)
    e = z - digamma(df / 2.0) + np.log(df / 2.0)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1) - polygamma(1, df / 2.0))
    if evar <= 0:
        d0 = 1e6
        s0_sq = float(np.exp(emean))
    else:
        lo, hi = 1e-3, 1e4
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if polygamma(1, mid / 2.0) > evar:
                lo = mid
            else:
                hi = mid
        d0 = 0.5 * (lo + hi)
        s0_sq = float(np.exp(emean + digamma(d0 / 2.0) - np.log(d0 / 2.0)))

    s2_post = (d0 * s0_sq + df * s2) / (d0 + df)
    se_mod = np.sqrt(s2_post * (1.0 / n1 + 1.0 / n2))
    p_mod = 2.0 * stats.t.sf(np.abs(lfc / se_mod), df=d0 + df)
    return lfc, p_mod


def parse_series_matrix(gz_path: Path) -> pd.DataFrame:
    titles, ages, sexes = [], [], []
    with gzip.open(gz_path, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
                if vals and vals[0].lower().startswith("age"):
                    ages = [float(v.split(":")[1].strip()) for v in vals]
                elif vals and vals[0].lower().startswith("sex"):
                    sexes = [v.split(":")[1].strip() for v in vals]
    snames = []
    for t in titles:
        m = re.search(r"#(\d+)", t)
        assert m is not None
        num = int(m.group(1))
        if "Healthy" in t:
            snames.append(f"HC{num:02d}")
        elif "Long COVID" in t:
            snames.append(f"LC{num:02d}")
        elif "ME/CFS" in t:
            snames.append(f"ME{num:02d}")
        else:
            snames.append(t)
    return pd.DataFrame(
        {"Sample": snames, "Age": ages, "Sex": sexes, "Group": [s[:2] for s in snames]}
    ).set_index("Sample")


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


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Eaton-Fitch et al. (JCI Insight 2024) NanoString immune-exhaustion audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11529985 XML and GSE275334 GEO supplementary files...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11529985.xml")
    paths = {
        k: download_with_fallback([url], cache / Path(url).name, binary_magic=magic)
        for k, (url, magic) in GEO_FILES.items()
    }

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    meta = parse_series_matrix(paths["series_matrix"])
    xl1 = pd.ExcelFile(paths["file1"])
    norm_df = xl1.parse("Normalised counts")
    qc_df = xl1.parse("Sample QC").set_index("Sample name")
    sample_cols = [c for c in norm_df.columns if re.match(r"^(HC|LC|ME)\d+$", str(c))]
    meta = meta.loc[sample_cols].join(qc_df, how="left")
    expr = norm_df.set_index("Symbol")[sample_cols].astype(float)

    # =========================================================================
    # 1. Cohort Summary & Asymmetric Threshold Audit of File_2_GSA.xlsx
    # =========================================================================
    print("\n=== 1. Cohort Summary & Asymmetric FDR Audit (GSE275334 File_2_GSA) ===")
    assert len(sample_cols) == 47 and len(expr) == 635
    g_counts = meta["Group"].value_counts().to_dict()
    assert g_counts == {"HC": 18, "LC": 15, "ME": 14}
    print(f"  Cohort N = {len(sample_cols)} (18 HC, 14 ME/CFS, 15 LC); {len(expr)} expressed NanoString genes (log2 scale).")
    print("  Group mean +/- SD ages (No small counts or range ends are printed.):")
    for g in ("HC", "ME", "LC"):
        sub = meta[meta["Group"] == g]["Age"]
        print(f"    {g}: {sub.mean():.1f} +/- {sub.std(ddof=1):.1f} yr")

    xl2 = pd.ExcelFile(paths["file2"])
    for sheet, label in (("Gene expression long COVID", "LC vs HC"), ("Gene expression MECFS", "ME/CFS vs HC")):
        df2 = xl2.parse(sheet)
        df2 = df2.rename(columns={df2.columns[0]: "Gene"})
        fc_col, p_col, padj_col = df2.columns[-3], df2.columns[-2], df2.columns[-1]
        for c in (fc_col, p_col, padj_col):
            df2[c] = pd.to_numeric(df2[c], errors="coerce")
        n_fdr05 = int((df2[padj_col] < 0.05).sum())
        n_fdr05_fc = int(((df2[padj_col] < 0.05) & (df2[fc_col].abs() >= math.log2(1.5))).sum())
        n_fdr10 = int((df2[padj_col] < 0.10).sum())
        n_p05_fc = int(((df2[p_col] < 0.05) & (df2[fc_col].abs() >= math.log2(1.5))).sum())
        max_bh_err = float(np.nanmax(np.abs(df2[padj_col].values - bh_fdr(df2[p_col].values))))
        assert max_bh_err < 1e-6
        print(
            f"  File_2 {label:<12}: 5% BH-FDR = {n_fdr05} ({n_fdr05_fc} with |FC| >= 1.5), "
            f"10% FDR = {n_fdr10}, unadjusted p < 0.05 & |FC| >= 1.5 = {n_p05_fc}, "
            f"min padj = {df2[padj_col].min():.4f}"
        )
        if label == "LC vs HC":
            assert n_fdr05 == 0 and n_p05_fc == 29 and abs(df2[padj_col].min() - 0.0636) < 0.0002
        else:
            assert n_fdr05 == 23 and n_fdr05_fc == 14 and n_p05_fc == 46
            ighg1_p = float(df2.loc[df2["Gene"] == "IGHG1", p_col].iloc[0])
            has_typo = "0.000008" in full_text
            assert has_typo and abs(ighg1_p - 0.0000786) < 1e-6
            print(f"  IGHG1 text typo confirmed: text prints P = 0.000008 vs File_2 p = {ighg1_p:.6f}.")

    # =========================================================================
    # 2. Fresh Log2 Differential Expression Across 5 Statistical Methods
    # =========================================================================
    print("\n=== 2. Fresh Log2 Differential Expression (File_1, 635 Genes x 5 Methods) ===")
    for g1, g2 in (("LC", "HC"), ("ME", "HC"), ("ME", "LC")):
        idx1 = meta.index[meta["Group"] == g1].tolist()
        idx2 = meta.index[meta["Group"] == g2].tolist()
        x1, x2 = expr[idx1].values, expr[idx2].values
        sub_s = idx1 + idx2
        sub_m = meta.loc[sub_s]
        y_bin = (sub_m["Group"] == g1).astype(float).values
        age_v = sub_m["Age"].astype(float).values
        sex_v = (sub_m["Sex"] == "Male").astype(float).values
        log_hk = np.log2(sub_m["housekeepingGeneScalingFactor"].astype(float).values)
        bd_v = sub_m["Binding density"].astype(float).values

        _, p_stu = stats.ttest_ind(x1, x2, axis=1, equal_var=True)
        _, p_wel = stats.ttest_ind(x1, x2, axis=1, equal_var=False)
        _, p_eb = ebayes_moderated_t(x1, x2)

        y_all = expr[sub_s].values
        p_ols = {}
        for name, mat in (
            ("OLS_Age_Sex", np.column_stack([np.ones(len(y_bin)), y_bin, age_v, sex_v])),
            ("OLS_Age_Sex_QC", np.column_stack([np.ones(len(y_bin)), y_bin, age_v, sex_v, log_hk, bd_v])),
        ):
            df_r = mat.shape[0] - mat.shape[1]
            xtx_inv = np.linalg.inv(mat.T @ mat)
            b_hat = y_all @ (xtx_inv @ mat.T).T
            s2_r = np.sum((y_all - b_hat @ mat.T) ** 2, axis=1) / df_r
            se_b1 = np.sqrt(s2_r * xtx_inv[1, 1])
            p_ols[name] = 2.0 * stats.t.sf(np.abs(b_hat[:, 1] / np.maximum(se_b1, 1e-12)), df=df_r)

        results = [
            ("Student_t", bh_fdr(p_stu)),
            ("Welch_t", bh_fdr(p_wel)),
            ("eBayes", bh_fdr(p_eb)),
            ("OLS_Age_Sex", bh_fdr(p_ols["OLS_Age_Sex"])),
            ("OLS_Age_Sex_QC", bh_fdr(p_ols["OLS_Age_Sex_QC"])),
        ]
        summary_str = ", ".join(
            f"{m}: {int((q < 0.05).sum())} (q<0.10: {int((q < 0.10).sum())}, min q={float(np.nanmin(q)):.3f})"
            for m, q in results
        )
        print(f"  {g1} vs {g2}: {summary_str}")
        if (g1, g2) in (("LC", "HC"), ("ME", "LC")):
            assert all(int((q < 0.05).sum()) == 0 for _, q in results)

    # Sensitivity excluding NanoString QC-flagged samples (no small excluded counts printed!)
    hk_ok = meta["housekeepingGeneScalingFactor"].astype(float) <= 5.0
    s_me = meta.index[(meta["Group"] == "ME") & hk_ok].tolist()
    s_hc = meta.index[(meta["Group"] == "HC") & hk_ok].tolist()
    s_lc = meta.index[(meta["Group"] == "LC") & hk_ok].tolist()
    _, p_me_s = stats.ttest_ind(expr[s_me].values, expr[s_hc].values, axis=1, equal_var=True)
    _, p_me_w = stats.ttest_ind(expr[s_me].values, expr[s_hc].values, axis=1, equal_var=False)
    _, p_me_e = ebayes_moderated_t(expr[s_me].values, expr[s_hc].values)
    _, p_lc_e = ebayes_moderated_t(expr[s_lc].values, expr[s_hc].values)
    print(
        f"  Sensitivity excluding QC-flagged samples: ME vs HC 5% FDR = "
        f"{int((bh_fdr(p_me_w) < 0.05).sum())} (Welch), {int((bh_fdr(p_me_e) < 0.05).sum())} (eBayes), "
        f"{int((bh_fdr(p_me_s) < 0.05).sum())} (Student); LC vs HC eBayes 5% FDR = {int((bh_fdr(p_lc_e) < 0.05).sum())} "
        f"(min q = {float(bh_fdr(p_lc_e).min()):.3f})."
    )

    # =========================================================================
    # 3. Technical QC Imbalance & Global Gene-QC Coupling
    # =========================================================================
    print("\n=== 3. Cohort-Level Technical QC Imbalance & Global Gene Coupling ===")
    for col in ("housekeepingGeneScalingFactor", "Binding density", "housekeepingGenesAbove50"):
        vals = {g: meta.loc[meta["Group"] == g, col].astype(float).values for g in ("HC", "ME", "LC")}
        _, kw_p = stats.kruskal(vals["HC"], vals["ME"], vals["LC"])
        _, mwu_p = stats.mannwhitneyu(vals["ME"], vals["HC"], alternative="two-sided")
        print(
            f"  {col}: ME median = {np.median(vals['ME']):.3f} (mean {np.mean(vals['ME']):.3f}) vs "
            f"HC median = {np.median(vals['HC']):.3f} (mean {np.mean(vals['HC']):.3f}); "
            f"ME vs HC Mann-Whitney p = {mwu_p:.4f}, Kruskal-Wallis p = {kw_p:.4f}."
        )

    log_hk_all = np.log2(meta["housekeepingGeneScalingFactor"].astype(float).values)
    bd_all = meta["Binding density"].astype(float).values
    p_hk = np.array([stats.pearsonr(expr.values[i], log_hk_all)[1] for i in range(len(expr))])
    p_bd = np.array([stats.pearsonr(expr.values[i], bd_all)[1] for i in range(len(expr))])
    n_hk_p, n_hk_q = int((p_hk < 0.05).sum()), int((bh_fdr(p_hk) < 0.05).sum())
    n_bd_p, n_bd_q = int((p_bd < 0.05).sum()), int((bh_fdr(p_bd) < 0.05).sum())
    assert n_hk_p == 188 and n_hk_q == 103 and n_bd_p == 112 and n_bd_q == 47
    print(f"  Genes correlated with log2(HK scaling): {n_hk_p}/635 ({100.0*n_hk_p/635:.1f}%) at p < 0.05, {n_hk_q}/635 at 5% FDR.")
    print(f"  Genes correlated with Binding density: {n_bd_p}/635 ({100.0*n_bd_p/635:.1f}%) at p < 0.05, {n_bd_q}/635 at 5% FDR.")

    # =========================================================================
    # 4. Repeated 5-Fold Stratified Cross-Validation (20 Repeats)
    # =========================================================================
    print("\n=== 4. Repeated 5-Fold Stratified Cross-Validation (20 Repeats, AUROC) ===")
    for g1, g2 in (("ME", "HC"), ("LC", "HC"), ("ME", "LC")):
        s_ids = meta.index[meta["Group"].isin([g1, g2])].tolist()
        x_mat = expr[s_ids].T.values
        y_vec = (meta.loc[s_ids, "Group"] == g1).astype(int).values
        q_mat = np.column_stack(
            [
                np.log2(meta.loc[s_ids, "housekeepingGeneScalingFactor"].astype(float).values),
                meta.loc[s_ids, "Binding density"].astype(float).values,
            ]
        )
        out_parts = []
        for mode in ("All635", "QC_Only_2Metrics", "All635_QC_Residualized"):
            aucs, baccs = [], []
            for rep in range(20):
                oof_p = np.zeros(len(y_vec))
                oof_c = np.zeros(len(y_vec), dtype=int)
                skf = RepeatedStratifiedKFold(n_splits=5, n_repeats=1, random_state=2026 + rep)
                for tr, te in skf.split(x_mat, y_vec):
                    ytr = y_vec[tr]
                    if mode == "All635":
                        xtr, xte = x_mat[tr], x_mat[te]
                    elif mode == "QC_Only_2Metrics":
                        xtr, xte = q_mat[tr], q_mat[te]
                    else:
                        qtr = np.column_stack([np.ones(len(tr)), q_mat[tr]])
                        qte = np.column_stack([np.ones(len(te)), q_mat[te]])
                        coef = np.linalg.lstsq(qtr, x_mat[tr], rcond=None)[0]
                        xtr = x_mat[tr] - qtr @ coef
                        xte = x_mat[te] - qte @ coef
                    pipe = Pipeline(
                        [("sc", StandardScaler()), ("lr", LogisticRegression(C=0.1, max_iter=1000, solver="lbfgs"))]
                    )
                    pipe.fit(xtr, ytr)
                    oof_p[te] = pipe.predict_proba(xte)[:, 1]
                    oof_c[te] = pipe.predict(xte)
                aucs.append(roc_auc_score(y_vec, oof_p))
                baccs.append(balanced_accuracy_score(y_vec, oof_c))
            out_parts.append(f"{mode} = {np.mean(aucs):.3f} +/- {np.std(aucs, ddof=1):.3f} (BalAcc {np.mean(baccs):.3f})")
        print(f"  {g1} vs {g2}: " + " | ".join(out_parts))

    # =========================================================================
    # 5. Single-Gene Treg Cell-Type Score & Statistical Power
    # =========================================================================
    print("\n=== 5. Cell-Type Signature Gene Counts & Statistical Power ===")
    sum_df = xl1.parse("Summary")
    ct_tbl = sum_df.iloc[3:17, [3, 4]].dropna()
    ct_map = {str(r.iloc[0]).strip(): int(r.iloc[1]) for _, r in ct_tbl.iterrows()}
    ann = xl1.parse("Annotations")
    treg_genes = ann[ann.iloc[:, 1].astype(str).str.strip().eq("Treg")].iloc[:, 0].astype(str).tolist()
    assert ct_map["Treg"] == 1 and treg_genes == ["FOXP3"]
    print(
        f"  File_1 Summary cell-type gene counts: Treg = {ct_map['Treg']} ({', '.join(treg_genes)}), "
        f"Th1 cells = {ct_map['Th1 cells']}, NK cells = {ct_map['NK cells']}, CD8 T cells = {ct_map['CD8 T cells']}."
    )
    print(
        f"  Exact MDE80 (two-sided nominal alpha = 0.05, 80% power): "
        f"ME vs HC (14 vs 18) = {exact_mde80_two_sample(14, 18):.2f} SD, "
        f"LC vs HC (15 vs 18) = {exact_mde80_two_sample(15, 18):.2f} SD, "
        f"ME vs LC (14 vs 15) = {exact_mde80_two_sample(14, 15):.2f} SD."
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()
