#!/usr/bin/env python3
"""
Plain-English Audit of GSE221921 (PMC10873305, Sci Rep 2024) Whole-Blood RNA-Seq in Fibromyalgia
================================================================================================
Target publication & GEO deposit:
  - Mohapatra et al., "Identification of unique genomic signatures in patients with
    fibromyalgia and chronic pain", Scientific Reports (2024),
    DOI: 10.1038/s41598-024-53874-8, PMC10873305, PMID: 38366049.
  - NCBI GEO GSE221921 (N = 189 whole-blood RNA-seq libraries: 96 Fibromyalgia
    vs 93 Controls; 21,374 unique Hugo gene symbols in FPKM).

What the paper reported:
  Whole-blood transcriptomic profiling of "96 fibromyalgia patients and 93 matched
  controls", identifying "3 major fibromyalgia-associated expression signatures"
  and pathway alterations involving CLEAR/lysosomal signaling, RhoGDI, and ECM.

What this script fetches live (100% public NCBI GEO HTTPS FTP; 58 MB workbook):
  - GSE221921_FM_ProcessedData.xlsx
    (contains sheets 'Metadata (Samples)' and 'Values (FPKM)').

What each step tests directly from the deposited workbook (zero hardcoded headline numbers):
  STEP 1 — Sex-balance and expression-inferred sex-chromosome concordance audit:
           quantify the 50.7 percentage-point sex imbalance between FM and
           "matched controls", identify expression-inferred sex discordances
           using Y-linked genes (RPS4Y1, DDX3Y, KDM5D, UTY) vs XIST, and define
           the clean concordant female subset (annotated female with mean Y < 2.0).
  STEP 2 — Sequential sample-order batch drift & pre-analytical QC audit:
           extract numeric sample order internally (never printing any raw
           sample IDs), correlate with diagnosis and library QC metrics
           (detected genes > 1 FPKM, mt_pct, erythroid, platelet, tot_fpkm),
           and test 5-fold CV AUC using sample order alone.
  STEP 3 — Audit of claimed "3 major fibromyalgia-associated expression signatures":
           inspect top principal components and run unsupervised k = 3 clustering
           inside FM patients and inside healthy controls to verify that clusters
           separate library scaling and platelet fraction in both groups.
  STEP 4 — Genome-wide DEG attenuation across all expressed genes (mean FPKM >= 1.0)
           reporting BOTH BH-FDR < 0.05 counts AND median effect-size retention
           (plus p < 0.001 counts) in all N = 189 and clean concordant females
           (M0 -> M1 -> M2 -> M3 and F0 -> F2 -> F3), strict inside-fold
           residualized 5-fold CV AUC, and targeted pathway/gene panel.

Privacy & reproducibility:
  Research use only (no clinical advice). Zero hardcoded headline results; zero
  raw sample or GSM identifiers printed.
"""

from __future__ import annotations

import argparse
import os
import tempfile
import time
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

GEO_XLSX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221921/suppl/"
    "GSE221921_FM_ProcessedData.xlsx"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(url: str, dest: Path, timeout: int = 120, retries: int = 3) -> Path:
    """Download a public NCBI GEO file with 3-attempt exponential backoff."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 17):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def load_gse221921_fast(xlsx_path: Path) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Stream-parse GSE221921_FM_ProcessedData.xlsx via stdlib XML for speed and exactness."""
    with zipfile.ZipFile(xlsx_path) as zf:
        wb_xml = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_xml = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels_xml}
        ns = {
            "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
            "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
        }
        sheet_paths = {}
        for sh in wb_xml.findall(".//m:sheet", ns):
            name = sh.attrib["name"]
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            tgt = rel_map[rid].lstrip("/")
            if not tgt.startswith("xl/"):
                tgt = "xl/" + tgt
            sheet_paths[name] = tgt

        sst: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            for _, el in ET.iterparse(zf.open("xl/sharedStrings.xml"), events=("end",)):
                if el.tag.endswith("}si"):
                    sst.append("".join(t.text or "" for t in el.iter() if t.tag.endswith("}t")))
                    el.clear()

        def read_sheet(path: str) -> list[list]:
            rows: list[list] = []
            cur: list = []
            col_idx = 0
            for _, el in ET.iterparse(zf.open(path), events=("end",)):
                tag = el.tag
                if tag.endswith("}c"):
                    ref = el.attrib.get("r", "")
                    if ref:
                        ci = 0
                        for ch in ref:
                            if ch.isalpha():
                                ci = ci * 26 + (ord(ch.upper()) - 64)
                            else:
                                break
                        ci -= 1
                    else:
                        ci = col_idx
                    while len(cur) < ci:
                        cur.append(None)
                    t_attr = el.attrib.get("t")
                    v_txt = None
                    for child in el:
                        if child.tag.endswith("}v"):
                            v_txt = child.text
                            break
                        if child.tag.endswith("}is"):
                            v_txt = "".join(t.text or "" for t in child.iter() if t.tag.endswith("}t"))
                            break
                    if v_txt is None:
                        cur.append(None)
                    elif t_attr == "s":
                        cur.append(sst[int(v_txt)])
                    elif t_attr in ("str", "inlineStr"):
                        cur.append(v_txt)
                    else:
                        try:
                            cur.append(float(v_txt))
                        except Exception:
                            cur.append(v_txt)
                    col_idx = ci + 1
                elif tag.endswith("}row"):
                    if any(v is not None for v in cur):
                        rows.append(cur)
                    cur = []
                    col_idx = 0
                    el.clear()
            return rows

        meta_rows = read_sheet(sheet_paths["Metadata (Samples)"])
        expr_rows = read_sheet(sheet_paths["Values (FPKM)"])

    meta = pd.DataFrame(meta_rows[1:], columns=meta_rows[0])
    meta = meta[meta["Sample"].notna()].copy()

    hdr = expr_rows[0]
    sample_set = set(meta["Sample"])
    sc_pairs = [(i, c) for i, c in enumerate(hdr) if c in sample_set]
    sc_idxs = [i for i, _ in sc_pairs]
    sc_names = [c for _, c in sc_pairs]
    sym_idx = hdr.index("Hugo_Gene_Symbol")

    meta = meta.set_index("Sample").loc[sc_names].reset_index()
    meta["is_fm"] = meta["Etiology"].astype(str).str.upper().str.contains("FIBRO|FM").astype(int)
    meta["female"] = (meta["Gender"].astype(str).str.strip().str.lower() == "female").astype(int)
    meta["sample_num"] = meta["Sample"].astype(str).str.extract(r"(\d+)").astype(float)

    agg: dict[str, np.ndarray] = {}
    for row in expr_rows[1:]:
        if sym_idx >= len(row):
            continue
        sym = row[sym_idx]
        if sym is None or not isinstance(sym, str):
            continue
        g = sym.strip()
        if not g or g.lower() == "nan":
            continue
        vals = np.array(
            [float(row[i]) if (i < len(row) and row[i] is not None) else 0.0 for i in sc_idxs],
            dtype=np.float64,
        )
        if g in agg:
            agg[g] += vals
        else:
            agg[g] = vals

    genes = np.array(sorted(agg.keys()))
    X_fpkm = np.vstack([agg[g] for g in genes])
    return meta, X_fpkm, genes


def std_col(v: np.ndarray) -> np.ndarray:
    arr = np.asarray(v, dtype=float)
    sd = float(np.std(arr))
    return (arr - float(np.mean(arr))) / (sd if sd > 0 else 1.0)


def vectorized_ols(Y: np.ndarray, X_design: np.ndarray, target_idx: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run vectorized OLS across all genes and apply Benjamini-Hochberg FDR."""
    n_samp, n_pred = X_design.shape
    xtxi = np.linalg.pinv(X_design.T @ X_design)
    betas = Y @ X_design @ xtxi.T
    resid = Y - betas @ X_design.T
    df_res = n_samp - n_pred
    s2 = (resid ** 2).sum(axis=1) / df_res
    se = np.sqrt(np.maximum(s2 * xtxi[target_idx, target_idx], 1e-18))
    tval = betas[:, target_idx] / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df_res)
    fdr = multipletests(pval, method="fdr_bh")[1]
    return betas[:, target_idx], pval, fdr


def cv_auc_logistic(X: np.ndarray, y: np.ndarray, c_val: float = 1.0) -> float:
    """5-fold stratified CV ROC-AUC with strictly inside-fold standardization."""
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    preds = np.zeros(len(y), dtype=float)
    for tr, te in skf.split(X, y):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(C=c_val, max_iter=1000).fit(sc.transform(X[tr]), y[tr])
        preds[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, preds))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live audit of GSE221921 (PMC10873305, N = 189) fibromyalgia whole-blood RNA-seq."
    )
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory.")
    parser.add_argument("--xlsx", type=Path, default=None, help="Optional local path to GSE221921_FM_ProcessedData.xlsx.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="gse221921_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        xlsx_path = args.xlsx if args.xlsx is not None else fetch_cached(GEO_XLSX_URL, cache_dir / "GSE221921_FM_ProcessedData.xlsx")
        if not xlsx_path.exists():
            raise FileNotFoundError(f"Workbook not found: {xlsx_path}")

        meta, X_fpkm, genes = load_gse221921_fast(xlsx_path)
        X_log = np.log2(np.clip(X_fpkm, 0.0, None) + 1.0)
        gene_idx = {g: i for i, g in enumerate(genes)}

        def mod_score(glist: list[str]) -> tuple[np.ndarray, list[str]]:
            avail = [g for g in glist if g in gene_idx]
            sub = X_log[[gene_idx[g] for g in avail], :]
            sd = sub.std(axis=1, keepdims=True)
            sd[sd == 0] = 1.0
            return ((sub - sub.mean(axis=1, keepdims=True)) / sd).mean(axis=0), avail

        is_fm = meta["is_fm"].to_numpy(dtype=int)
        ann_f = meta["female"].to_numpy(dtype=int)
        snum = meta["sample_num"].to_numpy(dtype=float)

        print("=" * 96)
        print("AUDIT: GSE221921 (PMC10873305, Sci Rep 2024) Whole-Blood RNA-Seq in Fibromyalgia (N = 189)")
        print("=" * 96)
        print(f"Loaded matrix: {len(genes):,} unique gene symbols across {X_fpkm.shape[1]} samples (FM={int(is_fm.sum())}, Ctrl={int((is_fm == 0).sum())})")

        # STEP 1: Sex imbalance & expression-inferred sex-chromosome discordances
        print("\n[STEP 1] Sex Imbalance & Expression-Inferred Sex-Chromosome Concordance Audit")
        fm_f = int(((is_fm == 1) & (ann_f == 1)).sum())
        fm_n = int((is_fm == 1).sum())
        ct_f = int(((is_fm == 0) & (ann_f == 1)).sum())
        ct_n = int((is_fm == 0).sum())
        p_sex_fisher = float(stats.fisher_exact([[fm_f, fm_n - fm_f], [ct_f, ct_n - ct_f]]).pvalue)
        diff_pp = 100.0 * (fm_f / fm_n - ct_f / ct_n)
        print(
            f"  Annotated Female share: FM = {fm_f}/{fm_n} ({100.0 * fm_f / fm_n:.1f}%) vs "
            f"Controls = {ct_f}/{ct_n} ({100.0 * ct_f / ct_n:.1f}%) | "
            f"Gap = {diff_pp:.1f} pp (Fisher p = {p_sex_fisher:.2e})"
        )

        y_genes = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY"]
        y_mean = X_fpkm[[gene_idx[g] for g in y_genes], :].mean(axis=0)
        xist_v = X_fpkm[gene_idx["XIST"], :]

        anom_m = (ann_f == 0) & (y_mean < 0.5)
        anom_f_high = (ann_f == 1) & (y_mean > 5.0)
        anom_f_mod = (ann_f == 1) & (y_mean > 2.0) & (y_mean <= 5.0)
        clean_gen_f = (y_mean < 2.0).astype(int)
        concordant_f = (ann_f == 1) & (y_mean < 2.0)

        print(
            f"  Expression-inferred sex discordances: {int(anom_m.sum() + anom_f_high.sum())}/{len(meta)} "
            f"(+ {int(anom_f_mod.sum())} moderate-Y annotated females with 2 < mean_Y <= 5 FPKM)"
        )
        print(
            f"    - Annotated Males with female Y profile (Y < 0.5): n = {int(anom_m.sum())} "
            f"(FM={int((anom_m & (is_fm == 1)).sum())}, Ctrl={int((anom_m & (is_fm == 0)).sum())}; "
            f"median Y = {np.median(y_mean[anom_m]):.2f}, median XIST = {np.median(xist_v[anom_m]):.1f} FPKM)"
        )
        print(
            f"    - Annotated Females with high Y expression (Y > 5.0): n = {int(anom_f_high.sum())} "
            f"(FM={int((anom_f_high & (is_fm == 1)).sum())}, Ctrl={int((anom_f_high & (is_fm == 0)).sum())}; "
            f"median Y = {np.median(y_mean[anom_f_high]):.2f}, median XIST = {np.median(xist_v[anom_f_high]):.1f} FPKM; "
            f"{int((anom_f_high & (xist_v < 5.0)).sum())} low-XIST + {int((anom_f_high & (xist_v >= 5.0)).sum())} high-Y/high-XIST)"
        )
        print(
            f"  Clean concordant Female subset (annotated F & mean Y < 2.0): "
            f"N = {int(concordant_f.sum())} (FM = {int((concordant_f & (is_fm == 1)).sum())}, "
            f"Ctrl = {int((concordant_f & (is_fm == 0)).sum())})"
        )

        # STEP 2: Pre-analytical QC, cell composition & sequential sample-order batch drift
        print("\n[STEP 2] Sequential Sample-Order Drift & Pre-Analytical QC / Cell-Composition Audit")
        tot_fpkm = X_fpkm.sum(axis=0)
        n_det = (X_fpkm > 1.0).sum(axis=0)
        glob_g = [g for g in ["HBB", "HBA1", "HBA2", "HBD", "HBG1", "HBG2", "HBM", "HBQ1"] if g in gene_idx]
        glob_pct = 100.0 * X_fpkm[[gene_idx[g] for g in glob_g], :].sum(axis=0) / np.maximum(tot_fpkm, 1e-9)
        mt_g = [g for g in genes if g.startswith("MT-")]
        mt_pct = 100.0 * X_fpkm[[gene_idx[g] for g in mt_g], :].sum(axis=0) / np.maximum(tot_fpkm, 1e-9)
        ribo_g = [g for g in genes if g.startswith(("RPL", "RPS")) and len(g) <= 6]
        ribo_pct = 100.0 * X_fpkm[[gene_idx[g] for g in ribo_g], :].sum(axis=0) / np.maximum(tot_fpkm, 1e-9)

        neut_sc, _ = mod_score(["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9", "AQP9", "NAMPT"])
        lymph_sc, _ = mod_score(["CD3D", "CD3E", "CD2", "CD79A", "MS4A1", "IL7R", "TCF7"])
        mono_sc, _ = mod_score(["CD14", "LYZ", "VCAN", "FCN1", "CSF1R"])
        nk_sc, _ = mod_score(["GNLY", "NKG7", "KLRD1", "PRF1", "GZMB"])
        bcell_sc, _ = mod_score(["CD19", "MS4A1", "CD79A", "CD79B", "PAX5"])
        plt_sc, _ = mod_score(["PPBP", "PF4", "ITGA2B", "GP9", "TUBB1", "TREML1"])
        ery_sc, _ = mod_score(["ALAS2", "SLC4A1", "GYPA", "AHSP", "SNCA"])

        qc_df = pd.DataFrame(
            {
                "is_fm": is_fm,
                "sample_num": snum,
                "tot_fpkm": tot_fpkm,
                "n_det_gt1": n_det,
                "globin_pct": glob_pct,
                "mt_pct": mt_pct,
                "ribo_pct": ribo_pct,
                "neut": neut_sc,
                "lymph": lymph_sc,
                "nlr": neut_sc - lymph_sc,
                "mono": mono_sc,
                "nk": nk_sc,
                "bcell": bcell_sc,
                "platelet": plt_sc,
                "erythroid": ery_sc,
            }
        )

        r_ord_fm, _ = stats.spearmanr(is_fm, snum)
        p_ord_fm = float(stats.mannwhitneyu(snum[is_fm == 1], snum[is_fm == 0]).pvalue)
        auc_ord_all = cv_auc_logistic(snum[:, None], is_fm, c_val=1.0)
        auc_ord_cf = cv_auc_logistic(snum[concordant_f, None], is_fm[concordant_f], c_val=1.0)
        print(
            f"  Sample numeric order vs diagnosis: FM median = {np.median(snum[is_fm == 1]):.1f} vs "
            f"Ctrl = {np.median(snum[is_fm == 0]):.1f} (rho = {r_ord_fm:+.3f}, MWU p = {p_ord_fm:.2e})"
        )
        print(
            f"  5-fold CV AUC from sample numeric order ALONE: All N={len(is_fm)} = {auc_ord_all:.3f} | "
            f"Concordant Females N={int(concordant_f.sum())} = {auc_ord_cf:.3f}"
        )
        for col in ["n_det_gt1", "mt_pct", "erythroid", "platelet", "mono", "tot_fpkm", "ribo_pct"]:
            r_so, p_so = stats.spearmanr(snum, qc_df[col])
            d_fc = float((qc_df.loc[is_fm == 1, col].mean() - qc_df.loc[is_fm == 0, col].mean()) / qc_df[col].std())
            p_fc = float(stats.mannwhitneyu(qc_df.loc[is_fm == 1, col], qc_df.loc[is_fm == 0, col]).pvalue)
            print(f"    {col:11s}: FM vs Ctrl d={d_fc:+.3f} (MWU p={p_fc:.2e}) | sample_order rho={r_so:+.3f} (p={p_so:.2e})")

        # STEP 3: Unsupervised PCA & k = 3 clustering mirrored in controls
        print("\n[STEP 3] Audit of Claimed '3 Fibromyalgia Signatures' (Technical Clusters Mirrored in Controls)")
        keep_expr = X_fpkm.mean(axis=1) >= 1.0
        X_keep = X_log[keep_expr, :]
        g_keep = genes[keep_expr]
        Xz = (X_keep - X_keep.mean(axis=1, keepdims=True)) / np.maximum(X_keep.std(axis=1, keepdims=True), 1e-8)
        pca = PCA(n_components=10, random_state=42)
        pcs = pca.fit_transform(Xz.T)
        for i in range(2):
            corrs = {c: float(stats.spearmanr(pcs[:, i], qc_df[c]).statistic) for c in ["tot_fpkm", "n_det_gt1", "mt_pct", "ribo_pct", "platelet", "erythroid", "sample_num"]}
            top4 = ", ".join(f"{k}={v:+.2f}" for k, v in sorted(corrs.items(), key=lambda kv: abs(kv[1]), reverse=True)[:4])
            print(f"  PC{i + 1} ({100.0 * pca.explained_variance_ratio_[i]:.1f}% var): top QC correlations -> {top4}")

        fm_mask = is_fm == 1
        ct_mask = is_fm == 0
        km_fm = KMeans(n_clusters=3, n_init=30, random_state=42).fit(pcs[fm_mask, :5])
        km_ct = KMeans(n_clusters=3, n_init=30, random_state=42).fit(pcs[ct_mask, :5])

        fm_tot_meds = sorted(float(np.median(qc_df.loc[fm_mask, "tot_fpkm"].to_numpy()[km_fm.labels_ == k])) for k in range(3))
        tot_swing = fm_tot_meds[-1] / fm_tot_meds[0]
        print(
            f"  Unsupervised k = 3 inside FM (n={int(fm_mask.sum())}, cluster sizes={sorted(np.bincount(km_fm.labels_).tolist(), reverse=True)}): "
            f"tot_fpkm swing = {tot_swing:.1f}x ({fm_tot_meds[0]:,.0f} vs {fm_tot_meds[1]:,.0f} vs {fm_tot_meds[2]:,.0f})"
        )
        for col in ["tot_fpkm", "n_det_gt1", "platelet", "sample_num", "ribo_pct"]:
            grps = [qc_df.loc[fm_mask, col].to_numpy()[km_fm.labels_ == k] for k in range(3)]
            _, p_kw = stats.kruskal(*grps)
            print(f"    FM   k=3 vs {col:11s}: Kruskal-Wallis p = {p_kw:.2e}")
        print(f"  Unsupervised k = 3 inside Controls (n={int(ct_mask.sum())}, sizes={sorted(np.bincount(km_ct.labels_).tolist(), reverse=True)}):")
        for col in ["tot_fpkm", "platelet", "ribo_pct", "n_det_gt1"]:
            grps = [qc_df.loc[ct_mask, col].to_numpy()[km_ct.labels_ == k] for k in range(3)]
            _, p_kw = stats.kruskal(*grps)
            print(f"    Ctrl k=3 vs {col:11s}: Kruskal-Wallis p = {p_kw:.2e}")

        # STEP 4: Genome-wide DEG attenuation (reporting BOTH BH-FDR counts AND median effect-size retention!)
        print(f"\n[STEP 4] Genome-Wide DEG & Effect-Size Attenuation ({len(g_keep):,} Expressed Genes, Mean FPKM >= 1.0)")
        fm_f64 = is_fm.astype(float)
        X_m0 = np.column_stack([np.ones(len(is_fm)), fm_f64])
        X_m1 = np.column_stack([np.ones(len(is_fm)), fm_f64, clean_gen_f.astype(float)])
        X_m2 = np.column_stack(
            [
                np.ones(len(is_fm)),
                fm_f64,
                clean_gen_f.astype(float),
                std_col(glob_pct),
                std_col(n_det),
                std_col(tot_fpkm),
                std_col(neut_sc),
                std_col(lymph_sc),
                std_col(mono_sc),
                std_col(nk_sc),
                std_col(bcell_sc),
                std_col(plt_sc),
                std_col(ery_sc),
            ]
        )
        X_m3 = np.column_stack([X_m2, std_col(snum), std_col(ribo_pct), std_col(mt_pct)])

        b0, p0, q0 = vectorized_ols(Xz, X_m0)
        b1, p1, q1 = vectorized_ols(Xz, X_m1)
        b2, p2, q2 = vectorized_ols(Xz, X_m2)
        b3, p3, q3 = vectorized_ols(Xz, X_m3)

        Y_f = X_keep[:, concordant_f]
        Y_f = (Y_f - Y_f.mean(axis=1, keepdims=True)) / np.maximum(Y_f.std(axis=1, keepdims=True), 1e-8)
        fm_cf = fm_f64[concordant_f]
        n_cf = int(concordant_f.sum())
        Xf_0 = np.column_stack([np.ones(n_cf), fm_cf])
        Xf_2 = np.column_stack(
            [
                np.ones(n_cf),
                fm_cf,
                std_col(glob_pct[concordant_f]),
                std_col(n_det[concordant_f]),
                std_col(tot_fpkm[concordant_f]),
                std_col(neut_sc[concordant_f]),
                std_col(lymph_sc[concordant_f]),
                std_col(mono_sc[concordant_f]),
                std_col(nk_sc[concordant_f]),
                std_col(bcell_sc[concordant_f]),
                std_col(plt_sc[concordant_f]),
                std_col(ery_sc[concordant_f]),
            ]
        )
        Xf_3 = np.column_stack(
            [
                Xf_2,
                std_col(snum[concordant_f]),
                std_col(ribo_pct[concordant_f]),
                std_col(mt_pct[concordant_f]),
            ]
        )
        bf0, pf0, qf0 = vectorized_ols(Y_f, Xf_0)
        bf2, pf2, qf2 = vectorized_ols(Y_f, Xf_2)
        bf3, pf3, qf3 = vectorized_ols(Y_f, Xf_3)

        h_all = q0 < 0.05
        h_cf = qf0 < 0.05
        for lbl, bv, pv, qv, b_ref, h_ref in [
            ("M0 All (N=189) Unadjusted", b0, p0, q0, b0, h_all),
            ("M1 All (N=189) +CleanGenSex (Y<2)", b1, p1, q1, b0, h_all),
            ("M2 All (N=189) +Sex +Globin/Lib/Cell", b2, p2, q2, b0, h_all),
            ("M3 All (N=189) +M2 +Order +Ribo +MT", b3, p3, q3, b0, h_all),
            (f"F0 Concordant F (N={n_cf}) Unadjusted", bf0, pf0, qf0, bf0, h_cf),
            (f"F2 Concordant F (N={n_cf}) +Globin/Lib/Cell", bf2, pf2, qf2, bf0, h_cf),
            (f"F3 Concordant F (N={n_cf}) +Cell +Order+Ribo+MT", bf3, pf3, qf3, bf0, h_cf),
        ]:
            n05 = int((qv < 0.05).sum())
            drop_pct = 100.0 * (1.0 - n05 / max(int(h_ref.sum()), 1))
            med_ret = float(np.median(bv[h_ref] / b_ref[h_ref])) * 100.0
            n_p001 = int((pv < 0.001).sum())
            extra = ""
            if lbl.startswith("F3") and n05 <= 5:
                extra = f" | survivors={g_keep[qv < 0.05].tolist()}"
            print(
                f"  {lbl:48s}: q<0.05={n05:5d} (-{drop_pct:5.2f}%) | med_eff={med_ret:5.1f}% | "
                f"p<0.001={n_p001:4d} (exp 15.8) | min q={float(qv.min()):.4g}{extra}"
            )

        # Strict inside-fold residualized CV AUC audit
        top500 = np.argsort(X_keep.var(axis=1))[::-1][:500]
        X_raw500 = X_keep[top500, :].T
        auc_qc = cv_auc_logistic(X_m2[:, 2:], is_fm, c_val=0.5)
        auc_raw = cv_auc_logistic(X_raw500, is_fm, c_val=0.05)

        def cv_auc_resid(X_mat: np.ndarray, C_mat: np.ndarray, y_vec: np.ndarray) -> float:
            skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
            preds = np.zeros(len(y_vec), dtype=float)
            for tr, te in skf.split(X_mat, y_vec):
                c_tr = np.column_stack([np.ones(len(tr)), C_mat[tr]])
                c_te = np.column_stack([np.ones(len(te)), C_mat[te]])
                coef = np.linalg.lstsq(c_tr, X_mat[tr], rcond=None)[0]
                r_tr = X_mat[tr] - c_tr @ coef
                r_te = X_mat[te] - c_te @ coef
                sc = StandardScaler().fit(r_tr)
                clf = LogisticRegression(C=0.05, max_iter=1000).fit(sc.transform(r_tr), y_vec[tr])
                preds[te] = clf.predict_proba(sc.transform(r_te))[:, 1]
            return float(roc_auc_score(y_vec, preds))

        auc_res_all = cv_auc_resid(X_raw500, X_m3[:, 2:], is_fm)
        auc_raw_cf = cv_auc_logistic(X_raw500[concordant_f], is_fm[concordant_f], c_val=0.05)
        auc_res_cf = cv_auc_resid(X_raw500[concordant_f], Xf_3[:, 2:], is_fm[concordant_f])
        print(
            f"\n  Out-of-sample 5-fold CV AUC: QC+Cell-only = {auc_qc:.3f} | "
            f"Raw Top-500 (All/CF) = {auc_raw:.3f}/{auc_raw_cf:.3f} | "
            f"Inside-fold QC+Order-resid (All/CF) = {auc_res_all:.3f}/{auc_res_cf:.3f}"
        )

        # Targeted headline pathway & mechanism panel (N = 189 HC3 OLS)
        print("\n  Targeted Headline & Sister-Syndrome Mechanism Panel (N = 189, HC3 OLS):")
        modules = {
            "CLEAR_Lysosomal": ["TFEB", "CTSD", "CTSB", "LAMP1", "LAMP2", "ATP6V1A", "HEXA", "GBA", "GLA", "NPC1"],
            "GC_NR3C1_Stress": ["DDIT4", "FKBP5", "TSC22D3", "FOXO1", "NR3C1", "ZBTB16", "PER1"],
            "IFN_I_ISG": ["IFI44L", "MX1", "ISG15", "OAS1", "RSAD2", "IFIT1", "IFIT3", "SIGLEC1"],
            "Neutrophil_Granule": ["PROK2", "MMP9", "S100A8", "S100A9", "S100A12", "FCGR3B", "CSF3R"],
            "Nuclear_OXPHOS": ["NDUFA1", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5MC1", "CYCS"],
            "ECM_Collagen": ["COL1A1", "COL1A2", "COL3A1", "FN1", "MMP2", "TIMP1", "ITGB1"],
        }
        for mname, gl in modules.items():
            sc, _ = mod_score(gl)
            sz = std_col(sc)
            m0 = sm.OLS(sz, X_m0).fit(cov_type="HC3")
            m2 = sm.OLS(sz, X_m2).fit(cov_type="HC3")
            m3 = sm.OLS(sz, X_m3).fit(cov_type="HC3")
            print(
                f"    Module {mname:19s}: M0={m0.params[1]:+.3f} (p={m0.pvalues[1]:.2e}) -> "
                f"M2_cell={m2.params[1]:+.3f} (p={m2.pvalues[1]:.3f}) -> M3={m3.params[1]:+.3f} (p={m3.pvalues[1]:.3f})"
            )
        for g in ["PROK2", "S100A8", "UGP2", "NT5C2", "DDIT4", "FOXO1", "SIGLEC10", "ARHGDIB", "F13A1"]:
            if g not in gene_idx:
                continue
            vz = std_col(X_log[gene_idx[g]])
            m0 = sm.OLS(vz, X_m0).fit(cov_type="HC3")
            m2 = sm.OLS(vz, X_m2).fit(cov_type="HC3")
            m3 = sm.OLS(vz, X_m3).fit(cov_type="HC3")
            print(
                f"    Gene   {g:19s}: M0={m0.params[1]:+.3f} (p={m0.pvalues[1]:.2e}) -> "
                f"M2_cell={m2.params[1]:+.3f} (p={m2.pvalues[1]:.3g}) -> M3={m3.params[1]:+.3f} (p={m3.pvalues[1]:.3g})"
            )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
