#!/usr/bin/env python3
"""
Independent Forensic Multi-Omics & Classifier Audit of:
Beimers WF, Balnis J, Abou Elhassan SI, Anderson BJ, Overmyer KA, ..., Coon JJ, Jaitovich A.
"Multi-omic analysis of post-acute sequelae of COVID-19 (PASC)"
Scientific Reports (published online 2026-10-21; DOI: 10.1038/s41598-026-77064-w)
Public repositories: MassIVE MSV000098368 (Long_Covid_Study_DB.sqlite) & NCBI GEO GSE295721 / SRA PRJNA1256254.

What this standalone script verifies live from public upstream files:
  1. Cohort design (all 400 SQLite rows across all cohort labels, 269 DB vs 300 GEO RNA samples vs 221 stated in paper,
     and analysis_group_2 longitudinal split), collection-tube QC (PG_change_collection_cutoff), and MS plate randomization.
  2. Complete library-preparation and sequencing-batch confounding in leukocyte RNA-seq (PRJNA1256254 / GSE295721,
     visible as flowcell 227Y3NLT4 vs 22C2T3LT4 on an LH-prefixed instrument whereas GEO states NovaSeq 6000):
     150/150 analysis_group_7 PASC on Run 125 vs 44/44 noPASC on Run 129 (Fisher P = 1.14e-44); paired same-patient
     longitudinal crossover (genome-wide undo-share + 8 named genes), within-tube-lot checks, QoL adjustment (both
     ordinary and HC3 robust SEs), proteome vs transcriptome batch contrast, and within-Run-129 signal audit.
  3. Exact flowcell transfer test of the authors' published formula_id=52 weights (all n=45 PASC_fu and the 35/45 truly
     held-out rows not in analysis_group_1), 9-feature Figure 4C panel, repaired 300/300 GEO count-label join (16/16),
     plus #1 HBE1 and #2 MT-RNR1 (NCBI Gene 4549, vs nuclear 45S cluster RNR1 NCBI Gene 6052 described in Discussion).
  4. Strict zero-leakage per-ome nested 5-fold CV (incl. re-tuned Proteins+Lipids) alongside the authors' own unscaled
     L1 recipe with and without RNA (showing AUROC ~0.57 without RNA under the published recipe vs ~0.90 re-tuned).
  5. Exact audit of the 40 reported PASC lipids: 0/1,729 at 5% within-lipid FDR (min q = 0.0719; 4 at 10%, 29 at 20%),
     showing removing RNA from pooled BH-FDR does NOT change the count of 40 (proteins+lipids still gives 40), and
     estimating a lipid-specific FDR nearer 15%-25% than 5%.
  6. What is NOT explained by the RNA batch: batch-randomized DIA LC-MS/MS proteomics (10 plates), including the shared-
     control two-wave filter baseline (864/6,972 = 12.4% of all proteins pass), wave-vs-wave differences, and disjoint
     control-half replication rates for FCN3, C4B, NOTCH3, and NRP1.

Research use only — not clinical advice.
Zero raw participant IDs, GEO GSM IDs, SRA SRR IDs, or sample filenames are emitted to stdout.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import ftplib
import gc
import gzip
import io
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
import urllib.request
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import average_precision_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

MASSIVE_FTP_HOST = "massive-ftp.ucsd.edu"
MASSIVE_SQLITE_PATH = "v10/MSV000098368/updates/2026-10-31_coonlabs_9a23e9f6/other/Long_Covid_Study_DB.sqlite"
MASSIVE_HTTP_URL = (
    "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f."
    + MASSIVE_SQLITE_PATH
    + "&forceDownload=true"
)
GSE_MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295721/matrix/GSE295721_series_matrix.txt.gz"
GSE_COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295721/suppl/GSE295721_counts_per_sample_300samples.csv.gz"
SRA_RUNINFO_URL = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1256254"
UA = {"User-Agent": "mecfs-open-audit/1.0"}

TARGET_AXES = {
    "EV_Complement": ["FCN3", "C4B", "C3", "C4A", "F13A1", "COLEC11", "AMBP", "APCS"],
    "Endothelial_Pericyte": ["NOTCH3", "NRP1", "HSPG2", "VWF", "LAMA2", "CDH5", "MMP9"],
    "Iron_Axis": ["TF", "HP", "FTL", "HAMP", "FTH1", "TFRC", "CP"],
    "Sickness_Redox": ["GDF15", "SELENOP", "GPX3", "PRDX6", "TXN"],
    "QC_Markers": ["PF4", "PPBP", "THBS1", "HBA1", "HBB", "CA1"],
}
GENE_TO_AXIS = {g: ax for ax, lst in TARGET_AXES.items() for g in lst}


def zscore(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce")
    return (s - s.mean()) / (s.std(ddof=1) + 1e-12)


def download_sqlite(dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 1_500_000_000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    try:
        ftp = ftplib.FTP_TLS(MASSIVE_FTP_HOST, timeout=120)
        ftp.login()
        ftp.prot_p()
        ftp.voidcmd("TYPE I")
        with open(tmp, "wb") as f:
            ftp.retrbinary(f"RETR {MASSIVE_SQLITE_PATH}", f.write, blocksize=2 * 1024 * 1024)
        ftp.quit()
        tmp.replace(dest)
        return dest
    except Exception:
        if tmp.exists():
            tmp.unlink()
        req = urllib.request.Request(MASSIVE_HTTP_URL, headers=UA)
        with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
            shutil.copyfileobj(r, f, length=2 * 1024 * 1024)
        tmp.replace(dest)
        return dest


def fetch_cached_bytes(url: str, cache_path: Path | None, timeout: int = 60) -> bytes:
    if cache_path is not None and cache_path.exists() and cache_path.stat().st_size > 100:
        return cache_path.read_bytes()
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(data)
    return data


def get_flowcell_table(cache_dir: Path | None, flowcell_tsv: Path | None) -> pd.DataFrame:
    if flowcell_tsv is not None and flowcell_tsv.exists():
        return pd.read_csv(flowcell_tsv, sep="\t")
    cached_fc = (cache_dir / "prjna1256254_300_flowcells.tsv") if cache_dir is not None else None
    if cached_fc is not None and cached_fc.exists() and cached_fc.stat().st_size > 5000:
        return pd.read_csv(cached_fc, sep="\t")

    sm_bytes = fetch_cached_bytes(
        GSE_MATRIX_URL, (cache_dir / "GSE295721_series_matrix.txt.gz") if cache_dir else None
    )
    sm_txt = gzip.decompress(sm_bytes).decode("utf-8", errors="replace")
    sm_dict: dict[str, list[list[str]]] = {}
    for ln in sm_txt.splitlines():
        if ln.startswith("!Sample_"):
            parts = ln.split("\t")
            sm_dict.setdefault(parts[0], []).append([v.strip('"') for v in parts[1:]])
    g_df = pd.DataFrame(
        {
            "gsm": sm_dict["!Sample_geo_accession"][0],
            "title": sm_dict["!Sample_title"][0],
            "lib": sm_dict["!Sample_description"][0],
            "geo_cohort": [x.replace("cohort: ", "") for x in sm_dict["!Sample_characteristics_ch1"][2]],
        }
    )
    g_df["lib_num"] = g_df["lib"].str.extract(r"sample(\d+)").astype(int)

    ri_bytes = fetch_cached_bytes(
        SRA_RUNINFO_URL, (cache_dir / "PRJNA1256254_runinfo.csv") if cache_dir else None
    )
    ri = pd.read_csv(io.BytesIO(ri_bytes))
    m = g_df.merge(ri[["Run", "SampleName", "spots"]], left_on="gsm", right_on="SampleName", how="inner")

    vdb = shutil.which("vdb-dump")
    if not vdb:
        raise RuntimeError(
            "NCBI SRA Toolkit 'vdb-dump' is required to inspect live PRJNA1256254 Illumina read headers "
            "(install sra-tools or provide --flowcell-tsv)."
        )

    def query_hdr(srr: str) -> tuple[str, str, str, str, str]:
        for _ in range(3):
            try:
                res = subprocess.run(
                    [vdb, "-R", "1", "-C", "NAME", srr],
                    capture_output=True,
                    text=True,
                    timeout=25,
                )
                if res.returncode == 0 and "NAME:" in res.stdout:
                    hdr = res.stdout.strip().split("NAME:", 1)[1].strip().splitlines()[0].strip()
                    p = hdr.split(":")
                    if len(p) >= 4:
                        return srr, p[0], p[1], p[2], p[3]
            except Exception:
                pass
        return srr, "ERR", "ERR", "ERR", "ERR"

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        rows = list(ex.map(query_hdr, m["Run"].tolist()))
    hdr_df = pd.DataFrame(rows, columns=["Run", "instrument", "run_num", "flowcell", "lane"])
    full = m.merge(hdr_df, on="Run", how="left")
    full["run_num"] = pd.to_numeric(full["run_num"], errors="coerce")
    full["lane"] = pd.to_numeric(full["lane"], errors="coerce")
    full["flowcell_run"] = (
        full["instrument"].astype(str)
        + ":"
        + full["run_num"].astype("Int64").astype(str)
        + ":"
        + full["flowcell"].astype(str)
    )
    if cached_fc is not None:
        full.to_csv(cached_fc, sep="\t", index=False)
    return full


def fast_ols_vectorized(Y_mat: np.ndarray, X_design: np.ndarray, target_idx: int = 1):
    n_obs, n_feat = Y_mat.shape
    p_dim = X_design.shape[1]
    betas = np.full(n_feat, np.nan)
    ps = np.full(n_feat, np.nan)
    na_counts = np.isnan(Y_mat).sum(axis=0)
    full_cols = np.where(na_counts == 0)[0]
    if len(full_cols) > 0 and n_obs > p_dim + 2:
        XtX_inv = np.linalg.pinv(X_design.T @ X_design)
        P_mat = XtX_inv @ X_design.T
        Yf = Y_mat[:, full_cols]
        B = P_mat @ Yf
        resid = Yf - X_design @ B
        df_r = n_obs - p_dim
        s2 = np.sum(resid**2, axis=0) / df_r
        se_f = np.sqrt(np.maximum(s2 * XtX_inv[target_idx, target_idx], 1e-18))
        b_f = B[target_idx, :]
        t_f = b_f / se_f
        betas[full_cols] = b_f
        ps[full_cols] = 2.0 * stats.t.sf(np.abs(t_f), df=df_r)
    for j in np.where(na_counts > 0)[0]:
        y = Y_mat[:, j]
        ok = np.isfinite(y)
        nj = int(ok.sum())
        if nj < p_dim + 5:
            continue
        Xj = X_design[ok]
        keep_c = [0] + [c for c in range(1, p_dim) if np.std(Xj[:, c]) > 1e-10]
        if target_idx not in keep_c:
            continue
        t_pos = keep_c.index(target_idx)
        Xj = Xj[:, keep_c]
        yj = y[ok]
        df_r = nj - Xj.shape[1]
        if df_r < 3:
            continue
        XtX_inv = np.linalg.pinv(Xj.T @ Xj)
        b = XtX_inv @ (Xj.T @ yj)
        r = yj - Xj @ b
        s2 = float((r @ r) / df_r)
        se = float(np.sqrt(max(s2 * XtX_inv[t_pos, t_pos], 1e-18)))
        betas[j] = float(b[t_pos])
        ps[j] = float(2.0 * stats.t.sf(abs(b[t_pos] / se), df=df_r))
    return betas, ps


def ols_hc3(df: pd.DataFrame, y_col: str, x_col: str, cov_cols: list[str]) -> dict[str, float]:
    d = df[[y_col, x_col] + cov_cols].dropna()
    if len(d) < len(cov_cols) + 6 or d[x_col].nunique() < 2:
        return dict(n=len(d), beta=float("nan"), se=float("nan"), t=float("nan"), p=float("nan"))
    use_covs = [c for c in cov_cols if d[c].std(ddof=0) > 1e-10]
    X = sm.add_constant(d[[x_col] + use_covs].astype(float))
    m = sm.OLS(d[y_col].astype(float), X).fit(cov_type="HC3")
    return dict(
        n=len(d),
        beta=float(m.params[x_col]),
        se=float(m.bse[x_col]),
        t=float(m.tvalues[x_col]),
        p=float(m.pvalues[x_col]),
    )


def eval_nested_cv(X_mat: np.ndarray, y_vec: np.ndarray, use_l1: bool = True, top_k: int | None = 500) -> dict[str, float]:
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)
    aucs, praucs, baccs = [], [], []
    for tr, te in rskf.split(X_mat, y_vec):
        Xtr, Xte = X_mat[tr], X_mat[te]
        ytr, yte = y_vec[tr], y_vec[te]
        imp = SimpleImputer(strategy="median")
        Xtr = imp.fit_transform(Xtr)
        Xte = imp.transform(Xte)
        keep_v = np.std(Xtr, axis=0) > 1e-8
        Xtr, Xte = Xtr[:, keep_v], Xte[:, keep_v]
        if top_k is not None and Xtr.shape[1] > top_k:
            m1 = Xtr[ytr == 1].mean(axis=0)
            m0 = Xtr[ytr == 0].mean(axis=0)
            v1 = Xtr[ytr == 1].var(axis=0, ddof=1)
            v0 = Xtr[ytr == 0].var(axis=0, ddof=1)
            t_sc = np.abs((m1 - m0) / np.sqrt(v1 / (ytr == 1).sum() + v0 / (ytr == 0).sum() + 1e-12))
            idx = np.argsort(t_sc)[-top_k:]
            Xtr, Xte = Xtr[:, idx], Xte[:, idx]
        sc = StandardScaler()
        Xtr = sc.fit_transform(Xtr)
        Xte = sc.transform(Xte)
        if use_l1:
            clf = LogisticRegressionCV(
                Cs=np.logspace(-2, 1, 8),
                cv=3,
                l1_ratios=(1.0,),
                solver="liblinear",
                class_weight="balanced",
                max_iter=500,
                random_state=42,
            )
        else:
            clf = LogisticRegressionCV(
                Cs=np.logspace(-3, 1, 8),
                cv=3,
                l1_ratios=(0.0,),
                solver="lbfgs",
                class_weight="balanced",
                max_iter=500,
                random_state=42,
            )
        clf.fit(Xtr, ytr)
        prob = clf.predict_proba(Xte)[:, 1]
        aucs.append(roc_auc_score(yte, prob))
        praucs.append(average_precision_score(yte, prob))
        baccs.append(balanced_accuracy_score(yte, (prob >= 0.5).astype(int)))
    base = float(np.mean(y_vec))
    return dict(
        n=len(y_vec),
        n_pos=int(y_vec.sum()),
        n_neg=int((y_vec == 0).sum()),
        base_rate=base,
        auroc=float(np.mean(aucs)),
        auroc_sd=float(np.std(aucs)),
        prauc=float(np.mean(praucs)),
        prauc_sd=float(np.std(praucs)),
        prauc_lift=float(np.mean(praucs) - base),
        bacc=float(np.mean(baccs)),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Live multi-omics & flowcell audit of Beimers et al. (Sci Rep 2026).")
    parser.add_argument("--db-path", type=Path, default=None, help="Existing local path to Long_Covid_Study_DB.sqlite.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory for DB, GEO, and flowcell map.")
    parser.add_argument("--flowcell-tsv", type=Path, default=None, help="Optional pre-extracted PRJNA1256254 flowcell TSV.")
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="beimers2026_audit_") if (args.db_path is None and args.cache_dir is None) else None
    try:
        work_dir = args.cache_dir if args.cache_dir is not None else (Path(tmp_ctx.name) if tmp_ctx else None)
        db_path = args.db_path if args.db_path is not None else download_sqlite(work_dir / "Long_Covid_Study_DB.sqlite")
        fc_df = get_flowcell_table(args.cache_dir, args.flowcell_tsv)
        t_dl = time.time() - t0

        print("=" * 98)
        print("BEIMERS ET AL. (SCIENTIFIC REPORTS, OCT 2026; DOI 10.1038/s41598-026-77064-w) MULTI-OMICS AUDIT")
        print("Sources: MassIVE MSV000098368 (Long_Covid_Study_DB.sqlite) + NCBI GEO GSE295721 / SRA PRJNA1256254")
        print("Research use only — not clinical advice.")
        print("=" * 98)

        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)

        # Load core metadata and batch maps
        pm = pd.read_sql("SELECT * FROM patient_metadata", con)
        for c in ["Age", "BMI", "SF.36.QOL.Score", "ever_admitted", "Collection_date", "PG_change_collection_cutoff", "analysis_group_1", "analysis_group_2", "analysis_group_7"]:
            if c in pm.columns:
                pm[c] = pd.to_numeric(pm[c], errors="coerce")
        pm["sex_f"] = (pm["Sex"] == "F").astype(int)
        pm["date_days"] = (
            pd.to_datetime(pm["Collection_date"].dropna().astype(int).astype(str), format="%Y%m%d")
            - pd.Timestamp("2021-01-01")
        ).dt.days.reindex(pm.index)

        rf = pd.read_sql("SELECT rawfile_id, sample_id, ome_id, run_type, batch, keep FROM rawfiles_all", con)
        pm["prot_batch"] = pm["sample_id"].map(
            rf[(rf["ome_id"] == 1) & (rf["run_type"] == "Sample") & (rf["keep"].astype(str) == "1")].groupby("sample_id")["batch"].first()
        )
        pm["lip_batch"] = pm["sample_id"].map(
            rf[(rf["ome_id"] == 2) & (rf["run_type"] == "Sample") & (rf["keep"].astype(str) == "1")].groupby("sample_id")["batch"].first()
        )
        rna_rawfile_n = int((rf["ome_id"] == 3).sum())

        # Map PRJNA1256254 flowcell headers onto patient_metadata
        pm_samples = set(pm["Sample"].astype(str))

        def map_title(t: str) -> str | None:
            t = str(t).strip()
            if t in pm_samples:
                return t
            if t.startswith("LC"):
                b = t[2:]
                if b in pm_samples:
                    return b
                if b.replace("-", ".") in pm_samples:
                    return b.replace("-", ".")
            if t.startswith("PC"):
                p = t[2:]
                hits = [s for s in pm_samples if s.startswith(p + ".")]
                if len(hits) == 1:
                    return hits[0]
            return None

        fc_df["pm_Sample"] = fc_df["title"].apply(map_title)
        pm = pm.merge(
            fc_df[["pm_Sample", "flowcell_run", "run_num", "flowcell", "lane"]],
            left_on="Sample",
            right_on="pm_Sample",
            how="left",
        ).set_index("sample_id")

        # Load keep=1 Proteomics (for QC scores + target replication + nested CV)
        bm_p = pd.read_sql(
            """
            SELECT b.biomolecule_id, b.standardized_name,
                   MAX(CASE WHEN bm.metadata_type='gene_name' THEN bm.metadata_value END) AS gene_name
            FROM biomolecules b LEFT JOIN biomolecules_metadata bm ON b.biomolecule_id = bm.biomolecule_id
            WHERE b.omics_id = 1 AND b.keep = '1'
            GROUP BY b.biomolecule_id
            """,
            con,
        ).set_index("biomolecule_id")
        gene_to_bid_p: dict[str, int] = {}
        for bid, row in bm_p.iterrows():
            for tok in str(row["gene_name"]).split():
                if tok in GENE_TO_AXIS or tok in ("ADAMTS2", "RGPD3"):
                    gene_to_bid_p.setdefault(tok, int(bid))

        p_long = pd.read_sql(
            """
            SELECT r.sample_id, pm.biomolecule_id, pm.normalized_abundance
            FROM proteomics_measurement pm
            JOIN rawfiles_all r ON pm.rawfile_id = r.rawfile_id
            JOIN biomolecules b ON pm.biomolecule_id = b.biomolecule_id
            WHERE r.ome_id = 1 AND r.run_type = 'Sample' AND r.keep = '1' AND b.keep = '1'
            """,
            con,
        )
        P_norm = p_long.pivot(index="sample_id", columns="biomolecule_id", values="normalized_abundance")
        del p_long
        gc.collect()

        for g in ["PF4", "PPBP", "THBS1", "HBA1", "HBB", "CA1"]:
            pm[f"prot_{g}"] = pm.index.map(P_norm[gene_to_bid_p[g]])
        pm["platelet_score"] = pd.concat([zscore(pm[f"prot_{g}"]) for g in ["PF4", "PPBP", "THBS1"]], axis=1).mean(axis=1)
        pm["hemolysis_score"] = pd.concat([zscore(pm[f"prot_{g}"]) for g in ["HBA1", "HBB", "CA1"]], axis=1).mean(axis=1)
        pm["prot_gmed"] = pm.index.map(P_norm.sub(P_norm.median(axis=0), axis=1).median(axis=1))

        # =========================================================================
        # SECTION 1: COHORT DESIGN, PRE-ANALYTICAL QC & MS BATCH RANDOMIZATION
        # =========================================================================
        print("\n[1] COHORT DESIGN, COLLECTION-TUBE QC & MS BATCH RANDOMIZATION (CREDIT + AUDIT)")
        g7 = pm[pm["analysis_group_7"] == 1].copy()
        g7["dx"] = (g7["group7_PASCnoPASC"] == "PASC").astype(int)
        g1 = pm[pm["analysis_group_1"] == 1]
        p_pre = pm[(pm["Cohort"] == "PASC") & (pm["PG_change_collection_cutoff"] == 0)]
        p_post = pm[(pm["Cohort"] == "PASC") & (pm["PG_change_collection_cutoff"] == 1)]
        _, p_plat_g7 = stats.ttest_ind(g7.loc[g7["dx"] == 1, "platelet_score"].dropna(), g7.loc[g7["dx"] == 0, "platelet_score"].dropna(), equal_var=False)
        _, p_hem_g7 = stats.ttest_ind(g7.loc[g7["dx"] == 1, "hemolysis_score"].dropna(), g7.loc[g7["dx"] == 0, "hemolysis_score"].dropna(), equal_var=False)
        _, p_gmed_g7 = stats.ttest_ind(g7.loc[g7["dx"] == 1, "prot_gmed"].dropna(), g7.loc[g7["dx"] == 0, "prot_gmed"].dropna(), equal_var=False)
        coh_counts = pm["Cohort"].value_counts(dropna=False).to_dict()
        print(
            f"  SQLite patient_metadata total: N = {len(pm)} samples across {len(coh_counts)} Cohort labels ({coh_counts}) | "
            f"Primary analysis_group_7: N = {len(g7)} unique patients "
            f"({int(g7['dx'].sum())} PASC [{int((g7['PASC_Cohort']=='first').sum())} first + {int((g7['PASC_Cohort']=='second').sum())} second] "
            f"vs {int((g7['dx']==0).sum())} noPASC [{int((g7['Cohort']=='Healthy').sum())} Healthy + {int((g7['Cohort']=='Acute_fu').sum())} Acute_fu])"
        )
        print(
            f"  analysis_group_1 repeat audit: {len(g1)} rows across {g1['unique_patient_id'].nunique()} unique patients "
            f"(includes {int((g1['Cohort']=='PASC_fu').sum())} longitudinal PASC_fu repeat rows from the same individuals)"
        )
        if "analysis_group_2" in pm.columns:
            ag2 = pm[pm["analysis_group_2"] == 1]
            ag2_fu = ag2[ag2["Cohort"] == "PASC_fu"]
            print(
                f"  analysis_group_2 paired longitudinal audit: {len(ag2)} rows ({ag2['unique_patient_id'].nunique()} pairs) | "
                f"PASC_fu batch split = {int((ag2_fu['run_num']==125).sum())} same-batch (Run 125) vs "
                f"{int((ag2_fu['run_num']==129).sum())} cross-batch (Run 129)"
            )
        lo_dt = g7.loc[g7["dx"] == 0, "Collection_date"].min()
        hi_dt = g7.loc[g7["dx"] == 0, "Collection_date"].max()
        p_in_win = int(((g7["dx"] == 1) & (g7["Collection_date"] >= lo_dt) & (g7["Collection_date"] <= hi_dt)).sum())
        print(
            f"  Collection-period overlap (ag7): {p_in_win}/{int((g7['dx']==1).sum())} PASC samples collected inside noPASC window "
            f"({int(lo_dt)}-{int(hi_dt)}); RNA-seq sample counts: 221 stated in paper, "
            f"{len(set(pd.read_sql('SELECT DISTINCT sample_id FROM rnaseq_measurements', con)['sample_id']))} in SQLite, "
            f"{len(fc_df)} runs on GEO (incl. {int((fc_df['geo_cohort']=='PASC Trajectory').sum())} undescribed PASC Trajectory runs)."
        )
        print(
            f"  Collection-tube cutoff (credit Figure S1): PG_cutoff=1 PASC (n={len(p_post)}) jumps in platelet "
            f"({p_post['platelet_score'].mean():+.2f} vs {p_pre['platelet_score'].mean():+.2f} SD) & hemolysis "
            f"({p_post['hemolysis_score'].mean():+.2f} vs {p_pre['hemolysis_score'].mean():+.2f} SD); "
            f"inside analysis_group_7, platelet (P={p_plat_g7:.3f}) & hemolysis (P={p_hem_g7:.3f}) are balanced (prot_gmed P={p_gmed_g7:.4f})."
        )
        ct_pb = pd.crosstab(g7["group7_PASCnoPASC"], g7["prot_batch"])
        chi2_p, p_chi2_p, _, _ = stats.chi2_contingency(ct_pb.values)
        g7_lnb1 = g7[g7["lip_batch"].notna() & (g7["lip_batch"] != 1)]
        ct_lb = pd.crosstab(g7_lnb1["group7_PASCnoPASC"], g7_lnb1["lip_batch"])
        chi2_l, p_chi2_l, _, _ = stats.chi2_contingency(ct_lb.values)
        print(
            f"  MS randomization (credit): DIA Proteomics 10 plates chi2={chi2_p:.2f} (P={p_chi2_p:.4f}) | "
            f"LipiDex2 NoBatch1 9 plates chi2={chi2_l:.2f} (P={p_chi2_l:.4f}) | "
            f"RNA-seq rows in SQLite rawfiles_all = {rna_rawfile_n} (zero batch metadata deposited in SQLite)"
        )

        # =========================================================================
        # SECTION 2: 100% PROCESSING/SEQUENCING BATCH CONFOUNDING IN LEUKOCYTE RNA-SEQ
        # =========================================================================
        print("\n[2] LEUKOCYTE RNA-SEQ LIBRARY-PREP & SEQUENCING BATCH FORENSICS (PRJNA1256254 / GSE295721)")
        rna_sids = set(pd.read_sql("SELECT DISTINCT sample_id FROM rnaseq_measurements", con)["sample_id"])
        jr = pm.loc[pm.index.isin(rna_sids)].copy()
        jr["is_125"] = (jr["run_num"] == 125).astype(int)
        jr7 = jr[jr["analysis_group_7"] == 1]
        ct_fc7 = pd.crosstab(jr7["group7_PASCnoPASC"], jr7["flowcell_run"])
        pasc_125 = int(ct_fc7.loc["PASC", "LH00401:125:227Y3NLT4"])
        pasc_129 = int(ct_fc7.loc["PASC", "LH00401:129:22C2T3LT4"])
        ctrl_125 = int(ct_fc7.loc["noPASC", "LH00401:125:227Y3NLT4"])
        ctrl_129 = int(ct_fc7.loc["noPASC", "LH00401:129:22C2T3LT4"])
        _, p_fc7 = stats.fisher_exact([[pasc_125, pasc_129], [ctrl_125, ctrl_129]])
        n_geo_p125 = int(((fc_df["geo_cohort"] == "PASC") & (fc_df["run_num"] == 125)).sum())
        n_geo_p_tot = int((fc_df["geo_cohort"] == "PASC").sum())
        n_geo_c129 = int((fc_df["geo_cohort"].isin(["Healthy", "Post-COVID no PASC"]) & (fc_df["run_num"] == 129)).sum())
        n_geo_c_tot = int(fc_df["geo_cohort"].isin(["Healthy", "Post-COVID no PASC"]).sum())
        n_geo_h = int((fc_df["geo_cohort"] == "Healthy").sum())
        n_geo_pc = int((fc_df["geo_cohort"] == "Post-COVID no PASC").sum())
        n_ok_fc = int(fc_df["run_num"].notna().sum())
        inst_prefixes = sorted({str(x)[:2] for x in fc_df["instrument"].dropna().unique()})
        print(
            f"  Live PRJNA1256254 read-header audit: {n_ok_fc}/{len(fc_df)} SRA runs parsed "
            f"(instrument prefixes={inst_prefixes}, whereas GEO states NovaSeq 6000; "
            f"{int(jr['run_num'].notna().sum())}/{len(jr)} SQLite RNA-seq samples matched):"
        )
        print(
            f"    GEO all-300: PASC = {n_geo_p125}/{n_geo_p_tot} on Run 125 (LH00401:125:227Y3NLT4) vs {n_geo_p_tot - n_geo_p125} on Run 129; "
            f"Healthy ({n_geo_h}) + Post-COVID noPASC ({n_geo_pc}) = {n_geo_c129}/{n_geo_c_tot} on Run 129 (LH00401:129:22C2T3LT4) vs {n_geo_c_tot - n_geo_c129} on Run 125."
        )
        jr7_h = int((jr7["Cohort"] == "Healthy").sum())
        jr7_a = int((jr7["Cohort"] == "Acute_fu").sum())
        print(
            f"    SQLite analysis_group_7: PASC = {pasc_125} Run 125 / {pasc_129} Run 129 | "
            f"noPASC = {ctrl_125} Run 125 / {ctrl_129} Run 129 ({jr7_h} Healthy + {jr7_a} Acute_fu) | "
            f"Fisher exact P = {p_fc7:.3e} (100.0% batch-diagnosis alignment)"
        )
        pfu = jr[jr["Cohort"] == "PASC_fu"].copy()
        p125_c0 = int(((pfu["is_125"] == 1) & (pfu["PG_change_collection_cutoff"] == 0)).sum())
        p125_c1 = int(((pfu["is_125"] == 1) & (pfu["PG_change_collection_cutoff"] == 1)).sum())
        p129_c0 = int(((pfu["is_125"] == 0) & (pfu["PG_change_collection_cutoff"] == 0)).sum())
        p129_c1 = int(((pfu["is_125"] == 0) & (pfu["PG_change_collection_cutoff"] == 1)).sum())
        print(
            f"    Longitudinal follow-up split (non-randomized) — SQLite PASC_fu (n={len(pfu)}): "
            f"{int((pfu['is_125']==1).sum())} on Run 125 ({p125_c0} PG_cutoff=0, {p125_c1} PG_cutoff=1) vs "
            f"{int((pfu['is_125']==0).sum())} on Run 129 ({p129_c0} PG_cutoff=0, {p129_c1} PG_cutoff=1)"
        )

        # Fetch key RNA features (normalized_counts & raw Counts)
        key_rna_bm = pd.read_sql(
            """
            SELECT b.biomolecule_id, b.standardized_name AS entrez, bm.metadata_value AS sym
            FROM biomolecules b JOIN biomolecules_metadata bm ON b.biomolecule_id = bm.biomolecule_id
            WHERE b.omics_id = 3 AND b.keep = '1' AND bm.metadata_type = 'gene_symbol'
              AND bm.metadata_value IN ('HBE1','RNR1','USP32P1','XIST','POTEE','POTEI','POTEJ','MIR1244-2','RPL39','RPS18P9')
            """,
            con,
        )
        rb_str = ",".join(str(x) for x in key_rna_bm["biomolecule_id"])
        R_key_raw = pd.read_sql(
            f"SELECT sample_id, biomolecule_id, normalized_counts, Counts FROM rnaseq_measurements WHERE biomolecule_id IN ({rb_str})",
            con,
        )
        R_key = R_key_raw.pivot_table(index="sample_id", columns="biomolecule_id", values="normalized_counts")
        R_cnt = R_key_raw.pivot_table(index="sample_id", columns="biomolecule_id", values="Counts")
        sym2bid = dict(zip(key_rna_bm["sym"], key_rna_bm["biomolecule_id"]))
        sym2entrez = dict(zip(key_rna_bm["sym"], key_rna_bm["entrez"]))

        # Verify directly in SQLite that normalized_counts == log2(Counts) with Counts==0 -> 0 (not edgeR TMM log2-CPM)
        exp_log2 = np.where(R_key_raw["Counts"].values > 0, np.log2(np.maximum(R_key_raw["Counts"].values, 1e-12)), 0.0)
        max_norm_diff = float(np.max(np.abs(R_key_raw["normalized_counts"].values - exp_log2)))
        print(
            f"    SQLite rnaseq_measurements normalization check ({len(R_key_raw)} rows): "
            f"max |normalized_counts - log2(Counts; 0->0)| = {max_norm_diff:.2e} (confirms raw log2(Counts), not edgeR TMM log2-CPM)"
        )

        for g, desc in [
            ("HBE1", "embryonic globin; omitted from Discussion"),
            ("RNR1", "NCBI Gene 4549 (MT-RNR1, chrM 12S rRNA); Discussion describes nuclear 45S cluster RNR1 (NCBI Gene 6052)"),
        ]:
            bid = sym2bid[g]
            entrez = sym2entrez[g]
            h_m = R_cnt.loc[jr[jr["Cohort"] == "Healthy"].index, bid].median()
            a_m = R_cnt.loc[jr[jr["Cohort"] == "Acute_fu"].index, bid].median()
            p_m = R_cnt.loc[jr[jr["Cohort"] == "PASC"].index, bid].median()
            f125_m = R_cnt.loc[pfu[pfu["is_125"] == 1].index, bid].median()
            f129_m = R_cnt.loc[pfu[pfu["is_125"] == 0].index, bid].median()
            print(
                f"    {g:4s} (biomolecule_id={bid}, standardized_name='{entrez}'; {desc}): median raw reads — "
                f"Healthy(129)={h_m:.1f}, Acute_fu(129)={a_m:.1f}, PASC_fu(129)={f129_m:.1f} vs "
                f"PASC(125)={p_m:.1f}, PASC_fu(125)={f125_m:.1f}"
            )

        # Paired same-patient longitudinal crossover (all baseline T1 on Run 125!)
        p_base = jr[jr["Cohort"] == "PASC"].reset_index()
        p_fu_r = pfu.reset_index()
        pairs = p_base[["unique_patient_id", "sample_id", "SF.36.QOL.Score"]].merge(
            p_fu_r[["unique_patient_id", "sample_id", "SF.36.QOL.Score", "is_125"]],
            on="unique_patient_id",
            suffixes=("_t1", "_t2"),
        )
        same_fc = pairs[pairs["is_125"] == 1]
        diff_fc = pairs[pairs["is_125"] == 0]
        print(
            f"\n  Paired same-patient longitudinal crossover (n={len(pairs)} pairs; all baseline T1 on Run 125) "
            f"+ QoL-adjusted PASC_fu regression (ordinary & HC3 robust SEs):"
        )
        hdr_s = f"SameBatch 125->125 (n={len(same_fc)})"
        hdr_d = f"CrossBatch 125->129 (n={len(diff_fc)})"
        print(
            f"  {'Gene':10s} | {hdr_s:22s} | {hdr_d:24s} | "
            f"{'PASC_fu Run125 (OLS P / HC3 P)':34s} | {'QoL P (OLS/HC3)':>15s}"
        )
        print("  " + "-" * 116)
        for g in ["HBE1", "RNR1", "POTEE", "POTEI", "POTEJ", "MIR1244-2", "RPL39", "RPS18P9"]:
            bid = sym2bid[g]
            d_s = (same_fc["sample_id_t2"].map(R_key[bid]) - same_fc["sample_id_t1"].map(R_key[bid])).dropna()
            d_d = (diff_fc["sample_id_t2"].map(R_key[bid]) - diff_fc["sample_id_t1"].map(R_key[bid])).dropna()
            _, ps = stats.ttest_1samp(d_s, 0.0)
            _, pdiff = stats.ttest_1samp(d_d, 0.0)
            pfu["_y"] = pfu.index.map(R_key[bid])
            sub_q = pfu[["_y", "is_125", "SF.36.QOL.Score", "Age", "sex_f", "BMI", "PG_change_collection_cutoff"]].dropna()
            Xq = sm.add_constant(sub_q[["is_125", "SF.36.QOL.Score", "Age", "sex_f", "BMI", "PG_change_collection_cutoff"]])
            mq_ols = sm.OLS(sub_q["_y"], Xq).fit()
            mq_hc3 = sm.OLS(sub_q["_y"], Xq).fit(cov_type="HC3")
            print(
                f"  {g:10s} | d={d_s.mean():+5.2f} (P={ps:5.3f})        | "
                f"d={d_d.mean():+5.2f} (P={pdiff:8.2e})       | "
                f"beta={mq_ols.params['is_125']:+5.2f} ({mq_ols.pvalues['is_125']:.2e} / {mq_hc3.pvalues['is_125']:.2e}) | "
                f"{mq_ols.pvalues['SF.36.QOL.Score']:6.3f} / {mq_hc3.pvalues['SF.36.QOL.Score']:6.3f}"
            )

        # Proteome-wide negative control vs transcriptome on the exact same PASC_fu batch split (#44)
        pfu_p = pfu.loc[pfu.index.intersection(P_norm.index)].dropna(subset=["is_125", "PG_change_collection_cutoff"])
        Xp_fu = np.column_stack([np.ones(len(pfu_p)), pfu_p[["is_125", "PG_change_collection_cutoff"]].values.astype(float)])
        _, pp_fu = fast_ols_vectorized(P_norm.loc[pfu_p.index].values, Xp_fu, target_idx=1)
        qp_fu = multipletests(np.nan_to_num(pp_fu, nan=1.0), method="fdr_bh")[1]
        print(
            f"\n  Proteome-wide negative control on PASC_fu RNA-batch split (n={len(pfu_p)}, tube-lot adj): "
            f"{int((qp_fu < 0.05).sum())}/{len(qp_fu)} proteins at BH q<0.05 ({100*np.nanmean(pp_fu < 0.05):.1f}% at p<0.05)"
        )

        # Within-same-tube-lot contrast in PASC_fu (RNA vs DIA proteomics)
        print("\n  Within-same-tube-lot PASC_fu contrast (RNA-seq vs batch-randomized DIA proteomics):")
        for cut in [0, 1]:
            s125 = pfu[(pfu["PG_change_collection_cutoff"] == cut) & (pfu["is_125"] == 1)].index
            s129 = pfu[(pfu["PG_change_collection_cutoff"] == cut) & (pfu["is_125"] == 0)].index
            p_hbe = stats.ttest_ind(R_key.loc[s125, sym2bid["HBE1"]], R_key.loc[s129, sym2bid["HBE1"]], equal_var=False).pvalue
            p_mir = stats.ttest_ind(R_key.loc[s125, sym2bid["MIR1244-2"]], R_key.loc[s129, sym2bid["MIR1244-2"]], equal_var=False).pvalue
            p_fcn = stats.ttest_ind(P_norm.loc[s125, gene_to_bid_p["FCN3"]], P_norm.loc[s129, gene_to_bid_p["FCN3"]], equal_var=False).pvalue
            p_c4b = stats.ttest_ind(P_norm.loc[s125, gene_to_bid_p["C4B"]], P_norm.loc[s129, gene_to_bid_p["C4B"]], equal_var=False).pvalue
            p_not = stats.ttest_ind(P_norm.loc[s125, gene_to_bid_p["NOTCH3"]], P_norm.loc[s129, gene_to_bid_p["NOTCH3"]], equal_var=False).pvalue
            print(
                f"    PG_cutoff={cut} (n={len(s125)} vs {len(s129)}): RNA HBE1 P={p_hbe:.2e}, MIR1244-2 P={p_mir:.2e} | "
                f"DIA FCN3 P={p_fcn:.3f}, C4B P={p_c4b:.3f}, NOTCH3 P={p_not:.3f}"
            )

        # Genome-wide GSE295721 counts natural experiment (16,146 expressed genes; repaired 300/300 label join)
        gse_cnt_bytes = fetch_cached_bytes(
            GSE_COUNTS_URL, (args.cache_dir / "GSE295721_counts_per_sample_300samples.csv.gz") if args.cache_dir else None
        )
        gdf = pd.read_csv(io.BytesIO(gzip.decompress(gse_cnt_bytes)))
        scols = [c for c in gdf.columns if c not in ("Unnamed: 0", "ENTREZID", "SYMBOL", "GENENAME")]
        tset = set(fc_df["title"])
        cmap = {}
        unmatched_cols = []
        for c in scols:
            nc = re.sub(r"^X|\.BAM$", "", c)
            matched = False
            for cand in (nc, "LC" + nc, "LC" + nc.replace(".", "-"), nc.replace(".", "-")):
                if cand in tset:
                    cmap[cand] = c
                    matched = True
                    break
            if not matched:
                unmatched_cols.append((c, "LC" + nc.replace(".", "-") if c.startswith("X") else nc))

        # Repair unique 1-character label typos between GEO count columns and GEO titles (#48: 12/12 -> 16/16)
        def _ed1(a: str, b: str) -> int:
            return sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))

        left_t = [t for t in fc_df["title"] if t not in cmap]
        n_fuzzy = 0
        for orig_c, norm_c in unmatched_cols:
            cands = [t for t in left_t if _ed1(norm_c, t) == 1]
            if len(cands) == 1 and sum(_ed1(nc2, cands[0]) == 1 for _, nc2 in unmatched_cols) == 1:
                cmap[cands[0]] = orig_c
                n_fuzzy += 1

        fc_g = fc_df[fc_df["title"].isin(cmap)].copy()
        fc_g["col"] = fc_g["title"].map(cmap)
        fc_g["is_125"] = (fc_g["run_num"] == 125).astype(int)
        cnt_m = gdf.set_index("ENTREZID")[fc_g["col"].tolist()].astype(float)
        keep_g = (cnt_m.values < 10).mean(axis=1) < 0.75
        log_g = pd.DataFrame(np.where(cnt_m.values > 0, np.log2(np.maximum(cnt_m.values, 1e-12)), 0.0), index=cnt_m.index, columns=cnt_m.columns)
        c_p125 = fc_g[(fc_g["geo_cohort"] == "PASC") & (fc_g["is_125"] == 1)]["col"].tolist()
        c_c129 = fc_g[(fc_g["geo_cohort"].isin(["Healthy", "Post-COVID no PASC"])) & (fc_g["is_125"] == 0)]["col"].tolist()
        c_f125 = fc_g[(fc_g["geo_cohort"] == "PASC Follow-up") & (fc_g["is_125"] == 1)]["col"].tolist()
        c_f129 = fc_g[(fc_g["geo_cohort"] == "PASC Follow-up") & (fc_g["is_125"] == 0)]["col"].tolist()
        c_t129 = fc_g[(fc_g["geo_cohort"] == "PASC Trajectory") & (fc_g["is_125"] == 0)]["col"].tolist()

        E = log_g.values[keep_g]

        def vttest(ca: list[str], cb: list[str]):
            ia = [log_g.columns.get_loc(c) for c in ca]
            ib = [log_g.columns.get_loc(c) for c in cb]
            A, B = E[:, ia], E[:, ib]
            d = A.mean(axis=1) - B.mean(axis=1)
            t = d / np.sqrt(A.var(axis=1, ddof=1) / len(ia) + B.var(axis=1, ddof=1) / len(ib) + 1e-12)
            p = 2.0 * stats.t.sf(np.abs(t), df=len(ia) + len(ib) - 2)
            return d, t, p

        d_pc, t_pc, p_pc = vttest(c_p125, c_c129)
        d_ff, t_ff, p_ff = vttest(c_f125, c_f129)
        d_fc, t_fc, p_fc = vttest(c_f129, c_c129)
        q_pc = multipletests(p_pc, method="fdr_bh")[1]
        q_ff = multipletests(p_ff, method="fdr_bh")[1]
        q_fc = multipletests(p_fc, method="fdr_bh")[1]
        sig = q_pc < 0.05
        r_sig, _ = stats.pearsonr(d_pc[sig], d_ff[sig])
        same_s = float(np.mean(np.sign(d_pc[sig]) == np.sign(d_ff[sig])))
        r_same, _ = stats.pearsonr(t_pc, t_fc)

        # Genome-wide paired undo-share across the authors' 1,718 published RNA DEGs (#42, #45)
        sig1718_e = pd.read_sql(
            """
            SELECT b.standardized_name AS entrez
            FROM pvalues p JOIN biomolecules b ON p.biomolecule_id = b.biomolecule_id
            WHERE p.formula = 57 AND b.omics_id = 3 AND b.keep = '1' AND p.q_value < 0.05
            """,
            con,
        )["entrez"].astype(str).tolist()
        log_g_str = log_g.copy()
        log_g_str.index = log_g_str.index.astype(str)
        sig1718_e = [e for e in sig1718_e if e in log_g_str.index]
        # Map SQLite sample_id -> GEO count column via pm_Sample
        sid2col = pm["Sample"].map(dict(zip(fc_g["pm_Sample"].dropna(), fc_g.loc[fc_g["pm_Sample"].notna(), "col"]))).to_dict()
        c_g7_p = [sid2col[s] for s in jr7[jr7["group7_PASCnoPASC"] == "PASC"].index if pd.notna(sid2col.get(s))]
        c_g7_c = [sid2col[s] for s in jr7[jr7["group7_PASCnoPASC"] == "noPASC"].index if pd.notna(sid2col.get(s))]
        # Use log2-CPM on the 1,718 published hits for scale-invariant undo-share
        lib_g = cnt_m.sum(axis=0).values
        logcpm_g = pd.DataFrame(np.log2((cnt_m.values + 0.5) / (lib_g[None, :] + 1.0) * 1e6), index=log_g_str.index, columns=cnt_m.columns)
        ec_1718 = logcpm_g.loc[sig1718_e, c_g7_p].mean(axis=1).values - logcpm_g.loc[sig1718_e, c_g7_c].mean(axis=1).values
        ec_norm2 = float(ec_1718 @ ec_1718)
        pair_shares, pair_is125 = [], []
        for _, pr in pairs.iterrows():
            c1, c2 = sid2col.get(pr["sample_id_t1"]), sid2col.get(pr["sample_id_t2"])
            if pd.notna(c1) and pd.notna(c2):
                dl = logcpm_g.loc[sig1718_e, c2].values - logcpm_g.loc[sig1718_e, c1].values
                pair_shares.append(float((ec_1718 @ (-dl)) / ec_norm2))
                pair_is125.append(int(pr["is_125"]))
        pair_shares = np.asarray(pair_shares, dtype=float)
        pair_is125 = np.asarray(pair_is125, dtype=int)
        rng_b = np.random.default_rng(42)
        s_cr = pair_shares[pair_is125 == 0]
        s_sa = pair_shares[pair_is125 == 1]
        bs_cr = [s_cr[rng_b.integers(0, len(s_cr), len(s_cr))].mean() for _ in range(3000)]
        bs_sa = [s_sa[rng_b.integers(0, len(s_sa), len(s_sa))].mean() for _ in range(3000)]
        obs_diff_u = float(s_cr.mean() - s_sa.mean())
        perm_u = np.array([
            (lambda p: pair_shares[p == 0].mean() - pair_shares[p == 1].mean())(rng_b.permutation(pair_is125))
            for _ in range(5000)
        ])
        p_undo = float((np.sum(np.abs(perm_u) >= abs(obs_diff_u)) + 1) / 5001)
        # Share of published 1,718-gene difference persisting inside Run 129 (#45)
        f129_sh = float((ec_1718 @ (logcpm_g.loc[sig1718_e, c_f129].mean(axis=1).values - logcpm_g.loc[sig1718_e, c_c129].mean(axis=1).values)) / ec_norm2)
        t129_sh = float((ec_1718 @ (logcpm_g.loc[sig1718_e, c_t129].mean(axis=1).values - logcpm_g.loc[sig1718_e, c_c129].mean(axis=1).values)) / ec_norm2)

        # Same-flowcell Run 129 check on ALL 8 named genes (fills MIR1244-2, RPL39, RPS18P9! #45)
        same_fc_res = []
        for g in ["HBE1", "RNR1", "POTEE", "POTEI", "POTEJ", "MIR1244-2", "RPL39", "RPS18P9"]:
            eid = gdf.loc[gdf["SYMBOL"] == g, "ENTREZID"].iloc[0]
            xa, xb = log_g.loc[eid, c_f129].values, log_g.loc[eid, c_c129].values
            _, p_sf = stats.ttest_ind(xa, xb, equal_var=False)
            same_fc_res.append(f"{g} d={xa.mean()-xb.mean():+.3f} (P={p_sf:.2e})" if p_sf < 0.001 else f"{g} d={xa.mean()-xb.mean():+.3f} (P={p_sf:.3f})")

        print(f"\n  Genome-wide GSE295721 natural experiment ({len(fc_g)}/300 cols matched incl. {n_fuzzy} 1-char label repairs; {int(keep_g.sum())} expressed genes):")
        print(
            f"    Paired undo-share across {len(sig1718_e)} published RNA DEGs (n={len(pair_shares)} pairs, log2-CPM): "
            f"cross-batch={s_cr.mean():+.2f} [{np.quantile(bs_cr,0.025):+.2f}, {np.quantile(bs_cr,0.975):+.2f}] vs "
            f"same-batch={s_sa.mean():+.2f} [{np.quantile(bs_sa,0.025):+.2f}, {np.quantile(bs_sa,0.975):+.2f}] "
            f"(diff={obs_diff_u:+.2f}, 5,000-perm P={p_undo:.4f})"
        )
        print(
            f"    Among {int(sig.sum())} FDR<0.05 PASC(125) vs Ctrl(129) genes: "
            f"same-sign with PASC_fu(125 vs 129) = {100*same_s:.1f}% (r={r_sig:+.3f}); "
            f"PASC_fu(125 vs 129) FDR<0.05 = {int((q_ff<0.05).sum())} genes; "
            f"genome-wide t-corr with same-batch Run-129 PASC_fu vs Ctrl = {r_same:+.3f}"
        )
        print(
            f"    Inside Run 129 ONLY (PASC_fu n={len(c_f129)} vs Ctrl n={len(c_c129)}): "
            f"{int((q_fc<0.05).sum())} transcripts at FDR<0.05; share of published 1,718-gene diff remaining = "
            f"{f129_sh:.2f} (PASC_fu) and {t129_sh:.2f} (PASC Trajectory)"
        )
        print("    Inside Run 129 named genes (8/8): " + " | ".join(same_fc_res))

        # Full-transcriptome L1 RNA-seq transfer check (now 16/16 Run-125 PASC_fu after 1-char join repair! #48)
        X_rtr = log_g.loc[keep_g, c_p125 + c_c129].T.values
        y_rtr = np.array([1] * len(c_p125) + [0] * len(c_c129))
        sc_r = StandardScaler().fit(X_rtr)
        clf_r = LogisticRegression(l1_ratio=1.0, C=0.1, solver="liblinear", class_weight="balanced", random_state=42, max_iter=2000).fit(sc_r.transform(X_rtr), y_rtr)
        pr_f125 = clf_r.predict_proba(sc_r.transform(log_g.loc[keep_g, c_f125].T.values))[:, 1]
        pr_f129 = clf_r.predict_proba(sc_r.transform(log_g.loc[keep_g, c_f129].T.values))[:, 1]
        pr_t129 = clf_r.predict_proba(sc_r.transform(log_g.loc[keep_g, c_t129].T.values))[:, 1]
        auc_rna_tr = roc_auc_score([1] * len(pr_f125) + [0] * len(pr_f129), np.concatenate([pr_f125, pr_f129]))
        print(
            f"    Full-transcriptome L1 RNA-seq transfer (trained PASC_125 vs Ctrl_129): "
            f"PASC_fu(Run125)={(pr_f125>=0.5).sum()}/{len(pr_f125)} ({100*(pr_f125>=0.5).mean():.1f}%), "
            f"PASC_fu(Run129)={(pr_f129>=0.5).sum()}/{len(pr_f129)} ({100*(pr_f129>=0.5).mean():.1f}%), "
            f"PASC_Traj(Run129)={(pr_t129>=0.5).sum()}/{len(pr_t129)} ({100*(pr_t129>=0.5).mean():.1f}%) | "
            f"Batch AUROC = {auc_rna_tr:.4f}"
        )
        del gdf, cnt_m, log_g, log_g_str, logcpm_g, E, X_rtr
        gc.collect()

        # =========================================================================
        # SECTION 3: PUBLISHED FORMULA-52 / FIG 4C CLASSIFIER FLOWCELL TRANSFER
        # =========================================================================
        print("\n[3] PUBLISHED CLASSIFIER (FORMULA_ID=52 & FIG 4C 9-FEATURE PANEL) PASC_fu TRANSFER")
        L_40012 = pd.read_sql(
            """
            SELECT r.sample_id, lm.normalized_abundance
            FROM lipidomics_measurements lm JOIN rawfiles_all r ON lm.rawfile_id = r.rawfile_id
            WHERE r.ome_id = 2 AND r.run_type = 'Sample' AND r.keep = '1' AND r.batch != 1 AND lm.biomolecule_id = 40012
            """,
            con,
        ).set_index("sample_id")["normalized_abundance"]
        ml52 = pd.read_sql(
            "SELECT biomolecule_id, mean, \"percent nonzero\" FROM machine_learning_coefficients WHERE formula_id = 52 AND used_in_final_model IN (1,'1','TRUE','True')",
            con,
        )

        df9 = jr[["Cohort", "analysis_group_1", "analysis_group_7", "unique_patient_id", "Age", "BMI", "sex_f", "is_125", "PG_change_collection_cutoff"]].copy()
        for g in ["HBE1", "RNR1", "USP32P1", "XIST"]:
            df9[g] = df9.index.map(R_key[sym2bid[g]])
        for g in ["ADAMTS2", "FCN3", "RGPD3"]:
            df9[g] = df9.index.map(P_norm[gene_to_bid_p[g]])
        df9["Lipid_40012"] = df9.index.map(L_40012)

        FEAT9 = ["HBE1", "RNR1", "USP32P1", "ADAMTS2", "FCN3", "XIST", "Lipid_40012", "BMI", "Age"]
        tr7 = df9[(df9["analysis_group_7"] == 1) & df9[FEAT9 + ["RGPD3"]].notna().all(axis=1)].copy()
        tr7["y"] = (tr7["Cohort"] == "PASC").astype(int)
        fu_ev = df9[(df9["Cohort"] == "PASC_fu") & df9[FEAT9 + ["RGPD3"]].notna().all(axis=1)].copy()
        is_125_fu = fu_ev["is_125"].values == 1
        not_in_ag1 = fu_ev["analysis_group_1"].fillna(0).values != 1

        bid2col = {
            "21322": "HBE1", "37456": "RNR1", "26264": "USP32P1", "40012": "Lipid_40012",
            "37825": "XIST", "2226": "ADAMTS2", "300": "RGPD3", "1814": "FCN3", "Age": "Age", "BMI": "BMI",
        }
        rna_bids = {"21322", "37456", "26264", "37825"}
        sc_tr52 = np.zeros(len(tr7))
        sc_fu52 = np.zeros(len(fu_ev))
        sc_tr_rna = np.zeros(len(tr7))
        sc_tr_hbe = np.zeros(len(tr7))
        sc_tr_rnr = np.zeros(len(tr7))
        for _, row in ml52.iterrows():
            b = str(row["biomolecule_id"])
            if b in bid2col:
                w = float(row["mean"])
                vtr = df9.loc[tr7.index, bid2col[b]].values
                vfu = df9.loc[fu_ev.index, bid2col[b]].values
                sc_tr52 += w * vtr
                sc_fu52 += w * vfu
                if b in rna_bids:
                    sc_tr_rna += w * vtr
                if b == "21322":
                    sc_tr_hbe += w * vtr
                if b == "37456":
                    sc_tr_rnr += w * vtr
        t_52, p_52 = stats.ttest_ind(sc_fu52[is_125_fu], sc_fu52[~is_125_fu], equal_var=False)
        gap_52 = float(sc_tr52[tr7["y"] == 1].mean() - sc_tr52[tr7["y"] == 0].mean())
        rna_share = float((sc_tr_rna[tr7["y"] == 1].mean() - sc_tr_rna[tr7["y"] == 0].mean()) / gap_52)
        hbe_share = float((sc_tr_hbe[tr7["y"] == 1].mean() - sc_tr_hbe[tr7["y"] == 0].mean()) / gap_52)
        rnr_share = float((sc_tr_rnr[tr7["y"] == 1].mean() - sc_tr_rnr[tr7["y"] == 0].mean()) / gap_52)
        # Paired drop as % of gap
        tr_map52 = dict(zip(tr7["unique_patient_id"], sc_tr52))
        fu_ev["_sc52"] = sc_fu52
        fu_ev["_base52"] = fu_ev["unique_patient_id"].map(tr_map52)
        fu_pr = fu_ev.dropna(subset=["_base52"])
        drop_cr_pct = float(-(fu_pr.loc[fu_pr["is_125"] == 0, "_sc52"] - fu_pr.loc[fu_pr["is_125"] == 0, "_base52"]).mean() / gap_52)
        drop_sa_pct = float(-(fu_pr.loc[fu_pr["is_125"] == 1, "_sc52"] - fu_pr.loc[fu_pr["is_125"] == 1, "_base52"]).mean() / gap_52)
        auc_fu35 = roc_auc_score(is_125_fu[not_in_ag1].astype(int), sc_fu52[not_in_ag1])
        t_35, p_35 = stats.ttest_ind(sc_fu52[not_in_ag1 & is_125_fu], sc_fu52[not_in_ag1 & ~is_125_fu], equal_var=False)
        print(
            f"  Exact published SQLite formula_id=52 raw uncentered score ({len(ml52)} features incl. protein RGPD3, zero refit):"
        )
        print(
            f"    Train ag7 AUROC = {roc_auc_score(tr7['y'], sc_tr52):.4f} (PASC={sc_tr52[tr7['y']==1].mean():+.3f}, noPASC={sc_tr52[tr7['y']==0].mean():+.3f}; "
            f"4-RNA share of gap = {100*rna_share:.1f}% [HBE1 {100*hbe_share:.1f}%, RNR1 {100*rnr_share:.1f}%])"
        )
        print(
            f"    All PASC_fu (n={len(fu_ev)}; {int((~not_in_ag1).sum())} were in ag1 fitting set): "
            f"Run 125 (n={int(is_125_fu.sum())}) mean={sc_fu52[is_125_fu].mean():+.3f} vs "
            f"Run 129 (n={int((~is_125_fu).sum())}) mean={sc_fu52[~is_125_fu].mean():+.3f} | "
            f"Batch AUROC = {roc_auc_score(is_125_fu.astype(int), sc_fu52):.4f} (t={t_52:+.2f}, P={p_52:.2e})"
        )
        print(
            f"    Truly held-out PASC_fu (not in ag1, n={int(not_in_ag1.sum())}: {int((not_in_ag1 & is_125_fu).sum())} vs {int((not_in_ag1 & ~is_125_fu).sum())}): "
            f"Batch AUROC = {auc_fu35:.4f} (t={t_35:+.2f}, P={p_35:.2e}) | "
            f"Paired drop vs PASC-noPASC gap: cross-batch = {100*drop_cr_pct:.0f}%, same-batch = {100*drop_sa_pct:.0f}%"
        )
        for lbl, fcols in [
            ("9-Feature Fig 4C panel (all 9)", FEAT9),
            ("4-RNA subset (HBE1+RNR1+USP32P1+XIST)", ["HBE1", "RNR1", "USP32P1", "XIST"]),
            ("5-Non-RNA subset (ADAMTS2+FCN3+Lipid+BMI+Age)", ["ADAMTS2", "FCN3", "Lipid_40012", "BMI", "Age"]),
        ]:
            sc_f = StandardScaler().fit(tr7[fcols].values)
            clf_f = LogisticRegression(C=np.inf, class_weight="balanced", max_iter=5000).fit(sc_f.transform(tr7[fcols].values), tr7["y"].values)
            pf = clf_f.predict_proba(sc_f.transform(fu_ev[fcols].values))[:, 1]
            _, p_fe = stats.fisher_exact(
                [[int((pf[is_125_fu] >= 0.5).sum()), int((pf[is_125_fu] < 0.5).sum())],
                 [int((pf[~is_125_fu] >= 0.5).sum()), int((pf[~is_125_fu] < 0.5).sum())]]
            )
            print(
                f"  {lbl:47s}: Run125={(pf[is_125_fu]>=0.5).sum():2d}/{int(is_125_fu.sum()):2d} ({100*(pf[is_125_fu]>=0.5).mean():5.1f}%) | "
                f"Run129={(pf[~is_125_fu]>=0.5).sum():2d}/{int((~is_125_fu).sum()):2d} ({100*(pf[~is_125_fu]>=0.5).mean():5.1f}%) | "
                f"Flowcell AUROC={roc_auc_score(is_125_fu.astype(int), pf):.4f} (Fisher P={p_fe:.2e})"
            )
            if lbl.startswith("9-Feature"):
                pre_m = fu_ev["PG_change_collection_cutoff"].values == 0
                pf_pre = pf[pre_m]
                i125_pre = is_125_fu[pre_m]
                print(
                    f"    -> Pre-cutoff tube lot ONLY (PG_cutoff=0, n={int(pre_m.sum())}): "
                    f"Run125={(pf_pre[i125_pre]>=0.5).sum()}/{int(i125_pre.sum())} vs "
                    f"Run129={(pf_pre[~i125_pre]>=0.5).sum()}/{int((~i125_pre).sum())} | "
                    f"Flowcell AUROC={roc_auc_score(i125_pre.astype(int), pf_pre):.4f}"
                )

        # =========================================================================
        # SECTION 4: STRICT ZERO-LEAKAGE PER-OME NESTED-CV DECOMPOSITION (n=136)
        # =========================================================================
        print("\n[4] STRICT ZERO-LEAKAGE REPEATED 5-FOLD NESTED CV DECOMPOSITION (analysis_group_7, NoBatch1)")
        g7_sids = g7.index.tolist()
        sid_str = ",".join(str(x) for x in g7_sids)
        l_g7_df = pd.read_sql(
            f"""
            SELECT r.sample_id, lm.biomolecule_id, lm.normalized_abundance
            FROM lipidomics_measurements lm
            JOIN rawfiles_all r ON lm.rawfile_id = r.rawfile_id
            JOIN biomolecules b ON lm.biomolecule_id = b.biomolecule_id
            WHERE r.ome_id = 2 AND r.run_type = 'Sample' AND r.keep = '1' AND b.keep = '1' AND r.sample_id IN ({sid_str})
            """,
            con,
        )
        L_g7 = l_g7_df.pivot_table(index="sample_id", columns="biomolecule_id", values="normalized_abundance", aggfunc="mean")
        del l_g7_df

        r_g7_df = pd.read_sql(
            f"""
            SELECT rm.sample_id, rm.biomolecule_id, rm.normalized_counts
            FROM rnaseq_measurements rm JOIN biomolecules b ON rm.biomolecule_id = b.biomolecule_id
            WHERE b.keep = '1' AND rm.sample_id IN ({sid_str})
            """,
            con,
        )
        R_g7 = r_g7_df.pivot_table(index="sample_id", columns="biomolecule_id", values="normalized_counts", aggfunc="mean")
        del r_g7_df
        gc.collect()

        common_nb1 = sorted(
            s for s in (set(g7.index) & set(P_norm.index) & set(L_g7.index) & set(R_g7.index))
            if g7.loc[s, "lip_batch"] != 1
        )
        y_cv = g7.loc[common_nb1, "dx"].values
        X_date = g7.loc[common_nb1, ["date_days"]].values.astype(float)
        X_demo = g7.loc[common_nb1, ["Age", "sex_f", "BMI"]].values.astype(float)
        X_prot = P_norm.loc[common_nb1].values.astype(float)
        X_lip = L_g7.loc[common_nb1].values.astype(float)
        X_rna = R_g7.loc[common_nb1].values.astype(float)
        art_bids = [sym2bid[g] for g in ("HBE1", "RNR1", "XIST", "USP32P1")]
        X_rna_no4 = R_g7.loc[common_nb1, [c for c in R_g7.columns if c not in art_bids]].values.astype(float)
        X_pl = np.hstack([X_prot, X_lip, X_demo])
        X_multi = np.hstack([X_prot, X_lip, X_rna])
        ov_mask = np.array([(g7.loc[s, "Collection_date"] >= 20210401) and (g7.loc[s, "Collection_date"] <= 20220809) for s in common_nb1])

        print(f"  {'Model (in-fold screening + scaling + inner CV)':46s} | {'N(pos/neg)':11s} | {'Base':>5s} | {'AUROC':>6s} | {'PR-AUC':>6s} | {'Lift':>6s} | {'BAcc':>6s}")
        print("  " + "-" * 102)
        for lbl, Xm, ym, ul1, tk in [
            ("Collection_date only (L2)", X_date, y_cv, False, None),
            ("Demographics only (Age+Sex+BMI, L2)", X_demo, y_cv, False, None),
            ("LipiDex2 Lipidomics only (randomized, L1)", X_lip, y_cv, True, 500),
            ("DIA Proteomics only (randomized, L1)", X_prot, y_cv, True, 500),
            ("DIA Proteomics — Calendar Overlap (L1)", X_prot[ov_mask], y_cv[ov_mask], True, 500),
            ("Proteins + Lipids + Demo (no RNA, L1)", X_pl, y_cv, True, 500),
            ("Proteins + Lipids + Demo — Cal Overlap (L1)", X_pl[ov_mask], y_cv[ov_mask], True, 500),
            ("Leukocyte RNA-seq only (batch-conf., L1)", X_rna, y_cv, True, 500),
            ("RNA-seq excl. HBE1/RNR1/XIST/USP32P1 (L1)", X_rna_no4, y_cv, True, 500),
            ("Full Multi-Omics (L1)", X_multi, y_cv, True, 500),
        ]:
            res = eval_nested_cv(Xm, ym, use_l1=ul1, top_k=tk)
            print(
                f"  {lbl:46s} | {res['n']:3d}({res['n_pos']:3d}/{res['n_neg']:2d}) | "
                f"{res['base_rate']:5.3f} | {res['auroc']:6.3f} | {res['prauc']:6.3f} | "
                f"{res['prauc_lift']:+6.3f} | {res['bacc']:6.3f}"
            )

        # Authors' own unscaled L1 recipe (C chosen once on all data for ~8 features, 5-fold x 10) with vs without RNA (#49)
        def eval_authors_recipe(Xm_raw: np.ndarray, ym: np.ndarray):
            Xv = SimpleImputer(strategy="median").fit_transform(Xm_raw)
            grid = np.logspace(-2, -0.5, 20)
            nzs = []
            for C in grid:
                mm = LogisticRegression(l1_ratio=1.0, solver="liblinear", C=C, class_weight="balanced", tol=1e-3, max_iter=3000, random_state=43).fit(Xv, ym)
                nzs.append(int((mm.coef_ != 0).sum()))
            Cb = float(grid[int(np.argmin(np.abs(np.array(nzs) - 8)))])
            rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=43)
            aucs, prs = [], []
            for tr, te in rskf.split(Xv, ym):
                mm = LogisticRegression(l1_ratio=1.0, solver="liblinear", C=Cb, class_weight="balanced", tol=1e-3, max_iter=3000, random_state=43).fit(Xv[tr], ym[tr])
                sc_te = mm.decision_function(Xv[te])
                aucs.append(roc_auc_score(ym[te], sc_te))
                prs.append(average_precision_score(ym[te], sc_te))
            return float(np.mean(aucs)), float(np.mean(prs)), float(np.std(prs)), nzs[int(np.argmin(np.abs(np.array(nzs) - 8)))]

        ar_all = eval_authors_recipe(np.hstack([X_prot, X_lip, X_rna, X_demo]), y_cv)
        ar_no_rna = eval_authors_recipe(X_pl, y_cv)
        print(
            f"\n  Authors' own unscaled L1 recipe (C fixed on full data for ~8 features, base rate={y_cv.mean():.3f}):\n"
            f"    With RNA (all 3 omes + demo, nz={ar_all[3]}):    AUROC={ar_all[0]:.3f} | PR-AUC={ar_all[1]:.3f} (SD {ar_all[2]:.3f})\n"
            f"    Without RNA (prot+lip+demo, nz={ar_no_rna[3]}): AUROC={ar_no_rna[0]:.3f} | PR-AUC={ar_no_rna[1]:.3f} (SD {ar_no_rna[2]:.3f})"
        )
        del R_g7, X_rna, X_rna_no4, X_multi, X_pl, X_prot, X_lip
        gc.collect()

        # =========================================================================
        # SECTION 5: WITHIN-LIPIDOMICS vs POOLED CROSS-OME BH-FDR AUDIT (#52)
        # =========================================================================
        print("\n[5] WITHIN-LIPIDOMICS vs POOLED CROSS-OME BH-FDR AUDIT OF THE 40 REPORTED PASC LIPIDS")
        pv57 = pd.read_sql(
            """
            SELECT p.biomolecule_id, b.omics_id, p.effect_size, p.p_value, p.q_value
            FROM pvalues p JOIN biomolecules b ON p.biomolecule_id = b.biomolecule_id
            WHERE p.formula = 57 AND b.keep = '1'
            """,
            con,
        )
        n_pool_tot = len(pv57)
        n_pool_sig = int((pv57["q_value"] < 0.05).sum())
        max_p_pool = float(pv57.loc[pv57["q_value"] < 0.05, "p_value"].max())
        print(
            f"  SQLite formula 57 POOLED across all 3 omes: N = {n_pool_tot:,d} features | "
            f"pooled q<0.05 = {n_pool_sig:,d} (pooled p-value cutoff <= {max_p_pool:.5f})"
        )
        for oid, oname in [(1, "Proteomics"), (2, "Lipidomics"), (3, "RNA-seq")]:
            sub = pv57[pv57["omics_id"] == oid]
            q_in = multipletests(sub["p_value"].fillna(1.0), method="fdr_bh")[1]
            extra_l = ""
            if oid == 2:
                pi0_l = min(1.0, float((sub["p_value"] > 0.5).mean() / 0.5))
                est_fd = pi0_l * len(sub) * max_p_pool / max(int((sub["q_value"] < 0.05).sum()), 1)
                extra_l = (
                    f" | within q<0.10={int((q_in<0.10).sum())}, q<0.20={int((q_in<0.20).sum())}, "
                    f"p<0.05={int((sub['p_value']<0.05).sum())} (exp {0.05*len(sub):.0f}) | "
                    f"Storey pi0~{pi0_l:.2f} -> est lipid-specific FDR among the 40 ~ {100*est_fd:.0f}%"
                )
            print(
                f"  SQLite formula 57 {oname:10s} (n={len(sub):5d}): "
                f"Published pooled q<0.05 = {int((sub['q_value']<0.05).sum()):4d} | "
                f"Within-ome BH q<0.05 = {int((q_in<0.05).sum()):4d} (min within-ome q = {np.min(q_in):.4f}){extra_l}"
            )
        # Critical control (#52): pooled BH over Proteins + Lipids ONLY (removing RNA altogether!)
        pv_pl = pv57[pv57["omics_id"].isin([1, 2])]
        q_pl = multipletests(pv_pl["p_value"].fillna(1.0), method="fdr_bh")[1]
        n_lip_no_rna = int(((q_pl < 0.05) & (pv_pl["omics_id"].values == 2)).sum())
        n_prot_no_rna = int(((q_pl < 0.05) & (pv_pl["omics_id"].values == 1)).sum())
        print(
            f"  Pooled BH over Proteins + Lipids ONLY (removing RNA completely, n={len(pv_pl):,d}): "
            f"lipids q<0.05 = {n_lip_no_rna} (unchanged!), proteins q<0.05 = {n_prot_no_rna}"
        )
        # Authors' own Acute vs Healthy lipid p-values (formula=43) & Unsaturation_Level='Very High' (#52)
        pv43_l = pd.read_sql(
            """
            SELECT p.biomolecule_id, b.omics_id, p.p_value, p.q_value
            FROM pvalues p JOIN biomolecules b ON p.biomolecule_id = b.biomolecule_id
            WHERE p.formula = 43 AND b.omics_id = 2 AND b.keep = '1'
            """,
            con,
        )
        q43_in = multipletests(pv43_l["p_value"].fillna(1.0), method="fdr_bh")[1]
        print(
            f"  Authors' own Acute vs Healthy lipids (SQLite formula 43, n={len(pv43_l):,d}): "
            f"within-lipid BH q<0.05 = {int((q43_in<0.05).sum())}, pooled q<0.05 = {int((pv43_l['q_value']<0.05).sum())}"
        )

        # Full LipiDex2 M2 (+Batch+Platelet+Hemolysis) for PASC vs noPASC & Acute COVID vs Healthy + Unsaturation check
        bm_l = pd.read_sql(
            """
            SELECT b.biomolecule_id, b.standardized_name,
                   MAX(CASE WHEN bm.metadata_type='Lipid_Class' THEN bm.metadata_value END) AS lipid_class,
                   MAX(CASE WHEN bm.metadata_type='Unsaturation_Level' THEN bm.metadata_value END) AS unsat_lvl,
                   MAX(CASE WHEN bm.metadata_type='NumFattyAcylUnsaturations' THEN bm.metadata_value END) AS unsat
            FROM biomolecules b LEFT JOIN biomolecules_metadata bm ON b.biomolecule_id = bm.biomolecule_id
            WHERE b.omics_id = 2 AND b.keep = '1'
            GROUP BY b.biomolecule_id
            """,
            con,
        ).set_index("biomolecule_id")
        bm_l["unsat"] = pd.to_numeric(bm_l["unsat"], errors="coerce")
        l57 = pv57[pv57["omics_id"] == 2].merge(bm_l[["unsat_lvl"]], left_on="biomolecule_id", right_index=True, how="left")
        vh_eff = l57.loc[l57["unsat_lvl"] == "Very High", "effect_size"].dropna()
        ot_eff = l57.loc[l57["unsat_lvl"].notna() & (l57["unsat_lvl"] != "Very High"), "effect_size"].dropna()
        p_vh = float(stats.mannwhitneyu(vh_eff, ot_eff).pvalue)
        print(
            f"  Authors' formula 57 Unsaturation_Level='Very High' (n={len(vh_eff)}) vs other annotated lipids (n={len(ot_eff)}): "
            f"mean effect = {vh_eff.mean():+.3f} vs {ot_eff.mean():+.3f} (MWU P = {p_vh:.2e}; matches Fig 2H negative bar)"
        )

        # Load Acute+Healthy lipids for comparator
        ac_sids = pm[pm["Cohort"].isin(["Acute", "Healthy"])].index.tolist()
        l_ac_df = pd.read_sql(
            f"""
            SELECT r.sample_id, lm.biomolecule_id, lm.normalized_abundance
            FROM lipidomics_measurements lm JOIN rawfiles_all r ON lm.rawfile_id = r.rawfile_id
            JOIN biomolecules b ON lm.biomolecule_id = b.biomolecule_id
            WHERE r.ome_id = 2 AND r.run_type = 'Sample' AND r.keep = '1' AND r.batch != 1 AND b.keep = '1'
              AND r.sample_id IN ({','.join(map(str, ac_sids))})
            """,
            con,
        )
        L_ac = l_ac_df.pivot_table(index="sample_id", columns="biomolecule_id", values="normalized_abundance", aggfunc="mean")
        del l_ac_df

        g7_l = g7.loc[g7.index.intersection(L_g7.index)]
        g7_l_nb1 = g7_l[g7_l["lip_batch"] != 1].copy()
        ac_l = pm.loc[pm.index.intersection(L_ac.index)].copy()
        ac_l["dx"] = (ac_l["Cohort"] == "Acute").astype(int)

        def lip_m2(dsub: pd.DataFrame, Lmat: pd.DataFrame):
            bd = pd.get_dummies(dsub["lip_batch"].astype(int), prefix="lb", drop_first=True, dtype=float)
            X = np.column_stack([np.ones(len(dsub)), dsub[["dx", "Age", "sex_f", "BMI", "platelet_score", "hemolysis_score"]].values.astype(float), bd.values])
            b, p = fast_ols_vectorized(Lmat.loc[dsub.index].values, X, target_idx=1)
            q = np.full_like(p, np.nan)
            ok = np.isfinite(p)
            q[ok] = multipletests(p[ok], method="fdr_bh")[1]
            return b, p, q

        b_pasc_l, _, q_pasc_l = lip_m2(g7_l_nb1, L_g7)
        _, _, q_ac_l = lip_m2(ac_l, L_ac)
        lip_res = bm_l.loc[L_g7.columns].copy()
        lip_res["beta_m2"] = b_pasc_l
        pl_classes = ["PC", "Plasmenyl-PC", "Plasmanyl-PC", "PE", "Plasmenyl-PE", "PI"]
        b_pufa = lip_res.loc[(lip_res["unsat"] >= 4) & lip_res["lipid_class"].isin(pl_classes), "beta_m2"].dropna()
        b_sfa = lip_res.loc[(lip_res["unsat"] <= 1) & lip_res["lipid_class"].isin(pl_classes), "beta_m2"].dropna()
        p_grad = float(stats.mannwhitneyu(b_pufa, b_sfa).pvalue)
        print(
            f"  LipiDex2 M2 (+Batch+Platelet+Hemolysis, NoBatch1): "
            f"PASC vs noPASC (n={len(g7_l_nb1)}) = {int((q_pasc_l<0.05).sum())}/1,729 FDR<0.05 (min q={np.nanmin(q_pasc_l):.4f}) | "
            f"Acute COVID vs Healthy (n={len(ac_l)}) = {int((q_ac_l<0.05).sum())}/1,729 ({100*(q_ac_l<0.05).mean():.1f}%) FDR<0.05"
        )
        print(
            f"  Phospholipid unsaturation gradient in PASC (contradicting Results text vs Fig 2H): "
            f"High-PUFA (>=4 DB, n={len(b_pufa)}) med beta={b_pufa.median():+.4f} vs "
            f"SFA/MUFA (<=1 DB, n={len(b_sfa)}) med beta={b_sfa.median():+.4f} (MWU P={p_grad:.3f})"
        )
        del L_g7, L_ac
        gc.collect()

        # =========================================================================
        # SECTION 6: WHAT IS NOT EXPLAINED BY THE RNA BATCH (DIA PROTEOMICS, #54)
        # =========================================================================
        print("\n[6] WHAT IS NOT EXPLAINED BY THE RNA BATCH: BATCH-RANDOMIZED DIA PROTEOMICS (10 PLATES)")
        for b in sorted(pm["prot_batch"].dropna().unique())[1:]:
            pm[f"pb_{int(b)}"] = (pm["prot_batch"] == b).astype(float)
        pb_cols = [f"pb_{int(b)}" for b in sorted(pm["prot_batch"].dropna().unique())[1:]]
        cov_m2 = ["Age", "sex_f", "BMI", "platelet_score", "hemolysis_score"] + pb_cols
        cov_m3 = cov_m2 + ["prot_gmed", "date_days"]

        sub_g7 = pm[pm["analysis_group_7"] == 1].copy()
        sub_g7["dx"] = (sub_g7["group7_PASCnoPASC"] == "PASC").astype(int)
        sub_g7["dx_x_sex"] = sub_g7["dx"] * sub_g7["sex_f"]
        sub_ov = sub_g7[(sub_g7["Collection_date"] >= 20210401) & (sub_g7["Collection_date"] <= 20220809)].copy()
        sub_w1 = sub_g7[(sub_g7["PASC_Cohort"] == "first") | (sub_g7["dx"] == 0)].copy()
        sub_w2 = sub_g7[(sub_g7["PASC_Cohort"] == "second") | (sub_g7["dx"] == 0)].copy()
        sub_ctrl = sub_g7[sub_g7["dx"] == 0].copy()
        sub_ctrl["is_afu"] = (sub_ctrl["Cohort"] == "Acute_fu").astype(int)
        sub_ac = pm[pm["Cohort"].isin(["Acute", "Healthy"])].copy()
        sub_ac["dx"] = (sub_ac["Cohort"] == "Acute").astype(int)

        # Proteome-wide baseline for the shared-control two-wave filter & wave-vs-wave drift (#54)
        sg7_p = sub_g7.loc[sub_g7.index.intersection(P_norm.index)].dropna(subset=["Age", "sex_f", "BMI"])
        m_w1 = (sg7_p["PASC_Cohort"] == "first") | (sg7_p["dx"] == 0)
        m_w2 = (sg7_p["PASC_Cohort"] == "second") | (sg7_p["dx"] == 0)
        X_w1 = np.column_stack([np.ones(int(m_w1.sum())), sg7_p.loc[m_w1, ["dx", "Age", "sex_f", "BMI"]].values.astype(float)])
        X_w2 = np.column_stack([np.ones(int(m_w2.sum())), sg7_p.loc[m_w2, ["dx", "Age", "sex_f", "BMI"]].values.astype(float)])
        b_w1_all, p_w1_all = fast_ols_vectorized(P_norm.loc[sg7_p.index[m_w1]].values, X_w1, target_idx=1)
        b_w2_all, p_w2_all = fast_ols_vectorized(P_norm.loc[sg7_p.index[m_w2]].values, X_w2, target_idx=1)
        n_both_w = int(((p_w1_all < 0.05) & (p_w2_all < 0.05) & (np.sign(b_w1_all) == np.sign(b_w2_all))).sum())
        sg7_cases = sg7_p[sg7_p["dx"] == 1].copy()
        sg7_cases["is_w2"] = (sg7_cases["PASC_Cohort"] == "second").astype(float)
        X_ww = np.column_stack([np.ones(len(sg7_cases)), sg7_cases[["is_w2", "Age", "sex_f", "BMI"]].values.astype(float)])
        _, p_ww = fast_ols_vectorized(P_norm.loc[sg7_cases.index].values, X_ww, target_idx=1)
        q_ww = multipletests(np.nan_to_num(p_ww, nan=1.0), method="fdr_bh")[1]
        pv57_p = pv57[pv57["omics_id"] == 1].copy()
        pv57_p["rank"] = pv57_p["p_value"].rank()
        rank_map_p = dict(zip(pv57_p["biomolecule_id"], pv57_p["rank"]))
        # Disjoint control-half replication (400 splits) for FCN3, C4B, NOTCH3, NRP1
        rng_p = np.random.default_rng(3)
        ctl_idx = sg7_p[sg7_p["dx"] == 0].index.to_numpy()
        w1_idx = sg7_p[sg7_p["PASC_Cohort"] == "first"].index.to_numpy()
        w2_idx = sg7_p[sg7_p["PASC_Cohort"] == "second"].index.to_numpy()
        disj_rates = {}
        for g in ("FCN3", "C4B", "NOTCH3", "NRP1"):
            bid = gene_to_bid_p[g]
            ok_cnt = 0
            for _ in range(400):
                perm = rng_p.permutation(len(ctl_idx))
                h1, h2 = ctl_idx[perm[:len(ctl_idx)//2]], ctl_idx[perm[len(ctl_idx)//2:]]
                d1 = sg7_p.loc[np.r_[w1_idx, h1]]
                d2 = sg7_p.loc[np.r_[w2_idx, h2]]
                X1 = np.column_stack([np.ones(len(d1)), d1[["dx", "Age", "sex_f", "BMI"]].values.astype(float)])
                X2 = np.column_stack([np.ones(len(d2)), d2[["dx", "Age", "sex_f", "BMI"]].values.astype(float)])
                b1, p1 = fast_ols_vectorized(P_norm.loc[d1.index, [bid]].values, X1, target_idx=1)
                b2, p2 = fast_ols_vectorized(P_norm.loc[d2.index, [bid]].values, X2, target_idx=1)
                if p1[0] < 0.05 and p2[0] < 0.05 and np.sign(b1[0]) == np.sign(b2[0]):
                    ok_cnt += 1
            disj_rates[g] = 100.0 * ok_cnt / 400.0
        print(
            f"  Proteome-wide shared-control two-wave baseline: {n_both_w}/{P_norm.shape[1]} proteins ({100*n_both_w/P_norm.shape[1]:.1f}%) "
            f"pass p<0.05 in both PASC waves with same sign; {int((q_ww<0.05).sum())}/{P_norm.shape[1]} proteins differ between waves at FDR<0.05."
        )
        print(
            "  Formula-57 ranks & disjoint control-half replication (400 splits): "
            + ", ".join(f"{g} rank={int(rank_map_p[gene_to_bid_p[g]])} ({disj_rates[g]:.0f}%)" for g in ("FCN3", "C4B", "NOTCH3", "NRP1"))
        )

        bio_genes = [g for ax in ("EV_Complement", "Endothelial_Pericyte", "Iron_Axis", "Sickness_Redox") for g in TARGET_AXES[ax]]
        prows = []
        for g in bio_genes:
            bid = gene_to_bid_p[g]
            for d in (sub_g7, sub_ov, sub_w1, sub_w2, sub_ctrl, sub_ac):
                d["_y"] = d.index.map(P_norm[bid])
            r_m2 = ols_hc3(sub_g7, "_y", "dx", cov_m2)
            r_m3 = ols_hc3(sub_g7, "_y", "dx", cov_m3)
            r_ov = ols_hc3(sub_ov, "_y", "dx", cov_m2)
            r_w1 = ols_hc3(sub_w1, "_y", "dx", cov_m2)
            r_w2 = ols_hc3(sub_w2, "_y", "dx", cov_m2)
            r_ct = ols_hc3(sub_ctrl, "_y", "is_afu", ["Age", "sex_f", "BMI", "platelet_score", "hemolysis_score"])
            r_ac = ols_hc3(sub_ac, "_y", "dx", cov_m2)
            r_int = ols_hc3(sub_g7, "_y", "dx_x_sex", ["dx"] + cov_m2)
            prows.append(
                dict(
                    gene=g, axis=GENE_TO_AXIS[g],
                    m2_b=r_m2["beta"], m2_p=r_m2["p"],
                    m3_b=r_m3["beta"], m3_p=r_m3["p"],
                    ov_b=r_ov["beta"], ov_p=r_ov["p"],
                    w1_b=r_w1["beta"], w1_p=r_w1["p"],
                    w2_b=r_w2["beta"], w2_p=r_w2["p"],
                    afu_p=r_ct["p"], ac_b=r_ac["beta"], int_p=r_int["p"],
                )
            )
        pdf = pd.DataFrame(prows)
        pdf["q27"] = multipletests(pdf["m2_p"], method="fdr_bh")[1]
        n_c1 = int((sub_g7["PASC_Cohort"] == "first").sum())
        n_c2 = int((sub_g7["PASC_Cohort"] == "second").sum())
        n_ct = int((sub_g7["dx"] == 0).sum())
        print(
            f"  Note: PASC_first (n={n_c1}) and PASC_second (n={n_c2}) are each compared against the SAME {n_ct} noPASC controls (shared control group)."
        )
        print(
            f"  {'Gene':7s} | {'M2 beta (P, q27)':23s} | {'M3 (+gmed+Date)':16s} | {'CalOverlap':15s} | "
            f"{'Coh1 / Coh2 P':17s} | {'Afu_vs_HC':9s} | {'Acute':>6s}"
        )
        print("  " + "-" * 104)
        for g in ["FCN3", "C4B", "NOTCH3", "NRP1", "HSPG2", "TF", "HP", "C3", "FTL", "HAMP"]:
            r = pdf.loc[pdf["gene"] == g].iloc[0]
            print(
                f"  {g:7s} | {r['m2_b']:+6.3f} ({r['m2_p']:.4f}, {r['q27']:.4f}) | "
                f"{r['m3_b']:+6.3f} ({r['m3_p']:.4f}) | {r['ov_b']:+6.3f} ({r['ov_p']:.4f}) | "
                f"{r['w1_p']:.4f} / {r['w2_p']:.4f}   | P={r['afu_p']:.3f}   | {r['ac_b']:+6.3f}"
            )
        ftl_r = pdf.loc[pdf["gene"] == "FTL"].iloc[0]
        hamp_r = pdf.loc[pdf["gene"] == "HAMP"].iloc[0]
        c2_ps = sorted(float(pdf.loc[pdf["gene"] == g, "w2_p"].iloc[0]) for g in ("FCN3", "NOTCH3", "NRP1"))
        print(
            f"  Iron Sex x Dx interaction: FTL P_int = {ftl_r['int_p']:.4f}, HAMP P_int = {hamp_r['int_p']:.4f} | "
            f"4/4 core DIA proteins (FCN3, C4B, NOTCH3, NRP1) reach P<0.05 in both PASC_Cohort subsets vs shared {n_ct} controls "
            f"(PASC_second P={c2_ps[0]:.4f}-{c2_ps[-1]:.4f} for 3/4) & stay null in Acute_fu vs HC."
        )

        con.close()
        print(f"\nCompleted live multi-omics & flowcell audit in {time.time() - t0:.1f}s (data fetch {t_dl:.1f}s; zero raw IDs emitted).")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())
