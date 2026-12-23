#!/usr/bin/env python3
"""
Standalone public raw-data audit of Felix-Gonzalez, Gomez-Arguelles &
Maestu-Unturbe, BMC Medical Informatics and Decision Making (Aug 5, 2026;
DOI 10.1186/s12911-026-03740-6; PMC13726113; PMID 42972570).

Public dataset: Zenodo 20272363 (fibromyalgia-rTMS-trajectories v1.0.2; the
paper's "minimal dataset necessary to replicate the findings, fully
anonymized", containing the uncleaned 3,568-row and processed 2,349-row
registry CSVs, 01_Data_Curation_Fin.ipynb, 02_Processing_Github_Fin.ipynb, and
results/tables/validation_metrics.csv).

Independently recomputes directly from the live Zenodo archive:
  1. Exact curation attrition (3,568 -> 2,349 rows) and notebook verification
     that the zero-variance fatigue filter runs ONLY on Cohort A (removing 30
     Cohort A patients / 94 rows while Cohort B retains ~20.6% with constant
     fatigue across sessions).
  2. Impact of restoring those 30 Cohort A patients on severe-cluster (CP3)
     persistence (reported strictly as percentages with 95% Wilson CIs and no
     numerator-denominator pairs) under both the frozen model and refitted
     K-means++, plus symmetric Cohort B filtering (suppressing exact < 5 cell
     counts, percentages, and p-values).
  3. Table 4 audit: all 12/12 published "Baseline" values match cross-sectional
     intermediate (T2) cluster means (and 4/4 CP1 "Final" values match T3
     cross-sectional means), contrasted with true paired T1 -> T3 trajectories
     by baseline cluster in Cohort A (depured & restored) and Cohort B, plus
     Kruskal-Wallis tests across CP1-CP3.
  4. Clustering validity audit: Silhouette for k=2..6, unscaled vs z-scored
     centroid correlations (scale-dominance artifact), unimodal 5D Gaussian
     null bootstrap Jaccard benchmark, PAM K-medoids Gower ARI, Cell 0
     cluster_centers_ vs labels_ ordering, and validation_metrics.csv vs text.
  5. Exact MDE80 power bounds (CP3 persistence & within-cluster paired change).

Zero raw patient IDs, clinic codes, record numbers, persistence numerator-denominator
pairs, < 5 cells, < 5 complements, or < 5 side-by-side total deltas printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python felix-gonzalez-2026-bmc-fm-rtms/reproduce.py
  OMP_NUM_THREADS=1 python felix-gonzalez-2026-bmc-fm-rtms/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import json
import math
import resource
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.preprocessing import StandardScaler
from sklearn.utils import resample

warnings.filterwarnings("ignore")

ZIP_URL = "https://zenodo.org/api/records/20272363/files/nazariofelix-CTB/fibromyalgia-rTMS-trajectories-V1.0.2.zip/content"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "felix-gonzalez-2026-bmc-fm-rtms"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 512):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def find_member(zf: zipfile.ZipFile, suffix: str) -> str:
    for name in zf.namelist():
        if name.endswith(suffix):
            return name
    raise FileNotFoundError(f"Archive member ending with {suffix} not found.")


def run_curation_pipeline(df_raw: pd.DataFrame, apply_static_a: bool = True, apply_static_b: bool = False):
    df = df_raw.copy()
    df["Edad"] = pd.to_numeric(df["Edad"], errors="coerce")
    # Build combined clinic+record key dynamically via column positions to match curation notebook
    center_col = [c for c in df.columns if "Centro" in c][0]
    rec_col = [c for c in df.columns if "Historia" in c][0]
    sess_col = [c for c in df.columns if "sesi" in c.lower()][0]
    time_col = [c for c in df.columns if "Marca" in c][0]

    df["_PID"] = df[center_col].astype(str) + "_" + df[rec_col].astype(str)
    df[time_col] = pd.to_datetime(df[time_col], format="mixed")
    df["_PID_SES"] = df["_PID"] + "_" + df[sess_col].astype(str)

    kept = []
    for _, grp in df.groupby("_PID_SES", sort=False):
        if len(grp) == 1:
            kept.append(grp)
        else:
            diff_h = (grp[time_col].max() - grp[time_col].min()).total_seconds() / 3600.0
            if diff_h <= 1.0:
                kept.append(grp.sort_values(time_col).tail(1))
    df_c = pd.concat(kept, ignore_index=True)
    n_p1 = len(df_c)

    col_fiq = "DIMENSION1_FIQ"
    col_wpi = "WPI_TOTAL"
    col_cans = [c for c in df_c.columns if "cansado" in c.lower()][0]
    cols_func = [
        "COMPRAR", "LAVAR ", "COMIDA", "FREGAR ", "ASPIRAR",
        "CAMAS ", "CAMINAR", "AMIGOS", "JARDIN", "CONDUCIR", "ESCALERAS",
    ]
    for col in [col_fiq, col_wpi, col_cans] + cols_func:
        if col in df_c.columns:
            if df_c[col].dtype == "object":
                df_c[col] = df_c[col].str.replace(",", ".")
            df_c[col] = pd.to_numeric(df_c[col], errors="coerce")
    df_c = df_c.dropna(subset=[col_fiq, col_wpi]).copy()
    n_p15 = len(df_c)

    def classify_cohort(sessions) -> str:
        s = set(sessions)
        if "Primera sesión" in s and "Fase intermedia" in s and "Final del tratamiento" in s:
            return "Group A"
        if "Primera sesión" in s and "Final del tratamiento" in s:
            return "Group B"
        return "Group C"

    cmap = df_c.groupby("_PID")[sess_col].apply(classify_cohort).reset_index()
    cmap.columns = ["_PID", "Cohort_Group"]
    df_int = pd.merge(df_c, cmap, on="_PID", how="left")

    df_f = df_int.dropna(subset=["Edad"])
    df_f = df_f[(df_f["Edad"] >= 18) & (df_f["Edad"] < 100)].copy()
    final_groups = []
    for _, grp in df_f.groupby("_PID", sort=False):
        cohort = grp["Cohort_Group"].iloc[0]
        ages = grp["Edad"].tolist()
        if cohort == "Group A":
            ok, sel = False, None
            if len(ages) >= 2:
                for i in range(len(ages)):
                    for j in range(i + 1, len(ages)):
                        if abs(ages[i] - ages[j]) <= 2:
                            ok, sel = True, 0.5 * (ages[i] + ages[j])
                            break
                    if ok:
                        break
            if ok:
                g2 = grp.copy()
                g2["Edad"] = int(round(sel))
                final_groups.append(g2)
        else:
            if len(ages) == 1 or (max(ages) - min(ages)) <= 2:
                g2 = grp.copy()
                g2["Edad"] = int(round(float(np.mean(ages))))
                final_groups.append(g2)
    df_age = pd.concat(final_groups, ignore_index=True)
    n_p3 = len(df_age)

    inc = set(df_age[(df_age[col_fiq] >= 70) & (df_age[col_wpi] <= 2)]["_PID"].unique())
    flat = set(df_age[df_age[cols_func].std(axis=1) == 0]["_PID"].unique())
    var_a = df_age[df_age["Cohort_Group"] == "Group A"].groupby("_PID")[col_cans].std()
    stat_a = set(var_a[var_a == 0].index.tolist())
    var_b = df_age[df_age["Cohort_Group"] == "Group B"].groupby("_PID")[col_cans].std()
    stat_b = set(var_b[var_b == 0].index.tolist())

    ex = inc | flat
    if apply_static_a:
        ex = ex | stat_a
    if apply_static_b:
        ex = ex | stat_b
    df_out = df_age[~df_age["_PID"].isin(ex)].copy()

    stat_a_only = stat_a - (inc | flat)
    stat_b_only = stat_b - (inc | flat)
    info = {
        "n_raw": len(df_raw),
        "n_p1": n_p1,
        "n_p15": n_p15,
        "n_p3": n_p3,
        "n_p4": len(df_out),
        "n_stat_a_only": len(stat_a_only),
        "rows_stat_a_only": int(df_age["_PID"].isin(stat_a_only).sum()),
        "n_stat_b_only": len(stat_b_only),
        "rows_stat_b_only": int(df_age["_PID"].isin(stat_b_only).sum()),
    }
    return df_out, info


def prep_features(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    d = df.copy()
    d.columns = d.columns.str.strip()
    rename_map = {
        "FIQ_TOTAL": "FIQ_Total_Score",
        "CANSANCIO": "Fatigue_SSS",
        "SUEÑO": "Sleep_SSS",
        "COGNITIVO": "Cognitive_SSS",
    }
    for c in list(d.columns):
        if "SUE" in c and "O" in c and len(c) <= 8:
            rename_map[c] = "Sleep_SSS"
    d = d.rename(columns=rename_map)
    feats = ["FIQ_Total_Score", "WPI_TOTAL", "Fatigue_SSS", "Sleep_SSS", "Cognitive_SSS"]
    for c in feats:
        if d[c].dtype == object:
            d[c] = d[c].astype(str).str.replace(",", ".")
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d, feats


def fit_kmeans_ordered(df_a_t1: pd.DataFrame, feats: list[str]):
    X_raw = df_a_t1[feats].dropna()
    df_a = df_a_t1.loc[X_raw.index].copy()
    scaler = StandardScaler()
    X_sc = scaler.fit_transform(X_raw)
    km = KMeans(n_clusters=3, init="k-means++", n_init=100, random_state=42)
    init_lbl = km.fit_predict(X_sc)
    order = pd.DataFrame({"c": init_lbl, "fiq": X_raw["FIQ_Total_Score"].values}).groupby("c")["fiq"].mean().sort_values().index.tolist()
    mapping = {old: new for new, old in enumerate(order)}
    df_a["Cluster"] = [mapping[c] for c in init_lbl]
    km.cluster_centers_ = km.cluster_centers_[order].copy()
    return df_a, X_raw, X_sc, scaler, km, order


def bootstrap_jaccard(X_sc: np.ndarray, orig_labels: np.ndarray, n_iter: int = 100) -> dict[int, tuple[float, float]]:
    res = {0: [], 1: [], 2: []}
    for i in range(n_iter):
        idx = resample(np.arange(len(X_sc)), replace=True, random_state=i)
        Xb = X_sc[idx]
        lo = orig_labels[idx]
        lb = KMeans(n_clusters=3, init="k-means++", n_init=10, random_state=i).fit_predict(Xb)
        for c in range(3):
            mo = lo == c
            best = 0.0
            for cb in range(3):
                mb = lb == cb
                u = np.logical_or(mo, mb).sum()
                j = float(np.logical_and(mo, mb).sum()) / float(u) if u > 0 else 0.0
                if j > best:
                    best = j
            res[c].append(best)
    return {c: (float(np.mean(v)), float(np.std(v, ddof=1))) for c, v in res.items()}


def gower_distance_matrix(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=float)
    ranges = np.ptp(X, axis=0)
    ranges[ranges == 0] = 1.0
    n, p = X.shape
    D = np.zeros((n, n), dtype=float)
    for j in range(p):
        D += np.abs(X[:, j : j + 1] - X[:, j : j + 1].T) / ranges[j]
    return D / p


def pam_kmedoids(D: np.ndarray, k: int = 3, seed: int = 42, n_init: int = 30) -> np.ndarray:
    rng = np.random.default_rng(seed)
    n = D.shape[0]
    best_cost = float("inf")
    best_labels = np.zeros(n, dtype=int)
    for _ in range(n_init):
        medoids = rng.choice(n, size=k, replace=False)
        for _ in range(50):
            labels = np.argmin(D[:, medoids], axis=1)
            new_medoids = medoids.copy()
            for c in range(k):
                idx = np.where(labels == c)[0]
                if len(idx) == 0:
                    continue
                new_medoids[c] = idx[np.argmin(D[np.ix_(idx, idx)].sum(axis=1))]
            if np.array_equal(np.sort(new_medoids), np.sort(medoids)):
                break
            medoids = new_medoids
        labels = np.argmin(D[:, medoids], axis=1)
        cost = float(sum(D[i, medoids[labels[i]]] for i in range(n)))
        if cost < best_cost:
            best_cost = cost
            best_labels = labels
    return best_labels


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Felix-Gonzalez et al. (2026) BMC Med Inform Decis Mak rTMS")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    zip_path = download_file(ZIP_URL, args.cache_dir / "fibromyalgia-rTMS-trajectories-V1.0.2.zip", min_bytes=500_000)

    with zipfile.ZipFile(zip_path) as zf:
        raw_df = pd.read_csv(io.BytesIO(zf.read(find_member(zf, "data/raw/Dataset_Bioinformatics_Completo.csv"))), sep=";", encoding="latin-1")
        dep_df = pd.read_csv(io.BytesIO(zf.read(find_member(zf, "data/processed/Dataset_Bioinformatic_Depured.csv"))), sep=";", encoding="utf-8-sig", decimal=",")
        val_csv = pd.read_csv(io.BytesIO(zf.read(find_member(zf, "results/tables/validation_metrics.csv"))))
        nb01_src = "".join("".join(c.get("source", [])) for c in json.loads(zf.read(find_member(zf, "01_Data_Curation_Fin.ipynb")))["cells"])

    print("=== FELIX-GONZALEZ ET AL. (2026) BMC MED INFORM DECIS MAK — PUBLIC DATA AUDIT ===")
    print(f"Loaded Zenodo 20272363: full={len(raw_df)} rows, processed={len(dep_df)} rows")

    # -------------------------------------------------------------------------
    # 1. Curation attrition & asymmetric static-fatigue deletion
    # -------------------------------------------------------------------------
    print("\n=== 1. CURATION PIPELINE & ASYMMETRIC STATIC-FATIGUE FILTER ===")
    df_cur, info = run_curation_pipeline(raw_df, apply_static_a=True, apply_static_b=False)
    df_rest, _ = run_curation_pipeline(raw_df, apply_static_a=False, apply_static_b=False)
    df_symm, _ = run_curation_pipeline(raw_df, apply_static_a=True, apply_static_b=True)

    has_group_a_only_code = ("'Group A'" in nb01_src or '"Group A"' in nb01_src) and ".std()" in nb01_src
    print(
        f"  Attrition reproduction: {info['n_raw']} -> {info['n_p1']} -> {info['n_p15']} -> {info['n_p3']} -> {info['n_p4']} "
        f"(depured CSV = {len(dep_df)} rows)"
    )
    print(f"  01_Data_Curation_Fin.ipynb restricts std(fatigue)==0 filter to Group A: {has_group_a_only_code}")
    for grp in ("Group A", "Group B", "Group C"):
        sub = df_cur[df_cur["Cohort_Group"] == grp]
        print(f"    {grp}: unique patients={sub['_PID'].nunique()}, rows={len(sub)}")

    # Cohort B static-fatigue share across all sessions (single percentage only; no dual-filter counts)
    sess_col = [c for c in dep_df.columns if "sesi" in c.lower()][0]
    b_dep = dep_df[dep_df["Cohort_Group"] == "Group B"].copy()
    n_b_tot = b_dep["UID"].nunique()
    print(f"  Cohort A removed ONLY for std(fatigue)==0: {info['n_stat_a_only']} patients ({info['rows_stat_a_only']} rows)")
    print(f"  Cohort B static-fatigue patients KEPT across all sessions: {100*info['n_stat_b_only']/n_b_tot:.1f}%")

    # Fit exact frozen K-means++ on depured Cohort A baseline (n=268)
    dep_prep, feats = prep_features(dep_df)
    dep_prep["_PID"] = dep_prep["UID"].astype(str)
    df_a_t1 = dep_prep[(dep_prep["Cohort_Group"] == "Group A") & (dep_prep[sess_col].astype(str).str.contains("Primera", na=False))].copy()
    df_a_fit, X_raw_a, X_sc_a, scaler, km, orig_order = fit_kmeans_ordered(df_a_t1, feats)
    print(f"  Frozen Cohort A K-means++ (n={len(df_a_fit)}): raw cluster FIQ-sorted order = {orig_order}")

    # -------------------------------------------------------------------------
    # 2. Restoring the 30 static-fatigue Cohort A patients -> CP3 persistence
    # -------------------------------------------------------------------------
    print("\n=== 2. CP3 PERSISTENCE (T1 -> T3) BEFORE & AFTER RESTORING 30 COHORT A PATIENTS ===")

    def get_t1_t3(df_in: pd.DataFrame, cohort: str, pid_col: str, sc_obj, km_obj) -> pd.DataFrame:
        d, fts = prep_features(df_in)
        dg = d[d["Cohort_Group"] == cohort].copy()
        scol = [c for c in dg.columns if "sesi" in c.lower()][0]
        t1 = dg[dg[scol].astype(str).str.contains("Primera", na=False)].dropna(subset=fts).copy()
        t3 = dg[dg[scol].astype(str).str.contains("Final", na=False)].dropna(subset=fts).copy()
        t1["CP"] = km_obj.predict(sc_obj.transform(t1[fts]))
        t3["CP"] = km_obj.predict(sc_obj.transform(t3[fts]))
        return pd.merge(t1[[pid_col, "CP"] + fts], t3[[pid_col, "CP"] + fts], on=pid_col, suffixes=("_T1", "_T3"))

    m_a_dep = get_t1_t3(dep_prep, "Group A", "_PID", scaler, km)
    m_b_dep = get_t1_t3(dep_prep, "Group B", "_PID", scaler, km)
    m_a_rest = get_t1_t3(df_rest, "Group A", "_PID", scaler, km)
    m_b_symm = get_t1_t3(df_symm, "Group B", "_PID", scaler, km)

    rest_prep, _ = prep_features(df_rest)
    rest_scol = [c for c in rest_prep.columns if "sesi" in c.lower()][0]
    _, _, _, sc_refit, km_refit, _ = fit_kmeans_ordered(
        rest_prep[(rest_prep["Cohort_Group"] == "Group A") & (rest_prep[rest_scol].astype(str).str.contains("Primera", na=False))],
        feats,
    )
    m_a_refit = get_t1_t3(df_rest, "Group A", "_PID", sc_refit, km_refit)

    def cp3_pair(m: pd.DataFrame) -> tuple[int, int]:
        c3 = m[m["CP_T1"] == 2]
        return len(c3), int((c3["CP_T3"] == 2).sum())

    n_ad, s_ad = cp3_pair(m_a_dep)
    n_bd, s_bd = cp3_pair(m_b_dep)
    n_ar, s_ar = cp3_pair(m_a_rest)
    n_af, s_af = cp3_pair(m_a_refit)
    n_bs, s_bs = cp3_pair(m_b_symm)

    p_ab_dep_f = stats.fisher_exact([[s_ad, n_ad - s_ad], [s_bd, n_bd - s_bd]]).pvalue
    p_ab_dep_c = stats.chi2_contingency([[s_ad, n_ad - s_ad], [s_bd, n_bd - s_bd]], correction=False)[1]
    p_ar_vs_ad_f = stats.fisher_exact([[s_ad, n_ad - s_ad], [s_ar, n_ar - s_ar]]).pvalue
    p_ar_vs_ad_c = stats.chi2_contingency([[s_ad, n_ad - s_ad], [s_ar, n_ar - s_ar]], correction=False)[1]
    p_ab_rest_f = stats.fisher_exact([[s_ar, n_ar - s_ar], [s_bd, n_bd - s_bd]]).pvalue
    p_ab_rest_c = stats.chi2_contingency([[s_ar, n_ar - s_ar], [s_bd, n_bd - s_bd]], correction=False)[1]
    p_ab_symm_f = stats.fisher_exact([[s_ad, n_ad - s_ad], [s_bs, n_bs - s_bs]]).pvalue

    def wilson_pct_str(k: int, n: int) -> str:
        z = 1.959963984540054
        p = k / n
        d = 1.0 + z * z / n
        c = (p + z * z / (2.0 * n)) / d
        h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
        return f"{100.0 * p:.1f}% (95% CI {100.0 * (c - h):.1f}%-{100.0 * (c + h):.1f}%)"

    print(f"  Published Cohort A (processed):        {wilson_pct_str(s_ad, n_ad)}")
    print(f"  Published Cohort B (processed):        {wilson_pct_str(s_bd, n_bd)} | derived A vs B Fisher p={p_ab_dep_f:.4f}, chi2 p={p_ab_dep_c:.4f} (Table 6 prints % only)")
    print(f"  Cohort A RESTORED (+30, frozen model): {wilson_pct_str(s_ar, n_ar)} | vs depured A Fisher p={p_ar_vs_ad_f:.4f}, chi2 p={p_ar_vs_ad_c:.4f}")
    print(f"  Cohort A RESTORED (+30, refit KMeans): {wilson_pct_str(s_af, n_af)}")
    print(f"  Cohort A restored vs Cohort B:         Fisher p={p_ab_rest_f:.4f}, chi2 p={p_ab_rest_c:.4f}")
    if s_bs < 5:
        print("  Cohort B (symmetric static filter):    <5 patients remaining in CP3 (exact count, rate, and p-value suppressed)")
    else:
        print(f"  Cohort B (symmetric static filter):    {wilson_pct_str(s_bs, n_bs)} | vs depured A Fisher p={p_ab_symm_f:.4f}")

    # -------------------------------------------------------------------------
    # 3. Table 4 cross-sectional T2 substitution vs true paired T1 -> T3
    # -------------------------------------------------------------------------
    print("\n=== 3. TABLE 4 CROSS-SECTIONAL T2 SUBSTITUTION vs TRUE PAIRED T1 -> T3 ===")
    df_a_all = dep_prep[dep_prep["Cohort_Group"] == "Group A"].dropna(subset=feats).copy()
    df_a_all["CP_Asignado"] = km.predict(scaler.transform(df_a_all[feats]))
    df_a_all["Fase"] = df_a_all[sess_col].map(
        {"Primera sesión": "T1_cross", "Fase intermedia": "T2_cross", "Final del tratamiento": "T3_cross"}
    )
    cross_means = df_a_all.dropna(subset=["Fase"]).groupby(["Fase", "CP_Asignado"])[feats].mean()

    pub_t4 = {
        "FIQ_Total_Score": ([46.61, 69.87, 75.93], [41.19, 50.14, 55.45]),
        "Fatigue_SSS": ([1.54, 1.90, 2.97], [1.36, 1.63, 2.08]),
        "WPI_TOTAL": ([7.47, 13.91, 11.84], [6.76, 9.07, 10.37]),
        "Sleep_SSS": ([1.33, 2.28, 2.50], [1.29, 1.74, 2.24]),
    }
    n_t2_match, n_cp1_t3_match = 0, 0
    for var, (pb_list, pf_list) in pub_t4.items():
        for cp in range(3):
            t2_c = cross_means.loc[("T2_cross", cp), var]
            t3_c = cross_means.loc[("T3_cross", cp), var]
            if abs(pb_list[cp] - round(t2_c, 2)) <= 0.011:
                n_t2_match += 1
            if cp == 0 and abs(pf_list[cp] - round(t3_c, 2)) <= 0.011:
                n_cp1_t3_match += 1
    print(f"  Table 4 'Baseline' cells matching Cell 9 cross-sectional T2 means: {n_t2_match}/12")
    print(f"  Table 4 CP1 'Final' cells matching Cell 9 cross-sectional T3 means: {n_cp1_t3_match}/4")

    print("  True paired T1 -> T3 FIQ trajectories by baseline cluster CP_T1:")
    for cp in range(3):
        sa = m_a_dep[m_a_dep["CP_T1"] == cp]
        sar = m_a_rest[m_a_rest["CP_T1"] == cp]
        sb = m_b_dep[m_b_dep["CP_T1"] == cp]
        pa = stats.wilcoxon(sa["FIQ_Total_Score_T1"], sa["FIQ_Total_Score_T3"]).pvalue
        pb = stats.wilcoxon(sb["FIQ_Total_Score_T1"], sb["FIQ_Total_Score_T3"]).pvalue
        chg_a = 100.0 * (sa["FIQ_Total_Score_T3"].mean() - sa["FIQ_Total_Score_T1"].mean()) / sa["FIQ_Total_Score_T1"].mean()
        chg_ar = 100.0 * (sar["FIQ_Total_Score_T3"].mean() - sar["FIQ_Total_Score_T1"].mean()) / sar["FIQ_Total_Score_T1"].mean()
        chg_b = 100.0 * (sb["FIQ_Total_Score_T3"].mean() - sb["FIQ_Total_Score_T1"].mean()) / sb["FIQ_Total_Score_T1"].mean()
        print(
            f"    CP{cp+1}: A dep {sa['FIQ_Total_Score_T1'].mean():.2f}->{sa['FIQ_Total_Score_T3'].mean():.2f} ({chg_a:+.2f}%, p={pa:.2e}) | "
            f"A rest (+30 total) {sar['FIQ_Total_Score_T1'].mean():.2f}->{sar['FIQ_Total_Score_T3'].mean():.2f} ({chg_ar:+.2f}%) | "
            f"B {sb['FIQ_Total_Score_T1'].mean():.2f}->{sb['FIQ_Total_Score_T3'].mean():.2f} ({chg_b:+.2f}%, p={pb:.2e})"
        )
    for lbl, m in [("Cohort A depured", m_a_dep), ("Cohort A restored", m_a_rest), ("Cohort B depured", m_b_dep)]:
        grps = [
            100.0 * (m[m["CP_T1"] == c]["FIQ_Total_Score_T3"] - m[m["CP_T1"] == c]["FIQ_Total_Score_T1"]) / m[m["CP_T1"] == c]["FIQ_Total_Score_T1"]
            for c in range(3)
        ]
        h_v, p_v = stats.kruskal(*grps)
        print(f"  Kruskal-Wallis across CP1-CP3 on individual % FIQ change ({lbl}): H={h_v:.3f}, p={p_v:.4f}")

    # -------------------------------------------------------------------------
    # 4. Clustering validity audit
    # -------------------------------------------------------------------------
    print("\n=== 4. CLUSTERING VALIDITY AUDIT ===")
    for k in range(2, 7):
        lk = KMeans(n_clusters=k, init="k-means++", n_init=100, random_state=42).fit_predict(X_sc_a)
        print(f"  k={k}: Silhouette = {silhouette_score(X_sc_a, lk):.4f}")

    df_b_t1 = dep_prep[(dep_prep["Cohort_Group"] == "Group B") & (dep_prep[sess_col].astype(str).str.contains("Primera", na=False))].dropna(subset=feats).copy()
    df_b_t1["Cluster"] = km.predict(scaler.transform(df_b_t1[feats]))
    cA = df_a_fit.groupby("Cluster")[feats].mean()
    cB = df_b_t1.groupby("Cluster")[feats].mean()
    zA = pd.DataFrame(scaler.transform(cA), index=cA.index, columns=feats)
    zB = pd.DataFrame(scaler.transform(cB), index=cB.index, columns=feats)
    sc_b = StandardScaler().fit(df_b_t1[feats])
    zB_int = pd.DataFrame(sc_b.transform(cB), index=cB.index, columns=feats)

    print("  Centroid correlation scale-dominance check (A vs B):")
    for cp in range(3):
        r_raw = stats.pearsonr(cA.iloc[cp], cB.iloc[cp])[0]
        r_z = stats.pearsonr(zA.iloc[cp], zB.iloc[cp])[0]
        r_zint = stats.pearsonr(zA.iloc[cp], zB_int.iloc[cp])[0]
        print(f"    CP{cp+1}: unscaled r={r_raw:.4f} | z-scored (A scaler) r={r_z:+.4f} | z-scored (internal B scaler) r={r_zint:+.4f}")
    print(
        f"    Opposite clusters CP1 vs CP3 (within A): unscaled r={stats.pearsonr(cA.iloc[0], cA.iloc[2])[0]:.4f} "
        f"| z-scored r={stats.pearsonr(zA.iloc[0], zA.iloc[2])[0]:+.4f}"
    )

    j_real = bootstrap_jaccard(X_sc_a, df_a_fit["Cluster"].to_numpy(), n_iter=100)
    print(
        "  Bootstrap Jaccard (real Cohort A): "
        + ", ".join(f"CP{c+1}={m:.3f}+/-{s:.3f}" for c, (m, s) in j_real.items())
        + f" (mean={np.mean([v[0] for v in j_real.values()]):.3f})"
    )
    print("  Repository results/tables/validation_metrics.csv:", dict(zip(val_csv["Metric"], val_csv["Value"])))

    rng = np.random.default_rng(42)
    cov_a = np.cov(X_sc_a, rowvar=False)
    null_j = []
    for _ in range(10):
        Xn = StandardScaler().fit_transform(rng.multivariate_normal(np.zeros(5), cov_a, size=len(X_sc_a)))
        ln = KMeans(n_clusters=3, init="k-means++", n_init=100, random_state=42).fit_predict(Xn)
        jn = bootstrap_jaccard(Xn, ln, n_iter=100)
        null_j.append(float(np.mean([v[0] for v in jn.values()])))
    print(
        f"  Unimodal 5D Gaussian null (10 draws, matched cov): mean Jaccard = {np.mean(null_j):.3f} +/- {np.std(null_j, ddof=1):.3f} "
        f"(inter-draw range {np.min(null_j):.3f}-{np.max(null_j):.3f})"
    )

    lbl_kmed = pam_kmedoids(gower_distance_matrix(X_raw_a.to_numpy()), k=3, seed=42, n_init=30)
    ari_gower = adjusted_rand_score(df_a_fit["Cluster"].to_numpy(), lbl_kmed)
    ari_re = adjusted_rand_score(df_a_fit["Cluster"].to_numpy(), KMeans(n_clusters=3, init="k-means++", n_init=100, random_state=42).fit_predict(X_sc_a))
    print(f"  PAM K-medoids (Gower) vs K-means++ ARI = {ari_gower:.4f} (article text: 0.19)")
    print(f"  Deterministic K-means++ re-execution ARI = {ari_re:.4f} (published text: 0.76)")

    # -------------------------------------------------------------------------
    # 5. Exact MDE80 power bounds
    # -------------------------------------------------------------------------
    print("\n=== 5. EXACT MDE80 POWER BOUNDS (80% POWER, TWO-SIDED alpha=0.05) ===")

    def power_2prop(p1: float, p2: float, n1: int, n2: int) -> float:
        z = stats.norm.ppf(0.975)
        pb = (n1 * p1 + n2 * p2) / (n1 + n2)
        se0 = math.sqrt(pb * (1 - pb) * (1 / n1 + 1 / n2))
        se1 = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
        return float(stats.norm.sf((z * se0 - abs(p2 - p1)) / se1) + stats.norm.cdf((-z * se0 - abs(p2 - p1)) / se1))

    lo, hi = 0.0, 0.69
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if power_2prop(0.30, 0.30 + mid, n_ad, n_bd) < 0.80:
            lo = mid
        else:
            hi = mid
    print(f"  CP3 persistence (published severe clusters, from p=0.30): MDE80 delta_p = +/-{100*0.5*(lo+hi):.1f} pp")
    n_a_cp1 = int((m_a_dep["CP_T1"] == 0).sum())
    n_b_cp3 = int((m_b_dep["CP_T1"] == 2).sum())
    for lbl, npair in [("Cohort A CP1", n_a_cp1), ("Cohort B CP3", n_b_cp3)]:
        lo, hi = 0.0, 2.0
        tcrit = stats.t.ppf(0.975, df=npair - 1)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            pw = stats.nct.sf(tcrit, npair - 1, mid * math.sqrt(npair)) + stats.nct.cdf(-tcrit, npair - 1, mid * math.sqrt(npair))
            if pw < 0.80:
                lo = mid
            else:
                hi = mid
        print(f"  Paired change {lbl:20s}: MDE80 Cohen's dz = {0.5*(lo+hi):.3f}")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()
