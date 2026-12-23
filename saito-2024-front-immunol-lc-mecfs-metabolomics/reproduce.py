#!/usr/bin/env python3
"""
Standalone public raw-data audit of Saito, Shahbaz, Luo, Osman, Li, Elahi et al.,
Frontiers in Immunology (Jan 18, 2024; DOI 10.3389/fimmu.2024.1341843;
PMC10830702).

Public data:
  - PMC JATS XML full text (`PMC10830702.1.xml`).
  - `DataSheet_2.xlsx`: dansyl-chloride CIL-LC-MS plasma metabolomics matrix
    (2,075 peak pairs [171 Tier-1, 300 Tier-2, 1,365 Tier-3, 239 unidentified] x
    75 biological samples [30 LC, 15 R, 15 HC, 15 Acute ICU] + 6 pooled QCs).
  - `DataSheet_1.pdf`: participant demographics, hospitalization status, and
    sampling schedule (used internally for covariate adjustment and mild-only
    checks; zero raw IDs, exact dates, or < 5 clinical counts are printed).
  (Primary cytokine, ATP, anti-CaSR, and symptom correlation data in Figures 6-7
  are not deposited and are not tested here.)

Independently downloads and recomputes directly from `DataSheet_2.xlsx` and
`DataSheet_1.pdf`:
  1. Fair-credit analytical QC & run balance: median QC CV = 6.62% across all
     2,075 features (4.98% across 171 Tier-1); balanced plates (p = 1.000) and
     injection order (p = 0.992), yet non-acute PC1 (20.1% variance) tracks Plate
     (p = 2.10e-6) and Injection Order (rho = -0.357, p = 0.0052), not disease
     (ANOVA p = 0.403).
  2. Pre-pandemic HC storage/proteolysis artifact: R vs HC yields MORE BH-FDR
     hits (216/2,075 all; 35/171 Tier-1) than LC vs HC (147/12) or LC vs R
     (139/12), with r = 0.865 Tier-1 concordance between R vs HC and LC vs HC
     (97.1% same sign), 6.2x Glutamine loss (p = 8.09e-4), 26/110 dipeptides at
     FDR < 0.05 (7-10x higher in HC), and 4.3x Thymine excess (p = 1.0e-6).
  3. Headline Serine failure in LC vs R (log2FC = -0.218, p = 0.153, q = 0.361;
     mild-only adjusted p = 0.490) vs pre-pandemic HC (p = 5.7e-4), plus Results
     vs Discussion inversions on taurine/glutathione/methionine/thymine and
     absent Tier-1 ornithine.
  4. Unrecorded collection-tube / pre-analytical factor audit: apparent LC vs R
     survivors Aspartic Acid (No=231, RTErr = 23.6 s) and Sarcosine (No=562)
     correlate at r = 0.73-0.97 within every cohort separately (including HC
     alone) with Tier-2 Iminodiacetic acid (IDA, EDTA-degradation structural
     isomer of aspartate) and 5-Hydroxyectoine (r = 0.969 in HC), while clinic
     LC and Acute ICU are indistinguishable on IDA (p = 0.522). Conditioning on
     IDA removes Aspartic Acid (p = 0.175; whereas 0.3 s RT-error Isomer 1 of
     Aspartic Acid is flat at p = 0.848), cuts Sarcosine by 60%, and lowers
     5-fold OOF LC vs R LogReg AUROC from 0.913 -> 0.802 -> 0.682; only
     orthogonal Xanthine (r = -0.014 with IDA in LC; LC vs R q = 0.010, LC vs HC
     q = 0.030, R vs HC p = 0.560; RTErr = 28.9 s, adjusted q = 0.077) remains
     open to tube-matched MS/MS verification.

Privacy & scope: Zero raw participant IDs (`LC1..`, `R1..`, `HC1..`, `A1..`),
zero exact sampling dates, zero < 5 comorbidity or ICU counts (including omitting
the exact mild-R count whose complement is < 5), and zero individual min-max
ranges are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python saito-2024-front-immunol-lc-mecfs-metabolomics/reproduce.py
  OMP_NUM_THREADS=1 python saito-2024-front-immunol-lc-mecfs-metabolomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pdfplumber
from scipy import optimize, stats
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "saito-2024-front-immunol-lc-mecfs-metabolomics"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC10830702.1/PMC10830702.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10830702&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10830702/fullTextXML",
]
DS1_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC10830702.1/DataSheet_1.pdf",
]
DS2_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC10830702.1/DataSheet_2.xlsx",
]
EPMC_SUPP_ZIP = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10830702/supplementaryFiles"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                continue
            if magic is not None and not data.startswith(magic):
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def ensure_datasheets(cache: Path) -> tuple[Path, Path]:
    ds1 = cache / "DataSheet_1.pdf"
    ds2 = cache / "DataSheet_2.xlsx"
    try:
        download_with_fallback(DS1_URLS, ds1, magic=b"%PDF")
        download_with_fallback(DS2_URLS, ds2, magic=b"PK")
        return ds1, ds2
    except Exception:
        # Fallback: EuropePMC supplementaryFiles zip bundle
        zpath = download_with_fallback([EPMC_SUPP_ZIP], cache / "PMC10830702_supp.zip", magic=b"PK", timeout=120)
        with zipfile.ZipFile(zpath) as zf:
            for nm in zf.namelist():
                if nm.endswith("DataSheet_1.pdf"):
                    ds1.write_bytes(zf.read(nm))
                elif nm.endswith("DataSheet_2.xlsx"):
                    ds2.write_bytes(zf.read(nm))
        return ds1, ds2


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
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


def parse_datasheet1(pdf_path: Path) -> pd.DataFrame:
    rows = []
    with pdfplumber.open(pdf_path) as pdf:
        for pg in pdf.pages:
            for tbl in pg.extract_tables():
                for tr in tbl:
                    joined = " ".join((c or "").replace("\n", " ").strip() for c in tr).strip()
                    m = re.match(r"^(LC|R|HC|A)(\d+)\s+(\d+)\s+([MF])\s+(No|Hospital ward|ICU|NA)\b(.*)$", joined)
                    if not m:
                        continue
                    pfx, num, age, sex, hosp, rest = m.groups()
                    dates = re.findall(r"(\d{1,2}/\d{1,2}/202\d)", rest)
                    samp_day = np.nan
                    if pfx in ("LC", "R") and len(dates) >= 2:
                        dt = pd.to_datetime(dates[1], dayfirst=True)
                        samp_day = float((dt - pd.Timestamp("2021-01-01")).days)
                    rows.append({
                        "grp": pfx,
                        "num": int(num),
                        "age": int(age),
                        "female": 1 if sex == "F" else 0,
                        "mild": hosp == "No",
                        "samp_day": samp_day,
                    })
    df_out = pd.DataFrame(rows)
    assert len(df_out) == 75, f"Expected 75 DataSheet_1 rows, got {len(df_out)}"
    return df_out


def load_datasheet2(xlsx_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = pd.read_excel(xlsx_path, sheet_name="Supplemental Table 2", header=None)
    row2 = raw.iloc[1].tolist()
    data = raw.iloc[3:].copy().reset_index(drop=True)
    meta_names = [
        "No", "RT_s", "Norm_RT_s", "mz_light", "mz_heavy", "Neutral_Mass", "Intensity",
        "nCharge", "nTag", "Tier",
        "T1_LibNo", "T1_ExtID", "T1_Compound", "T1_MassErr_ppm", "T1_RTErr_s",
        "T2_LibNo", "T2_ExtID", "T2_Compound", "T2_MassErr_ppm", "T2_RTErr_s",
        "T3_nRxn_or_0", "T3_col21", "T3_col22", "Missing_Ratio",
    ]
    sample_cols = [str(v) for v in row2[24:]]
    data.columns = meta_names + sample_cols

    samp_info = []
    for c in sample_cols:
        m = re.match(r"IsoMS_results_(A|C|HC|L|QC)(\d*)_P(\d)-([A-Z])-(\d+)_1_(\d+)_", c)
        assert m, f"Unexpected DataSheet_2 column header"
        pfx, num, plate, _wr, _wc, inj = m.groups()
        grp = {"A": "A", "C": "R", "HC": "HC", "L": "LC", "QC": "QC"}[pfx]
        samp_info.append({
            "col": c, "group": grp, "num": int(num) if num else 0,
            "plate": int(plate), "inj_order": int(inj),
        })
    df_s = pd.DataFrame(samp_info)
    num_cols = ["No", "RT_s", "Norm_RT_s", "Neutral_Mass", "T1_MassErr_ppm", "T1_RTErr_s", "T2_MassErr_ppm", "T2_RTErr_s"] + sample_cols
    for c in num_cols:
        data[c] = pd.to_numeric(data[c], errors="coerce")
    return data, df_s


def compare_two_groups(X_log: np.ndarray, idx1: np.ndarray, idx2: np.ndarray):
    a, b = X_log[:, idx1], X_log[:, idx2]
    lfc = np.nanmean(a, axis=1) - np.nanmean(b, axis=1)
    _, pw = stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    return lfc, pw


def oof_logreg_auc(X: np.ndarray, y: np.ndarray) -> float:
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    preds = np.zeros(len(y))
    for tr, te in skf.split(X, y):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(C=0.1, max_iter=1000).fit(sc.transform(X[tr]), y[tr])
        preds[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, preds))


def oof_pls_auc(X: np.ndarray, y: np.ndarray) -> float:
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    preds = np.zeros(len(y))
    for tr, te in skf.split(X, y):
        sc = StandardScaler().fit(X[tr])
        pls = PLSRegression(n_components=2).fit(sc.transform(X[tr]), y[tr])
        preds[te] = pls.predict(sc.transform(X[te])).ravel()
    return float(roc_auc_score(y, preds))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Saito et al. (Front Immunol 2024) LC-ME/CFS metabolomics audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC10830702 XML, DataSheet_1.pdf, and DataSheet_2.xlsx...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC10830702.xml")
    ds1_path, ds2_path = ensure_datasheets(cache)

    xml_text = re.sub(r"\s+", " ", "".join(ET.parse(xml_path).getroot().itertext()))
    df_m = parse_datasheet1(ds1_path)
    data, df_s = load_datasheet2(ds2_path)

    t1_mask = (data["Tier"].astype(str).str.strip() == "Tier 1").values
    qc_cols = df_s.loc[df_s["group"] == "QC", "col"].tolist()
    bio_s = df_s[df_s["group"] != "QC"].copy().reset_index(drop=True)
    bio_cols = bio_s["col"].tolist()

    X_qc = data[qc_cols].values.astype(float)
    qc_cv = np.nanstd(X_qc, axis=1, ddof=1) / np.nanmean(X_qc, axis=1) * 100.0
    X_raw = data[bio_cols].values.astype(float)
    X_log = np.log2(np.where(X_raw > 0, X_raw, np.nan))

    # Attach sequential demographics from DataSheet_1 (matching LC/R/HC/A rows cleanly)
    ds1_by_grp = {g: df_m[df_m["grp"] == g].reset_index(drop=True) for g in ["A", "HC", "R", "LC"]}
    bio_s["age"] = [ds1_by_grp[r["group"]].iloc[r["num"] - 1]["age"] for _, r in bio_s.iterrows()]
    bio_s["female"] = [ds1_by_grp[r["group"]].iloc[r["num"] - 1]["female"] for _, r in bio_s.iterrows()]
    bio_s["mild"] = [ds1_by_grp[r["group"]].iloc[r["num"] - 1]["mild"] for _, r in bio_s.iterrows()]

    # =========================================================================
    # 1. Analytical QC, Run Balance & Non-Acute PCA (Plate/Injection Order PC1)
    # =========================================================================
    print("\n=== 1. Analytical QC, Plate/Injection Balance & Non-Acute PCA ===")
    plate_ct = pd.crosstab(bio_s["group"], bio_s["plate"])
    chi2_pl, p_pl, _, _ = stats.chi2_contingency(plate_ct)
    _, p_inj = stats.kruskal(*[bio_s.loc[bio_s["group"] == g, "inj_order"].values for g in ["A", "HC", "LC", "R"]])
    print(
        f"DataSheet_2: {len(data)} peak pairs ({int(t1_mask.sum())} Tier-1, text claims 2,584) x {len(bio_s)} bio + {len(qc_cols)} QCs | "
        f"median QC CV = {np.nanmedian(qc_cv):.2f}% all / {np.nanmedian(qc_cv[t1_mask]):.2f}% Tier-1"
    )
    print(f"Run balance across groups: Plate chi2={chi2_pl:.3f} (p={p_pl:.3f}), Injection Order KW p={p_inj:.3f}")

    non_a = bio_s["group"].values != "A"
    Z_na = StandardScaler().fit_transform(X_log[:, non_a].T)
    pca = PCA(n_components=3, random_state=0).fit(Z_na)
    pcs = pca.transform(Z_na)
    sub_na = bio_s.loc[non_a].reset_index(drop=True)
    for k in range(2):
        r_i, p_ri = stats.spearmanr(pcs[:, k], sub_na["inj_order"])
        _, p_p = stats.ttest_ind(pcs[sub_na["plate"] == 1, k], pcs[sub_na["plate"] == 2, k], equal_var=False)
        _, p_g = stats.f_oneway(*[pcs[sub_na["group"] == g, k] for g in ["HC", "LC", "R"]])
        print(
            f"  Non-acute PC{k+1} ({100*pca.explained_variance_ratio_[k]:.1f}% var): "
            f"Group ANOVA p={p_g:.4g} | Plate Welch p={p_p:.3e} | InjOrder rho={r_i:+.3f} (p={p_ri:.4f})"
        )

    # =========================================================================
    # 2. Pre-Pandemic HC Storage / Proteolysis Artifact & Pairwise BH-FDR
    # =========================================================================
    print("\n=== 2. Pre-Pandemic HC Storage/Proteolysis Artifact & Pairwise BH-FDR ===")
    grp_idx = {g: np.where(bio_s["group"].values == g)[0] for g in ["A", "HC", "R", "LC"]}
    pair_res = {}
    for g1, g2 in [("R", "HC"), ("LC", "HC"), ("LC", "R")]:
        lfc, pw = compare_two_groups(X_log, grp_idx[g1], grp_idx[g2])
        q_all = multipletests(pw, method="fdr_bh")[1]
        q_t1 = np.full(len(data), np.nan)
        q_t1[t1_mask] = multipletests(pw[t1_mask], method="fdr_bh")[1]
        pair_res[(g1, g2)] = {"lfc": lfc, "pw": pw, "q_all": q_all, "q_t1": q_t1}
        print(
            f"  {g1:2s} vs {g2:2s}: ALL BH q<0.05 = {int((q_all < 0.05).sum()):3d}/{len(data)} | "
            f"Tier-1 BH q<0.05 = {int((q_t1[t1_mask] < 0.05).sum()):2d}/{int(t1_mask.sum())}"
        )

    r_all = float(stats.pearsonr(pair_res[("R", "HC")]["lfc"], pair_res[("LC", "HC")]["lfc"])[0])
    r_t1 = float(stats.pearsonr(pair_res[("R", "HC")]["lfc"][t1_mask], pair_res[("LC", "HC")]["lfc"][t1_mask])[0])
    sig_rhc_t1 = (pair_res[("R", "HC")]["q_t1"] < 0.05) & t1_mask
    same_sign_t1 = 100.0 * float(np.mean(np.sign(pair_res[("R", "HC")]["lfc"][sig_rhc_t1]) == np.sign(pair_res[("LC", "HC")]["lfc"][sig_rhc_t1])))
    print(f"  R vs HC & LC vs HC log2FC concordance: r={r_all:.3f} (all 2,075), r={r_t1:.3f} (Tier-1; {same_sign_t1:.1f}% same sign among 35 R vs HC Tier-1 hits)")

    # Dipeptides + Glutamine + Thymine storage markers
    dipep_pat = re.compile(
        r"\b(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)-"
        r"(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Hyp)\b|"
        r"(?:Alanyl|Arginyl|Aspartyl|Cysteinyl|Glutamyl|Glutaminyl|Glycyl|Histidyl|Isoleucyl|Leucyl|"
        r"Lysyl|Methionyl|Phenylalanyl|Prolyl|Seryl|Threonyl|Tryptophyl|Tyrosyl|Valyl)-",
        re.I,
    )
    comp_name = data["T1_Compound"].fillna(data["T2_Compound"]).fillna("")
    is_dipep = comp_name.astype(str).apply(lambda s: bool(dipep_pat.search(s))).values
    dp_rhc = int((pair_res[("R", "HC")]["q_all"][is_dipep] < 0.05).sum())
    print(f"  Storage proteolysis: {dp_rhc}/{int(is_dipep.sum())} Tier-1/2 dipeptides pass FDR < 0.05 in R vs HC.")

    def idx_no(no_val: int) -> int:
        return int(data.index[data["No"] == no_val][0])

    for no_val, lbl in [(108, "Glutamine"), (189, "Glutamic Acid"), (911, "Thymine")]:
        j = idx_no(no_val)
        lfc_rh = pair_res[("R", "HC")]["lfc"][j]
        p_rh = pair_res[("R", "HC")]["pw"][j]
        q_rh = pair_res[("R", "HC")]["q_t1"][j]
        print(f"  {lbl:15s} (No={no_val}): R vs HC log2FC={lfc_rh:+.3f} ({2**abs(lfc_rh):.1f}x), Welch p={p_rh:.2e}, Tier-1 q={q_rh:.4f}")

    # =========================================================================
    # 3. Headline Serine Failure, Text Inversions & Covariate-Adjusted Candidates
    # =========================================================================
    print("\n=== 3. Headline Serine, Text Inversions & Covariate-Adjusted Tier-1 Candidates ===")
    orn_in_t1 = bool(data.loc[t1_mask, "T1_Compound"].fillna("").str.contains("ornithine", case=False).any())
    print(f"  Ornithine present in Tier 1: {orn_in_t1} | Methods mentions EDTA/heparin/citrate tube: {bool(re.search(r'edta|heparin|citrate', xml_text, re.I))}")

    m_lcr = bio_s["group"].isin(["LC", "R"]).values
    df_lcr = bio_s.loc[m_lcr].copy()
    df_lcr["is_LC"] = (df_lcr["group"] == "LC").astype(float)
    df_lcr["inj_z"] = (df_lcr["inj_order"] - df_lcr["inj_order"].mean()) / df_lcr["inj_order"].std()

    # Tier-1-wide adjusted p-values (Age + Sex + Plate + InjOrder) for LC vs R
    t1_indices = np.where(t1_mask)[0]
    p_adj_t1 = []
    b_adj_t1 = []
    for j in t1_indices:
        fit = sm.OLS(X_log[j, m_lcr], sm.add_constant(df_lcr[["is_LC", "age", "female", "plate", "inj_z"]])).fit()
        p_adj_t1.append(float(fit.pvalues["is_LC"]))
        b_adj_t1.append(float(fit.params["is_LC"]))
    q_adj_t1 = multipletests(p_adj_t1, method="fdr_bh")[1]
    adj_lookup = {int(data.loc[j, "No"]): (b, p, q) for j, b, p, q in zip(t1_indices, b_adj_t1, p_adj_t1, q_adj_t1)}

    for no_val, lbl in [(169, "Serine"), (43, "Taurine"), (562, "Sarcosine"), (231, "Aspartic Acid"), (195, "Isomer 1 AspAcid"), (488, "Xanthine")]:
        j = idx_no(no_val)
        lcr_lfc, lcr_p, lcr_q = pair_res[("LC", "R")]["lfc"][j], pair_res[("LC", "R")]["pw"][j], pair_res[("LC", "R")]["q_t1"][j]
        lchc_lfc, lchc_p, lchc_q = pair_res[("LC", "HC")]["lfc"][j], pair_res[("LC", "HC")]["pw"][j], pair_res[("LC", "HC")]["q_t1"][j]
        rhc_lfc, rhc_p = pair_res[("R", "HC")]["lfc"][j], pair_res[("R", "HC")]["pw"][j]
        b_adj, p_adj, q_adj = adj_lookup[no_val]
        # Mild non-hospitalized subset (no <5 complement count printed)
        df_mild = df_lcr[df_lcr["mild"]].copy()
        y_mild = X_log[j, m_lcr][df_lcr["mild"].values]
        fit_m = sm.OLS(y_mild, sm.add_constant(df_mild[["is_LC", "age", "female", "plate", "inj_z"]])).fit()
        rterr = data.loc[j, "T1_RTErr_s"]
        print(
            f"  {lbl:17s} (No={no_val:3d}, RTErr={rterr:4.1f}s): LCvR={lcr_lfc:+.3f} (p={lcr_p:.3g}, q={lcr_q:.3g}; "
            f"adj b={b_adj:+.3f}, p={p_adj:.3g}, q={q_adj:.3g}; mild adj p={fit_m.pvalues['is_LC']:.3g}) | "
            f"LCvHC={lchc_lfc:+.3f} (p={lchc_p:.3g}, q={lchc_q:.3g}) | RvHC={rhc_lfc:+.3f} (p={rhc_p:.3g})"
        )

    # Sampling-date check (aggregate p & within-group Spearman only; zero dates printed)
    lc_days = df_m.loc[df_m["grp"] == "LC", "samp_day"].dropna().values
    r_days = df_m.loc[df_m["grp"] == "R", "samp_day"].dropna().values
    _, p_date = stats.mannwhitneyu(lc_days, r_days)
    print(f"  2021 LC vs R sampling-date balance (n={len(lc_days)} vs {len(r_days)}): MWU p={p_date:.3f} (no collection-date shift between LC and R)")

    # =========================================================================
    # 4. Iminodiacetic Acid (IDA) / 5-Hydroxyectoine Cluster & Conditional Tests
    # =========================================================================
    print("\n=== 4. Within-Group Iminodiacetic Acid (No=261) / 5-Hydroxyectoine (No=437) Factor ===")
    j_ida, j_ect, j_sarc, j_asp, j_iso1, j_xan = (idx_no(x) for x in [261, 437, 562, 231, 195, 488])
    for g in ["HC", "R", "LC", "A"]:
        m = bio_s["group"].values == g
        r_si = float(stats.pearsonr(X_log[j_sarc, m], X_log[j_ida, m])[0])
        r_se = float(stats.pearsonr(X_log[j_sarc, m], X_log[j_ect, m])[0])
        r_ai = float(stats.pearsonr(X_log[j_asp, m], X_log[j_ida, m])[0])
        r_xi = float(stats.pearsonr(X_log[j_xan, m], X_log[j_ida, m])[0])
        print(f"  Within {g:2s} (n={int(m.sum()):2d}): r(Sarc,IDA)={r_si:+.3f}, r(Sarc,5-OH-Ect)={r_se:+.3f}, r(Asp,IDA)={r_ai:+.3f}, r(Xan,IDA)={r_xi:+.3f}")

    # Clinic LC vs Acute ICU on IDA
    _, p_lc_a_ida = stats.ttest_ind(X_log[j_ida, grp_idx["LC"]], X_log[j_ida, grp_idx["A"]], equal_var=False)
    lfc_lc_a_ida = float(X_log[j_ida, grp_idx["LC"]].mean() - X_log[j_ida, grp_idx["A"]].mean())
    n_hc_gt07 = int(np.sum(np.abs([stats.pearsonr(X_log[j_ida, grp_idx["HC"]], X_log[k, grp_idx["HC"]])[0] for k in range(len(data))]) > 0.7))
    print(f"  Clinic LC vs Acute ICU on IDA: log2FC={lfc_lc_a_ida:+.3f} (Welch p={p_lc_a_ida:.3f}); features |r|>0.7 with IDA inside HC alone = {n_hc_gt07}/{len(data)}")

    # Conditional independence in LC vs R adjusting for IDA
    is_lc = df_lcr["is_LC"].values
    ida_lcr = X_log[j_ida, m_lcr]
    for lbl, j in [("Aspartic Acid (231)", j_asp), ("Sarcosine (562)", j_sarc), ("Xanthine (488)", j_xan)]:
        y = X_log[j, m_lcr]
        f0 = sm.OLS(y, sm.add_constant(is_lc)).fit()
        f1 = sm.OLS(y, sm.add_constant(np.column_stack([is_lc, ida_lcr]))).fit()
        print(
            f"  Cond. on IDA | {lbl:19s}: unadj={f0.params[1]:+.3f} (p={f0.pvalues[1]:.2e}) -> "
            f"adj={f1.params[1]:+.3f} (p={f1.pvalues[1]:.4g}, beta_IDA={f1.params[2]:+.3f}, p_IDA={f1.pvalues[2]:.2e}, R^2={f1.rsquared:.3f})"
        )

    # 5-fold OOF AUROC sensitivity removing IDA-correlated Tier-1 features
    r_t1_ida = np.array([abs(stats.pearsonr(ida_lcr, X_log[j, m_lcr])[0]) for j in t1_indices])
    y_lcr = is_lc.astype(int)
    auc_all_t1 = oof_logreg_auc(X_log[t1_indices][:, m_lcr].T, y_lcr)
    auc_pls_t1 = oof_pls_auc(X_log[t1_indices][:, m_lcr].T, y_lcr)
    auc_no05 = oof_logreg_auc(X_log[t1_indices[r_t1_ida <= 0.5]][:, m_lcr].T, y_lcr)
    auc_no03 = oof_logreg_auc(X_log[t1_indices[r_t1_ida <= 0.3]][:, m_lcr].T, y_lcr)
    m_rhc = bio_s["group"].isin(["R", "HC"]).values
    auc_rhc_lr = oof_logreg_auc(X_log[t1_indices][:, m_rhc].T, (bio_s.loc[m_rhc, "group"].values == "R").astype(int))
    print(
        f"\n=== 5. 5-Fold OOF Classification & Exact Noncentral-t Power (MDE80) ===\n"
        f"  LC vs R Tier-1 OOF LogReg AUROC: all 171 = {auc_all_t1:.3f} (PLS2 = {auc_pls_t1:.3f}) -> "
        f"drop |r(IDA)|>0.5 ({int((r_t1_ida > 0.5).sum())} feats) = {auc_no05:.3f} -> "
        f"drop |r(IDA)|>0.3 ({int((r_t1_ida > 0.3).sum())} feats) = {auc_no03:.3f}\n"
        f"  R vs HC Tier-1 OOF LogReg AUROC = {auc_rhc_lr:.3f} (pre-pandemic storage separation)\n"
        f"  Exact MDE80 (alpha=0.05, 80% power): LC (30) vs R (15) nominal d={exact_mde80(30, 15):.3f} SD "
        f"(Bonf-171 d={exact_mde80(30, 15, 0.05/171):.3f} SD); R (15) vs HC (15) nominal d={exact_mde80(15, 15):.3f} SD"
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
