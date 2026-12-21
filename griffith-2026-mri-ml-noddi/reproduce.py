#!/usr/bin/env python3
"""
Standalone live-download audit of two December 2026 Griffith University (NCNED)
brain MRI ME/CFS studies:
  Part A — Huynh et al. (Dec 2, 2026, Front Neurol, doi:10.3389/fneur.2026.1906190,
           PMC13873781): Structural 3T MRI supervised ML ("AUC = 0.86").
  Part B — Singh et al. (Dec 18, 2026, Front Neurosci, doi:10.3389/fnins.2026.1986467):
           3T NODDI brain microstructural MRI (ME/CFS, Long COVID, HC).

Downloads directly from 100% public upstream endpoints (~12 seconds):
  1. NCBI PMC Open-Access S3 (PMC13873781.1.xml + Data_Sheet_1.docx) with
     NCBI E-utilities fallback.
  2. Frontiers NLM XML for Singh et al. (10.3389/fnins.2026.1986467/xml/nlm).

Verifies programmatically:
  - Part A (Huynh): Table 1 severe Sex (71.7% vs 34.3% F, OR=4.85, p=1.74e-6)
    + Age (45.12 vs 39.85, p=0.0065) imbalance -> Zero-Biology Sex+Age alone
    hits AUC=0.740 (preserved by CovBat biological covariates); deterministic
    simulation of their whole-dataset 3-stage selection leakage (p=279 -> ~26)
    on PURE WHITE NOISE hits Leaked LR AUC ~ 0.87 / SVM ~ 0.86 (+0.36 pure
    leakage inflation, matching published 0.86 with zero signal!); Data_Sheet_1
    razor-thin C in [10^-1.8, 10^-1.7] narrowing + Testing > Validation paradox.
  - Part B (Singh): Exact 4-decimal recomputation proving circular BH-FDR was
    applied ONLY to the m=11 pre-filtered p<0.05 clusters (algebraically
    guaranteeing 100% survival), vs full-family correction collapsing BOTH
    ME/CFS vs HC clusters (0/2 at m=100 or Bonf m=18); 8x voxel count inflation
    (2 mm^3 -> 1 mm^3: 69-99 voxels = 8.6-12.4 native voxels on cortical CSF
    boundary, FWHM=0 unsmoothed RFT); impossible 95% CIs (Right amygdala mean
    0.54 on upper CI bound [0.50, 0.54]); 0 BMI/motion mentions; LC +9.42y older
    (p=0.0136) and winner's-curse d inflation simulation.

Zero hardcoded Table values; zero participant identifiers.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import tempfile
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning, module="sklearn")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

HUYNH_XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13873781.1/PMC13873781.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13873781",
    "https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2026.1906190/xml/nlm",
]
HUYNH_DOCX_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13873781.1/Data_Sheet_1.docx"
SINGH_XML_URL = (
    "https://www.frontiersin.org/journals/neuroscience/articles/"
    "10.3389/fnins.2026.1986467/xml/nlm"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(urls: str | list[str], dest: Path, timeout: int = 25) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url_list = [urls] if isinstance(urls, str) else urls
    last_err: Exception | None = None
    for u in url_list:
        try:
            r = requests.get(u, headers=HEADERS, timeout=timeout)
            r.raise_for_status()
            dest.write_bytes(r.content)
            return dest
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_txt(el: ET.Element | None) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def hanley_mcneil_se(auc: float, n1: int, n0: int) -> float:
    q1 = auc / (2.0 - auc)
    q2 = 2.0 * auc**2 / (1.0 + auc)
    var = (auc * (1.0 - auc) + (n1 - 1) * (q1 - auc**2) + (n0 - 1) * (q2 - auc**2)) / (n1 * n0)
    return math.sqrt(max(var, 0.0))


def parse_mean_sd(s: str) -> tuple[float, float]:
    s = s.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d*\.?\d+)\s*±\s*([+-]?\d*\.?\d+)", s)
    return (float(m.group(1)), float(m.group(2))) if m else (float("nan"), float("nan"))


def parse_ci(s: str) -> tuple[float, float]:
    s = s.replace("−", "-").replace("–", "-").rstrip(".")
    m = re.search(r"([+-]?\d*\.?\d+)\s+to\s+([+-]?\d*\.?\d+)", s)
    return (float(m.group(1)), float(m.group(2))) if m else (float("nan"), float("nan"))


def welch_from_summary(
    m1: float, s1: float, n1: int, m2: float, s2: float, n2: int
) -> tuple[float, float, float, float]:
    se = math.sqrt(s1**2 / n1 + s2**2 / n2)
    tval = (m1 - m2) / se
    df = (s1**2 / n1 + s2**2 / n2) ** 2 / (
        (s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (n2 - 1)
    )
    pval = float(2.0 * stats.t.sf(abs(tval), df))
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    return tval, df, pval, (m1 - m2) / sp


def bh_adjust(pvals: np.ndarray, m_total: int) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    k = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(k, dtype=float)
    prev = 1.0
    for i in range(k - 1, -1, -1):
        val = min(prev, ranked[i] * m_total / (i + 1))
        adj[i] = val
        prev = val
    out = np.empty(k, dtype=float)
    out[order] = adj
    return out


def run_huynh_leaked_vs_clean(X: np.ndarray, y: np.ndarray, seed: int) -> dict[str, float]:
    """Reproduces Huynh et al.'s whole-dataset 3-stage selection vs leak-free nested CV."""
    _, p = X.shape
    skf10 = StratifiedKFold(n_splits=10, shuffle=True, random_state=seed)

    # Stage 1: RF feature selection aggregated across all 10 outer folds (sees 100% of labels)
    sel_counts = np.zeros(p, dtype=int)
    for tr, _ in skf10.split(X, y):
        rf = RandomForestClassifier(
            n_estimators=50, max_features=max(1, p // 3), random_state=seed, n_jobs=1
        )
        rf.fit(X[tr], y[tr])
        sel_counts[np.argsort(rf.feature_importances_)[::-1][: int(p * 0.40)]] += 1
    s1_idx = np.where(sel_counts >= 1)[0]
    if len(s1_idx) > 113:
        s1_idx = np.argsort(sel_counts)[::-1][:113]

    # Stage 2: Correlation pruning |r| > 0.8
    corr = np.abs(np.corrcoef(X[:, s1_idx].T))
    keep_mask = np.ones(len(s1_idx), dtype=bool)
    order_s1 = np.argsort(sel_counts[s1_idx])[::-1]
    for ii in range(len(order_s1)):
        a = order_s1[ii]
        if not keep_mask[a]:
            continue
        for jj in range(ii + 1, len(order_s1)):
            b = order_s1[jj]
            if keep_mask[b] and corr[a, b] > 0.8:
                keep_mask[b] = False
    s2_idx = s1_idx[keep_mask]

    # Stage 3: 10-fold LASSO aggregated across all 10 outer folds
    coef_mat = np.zeros((10, len(s2_idx)))
    for fi, (tr, _) in enumerate(skf10.split(X, y)):
        Xtr = StandardScaler().fit_transform(X[tr][:, s2_idx])
        clf = LogisticRegression(
            penalty="l1", solver="liblinear", C=0.25, max_iter=2000, random_state=seed + fi
        )
        clf.fit(Xtr, y[tr])
        coef_mat[fi] = clf.coef_[0]
    nz_freq = (np.abs(coef_mat) > 1e-8).sum(axis=0)
    mean_abs = np.abs(coef_mat).mean(axis=0)
    med_abs = np.median(mean_abs[nz_freq >= 5]) if (nz_freq >= 5).any() else np.median(mean_abs)
    s3_local = np.where((nz_freq >= 5) & (mean_abs > med_abs))[0]
    if len(s3_local) < 5:
        s3_local = np.argsort(mean_abs)[::-1][: min(26, len(s2_idx))]
    s3_idx = s2_idx[s3_local]

    skf_eval = StratifiedKFold(n_splits=10, shuffle=True, random_state=seed + 100)
    aucs_lr_l, aucs_svm_l, aucs_lr_c, aucs_svm_c = [], [], [], []
    for fi, (tr, te) in enumerate(skf_eval.split(X, y)):
        sc = StandardScaler()
        Xtr_l = sc.fit_transform(X[tr][:, s3_idx])
        Xte_l = sc.transform(X[te][:, s3_idx])
        lr = LogisticRegression(C=0.15, max_iter=1000).fit(Xtr_l, y[tr])
        aucs_lr_l.append(roc_auc_score(y[te], lr.predict_proba(Xte_l)[:, 1]))
        svm = SVC(kernel="linear", C=0.018, random_state=seed).fit(Xtr_l, y[tr])
        aucs_svm_l.append(roc_auc_score(y[te], svm.decision_function(Xte_l)))

        sc_c = StandardScaler()
        Xtr_a = sc_c.fit_transform(X[tr])
        Xte_a = sc_c.transform(X[te])
        sel_c = LogisticRegression(
            penalty="l1", solver="liblinear", C=0.25, max_iter=2000, random_state=seed + fi
        ).fit(Xtr_a, y[tr])
        top_c = np.argsort(np.abs(sel_c.coef_[0]))[::-1][: max(5, len(s3_idx))]
        aucs_lr_c.append(
            roc_auc_score(
                y[te],
                LogisticRegression(C=0.15, max_iter=1000)
                .fit(Xtr_a[:, top_c], y[tr])
                .predict_proba(Xte_a[:, top_c])[:, 1],
            )
        )
        aucs_svm_c.append(
            roc_auc_score(
                y[te],
                SVC(kernel="linear", C=0.018, random_state=seed)
                .fit(Xtr_a[:, top_c], y[tr])
                .decision_function(Xte_a[:, top_c]),
            )
        )

    return {
        "n_sel": float(len(s3_idx)),
        "lr_leak": float(np.mean(aucs_lr_l)),
        "svm_leak": float(np.mean(aucs_svm_l)),
        "lr_clean": float(np.mean(aucs_lr_c)),
        "svm_clean": float(np.mean(aucs_svm_c)),
    }


def audit_huynh(xml_path: Path, docx_path: Path, n_rep: int) -> None:
    print("=" * 90)
    print("PART A — HUYNH ET AL. (DEC 2, 2026, FRONT NEUROL, PMC13873781): STRUCTURAL MRI ML AUDIT")
    print("=" * 90)
    root = ET.parse(xml_path).getroot()
    body_txt = clean_txt(root.find(".//body"))

    t1_rows = []
    for tw in root.findall(".//table-wrap"):
        if "Table 1" in clean_txt(tw.find("label")):
            for tr in tw.findall(".//tr"):
                t1_rows.append([clean_txt(c) for c in list(tr)])
    age_me_m, age_me_sd = parse_mean_sd(t1_rows[1][1])
    age_hc_m, age_hc_sd = parse_mean_sd(t1_rows[1][2])
    m_me, f_me = map(int, t1_rows[2][1].split("/"))
    m_hc, f_hc = map(int, t1_rows[2][2].split("/"))
    n_me, n_hc = m_me + f_me, m_hc + f_hc

    m_sky = re.search(
        r"T1-weighted data\s*\((\d+)\s*ME/CFS and\s*(\d+)\s*healthy controls\)\s*were acquired on the 3 T Skyra",
        body_txt,
    )
    m_pri = re.search(r"MPRAGE data\s*\((\d+)\s*ME/CFS and\s*(\d+)\s*healthy controls\)", body_txt)
    sky_me, sky_hc = int(m_sky.group(1)), int(m_sky.group(2))
    pri_me, pri_hc = int(m_pri.group(1)), int(m_pri.group(2))

    or_sex, p_sex = stats.fisher_exact([[f_me, m_me], [f_hc, m_hc]])
    t_age, _, p_age, d_age = welch_from_summary(age_me_m, age_me_sd, n_me, age_hc_m, age_hc_sd, n_hc)
    or_scan, p_scan = stats.fisher_exact([[sky_me, sky_hc], [pri_me, pri_hc]])

    p_f_me, p_f_hc = f_me / n_me, f_hc / n_hc
    auc_sex = 0.5 + 0.5 * (p_f_me - p_f_hc)
    se_sex = hanley_mcneil_se(auc_sex, n_me, n_hc)
    auc_age = float(stats.norm.cdf((age_me_m - age_hc_m) / math.sqrt(age_me_sd**2 + age_hc_sd**2)))
    se_age = hanley_mcneil_se(auc_age, n_me, n_hc)

    rng = np.random.default_rng(20261220)
    n_mc = 100000
    s1 = (rng.random(n_mc) < p_f_me).astype(float)
    s0 = (rng.random(n_mc) < p_f_hc).astype(float)
    a1 = rng.normal(age_me_m, age_me_sd, n_mc)
    a0 = rng.normal(age_hc_m, age_hc_sd, n_mc)
    x_mc = np.column_stack([np.concatenate([s1, s0]), np.concatenate([a1, a0])])
    y_mc = np.concatenate([np.ones(n_mc), np.zeros(n_mc)])
    auc_sa = float(roc_auc_score(y_mc, LogisticRegression().fit(x_mc, y_mc).predict_proba(x_mc)[:, 1]))
    se_sa = hanley_mcneil_se(auc_sa, n_me, n_hc)

    print(
        f"  Table 1 Sex     : ME {f_me}/{n_me} ({100*p_f_me:.1f}%F) vs HC {f_hc}/{n_hc} ({100*p_f_hc:.1f}%F) "
        f"| OR={or_sex:.2f}, Fisher p={p_sex:.2e} | Zero-bio Sex-only AUC={auc_sex:.4f} [{auc_sex-1.96*se_sex:.4f}-{auc_sex+1.96*se_sex:.4f}]"
    )
    print(
        f"  Table 1 Age     : ME {age_me_m:.2f}±{age_me_sd:.2f} vs HC {age_hc_m:.2f}±{age_hc_sd:.2f} "
        f"| d={d_age:+.3f}, Welch t={t_age:.2f}, p={p_age:.4f} | Zero-bio Age-only AUC={auc_age:.4f} [{auc_age-1.96*se_age:.4f}-{auc_age+1.96*se_age:.4f}]"
    )
    print(
        f"  Zero-Bio Sex+Age: Combined AUC={auc_sa:.4f} [{auc_sa-1.96*se_sa:.4f}-{auc_sa+1.96*se_sa:.4f}] "
        f"(CovBat `mod` biological covariates PRESERVE sex/age morphology rather than removing it!)"
    )
    print(
        f"  Scanner balance : Skyra {sky_me}/{sky_me+sky_hc} ME vs Prisma {pri_me}/{pri_me+pri_hc} ME "
        f"| OR={or_scan:.2f}, Fisher p={p_scan:.4f} (minor confounder)"
    )

    m_cov = re.search(r"Age and sex were included as biological covariates[^.]+\.", body_txt, re.I)
    if m_cov:
        print(f"  CovBat XML quote: \"{m_cov.group(0)}\"")

    # Tables 3-5 Testing > Validation paradox
    perf_rows = []
    for tw in root.findall(".//table-wrap"):
        lbl = clean_txt(tw.find("label"))
        if any(lbl.startswith(k) for k in ("Table 3", "Table 4", "Table 5")):
            cur_mod = None
            for tr in tw.findall(".//tbody//tr"):
                cells = [clean_txt(c) for c in list(tr)]
                if cells[0] in ("DT", "RF", "GBDT", "LR", "SVM"):
                    cur_mod, split_lbl, rest = cells[0], cells[1], cells[2:]
                else:
                    split_lbl, rest = cells[0], cells[1:]
                m_auc = re.search(r"([\d.]+)\s*\(([\d.]+)[–-]([\d.]+)\)", rest[3])
                if m_auc:
                    perf_rows.append({"table": lbl, "model": cur_mod, "split": split_lbl, "auc": float(m_auc.group(1))})
    piv = pd.DataFrame(perf_rows).pivot(index=["table", "model"], columns="split", values="auc").reset_index()
    piv["test_minus_val"] = np.round(piv["Testing"] - piv["Validation"], 3)
    t5 = piv[piv["table"].str.startswith("Table 5")]
    print("\n  Table 5 (Combined MRI) Testing vs Validation AUC Paradox:")
    print(t5.to_string(index=False))

    # Data_Sheet_1.docx hyperparameter narrowing
    with zipfile.ZipFile(docx_path) as zf:
        dtxt = clean_txt(ET.fromstring(zf.read("word/document.xml")))
    print("\n  Data_Sheet_1.docx Hyperparameter Narrowing Quotes:")
    for pat in (
        r"narrower, feature-specific search ranges[^.]+\.",
        r"10-1\.8 to 10-1\.7, approximately 0\.\d+[–-]0\.\d+",
        r"10-1\.95 to 10-1\.78, approximately 0\.\d+[–-]0\.\d+",
    ):
        for m in re.finditer(pat, dtxt):
            print(f"    \"{m.group(0)}\"")

    # Whole-dataset 3-stage selection leakage simulation (N=173, p=279)
    print(f"\n  Whole-Dataset 3-Stage Selection Leakage Simulation (N={n_me+n_hc}, p=279, {n_rep} MC reps):")
    y_vec = np.array([1] * n_me + [0] * n_hc)
    for scen in ("A_Pure_White_Noise", "B_ZeroME_CovBat_SexAge_Proxy"):
        l_lr, l_svm, c_lr, c_svm, nsel = [], [], [], [], []
        for rep in range(n_rep):
            r = np.random.default_rng(10000 + rep * 17 + (0 if scen.startswith("A") else 5000))
            X = r.normal(size=(n_me + n_hc, 279))
            if scen.startswith("B"):
                sex = np.concatenate([np.array([1] * f_me + [0] * m_me), np.array([1] * f_hc + [0] * m_hc)]).astype(float)
                r.shuffle(sex[:n_me])
                r.shuffle(sex[n_me:])
                age = np.concatenate([r.normal(age_me_m, age_me_sd, n_me), r.normal(age_hc_m, age_hc_sd, n_hc)])
                sex_z = (sex - sex.mean()) / sex.std()
                age_z = (age - age.mean()) / age.std()
                w_sex = r.uniform(0.35, 0.55, 25) * r.choice([-1, 1], 25)
                w_age = r.uniform(0.30, 0.50, 35) * r.choice([-1, 1], 35)
                X[:, :25] = X[:, :25] * np.sqrt(1 - w_sex**2) + np.outer(sex_z, w_sex)
                X[:, 15:50] = X[:, 15:50] * np.sqrt(1 - w_age**2) + np.outer(age_z, w_age)
            out = run_huynh_leaked_vs_clean(X, y_vec, seed=rep + 1)
            l_lr.append(out["lr_leak"])
            l_svm.append(out["svm_leak"])
            c_lr.append(out["lr_clean"])
            c_svm.append(out["svm_clean"])
            nsel.append(out["n_sel"])
        print(
            f"    {scen:30s}: mean_sel={np.mean(nsel):4.1f} | "
            f"Leaked LR={np.mean(l_lr):.4f}±{np.std(l_lr):.4f}, SVM={np.mean(l_svm):.4f} | "
            f"Leak-free LR={np.mean(c_lr):.4f}, SVM={np.mean(c_svm):.4f} | "
            f"Inflation LR={np.mean(l_lr)-np.mean(c_lr):+.4f}, SVM={np.mean(l_svm)-np.mean(c_svm):+.4f}"
        )


def audit_singh(xml_path: Path) -> None:
    print("\n" + "=" * 90)
    print("PART B — SINGH ET AL. (DEC 18, 2026, FRONT NEUROSCI, 10.3389/fnins.2026.1986467): NODDI AUDIT")
    print("=" * 90)
    root = ET.parse(xml_path).getroot()
    body_txt = clean_txt(root.find(".//body"))

    t1_rows = []
    for tw in root.findall(".//table-wrap"):
        if tw.attrib.get("id") == "tab1":
            for tr in tw.findall(".//tr"):
                t1_rows.append([clean_txt(c) for c in list(tr)])
    hdr = t1_rows[0]
    n_me = int(re.search(r"n\s*=\s*(\d+)", hdr[1]).group(1))
    n_lc = int(re.search(r"n\s*=\s*(\d+)", hdr[2]).group(1))
    n_hc = int(re.search(r"n\s*=\s*(\d+)", hdr[3]).group(1))
    age_row = [r for r in t1_rows if r and r[0].startswith("Age")][0]
    dur_row = [r for r in t1_rows if r and r[0].startswith("Duration")][0]
    age_me, age_lc, age_hc = parse_mean_sd(age_row[1]), parse_mean_sd(age_row[2]), parse_mean_sd(age_row[3])
    dur_me, dur_lc = parse_mean_sd(dur_row[1]), parse_mean_sd(dur_row[2])
    dur_miss_me, dur_miss_lc = int(dur_row[5]), int(dur_row[6])

    _, _, p_age_lc, d_age_lc = welch_from_summary(*age_lc, n_lc, *age_hc, n_hc)
    _, _, p_dur, d_dur = welch_from_summary(*dur_me, n_me - dur_miss_me, *dur_lc, n_lc - dur_miss_lc)
    n_bmi = len(re.findall(r"\bBMI\b|body mass", body_txt, re.I))
    n_mot = len(re.findall(r"head motion|framewise", body_txt, re.I))
    no_smooth = bool(re.search(r"No additional spatial smoothing", body_txt, re.I))
    print(f"  Cohort: ME/CFS={n_me}, LC={n_lc}, HC={n_hc} (N={n_me+n_lc+n_hc})")
    print(
        f"  LC vs HC Age gap: {age_lc[0]:.2f}±{age_lc[1]:.2f} vs {age_hc[0]:.2f}±{age_hc[1]:.2f} "
        f"(+{age_lc[0]-age_hc[0]:.2f} y, d={d_age_lc:+.3f}, Welch p={p_age_lc:.4f})"
    )
    print(
        f"  Duration ME vs LC: {dur_me[0]:.2f} vs {dur_lc[0]:.2f} y ({dur_me[0]/dur_lc[0]:.1f}x, "
        f"d={d_dur:+.3f}, Welch p={p_dur:.2e}; missing {dur_miss_me}/{n_me} ME, {dur_miss_lc}/{n_lc} LC)"
    )
    print(
        f"  XML checks: BMI mentions={n_bmi}, head-motion/FD mentions={n_mot}, "
        f"'No additional spatial smoothing' (FWHM=0) present={no_smooth}"
    )

    # Parse Tables 2, 3, 4 (all 11 reported clusters)
    clusters = []
    tab_meta = {"tab2": ("ME/CFS vs HC", n_me, n_hc), "tab3": ("LC vs HC", n_lc, n_hc), "tab4": ("ME/CFS vs LC", n_me, n_lc)}
    for tw in root.findall(".//table-wrap"):
        tid = tw.attrib.get("id")
        if tid not in tab_meta:
            continue
        contrast, n1, n2 = tab_meta[tid]
        cur_met = None
        for tr in tw.findall(".//tbody//tr"):
            cells = [clean_txt(c) for c in list(tr)]
            if cells[0] in ("FWF", "NDI", "ODI"):
                cur_met, off = cells[0], 1
            else:
                off = 0
            area = cells[off + 1]
            m1, s1 = parse_mean_sd(cells[off + 2])
            m2, s2 = parse_mean_sd(cells[off + 3])
            ci1_lo, ci1_hi = parse_ci(cells[off + 4])
            k_1mm = int(cells[off + 8])
            p_raw_s, p_adj_s = cells[off + 10], cells[off + 11]
            p_raw = 0.0005 if "<" in p_raw_s else float(p_raw_s)
            tcrit1 = float(stats.t.ppf(0.975, n1 - 1))
            c1_lo, c1_hi = m1 - tcrit1 * s1 / math.sqrt(n1), m1 + tcrit1 * s1 / math.sqrt(n1)
            clusters.append(
                {
                    "contrast": contrast,
                    "metric": cur_met,
                    "area": area,
                    "k_1mm": k_1mm,
                    "native_2mm": round(k_1mm / 8.0, 1),
                    "m1": m1,
                    "s1": s1,
                    "rep_ci1": f"[{ci1_lo:.2f},{ci1_hi:.2f}]",
                    "calc_ci1": f"[{c1_lo:.3f},{c1_hi:.3f}]",
                    "mean_on_bound": (m1 >= ci1_hi - 1e-9) or (m1 <= ci1_lo + 1e-9),
                    "p_fdr_str": p_raw_s,
                    "p_raw": p_raw,
                    "rep_adj": p_adj_s,
                }
            )
    cdf = pd.DataFrame(clusters)
    pv = cdf["p_raw"].to_numpy()
    cdf["BH_m11"] = np.round(bh_adjust(pv, 11), 4)
    cdf["BH_m18"] = np.round(bh_adjust(pv, 18), 4)
    cdf["BH_m25"] = np.round(bh_adjust(pv, 25), 4)
    cdf["BH_m36"] = np.round(bh_adjust(pv, 36), 4)
    cdf["BH_m70"] = np.round(bh_adjust(pv, 70), 4)
    cdf["BH_m100"] = np.round(bh_adjust(pv, 100), 4)
    cdf["Bonf_18"] = np.round(np.minimum(1.0, pv * 18), 4)

    print("\n  Pre-Filtered BH-FDR (m=11 cannot reject p<0.05 rows) vs Broader Family-Size Correction:")
    print(
        cdf[
            ["contrast", "metric", "area", "k_1mm", "native_2mm", "p_fdr_str", "rep_adj", "BH_m11", "BH_m18", "BH_m25", "BH_m70", "BH_m100", "Bonf_18"]
        ].to_string(index=False)
    )
    for col in ("BH_m11", "BH_m18", "BH_m25", "BH_m36", "BH_m70", "BH_m100", "Bonf_18"):
        n_all = int((cdf[col] < 0.05).sum())
        n_me_hc = int(((cdf["contrast"] == "ME/CFS vs HC") & (cdf[col] < 0.05)).sum())
        print(f"    {col:10s}: {n_all:2d}/11 survive (<0.05) | ME/CFS vs HC: {n_me_hc}/2 survive")

    bad_ci = cdf[cdf["mean_on_bound"]]
    print("\n  Impossible 95% CIs (published mean lies on/outside its own 95% CI bound):")
    print(bad_ci[["contrast", "metric", "area", "m1", "s1", "rep_ci1", "calc_ci1"]].to_string(index=False))

    # Fast deterministic winner's-curse check (n=19 vs 32, M=2,000 independent loci, p<0.001)
    rng = np.random.default_rng(20261220)
    n1_s, n2_s = 19, 32
    df_s = n1_s + n2_s - 2
    t_1s = float(stats.t.isf(0.001, df_s))
    print("\n  Winner's-Curse Simulation (n=19 vs 32, M=2,000 independent loci, voxel p<0.001):")
    for true_d in (0.0, 0.4, 0.6):
        peaks, supras = [], []
        for _ in range(250):
            x1 = rng.normal(true_d, 1.0, size=(n1_s, 2000))
            x2 = rng.normal(0.0, 1.0, size=(n2_s, 2000))
            sp = np.sqrt(((n1_s - 1) * x1.var(axis=0, ddof=1) + (n2_s - 1) * x2.var(axis=0, ddof=1)) / df_s)
            dv = (x1.mean(axis=0) - x2.mean(axis=0)) / sp
            tv = dv / math.sqrt(1.0 / n1_s + 1.0 / n2_s)
            peaks.append(float(np.max(dv)))
            hit = dv[tv > t_1s]
            if len(hit):
                supras.extend(hit.tolist())
        print(
            f"    true_d={true_d:.1f}: mean_selected_d={np.mean(supras):.2f} | "
            f"median_peak_d={np.median(peaks):.2f} | 95th_pct_peak_d={np.percentile(peaks, 95):.2f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live public audit of Huynh et al. (PMC13873781) & Singh et al. (2026) MRI papers."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_griffith_2026",
        help="Directory to cache downloaded public XML/DOCX files.",
    )
    parser.add_argument(
        "--n-rep",
        type=int,
        default=10,
        help="Monte Carlo replicates for Huynh 3-stage leakage simulation (default: 10, ~12s).",
    )
    args = parser.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    huynh_xml = fetch_cached(HUYNH_XML_URLS, cache / "PMC13873781.1.xml")
    huynh_docx = fetch_cached(HUYNH_DOCX_URL, cache / "Data_Sheet_1.docx")
    singh_xml = fetch_cached(SINGH_XML_URL, cache / "singh_2026_frontiers.xml")

    audit_huynh(huynh_xml, huynh_docx, args.n_rep)
    audit_singh(singh_xml)


if __name__ == "__main__":
    main()
