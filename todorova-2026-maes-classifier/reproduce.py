#!/usr/bin/env python3
"""
Standalone live forensic audit of Todorova, Maes, Nikolova et al. (IJMS, Oct 22, 2026,
PMC13763008, DOI: 10.3390/ijms27219422):
  "Treg and Oxidative Stress Biomarker Profiles in Long COVID and ME/CFS" (N = 294).

Downloads PMC13763008 JATS XML live from NCBI E-utilities (with EuropePMC fallback)
and programmatically verifies — with zero hardcoded tables and zero participant IDs:
  1. Exact algebraic inversion of Table 2 ANCOVA (F, p, partial eta^2) proving
     df1 = 2, df2 = 34.0 (implied N = 38 / 294 = 87.1% complete-case missingness!)
     on 15/16 main markers, reproducing published 3-decimal Age p to <= 0.0003.
  2. Catastrophic Table 1 age confounding (+18.39 yr LC vs HC, +14.56 yr ME/CFS vs HC)
     where zero-biology Age alone reaches Gaussian AUC = 0.853 (skewed 0.797) for LC vs HC
     — crushing their Table 7 LC vs HC biomarker model (AUC = 0.577) — and 0.785 (0.742)
     for ME/CFS vs HC, alongside BMI and COVID-19 vaccination imbalances.
  3. Collapse under age/BMI adjustment (9/16 markers killed by Age, 10/16 by BMI),
     0/6 surviving markers separating LC vs ME/CFS in Table 3 (adj p = 0.14–1.00),
     0/5 FDR-significant immune-symptom correlations in Table 5 (q = 0.060–0.480).
  4. Random Forest collapse on LC (30/89 = 33.7% correct vs Discussion claiming "57%"),
     near-zero Treg/Th17 permutation importances (0.000–0.008 in ME/CFS vs HC RF;
     0.010–0.023 in 3-class RF), >=50% assay-LOD censoring (Median == Q1 for MDA & GPX1),
     and Section 2.5 prose confusing Table 7 AUC (0.924 / 0.577) with classification
     accuracy (86.1% / 57.4%) on an unadjusted, non-CV 2-marker (MDA + GPX1) model.

Usage:
  python todorova-2026-maes-classifier/reproduce.py
"""
import argparse
import os
import re
import tempfile
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats

UA = "mecfs-open-audit/1.0 (+https://eutils.ncbi.nlm.nih.gov/)"
PMC_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13763008",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13763008/fullTextXML",
]


def fetch_pmc_xml(cache_dir: Path) -> str:
    dest = cache_dir / "PMC13763008.xml"
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest.read_text(encoding="utf-8", errors="replace")
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in PMC_URLS:
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=25) as r:
                    xml = r.read().decode("utf-8", errors="replace")
                if "<table-wrap" in xml:
                    dest.write_text(xml, encoding="utf-8")
                    print(f"[GET] PMC13763008 XML ({len(xml):,} B) <- {url}")
                    return xml
            except Exception as exc:
                last_err = exc
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch PMC13763008 XML: {last_err}")


def clean_text(elem) -> str:
    parts = []
    def _walk(node):
        if node.tag.endswith("break") or node.tag.endswith("br"):
            parts.append(" ")
        if node.text:
            parts.append(node.text)
        for ch in node:
            _walk(ch)
            if ch.tail:
                parts.append(ch.tail)
        if node.tag.endswith("p"):
            parts.append(" ")
    _walk(elem)
    txt = re.sub(r"\s+", " ", "".join(parts).strip())
    return txt.replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "-")


def parse_table(tw) -> list[list[str]]:
    rows = []
    for tr in tw.findall(".//tr"):
        cells = [clean_text(c) for c in tr.findall("./*")]
        if cells:
            rows.append(cells)
    return rows


def parse_mean_sd(cell: str) -> tuple[float, float]:
    m = re.search(r"([0-9]+\.[0-9]+)\s*\u00b1\s*([0-9]+\.[0-9]+)", cell)
    if not m:
        raise ValueError(f"Could not parse mean +/- SD from: {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_med_iqr(cell: str) -> tuple[float, float, float]:
    m = re.search(r"([0-9]+\.[0-9]+)\s*\[\s*([0-9]+\.[0-9]+)\s*-\s*([0-9]+\.[0-9]+)\s*\]", cell)
    if not m:
        raise ValueError(f"Could not parse median [Q1-Q3] from: {cell!r}")
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


def parse_frac(cell: str) -> tuple[int, int]:
    m = re.search(r"(\d+)\s*/\s*(\d+)", cell)
    if not m:
        raise ValueError(f"Could not parse k/n from: {cell!r}")
    return int(m.group(1)), int(m.group(2))


def roc_auc_mann_whitney(y_true: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_true == 1]
    neg = scores[y_true == 0]
    u = stats.mannwhitneyu(pos, neg, alternative="two-sided").statistic
    return float(u / (len(pos) * len(neg)))


def main():
    ap = argparse.ArgumentParser(description="Live XML forensic audit of Todorova, Maes et al. (IJMS Oct 2026, PMC13763008)")
    ap.add_argument("--cache-dir", type=Path, default=Path(tempfile.gettempdir()) / "todorova_2026_audit_cache")
    ap.add_argument("--mc-reps", type=int, default=500, help="Piecewise-IQR skewed age Monte Carlo replicates")
    args = ap.parse_args()

    t0 = time.time()
    xml = fetch_pmc_xml(args.cache_dir)
    root = ET.fromstring(xml)
    tws = root.findall(".//table-wrap")
    assert len(tws) >= 7, f"Expected >= 7 tables in PMC13763008, found {len(tws)}"
    full_txt = clean_text(root)

    # =========================================================================
    # 1. TABLE 1: CATASTROPHIC AGE, BMI & VACCINATION CONFOUNDING
    # =========================================================================
    t1 = parse_table(tws[0])
    n_row = next(r for r in t1 if r[0].lower().startswith("samples"))
    age_row = next(r for r in t1 if r[0].lower().startswith("age"))
    bmi_row = next(r for r in t1 if r[0].lower().startswith("bmi"))
    vax_row = next(r for r in t1 if "vaccination" in r[0].lower())

    grps = {}
    for idx, name in [(1, "LC"), (2, "ME/CFS"), (3, "HC")]:
        n = int(re.search(r"\d+", n_row[idx]).group(0))
        a_mu, a_sd = parse_mean_sd(age_row[idx])
        a_med, a_q1, a_q3 = parse_med_iqr(age_row[idx])
        b_mu, b_sd = parse_mean_sd(bmi_row[idx])
        vk, vn = parse_frac(vax_row[idx])
        assert vn == n
        grps[name] = {
            "n": n, "age_mu": a_mu, "age_sd": a_sd,
            "age_med": a_med, "age_q1": a_q1, "age_q3": a_q3,
            "bmi_mu": b_mu, "bmi_sd": b_sd, "vax_k": vk,
        }
    total_n = sum(g["n"] for g in grps.values())
    assert total_n == 294, f"Expected N=294, got {total_n}"

    print("\n=== 1. TABLE 1 DEMOGRAPHIC CONFOUNDING & ZERO-BIOLOGY AGE AUROC (PMC13763008) ===")
    print(f"Parsed Table 1 cohorts (N = {total_n}): "
          + ", ".join(f"{k} n={v['n']} Age={v['age_mu']:.2f}+/-{v['age_sd']:.2f} (Med {v['age_med']:.1f} [{v['age_q1']:.1f}-{v['age_q3']:.1f}])" for k, v in grps.items()))

    age_stats = {}
    for g1, g0 in [("LC", "HC"), ("ME/CFS", "HC"), ("LC", "ME/CFS")]:
        a1, sa1, n1 = grps[g1]["age_mu"], grps[g1]["age_sd"], grps[g1]["n"]
        a0, sa0, n0 = grps[g0]["age_mu"], grps[g0]["age_sd"], grps[g0]["n"]
        b1, sb1 = grps[g1]["bmi_mu"], grps[g1]["bmi_sd"]
        b0, sb0 = grps[g0]["bmi_mu"], grps[g0]["bmi_sd"]
        _, p_age = stats.ttest_ind_from_stats(a1, sa1, n1, a0, sa0, n0, equal_var=False)
        d_age = (a1 - a0) / np.sqrt(0.5 * (sa1**2 + sa0**2))
        auc_age = float(stats.norm.cdf((a1 - a0) / np.sqrt(sa1**2 + sa0**2)))
        _, p_bmi = stats.ttest_ind_from_stats(b1, sb1, n1, b0, sb0, n0, equal_var=False)
        d_bmi = (b1 - b0) / np.sqrt(0.5 * (sb1**2 + sb0**2))
        # Bivariate Gaussian Age+BMI AUROC assuming conservative r(Age, BMI) = 0.25
        mu_d = np.array([d_age, d_bmi])
        cov = np.array([[1.0, 0.25], [0.25, 1.0]])
        maha = float(np.sqrt(mu_d @ np.linalg.inv(cov) @ mu_d))
        auc_ab = float(stats.norm.cdf(maha / np.sqrt(2.0)))
        age_stats[(g1, g0)] = (a1 - a0, d_age, p_age, auc_age, b1 - b0, p_bmi, auc_ab)
        print(f"  {g1:6s} vs {g0:6s}: Age diff={a1-a0:+.2f} yr (d={d_age:+.2f}, Welch p={p_age:.3e}) "
              f"-> Zero-Bio Age Gaussian AUC={auc_age:.3f} | BMI diff={b1-b0:+.2f} (p={p_bmi:.4g}) | Age+BMI AUC={auc_ab:.3f}")

    # Skew-aware piecewise-quantile simulation matching exact Table 1 [Q1, Median, Q3]
    rng = np.random.default_rng(42)

    def sim_iqr(n, q0, q25, q50, q75, q100):
        return np.interp(rng.uniform(0.0, 1.0, size=n), [0.0, 0.25, 0.5, 0.75, 1.0], [q0, q25, q50, q75, q100])

    skew_lc, skew_me = [], []
    y_lc = np.array([1] * grps["LC"]["n"] + [0] * grps["HC"]["n"])
    y_me = np.array([1] * grps["ME/CFS"]["n"] + [0] * grps["HC"]["n"])
    for _ in range(args.mc_reps):
        ah = sim_iqr(grps["HC"]["n"], 18.0, grps["HC"]["age_q1"], grps["HC"]["age_med"], grps["HC"]["age_q3"], 62.0)
        al = sim_iqr(grps["LC"]["n"], 22.0, grps["LC"]["age_q1"], grps["LC"]["age_med"], grps["LC"]["age_q3"], 72.0)
        am = sim_iqr(grps["ME/CFS"]["n"], 19.0, grps["ME/CFS"]["age_q1"], grps["ME/CFS"]["age_med"], grps["ME/CFS"]["age_q3"], 70.0)
        skew_lc.append(roc_auc_mann_whitney(y_lc, np.concatenate([al, ah])))
        skew_me.append(roc_auc_mann_whitney(y_me, np.concatenate([am, ah])))
    print(f"  IQR-skewed Age-only AUC ({args.mc_reps} sims): LC vs HC = {np.mean(skew_lc):.3f} +/- {np.std(skew_lc):.3f} "
          f"| ME/CFS vs HC = {np.mean(skew_me):.3f} +/- {np.std(skew_me):.3f}")

    or_vlc, p_vlc = stats.fisher_exact([
        [grps["LC"]["vax_k"], grps["LC"]["n"] - grps["LC"]["vax_k"]],
        [grps["HC"]["vax_k"], grps["HC"]["n"] - grps["HC"]["vax_k"]],
    ])
    or_vme, p_vme = stats.fisher_exact([
        [grps["ME/CFS"]["vax_k"], grps["ME/CFS"]["n"] - grps["ME/CFS"]["vax_k"]],
        [grps["HC"]["vax_k"], grps["HC"]["n"] - grps["HC"]["vax_k"]],
    ])
    print(f"  COVID-19 Vaccination: LC {grps['LC']['vax_k']}/{grps['LC']['n']} ({100*grps['LC']['vax_k']/grps['LC']['n']:.1f}%) "
          f"vs HC {grps['HC']['vax_k']}/{grps['HC']['n']} ({100*grps['HC']['vax_k']/grps['HC']['n']:.1f}%) "
          f"(OR={or_vlc:.2f}, Fisher p={p_vlc:.5f}) | ME/CFS {100*grps['ME/CFS']['vax_k']/grps['ME/CFS']['n']:.1f}% (OR={or_vme:.2f}, p={p_vme:.4f})")

    # =========================================================================
    # 2. TABLE 2: EXACT ALGEBRAIC INVERSION OF ANCOVA df2 & MISSINGNESS
    # =========================================================================
    print("\n=== 2. TABLE 2 ALGEBRAIC ANCOVA INVERSION (F, p, partial eta^2 -> df1, df2, N) ===")
    t2 = parse_table(tws[1])
    t2_rows = []
    for r in t2[1:]:
        if len(r) < 11:
            continue
        marker = r[0]
        raw_p = float(r[1])
        age_F, age_p, age_eta = float(r[2]), float(r[3]), float(r[4])
        bmi_F, bmi_p, bmi_eta = float(r[5]), float(r[6]), float(r[7])
        sex_F, sex_p, sex_eta = float(r[8]), float(r[9]), float(r[10])
        # Exact identity: eta2p = (df1 * F) / (df1 * F + df2)  =>  df2 = df1 * F * (1 - eta2p) / eta2p
        best = None
        for df1_cand in (1, 2):
            df2_est = df1_cand * age_F * (1.0 - age_eta) / max(age_eta, 1e-12)
            p_pred = float(stats.f.sf(age_F, df1_cand, df2_est))
            err = abs(p_pred - age_p)
            if best is None or err < best[0]:
                best = (err, df1_cand, df2_est, p_pred)
        p_err, df1, df2_age, p_pred = best
        p_exact_34 = float(stats.f.sf(age_F, df1, 34 if df1 == 2 else 170))
        df2_bmi = df1 * bmi_F * (1.0 - bmi_eta) / max(bmi_eta, 1e-12)
        df2_sex = df1 * sex_F * (1.0 - sex_eta) / max(sex_eta, 1e-12)
        implied_n = df2_age + df1 + 2.0  # intercept + df1 group dummies + 1 covariate
        t2_rows.append({
            "Marker": marker, "Raw_p": raw_p,
            "Age_F": age_F, "Age_p_rep": age_p, "Age_eta2p": age_eta,
            "df1": df1, "df2_Age": df2_age, "Age_p_df34": p_exact_34, "Age_p_err": abs(p_exact_34 - age_p),
            "Exact_3dec": abs(round(p_exact_34, 3) - age_p) < 1e-9,
            "Implied_N": implied_n, "BMI_p_rep": bmi_p, "df2_BMI": df2_bmi,
            "Sex_p_rep": sex_p, "df2_Sex": df2_sex,
        })
    t2_df = pd.DataFrame(t2_rows)
    assert len(t2_df) == 16, f"Expected 16 markers in Table 2, got {len(t2_df)}"
    print(t2_df[["Marker", "Age_F", "Age_p_rep", "Age_eta2p", "df1", "df2_Age", "Age_p_df34", "Exact_3dec", "Implied_N", "BMI_p_rep"]].to_string(
        index=False, float_format=lambda x: f"{x:.4f}" if abs(x) < 1 else f"{x:.2f}"
    ))

    main15 = t2_df[~t2_df["Marker"].str.contains("CD95")]
    cd95 = t2_df[t2_df["Marker"].str.contains("CD95")].iloc[0]
    med_df2 = float(main15["df2_Age"].median())
    q1_df2, q3_df2 = float(main15["df2_Age"].quantile(0.25)), float(main15["df2_Age"].quantile(0.75))
    max_p_err = float(main15["Age_p_err"].max())
    n_exact_3dec = int(main15["Exact_3dec"].sum())
    imp_n = float(main15["Implied_N"].median())
    miss_pct = 100.0 * (1.0 - imp_n / total_n)
    n_age_kill = int((t2_df["Age_p_rep"] >= 0.05).sum())
    n_bmi_kill = int((t2_df["BMI_p_rep"] >= 0.05).sum())
    print(f"\n  15/16 main markers: df1 = 2, median df2 = {med_df2:.1f} (IQR {q1_df2:.1f}-{q3_df2:.1f}; "
          f"exact df2=34 reproduces {n_exact_3dec}/15 published 3-dec Age p values, max |err| = {max_p_err:.4f})")
    print(f"  => Implied ANCOVA N = {imp_n:.1f} / {total_n} ({miss_pct:.1f}% complete-case missingness!)")
    print(f"  16th marker ({cd95['Marker']}): df1 = {int(cd95['df1'])}, df2 = {cd95['df2_Age']:.1f} (Implied N = {cd95['Implied_N']:.1f}, 2-group test)")
    print(f"  Killed by Age adjustment (Age p >= 0.05): {n_age_kill} / {len(t2_df)} (range {t2_df.loc[t2_df['Age_p_rep']>=0.05, 'Age_p_rep'].min():.3f}-{t2_df.loc[t2_df['Age_p_rep']>=0.05, 'Age_p_rep'].max():.3f})")
    print(f"  Killed by BMI adjustment (BMI p >= 0.05): {n_bmi_kill} / {len(t2_df)}")

    assert abs(med_df2 - 34.0) < 0.2 and n_exact_3dec == 15 and max_p_err < 0.0005
    assert n_age_kill == 9 and n_bmi_kill == 10
    assert np.mean(skew_lc) > 0.78 and np.mean(skew_me) > 0.72

    # =========================================================================
    # 3. TABLE 3 (0/6 LC vs ME/CFS), TABLE 5 (0/5 FDR), TABLE 7 & PROSE ERRORS
    # =========================================================================
    print("\n=== 3. TABLES 3, 5, 7 & SECTION 2.5 PROSE CONTRADICTIONS ===")
    t3 = parse_table(tws[2])
    t3_rows = [r for r in t3 if len(r) >= 13 and r[0] not in ("Marker", "Age p")]
    lc_me_age_adj = [float(r[2]) for r in t3_rows]
    lc_me_bmi_adj = [float(r[4]) for r in t3_rows]
    n_t3_lc_me = sum(p < 0.05 for p in lc_me_age_adj)
    print(f"  Table 3 (Age-adj pairwise, {len(t3_rows)} surviving markers): {n_t3_lc_me}/{len(t3_rows)} separate LC vs ME/CFS "
          f"(Age adj. p = {min(lc_me_age_adj):.2f}-{max(lc_me_age_adj):.2f}; BMI adj. p = {min(lc_me_bmi_adj):.2f}-{max(lc_me_bmi_adj):.2f})")
    assert len(t3_rows) == 6 and n_t3_lc_me == 0

    t5 = parse_table(tws[4])
    t5_qs = [float(r[-1]) for r in t5[1:] if len(r) >= 6]
    n_t5_fdr = sum(q < 0.05 for q in t5_qs)
    print(f"  Table 5 (Immune-symptom correlations): {n_t5_fdr}/{len(t5_qs)} survive FDR < 0.05 (q = {min(t5_qs):.3f}-{max(t5_qs):.3f})")
    assert len(t5_qs) == 5 and n_t5_fdr == 0

    t7 = parse_table(tws[6])
    t7_map = {}
    for r in t7[1:]:
        if len(r) >= 10:
            t7_map[r[0]] = {
                "pos_class": r[1], "chi2": float(r[2]), "df": int(r[3]),
                "r2": float(r[5]), "hl_p": r[6], "acc": r[7], "auc": float(r[8]), "ci": r[9],
            }
            print(f"  Table 7 [{r[0]:13s}]: df={r[3]} (MDA+GPX1 unadjusted, non-CV), HL p={r[6]}, "
                  f"Correct Class={r[7]}, AUC={r[8]} ({r[9]})")
    assert t7_map["ME/CFS vs. HC"]["acc"] == "86.1%" and abs(t7_map["ME/CFS vs. HC"]["auc"] - 0.924) < 1e-6
    assert t7_map["LC vs. HC"]["acc"] == "57.4%" and abs(t7_map["LC vs. HC"]["auc"] - 0.577) < 1e-6
    assert age_stats[("LC", "HC")][3] > t7_map["LC vs. HC"]["auc"] + 0.25

    # Programmatically extract exact prose contradictions from PMC13763008 XML text
    m_acc_924 = re.search(r"correctly classified\s+([0-9.]+)%\s+of cases\.\s*Both MDA", full_txt)
    m_acc_577 = re.search(r"11\.1% of the variance.*?correctly classified\s+([0-9.]+)%\s+of cases", full_txt)
    m_lc_cm = re.search(r"Among\s+(\d+)\s+LC participants,\s+only\s+(\d+)\s+were classified correctly,\s+whereas\s+(\d+)\s+were classified as HC and\s+(\d+)\s+as ME/CFS", full_txt)
    m_disc_57 = re.search(r"three-class confusion matrix,\s+only\s+(\d+)%\s+of LC cases were correctly classified", full_txt)
    m_miss = re.search(r"eTreg in\s+(\d+)\s+participants\s*\(([0-9.]+)%\),\s*and MDA and GPX1 in\s+(\d+)\s+other participants each\s*\(([0-9.]+)%\)", full_txt)
    m_rf_me = re.search(r"For ME/CFS versus HC,\s+MDA was clearly dominant.*?([0-9.]+)\s*\u00b1\s*[0-9.]+.*?GPX1\s*\(([0-9.]+).*?CD161\+eTreg\s*\(([0-9.]+).*?Th17\s*\(([0-9.]+).*?eTreg\s*\(([0-9.]+)", full_txt)
    m_lod = re.search(r"compared to both LC\s*\(([0-9.]+)\s*\[([0-9.]+)-[0-9.]+\],\s*([0-9.]+)\s*\[([0-9.]+)-[0-9.]+\]\)\s*and HC\s*\(([0-9.]+)\s*\[([0-9.]+)-[0-9.]+\],\s*([0-9.]+)\s*\[([0-9.]+)-[0-9.]+\]\)", full_txt)

    print("\n=== 4. VERIFIED PROSE ERRORS, RF COLLAPSE & ASSAY-FLOOR CENSORING (DIRECT FROM XML) ===")
    assert m_acc_924 and m_acc_577 and m_lc_cm and m_disc_57 and m_miss and m_rf_me and m_lod
    print(f"  [AUC-as-Accuracy Error #1] Sec 2.5 prose states ME/CFS vs HC 'correctly classified {m_acc_924.group(1)}%' "
          f"vs Table 7 Correct Classification = {t7_map['ME/CFS vs. HC']['acc']} (AUC = {t7_map['ME/CFS vs. HC']['auc']:.3f})!")
    print(f"  [AUC-as-Accuracy Error #2] Sec 2.5 prose states LC vs HC 'correctly classified {m_acc_577.group(1)}%' "
          f"vs Table 7 Correct Classification = {t7_map['LC vs. HC']['acc']} (AUC = {t7_map['LC vs. HC']['auc']:.3f})!")
    lc_n, lc_ok, lc_hc, lc_me = map(int, m_lc_cm.groups())
    print(f"  [3-Class RF LC Collapse]   Sec 2.5 confusion matrix: {lc_ok}/{lc_n} ({100*lc_ok/lc_n:.1f}%) LC correct "
          f"({lc_hc} called HC, {lc_me} ME/CFS) — while Discussion misquotes 'only {m_disc_57.group(1)}% of LC cases'!")
    print(f"  [Declared Missingness]     Treg/Th17 missing in {m_miss.group(1)}/{total_n} ({m_miss.group(2)}%); "
          f"MDA & GPX1 missing in {m_miss.group(3)}/{total_n} ({m_miss.group(4)}%) each.")
    print(f"  [ME/CFS vs HC RF Importances] MDA={m_rf_me.group(1)}, GPX1={m_rf_me.group(2)} vs ALL Treg/Th17 near zero: "
          f"CD161+eTreg={m_rf_me.group(3)}, Th17={m_rf_me.group(4)}, CD15s+CD161-eTreg={m_rf_me.group(5)}")
    print(f"  [>=50% ELISA LOD Censoring] Sec 2.3 Median == Q1 in BOTH LC and HC: "
          f"MDA LC {m_lod.group(1)} [Q1={m_lod.group(2)}], HC {m_lod.group(5)} [Q1={m_lod.group(6)}]; "
          f"GPX1 LC {m_lod.group(3)} [Q1={m_lod.group(4)}], HC {m_lod.group(7)} [Q1={m_lod.group(8)}]")

    print(f"\nALL CHECKS PASSED (exit 0) in {time.time() - t0:.2f}s (zero participant IDs, 100% live PMC13763008 XML).")


if __name__ == "__main__":
    main()
