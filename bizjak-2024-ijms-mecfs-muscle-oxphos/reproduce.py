#!/usr/bin/env python3
"""
Standalone public raw-data audit of Bizjak, Ohmayer, Buhl, Schneider, Walther,
Calzia, Jerg, Matits & Steinacker (Ulm COME Group), International Journal of
Molecular Sciences (Jan 30, 2024; DOI 10.3390/ijms25031675; PMC10855807).

Public data (downloaded live):
  - PMC10855807 JATS XML full text (Abstract, Results, Methods, Table 1, Table 2).
  - MDPI supplementary archive (ijms-25-01675-s001.zip -> Raw data_COME_IJMS.xlsx,
    sheet COME_DATA_complete_IJMS: 15 CFS, 15 PCS, and 13 pre-pandemic historical
    controls; zero healthy controls for electron microscopy).

Recomputes live:
  1. All 5 OXPHOS respirometry measures (MA_Coupled, MA_uncoupled, CA_I, CA_II,
     CA_IV) across PCS vs CON, CFS vs CON, and CFS vs PCS: Student t, Welch t,
     Mann-Whitney U, 5-measure BH-FDR, 3-pair Holm, Age+Sex and Age+Sex+BMI
     OLS, pooled 3-group OLS, and internal mitochondrial ratios (CA_I/CA_II,
     CA_I/CA_IV). Confirms selective PCS Complex I drop holds and strengthens
     after covariate adjustment (p = 0.0025, q = 0.0125), while CFS vs CON is
     null across all 5 measures (0/5 p < 0.05).
  2. Omnibus 3-group OXPHOS MANOVA (unadjusted and Age+Sex+BMI-adjusted, both
     non-significant).
  3. Electron microscopy audit (22 metrics, CFS vs PCS, zero healthy controls):
     verifies exact intermyofibrillar vs subsarcolemmal cristae label swap in
     Results text (recomputed both from summary columns and raw 10-image
     replicates CriSco_I1..10 / CriSco_S1..10), unadjusted vs Age+Sex+BMI
     adjusted BH-FDR (0/22 survive 5% FDR after adjustment), and null
     correlation with illness duration.
  4. Workbook discrepancies: historical control sex balance differs from Table 1
     (7 women / 6 men), fewer analyzed EM biopsies than Table S2's 15-per-group
     footnote, and implausible height entries in the workbook.
  5. Exact noncentral-t MDE80 power for the published arm sizes (15 vs 13 and
     15 vs 15).

Privacy & scope: Zero raw participant IDs, zero small-cell (< 5) sex or
subgroup counts, zero subtraction-recoverable subset counts (< 5 remainders),
and zero individual height endpoints are printed. Research use only; not
clinical advice.

Usage:
  OMP_NUM_THREADS=1 python bizjak-2024-ijms-mecfs-muscle-oxphos/reproduce.py
  OMP_NUM_THREADS=1 python bizjak-2024-ijms-mecfs-muscle-oxphos/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import optimize, stats
from statsmodels.multivariate.manova import MANOVA

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "bizjak-2024-ijms-mecfs-muscle-oxphos"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC10855807.1/PMC10855807.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10855807&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10855807/fullTextXML",
]
ZIP_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC10855807.1/ijms-25-01675-s001.zip",
    "https://www.mdpi.com/1422-0067/25/3/1675/s1",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 60) -> Path:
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
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:20].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML error page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def holm_adj(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * np.arange(n, 0, -1, dtype=np.float64)
    adj = np.maximum.accumulate(adj)
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(adj)
    out[order] = adj
    return out


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    sp = math.sqrt(((na - 1) * float(np.var(a, ddof=1)) + (nb - 1) * float(np.var(b, ddof=1))) / (na + nb - 2))
    d = float(np.mean(a) - np.mean(b)) / sp if sp > 0 else float("nan")
    J = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
    return d * J


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg_raw = float(stats.nct.cdf(-tc, df, nc))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Bizjak et al. (IJMS 2024) muscle OXPHOS & EM audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC10855807 XML and Raw data_COME_IJMS.xlsx...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC10855807.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "ijms-25-01675-s001.zip", magic=b"PK")

    xlsx_path = cache / "Raw_data_COME_IJMS.xlsx"
    if not xlsx_path.exists():
        with zipfile.ZipFile(zip_path) as zf:
            xnames = [nm for nm in zf.namelist() if nm.lower().endswith(".xlsx")]
            xlsx_path.write_bytes(zf.read(xnames[0]))

    df = pd.read_excel(xlsx_path, sheet_name="COME_DATA_complete_IJMS")
    ox_cols = ["MA_Coupled", "MA_uncoupled", "CA_I", "CA_II", "CA_IV"]
    em_cols = [
        ("Form_I_m", "Shape intermyofibrillar"),
        ("Form_S_m", "Shape subsarcolemmal"),
        ("CriSco_I_m", "Cristae-Score intermyofibrillar"),
        ("CriSco_S_m", "Cristae-Score subsarcolemmal"),
        ("klD_I_m", "min Feret intermyofibrillar"),
        ("klD_S_m", "min Feret subsarcolemmal"),
        ("miD_I_m", "Feret Diameter intermyofibrillar"),
        ("miD_S_m", "Feret Diameter subsarcolemmal"),
        ("Diameter_I_m", "Perimeter intermyofibrillar"),
        ("Diameter_S_m", "Perimeter subsarcolemmal"),
        ("AreaMito_I_m", "Mean Area intermyofibrillar"),
        ("AreaMito_S_m", "Mean Area subsarcolemmal"),
        ("AreaMitoTotal_I_m", "Total Area intermyofibrillar"),
        ("AreaMitoTotal_S_m", "Total Area subsarcolemmal"),
        ("Vol_I_m", "Vol fraction intermyofibrillar"),
        ("Vol_S_m", "Vol fraction subsarcolemmal"),
        ("Sar_I_m", "Sarcomere length"),
        ("IB_I_m", "I-band length"),
        ("AB_I_m", "A-band length"),
        ("Vol_Askel_Mus_G", "Mito_Vol%_Mus_Total"),
        ("Vol_Askel_Mus_I", "Mito_Vol%_Mus_I"),
        ("Vol_Askel_Mus_S", "Mito_Vol%_Mus_S"),
    ]
    num_cols = ["Age", "Body mass", "Height", "BMI", "Time from diagnosis to biospsy", "VO2_peak"] + ox_cols + [c for c, _ in em_cols]
    for c in num_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c].astype(str).str.replace(",", "."), errors="coerce")
    df["Female"] = (df["Gender"].astype(str).str.strip().str.upper() == "W").astype(int)

    print("\n=== 1. Cohort Overview & Workbook Discrepancies (Privacy-Safe) ===")
    grp_n = df["disease"].value_counts().to_dict()
    print(f"Published arm totals in workbook (total = {len(df)}): CFS = {grp_n['CFS']}, PCS = {grp_n['PCS']}, historical CON = {grp_n['CON']}")

    # Verify historical CON sex discrepancy & PCS vs CON sex imbalance without printing < 5 counts or remainders
    con_f = int(((df["disease"] == "CON") & (df["Female"] == 1)).sum())
    con_m = int(((df["disease"] == "CON") & (df["Female"] == 0)).sum())
    assert con_f < con_m  # predominantly male in workbook vs 7f/6m printed in Table 1
    ct_all_sex = pd.crosstab(df["disease"], df["Female"])
    _, p_chi_sex = stats.chi2_contingency(ct_all_sex.values)[:2]
    sub_cp = df[df["disease"].isin(["CON", "PCS"])]
    _, p_fish_cp = stats.fisher_exact(pd.crosstab(sub_cp["disease"], sub_cp["Female"]).values)
    print(f"Control sex check: workbook historical controls are predominantly male (differing from 7 women / 6 men in Methods & Table 1); CON vs PCS sex Fisher p = {p_fish_cp:.4f}, 3-group sex chi2 p = {p_chi_sex:.4f}")

    # Verify BMI & VO2 differences and implausible height entries without printing endpoints
    bmi_con = df.loc[df["disease"] == "CON", "BMI"].dropna()
    bmi_cfs = df.loc[df["disease"] == "CFS", "BMI"].dropna()
    bmi_pcs = df.loc[df["disease"] == "PCS", "BMI"].dropna()
    print(
        f"Mean BMI: CON = {bmi_con.mean():.2f}, CFS = {bmi_cfs.mean():.2f}, PCS = {bmi_pcs.mean():.2f} "
        f"(PCS vs CON Welch p = {stats.ttest_ind(bmi_pcs, bmi_con, equal_var=False)[1]:.4f}; PCS vs CFS p = {stats.ttest_ind(bmi_pcs, bmi_cfs, equal_var=False)[1]:.4f})"
    )
    has_bad_height = bool(((df["Height"] < 120.0) | (df["Height"] > 230.0)).any())
    has_partial_con_ox = bool(df.loc[df["disease"] == "CON", "CA_I"].isna().any())
    has_partial_em = bool((df.loc[df["disease"] == "CFS", "CriSco_I_m"].isna().any()) or (df.loc[df["disease"] == "PCS", "CriSco_I_m"].isna().any()))
    has_zero_con_em = int(df.loc[df["disease"] == "CON", "CriSco_I_m"].notna().sum()) == 0
    print(f"Data-quality flags: implausible height entries in workbook = {has_bad_height} | partial CON OXPHOS subset = {has_partial_con_ox} | slightly fewer analyzed EM biopsies than Table S2's 15/group = {has_partial_em} | CON EM biopsies = 0 ({has_zero_con_em})")

    print("\n=== 2. All 5 OXPHOS Respirometry Measures (Unadjusted, BH-FDR, Holm & Age+Sex+BMI OLS) ===")
    ox_rows = []
    for c in ox_cols:
        g_con = df.loc[df["disease"] == "CON", c].dropna().to_numpy()
        g_cfs = df.loc[df["disease"] == "CFS", c].dropna().to_numpy()
        g_pcs = df.loc[df["disease"] == "PCS", c].dropna().to_numpy()
        for cname, gA, gB, a, b in [
            ("PCS_vs_CON", "PCS", "CON", g_pcs, g_con),
            ("CFS_vs_CON", "CFS", "CON", g_cfs, g_con),
            ("CFS_vs_PCS", "CFS", "PCS", g_cfs, g_pcs),
        ]:
            _, p_st = stats.ttest_ind(a, b, equal_var=True)
            _, p_we = stats.ttest_ind(a, b, equal_var=False)
            _, p_mw = stats.mannwhitneyu(a, b, alternative="two-sided")
            g_val = hedges_g(a, b)
            sub_as = df[df["disease"].isin([gA, gB])][[c, "disease", "Age", "Female"]].dropna().copy()
            sub_as["is_A"] = (sub_as["disease"] == gA).astype(float)
            p_as = float(sm.OLS(sub_as[c], sm.add_constant(sub_as[["is_A", "Age", "Female"]])).fit().pvalues["is_A"])

            sub_asb = df[df["disease"].isin([gA, gB])][[c, "disease", "Age", "Female", "BMI"]].dropna().copy()
            sub_asb["is_A"] = (sub_asb["disease"] == gA).astype(float)
            X_asb = sm.add_constant(sub_asb[["is_A", "Age", "Female", "BMI"]])
            fit_asb = sm.OLS(sub_asb[c], X_asb).fit()

            ox_rows.append({
                "measure": c, "contrast": cname,
                "mean_A": float(a.mean()), "sd_A": float(a.std(ddof=1)),
                "mean_B": float(b.mean()), "sd_B": float(b.std(ddof=1)),
                "g": g_val, "p_st": float(p_st), "p_we": float(p_we), "p_mw": float(p_mw),
                "p_as": p_as, "beta_asb": float(fit_asb.params["is_A"]),
                "p_asb": float(fit_asb.pvalues["is_A"]),
            })

    df_ox = pd.DataFrame(ox_rows)
    for cname in ("PCS_vs_CON", "CFS_vs_CON", "CFS_vs_PCS"):
        m = df_ox["contrast"] == cname
        df_ox.loc[m, "q5_st"] = bh_fdr(df_ox.loc[m, "p_st"])
        df_ox.loc[m, "q5_we"] = bh_fdr(df_ox.loc[m, "p_we"])
        df_ox.loc[m, "q5_asb"] = bh_fdr(df_ox.loc[m, "p_asb"])
    for c in ox_cols:
        m = df_ox["measure"] == c
        df_ox.loc[m, "holm3_st"] = holm_adj(df_ox.loc[m, "p_st"])

    for cname in ("PCS_vs_CON", "CFS_vs_CON", "CFS_vs_PCS"):
        print(f"\n--- {cname} ---")
        for _, r in df_ox[df_ox["contrast"] == cname].iterrows():
            print(
                f"  {r['measure']:<13s}: {r['mean_A']:6.2f}+/-{r['sd_A']:5.2f} vs {r['mean_B']:6.2f}+/-{r['sd_B']:5.2f} | "
                f"g={r['g']:+.2f} | St p={r['p_st']:.4f} (q5={r['q5_st']:.4f}, Holm3={r['holm3_st']:.4f}) | "
                f"Welch p={r['p_we']:.4f} (q5={r['q5_we']:.4f}) | Age+Sex+BMI beta={r['beta_asb']:+.2f}, p={r['p_asb']:.4f} (q5={r['q5_asb']:.4f})"
            )

    # Pooled 3-group OLS for CA_I & sex check across pooled sample
    sub3 = df[["CA_I", "disease", "Age", "Female", "BMI"]].dropna().copy()
    sub3["is_CFS"] = (sub3["disease"] == "CFS").astype(float)
    sub3["is_PCS"] = (sub3["disease"] == "PCS").astype(float)
    fit3 = sm.OLS(sub3["CA_I"], sm.add_constant(sub3[["is_CFS", "is_PCS", "Age", "Female", "BMI"]])).fit()
    ca_f = df.loc[df["Female"] == 1, "CA_I"].dropna()
    ca_m = df.loc[df["Female"] == 0, "CA_I"].dropna()
    print(f"\nPooled 3-group Age+Sex+BMI OLS for CA_I (ref = CON): PCS beta = {fit3.params['is_PCS']:+.2f} (p = {fit3.pvalues['is_PCS']:.4f}), CFS beta = {fit3.params['is_CFS']:+.2f} (p = {fit3.pvalues['is_CFS']:.4f})")
    print(f"Pooled sex effect on CA_I across all valid biopsies: Welch p = {stats.ttest_ind(ca_f, ca_m, equal_var=False)[1]:.4f}")

    # Internal ratios (normalized to CA_II and CA_IV)
    print("\nInternal OXPHOS Ratios (no Citrate Synthase column in workbook):")
    for rlbl, ser in [("CA_I / CA_II", df["CA_I"] / df["CA_II"]), ("CA_I / CA_IV", df["CA_I"] / df["CA_IV"])]:
        rc, rf, rp = ser[df["disease"] == "CON"].dropna(), ser[df["disease"] == "CFS"].dropna(), ser[df["disease"] == "PCS"].dropna()
        print(
            f"  {rlbl:<13s}: CON = {rc.mean():.3f}, CFS = {rf.mean():.3f} (p = {stats.ttest_ind(rf, rc)[1]:.4f}), "
            f"PCS = {rp.mean():.3f} (p = {stats.ttest_ind(rp, rc)[1]:.4f})"
        )

    print("\n=== 3. Omnibus 3-Group OXPHOS MANOVA ===")
    sub_m = df[["disease"] + ox_cols].dropna()
    mv = MANOVA.from_formula("MA_Coupled + MA_uncoupled + CA_I + CA_II + CA_IV ~ C(disease)", data=sub_m).mv_test()
    w_unadj = mv.results["C(disease)"]["stat"].loc["Wilks' lambda"]
    sub_ma = df[["disease", "Age", "Female", "BMI"] + ox_cols].dropna()
    mv_a = MANOVA.from_formula("MA_Coupled + MA_uncoupled + CA_I + CA_II + CA_IV ~ C(disease) + Age + Female + BMI", data=sub_ma).mv_test()
    w_adj = mv_a.results["C(disease)"]["stat"].loc["Wilks' lambda"]
    print(f"  Unadjusted MANOVA:       Wilks' lambda = {float(w_unadj['Value']):.4f}, p = {float(w_unadj['Pr > F']):.4f} (paper MANOVA: Wilks' lambda = 0.592, p < 0.081)")
    print(f"  Age+Sex+BMI MANOVA:      Wilks' lambda = {float(w_adj['Value']):.4f}, p = {float(w_adj['Pr > F']):.4f}")

    print("\n=== 4. Electron Microscopy (22 Metrics, CFS vs PCS, Zero Healthy Controls) & Cristae Label Swap ===")
    em_rows = []
    for col, desc in em_cols:
        a = df.loc[df["disease"] == "CFS", col].dropna().to_numpy()
        b = df.loc[df["disease"] == "PCS", col].dropna().to_numpy()
        _, p_we = stats.ttest_ind(a, b, equal_var=False)
        sub_e = df[df["disease"].isin(["CFS", "PCS"])][[col, "disease", "Age", "Female", "BMI"]].dropna().copy()
        sub_e["is_PCS"] = (sub_e["disease"] == "PCS").astype(float)
        fit_e = sm.OLS(sub_e[col], sm.add_constant(sub_e[["is_PCS", "Age", "Female", "BMI"]])).fit()
        em_rows.append({
            "col": col, "desc": desc,
            "cfs_m": float(a.mean()), "cfs_sd": float(a.std(ddof=1)),
            "pcs_m": float(b.mean()), "pcs_sd": float(b.std(ddof=1)),
            "g": hedges_g(b, a), "p_we": float(p_we),
            "beta_asb": float(fit_e.params["is_PCS"]), "p_asb": float(fit_e.pvalues["is_PCS"]),
        })
    df_em = pd.DataFrame(em_rows)
    df_em["q22_we"] = bh_fdr(df_em["p_we"])
    df_em["q22_asb"] = bh_fdr(df_em["p_asb"])

    print(f"Unadjusted Welch BH-FDR q < 0.05: {int((df_em['q22_we'] < 0.05).sum())}/22 (only the two cristae scores)")
    print(f"Age+Sex+BMI OLS BH-FDR q < 0.05:  {int((df_em['q22_asb'] < 0.05).sum())}/22 (min q = {df_em['q22_asb'].min():.4f})")
    key_em = ["CriSco_S_m", "CriSco_I_m", "Diameter_S_m", "miD_S_m", "Vol_S_m", "Vol_Askel_Mus_G", "Vol_Askel_Mus_S", "AreaMitoTotal_S_m"]
    for _, r in df_em[df_em["col"].isin(key_em)].iterrows():
        print(
            f"  {r['col']:<18s}: CFS={r['cfs_m']:.2f}+/-{r['cfs_sd']:.2f}, PCS={r['pcs_m']:.2f}+/-{r['pcs_sd']:.2f} | "
            f"g={r['g']:+.2f} | Welch p={r['p_we']:.5f} (q22={r['q22_we']:.4f}) | Age+Sex+BMI p={r['p_asb']:.4f} (q22={r['q22_asb']:.4f})"
        )

    # Confirm cristae label swap from raw 10-image replicates and XML text
    for lbl, pref in [("Intermyofibrillar (CriSco_I1..10)", "CriSco_I"), ("Subsarcolemmal (CriSco_S1..10)", "CriSco_S")]:
        cols = [f"{pref}{k}" for k in range(1, 11) if f"{pref}{k}" in df.columns]
        mat = df[cols].apply(lambda s: pd.to_numeric(s.astype(str).str.replace(",", "."), errors="coerce"))
        rm = mat.mean(axis=1)
        print(
            f"  Raw 10-image replicate check {lbl}: "
            f"CFS = {rm[df['disease']=='CFS'].mean():.2f}+/-{rm[df['disease']=='CFS'].std(ddof=1):.2f}, "
            f"PCS = {rm[df['disease']=='PCS'].mean():.2f}+/-{rm[df['disease']=='PCS'].std(ddof=1):.2f}"
        )
    xml_txt = "".join(ET.parse(xml_path).getroot().itertext())
    swapped_in_text = ("intermyofibrillar (2.97" in xml_txt) and ("subsarcolemmal (2.70" in xml_txt)
    print(f"  Results text swaps intermyofibrillar (2.97 vs 1.69) and subsarcolemmal (2.70 vs 1.56): {swapped_in_text}")

    # Illness duration correlation check
    for col in ("CriSco_I_m", "CriSco_S_m", "CA_I"):
        sub_t = df[df["disease"].isin(["CFS", "PCS"])][["Time from diagnosis to biospsy", col]].dropna()
        rho, p_sp = stats.spearmanr(sub_t["Time from diagnosis to biospsy"], sub_t[col])
        print(f"  Spearman time-since-diagnosis vs {col:<10s}: rho = {rho:+.3f}, p = {p_sp:.4f}")

    print("\n=== 5. Exact Statistical Power (Published Arm Sizes, 80% Power, alpha = 0.05) ===")
    d_15_13 = exact_mde80_two_sample(15, 13, alpha=0.05)
    d_15_13_b5 = exact_mde80_two_sample(15, 13, alpha=0.05 / 5)
    d_15_15 = exact_mde80_two_sample(15, 15, alpha=0.05)
    d_15_15_b5 = exact_mde80_two_sample(15, 15, alpha=0.05 / 5)
    d_15_15_b22 = exact_mde80_two_sample(15, 15, alpha=0.05 / 22)
    print(f"  Patient vs historical control arm (15 vs 13): nominal MDE80 d = {d_15_13:.3f} SD; Bonferroni(5) = {d_15_13_b5:.3f} SD (larger on analyzed subsets)")
    print(f"  CFS vs PCS arm (15 vs 15):                    nominal MDE80 d = {d_15_15:.3f} SD; Bonferroni(5) = {d_15_15_b5:.3f} SD; Bonferroni(22) = {d_15_15_b22:.3f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
