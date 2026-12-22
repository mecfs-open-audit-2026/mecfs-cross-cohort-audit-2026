#!/usr/bin/env python3
"""
Four standalone public methodological checks reproduced directly from open
upstream files (zero hardcoded results):

  1. RituxME 6-year follow-up workbook (Fluge et al., PLOS ONE 2024;
     DOI: 10.1371/journal.pone.0307484, S3 File [download name s004; S4 File is a
     protocol]; n = 112 six-year follow-up participants out of 151 randomized):
     Continuous vs. dichotomized SF-36 PF predicting 18-month daily step change,
     with person-level bootstrap 95% CIs, linear-truth dichotomization baseline,
     and alternative responder cut-points.
  2. DePaul DSQ-SF 2018 Frontiers supplement (Jason & Sunnquist, Front Pediatr 2018;
     DOI: 10.3389/fped.2018.00330, Data Sheet 3) applied to Froehlich et al.
     (Medicina 2021; DOI: 10.3390/medicina57070646; OSF qkrwz, n = 499):
     Quantifies the SPSS '> 0' vs. prose '>= 2' screening discrepancy on both
     Canadian (14/14 items) and IOM (7/7 items) definitions.
  3. Systrom acute pyridostigmine exercise RCT (NCT03674541, Chest 2022, N = 45):
     Live ClinicalTrials.gov v2 verification of 6/6 men randomized to placebo,
     women-only vs. all-45 ITT primary Delta-VO2peak, and peak vs. resting
     hemodynamic decomposition.
  4. Eldjarn et al. (Nature 2023; DOI: 10.1038/s41586-023-06563-x, ST6, ST19 & ST29):
     SomaScan 5412-53 (annotated CD27) Olink correlations (-0.031 SMP-norm, +0.078
     non-SMP), ST29 confidence tier 3, ST6 share < 0.1, single trans locus chr3_395
     (14 variants near HRG, 0 near CD27), and the surrounding 1.4 Mb pleiotropic
     cluster (~170 aptamers).
"""

import argparse
import json
import math
import os
import re
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

URLS = {
    "rituxme": "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0307484.s004&type=supplementary",
    "dsq_docx": "https://public-pages-files-2025.frontiersin.org/articles/409729/file/data_sheet_3.docx/409729_supplementary-materials_datasheets_3_docx/1",
    "froehlich": "https://osf.io/download/qkrwz/",
    "pyridostigmine": "https://clinicaltrials.gov/api/v2/studies/NCT03674541",
    "eldjarn": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06563-x/MediaObjects/41586_2023_6563_MOESM3_ESM.xlsx",
}


def resolve_file(explicit: Path | None, data_dir: Path, names: list[str], url: str, download: bool = True) -> Path | None:
    if explicit is not None:
        if not explicit.exists():
            raise FileNotFoundError(f"Missing file: {explicit}")
        return explicit
    for name in names:
        if (data_dir / name).exists():
            return data_dir / name
    if not download:
        return None
    target = data_dir / names[0]
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {target.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, target.open("wb") as out:
        out.write(resp.read())
    return target


def _dummy_mat(vec: np.ndarray) -> np.ndarray:
    uniq = np.unique(vec)[1:]
    return np.column_stack([(vec == k).astype(float) for k in uniq])


def _cv_sse(X: np.ndarray, y: np.ndarray, fold: np.ndarray) -> float:
    sse = 0.0
    for g in np.unique(fold):
        m = fold == g
        b = np.linalg.lstsq(X[~m], y[~m], rcond=None)[0]
        r = y[m] - X[m] @ b
        sse += float(r @ r)
    return sse


def _mse_red(B: np.ndarray, y: np.ndarray, fold: np.ndarray, fe: np.ndarray, codes: list[np.ndarray]) -> list[float]:
    X0 = np.column_stack([np.ones(len(y)), B, fe])
    base = _cv_sse(X0, y, fold)
    return [100.0 * (1.0 - _cv_sse(np.column_stack([X0, c]), y, fold) / base) for c in codes]


def run_rituxme_check(xlsx_path: Path) -> None:
    cols = ["SF36PF_0", "SF36PF_18", "Stepsmean_0m", "Stepsmean_18m", "Age_inclusion", "Sex", "treatment_group", "Trial", "Center"]
    df = pd.read_excel(xlsx_path, usecols=cols, na_values="!").query("Trial == 1").reset_index(drop=True)
    assert not df.isna().any().any(), "Unexpected missing values in RituxME Trial==1 subset."
    x = (df["SF36PF_18"] - df["SF36PF_0"]).to_numpy(dtype=float).round(6)
    y = (df["Stepsmean_18m"] - df["Stepsmean_0m"]).to_numpy(dtype=float)
    arm = df["treatment_group"].to_numpy()
    cen = df["Center"].to_numpy()
    B = df[["SF36PF_0", "Stepsmean_0m", "Age_inclusion", "Sex"]].to_numpy(dtype=float)
    fe_cen = _dummy_mat(cen)
    fe_arm = _dummy_mat(arm)

    dic = lambda v, c: (v >= c).astype(float)
    tri = lambda v: np.sign(v) * (np.abs(v) >= 10)

    print(f"\n[1] RituxME 18-Month Concurrent Step-Change Prediction (S3 File [s004]; n = {len(df)} six-year follow-up participants out of 151 randomized)")
    for label, fold, fe in [("treatment_group", arm, fe_cen), ("Center", cen, fe_arm)]:
        vals = _mse_red(B, y, fold, fe, [x, dic(x, 10), tri(x)])
        print(f"  Held-out {label}:")
        print(f"    Continuous delta SF-36 PF                    MSE reduction = {vals[0]:6.2f}%")
        print(f"    Binary gain (delta >= 10)                    MSE reduction = {vals[1]:6.2f}%")
        print(f"    Signed three-level (-1/0/+1, |delta| >= 10)  MSE reduction = {vals[2]:6.2f}%")
        print(f"    Continuous minus binary (>= 10) gap          = {vals[0] - vals[1]:6.2f} percentage points")

    # Alternative responder cut-points (arm held out)
    cuts = (5, 10, 15, 20, 25, 30, 35, 40, 50)
    cut_vals = {c: _mse_red(B, y, arm, fe_cen, [dic(x, c)])[0] for c in cuts}
    cut_str = ", ".join(f">={c}: {cut_vals[c]:.1f}%" for c in cuts)
    print(f"  Alternative binary cut-points (held-out arm): {cut_str}")

    # Person-level bootstrap 95% CIs (4,000 resamples) & linear-truth dichotomization baseline
    rng = np.random.default_rng(7)
    n = len(y)
    boot_arm = []
    boot_cen = []
    uniq_cen = np.unique(cen)
    for _ in range(4000):
        idx = rng.integers(0, n, size=n)
        boot_arm.append(_mse_red(B[idx], y[idx], arm[idx], fe_cen[idx], [x[idx], dic(x[idx], 10)]))
        if all((cen[idx] == k).sum() > 3 for k in uniq_cen):
            boot_cen.append(_mse_red(B[idx], y[idx], cen[idx], fe_arm[idx], [x[idx], dic(x[idx], 10)]))
    ba = np.array(boot_arm)
    bc = np.array(boot_cen)
    fmt_ci = lambda v: f"[{np.percentile(v, 2.5):.1f}, {np.percentile(v, 97.5):.1f}]"
    print(
        f"  Bootstrap 95% CI (4,000 resamples, arm held out): "
        f"cont = {fmt_ci(ba[:, 0])}%, bin>=10 = {fmt_ci(ba[:, 1])}%, gap = {fmt_ci(ba[:, 0] - ba[:, 1])} pp"
    )
    print(
        f"  Bootstrap 95% CI (center held out):               "
        f"cont = {fmt_ci(bc[:, 0])}%, bin>=10 = {fmt_ci(bc[:, 1])}%, gap = {fmt_ci(bc[:, 0] - bc[:, 1])} pp"
    )

    # Purely linear continuous-relation simulation (expected gap from dichotomizing alone)
    Xa = np.column_stack([np.ones(n), B, fe_arm, fe_cen])
    beta_lin = np.linalg.lstsq(np.column_stack([Xa, x]), y, rcond=None)[0]
    mu_lin = np.column_stack([Xa, x]) @ beta_lin
    sd_lin = float(np.sqrt(((y - mu_lin) ** 2).sum() / (n - Xa.shape[1] - 1)))
    sim_lin = np.array([
        _mse_red(B, mu_lin + rng.normal(0.0, sd_lin, size=n), arm, fe_cen, [x, dic(x, 10)])
        for _ in range(4000)
    ])
    sim_gap = sim_lin[:, 0] - sim_lin[:, 1]
    obs_gap = _mse_red(B, y, arm, fe_cen, [x])[0] - cut_vals[10]
    print(
        f"  Linear-truth dichotomization baseline (4,000 sims): expected gap = {sim_gap.mean():.1f} pp "
        f"(95% range {fmt_ci(sim_gap)}; P(gap >= {obs_gap:.1f}) = {(sim_gap >= obs_gap).mean():.3f})"
    )
    print("  Note: Concurrent step-change MSE reduction is not equivalent to randomized trial power.")


def run_dsq_sf_check(docx_path: Path, cohort_csv: Path) -> None:
    with zipfile.ZipFile(docx_path) as zf:
        paras = ["".join(p.itertext()) for p in ET.fromstring(zf.read("word/document.xml")).findall(".//{*}p")]
    prose_hits = sum("frequency and severity ratings >=2" in s for s in paras)
    i0 = next(i for i, s in enumerate(paras) if "COMPUTE Fatigue_22" in s)
    i1 = next(i for i, s in enumerate(paras) if "COMPUTE SF_Canadian" in s)
    spss_can = "\n".join(paras[i0:i1]).replace(")", "")
    gt0_can = sum(f"dsqsf_{j}f > 0" in spss_can and f"dsqsf_{j}s > 0" in spss_can for j in range(1, 15))

    i_iom0 = next(i for i, s in enumerate(paras) if "Institute of Medicine (IOM) Criteria" in s)
    i_iom1 = next(i for i in range(i_iom0, len(paras)) if "COMPUTE SF_IOM" in paras[i])
    spss_iom = "\n".join(paras[i_iom0:i_iom1]).replace(")", "")
    iom_items = (1, 2, 3, 4, 7, 8, 10)
    gt0_iom = sum(f"dsqsf_{j}f > 0" in spss_iom and f"dsqsf_{j}s > 0" in spss_iom for j in iom_items)

    df = pd.read_csv(
        cohort_csv, sep=";", decimal=",", na_values=["999"],
        usecols=lambda c: c in ("SF_Canadian", "SF_IOM", "SF_SR", "dRolePhy", "dSociFun", "dVitalit") or bool(re.fullmatch(r"DSQ\d+_(?:fre|sev)", c)),
    )
    sr = (df["dRolePhy"].le(50).astype(int) + df["dSociFun"].le(62.5).astype(int) + df["dVitalit"].le(35).astype(int)) >= 2
    assert sr.eq(df["SF_SR"]).all(), "SF-36 substantial-reduction indicator mismatch."

    def screens(j: int) -> tuple[pd.Series, pd.Series, pd.Series, pd.Series]:
        h = {k: df[f"DSQ{k}_fre"].ge(j) & df[f"DSQ{k}_sev"].ge(j) for k in range(1, 15)}
        pem = h[2] | h[3]
        cog = h[7] | h[8]
        core = sr & h[1] & pem & h[4] & cog
        pain = h[5] | h[6]
        other = sum((h[k] | h[k + 1]).astype(int) for k in (9, 11, 13))
        iom = sr & h[1] & pem & h[4] & (cog | h[10])
        return core & (pain | (other >= 1)), core & (pain.astype(int) + other >= 2), core & pain & (other >= 1), iom

    s_syn, _, _, iom_syn = screens(1)
    s_prose, s_2019, s_2026, iom_prose = screens(2)
    rows = [
        ("2018 SPSS syntax (both > 0, 1+ addl. domain)", int(s_syn.sum())),
        ("2018 written prose (both >= 2, 1+ addl. domain)", int(s_prose.sum())),
        ("2019 paper rule (both >= 2, 2+ of 4 addl. domains)", int(s_2019.sum())),
        ("2026 revised prose (both >= 2, pain + 1+ other)", int(s_2026.sum())),
        ("IOM 2018 SPSS syntax (both > 0)", int(iom_syn.sum())),
        ("IOM 2018 written prose (both >= 2)", int(iom_prose.sum())),
    ]
    n = len(df)
    print(f"\n[2] DePaul DSQ-SF Scoring Audit (Frontiers 2018 Data_Sheet_3.docx + Froehlich n = {n})")
    print(f"    Prose lines requiring 'ratings >=2': {prose_hits} | SPSS '> 0' on F&S: Canadian {gt0_can}/14, IOM {gt0_iom}/7")
    print(
        f"    2018 SPSS '> 0' syntax matches released columns exactly: "
        f"SF_Canadian={bool(s_syn.eq(df['SF_Canadian']).all())}, SF_IOM={bool(iom_syn.eq(df['SF_IOM']).all())}"
    )
    for label, cnt in rows:
        print(f"    {label:<52s} {cnt:3d} / {n} ({100.0 * cnt / n:6.2f}%)")
    print(f"    Pure threshold discrepancy (Canadian 2018 syntax vs prose): {rows[0][1] - rows[1][1]} / {n} = {100.0 * (rows[0][1] - rows[1][1]) / n:.2f} pp")
    print(f"    Pure threshold discrepancy (IOM 2018 syntax vs prose):      {rows[4][1] - rows[5][1]} / {n} = {100.0 * (rows[4][1] - rows[5][1]) / n:.2f} pp")


def _welch_from_mean_se(m1: float, se1: float, n1: int, m0: float, se0: float, n0: int) -> tuple[float, float, float, float]:
    diff = m1 - m0
    se = math.sqrt(se1**2 + se0**2)
    df = (se1**2 + se0**2) ** 2 / ((se1**4) / (n1 - 1) + (se0**4) / (n0 - 1))
    tcrit = float(stats.t.ppf(0.975, df))
    p = float(2.0 * stats.t.sf(abs(diff / se), df))
    return diff, diff - tcrit * se, diff + tcrit * se, p


def _pool_strata(m_a: float, se_a: float, n_a: int, m_b: float, se_b: float, n_b: int) -> tuple[float, float, int]:
    """Exact pooled mean and SE combining two strata via within + between stratum variance."""
    n = n_a + n_b
    m = (n_a * m_a + n_b * m_b) / n
    ss_w = (n_a - 1) * (n_a * se_a**2) + (n_b - 1) * (n_b * se_b**2)
    ss_b = n_a * (m_a - m) ** 2 + n_b * (m_b - m) ** 2
    var_pool = (ss_w + ss_b) / (n - 1)
    return m, math.sqrt(var_pool / n), n


def run_pyridostigmine_check(json_path: Path) -> None:
    d = json.loads(json_path.read_text(encoding="utf-8"))
    bm = d["resultsSection"]["baselineCharacteristicsModule"]
    sex_m = next(m for m in bm["measures"] if "sex" in m["title"].lower())
    cats = {c["title"]: {x["groupId"]: int(x["value"]) for x in c["measurements"]} for c in sex_m["classes"][0]["categories"]}
    f_drug, m_drug = cats["Female"]["BG000"], cats["Male"]["BG000"]
    f_pbo = cats["Female"]["BG001"] + cats["Female"]["BG002"]
    m_pbo = cats["Male"]["BG001"] + cats["Male"]["BG002"]
    _, p_sex = stats.fisher_exact([[f_drug, m_drug], [f_pbo, m_pbo]])

    oms = d["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]

    def extract_om(idx: int) -> tuple[str, tuple[float, float, int], tuple[float, float, int], tuple[float, float, int]]:
        o = oms[idx]
        dn = {c["groupId"]: int(c["value"]) for c in o["denoms"][0]["counts"]}
        ms = {m["groupId"]: (float(m["value"]), float(m["spread"]), dn[m["groupId"]]) for m in o["classes"][0]["categories"][0]["measurements"]}
        return o["title"], ms["OG000"], ms["OG001"], ms["OG002"]

    print(f"\n[3] Systrom Acute Pyridostigmine Exercise RCT (NCT03674541, Chest 2022, N = {f_drug + m_drug + f_pbo + m_pbo})")
    print(
        f"    Sex randomization imbalance: Pyridostigmine {f_drug}F/{m_drug}M vs Placebo {f_pbo}F/{m_pbo}M "
        f"(ALL {m_pbo}/{m_drug + m_pbo} men randomized to placebo; Fisher p = {p_sex:.4f})"
    )

    _, dr, pf, pm = extract_om(0)
    p_all = _pool_strata(*pf, *pm)
    dw, lo_w, hi_w, p_w = _welch_from_mean_se(*dr, *pf)
    da, lo_a, hi_a, p_a = _welch_from_mean_se(*dr, *p_all)
    print(f"    Primary Delta-VO2peak (mL/min): Drug={dr[0]:+.1f}±{dr[1]:.1f} (n={dr[2]}) | Pbo-F={pf[0]:+.1f}±{pf[1]:.1f} (n={pf[2]}) | Pbo-M={pm[0]:+.1f}±{pm[1]:.1f} (n={pm[2]})")
    print(f"      Women only (23 vs 16, post-hoc exclusion): {dw:+.1f} [{lo_w:+.1f}, {hi_w:+.1f}] mL/min, Welch p = {p_w:.3f}")
    print(f"      All randomized (23 vs 22, ITT pooled):     {da:+.1f} [{lo_a:+.1f}, {hi_a:+.1f}] mL/min, Welch p = {p_a:.3f} (Pbo all={p_all[0]:+.1f})")

    print("    All-45 ITT secondary endpoints & peak-minus-rest decomposition:")
    sec_est = {}
    for idx, short, unit in [
        (4, "Peak RAP", "mm Hg"),
        (5, "Peak-Rest RAP", "mm Hg"),
        (2, "Peak CO", "L/min"),
        (3, "Peak-Rest CO", "L/min"),
        (10, "Peak Borg Fatigue", "pts"),
    ]:
        _, s_dr, s_pf, s_pm = extract_om(idx)
        s_all = _pool_strata(*s_pf, *s_pm)
        diff_s, lo_s, hi_s, p_s = _welch_from_mean_se(*s_dr, *s_all)
        sec_est[short] = diff_s
        print(f"      {short:20s}: {diff_s:+.3f} [{lo_s:+.3f}, {hi_s:+.3f}] {unit:6s} (nominal Welch p = {p_s:.4f})")
    rap_rest = sec_est["Peak RAP"] - sec_est["Peak-Rest RAP"]
    co_rest = sec_est["Peak CO"] - sec_est["Peak-Rest CO"]
    print(
        f"    Implied resting component (Peak minus [Peak-Rest]): "
        f"RAP = {rap_rest:+.2f} mm Hg ({sec_est['Peak RAP']:+.2f} peak vs {sec_est['Peak-Rest RAP']:+.2f} reserve); "
        f"CO = {co_rest:+.2f} L/min ({sec_est['Peak CO']:+.2f} peak vs {sec_est['Peak-Rest CO']:+.2f} reserve)"
    )


def run_eldjarn_check(xlsx_path: Path) -> None:
    print(f"\n[4] Eldjarn et al. (Nature 2023) SomaScan 5412-53 Specificity Check ({xlsx_path.name})")
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)

    st6_row = None
    all_smp_rho = []
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST6_"))].iter_rows(values_only=True):
        if not r:
            continue
        if r[0] == "SeqId.5412-53":
            st6_row = r
        if str(r[0]).startswith("SeqId") and isinstance(r[8], (int, float)):
            all_smp_rho.append(float(r[8]))
    n_pairs = len(all_smp_rho)
    n_lt01 = sum(v < 0.1 for v in all_smp_rho)

    st19_5412 = []
    window_assays = set()
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST19_"))].iter_rows(values_only=True):
        if not r:
            continue
        if r[1] and str(r[1]).startswith("5412_53_"):
            st19_5412.append(r)
        if r[12] == "chr3" and isinstance(r[13], (int, float)) and 185.9e6 < r[13] < 187.3e6:
            window_assays.add((str(r[6]), str(r[20])))

    st29_tier = None
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST29_"))].iter_rows(values_only=True):
        if r and str(r[2]) == "5412_53":
            st29_tier = r[-1]
            break
    wb.close()

    loci = sorted({str(r[0]) for r in st19_5412})
    classes = sorted({str(r[20]) for r in st19_5412})
    coding = sorted({str(r[23]) for r in st19_5412 if r[23]})
    print(
        f"    ST6  SeqId.5412-53 ({st6_row[3]}): Olink Spearman rho = {st6_row[8]:+.3f} (p = {st6_row[9]:.3f}, SMP-norm), "
        f"{st6_row[6]:+.3f} (p = {st6_row[7]:.3f}, non-SMP)"
    )
    print(f"    ST6  Background context: {n_lt01}/{n_pairs} matched pairs correlate below 0.1 | ST29 confidence tier for 5412_53 = {st29_tier}")
    print(
        f"    ST19 5412_53 signals: {len(st19_5412)} variants at 1 locus ({loci}, class = {classes}, coding = {coding}; 0 cis signals near CD27)"
    )
    print(
        f"    ST19 Regional context (chr3:185.9-187.3 Mb, HRG/KNG1/AHSG/FETUB cluster): "
        f"{len(window_assays)} distinct aptamer assays share a signal in this 1.4 Mb window"
    )
    print("    -> The locus casts doubt on the CD27 label; linking 5412-53 specifically to HRG comes from China Kadoorie Biobank (../somascan-aptamer-checks/).")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce public RituxME, DSQ-SF, Pyridostigmine NCT03674541, and SomaScan 5412-53 checks.")
    ap.add_argument(
        "--check",
        choices=["all", "rituxme", "dsq", "pyridostigmine", "eldjarn"],
        default="all",
        help="Run a single check or 'all' (default: all lightweight checks; Eldjarn requires --download-eldjarn or --eldjarn-xlsx).",
    )
    ap.add_argument("--data-dir", type=Path, default=None, help="Optional directory to cache downloaded files (uses a temp dir if omitted).")
    ap.add_argument("--rituxme-xlsx", type=Path, default=None)
    ap.add_argument("--dsq-docx", type=Path, default=None)
    ap.add_argument("--froehlich-csv", type=Path, default=None)
    ap.add_argument("--pyridostigmine-json", type=Path, default=None)
    ap.add_argument("--eldjarn-xlsx", type=Path, default=None)
    ap.add_argument("--download-eldjarn", action="store_true", help="Auto-download 144 MB Eldjarn 2023 Nature supplement.")
    args = ap.parse_args()

    tmp_ctx = tempfile.TemporaryDirectory(prefix="trial_assay_checks_") if args.data_dir is None else None
    data_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.data_dir

    try:
        if args.check in ("all", "rituxme"):
            run_rituxme_check(resolve_file(args.rituxme_xlsx, data_dir, ["pone.0307484.s004.xlsx", "longterm.xlsx"], URLS["rituxme"]))
        if args.check in ("all", "dsq"):
            run_dsq_sf_check(
                resolve_file(args.dsq_docx, data_dir, ["Data_Sheet_3.docx"], URLS["dsq_docx"]),
                resolve_file(args.froehlich_csv, data_dir, ["froehlich_2021_dsq.csv", "source_DS.csv"], URLS["froehlich"]),
            )
        if args.check in ("all", "pyridostigmine"):
            run_pyridostigmine_check(
                resolve_file(args.pyridostigmine_json, data_dir, ["NCT03674541.json"], URLS["pyridostigmine"])
            )
        if args.check in ("all", "eldjarn"):
            eld = resolve_file(
                args.eldjarn_xlsx,
                data_dir,
                ["41586_2023_6563_MOESM3_ESM.xlsx", "eld.xlsx"],
                URLS["eldjarn"],
                download=(args.download_eldjarn or args.check == "eldjarn"),
            )
            if eld is not None:
                run_eldjarn_check(eld)
            else:
                print("\n[4] Eldjarn 2023 check skipped (pass --eldjarn-xlsx or --download-eldjarn for the 144 MB Nature supplement).")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
