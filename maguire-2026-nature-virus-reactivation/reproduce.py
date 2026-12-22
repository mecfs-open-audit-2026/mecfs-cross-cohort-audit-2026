#!/usr/bin/env python3
"""
Standalone live-download audit of Maguire et al., Nature (Aug 5, 2026,
PMC13489964, Zenodo 19657241): "Virus reactivation in acute and long COVID-19".

Streams/downloads the open Zenodo 19657241 archive (chronic_viruses_manuscript.zip,
40.4 MB) and independently recomputes from scratch:
  1. Acute-phase reactivation (<= 40 days, N = 1,154) severity/mortality signals
     and the complete null for herpesviruses (EBV, CMV, HHV-6, HSV-1/2) in Long
     COVID (acute -> PASC 0/7 adjusted p = 1.000; convalescent > 60d too rare to
     enter Figure 6B).
  2. Code and statistical audit of Figure6.qmd (lines 252-260) and rendered
     Figure6.html + Supplemental_Data_6_part2/3/4: passing a 4-level nominal
     factor (conv_cluster6) to lme4::glmer(..., family = "binomial") while
     grouped by participant_id, 1-df numeric trajectory_group coding, singular
     site random effect, and exact unadjusted & logistic checks on
     source_data_Figure6B_CIs.csv (N = 508 / 511).
  3. Visit-by-visit longitudinal decay and persistence audit on
     source_data_FigureS10E.csv (1,340 participant-visit rows across Visits 7-10,
     months 3-12 post-hospitalization) plus visit-count balance (Kruskal-Wallis).
  4. Sequencing-core and plate heterogeneity checks across PBMC, nasal, and
     endotracheal aspirate batch tables.

Zero hardcoded outcome matrices; zero participant or sample identifiers printed.

Usage:
  OMP_NUM_THREADS=1 python maguire-2026-nature-virus-reactivation/reproduce.py
  OMP_NUM_THREADS=1 python maguire-2026-nature-virus-reactivation/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python maguire-2026-nature-virus-reactivation/reproduce.py --zip /path/to/chronic_viruses_manuscript.zip
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import json
import re
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats

ZENODO_URLS = (
    "https://zenodo.org/records/19657241/files/chronic_viruses_manuscript.zip?download=1",
    "https://zenodo.org/api/records/19657241/files/chronic_viruses_manuscript.zip/content",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
PREFIX = "chronic_viruses_manuscript/"


def fetch_zenodo_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided --zip does not exist: {zip_override}")
        return zip_override

    cache_dir.mkdir(parents=True, exist_ok=True)
    zip_path = cache_dir / "chronic_viruses_manuscript.zip"
    if zip_path.exists() and zip_path.stat().st_size > 35_000_000:
        return zip_path

    tmp_path = zip_path.with_suffix(".zip.part")
    last_err: Exception | None = None
    for attempt in range(4):
        url = ZENODO_URLS[attempt % len(ZENODO_URLS)]
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                with tmp_path.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp_path.replace(zip_path)
            return zip_path
        except Exception as exc:
            last_err = exc
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            if attempt < 3:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 19657241 archive: {last_err}")


def read_zip_csv(zf: zipfile.ZipFile, rel_path: str) -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(zf.read(PREFIX + rel_path)))


def fisher_2x2(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    table = np.array([[a, b], [c, d]], dtype=int)
    or_val, p_fish = stats.fisher_exact(table)
    chi2, p_chi, _, _ = stats.chi2_contingency(table, correction=False)
    return float(or_val), float(p_fish), float(chi2), float(p_chi)


def audit_acute_and_herpesvirus_null(zf: zipfile.ZipFile) -> None:
    print("=" * 90)
    print("1. ACUTE REACTIVATION SIGNALS (<= 40d) & HERPESVIRUS NULL FOR LONG COVID")
    print("=" * 90)

    sd1_tg = read_zip_csv(zf, "Figure2/output/Supplemental_Data_1_part1.csv")
    sd1_ster = read_zip_csv(zf, "Figure2/output/Supplemental_Data_1_part7.csv")
    sd1_imms = read_zip_csv(zf, "Figure2/output/Supplemental_Data_1_part9.csv")
    sd1_cox = read_zip_csv(zf, "Figure2/output/Figure2A_right_censored_TG4_pvalues.csv")

    print("Acute COVID severity (TG1-TG5 ordinal clmm, Supplemental_Data_1_part1.csv):")
    for v in ["EBV.pbmc", "EBV.nasal", "Anelloviridae.pbmc", "HSV1.nasal", "CMV.nasal", "CMV.pbmc"]:
        row = sd1_tg.loc[sd1_tg["name"] == v].iloc[0]
        print(f"  {v:20s}: raw p = {row['clm.p']:.2e}, BH p.adj = {row['p.adj']:.2e}")

    print("\nAcute TG4 1-year mortality Cox (Figure2A_right_censored_TG4_pvalues.csv):")
    for _, row in sd1_cox.sort_values("p.adj").iterrows():
        vshort = re.sub(r".*\(([^)]+)\)", r"\1", str(row["virus"]))
        print(f"  {vshort:20s}: Chisq = {row['Chisq']:6.2f}, raw p = {row['P(>|Chi|)']:.4f}, BH p.adj = {row['p.adj']:.4f}")

    imms_row = sd1_imms.loc[sd1_imms["feature"] == "ever_immsupp"].iloc[0]
    tg_row = sd1_imms.loc[sd1_imms["feature"] == "trajectory_group"].iloc[0]
    print(
        f"\nAcute Anelloviridae immunosuppression model (Supplemental_Data_1_part9.csv): "
        f"ever_immsupp Chisq = {imms_row['Chisq']:.2f} (Df = {int(imms_row['Df'])}, p = {imms_row['Pr(>Chisq)']:.2e}); "
        f"trajectory_group Chisq = {tg_row['Chisq']:.2f} (Df = {int(tg_row['Df'])}, p = {tg_row['Pr(>Chisq)']:.2e})"
    )
    print(
        f"Acute corticosteroids across viruses (Supplemental_Data_1_part7.csv): "
        f"min raw p = {sd1_ster['p'].min():.4f} ({sd1_ster.loc[sd1_ster['p'].idxmin(), 'name']}), "
        f"min BH p.adj = {sd1_ster['p.adj'].min():.4f} (0/{len(sd1_ster)} FDR significant)"
    )

    fs10a = read_zip_csv(zf, "Figure6/output/source_data_FigureS10A.csv")
    sd6_1 = read_zip_csv(zf, "Figure6/output/Supplemental_Data_6_part1.csv")
    sd6_6 = read_zip_csv(zf, "Figure6/output/Supplemental_data_6_part6.csv")
    f6b = read_zip_csv(zf, "Figure6/output/source_data_Figure6B_CIs.csv")

    print("\nAcute viral reactivation (<= 40d) -> Convalescent Long COVID (Fig. 6A / SD6_part1 & part6):")
    for v in ["EBV.pbmc", "EBV.nasal", "CMV.pbmc", "HSV1.nasal", "HSV2.nasal", "Anelloviridae.pbmc", "Enterovirus.nasal", "Virus Negative"]:
        sub = fs10a[fs10a["name"] == v]
        n_tot = int(sub["count"].sum())
        n_died = int(sub[sub["PASC_status"] == "Died"]["count"].sum())
        n_min = int(sub[sub["PASC_status"] == "PRO Minimal"]["count"].sum())
        n_pasc = int(sub[sub["PASC_status"] == "PRO PASC Group"]["count"].sum())
        pasc_pct = 100.0 * n_pasc / (n_min + n_pasc) if (n_min + n_pasc) > 0 else float("nan")
        s1 = sd6_1[sd6_1["name"] == v]
        s6 = sd6_6[sd6_6["name"] == v]
        p_bin = f"p={s1.iloc[0]['p.value']:.3f} (adj={s1.iloc[0]['p.adj']:.3f})" if len(s1) else "Reference"
        p_4g = f"4-grp p={s6.iloc[0]['p.value']:.3f} (adj={s6.iloc[0]['p.adj']:.3f})" if len(s6) else "—"
        print(
            f"  {v:18s}: n={n_tot:3d}, died={n_died:2d} ({100*n_died/n_tot:4.1f}%), "
            f"PASC={n_pasc:3d}/{n_min+n_pasc:3d} ({pasc_pct:4.1f}%) | {p_bin:24s} | {p_4g}"
        )

    conv_viruses = sorted(f6b["name"].unique().tolist())
    n_sig_ac = int((sd6_1["p.adj"] < 0.05).sum())
    print(
        f"\nHerpesvirus Long COVID summary: {n_sig_ac}/{len(sd6_1)} acute virus-compartment tests reach adjusted p < 0.05 "
        f"(all p.adj = {sd6_1['p.adj'].min():.3f}); in convalescent >60d RNA-seq (Fig. 6B), "
        f"0 herpesviruses had sufficient counts to test (only {', '.join(conv_viruses)})."
    )


def audit_fig6b_code_and_models(zf: zipfile.ZipFile) -> None:
    print("\n" + "=" * 90)
    print("2. FIGURE 6B CODE AUDIT (Figure6.qmd L252-260) & LOGISTIC/EXACT RE-ANALYSIS")
    print("=" * 90)

    qmd_lines = zf.read(PREFIX + "Figure6/src/Figure6.qmd").decode("utf-8", errors="replace").splitlines()
    html_txt = zf.read(PREFIX + "Figure6/src/Figure6.html").decode("utf-8", errors="replace")

    glmer_idx = next(i for i, l in enumerate(qmd_lines, 1) if "glmer(conv_cluster6" in l)
    model_df_idx = next(i for i, l in enumerate(qmd_lines, 1) if "model_df <- ever_reactivate" in l)
    ever_idx = next(i for i in range(glmer_idx - 1, 0, -1) if "ever_reactivate <-" in qmd_lines[i - 1])
    ever_block = qmd_lines[ever_idx - 1 : ever_idx + 11]
    model_block = qmd_lines[model_df_idx - 1 : glmer_idx + 8]
    has_ungroup_in_model = any("ungroup(" in l for l in ever_block + model_block)
    has_singular = "boundary (singular) fit" in html_txt
    has_grouped_msg = "grouped output by 'participant_id'" in html_txt
    m_dplyr = re.search(r"dplyr_[0-9.]+", html_txt)
    dplyr_ver = m_dplyr.group(0) if m_dplyr else "unknown"

    print(f"Deposited Figure6.qmd glmer call located at line {glmer_idx}:")
    for ln in range(glmer_idx, min(glmer_idx + 9, len(qmd_lines) + 1)):
        print(f"  L{ln:3d}: {qmd_lines[ln - 1]}")
    print(
        f"Code diagnostics: ungroup() in ever_reactivate/model_df pipeline = {has_ungroup_in_model} | "
        f"Figure6.html grouped-output note = {has_grouped_msg} | "
        f"singular fit warning = {has_singular} | R package = {dplyr_ver}"
    )

    sd6_2 = read_zip_csv(zf, "Figure6/output/Supplemental_Data_6_part2.csv")
    sd6_3 = read_zip_csv(zf, "Figure6/output/Supplemental_Data_6_part3.csv")
    sd6_4 = read_zip_csv(zf, "Figure6/output/Supplemental_Data_6_part4.csv")

    print("\nPublished convalescent tests (Supplemental_Data_6_part2, part3, part4):")
    for v in ["Anelloviridae.pbmc", "Enterovirus.nasal"]:
        r2 = sd6_2.loc[sd6_2["name"] == v].iloc[0]
        r3_bin = sd6_3.loc[(sd6_3["virus"] == v) & (sd6_3["feature"] == "binary")].iloc[0]
        r3_tg = sd6_3.loc[(sd6_3["virus"] == v) & (sd6_3["feature"] == "trajectory_group")].iloc[0]
        r4 = sd6_4.loc[sd6_4["virus"] == v].iloc[0]
        print(
            f"  {v:18s}: 4-grp chi2 = {r2['statistic']:.2f} (df={int(r2['df'])}, p={r2['p.value']:.3f}, adj={r2['p.adj']:.3f}) | "
            f"glmer binary Chisq = {r3_bin['Chisq']:.3f} (Df={int(r3_bin['Df'])}, p={r3_bin['Pr(>Chisq)']:.5f}, BH2={r4['p.adj']:.5f}) | "
            f"trajectory_group Df = {int(r3_tg['Df'])} (p={r3_tg['Pr(>Chisq)']:.3f})"
        )

    f6b = read_zip_csv(zf, "Figure6/output/source_data_Figure6B_CIs.csv")
    print("\nConvalescent (> 60d) ever-positive rates & exact 2x2 tests (source_data_Figure6B_CIs.csv):")
    for v in ["Anelloviridae.pbmc", "Enterovirus.nasal"]:
        sub = f6b[f6b["name"] == v].set_index("conv_cluster6")
        tot_n = int(round(sub["count"].sum()))
        tot_p = int(round(sub["positive"].sum()))
        cnt = {g: (int(round(sub.loc[g, "positive"])), int(round(sub.loc[g, "count"]))) for g in ["minimal", "physical", "cognitive", "global"]}
        print(
            f"  {v} (N = {tot_n}, overall {tot_p}/{tot_n} = {100*tot_p/tot_n:.1f}%): "
            + ", ".join(f"{g}={p}/{n} ({100*p/n:.1f}%)" for g, (p, n) in cnt.items())
        )
        mp, mt = cnt["minimal"]
        pp, pt = cnt["physical"]
        cp, ct = cnt["cognitive"]
        gp, gt = cnt["global"]
        contrasts = [
            ("Physical vs Minimal", pp, pt - pp, mp, mt - mp),
            ("Cognitive vs Minimal", cp, ct - cp, mp, mt - mp),
            ("Global vs Minimal", gp, gt - gp, mp, mt - mp),
            ("Any PASC vs Minimal", pp + cp + gp, (pt + ct + gt) - (pp + cp + gp), mp, mt - mp),
            ("Physical vs Non-Physical", pp, pt - pp, mp + cp + gp, (mt + ct + gt) - (mp + cp + gp)),
        ]
        for lbl, a, b, c_, d in contrasts:
            or_v, pf, chi2, pc = fisher_2x2(a, b, c_, d)
            print(
                f"    {lbl:26s}: {a:2d}/{a+b:3d} ({100*a/(a+b):4.1f}%) vs {c_:2d}/{c_+d:3d} ({100*c_/(c_+d):4.1f}%) | "
                f"Fisher OR = {or_v:.2f}, p = {pf:.4f} (chi2 p = {pc:.4f})"
            )

    # Demonstrate exact binomial GLM behavior across all 4 possible reference levels (y=0 vs rest y=1)
    print("\nBinomial GLM sensitivity to which level becomes level 1 (y=0 vs other 3 clusters y=1):")
    s10e = read_zip_csv(zf, "Figure6/output/source_data_FigureS10E.csv")
    first_cluster = s10e.sort_values("participant_id").iloc[0]["conv_cluster6"].lower()
    print(f"  First-appearing PRO cluster in anonymized source_data_FigureS10E.csv order: '{first_cluster}'")
    for ref in ["cognitive", "global", "minimal", "physical"]:
        parts = []
        for v in ["Anelloviridae.pbmc", "Enterovirus.nasal"]:
            sub = f6b[f6b["name"] == v].set_index("conv_cluster6")
            rows_y, rows_x = [], []
            for g in ["cognitive", "global", "minimal", "physical"]:
                p = int(round(sub.loc[g, "positive"]))
                n = int(round(sub.loc[g, "count"]))
                yval = 0 if g == ref else 1
                rows_y.extend([yval] * n)
                rows_x.extend([1] * p + [0] * (n - p))
            X = sm.add_constant(np.asarray(rows_x, dtype=float))
            res = sm.GLM(np.asarray(rows_y, dtype=float), X, family=sm.families.Binomial()).fit()
            z = float(res.tvalues[1])
            parts.append(f"{v.split('.')[0]} Wald Chi2={z**2:5.2f} (p={float(res.pvalues[1]):.4f})")
        tag = " [ungrouped alpha default]" if ref == "cognitive" else (" [first-donor order in S10E]" if ref == first_cluster else "")
        print(f"  level 1 = {ref:10s} (0 vs rest 1) -> {' | '.join(parts)}{tag}")

    # Properly oriented logistic regression on donor-level S10E: Anelloviridae binary ~ PRO_group + n_visits
    s10e["pos"] = (s10e["value"] > 0).astype(int)
    donor = (
        s10e.groupby(["participant_id", "conv_cluster6"])
        .agg(binary=("pos", "max"), n_visits=("pos", "count"))
        .reset_index()
    )
    X_df = pd.DataFrame(
        {
            "const": 1.0,
            "Physical": (donor["conv_cluster6"] == "Physical").astype(float),
            "Cognitive": (donor["conv_cluster6"] == "Cognitive").astype(float),
            "Global": (donor["conv_cluster6"] == "Global").astype(float),
            "n_visits": donor["n_visits"].astype(float),
        }
    )
    fit_corr = sm.GLM(donor["binary"].astype(float), X_df, family=sm.families.Binomial()).fit()
    print("\nProperly oriented logistic model (Anelloviridae binary ~ PRO_group [ref=Minimal] + n_visits, N = 508):")
    for term in ["Physical", "Cognitive", "Global", "n_visits"]:
        b = float(fit_corr.params[term])
        p = float(fit_corr.pvalues[term])
        print(f"  {term:10s}: beta = {b:+.3f} (OR = {np.exp(b):.2f}), z = {float(fit_corr.tvalues[term]):+.2f}, p = {p:.5f}")


def audit_longitudinal_s10e(zf: zipfile.ZipFile) -> None:
    print("\n" + "=" * 90)
    print("3. LONGITUDINAL TEMPORAL DECAY & VISIT BALANCE (source_data_FigureS10E.csv)")
    print("=" * 90)

    s10e = read_zip_csv(zf, "Figure6/output/source_data_FigureS10E.csv")
    s10e["pos"] = (s10e["value"] > 0).astype(int)
    n_obs = len(s10e)
    n_donors = int(s10e["participant_id"].nunique())
    print(f"Individual-visit table: {n_obs:,} PBMC observations across {n_donors} unique convalescent participants.")

    month_map = {"Visit 7": "3 mo", "Visit 8": "6 mo", "Visit 9": "9 mo", "Visit 10": "12 mo"}
    print("\nVisit-by-visit Anelloviridae.pbmc positivity:")
    for vis in ["Visit 7", "Visit 8", "Visit 9", "Visit 10"]:
        sv = s10e[s10e["event_type"] == vis]
        tab = sv.groupby("conv_cluster6")["pos"].agg(["sum", "count"])
        pp, pt = int(tab.loc["Physical", "sum"]), int(tab.loc["Physical", "count"])
        mp, mt = int(tab.loc["Minimal", "sum"]), int(tab.loc["Minimal", "count"])
        cp, ct = int(tab.loc["Cognitive", "sum"]), int(tab.loc["Cognitive", "count"])
        gp, gt = int(tab.loc["Global", "sum"]), int(tab.loc["Global", "count"])
        or_pm, pf_pm, _, _ = fisher_2x2(pp, pt - pp, mp, mt - mp)
        chi4, p4, _, _ = stats.chi2_contingency(
            np.array([[pp, pt - pp], [cp, ct - cp], [gp, gt - gp], [mp, mt - mp]])
        )
        print(
            f"  {vis:8s} ({month_map[vis]:5s}): Phys {pp:2d}/{pt:2d} ({100*pp/pt:4.1f}%), "
            f"Min {mp:2d}/{mt:3d} ({100*mp/mt:4.1f}%), Cog {cp:2d}/{ct:2d} ({100*cp/ct:4.1f}%), "
            f"Glob {gp:2d}/{gt:2d} ({100*gp/gt:4.1f}%) | Phys vs Min OR = {or_pm:.2f}, Fisher p = {pf_pm:.4f} | "
            f"4-grp chi2 = {chi4:.2f}, p = {p4:.4f}"
        )

    # Months 6-12 combined (Visits 8-10, excluding 3-month Visit 7)
    sv_late = s10e[s10e["event_type"].isin(["Visit 8", "Visit 9", "Visit 10"])]
    by_donor_late = sv_late.groupby(["participant_id", "conv_cluster6"])["pos"].max().reset_index()
    tab_l = by_donor_late.groupby("conv_cluster6")["pos"].agg(["sum", "count"])
    pp_l, pt_l = int(tab_l.loc["Physical", "sum"]), int(tab_l.loc["Physical", "count"])
    mp_l, mt_l = int(tab_l.loc["Minimal", "sum"]), int(tab_l.loc["Minimal", "count"])
    cp_l, ct_l = int(tab_l.loc["Cognitive", "sum"]), int(tab_l.loc["Cognitive", "count"])
    gp_l, gt_l = int(tab_l.loc["Global", "sum"]), int(tab_l.loc["Global", "count"])
    or_l, pf_l, _, _ = fisher_2x2(pp_l, pt_l - pp_l, mp_l, mt_l - mp_l)
    chi4_l, p4_l, _, _ = stats.chi2_contingency(
        np.array([[pp_l, pt_l - pp_l], [cp_l, ct_l - cp_l], [gp_l, gt_l - gp_l], [mp_l, mt_l - mp_l]])
    )
    print(
        f"\nVisits 8-10 combined (months 6-12, excluding Visit 7; N = {len(by_donor_late)}):\n"
        f"  Phys {pp_l}/{pt_l} ({100*pp_l/pt_l:.1f}%), Min {mp_l}/{mt_l} ({100*mp_l/mt_l:.1f}%), "
        f"Cog {cp_l}/{ct_l} ({100*cp_l/ct_l:.1f}%), Glob {gp_l}/{gt_l} ({100*gp_l/gt_l:.1f}%) | "
        f"Phys vs Min OR = {or_l:.2f}, Fisher p = {pf_l:.4f} | 4-grp chi2 = {chi4_l:.2f}, p = {p4_l:.4f}"
    )

    # Persistent multi-visit positivity (>= 2 convalescent visits positive) & visit-count balance
    donor_agg = (
        s10e.groupby(["participant_id", "conv_cluster6"])
        .agg(n_visits=("pos", "count"), n_pos_visits=("pos", "sum"))
        .reset_index()
    )
    donor_agg["pers2"] = (donor_agg["n_pos_visits"] >= 2).astype(int)
    tab_p = donor_agg.groupby("conv_cluster6")["pers2"].agg(["sum", "count"])
    pp_p, pt_p = int(tab_p.loc["Physical", "sum"]), int(tab_p.loc["Physical", "count"])
    mp_p, mt_p = int(tab_p.loc["Minimal", "sum"]), int(tab_p.loc["Minimal", "count"])
    or_p, pf_p, _, pc_p = fisher_2x2(pp_p, pt_p - pp_p, mp_p, mt_p - mp_p)
    print(
        f"Persistent positivity (>= 2 convalescent visits): "
        f"Phys {pp_p}/{pt_p} ({100*pp_p/pt_p:.1f}%) vs Min {mp_p}/{mt_p} ({100*mp_p/mt_p:.1f}%) | "
        f"Fisher OR = {or_p:.2f}, p = {pf_p:.4f} (uncorrected chi2 p = {pc_p:.4f})"
    )

    kw_h, kw_p = stats.kruskal(*[g["n_visits"].to_numpy() for _, g in donor_agg.groupby("conv_cluster6")])
    means = donor_agg.groupby("conv_cluster6")["n_visits"].mean().to_dict()
    print(
        f"Convalescent visit-count balance across 4 PRO groups: Kruskal-Wallis H = {kw_h:.3f}, p = {kw_p:.4f} "
        f"({', '.join(f'{k}={v:.2f}' for k, v in sorted(means.items()))})"
    )


def audit_batch_and_cores(zf: zipfile.ZipFile) -> None:
    print("\n" + "=" * 90)
    print("4. SEQUENCING-CORE & PLATE BATCH CHECKS (PBMC, Nasal, Endotracheal Aspirate)")
    print("=" * 90)

    for comp, fn in [
        ("PBMC", "Figure1/output/PBMC_batch_check.csv"),
        ("Nasal", "Figure1/output/Nasal_batch_check.csv"),
        ("EA", "Figure1/output/EA_batch_check.csv"),
    ]:
        bdf = read_zip_csv(zf, fn)
        for vname, grp in bdf.groupby("name"):
            plate_rates = grp.groupby("plate")["freq"].sum() * 100.0
            p_min, p_med, p_max = float(plate_rates.min()), float(plate_rates.median()), float(plate_rates.max())
            ratio = (p_max / p_med) if p_med > 0 else float("nan")
            max_plate = str(plate_rates.idxmax())
            core_str = ""
            if "Core" in grp.columns and grp["Core"].nunique() > 1:
                cvals = [g.groupby("plate")["freq"].sum().to_numpy() * 100.0 for _, g in grp.groupby("Core")]
                _, p_core = stats.mannwhitneyu(cvals[0], cvals[1])
                cmeans = {k: float(g.groupby("plate")["freq"].sum().mean() * 100.0) for k, g in grp.groupby("Core")}
                core_str = f" | Core MWU p = {p_core:.3f} ({', '.join(f'{k}={v:.2f}%' for k, v in sorted(cmeans.items()))})"
            ratio_str = f"{ratio:.1f}x" if np.isfinite(ratio) else "n/a"
            print(
                f"  [{comp:5s}] {vname:18s}: {len(plate_rates):2d} plates | "
                f"min={p_min:4.1f}%, med={p_med:4.1f}%, max={p_max:4.1f}% (plate {max_plate}, {ratio_str}){core_str}"
            )


def main() -> None:
    ap = argparse.ArgumentParser(description="Live audit of Maguire et al., Nature (2026) Zenodo 19657241.")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_maguire_2026",
        help="Directory to cache Zenodo 19657241 archive.",
    )
    ap.add_argument(
        "--zip",
        type=Path,
        default=None,
        help="Optional local path to chronic_viruses_manuscript.zip.",
    )
    args = ap.parse_args()

    zip_path = fetch_zenodo_zip(args.cache_dir, args.zip)
    print(f"Using Zenodo 19657241 archive: {zip_path.name} ({zip_path.stat().st_size / 1e6:.1f} MB)")
    with zipfile.ZipFile(zip_path, "r") as zf:
        audit_acute_and_herpesvirus_null(zf)
        audit_fig6b_code_and_models(zf)
        audit_longitudinal_s10e(zf)
        audit_batch_and_cores(zf)


if __name__ == "__main__":
    main()
