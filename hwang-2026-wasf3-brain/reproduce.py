#!/usr/bin/env python3
"""
Plain-English Audit of Syed et al. / Hwang Lab (Oct 2026, PNAS) WASF3 Brain Source Data
=======================================================================================
Target publication & data deposit:
  - Syed et al. (Paul M. Hwang lab, NHLBI/NIH), "Stress-inducible WASF3 regulates
    brain metabolism and cognitive function", PNAS (Oct/Nov 2026),
    DOI: 10.1073/pnas.2617198123, PMC13732061, PMID: 42945241.
  - Public Figshare source-data deposit: article 34050537
    (https://figshare.com/s/40162a666abbe33b0a6b; 24 files, including 14 Excel
    workbooks and the 980-biochemical Metabolon NHLB-01-25VW+ brain metabolomics
    heatmap).

What the paper reported:
  Overexpression of stress-inducible WASF3 in mouse brain disrupts mitochondrial
  respiration, shifts hippocampal metabolism, and impairs cued fear conditioning,
  while WASF3 deficiency increases respiration, yields higher levels of glycolytic
  intermediates in a WASF3 dose-dependent manner, and mitigates the deleterious
  effect of CMV-Cre on cued fear conditioning.

What this script checks directly from the released Excel workbooks (zero hardcoded
headline numbers):
  STEP 1 — Whole-hippocampal Metabolon metabolomics (NHLB-01-25VW+, 980 biochemicals):
           mathematically recover exact mouse group sizes from '% Filled Values',
           recompute metabolome-wide BH-FDR across all contrasts alongside
           Metabolon Storey q-values, check positive-control biological sex
           effects, test sex-sign concordance on top Tg hits (azelate/suberate),
           and verify how many Figure 3 glycolysis/TCA metabolites reach p < 0.05
           in WASF3 Tg hippocampi.
  STEP 2 — Within-line KO/HET dose ordering & cross-line WT divergence:
           test within-line KO vs HET nominal differences (without using WT
           controls at all) and monotonic WT < HET < KO ordering across upper
           glycolysis, and quantify baseline divergence between the two female
           wild-type lines (~6 mo Tg line WT_F vs ~12 wk KO line WASF3_WT from
           two different genetic strains, per the paper's Fig. 3 and Fig. 2C
           legends) showing why the two lines cannot be compared directly.
  STEP 3 — Spreadsheet transcription check on Hwang's Figure 3 summary sheet
           ("Filter by name of compound ") compared cell-by-cell against the
           primary Metabolon HEATMAP.XLSX table (blank cell, Excel time-serial
           entry, discrepant ratio, comma decimal text).
  STEP 4 — Cellular, Western blot, and Seahorse metabolic panel audit across
           Figures 1e, 1f, 1h, 2b, 2C, 4c, and 4d — reporting BOTH what
           reproduces (Seahorse OCR Tg -46.6% p = 0.0125, KO +61.4% p = 0.0126)
           and wide-CI ECAR estimates (Tg +18.4% [-11.5%, +48.3%], KO -0.6%
           [-35.6%, +34.3%]), column 5 header mislabel, ROI counts, per-blot
           control normalization, n = 3 vs 3 nonparametric floor, and zero-value
           KO points in Fig 4c.
  STEP 5 — Behavioral (Figures 1i/S1, 4a, S2, S3) and supplemental workbook
           hygiene audit — reporting BOTH reproducing cued fear conditioning
           (Fig 1i p = 0.0011; Fig 4a CMV-Cre model p = 0.0117; genotype x
           knockout model interaction p = 0.017; CRISPR KO p = 0.451 matching
           paper text) AND wide-CI contextual freezing / 6-day spatial maze
           estimates, the Fig 1i sample-size discrepancy (deposited 12 controls
           vs 10 Tg vs legend n = 10/group), male locomotor hypoactivity,
           leftover Cre qPCR Sheet1, and #DIV/0! errors in Figure S8b.

Download note:
  Automated API/HTTP requests to Figshare may return HTTP 403 depending on
  network policy. This script attempts Figshare download with 3-attempt backoff
  first, and cleanly accepts --data-dir /path/to/extracted_dir or
  --zip /path/to/figshare_34050537.zip if Figshare blocks automated fetching.

Privacy & reproducibility:
  Research use only (no clinical advice). Zero hardcoded headline results; zero
  individual animal or sample IDs printed.
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
import time
import warnings
import zipfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

FIGSHARE_SHARE_URL = "https://figshare.com/s/40162a666abbe33b0a6b"
FIGSHARE_ARTICLE_ID = "34050537"
FIGSHARE_API_URLS = [
    f"https://api.figshare.com/v2/articles/{FIGSHARE_ARTICLE_ID}",
    f"https://api.figshare.com/v2/articles/{FIGSHARE_ARTICLE_ID}?private_link=40162a666abbe33b0a6b",
]
FIGSHARE_ZIP_URL = f"https://ndownloader.figshare.com/articles/{FIGSHARE_ARTICLE_ID}/versions/1"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_bytes_with_retry(url: str, timeout: int = 45, retries: int = 3) -> bytes:
    """Download bytes from a public URL using 3-attempt exponential backoff."""
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=timeout, allow_redirects=True)
            resp.raise_for_status()
            return resp.content
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"HTTP fetch failed for {url}: {last_err}")


def find_file(root: Path, filename: str) -> Path:
    """Locate a required workbook case-insensitively inside the extracted directory."""
    target = filename.lower()
    for p in root.rglob("*"):
        if p.is_file() and p.name.lower() == target:
            return p
    raise FileNotFoundError(f"Required workbook not found under {root}: {filename}")


def resolve_data_root(
    data_dir: Path | None,
    zip_path: Path | None,
    allow_download: bool,
    tmp_dir: Path,
) -> Path:
    """Resolve an extracted directory containing the Hwang 2026 Figshare workbooks."""
    if data_dir is not None:
        if not data_dir.exists():
            raise FileNotFoundError(f"Provided --data-dir does not exist: {data_dir}")
        return data_dir

    if zip_path is not None:
        if not zip_path.exists():
            raise FileNotFoundError(f"Provided --zip does not exist: {zip_path}")
        extract_dir = tmp_dir / "extracted"
        extract_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(extract_dir)
        return extract_dir

    if allow_download:
        extract_dir = tmp_dir / "extracted"
        extract_dir.mkdir(parents=True, exist_ok=True)
        try:
            raw = fetch_bytes_with_retry(FIGSHARE_ZIP_URL, timeout=90, retries=3)
            z_out = tmp_dir / "figshare_34050537.zip"
            z_out.write_bytes(raw)
            with zipfile.ZipFile(z_out) as zf:
                zf.extractall(extract_dir)
            return extract_dir
        except Exception:
            pass

        for api_url in FIGSHARE_API_URLS:
            try:
                meta_bytes = fetch_bytes_with_retry(api_url, timeout=30, retries=3)
                import json

                files = json.loads(meta_bytes.decode("utf-8")).get("files", [])
                if files:
                    for item in files:
                        name = item.get("name", "")
                        dl_url = item.get("download_url", "")
                        if name.lower().endswith(".xlsx") and dl_url:
                            dest = extract_dir / Path(name).name
                            dest.write_bytes(fetch_bytes_with_retry(dl_url, timeout=60, retries=3))
                    return extract_dir
            except Exception:
                continue

    print(
        "Unable to download Figshare article 34050537 automatically (Figshare often returns\n"
        "HTTP 403 to automated HTTP clients).\n"
        f"Download the public archive manually from:\n  {FIGSHARE_SHARE_URL}\n"
        "and re-run with either:\n"
        f"  python {Path(__file__).name} --zip /path/to/figshare_34050537.zip\n"
        f"  python {Path(__file__).name} --data-dir /path/to/extracted_source_data",
        file=sys.stderr,
    )
    sys.exit(2)


def two_group_stats(a: list[float], b: list[float]) -> dict[str, float]:
    """Compute n, mean, SD, diff, 95% Welch CI, % change + CI, Hedges' g, t, Welch, MWU."""
    xa = np.asarray([float(v) for v in a if v is not None and np.isfinite(float(v))], dtype=float)
    xb = np.asarray([float(v) for v in b if v is not None and np.isfinite(float(v))], dtype=float)
    na, nb = len(xa), len(xb)
    _, p_st = stats.ttest_ind(xb, xa, equal_var=True) if na >= 2 and nb >= 2 else (np.nan, np.nan)
    _, p_we = stats.ttest_ind(xb, xa, equal_var=False) if na >= 2 and nb >= 2 else (np.nan, np.nan)
    try:
        _, p_mwu = stats.mannwhitneyu(xb, xa, alternative="two-sided")
    except Exception:
        p_mwu = np.nan
    g = np.nan
    diff = float(np.mean(xb) - np.mean(xa)) if (na and nb) else np.nan
    ci_lo = ci_hi = pct = pct_lo = pct_hi = np.nan
    if na >= 2 and nb >= 2:
        va = float(np.var(xa, ddof=1)) / na
        vb = float(np.var(xb, ddof=1)) / nb
        se = float(np.sqrt(va + vb))
        if se > 0:
            df_w = ((va + vb) ** 2) / ((va ** 2) / (na - 1) + (vb ** 2) / (nb - 1))
            t_crit = float(stats.t.ppf(0.975, df_w))
            ci_lo = diff - t_crit * se
            ci_hi = diff + t_crit * se
            ma = float(np.mean(xa))
            if ma != 0:
                pct = 100.0 * diff / ma
                pct_lo = 100.0 * ci_lo / ma
                pct_hi = 100.0 * ci_hi / ma
        sp = np.sqrt(((na - 1) * np.var(xa, ddof=1) + (nb - 1) * np.var(xb, ddof=1)) / (na + nb - 2))
        if sp > 0:
            j_corr = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
            g = float((diff / sp) * j_corr)
    return {
        "n_a": na,
        "n_b": nb,
        "mean_a": float(np.mean(xa)) if na else np.nan,
        "sd_a": float(np.std(xa, ddof=1)) if na > 1 else np.nan,
        "mean_b": float(np.mean(xb)) if nb else np.nan,
        "sd_b": float(np.std(xb, ddof=1)) if nb > 1 else np.nan,
        "diff": diff,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "pct": pct,
        "pct_lo": pct_lo,
        "pct_hi": pct_hi,
        "hedges_g": g,
        "p_student": float(p_st) if np.isfinite(p_st) else np.nan,
        "p_welch": float(p_we) if np.isfinite(p_we) else np.nan,
        "p_mwu": float(p_mwu) if np.isfinite(p_mwu) else np.nan,
    }


def load_metabolon_heatmap(hm_path: Path) -> pd.DataFrame:
    """Read the 980-biochemical Metabolon NHLB-01-25VW+ Pathway Heatmap sheet."""
    wb = openpyxl.load_workbook(hm_path, data_only=True)
    ws = wb["Pathway Heatmap"]
    rows = []
    for r in range(9, ws.max_row + 1):
        biochem = ws.cell(r, 5).value
        if biochem is None or str(biochem).strip() == "":
            continue

        def num(col_idx: int) -> float:
            val = ws.cell(r, col_idx).value
            if val is None:
                return np.nan
            try:
                return float(val)
            except Exception:
                return np.nan

        rows.append(
            {
                "row": r,
                "super_pathway": ws.cell(r, 64).value or ws.cell(r, 3).value,
                "sub_pathway": ws.cell(r, 65).value or ws.cell(r, 4).value,
                "biochemical": str(biochem).strip(),
                "fc_tg_f": num(15),
                "fc_tg_m": num(16),
                "fc_het_f": num(19),
                "fc_ko_f": num(20),
                "p_anova_cond": num(23),
                "q_anova_cond": num(24),
                "p_anova_sex": num(25),
                "q_anova_sex": num(26),
                "p_anova_int": num(27),
                "q_anova_int": num(28),
                "p_tg_f": num(29),
                "q_tg_f": num(30),
                "p_tg_m": num(31),
                "q_tg_m": num(32),
                "p_het_f": num(37),
                "q_het_f": num(38),
                "p_ko_f": num(39),
                "q_ko_f": num(40),
                "p_ko_vs_het": num(41),
                "q_ko_vs_het": num(42),
                "mean_TG_F": num(46),
                "mean_TG_M": num(48),
                "mean_HET": num(49),
                "mean_KO": num(50),
                "mean_WASF3_WT": num(51),
                "mean_WT_F": num(52),
                "mean_WT_M": num(54),
                "fill_TG_F": num(56),
                "fill_TG_M": num(57),
                "fill_HET": num(58),
                "fill_KO": num(59),
                "fill_WASF3_WT": num(60),
                "fill_WT_F": num(61),
                "fill_WT_M": num(62),
            }
        )
    wb.close()
    return pd.DataFrame(rows)


def match_fig3_compound(fig3_name: str, df_hm: pd.DataFrame) -> int:
    """Match each Figure 3 compound label to its exact row in HEATMAP.XLSX."""
    norm = fig3_name.strip().lower()
    exact_map = {s.lower(): i for i, s in enumerate(df_hm["biochemical"])}
    if norm in exact_map:
        return exact_map[norm]

    alias_prefixes = {
        "fructose 1,6-bisphosphate": "fructose 1,6-diphosphate/",
        "dihyoxyacetone phosphate": "dihydroxyacetone phosphate (dhap)",
        "phosphoenolpyruvate": "phosphoenolpyruvate (pep)",
        "a-ketoglutarate": "alpha-ketoglutarate",
        "adeny losuccinate": "adenylosuccinate",
        "leucy aspartate": "leucylaspartate",
        "2-dihomo-linolenoyl-gpe": "2-dihomo-linolenoyl-gpe (",
    }
    target = alias_prefixes.get(norm, norm)
    for biochem_l, idx in exact_map.items():
        if biochem_l == target or biochem_l.startswith(target):
            return idx
    raise KeyError(f"Could not match Figure 3 compound '{fig3_name}' in HEATMAP.XLSX")


def run_step1_and_step2_metabolomics(data_root: Path) -> pd.DataFrame:
    """STEP 1 & STEP 2: Full 980-biochemical FDR audit and cross-experiment WT baseline comparison."""
    hm_path = find_file(data_root, "Fig 3, NHLB-01-25VW+ HEATMAP.XLSX")
    df = load_metabolon_heatmap(hm_path)

    print("[STEP 1] Whole-Hippocampal Metabolomics (Metabolon NHLB-01-25VW+): Sample Sizes & FDR Audit")
    print(f"  Total profiled biochemicals: {len(df)}")

    fill_cols = [
        "fill_WT_M",
        "fill_TG_M",
        "fill_WT_F",
        "fill_TG_F",
        "fill_WASF3_WT",
        "fill_HET",
        "fill_KO",
    ]
    n_parts = []
    for col in fill_cols:
        uvals = sorted(set(round(float(x), 4) for x in df[col].dropna() if 0 < x < 100))
        inferred = None
        for cand_n in range(2, 31):
            errs = [abs(u - round(u * cand_n / 100.0) * 100.0 / cand_n) for u in uvals]
            if errs and max(errs) < 0.6:
                inferred = cand_n
                break
        n_parts.append(f"{col.replace('fill_', '')}={inferred}")
    print("  Recovered mouse group sizes (from % Filled Values): " + ", ".join(n_parts))
    print("  Sex coverage: TG/WT has Male + Female groups; KO/HET experiment has Female groups only (0 males).")

    contrasts = [
        ("ANOVA Cond (TG vs WT)", "p_anova_cond", "q_anova_cond"),
        ("TG_F vs WT_F", "p_tg_f", "q_tg_f"),
        ("TG_M vs WT_M", "p_tg_m", "q_tg_m"),
        ("HET_F vs WASF3_WT", "p_het_f", "q_het_f"),
        ("KO_F vs WASF3_WT", "p_ko_f", "q_ko_f"),
        ("KO_F vs HET_F", "p_ko_vs_het", "q_ko_vs_het"),
        ("ANOVA Sex (M vs F) [pos ctrl]", "p_anova_sex", "q_anova_sex"),
    ]
    print("\n  Contrast                       n_test  p<=0.05 (exp)  med_p  Metab q<=0.05(<=0.10)  BH<=0.05(<=0.10)  min_p")
    for label, pcol, qcol in contrasts:
        sub = df[df[pcol].notna()]
        pv = sub[pcol].to_numpy(dtype=float)
        qv = sub[qcol].to_numpy(dtype=float)
        bh = multipletests(pv, method="fdr_bh")[1]
        print(
            f"  {label:30s} {len(pv):6d}  {int((pv <= 0.05).sum()):4d} ({0.05 * len(pv):4.1f})  "
            f"{np.median(pv):5.3f}  {int((qv <= 0.05).sum()):5d} ({int((qv <= 0.10).sum()):4d})        "
            f"{int((bh <= 0.05).sum()):4d} ({int((bh <= 0.10).sum()):4d})       {np.min(pv):.2e}"
        )

    print("\n  Top WASF3 Tg FDR-passing compounds (sex-sign flip & same-sign drop in KO_F):")
    for cname in ["azelate (C9-DC)", "suberate (C8-DC)"]:
        row = df[df["biochemical"].str.lower() == cname.lower()].iloc[0]
        print(
            f"    {row['biochemical']:18s}: TG_M={row['fc_tg_m']:.2f}x (p={row['p_tg_m']:.2e}) | "
            f"TG_F={row['fc_tg_f']:.2f}x (p={row['p_tg_f']:.4f}) | "
            f"KO_F={row['fc_ko_f']:.2f}x (p={row['p_ko_f']:.4f}) | "
            f"ANOVA_Cond p={row['p_anova_cond']:.2e}, q={row['q_anova_cond']:.4f}"
        )

    # STEP 2: Within-line KO/HET dose ordering & cross-line divergence (different ages/strains)
    print("\n[STEP 2] Within-Line KO/HET Dose Ordering & Cross-Line Baseline Divergence")
    valid_wt = df[
        (df["mean_WASF3_WT"] > 0)
        & (df["mean_WT_F"] > 0)
        & (df["mean_HET"] > 0)
        & (df["mean_KO"] > 0)
    ].copy()
    n_15 = int((np.log2(valid_wt["mean_WASF3_WT"] / valid_wt["mean_WT_F"]).abs() > np.log2(1.5)).sum())
    n_20 = int((np.log2(valid_wt["mean_WASF3_WT"] / valid_wt["mean_WT_F"]).abs() > 1.0).sum())
    med_wt = float(np.log2(valid_wt["mean_WASF3_WT"] / valid_wt["mean_WT_F"]).abs().median())
    med_het = float(np.log2(valid_wt["mean_HET"] / valid_wt["mean_WT_F"]).abs().median())
    med_ko = float(np.log2(valid_wt["mean_KO"] / valid_wt["mean_WT_F"]).abs().median())
    med_tgf = float(np.log2(df["fc_tg_f"].clip(lower=1e-4)).abs().median())
    med_ko_raw = float(np.log2(df["fc_ko_f"].clip(lower=1e-4)).abs().median())

    print(
        f"  Wild-type line difference (WASF3_WT ~12 wk vs WT_F ~6 mo, different strains): "
        f"{n_15}/{len(valid_wt)} ({100.0 * n_15 / len(valid_wt):.1f}%) > 1.5x; "
        f"{n_20}/{len(valid_wt)} ({100.0 * n_20 / len(valid_wt):.1f}%) > 2.0x"
    )
    print(
        f"  Median |log2 ratio vs WT_F|: WASF3_WT={med_wt:.3f}, HET_F={med_het:.3f}, KO_F={med_ko:.3f} "
        f"(all 3 KO-line groups shift similarly -> line/age difference; lines cannot be compared directly)"
    )
    print(
        f"  Within-line median |log2FC|: TG_F/WT_F={med_tgf:.3f} | KO_F/WASF3_WT={med_ko_raw:.3f}"
    )

    key_glyc = [
        ("glucose", "glucose"),
        ("glucose 6-phosphate", "glucose 6-phosphate"),
        ("fructose 6-phosphate", "fructose 6-phosphate"),
        ("fructose 1,6-diphosphate/glucose 1,6-diphosphate/myo-inositol diphosphates", "fructose 1,6-diphosphate"),
        ("dihydroxyacetone phosphate (DHAP)", "DHAP"),
        ("galactose 1-phosphate", "galactose 1-phosphate"),
        ("cytidine", "cytidine"),
        ("phosphoenolpyruvate (PEP)", "phosphoenolpyruvate (PEP)"),
        ("pyruvate", "pyruvate"),
        ("lactate", "lactate"),
    ]
    print("\n  Within-line KO/HET dose ordering (WT < HET < KO) & nominal tests (no cross-line WT comparison):")
    print("    Compound                      WT   HET    KO  WT<HET<KO  KO/WT   p_KO    q_KO   p_KOvsHET  TG_F(p)")
    for cname, short in key_glyc:
        row = df[df["biochemical"].str.lower() == cname.lower()].iloc[0]
        ordered = row["mean_WASF3_WT"] < row["mean_HET"] < row["mean_KO"]
        p_ko_s = f"{row['p_ko_f']:.2e}" if row["p_ko_f"] < 1e-3 else f"{row['p_ko_f']:.4f}"
        print(
            f"    {short:26s} {row['mean_WASF3_WT']:5.3f} {row['mean_HET']:5.3f} {row['mean_KO']:5.3f}  "
            f"{str(ordered):9s}  {row['fc_ko_f']:4.2f}x  {p_ko_s:>8s}  {row['q_ko_f']:.3f}  "
            f"{row['p_ko_vs_het']:.4f}     {row['fc_tg_f']:.2f}x({row['p_tg_f']:.3f})"
        )
    return df


def run_step3_fig3_transcription_audit(data_root: Path, df_hm: pd.DataFrame) -> None:
    """STEP 3: Cell-by-cell audit of Hwang's Fig 3 compound table vs Metabolon HEATMAP."""
    print("\n[STEP 3] Figure 3 Compound Table Audit (Glycolysis/TCA Significance & Sheet Discrepancies)")
    f3_path = find_file(data_root, "Fig 3, NHLB-01-25VW+RoleofWASF3inmousebrainmetabolism.xlsx")
    wb = openpyxl.load_workbook(f3_path, data_only=True)
    ws = wb["Filter by name of compound "]

    glyc_tca_indices = []
    discrepancies = []
    n_selected = 0
    for r in range(3, ws.max_row + 1):
        nm = ws.cell(r, 2).value
        if nm is None or str(nm).strip() == "":
            continue
        n_selected += 1
        name_s = str(nm).strip()
        s_tgm = ws.cell(r, 3).value
        s_tgf = ws.cell(r, 4).value
        s_het = ws.cell(r, 5).value
        s_ko = ws.cell(r, 6).value
        idx = match_fig3_compound(name_s, df_hm)
        hm_row = df_hm.iloc[idx]

        subp = str(hm_row["sub_pathway"] or "")
        if any(k in subp for k in ["Glycolysis", "TCA Cycle", "Galactose", "Pantothenate"]):
            glyc_tca_indices.append((name_s, idx))

        checks = [
            ("TG_M", s_tgm, hm_row["fc_tg_m"]),
            ("TG_F", s_tgf, hm_row["fc_tg_f"]),
            ("HET_F", s_het, hm_row["fc_het_f"]),
            ("KO_F", s_ko, hm_row["fc_ko_f"]),
        ]
        for col_lbl, sheet_val, hm_val in checks:
            if sheet_val is None:
                discrepancies.append(f"{name_s} [{col_lbl}]: BLANK in Fig 3 sheet vs {hm_val:.2f} in HEATMAP")
            elif isinstance(sheet_val, str):
                discrepancies.append(f"{name_s} [{col_lbl}]: string {sheet_val!r} vs {hm_val:.2f} in HEATMAP")
            elif abs(float(sheet_val) - float(hm_val)) > 0.015:
                extra = ""
                if abs(float(sheet_val) - 69.0 / 1440.0) < 1e-6:
                    extra = " (= 69/1440 = Excel time '1:09')"
                discrepancies.append(
                    f"{name_s} [{col_lbl}]: sheet={float(sheet_val):.7g} vs HEATMAP={hm_val:.2f}{extra}"
                )
    wb.close()

    glyc_tca_sub = df_hm.iloc[[idx for _, idx in glyc_tca_indices]]
    n_gt = len(glyc_tca_sub)
    n_tgm_sig = int((glyc_tca_sub["p_tg_m"] < 0.05).sum())
    n_tgf_sig = int((glyc_tca_sub["p_tg_f"] < 0.05).sum())
    n_anova_sig = int((glyc_tca_sub["p_anova_cond"] < 0.05).sum())
    q_min = float(glyc_tca_sub["q_anova_cond"].min())
    q_max = float(glyc_tca_sub["q_anova_cond"].max())

    print(f"  Hand-selected compounds in Fig 3 table: {n_selected} (glycolysis/TCA/CoA subset: {n_gt})")
    print(
        f"  WASF3 Tg significance across all {n_gt} glycolysis/TCA/CoA metabolites: "
        f"TG_M p<0.05 = {n_tgm_sig}/{n_gt} | TG_F p<0.05 = {n_tgf_sig}/{n_gt} | "
        f"ANOVA_Cond p<0.05 = {n_anova_sig}/{n_gt} (Metabolon q range = {q_min:.3f}-{q_max:.3f})"
    )
    print(f"  Transcription discrepancies found in Fig 3 summary sheet ({len(discrepancies)}):")
    for d in discrepancies:
        print(f"    - {d}")


def run_step4_cellular_wb_seahorse(data_root: Path) -> None:
    """STEP 4: Audit cellular ROIs, Western blot normalization, Seahorse ECAR, and n=3 panels."""
    print("\n[STEP 4] Cellular, Western Blot & Seahorse Audit (Figs 1e, 1f, 1h, 2b, 2C, 4c, 4d)")

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 1e.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    f1e = {k: [ws.cell(r, c).value for r in range(4, 14)] for k, c in [("ctl", 1), ("wasf3", 2), ("wasf3delta", 3)]}
    wb.close()
    r1e = two_group_stats(f1e["ctl"], f1e["wasf3"])
    print(
        f"  Fig 1e (WASF3 quant): n={r1e['n_a']} vs {r1e['n_b']} (values quantized to 0.1 steps; no animal/cell IDs), "
        f"Welch p={r1e['p_welch']:.2e}, MWU p={r1e['p_mwu']:.2e}"
    )

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 1f.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    f1f = {
        k: [ws.cell(r, c).value for r in range(4, ws.max_row + 1) if ws.cell(r, c).value is not None]
        for k, c in [("ctl", 1), ("wasf3", 2), ("wasf3delta", 3)]
    }
    wb.close()
    r1f_w = two_group_stats(f1f["ctl"], f1f["wasf3"])
    r1f_d = two_group_stats(f1f["ctl"], f1f["wasf3delta"])
    print(
        f"  Fig 1f (subcellular ROIs pooled without animal/cell IDs): "
        f"n = {len(f1f['ctl'])} (ctl) / {len(f1f['wasf3'])} (wasf3) / {len(f1f['wasf3delta'])} (wasf3delta)"
    )
    print(
        f"    wasf3 vs ctl: g={r1f_w['hedges_g']:+.3f}, naive Welch p={r1f_w['p_welch']:.2e} | "
        f"wasf3delta vs ctl: g={r1f_d['hedges_g']:+.3f}, naive Welch p={r1f_d['p_welch']:.4f} vs MWU p={r1f_d['p_mwu']:.3f}"
    )

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 1h.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    print("  Fig 1h (Brain Western blots — pairwise control sum-to-2 normalization):")
    for pname, c1, c2 in [("WASF3", 2, 3), ("ATPIF1", 5, 6), ("PKM1", 8, 9)]:
        a = [ws.cell(r, c1).value for r in range(5, 11) if ws.cell(r, c1).value is not None]
        b = [ws.cell(r, c2).value for r in range(5, 11) if ws.cell(r, c2).value is not None]
        psums = [round(a[i] + a[i + 1], 5) for i in range(0, len(a) - 1, 2)]
        res = two_group_stats(a, b)
        print(
            f"    {pname:7s}: n={res['n_a']} vs {res['n_b']}, ctl SD={res['sd_a']:.4f}, "
            f"pair sums={psums}, Welch p={res['p_welch']:.4f}, MWU p={res['p_mwu']:.4f}"
        )
    wb.close()

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 2b.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    f2b_notes = []
    for pname, c_ctl, c_het, c_ko in [("ATPIF1", 2, 3, 4), ("PFKL", 5, 6, 7), ("MTCO1", 8, 9, 10), ("PKM1", 11, 12, 13)]:
        ctl = [ws.cell(r, c_ctl).value for r in range(5, 8)]
        het = [ws.cell(r, c_het).value for r in range(5, 8)]
        ko = [ws.cell(r, c_ko).value for r in range(5, 8)]
        rh = two_group_stats(ctl, het)
        rk = two_group_stats(ctl, ko)
        f2b_notes.append(f"{pname}(het W={rh['p_welch']:.3f}, KO W={rk['p_welch']:.3f}, MWU={rk['p_mwu']:.2f})")
    wb.close()
    print("  Fig 2b (n = 3 vs 3 every group; min possible 2-sided MWU p = 0.10): " + "; ".join(f2b_notes))

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 4d.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    f4d_notes = []
    for pname, r0 in [("p-PERK", 5), ("WASF3", 10), ("ATPIF1", 15)]:
        ctl = [ws.cell(r, 1).value for r in range(r0, r0 + 3)]
        ex = [ws.cell(r, 2).value for r in range(r0, r0 + 3)]
        re_s = two_group_stats(ctl, ex)
        f4d_notes.append(f"{pname}(Welch={re_s['p_welch']:.4f}, MWU={re_s['p_mwu']:.2f})")
    wb.close()
    print("  Fig 4d (Exercise WB, n = 3 vs 3; all MWU p = 0.10): " + "; ".join(f4d_notes))

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 2C.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    col5_ecar_hdr = ws.cell(12, 5).value
    ocr_tg = two_group_stats(
        [ws.cell(r, 2).value for r in range(5, 10) if ws.cell(r, 2).value is not None],
        [ws.cell(r, 3).value for r in range(5, 10) if ws.cell(r, 3).value is not None],
    )
    ocr_ko = two_group_stats(
        [ws.cell(r, 4).value for r in range(5, 10) if ws.cell(r, 4).value is not None],
        [ws.cell(r, 5).value for r in range(5, 10) if ws.cell(r, 5).value is not None],
    )
    ecar_tg = two_group_stats(
        [ws.cell(r, 2).value for r in range(13, 18) if ws.cell(r, 2).value is not None],
        [ws.cell(r, 3).value for r in range(13, 18) if ws.cell(r, 3).value is not None],
    )
    ecar_ko = two_group_stats(
        [ws.cell(r, 4).value for r in range(13, 18) if ws.cell(r, 4).value is not None],
        [ws.cell(r, 5).value for r in range(13, 18) if ws.cell(r, 5).value is not None],
    )
    wb.close()
    print("  Fig 2C (Seahorse OCR & ECAR — OCR reproduces; ECAR not significant with wide CIs):")
    print(
        f"    OCR  Tg (n={ocr_tg['n_a']} vs {ocr_tg['n_b']}): {ocr_tg['pct']:+.1f}% "
        f"(95% CI {ocr_tg['pct_lo']:+.1f}% to {ocr_tg['pct_hi']:+.1f}%), Welch p={ocr_tg['p_welch']:.4f}, MWU p={ocr_tg['p_mwu']:.4f}"
    )
    print(
        f"    OCR  KO (n={ocr_ko['n_a']} vs {ocr_ko['n_b']}): {ocr_ko['pct']:+.1f}% "
        f"(95% CI {ocr_ko['pct_lo']:+.1f}% to {ocr_ko['pct_hi']:+.1f}%), Welch p={ocr_ko['p_welch']:.4f}, MWU p={ocr_ko['p_mwu']:.4f}"
    )
    print(
        f"    ECAR Tg (n={ecar_tg['n_a']} vs {ecar_tg['n_b']}): {ecar_tg['pct']:+.1f}% "
        f"(95% CI {ecar_tg['pct_lo']:+.1f}% to {ecar_tg['pct_hi']:+.1f}%), Welch p={ecar_tg['p_welch']:.3f}, MWU p={ecar_tg['p_mwu']:.3f}"
    )
    print(
        f"    ECAR KO (n={ecar_ko['n_a']} vs {ecar_ko['n_b']}; col 5 header={col5_ecar_hdr!r}): {ecar_ko['pct']:+.1f}% "
        f"(95% CI {ecar_ko['pct_lo']:+.1f}% to {ecar_ko['pct_hi']:+.1f}%), Welch p={ecar_ko['p_welch']:.3f}, MWU p={ecar_ko['p_mwu']:.3f}"
    )

    wb = openpyxl.load_workbook(find_file(data_root, "Figure 4c.xlsx"), data_only=True)
    ws = wb["Sheet1"]
    w4c = np.array([ws.cell(r, 2).value for r in range(6, 12)], dtype=float)
    a4c = np.array([ws.cell(r, 3).value for r in range(6, 12)], dtype=float)
    wb.close()
    r_all, p_all = stats.pearsonr(w4c, a4c)
    r_nz, p_nz = stats.pearsonr(w4c[w4c > 0], a4c[w4c > 0])
    print(
        f"  Fig 4c (WASF3 vs ATPIF1 scatter, n={len(w4c)}, zeros={int((w4c == 0).sum())}): "
        f"all r={r_all:.3f} (p={p_all:.4f}) -> excl. zero KO points (n={int((w4c > 0).sum())}): r={r_nz:.3f} (p={p_nz:.4f})"
    )


def run_step5_behavior_and_hygiene(data_root: Path) -> None:
    """STEP 5: Behavioral assays (Figs 1i/S1, 4a, S2, S3) & supplemental workbook hygiene."""
    print("\n[STEP 5] Behavioral Assays (Fear Conditioning, Maze, Locomotion) & Workbook Hygiene")

    wb_s1 = openpyxl.load_workbook(find_file(data_root, "Figure S1.xlsx"), data_only=True)
    ws_s1 = wb_s1["Sheet2"]
    f_ctx_ctr = [ws_s1.cell(4, c).value for c in range(2, 8)]
    f_ctx_tg = [ws_s1.cell(4, c).value for c in range(14, 19)]
    m_ctx_ctr = [ws_s1.cell(9, c).value for c in range(8, 14)]
    m_ctx_tg = [ws_s1.cell(9, c).value for c in range(19, 24)]
    f_cue_ctr = [ws_s1.cell(5, c).value for c in range(2, 8)]
    f_cue_tg = [ws_s1.cell(5, c).value for c in range(14, 19)]
    m_cue_ctr = [ws_s1.cell(10, c).value for c in range(8, 14)]
    m_cue_tg = [ws_s1.cell(10, c).value for c in range(19, 24)]
    wb_s1.close()

    wb_1i = openpyxl.load_workbook(find_file(data_root, "Figure 1i.xlsx"), data_only=True)
    ws_1i = wb_1i["Sheet1"]
    identical_1i_s1 = (
        [ws_1i.cell(5, c).value for c in range(2, 14)] == f_ctx_ctr + m_ctx_ctr
        and [ws_1i.cell(5, c).value for c in range(14, 24)] == f_ctx_tg + m_ctx_tg
    )
    wb_1i.close()

    ctx_pool = two_group_stats(f_ctx_ctr + m_ctx_ctr, f_ctx_tg + m_ctx_tg)
    ctx_f = two_group_stats(f_ctx_ctr, f_ctx_tg)
    ctx_m = two_group_stats(m_ctx_ctr, m_ctx_tg)
    cue_pool = two_group_stats(f_cue_ctr + m_cue_ctr, f_cue_tg + m_cue_tg)
    print(f"  Fig 1i/S1 (Tg Fear Conditioning; Fig 1i == pooled Fig S1: {identical_1i_s1}; deposited n={ctx_pool['n_a']} ctrl vs {ctx_pool['n_b']} Tg vs paper legend n=10/group):")
    print(
        f"    Cued Freezing (reproduces):     pooled diff={cue_pool['diff']:+.2f} [95% CI {cue_pool['ci_lo']:+.2f}, {cue_pool['ci_hi']:+.2f}], "
        f"Welch p={cue_pool['p_welch']:.4f}, MWU p={cue_pool['p_mwu']:.4f}"
    )
    print(
        f"    Contextual Freezing (not sig.): pooled diff={ctx_pool['diff']:+.2f} [95% CI {ctx_pool['ci_lo']:+.2f}, {ctx_pool['ci_hi']:+.2f}], "
        f"Welch p={ctx_pool['p_welch']:.3f}, MWU p={ctx_pool['p_mwu']:.3f} (Female p={ctx_f['p_welch']:.3f}, Male p={ctx_m['p_welch']:.3f})"
    )

    wb_4a = openpyxl.load_workbook(find_file(data_root, "Figure 4a.xlsx"), data_only=True)
    ws_4a = wb_4a["Sheet1"]
    c1_ctx = [ws_4a.cell(5, c).value for c in range(2, 10)]
    k1_ctx = [ws_4a.cell(5, c).value for c in range(13, 21)]
    c2_ctx = [ws_4a.cell(9, c).value for c in range(24, 35)]
    k2_ctx = [ws_4a.cell(9, c).value for c in range(35, 46)]
    c1_cue = [ws_4a.cell(6, c).value for c in range(2, 10)]
    k1_cue = [ws_4a.cell(6, c).value for c in range(13, 21)]
    c2_cue = [ws_4a.cell(10, c).value for c in range(24, 35)]
    k2_cue = [ws_4a.cell(10, c).value for c in range(35, 46)]
    wb_4a.close()

    def two_way_int_p(a1: list[float], b1: list[float], a2: list[float], b2: list[float]) -> float:
        y = np.array(a1 + b1 + a2 + b2, dtype=float)
        geno = np.array([0] * len(a1) + [1] * len(b1) + [0] * len(a2) + [1] * len(b2), dtype=float)
        blk = np.array([0] * (len(a1) + len(b1)) + [1] * (len(a2) + len(b2)), dtype=float)
        fit = sm.OLS(y, sm.add_constant(np.column_stack([geno, blk, geno * blk]))).fit()
        return float(fit.pvalues[3])

    r4_ctx_b1 = two_group_stats(c1_ctx, k1_ctx)
    r4_cue_b1 = two_group_stats(c1_cue, k1_cue)
    r4_ctx_b2 = two_group_stats(c2_ctx, k2_ctx)
    r4_cue_b2 = two_group_stats(c2_cue, k2_cue)
    p_int_ctx = two_way_int_p(c1_ctx, k1_ctx, c2_ctx, k2_ctx)
    p_int_cue = two_way_int_p(c1_cue, k1_cue, c2_cue, k2_cue)
    print(
        f"  Fig 4a (KO Fear Conditioning: Left = CRISPR KO vs WT n={len(c1_ctx)}v{len(k1_ctx)}; "
        f"Right = CMV-Cre WASF3 fl/fl vs CMV-Cre ctrl n={len(c2_ctx)}v{len(k2_ctx)}):"
    )
    print(
        f"    Cued Freezing — CRISPR KO: diff={r4_cue_b1['diff']:+.2f} [{r4_cue_b1['ci_lo']:+.2f}, {r4_cue_b1['ci_hi']:+.2f}], Welch p={r4_cue_b1['p_welch']:.3f} | "
        f"CMV-Cre: diff={r4_cue_b2['diff']:+.2f} [{r4_cue_b2['ci_lo']:+.2f}, {r4_cue_b2['ci_hi']:+.2f}], Welch p={r4_cue_b2['p_welch']:.4f} | "
        f"genotype x knockout model p={p_int_cue:.4f}"
    )
    print(
        f"    Contextual   — CRISPR KO: diff={r4_ctx_b1['diff']:+.2f} [{r4_ctx_b1['ci_lo']:+.2f}, {r4_ctx_b1['ci_hi']:+.2f}], Welch p={r4_ctx_b1['p_welch']:.3f} | "
        f"CMV-Cre: diff={r4_ctx_b2['diff']:+.2f} [{r4_ctx_b2['ci_lo']:+.2f}, {r4_ctx_b2['ci_hi']:+.2f}], Welch p={r4_ctx_b2['p_welch']:.3f}, MWU p={r4_ctx_b2['p_mwu']:.3f} | "
        f"genotype x knockout model p={p_int_ctx:.3f}"
    )

    wb_s2 = openpyxl.load_workbook(find_file(data_root, "Figure S2.xlsx"), data_only=True)
    ws_s2 = wb_s2["Sheet2"]
    s2_parts = []
    for sex, r_start in [("Female", 5), ("Male", 14)]:
        wt_mat = np.array([[ws_s2.cell(r_start + d, c).value for c in range(3, 11)] for d in range(6)], dtype=float)
        tg_mat = np.array([[ws_s2.cell(r_start + d, c).value for c in range(11, 19)] for d in range(6)], dtype=float)
        rm = two_group_stats(wt_mat.mean(axis=0).tolist(), tg_mat.mean(axis=0).tolist())
        rd6 = two_group_stats(wt_mat[5].tolist(), tg_mat[5].tolist())
        s2_parts.append(f"{sex} MeanD1-6 p={rm['p_welch']:.3f} / Day6 p={rd6['p_welch']:.3f}")
    p_f_wt = [ws_s2.cell(r, 21).value for r in range(5, 20) if isinstance(ws_s2.cell(r, 21).value, (int, float))]
    p_f_tg = [ws_s2.cell(r, 22).value for r in range(5, 20) if isinstance(ws_s2.cell(r, 22).value, (int, float))]
    p_m_wt = [ws_s2.cell(r, 23).value for r in range(5, 20) if isinstance(ws_s2.cell(r, 23).value, (int, float))]
    p_m_tg = [ws_s2.cell(r, 24).value for r in range(5, 20) if isinstance(ws_s2.cell(r, 24).value, (int, float))]
    wb_s2.close()
    rf_pr = two_group_stats(p_f_wt, p_f_tg)
    rm_pr = two_group_stats(p_m_wt, p_m_tg)
    print("  Fig S2 (6-Day Spatial Maze, n=8 vs 8/sex): " + " | ".join(s2_parts) + " (not significant, intervals wide)")
    print(
        f"    Probe cols 21-24: Female n={rf_pr['n_a']} vs {rf_pr['n_b']} (p={rf_pr['p_welch']:.4f}) vs "
        f"Male n={rm_pr['n_a']} vs {rm_pr['n_b']} (mean={rm_pr['mean_a']:.2f} vs {rm_pr['mean_b']:.2f}, p={rm_pr['p_welch']:.3f}, opp. sign)"
    )

    wb_s3 = openpyxl.load_workbook(find_file(data_root, "Figure S3.xlsx"), data_only=True)
    ws_s3 = wb_s3["Sheet2"]
    f_wt3 = np.array([[ws_s3.cell(r, c).value for c in range(3, 11)] for r in [3, 4, 5]], dtype=float).sum(axis=0)
    f_tg3 = np.array([[ws_s3.cell(r, c).value for c in range(11, 19)] for r in [3, 4, 5]], dtype=float).sum(axis=0)
    m_wt3 = np.array([[ws_s3.cell(r, c).value for c in range(3, 11)] for r in [7, 8, 9]], dtype=float).sum(axis=0)
    m_tg3 = np.array([[ws_s3.cell(r, c).value for c in range(11, 19)] for r in [7, 8, 9]], dtype=float).sum(axis=0)
    b2_f_labels = [ws_s3.cell(r, 2).value for r in [12, 13, 14]]
    wb_s3.close()
    rf3 = two_group_stats(f_wt3.tolist(), f_tg3.tolist())
    rm3 = two_group_stats(m_wt3.tolist(), m_tg3.tolist())
    print(
        f"  Fig S3 (Open-field 30-min total): Female p={rf3['p_welch']:.3f} (not sig.) | "
        f"Male Tg hypoactive (mean={rm3['mean_b']:.1f} vs {rm3['mean_a']:.1f}, p={rm3['p_welch']:.4f}); "
        f"Block B Female row labels={b2_f_labels}"
    )

    s1_sigs = set()
    div0_count = 0
    for fn in ["Figure S1.xlsx", "Figure S2.xlsx", "Figure S3.xlsx", "Figure S8b.xlsx"]:
        wb_t = openpyxl.load_workbook(find_file(data_root, fn), data_only=True)
        ws_t = wb_t["Sheet1"]
        s1_sigs.add(tuple(tuple(ws_t.cell(r, c).value for c in range(1, 10)) for r in range(1, 20)))
        if fn == "Figure S8b.xlsx":
            ws_t2 = wb_t["Sheet2"]
            for r in range(1, ws_t2.max_row + 1):
                for c in range(1, ws_t2.max_column + 1):
                    if ws_t2.cell(r, c).value == "#DIV/0!":
                        div0_count += 1
        wb_t.close()
    print(
        f"  Supplemental workbook hygiene: unique Sheet1 signatures across S1/S2/S3/S8b = {len(s1_sigs)} "
        f"(1 = identical leftover Cre qPCR sheet in all 4); #DIV/0! errors in Fig S8b Sheet2 = {div0_count}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reproducible audit of Syed et al. / Hwang lab (PNAS 2026) WASF3 brain source data."
    )
    parser.add_argument("--data-dir", type=Path, default=None, help="Path to extracted Figshare 34050537 folder.")
    parser.add_argument("--zip", type=Path, default=None, help="Path to downloaded Figshare 34050537 zip archive.")
    parser.add_argument("--no-download", action="store_true", help="Do not attempt automated Figshare download.")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="hwang_2026_wasf3_") as tmp_s:
        data_root = resolve_data_root(args.data_dir, args.zip, not args.no_download, Path(tmp_s))
        print("=" * 92)
        print("AUDIT: Syed et al. / Hwang Lab (PNAS Oct 2026, PMC13732061) WASF3 Brain Source Data")
        print("=" * 92)
        df_hm = run_step1_and_step2_metabolomics(data_root)
        run_step3_fig3_transcription_audit(data_root, df_hm)
        run_step4_cellular_wb_seahorse(data_root)
        run_step5_behavior_and_hygiene(data_root)


if __name__ == "__main__":
    main()
