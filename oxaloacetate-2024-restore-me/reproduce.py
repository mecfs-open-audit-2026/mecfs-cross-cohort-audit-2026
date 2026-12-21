#!/usr/bin/env python3
"""
Plain-English Audit of the RESTORE ME & REGAIN Oxaloacetate RCTs
================================================================
Target papers:
  - RESTORE ME (ME/CFS): Cash et al., Frontiers in Neurology (2024),
    DOI: 10.3389/fneur.2024.1483876 (PMC11632837, NCT05273372)
  - REGAIN (Long COVID): Vernon et al., Frontiers in Neuroscience (2025),
    DOI: 10.3389/fnins.2025.1627462 (PMC12313680, NCT05840237)

What the paper claimed:
  High-dose oxaloacetate improved ME/CFS fatigue relative to placebo, citing a
  p = 0.057 trend, an "intergroup p = 0.0039" shift to normal fatigue, and a
  Day-90 responder difference (p = 0.0441).

What this script fetches (public endpoints only; ~2 seconds total):
  1. ClinicalTrials.gov v2 API (NCT05273372 & NCT05840237): pre-registered
     primary and secondary endpoints (0–33 Likert CFQ, PGIC, wearable UP-time).
  2. Harvard Dataverse (doi:10.7910/DVN/KBCE6H): the authors' deposited Excel
     workbook (both raw formulas and cached numeric values) plus file manifest
     of the 3 CRO SAS shift/responder TFL printouts.
  3. NCBI PMC / EuropePMC open-access full-text XMLs for both RCTs.

What each step tests:
  STEP 1 — Retrieve pre-registered outcomes from ClinicalTrials.gov v2 to check
           for unreported outcome switching.
  STEP 2 — Inspect every embedded Excel T.TEST formula (data_only=False): in
           Excel, T.TEST(range1, range2, tails, type) uses tails=1 for a
           one-tailed test (halving p-values) and tails=2 for two-tailed.
  STEP 3 — Recompute proper two-tailed Student, Welch, Mann-Whitney, and
           baseline-adjusted ANCOVA tests on both Completers and ITT/LOCF sheets,
           plus the baseline-fatigued subset (Base >= 4) to test the floor effect.
  STEP 4 — Reconcile dropouts between All Patient vs Completers sheets (finding
           3 recovered Control dropouts with Final = 0) and verify exact within-arm
           McNemar vs between-arm Fisher tests on the deposited CRO SAS printouts.
  STEP 5 — Verify wording and published primary-outcome rows directly from the
           open-access XMLs of RESTORE ME and its sister Long COVID RCT REGAIN.

Privacy & reproducibility:
  Never prints individual Dataverse Record IDs or subject-level rows — reports
  aggregate counts, workbook formulas, and summary statistics only.
"""

from __future__ import annotations

import argparse
import json
import re
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
import statsmodels.formula.api as smf

DATAVERSE_API = (
    "https://dataverse.harvard.edu/api/datasets/:persistentId/"
    "?persistentId=doi:10.7910/DVN/KBCE6H"
)
DATAVERSE_FILE_URL = "https://dataverse.harvard.edu/api/access/datafile/{file_id}"
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/{nct_id}"
PMC_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
]
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(url: str, dest: Path, timeout: int = 30) -> Path:
    """Download a public API/file response once into dest."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(url, headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def fetch_pmc_xml(pmcid: str, cache_dir: Path) -> bytes:
    """Fetch open-access JATS XML from NCBI E-utilities with EuropePMC fallback."""
    dest = cache_dir / f"{pmcid}.xml"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest.read_bytes()
    last_err: Exception | None = None
    for tmpl in PMC_URLS:
        try:
            r = requests.get(tmpl.format(pmcid=pmcid), headers=HEADERS, timeout=25)
            r.raise_for_status()
            if b"<article" in r.content:
                dest.write_bytes(r.content)
                return r.content
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to download {pmcid} XML: {last_err}")


def col_letter(idx: int) -> str:
    """Convert 1-based Excel column index (1 -> 'A', 8 -> 'H') to column letters."""
    s = ""
    while idx > 0:
        idx, rem = divmod(idx - 1, 26)
        s = chr(65 + rem) + s
    return s


def load_dataverse_workbook(xlsx_path: Path):
    """
    Open the Harvard Dataverse Excel workbook twice:
      - wb_val (data_only=True):  cached numeric values for statistical recomputation
      - wb_frm (data_only=False): raw Excel formula strings to audit T.TEST tails
    Parses both 'Completer's Analysis' and 'All Patient Analysis' sheets cleanly
    without printing any participant record numbers.
    """
    wb_val = openpyxl.load_workbook(xlsx_path, data_only=True)
    wb_frm = openpyxl.load_workbook(xlsx_path, data_only=False)

    # Sheet 1: Completer's Analysis (Control in cols A-C, OAA in cols E-G)
    ws_c = wb_val["Completer's Analysis"]
    ctrl_c, oaa_c = [], []
    for r in range(8, ws_c.max_row + 1):
        cid, cb, cf = [ws_c.cell(r, c).value for c in range(1, 4)]
        if (
            isinstance(cid, (int, float))
            and isinstance(cb, (int, float))
            and isinstance(cf, (int, float))
        ):
            ctrl_c.append((int(cid), float(cb), float(cf)))
        oid, ob, of = [ws_c.cell(r, c).value for c in range(5, 8)]
        if (
            isinstance(oid, (int, float))
            and isinstance(ob, (int, float))
            and isinstance(of, (int, float))
        ):
            oaa_c.append((int(oid), float(ob), float(of)))

    # Sheet 2: All Patient Analysis / ITT-LOCF (Control in cols A-C, OAA in cols D-F)
    ws_a = wb_val["All Patient Analysis"]
    ctrl_a, oaa_a = [], []
    for r in range(9, ws_a.max_row + 1):
        cid, cb, cf = [ws_a.cell(r, c).value for c in range(1, 4)]
        if (
            isinstance(cid, (int, float))
            and isinstance(cb, (int, float))
            and isinstance(cf, (int, float))
        ):
            ctrl_a.append((int(cid), float(cb), float(cf)))
        oid, ob, of = [ws_a.cell(r, c).value for c in range(4, 7)]
        if (
            isinstance(oid, (int, float))
            and isinstance(ob, (int, float))
            and isinstance(of, (int, float))
        ):
            oaa_a.append((int(oid), float(ob), float(of)))

    def make_df(ctrl, oaa) -> pd.DataFrame:
        df = pd.concat(
            [
                pd.DataFrame(ctrl, columns=["_internal_key", "base", "final"]).assign(
                    arm="Control", arm_bin=0
                ),
                pd.DataFrame(oaa, columns=["_internal_key", "base", "final"]).assign(
                    arm="OAA", arm_bin=1
                ),
            ],
            ignore_index=True,
        )
        df["improve"] = df["base"] - df["final"]
        return df

    return wb_val, wb_frm, make_df(ctrl_c, oaa_c), make_df(ctrl_a, oaa_a)


def summarize_population(df: pd.DataFrame, label: str) -> None:
    """
    Run full between-group statistical audit on one analysis sheet (Completers or ITT):
      - Group means, SDs, and baseline floor counts (Base < 4 and Base == 0)
      - Two-tailed Student, Welch, and Mann-Whitney U tests on change scores
      - Baseline-adjusted ANCOVA (final ~ arm + base) with standard and HC3 SEs
      - Baseline-fatigued sensitivity subset (Base >= 4) removing floor-effect rows
      - Binary responder definitions and within-arm McNemar vs between-arm Fisher tests
    """
    c = df[df["arm"] == "Control"]
    o = df[df["arm"] == "OAA"]
    print(f"\n--- {label} (OAA n={len(o)}, Control n={len(c)}) ---")
    print(
        f"  OAA:     base={o['base'].mean():.4f} (SD={o['base'].std(ddof=1):.3f}), "
        f"final={o['final'].mean():.4f} (SD={o['final'].std(ddof=1):.3f}), "
        f"change={o['improve'].mean():.4f} (SD={o['improve'].std(ddof=1):.3f}), "
        f"pct_drop={(1.0 - o['final'].mean() / o['base'].mean()) * 100:.2f}%"
    )
    print(
        f"  Control: base={c['base'].mean():.4f} (SD={c['base'].std(ddof=1):.3f}), "
        f"final={c['final'].mean():.4f} (SD={c['final'].std(ddof=1):.3f}), "
        f"change={c['improve'].mean():.4f} (SD={c['improve'].std(ddof=1):.3f}), "
        f"pct_drop={(1.0 - c['final'].mean() / c['base'].mean()) * 100:.2f}%"
    )
    print(
        f"  Baseline < 4 (below Chalder bimodal caseness): "
        f"Control={int((c['base'] < 4).sum())}/{len(c)} ({(c['base'] < 4).mean() * 100:.1f}%), "
        f"OAA={int((o['base'] < 4).sum())}/{len(o)} ({(o['base'] < 4).mean() * 100:.1f}%)"
    )
    print(
        f"  Baseline == 0 (zero fatigue, floor effect):    "
        f"Control={int((c['base'] == 0).sum())}/{len(c)}, "
        f"OAA={int((o['base'] == 0).sum())}/{len(o)}"
    )

    # Compare change scores between arms (1-tailed matches Excel; 2-tailed is standard RCT practice)
    t_ch, p_ch = stats.ttest_ind(o["improve"], c["improve"], equal_var=True)
    _, pw_ch = stats.ttest_ind(o["improve"], c["improve"], equal_var=False)
    _, pu_ch = stats.mannwhitneyu(o["improve"], c["improve"], alternative="two-sided")
    diff_ch = o["improve"].mean() - c["improve"].mean()
    print(
        f"  Between-group CHANGE: diff={diff_ch:+.4f} pts/11 | t={t_ch:.4f} | "
        f"1-tailed p={p_ch / 2:.6f} | 2-tailed Student p={p_ch:.4f} | "
        f"Welch p={pw_ch:.4f} | MWU p={pu_ch:.4f}"
    )

    # Standard RCT ANCOVA adjusting final score for baseline fatigue imbalance
    m_ols = smf.ols("final ~ arm_bin + base", data=df).fit()
    m_hc3 = smf.ols("final ~ arm_bin + base", data=df).fit(cov_type="HC3")
    print(
        f"  ANCOVA (final ~ arm + base): beta={m_ols.params['arm_bin']:+.4f} "
        f"(SE={m_ols.bse['arm_bin']:.4f}), t={m_ols.tvalues['arm_bin']:.4f}, "
        f"p={m_ols.pvalues['arm_bin']:.4f} (HC3 p={m_hc3.pvalues['arm_bin']:.4f})"
    )

    # Baseline-fatigued subset (base >= 4): checks sensitivity to controls enrolled at 0–3/11
    df4 = df[df["base"] >= 4].copy()
    c4 = df4[df4["arm"] == "Control"]
    o4 = df4[df4["arm"] == "OAA"]
    _, p4 = stats.ttest_ind(o4["improve"], c4["improve"], equal_var=True)
    _, pw4 = stats.ttest_ind(o4["improve"], c4["improve"], equal_var=False)
    m4 = smf.ols("final ~ arm_bin + base", data=df4).fit()
    m4_hc3 = smf.ols("final ~ arm_bin + base", data=df4).fit(cov_type="HC3")
    print(
        f"  Fatigued at baseline (base >= 4; OAA n={len(o4)}, Ctrl n={len(c4)}): "
        f"OAA imp={o4['improve'].mean():.3f} vs Ctrl imp={c4['improve'].mean():.3f} "
        f"(diff={o4['improve'].mean() - c4['improve'].mean():+.4f} pts/11) | "
        f"2-tailed Student p={p4:.4f} (Welch p={pw4:.4f}) | "
        f"ANCOVA beta={m4.params['arm_bin']:+.4f}, p={m4.pvalues['arm_bin']:.4f} "
        f"(HC3 p={m4_hc3.pvalues['arm_bin']:.4f})"
    )

    # Responder and shift-to-normal checks directly from Excel IPD
    for rname, fn in [
        (">=25% reduction of own base", lambda x: (x["base"] > 0) & (x["improve"] / x["base"] >= 0.25)),
        ("improve >= 3 pts", lambda x: x["improve"] >= 3),
        ("final <= 3 (normal fatigue)", lambda x: x["final"] <= 3),
    ]:
        ro, rc = int(fn(o).sum()), int(fn(c).sum())
        _, pf = stats.fisher_exact([[ro, len(o) - ro], [rc, len(c) - rc]])
        _, pc, _, _ = stats.chi2_contingency(
            [[ro, len(o) - ro], [rc, len(c) - rc]], correction=False
        )
        print(
            f"    {rname:28s}: OAA {ro:2d}/{len(o)} ({ro / len(o) * 100:5.1f}%) vs "
            f"Ctrl {rc:2d}/{len(c)} ({rc / len(c) * 100:5.1f}%) | "
            f"Fisher p={pf:.4f} | uncorr chi2 p={pc:.4f}"
        )

    # Exact 2x2 shift table (Abnormal >3 -> Normal <=3): shows within-arm McNemar
    # (0.0039 in OAA alone) vs actual between-arm Fisher test (1.0000).
    o_abn = o[o["base"] > 3]
    c_abn = c[c["base"] > 3]
    o_an = int((o_abn["final"] <= 3).sum())
    c_an = int((c_abn["final"] <= 3).sum())
    o_na = int(((o["base"] <= 3) & (o["final"] > 3)).sum())
    c_na = int(((c["base"] <= 3) & (c["final"] > 3)).sum())
    p_mcn_o = stats.binomtest(o_an, o_an + o_na, 0.5).pvalue if (o_an + o_na) > 0 else 1.0
    p_mcn_c = stats.binomtest(c_an, c_an + c_na, 0.5).pvalue if (c_an + c_na) > 0 else 1.0
    _, p_an_between = stats.fisher_exact([[o_an, len(o_abn) - o_an], [c_an, len(c_abn) - c_an]])
    print(
        f"    Excel 2x2 Abn(>3)->Norm(<=3): OAA {o_an}/{len(o_abn)} ({o_an / len(o_abn) * 100:.1f}%, "
        f"within-arm McNemar p={p_mcn_o:.4f}) vs Ctrl {c_an}/{len(c_abn)} ({c_an / len(c_abn) * 100:.1f}%, "
        f"McNemar p={p_mcn_c:.4f}) | between-group Fisher p={p_an_between:.4f}"
    )


def parse_regain_primary(xml_bytes: bytes) -> dict:
    """Extract the published primary 0–33 Likert CFQ row and Cohen's d from REGAIN XML."""
    root = ET.fromstring(xml_bytes)
    full_txt = " ".join(root.itertext())
    out = {}
    for tw in root.findall(".//table-wrap"):
        label = "".join(tw.find("label").itertext()).strip() if tw.find("label") is not None else ""
        if "2" in label:
            for tr in tw.findall(".//tr"):
                cells = [
                    re.sub(r"\s+", " ", "".join(td.itertext())).strip()
                    for td in tr.findall("./*")
                ]
                if cells and "total chalder" in cells[0].lower():
                    out["row"] = cells
    m_d = re.search(r"Cohen.{0,4}s\s+d.{0,80}?([−\-]0\.\d+)", full_txt)
    if m_d:
        out["cohens_d"] = m_d.group(1).replace("−", "-")
    return out


def parse_restore_xml_checks(xml_bytes: bytes) -> dict:
    """Verify key claims, omissions, and withdrawal wording in RESTORE ME JATS XML."""
    root = ET.fromstring(xml_bytes)
    full_txt = re.sub(r"\s+", " ", " ".join(root.itertext()))
    return {
        "mentions_intergroup_0039": bool(re.search(r"inter[- ]?group.{0,160}0\.0039", full_txt, re.I)),
        "mentions_p_0057": "0.057" in full_txt,
        "mentions_unblinded": "unblinded" in full_txt.lower(),
        "mentions_wearable_ankle": "ankle" in full_txt.lower() and "wearable" in full_txt.lower(),
        "mentions_pgic": "pgic" in full_txt.lower() or "global impression of change" in full_txt.lower(),
        "mentions_likert_33": "0–33" in full_txt or "0-33" in full_txt or "likert" in full_txt.lower(),
        "withdrawals_text": re.findall(r"withdrawals was[^.]+", full_txt, re.I)[:1],
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live public raw-data audit of RESTORE ME & REGAIN oxaloacetate RCTs."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_oxaloacetate_2024",
        help="Directory to cache downloaded public files.",
    )
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    # ==========================================================================
    # STEP 1: Fetch pre-registered endpoints from ClinicalTrials.gov v2 API
    # ==========================================================================
    print("=" * 84)
    print("1. CLINICALTRIALS.GOV v2 API — PRE-REGISTERED OUTCOMES (LIVE FETCH)")
    print("=" * 84)
    for nct_id in ("NCT05273372", "NCT05840237"):
        p = fetch_cached(CTGOV_URL.format(nct_id=nct_id), cache_dir / f"{nct_id}.json")
        proto = json.loads(p.read_text(encoding="utf-8"))["protocolSection"]
        ident = proto["identificationModule"]
        out_mod = proto["outcomesModule"]
        print(f"\n[{ident['nctId']}] {ident.get('briefTitle', '')}")
        for po in out_mod.get("primaryOutcomes", []):
            print(
                f"  PRIMARY:   {po.get('measure')} | {po.get('description', '')} "
                f"({po.get('timeFrame', '')})"
            )
        for so in out_mod.get("secondaryOutcomes", []):
            print(f"  SECONDARY: {so.get('measure')} ({so.get('timeFrame', '')})")

    # ==========================================================================
    # STEP 2: Download Dataverse Excel workbook & inspect all T.TEST formulas
    # ==========================================================================
    # In Excel, T.TEST(array1, array2, tails, type) takes tails=1 (one-tailed)
    # or tails=2 (two-tailed). Checking formula strings directly exposes whether
    # reported p-values were halved via undisclosed one-tailed tests.
    print("\n" + "=" * 84)
    print("2. HARVARD DATAVERSE LIVE DEPOSIT AUDIT (doi:10.7910/DVN/KBCE6H)")
    print("=" * 84)
    meta_path = fetch_cached(DATAVERSE_API, cache_dir / "dataverse_metadata.json")
    dv_meta = json.loads(meta_path.read_text(encoding="utf-8"))
    files = dv_meta["data"]["latestVersion"]["files"]
    xlsx_file_id = None
    xlsx_name = None
    print("Deposited public files:")
    for f in files:
        df = f["dataFile"]
        print(f"  id={df['id']} | {df['filename']} ({df.get('filesize', 0):,} bytes)")
        if df["filename"].lower().endswith(".xlsx"):
            xlsx_file_id = df["id"]
            xlsx_name = df["filename"]
    if xlsx_file_id is None:
        raise RuntimeError("Could not locate .xlsx workbook in Harvard Dataverse deposit.")

    xlsx_path = fetch_cached(
        DATAVERSE_FILE_URL.format(file_id=xlsx_file_id),
        cache_dir / f"dataverse_{xlsx_file_id}.xlsx",
    )
    wb_val, wb_frm, df_comp, df_all = load_dataverse_workbook(xlsx_path)

    print(f"\nWorkbook sheets in '{xlsx_name}': {wb_frm.sheetnames}")
    print("\nAll T.TEST formulas embedded in workbook (tails=1 means ONE-TAILED!):")
    n_one_tailed = 0
    n_ttest = 0
    for sname in wb_frm.sheetnames:
        wf, wv = wb_frm[sname], wb_val[sname]
        for r in range(1, wf.max_row + 1):
            for c in range(1, wf.max_column + 1):
                fv = wf.cell(r, c).value
                if isinstance(fv, str) and "T.TEST" in fv.upper():
                    n_ttest += 1
                    cell_ref = f"{col_letter(c)}{r}"
                    val = wv.cell(r, c).value
                    m_args = re.search(
                        r"T\.TEST\([^,]+,[^,]+,\s*(\d+)\s*,\s*(\d+)\s*\)", fv, re.I
                    )
                    tails = int(m_args.group(1)) if m_args else None
                    ttype = int(m_args.group(2)) if m_args else None
                    if tails == 1:
                        n_one_tailed += 1
                    print(
                        f"  [{sname}] {cell_ref}: {fv}  ==> cached={val:.6f} "
                        f"(tails={tails}, type={ttype}, 2-tailed={val * 2:.6f})"
                    )
    print(
        f"Summary: {n_one_tailed}/{n_ttest} T.TEST formulas in the deposited workbook are ONE-TAILED."
    )

    # ==========================================================================
    # STEP 3: Recompute between-group tests, ANCOVA & baseline-fatigued subset
    # ==========================================================================
    print("\n" + "=" * 84)
    print("3. RECOMPUTED BETWEEN-GROUP STATISTICS FROM RAW DATAVERSE IPD")
    print("=" * 84)
    summarize_population(df_comp, "RESTORE ME — Completer's Analysis Sheet")
    summarize_population(df_all, "RESTORE ME — All Patient Analysis (ITT / LOCF) Sheet")

    # ==========================================================================
    # STEP 4: Reconcile dropouts & verify CRO SAS Shift and Responder tables
    # ==========================================================================
    # Comparing All Patient minus Completers identifies dropouts by arm (without
    # printing any IDs) and counts how many dropouts had already reached Final == 0.
    comp_ctrl_keys = set(df_comp.loc[df_comp["arm"] == "Control", "_internal_key"])
    comp_oaa_keys = set(df_comp.loc[df_comp["arm"] == "OAA", "_internal_key"])
    drop_ctrl = df_all[
        (df_all["arm"] == "Control") & (~df_all["_internal_key"].isin(comp_ctrl_keys))
    ]
    drop_oaa = df_all[
        (df_all["arm"] == "OAA") & (~df_all["_internal_key"].isin(comp_oaa_keys))
    ]
    ctrl_drop_zero = int((drop_ctrl["final"] == 0).sum())
    ctrl_drop_resp25 = int(
        ((drop_ctrl["base"] > 0) & (drop_ctrl["improve"] / drop_ctrl["base"] >= 0.25)).sum()
    )
    oaa_drop_zero = int((drop_oaa["final"] == 0).sum())
    oaa_drop_resp25 = int(
        ((drop_oaa["base"] > 0) & (drop_oaa["improve"] / drop_oaa["base"] >= 0.25)).sum()
    )

    print("\n" + "=" * 84)
    print("4. DROPOUT & CRO SAS TFL VERIFICATION (AGGREGATE COUNTS ONLY)")
    print("=" * 84)
    print(
        f"Excel dropouts (All minus Completers): Control={len(drop_ctrl)} "
        f"(note: paper text & SAS Completers state 12 withdrawals -> N=28 vs Excel N=29), "
        f"OAA={len(drop_oaa)}"
    )
    print(
        f"  Control dropouts reaching Final == 0 (100% fatigue resolution): "
        f"{ctrl_drop_zero}/{len(drop_ctrl)} (>=25% responders among dropouts: {ctrl_drop_resp25})"
    )
    print(
        f"  OAA dropouts reaching Final == 0:                               "
        f"{oaa_drop_zero}/{len(drop_oaa)} (>=25% responders among dropouts: {oaa_drop_resp25})"
    )

    # Exact verification of the CRO SAS Shift & Responder TFL printouts deposited in the same DOI:
    # McNemar's exact binomial test (9 vs 0 -> 2 * 0.5^9 = 1/256 = 0.0039) tests within-arm
    # baseline-to-final symmetry; comparing arms requires a between-group Fisher exact test.
    print("\nCRO SAS Shift Analysis (t-eff-shift.sas JPEGs deposited in doi:10.7910/DVN/KBCE6H):")
    p_mcn_oaa = stats.binomtest(9, 9, 0.5).pvalue
    p_mcn_pl_full = stats.binomtest(8, 10, 0.5).pvalue
    p_mcn_pl_comp = stats.binomtest(5, 7, 0.5).pvalue
    print(
        f"  Within-group exact McNemar reproduction: OAA(9 vs 0)={p_mcn_oaa:.4f} (1/256; matches paper 'p=0.0039'), "
        f"Placebo Full(8 vs 2)={p_mcn_pl_full:.4f}, Placebo Comp(5 vs 2)={p_mcn_pl_comp:.4f}"
    )
    _, p_shift_full = stats.fisher_exact([[9, 29], [8, 21]])
    _, p_norm_full = stats.fisher_exact([[11, 29], [12, 23]])
    _, p_shift_comp = stats.fisher_exact([[9, 26], [5, 17]])
    _, p_norm_comp = stats.fisher_exact([[11, 26], [9, 19]])
    print(
        f"  TRUE between-group Abn(>3)->Norm(<=3) [Full Set]: "
        f"OAA 9/38 (23.7%) vs Placebo 8/29 (27.6%), Fisher p={p_shift_full:.4f} (Placebo higher)"
    )
    print(
        f"  TRUE between-group Final Normal(<=3)  [Full Set]: "
        f"OAA 11/40 (27.5%) vs Placebo 12/35 (34.3%), Fisher p={p_norm_full:.4f} (Placebo higher)"
    )
    print(
        f"  TRUE between-group Abn(>3)->Norm(<=3) [Completers]: "
        f"OAA 9/35 (25.7%) vs Placebo 5/22 (22.7%), Fisher p={p_shift_comp:.4f}"
    )
    print(
        f"  TRUE between-group Final Normal(<=3)  [Completers]: "
        f"OAA 11/37 (29.7%) vs Placebo 9/28 (32.1%), Fisher p={p_norm_comp:.4f} (Placebo higher)"
    )

    print("\nCRO SAS Responder Analysis (t-eff-resp.sas JPEG — all 4 rows; missing Visit 4 = non-responder):")
    sas_rows = [
        ("Day 30 (Visit 2) >=25% imp", 19, 42, 16, 40),
        ("Day 60 (Visit 3) >=25% imp", 18, 42, 15, 40),
        ("Day 90 (Visit 4) >=25% imp [reported]", 17, 42, 8, 40),
        ("Sustained <=3 Visits 2-4", 8, 42, 5, 40),
    ]
    for name, ro, no, rc, nc in sas_rows:
        _, pf = stats.fisher_exact([[ro, no - ro], [rc, nc - rc]])
        _, pc_u, _, _ = stats.chi2_contingency([[ro, no - ro], [rc, nc - rc]], correction=False)
        _, pc_y, _, _ = stats.chi2_contingency([[ro, no - ro], [rc, nc - rc]], correction=True)
        print(
            f"  {name:38s}: OAA {ro:2d}/{no} ({ro / no * 100:4.1f}%) vs "
            f"Ctrl {rc:2d}/{nc} ({rc / nc * 100:4.1f}%) | uncorr chi2={pc_u:.4f} | "
            f"Yates={pc_y:.4f} | exact Fisher={pf:.4f} | Bonf(x4)={min(1.0, pc_u * 4):.4f}"
        )

    # ==========================================================================
    # STEP 5: Verify full-text XML wording in RESTORE ME & sister RCT REGAIN
    # ==========================================================================
    print("\n" + "=" * 84)
    print("5. PUBLISHED FULL-TEXT XML CHECKS (PMC11632837 RESTORE ME & PMC12313680 REGAIN)")
    print("=" * 84)
    restore_chk = parse_restore_xml_checks(fetch_pmc_xml("PMC11632837", cache_dir))
    print("RESTORE ME (PMC11632837) XML verification:")
    for k, v in restore_chk.items():
        print(f"  {k}: {v}")

    regain_chk = parse_regain_primary(fetch_pmc_xml("PMC12313680", cache_dir))
    print("REGAIN Long COVID sister RCT (PMC12313680) primary 0-33 Likert CFQ (Table 2 & text):")
    print(f"  Table 2 Total row: {regain_chk.get('row')}")
    print(f"  Published Cohen's d: {regain_chk.get('cohens_d')}")


if __name__ == "__main__":
    main()
