#!/usr/bin/env python3
"""
Standalone public XML, supplement, and registry audit of Zulbaran-Rojas, Bara,
Lee, Bargas-Ochoa, Phan, Pacheco, Flores Camargo, Kazmi, Dehghan Rouzi, Modi,
Shaib, and Najafi, Scientific Reports (Nov 8, 2024; vol. 14, 27224;
DOI 10.1038/s41598-024-78651-5; PMID 39516528; PMCID PMC11549448;
ClinicalTrials.gov NCT05200858).

Public sources downloaded live:
  - PMC11549448 JATS XML full text (Tables 2-4, Methods, Results, Discussion)
  - Springer Nature supplementary document 41598_2024_78651_MOESM1_ESM.docx
    (Supplemental Table 2)
  - ClinicalTrials.gov v2 REST API JSON for NCT05200858

Verifies directly from the live public files:
  1. Registered primary outcome (4-week change from baseline in Brief Pain
     Inventory Interference, BPI-I) is null: active change 0.454 (SE 0.503) vs
     placebo change 0.198 (SE 0.407), between-group change difference +0.256
     (SE 0.647, Welch p = 0.697, 95% CI -1.10 to +1.61; ClinicalTrials.gov
     p = 0.723 with duplicated SE = 0.503 in both arms). The Abstract's
     headline -2.616 (p = 0.008) is the unadjusted 4-week cross-sectional gap,
     90.6% of which (-2.37 points, p = 0.021) existed at baseline before
     treatment started (with a dropped minus sign in Table 3's CI -4.543, 0.689).
  2. Table 2 and Table 4 mislabel standard errors as standard deviations
     (~3.1-3.3x smaller than ClinicalTrials.gov SDs), inflating Table 2
     baseline Cohen's d by 2.5-3.5x (BPI-I printed d = 3.30 vs true 0.94;
     BPI-S printed d = 2.09 vs true 0.60).
  3. Direct extraction of MOESM1.docx Supplemental Table 2 shows 0 of 9 gait
     Group x Time interactions significant (p = 0.254 to 0.985) and 0 of 9 Group
     main effects significant (p = 0.253 to 0.992), directly contradicting the
     Results text. Table 4 shows 0 of 9 between-group gait differences at
     4 weeks (p = 0.24 to 0.90).
  4. Fibromyalgia subgroup between-group comparisons are null (BPI-I 4-week
     p = 0.080, change Welch p = 0.201; GFI 4-week p = 0.161, change Welch
     p = 0.143), investigators were unblinded, 5 of 30 discontinued during the
     4-week blinded phase, and weeks 4-8 were abandoned (11 missing).

Privacy & scope: Summary-table and registry audit only. No small counts or range
ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python zulbaran-rojas-2024-scirep-tens-longcovid/reproduce.py
  OMP_NUM_THREADS=1 python zulbaran-rojas-2024-scirep-tens-longcovid/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from scipy import stats
from statsmodels.stats.power import TTestIndPower

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "zulbaran-rojas-2024-scirep-tens-longcovid"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11549448&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11549448/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-024-78651-5/MediaObjects/41598_2024_78651_MOESM1_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/11549448/bin/41598_2024_78651_MOESM1_ESM.docx",
]
CTGOV_URLS = [
    "https://clinicaltrials.gov/api/v2/studies/NCT05200858",
]


def peak_memory_mib() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 90
) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                last_err = f"Short payload from {url}"
                continue
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of expected data from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def text_of(el) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_mean_pm(s: str):
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*([+-]?\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean +/- disp from {s!r}")
    return float(m.group(1)), float(m.group(2))


def parse_float_clean(s: str) -> float:
    cleaned = s.replace("\u2212", "-").replace("*", "").strip().rstrip(".")
    return float(cleaned)


def two_sample_from_mean_se(m1: float, se1: float, n1: int, m2: float, se2: float, n2: int):
    diff = m1 - m2
    se_diff = math.sqrt(se1**2 + se2**2)
    z = diff / se_diff
    p_wald = float(2.0 * stats.norm.sf(abs(z)))
    df_w = (se1**2 + se2**2) ** 2 / ((se1**4) / (n1 - 1) + (se2**4) / (n2 - 1))
    p_welch = float(2.0 * stats.t.sf(abs(z), df=df_w))
    tcrit = float(stats.t.ppf(0.975, df=df_w))
    ci_welch = (diff - tcrit * se_diff, diff + tcrit * se_diff)
    sd1 = se1 * math.sqrt(n1)
    sd2 = se2 * math.sqrt(n2)
    sd_pooled = math.sqrt(((n1 - 1) * sd1**2 + (n2 - 1) * sd2**2) / (n1 + n2 - 2))
    se_pooled = math.sqrt(((n1 - 1) * se1**2 + (n2 - 1) * se2**2) / (n1 + n2 - 2))
    return {
        "diff": diff,
        "se_diff": se_diff,
        "p_welch": p_welch,
        "p_wald": p_wald,
        "ci_welch": ci_welch,
        "d_true": abs(diff) / sd_pooled,
        "d_using_se": abs(diff) / se_pooled,
        "sd1": sd1,
        "sd2": sd2,
    }


def parse_table2(tw2):
    rows = []
    cohort = "All cohort"
    n_pg, n_ig = 13, 12
    for tr in tw2.findall(".//table//tr"):
        cells = [text_of(c) for c in list(tr)]
        if not cells:
            continue
        if "Fibromyalgia" in cells[0]:
            cohort = "FM subgroup"
            m_pg = re.search(r"n\s*=\s*(\d+)", cells[1])
            m_ig = re.search(r"n\s*=\s*(\d+)", cells[2])
            n_pg, n_ig = int(m_pg.group(1)), int(m_ig.group(1))
            continue
        if len(cells) >= 5 and "±" in cells[1] and "±" in cells[2]:
            var = cells[0].split(",")[0].strip()
            m_pg, d_pg = parse_mean_pm(cells[1])
            m_ig, d_ig = parse_mean_pm(cells[2])
            rows.append(
                {
                    "cohort": cohort,
                    "variable": var,
                    "n_pg": n_pg,
                    "n_ig": n_ig,
                    "m_pg": m_pg,
                    "disp_pg": d_pg,
                    "m_ig": m_ig,
                    "disp_ig": d_ig,
                    "p_rep": parse_float_clean(cells[3]),
                    "d_rep": parse_float_clean(cells[4]),
                }
            )
    return rows


def parse_table3(tw3):
    rows = []
    cohort = "All cohort"
    cur_var = None
    pg_rec = None
    for tr in tw3.findall(".//table//tr"):
        cells = [text_of(c) for c in list(tr)]
        if not cells:
            continue
        if cells[0] == "All cohort":
            cohort = "All cohort"
            continue
        if "Fibromyalgia" in cells[0]:
            cohort = "FM subgroup"
            continue
        if cells[0].startswith(("BPI-I", "BPI-S", "GFI")):
            cur_var = cells[0].split(",")[0].strip()
            continue
        if cells[0] == "PG" and len(cells) >= 7:
            ci_parts = [parse_float_clean(x) for x in cells[5].split(",")]
            pg_rec = {
                "cohort": cohort,
                "variable": cur_var,
                "n_pg": int(cells[1]),
                "chg_pg": parse_float_clean(cells[2]),
                "se_pg": parse_float_clean(cells[3]),
                "rep_diff": parse_float_clean(cells[4]),
                "rep_ci": (ci_parts[0], ci_parts[1]),
                "rep_p": parse_float_clean(cells[6]),
            }
        elif cells[0] == "IG" and pg_rec is not None and len(cells) >= 4:
            pg_rec["n_ig"] = int(cells[1])
            pg_rec["chg_ig"] = parse_float_clean(cells[2])
            pg_rec["se_ig"] = parse_float_clean(cells[3])
            rows.append(pg_rec)
            pg_rec = None
    return rows


def parse_table4(tw4):
    rows = []
    task = None
    trs = tw4.findall(".//table//tr")
    i = 0
    while i < len(trs):
        cells = [text_of(c) for c in list(trs[i])]
        if len(cells) == 1 and cells[0] in ("Single task", "Dual task", "Fast-walking task"):
            task = cells[0]
            i += 1
            continue
        if len(cells) >= 11 and cells[1] == "Baseline" and i + 1 < len(trs):
            next_cells = [text_of(c) for c in list(trs[i + 1])]
            m_pg_bl, d_pg_bl = parse_mean_pm(cells[2])
            m_pg_w4, d_pg_w4 = parse_mean_pm(next_cells[1])
            m_ig_bl, d_ig_bl = parse_mean_pm(cells[6])
            m_ig_w4, d_ig_w4 = parse_mean_pm(next_cells[3])
            m_w4 = re.match(r"([0-9.]+)\s*\(([0-9.]+)\)", cells[10])
            rows.append(
                {
                    "task": task,
                    "metric": cells[0],
                    "pg_w4_m": m_pg_w4,
                    "pg_w4_disp": d_pg_w4,
                    "pg_pct": parse_float_clean(cells[4]),
                    "ig_w4_m": m_ig_w4,
                    "ig_w4_disp": d_ig_w4,
                    "ig_pct": parse_float_clean(cells[8]),
                    "p_w4": float(m_w4.group(1)),
                    "d_w4": float(m_w4.group(2)),
                }
            )
            i += 2
            continue
        i += 1
    return rows


def parse_moesm1_supp_table2(docx_path: Path):
    with zipfile.ZipFile(docx_path) as zf:
        droot = ET.fromstring(zf.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tbls = droot.findall(".//w:tbl", ns)
    if len(tbls) < 2:
        raise RuntimeError("Supplemental Table 2 not found in MOESM1.docx")
    rows = []
    task = None
    for tr in tbls[1].findall(".//w:tr", ns):
        cells = [re.sub(r"\s+", " ", "".join(tc.itertext())).strip() for tc in tr.findall("./w:tc", ns)]
        if len(cells) == 1 and cells[0]:
            task = cells[0]
            continue
        if len(cells) >= 7 and cells[0] not in ("", "Variable"):
            rows.append(
                {
                    "task": task,
                    "metric": cells[0],
                    "p_group": parse_float_clean(cells[2]),
                    "p_time": parse_float_clean(cells[4]),
                    "p_group_x_time": parse_float_clean(cells[6]),
                }
            )
    return rows


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit of Zulbaran-Rojas et al. (2024, Sci Rep) Long COVID TENS RCT.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    xml_path = download_with_fallback(XML_URLS, cache_dir / "PMC11549448.xml")
    docx_path = download_with_fallback(MOESM1_URLS, cache_dir / "41598_2024_78651_MOESM1_ESM.docx", binary_magic=b"PK")
    ct_path = download_with_fallback(CTGOV_URLS, cache_dir / "NCT05200858.json")

    root = ET.parse(xml_path).getroot()
    doi = root.findtext(".//article-meta/article-id[@pub-id-type='doi']", "")
    pmid = root.findtext(".//article-meta/article-id[@pub-id-type='pmid']", "")
    tables = root.findall(".//table-wrap")
    ct = json.loads(ct_path.read_text(encoding="utf-8"))

    ps = ct["protocolSection"]
    rs = ct["resultsSection"]
    prim_def = ps["outcomesModule"]["primaryOutcomes"][0]
    enroll_n = ps["designModule"]["enrollmentInfo"]["count"]
    who_masked = ps["designModule"]["designInfo"]["maskingInfo"].get("whoMasked", [])

    ct_oms = {}
    dup_means, dup_spreads = [], []
    for om in rs["outcomeMeasuresModule"]["outcomeMeasures"]:
        meas = {}
        for cls in om.get("classes", []):
            for cat in cls.get("categories", []):
                for m in cat.get("measurements", []):
                    meas[m["groupId"]] = {"value": m.get("value"), "spread": m.get("spread")}
        ct_oms[om["title"]] = {
            "dispersionType": om.get("dispersionType"),
            "measurements": meas,
            "analyses_count": len(om.get("analyses", [])),
        }
        if "OG000" in meas and "OG001" in meas:
            if meas["OG000"]["value"] == meas["OG001"]["value"]:
                dup_means.append((om["title"], meas["OG000"]["value"]))
            if meas["OG000"]["spread"] == meas["OG001"]["spread"]:
                dup_spreads.append((om["title"], meas["OG000"]["spread"]))

    t2_rows = parse_table2(tables[1])
    t3_rows = parse_table3(tables[2])
    t4_rows = parse_table4(tables[3])
    s2_rows = parse_moesm1_supp_table2(docx_path)

    print("=== Zulbaran-Rojas et al. (2024, Scientific Reports) Long COVID TENS RCT Audit ===")
    print(f"Paper: PMC11549448 | PMID {pmid} | DOI {doi} | Registry: NCT05200858")
    print(f"Cohort: {enroll_n} enrolled; 25 analyzed at 4 weeks (12 active, 13 placebo); 5 of 30 discontinued in blinded phase; 20 gait completers; 11 missing in weeks 4-8; 14-participant fibromyalgia subgroup")
    print(f"Masking (CT.gov): {', '.join(who_masked)} (investigators unblinded)")
    print("No small counts or range ends are printed.\n")

    # 1. Primary outcome vs Abstract headline
    t2_map = {(r["cohort"], r["variable"]): r for r in t2_rows}
    bpii = [r for r in t3_rows if r["cohort"] == "All cohort" and r["variable"] == "BPI-I"][0]
    bpii_bl = t2_map[("All cohort", "BPI-I")]
    chg_bpii = two_sample_from_mean_se(bpii["chg_ig"], bpii["se_ig"], bpii["n_ig"], bpii["chg_pg"], bpii["se_pg"], bpii["n_pg"])
    ct_bpii_m = ct_oms[prim_def["measure"]]["measurements"]
    ct_bpii_cmp = two_sample_from_mean_se(
        float(ct_bpii_m["OG000"]["value"]), float(ct_bpii_m["OG000"]["spread"]), bpii["n_ig"],
        float(ct_bpii_m["OG001"]["value"]), float(ct_bpii_m["OG001"]["spread"]), bpii["n_pg"],
    )
    bl_gap = bpii_bl["m_ig"] - bpii_bl["m_pg"]
    wk4_recon = (bpii_bl["m_ig"] - bpii["chg_ig"]) - (bpii_bl["m_pg"] - bpii["chg_pg"])
    pct_from_bl = 100.0 * bl_gap / bpii["rep_diff"]
    p_within_ig = float(2.0 * stats.norm.sf(abs(bpii["chg_ig"] / bpii["se_ig"])))
    p_within_pg = float(2.0 * stats.norm.sf(abs(bpii["chg_pg"] / bpii["se_pg"])))

    print("1. Registered Primary Outcome (BPI-I Change from Baseline) vs Abstract Headline")
    print(f"   Registered primary: {prim_def['measure']}")
    print(f"   Baseline BPI-I (Table 2): active {bpii_bl['m_ig']:.2f} vs placebo {bpii_bl['m_pg']:.2f} (gap = {bl_gap:.2f}, p = {bpii_bl['p_rep']:.3f})")
    print(f"   4-week change from baseline (Table 3): active {bpii['chg_ig']:.3f} (SE {bpii['se_ig']:.3f}, within p = {p_within_ig:.3f}) vs placebo {bpii['chg_pg']:.3f} (SE {bpii['se_pg']:.3f}, within p = {p_within_pg:.3f})")
    print(
        f"   Actual between-group change difference: {chg_bpii['diff']:+.3f} (SE {chg_bpii['se_diff']:.3f}, "
        f"Welch p = {chg_bpii['p_welch']:.3f}, Wald p = {chg_bpii['p_wald']:.3f}, 95% CI {chg_bpii['ci_welch'][0]:.2f} to {chg_bpii['ci_welch'][1]:+.2f})"
    )
    print(
        f"   CT.gov primary entry copies SE = {ct_bpii_m['OG000']['spread']} into both arms (Welch p = {ct_bpii_cmp['p_welch']:.3f}; "
        f"analyses posted = {ct_oms[prim_def['measure']]['analyses_count']})"
    )
    print(
        f"   Abstract headline {bpii['rep_diff']:.3f} (p = {bpii['rep_p']:.3f}) matches cross-sectional 4-week gap ({wk4_recon:.3f}); "
        f"{pct_from_bl:.1f}% ({bl_gap:.2f} / {bpii['rep_diff']:.3f}) existed at baseline"
    )
    print(
        f"   Table 3 BPI-I 95% CI typo: printed [{bpii['rep_ci'][0]:.3f}, {bpii['rep_ci'][1]:.3f}] "
        f"(symmetric CI restoring dropped minus sign: [{bpii['rep_ci'][0]:.3f}, {-bpii['rep_ci'][1]:.3f}])\n"
    )

    # All other Table 3 rows (All cohort + FM subgroup)
    print("2. All Table 3 Change-from-Baseline Tests (Recomputed) vs Printed 4-Week Tests")
    for r in t3_rows:
        cmp = two_sample_from_mean_se(r["chg_ig"], r["se_ig"], r["n_ig"], r["chg_pg"], r["se_pg"], r["n_pg"])
        print(
            f"   {r['cohort']} {r['variable']}: change diff = {cmp['diff']:+.3f} (Welch p = {cmp['p_welch']:.3f}, "
            f"95% CI {cmp['ci_welch'][0]:.2f} to {cmp['ci_welch'][1]:+.2f}) | printed 4-wk diff = {r['rep_diff']:.3f} (p = {r['rep_p']:.3f})"
        )
    print()

    # 2. Table 2 SE-mislabeled-as-SD & Cohen's d inflation
    print("3. Table 2 Dispersion Mislabeling (SE Labeled as SD) & Cohen's d Inflation")
    for r in t2_rows:
        cmp_se = two_sample_from_mean_se(r["m_ig"], r["disp_ig"], r["n_ig"], r["m_pg"], r["disp_pg"], r["n_pg"])
        se_if_sd = math.sqrt(r["disp_pg"] ** 2 / r["n_pg"] + r["disp_ig"] ** 2 / r["n_ig"])
        p_if_sd = float(2.0 * stats.t.sf(abs(r["m_ig"] - r["m_pg"]) / se_if_sd, df=r["n_pg"] + r["n_ig"] - 2))
        infl = cmp_se["d_using_se"] / cmp_se["d_true"]
        print(
            f"   {r['cohort']} {r['variable']}: printed p = {r['p_rep']:.3f} (SE Wald p = {cmp_se['p_wald']:.3f} vs SD-based p = {p_if_sd:.2e}) | "
            f"printed d = {r['d_rep']:.2f} vs SE-based d = {cmp_se['d_using_se']:.2f} vs true SD-based d = {cmp_se['d_true']:.2f} ({infl:.2f}x inflation)"
        )
    print()

    # 3. Table 4 gait + MOESM1 Supplemental Table 2 + CT.gov SD ratio cross-check
    n_sig_w4 = sum(r["p_w4"] < 0.05 for r in t4_rows)
    n_sig_gxt = sum(r["p_group_x_time"] < 0.05 for r in s2_rows)
    n_sig_grp = sum(r["p_group"] < 0.05 for r in s2_rows)
    ct_sc_sd = float(ct_oms["Cadence at 4 Weeks During a Simple Walking Task (Blinded Phase)"]["measurements"]["OG001"]["spread"])
    ct_ds_sd = float(ct_oms["Double Support Phase at 4 Weeks During a Simple Walking Task (Blinded Phase)"]["measurements"]["OG001"]["spread"])
    ct_dc_sd = float(ct_oms["Cadence at 4 Weeks During a Dual Walking Task (Blinded Phase)"]["measurements"]["OG001"]["spread"])
    t4_sc_disp = [r["pg_w4_disp"] for r in t4_rows if r["task"] == "Single task" and "Cadence" in r["metric"]][0]
    t4_ds_disp = [r["pg_w4_disp"] for r in t4_rows if r["task"] == "Single task" and "Double support" in r["metric"]][0]
    t4_dc_disp = [r["pg_w4_disp"] for r in t4_rows if r["task"] == "Dual task" and "Cadence" in r["metric"]][0]

    print("4. Gait Outcomes: Table 4, MOESM1 Supplemental Table 2, and CT.gov SD Cross-Check")
    print(
        f"   MOESM1 Supplemental Table 2 ({len(s2_rows)} gait parameters): "
        f"{n_sig_gxt}/{len(s2_rows)} Group x Time interactions < 0.05 (p = {min(r['p_group_x_time'] for r in s2_rows):.3f} to {max(r['p_group_x_time'] for r in s2_rows):.3f}); "
        f"{n_sig_grp}/{len(s2_rows)} Group main effects < 0.05 (p = {min(r['p_group'] for r in s2_rows):.3f} to {max(r['p_group'] for r in s2_rows):.3f})"
    )
    print(
        f"   Table 4 4-week between-group gait tests: {n_sig_w4}/{len(t4_rows)} < 0.05 "
        f"(p = {min(r['p_w4'] for r in t4_rows):.2f} to {max(r['p_w4'] for r in t4_rows):.2f})"
    )
    for r in [x for x in t4_rows if x["task"] == "Dual task"]:
        print(f"     Dual-task {r['metric']}: PG {r['pg_pct']:+.2f}% vs IG {r['ig_pct']:+.2f}% (4-wk p = {r['p_w4']:.2f})")
    print(
        f"   Table 4 SE-vs-SD cross-check against CT.gov SDs: ratios = "
        f"{ct_sc_sd / t4_sc_disp:.2f}x (single cadence), {ct_ds_sd / t4_ds_disp:.2f}x (single double support), "
        f"{ct_dc_sd / t4_dc_disp:.2f}x (dual cadence)"
    )
    print(f"   CT.gov duplicate entries across arms: {len(dup_means)} identical means, {len(dup_spreads)} identical spreads")

    mde_nom = TTestIndPower().solve_power(effect_size=None, nobs1=12, alpha=0.05, power=0.80, ratio=13 / 12)
    print(f"\nPower (12 vs 13 analyzed, two-sided 80% power): nominal MDE80 = {mde_nom:.2f} SD")
    print(f"Runtime: {time.perf_counter() - t0:.1f} s | Peak memory: {peak_memory_mib():.1f} MiB")


if __name__ == "__main__":
    main()
