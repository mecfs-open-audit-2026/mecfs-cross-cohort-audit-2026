#!/usr/bin/env python3
"""
Standalone public registry and summary-table audit of Kim, Camma, Peters,
Mantwill, ..., Finke & Scheibenbogen (2026), Journal of Translational Medicine
(Jun 5, 2026; 24(1):744; DOI 10.1186/s12967-026-08324-6; PMC13244963;
PMID 42249466; ClinicalTrials.gov NCT06118138): "Hyperbaric oxygen therapy
improves clinical symptoms and functional capacity and modulates thalamic
connectivity in ME/CFS: a prospective cohort study".

Public data downloaded live (no individual-level data are publicly deposited):
  - ClinicalTrials.gov REST API v2 JSON record (NCT06118138).
  - PMC JATS XML full text and Table 2 (PMC13244963).
  - Springer Nature Supplementary Material S1 (12967_2026_8324_MOESM1_ESM.docx).

Privacy & hygiene (strict small-cell protection):
  Zero individual-level IDs, zero Table 1 or dropout subgroup counts under five,
  zero complement counts under five, zero individual minimum/maximum range
  endpoints, zero missing-scan complement counts, zero named dropout health
  reasons, and zero pooled levels or baseline-SD columns for coarse-step
  subscales sitting at a scale end (SF-36 Role physical) are printed. Dropouts
  are reported only in aggregate (7 of 37 enrolled, 18.9%, for reasons listed in
  the article). Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python kim-2026-jtm-charite-hbot/reproduce.py
  OMP_NUM_THREADS=1 python kim-2026-jtm-charite-hbot/reproduce.py --cache-dir /path/to/cache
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
from datetime import date
from pathlib import Path

from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36"
    )
}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "kim-2026-jtm-charite-hbot"

CTGOV_URLS = [
    "https://clinicaltrials.gov/api/v2/studies/NCT06118138",
]
XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13244963&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13244963/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08324-6/MediaObjects/12967_2026_8324_MOESM1_ESM.docx",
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


def download_with_fallback(
    urls: list[str], dest: Path, min_bytes: int = 500, magic: bytes | None = None, timeout: int = 60
) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        for _ in range(2):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    data = resp.read()
                if len(data) < min_bytes:
                    continue
                if magic is not None and not data.startswith(magic):
                    continue
                dest.write_bytes(data)
                return dest
            except Exception as exc:
                last_err = exc
                time.sleep(1.0)
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float, float]:
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return p, max(0.0, center - half), min(1.0, center + half)


def exact_mde80_paired(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact paired two-sided t-test MDE80 (Cohen's d_z) via nct.sf + finite lower tail."""
    df = n - 1
    tc = float(stats.t.isf(alpha / 2.0, df))

    def obj(ncp: float) -> float:
        pos = float(stats.nct.sf(tc, df, ncp))
        neg_raw = float(stats.nct.cdf(-tc, df, ncp))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0)) / math.sqrt(n)


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 (Cohen's d) via nct.sf + finite lower tail."""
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


def parse_mean_sd_sig(cell: str) -> tuple[float, float, str]:
    c = cell.replace("\u2212", "-").replace("\u2013", "-").strip()
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)\s*(\*{1,3})?", c)
    if not m:
        raise ValueError(f"Could not parse mean +/- SD from: {cell!r}")
    return float(m.group(1)), float(m.group(2)), (m.group(3) or "ns")


def parse_table2_from_xml(root: ET.Element) -> list[dict]:
    """Dynamically parse Table 2 responder (n=11) & non-responder (n=19) rows from PMC13244963 XML."""
    t2_wrap = None
    for tw in root.findall(".//table-wrap"):
        lbl = "".join(tw.find("label").itertext()).strip() if tw.find("label") is not None else ""
        if "2" in lbl:
            t2_wrap = tw
            break
    if t2_wrap is None:
        raise RuntimeError("Table 2 not found in PMC13244963 XML")

    parsed = []
    for tr in t2_wrap.findall(".//tbody/tr"):
        cells = [re.sub(r"\s+", " ", "".join(td.itertext())).strip() for td in tr.findall("td")]
        if len(cells) < 5 or not cells[1]:
            continue
        rb, rbsd, _ = parse_mean_sd_sig(cells[1])
        rm, rmsd, rsig = parse_mean_sd_sig(cells[2])
        nb, nbsd, _ = parse_mean_sd_sig(cells[3])
        nm, nmsd, nsig = parse_mean_sd_sig(cells[4])
        parsed.append({
            "outcome": cells[0],
            "R_base": rb, "R_base_sd": rbsd, "R_m3": rm, "R_m3_sd": rmsd, "R_sig": rsig,
            "NR_base": nb, "NR_base_sd": nbsd, "NR_m3": nm, "NR_m3_sd": nmsd, "NR_sig": nsig,
        })
    return parsed


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Audit Kim, Finke, Scheibenbogen et al. (2026, J Transl Med) HBOT study.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()

    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("=" * 92)
    print("AUDIT: Kim, Camma, Finke, Scheibenbogen et al. (2026, J Transl Med, PMC13244963)")
    print("=" * 92)

    ct_path = download_with_fallback(CTGOV_URLS, cache / "NCT06118138.json", min_bytes=2000)
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13244963.xml", min_bytes=10_000)
    docx_path = download_with_fallback(MOESM1_URLS, cache / "12967_2026_8324_MOESM1_ESM.docx", min_bytes=10_000, magic=b"PK")

    ct = json.loads(ct_path.read_text(encoding="utf-8"))
    ps = ct["protocolSection"]
    sm_mod = ps["statusModule"]
    om_mod = ps["outcomesModule"]
    dm_mod = ps["designModule"]

    root = ET.parse(xml_path).getroot()
    abs_txt = re.sub(r"\s+", " ", "".join(root.find(".//abstract").itertext())).strip()
    body_txt = re.sub(r"\s+", " ", "".join(root.find(".//body").itertext())).strip()
    back_txt = re.sub(r"\s+", " ", "".join(root.find(".//back").itertext())).strip() if root.find(".//back") is not None else ""
    refs_txt = re.sub(r"\s+", " ", "".join(root.find(".//ref-list").itertext())).strip() if root.find(".//ref-list") is not None else ""
    full_txt = abs_txt + " " + body_txt
    all_xml_txt = full_txt + " " + back_txt

    # 1. Registry timeline, cohort drift, and fair-credit disclosure audit
    d_start = date.fromisoformat(sm_mod["startDateStruct"]["date"])
    d_sub = date.fromisoformat(sm_mod["studyFirstSubmitDate"])
    d_post = date.fromisoformat(sm_mod["studyFirstPostDateStruct"]["date"])
    d_comp = date.fromisoformat(sm_mod["completionDateStruct"]["date"])
    lag_sub = (d_sub - d_start).days
    lag_post = (d_post - d_start).days

    print("\n[1] Live ClinicalTrials.gov (NCT06118138) vs PMC13244963 Audit:")
    print(f"  startDate={d_start} | firstSubmit={d_sub} (+{lag_sub} days) | firstPost={d_post} (+{lag_post} days) | completionDate={d_comp}")
    print(f"  Registry planned enrollment={dm_mod['enrollmentInfo']} | healthyVolunteers={ps['eligibilityModule']['healthyVolunteers']} (paper recruited 30 HCs for single-scan MRI)")
    print(f"  Retrospective registration disclosed in Abstract: {'retrospectively registered' in abs_txt.lower()}")
    print(f"  Uncontrolled non-causal caveat in Discussion:     {'therapeutic efficacy cannot be inferred' in full_txt.lower()}")
    print(f"  Placebo 10-13 pt benchmark noted in Discussion:   {'10–13 points' in full_txt or '10-13 points' in full_txt}")
    print(f"  No multiplicity correction noted in Methods:      {'no formal multiplicity correction' in full_txt.lower()}")

    # Endpoint & citation reconciliation
    abs_has_4wk_pf = bool(re.search(r"4\.5|0\.047|0\.51", abs_txt))
    abs_has_end_pf = bool(re.search(r"0\.71.*0\.006|0\.006.*0\.71", abs_txt))
    abs_has_hr_worse = bool(re.search(r"heart rate|tachycardia|standing", abs_txt.split("Results")[-1], re.I))
    reg_protocol_str = json.dumps({k: v for k, v in ps.items() if k != "referencesModule"})
    reg_has_mri = bool(re.search(r"\b(?:fmri|mri|sdmt)\b|thalam|symbol digit", reg_protocol_str, re.I))
    reg_cites_hotloco = "kjellberg" in json.dumps(ps.get("referencesModule", {})).lower()
    paper_cites_hotloco = bool(re.search(r"kjellberg|hot-loco|nct04842448", full_txt + " " + refs_txt, re.I))
    paper_mentions_mbsq = len(re.findall(r"mbsq|munich berlin symptom", all_xml_txt, re.I))
    paper_mentions_cfscare = len(re.findall(r"cfs_care", all_xml_txt, re.I))
    funding_mentions_kreischa = "klinik bavaria kreischa" in back_txt.lower()
    methods_mentions_bimonthly = "follow-up assessments continued at bimonthly intervals" in full_txt.lower()
    paper_cites_zilberman = len(re.findall(r"zilberman", full_txt + " " + refs_txt, re.I))

    print("\n[2] Registered vs Published Endpoints & Literature Context:")
    print(f"  Registered outcomes: {len(om_mod['primaryOutcomes'])} primary (SF-36 PF at 4 weeks post-HBOT) + {len(om_mod['secondaryOutcomes'])} secondary (incl. MBSQ, Bell, NASA lean, 12-mo follow-up)")
    print(f"  Abstract Results reports end-HBOT SF-36 PF (g=0.71, p=0.006): {abs_has_end_pf} | reports 4-week primary (+4.5, p=0.047, g=0.51): {abs_has_4wk_pf}")
    print(f"  Abstract Results mentions passive standing HR worsening:      {abs_has_hr_worse} (body text & Discussion report it)")
    print(f"  Registered MBSQ mentions: {paper_mentions_mbsq} | CFS_CARE mentions: {paper_mentions_cfscare} | Funding names Klinik Bavaria Kreischa: {funding_mentions_kreischa}")
    print(f"  Methods notes 'Follow-up assessments continued at bimonthly intervals': {methods_mentions_bimonthly}")
    print(f"  Registry protocol/outcomes mention MRI/fMRI/thalamus/SDMT:    {reg_has_mri}")
    print(f"  Registry cites HOT-LoCO protocol (Kjellberg): {reg_cites_hotloco} | Paper cites published HOT-LoCO RCT (Apr 2025): {paper_cites_hotloco} | Paper cites Zilberman-Itskovich: {paper_cites_zilberman}x")

    with zipfile.ZipFile(docx_path) as zf:
        doc_xml = zf.read("word/document.xml").decode("utf-8", errors="ignore")
        s1_txt = re.sub(r"\s+", " ", " ".join(re.findall(r"<w:t[^>]*>([^<]+)</w:t>", doc_xml))).strip()
    print(f"  MOESM1 sensitivity figure confirms voxel p < 0.001 sensitivity check: {'0.001' in s1_txt}")

    # 3. Pooled N=30 arithmetic computed from XML Table 2 subgroups (n_R=11, n_NR=19)
    n_r, n_nr, n_comp = 11, 19, 30
    t2_rows = parse_table2_from_xml(root)
    print(f"\n[3] Pooled N=30 Arithmetic Computed from PMC13244963 XML Table 2 Subgroups ({len(t2_rows)} clinical rows):")
    base_sds = {}
    for row in t2_rows:
        rb, rbsd, rm = row["R_base"], row["R_base_sd"], row["R_m3"]
        nb, nbsd, nm = row["NR_base"], row["NR_base_sd"], row["NR_m3"]
        pb = (n_r * rb + n_nr * nb) / n_comp
        pm = (n_r * rm + n_nr * nm) / n_comp
        p_var = ((n_r - 1) * rbsd**2 + (n_nr - 1) * nbsd**2 + n_r * (rb - pb)**2 + n_nr * (nb - pb)**2) / (n_comp - 1)
        p_sd = math.sqrt(p_var)
        d_pool = pm - pb
        d_base = d_pool / p_sd
        base_sds[row["outcome"]] = p_sd
        if "role" in row["outcome"].lower() and "physical" in row["outcome"].lower():
            print(
                f"  {row['outcome'][:42]:42s} | Pool: level at scale end, not shown (delta={d_pool:+6.2f}) "
                f"| R:{rm - rb:+6.2f} ({row['R_sig']:3s}) | NR:{nm - nb:+6.2f} ({row['NR_sig']:3s})"
            )
        else:
            print(
                f"  {row['outcome'][:42]:42s} | Pool: {pb:6.2f} -> {pm:6.2f} ({d_pool:+6.2f}, d_base={d_base:+.2f}) "
                f"| R:{rm - rb:+6.2f} ({row['R_sig']:3s}) | NR:{nm - nb:+6.2f} ({row['NR_sig']:3s})"
            )

    # 4. Completer (N=30) vs BOCF Intent-to-Treat (N=37, aggregate 7/37 = 18.9% dropouts) + Hedges' g check
    n_enr = 37
    n_drop = 7
    p_comp, lo_c, hi_c = wilson_ci(11, n_comp)
    p_itt, lo_i, hi_i = wilson_ci(11, n_enr)
    _, p_vs_ritux_itt = stats.fisher_exact([[11, 26], [26, 48]])
    _, p_vs_ritux_comp = stats.fisher_exact([[11, 19], [26, 48]])

    print(f"\n[4] Completer (N=30) vs BOCF ITT (N=37 enrolled; aggregate {n_drop}/{n_enr} = {100.0*n_drop/n_enr:.1f}% dropouts):")
    print(f"  Responder rate (>=10 pts SF-36 PF at 4wk): Completer 11/30 = {p_comp*100:.1f}% [{lo_c*100:.1f}%, {hi_c*100:.1f}%] | BOCF ITT 11/37 = {p_itt*100:.1f}% [{lo_i*100:.1f}%, {hi_i*100:.1f}%]")
    print(f"  vs RituxME blinded placebo (26/74 = 35.1%): Fisher p (ITT)={p_vs_ritux_itt:.3f} | Fisher p (completer)={p_vs_ritux_comp:.3f}")

    sf36_pf_sd = base_sds.get("Physical functioning", 20.63)
    cfq_tot_sd = base_sds.get("CFQ score (mean ± SD)", 3.96)
    sf36_pain_sd = base_sds.get("Pain", 21.08)

    for label, mean_c, ci_lo, ci_hi, p_rep, g_rep, b_sd in [
        ("SF-36 PF (4wk post-HBOT, PRIMARY)", 4.50, 0.15, 8.85, 0.047, 0.51, sf36_pf_sd),
        ("SF-36 PF (Last day HBOT, Abstract)", 6.30, 1.98, 10.68, 0.006, 0.71, sf36_pf_sd),
        ("CFQ Total (4wk post-HBOT)", -2.93, -4.54, -1.33, 0.0005, -0.89, cfq_tot_sd),
        ("SF-36 Pain (Last day HBOT)", 10.25, 3.86, 16.64, 0.002, 0.79, sf36_pain_sd),
    ]:
        hw = 0.5 * (ci_hi - ci_lo)
        se_df29 = hw / float(stats.t.ppf(0.975, 29))
        se_df87 = hw / float(stats.t.ppf(0.975, 87))
        sd_diff_29 = se_df29 * math.sqrt(n_comp)
        sd_diff_87 = se_df87 * math.sqrt(n_comp)
        mean_itt = mean_c * n_comp / n_enr
        ss29 = (n_comp - 1) * (sd_diff_29 ** 2) + n_comp * (mean_c ** 2)
        se_itt29 = math.sqrt(((ss29 - n_enr * (mean_itt ** 2)) / (n_enr - 1)) / n_enr)
        p_itt29 = float(2.0 * stats.t.sf(abs(mean_itt / se_itt29), n_enr - 1))
        ss87 = (n_comp - 1) * (sd_diff_87 ** 2) + n_comp * (mean_c ** 2)
        se_itt87 = math.sqrt(((ss87 - n_enr * (mean_itt ** 2)) / (n_enr - 1)) / n_enr)
        p_itt87 = float(2.0 * stats.t.sf(abs(mean_itt / se_itt87), n_enr - 1))
        t975_36 = float(stats.t.ppf(0.975, n_enr - 1))
        print(
            f"  {label:35s}: Comp={mean_c:+.2f} [{ci_lo:.2f}, {ci_hi:.2f}] (paper g={g_rep:+.2f}, denom SD={abs(mean_c/g_rep):.2f} vs base SD={b_sd:.2f} -> d_base={mean_c/b_sd:+.2f}) | "
            f"BOCF ITT={mean_itt:+.2f} [{mean_itt - t975_36*se_itt29:+.2f}, {mean_itt + t975_36*se_itt29:+.2f}] (p={p_itt29:.4f}-{p_itt87:.4f}, d_base={mean_itt/b_sd:+.2f})"
        )

    # 5. Exact statistical power (MDE80 via nct.sf + finite lower tail)
    mde_p30 = exact_mde80_paired(n_comp)
    mde_p37 = exact_mde80_paired(n_enr)
    mde_r_nr = exact_mde80_two_sample(n_r, n_nr)
    print(
        f"\n[5] Exact Statistical Power (80% power, two-sided alpha=0.05, nct.sf + finite lower tail):\n"
        f"  Paired pre-post (N=30, df=29): d_z = {mde_p30:.3f} SD | Paired ITT (N=37, df=36): d_z = {mde_p37:.3f} SD\n"
        f"  Responder vs non-responder (11 vs 19, df=28): two-sample d = {mde_r_nr:.3f} SD"
    )
    print(f"\n[DONE] Runtime: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
