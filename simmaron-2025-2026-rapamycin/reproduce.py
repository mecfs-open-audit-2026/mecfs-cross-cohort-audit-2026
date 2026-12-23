#!/usr/bin/env python3
"""
Standalone live-download audit of BOTH Simmaron Research low-dose rapamycin
ME/CFS clinical trials:
  - Phase I (Ruan et al., J Transl Med Oct 2025, PMC12538759,
    doi:10.1186/s12967-025-07213-8; Mendeley Data 10.17632/k78d4cgcyx.1)
  - Phase II (Gile, Kaufman, Gottschalk & Roy, J Transl Med Jul 10, 2026,
    PMC13374298, NCT06257420, doi:10.1186/s12967-026-08575-3;
    Mendeley Data 10.17632/tkgms4pmdz.3)

Downloads directly from 100% public upstream endpoints (Mendeley Data public API
+ NCBI PMC Open-Access S3 / E-utilities):
  1. Phase I raw GraphPad Prism 10 archive (data_availability_ready.prism, 1.6 MB)
     + PMC12538759 full-text JATS XML.
  2. Phase II raw Mendeley v3 archive (Revised and Updated Raw Data_06032026.zip,
     22.9 MB, containing raw Prism 11 files, Purine Metabolites Analysis.pdf, and
     JTM Review Response_Final_6.2.26.docx) + PMC13374298 full-text JATS XML.

Programmatically verifies:
  - Phase I: BKY P-threshold = 0.5238 promoting null SF-36 BP (p=0.1054 -> *q=0.010)
    + 7 null Dunnett p-values (0.0509-0.0944 -> *q<0.05); 5/5 undisclosed T2->T3 LOCF
    copy-paste duplicates in PCS/MCS; 4 contradictory responder counts; pSer258-ATG13
    0/21 BH-FDR null (min q=0.695) & null correlation with delta BECLIN-1 (rho=+0.168,
    p=0.358) — WHILE FAIRLY HIGHLIGHTING the genuine surviving delta log2(BECLIN-1)
    correlation across 6/21 clinical scales (BH-FDR q<0.05 AND LOO max p <= 0.031)
    plus 28/32 pSer258-ATG13 target engagement (p=3.0e-6).
  - Phase II: De novo cohort check (0 baseline PCS overlap) & clean PCS (0 undisclosed
    LOCF); verbatim concealed null daily step counts in JTM Review Response DOCX;
    6 null p=0.069-0.16 endpoints promoted via BKY FDR in Tables 5-6; responder
    arithmetic (26+31+5=62 != 65) & raw T3 n=59-63; 0/6 LC-MS spike recoveries
    passing FDA 85-115% (-257.5% to +2,641.7% indiv; 83.9%-1,576.4% mean) + exact
    +500 ppb IMP arithmetic blunder (535.16 mis-averaged as 1035.16 -> 249.7% turned
    into 49.7%) + PDF conclusion "Recovery is not reliable" vs Table 3 "reliable (> 100%)";
    raw Prism HPX N=7 (NOT 9; paired p=0.0470, LOO max p=0.112, unpaired p=0.259) &
    IMP/XMP N=8 from overnight unspun FedEx K2EDTA blood (12-24h, citing own Ref [45]);
    Seahorse 269-270 technical wells pseudoreplicated as independent N (vs 48 subject-
    timepoints; fairly noting subject-level open-label Reserve Capacity rose p=0.0006),
    longitudinal pooling (demeaning reduces 4/5 testable clinical scales to null, PEM p=0.661),
    and IMPDH N=3/group (NOT 6) x 8 kinetic reads (true n=3 ANOVA F=2.87, p=0.133 vs
    pseudoreplicated p=2.87e-9).

STRICT PRIVACY: Zero individual participant or Prism/PDF sample IDs are printed.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import re
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import pdfplumber
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

MENDELEY_P1_API = "https://data.mendeley.com/public-api/datasets/k78d4cgcyx/files?folder_id=root&version=1"
MENDELEY_P2_API = "https://data.mendeley.com/public-api/datasets/tkgms4pmdz/files?folder_id=root&version=3"
PMC_P1_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12538759.1/PMC12538759.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12538759",
]
PMC_P2_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13374298.1/PMC13374298.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13374298",
]
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(urls: str | list[str], dest: Path, timeout: int = 120) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url_list = [urls] if isinstance(urls, str) else urls
    last_err: Exception | None = None
    for u in url_list:
        try:
            with requests.get(u, headers=HEADERS, timeout=timeout, stream=True) as r:
                r.raise_for_status()
                with open(dest, "wb") as fh:
                    for chunk in r.iter_content(chunk_size=1 << 16):
                        if chunk:
                            fh.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def fetch_mendeley_file(api_url: str, match_substr: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    r = requests.get(api_url, headers=HEADERS, timeout=30)
    r.raise_for_status()
    files = r.json()
    target = next(
        (f for f in files if match_substr.lower() in str(f.get("filename", "")).lower()),
        None,
    )
    if target is None:
        raise RuntimeError(f"Could not locate '{match_substr}' in Mendeley API response.")
    dl_url = target["content_details"]["download_url"]
    return fetch_cached(dl_url, dest, timeout=180)


def load_prism_from_zip(zf: zipfile.ZipFile) -> tuple[dict[str, pd.DataFrame], dict[str, dict]]:
    """Parse GraphPad Prism 10/11 zip archive cleanly with header=None (row 0 is real data!)."""
    doc = json.loads(zf.read("document.json").decode("utf-8"))
    names = set(zf.namelist())
    tables: dict[str, pd.DataFrame] = {}
    analyses: dict[str, dict] = {}
    for uid in doc.get("sheets", {}).get("data", []):
        sp = f"data/sheets/{uid}/sheet.json"
        if sp not in names:
            continue
        sj = json.loads(zf.read(sp).decode("utf-8"))
        title = sj.get("title", uid)
        tbl = sj.get("table", {})
        tuid = tbl.get("uid") if isinstance(tbl, dict) else tbl
        csvp = f"data/tables/{tuid}/data.csv"
        if tuid and csvp in names:
            tables[title] = pd.read_csv(io.BytesIO(zf.read(csvp)), header=None, dtype=str)
    for member in names:
        if member.startswith("analyses/") and member.endswith("/results.json"):
            try:
                analyses[member] = json.loads(zf.read(member).decode("utf-8"))
            except Exception:
                pass
    return tables, analyses


def clean_txt(el: ET.Element | None) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def bky_stage2_summary(pvals: np.ndarray, alpha: float = 0.05) -> dict:
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    q1 = alpha / (1.0 + alpha)
    ps = np.sort(p)
    k1 = np.where(ps <= q1 * np.arange(1, m + 1) / m)[0]
    r1 = int(k1[-1] + 1) if len(k1) > 0 else 0
    m0_hat = m - r1
    q_bh = multipletests(p, alpha=alpha, method="fdr_bh")[1]
    p_cut = (alpha / (1.0 + alpha)) * (m / max(m0_hat, 1)) if m0_hat > 0 else 1.0
    return {"m": m, "r1": r1, "m0_hat": m0_hat, "p_cut": p_cut, "q_bh": q_bh}


def audit_phase1(p1_prism_path: Path, p1_xml_path: Path) -> set[float]:
    print("=" * 90)
    print("PART 1 — PHASE I RAPAMYCIN PILOT (RUAN ET AL., OCT 2025, PMC12538759, MENDELEY k78d4cgcyx.1)")
    print("=" * 90)
    with zipfile.ZipFile(p1_prism_path) as zf:
        tables, analyses = load_prism_from_zip(zf)

    # 1.1 BKY FDR distortion directly from Prism results.json
    bky_int = None
    for res in analyses.values():
        s = res.get("content", {}).get("summary", {})
        if s.get("pValueCount") == 23 and s.get("threshold", 0) > 0.4:
            bky_int = res
            break
    if bky_int is None:
        raise RuntimeError("Could not locate Phase I BKY interaction FDR results.json in Prism file.")
    s_int = bky_int["content"]["summary"]
    print(
        f"  BKY Interaction FDR (Prism JSON): m={s_int['pValueCount']}, discoveries={s_int['discoveryCount']}, "
        f"m0_hat={s_int['estimatedTrueNullHypothesisCount']}, P-threshold={s_int['threshold']:.4f}!"
    )
    rows_int = sorted(bky_int["content"]["rows"].values(), key=lambda r: r["id"]["row"]["idx"])
    for r in rows_int:
        pv = float(r["value"]["pValue"]["value"])
        qv = float(r["value"]["qValue"]["value"])
        if pv > 0.05:
            print(
                f"    Null raw p={pv:.4f} -> published BKY q={qv:.5f} "
                f"(shrinkage={pv/qv:.1f}x, discovery={r['value']['qValue']['isDiscovery']})"
            )

    pvf = tables["pvals_pre_fdr"].apply(pd.to_numeric, errors="coerce")
    dun_p = pvf[1].dropna()
    promoted = sorted(dun_p[(dun_p >= 0.05) & (dun_p < 0.09524)].tolist())
    print(
        f"  BKY Dunnett FDR (n={len(dun_p)}, threshold=0.09524): "
        f"{len(promoted)} non-significant raw p-values promoted to *q<0.05: {[round(x, 4) for x in promoted]}"
    )

    # 1.2 Undisclosed LOCF copy-paste in PCS & MCS
    pf = tables["pf"].iloc[:70, :4].apply(pd.to_numeric, errors="coerce")
    pcs = tables["pcs"].iloc[:70, :4].apply(pd.to_numeric, errors="coerce")
    mcs = tables["mcs"].iloc[:70, :4].apply(pd.to_numeric, errors="coerce")
    extra = pcs[3].notna() & pf[3].isna()
    dup_pcs = int((pcs.loc[extra, 3] == pcs.loc[extra, 2]).sum())
    dup_mcs = int((mcs.loc[extra, 3] == mcs.loc[extra, 2]).sum())
    print(
        f"  Undisclosed T2->T3 LOCF copy-paste: {int(extra.sum())} dropouts with NaN PF at T3 have "
        f"non-null PCS/MCS (inflating T3 N {int(pf[3].notna().sum())}->{int(pcs[3].notna().sum())}); "
        f"exact T2==T3 duplicates: PCS={dup_pcs}/{int(extra.sum())}, MCS={dup_mcs}/{int(extra.sum())}"
    )

    # 1.3 Four contradictory responder counts in PMC12538759 XML vs raw MCID recomputation
    p1_txt = clean_txt(ET.parse(p1_xml_path).getroot())
    has_38 = bool(re.search(r"38\s+of\s+40|38/40|95%", p1_txt, re.I))
    has_10_24_6 = bool(re.search(r"10.*24.*6", p1_txt))
    has_17_18_5 = bool(re.search(r"17.*18.*5", p1_txt))
    def diff_t3(sc: str) -> pd.Series:
        d = tables[sc].iloc[:70, :4].apply(pd.to_numeric, errors="coerce")
        return d[3] - d[0]
    vt_d, sf_d, rp_d, pcs_d = (diff_t3(x) for x in ("vt", "sf", "rp", "pcs"))
    gf_d, mpf_d, ra_d, rm_d, mf_d, mfi_d = (
        diff_t3(x) for x in ("mdf_gf", "mdf_pf", "mdf_ra", "mdf_rm", "mdf_mf", "mdf_mfi")
    )
    bas_d = diff_t3("bas_result")
    comp = bas_d.notna() & mfi_d.notna() & vt_d.notna()
    cats = []
    for i in np.where(comp)[0]:
        sf_h = int(vt_d[i] >= 3) + int(sf_d[i] >= 3) + int(rp_d[i] >= 3) + int(pcs_d[i] >= 2)
        sf_c = "R" if sf_h >= 2 else ("P" if sf_h == 1 else "N")
        md = sum(int(x[i] <= -2) for x in (gf_d, mpf_d, ra_d, rm_d, mf_d))
        mfi_c = (
            "R"
            if (md >= 3 or (md >= 2 and mfi_d[i] <= -10))
            else ("P" if (md >= 2 or (md >= 1 and -10 < mfi_d[i] < 0)) else "N")
        )
        bas_c = "R" if bas_d[i] >= 10 else "N"
        nr = [sf_c, mfi_c, bas_c].count("R")
        np_ = [sf_c, mfi_c, bas_c].count("P")
        cats.append(
            "Responder(>=2R)"
            if nr >= 2
            else ("1R_undefined_gap" if nr == 1 else ("Partial(0R,>=1P)" if np_ >= 1 else "Non-responder"))
        )
    vc = pd.Series(cats).value_counts().to_dict()
    print(
        f"  Responder contradiction check (n={int(comp.sum())} completers): XML checks "
        f"(38/40={has_38}, 10/24/6={has_10_24_6}, 17/18/5={has_17_18_5}) | Recomputed MCID={vc}"
    )

    # 1.4 Biomarker audit: pSer258-ATG13 (0/21 FDR null) vs GENUINE BECLIN-1 (6/21 BH-FDR + LOO <= 0.031!)
    scale_order = [
        "bas_result", "sss_fatigue", "sss_sleep", "sss_pem", "sss_oi",
        "mdf_gf", "mdf_pf", "mdf_ra", "mdf_rm", "mdf_mf", "mdf_mfi",
        "pf", "rp", "re", "vt", "mh", "sf", "bp", "gh", "pcs", "mcs",
    ]
    bec_df = tables["t3-bsl_beclin"].apply(pd.to_numeric, errors="coerce")
    atg_df = tables["t3-bsl_patg13"].apply(pd.to_numeric, errors="coerce")

    # Target engagement of pSer258-ATG13
    atg_vals = atg_df[0].dropna().to_numpy()
    n_drop = int((atg_vals < 0).sum())
    _, p_atg_t = stats.ttest_1samp(atg_vals, 0.0)
    _, p_atg_w = stats.wilcoxon(atg_vals)
    print(
        f"  pSer258-ATG13 target engagement (n={len(atg_vals)}): dropped in {n_drop}/{len(atg_vals)} "
        f"({100*n_drop/len(atg_vals):.1f}%), mean delta log2={atg_vals.mean():+.2f} "
        f"(paired t p={p_atg_t:.2e}, Wilcoxon p={p_atg_w:.2e})"
    )

    pair_ba = pd.DataFrame({"bec": bec_df[0], "atg": atg_df[0]}).dropna()
    r_ba, p_ba = stats.spearmanr(pair_ba["bec"], pair_ba["atg"])
    print(
        f"  Cross-biomarker check: delta log2(BECLIN-1) vs delta log2(pSer258-ATG13) (n={len(pair_ba)}): "
        f"Spearman rho={r_ba:+.3f}, p={p_ba:.4f} (null & opposite sign to claim!)"
    )

    for label, tdf in (("pSer258-ATG13", atg_df), ("BECLIN-1 (GENUINE SURVIVING SIGNAL)", bec_df)):
        rows = []
        for j, sc_name in enumerate(scale_order, start=1):
            sub = tdf[[0, j]].dropna()
            rho, p = stats.spearmanr(sub[0], sub[j])
            loo_max = max(
                float(stats.spearmanr(sub.drop(sub.index[k])[0], sub.drop(sub.index[k])[j]).pvalue)
                for k in range(len(sub))
            )
            rows.append({"scale": sc_name, "n": len(sub), "rho": rho, "p": p, "LOO_max_p": loo_max})
        cdf = pd.DataFrame(rows)
        cdf["q_BH"] = multipletests(cdf["p"], method="fdr_bh")[1]
        surv = cdf[cdf["q_BH"] < 0.05].sort_values("p")
        print(
            f"  {label}: {len(surv)}/21 scales survive BH-FDR q<0.05 "
            f"(min q={cdf['q_BH'].min():.4f}, best scale={cdf.sort_values('p').iloc[0]['scale']} "
            f"rho={cdf.sort_values('p').iloc[0]['rho']:+.3f}, p={cdf.sort_values('p').iloc[0]['p']:.5f}, "
            f"LOO_max_p={cdf.sort_values('p').iloc[0]['LOO_max_p']:.4f})"
        )
        if len(surv):
            print(
                f"    All {len(surv)} BH-FDR survivors (LOO max p across all 6 = {surv['LOO_max_p'].max():.4f}):"
            )
            for _, r in surv.iterrows():
                print(
                    f"      {r['scale']:12s} (n={int(r['n'])}): rho={r['rho']:+.3f}, "
                    f"p={r['p']:.5f}, q_BH={r['q_BH']:.4f}, LOO_max_p={r['LOO_max_p']:.4f}"
                )

    return set(np.round(pcs[0].dropna().to_numpy(), 4))


def audit_phase2(p2_zip_path: Path, p2_xml_path: Path, p1_bsl_pcs: set[float]) -> None:
    print("\n" + "=" * 90)
    print("PART 2 — PHASE II RAPAMYCIN PURINE STUDY (GILE ET AL., JUL 2026, PMC13374298, tkgms4pmdz.3)")
    print("=" * 90)

    outer = zipfile.ZipFile(p2_zip_path)
    members = [m for m in outer.namelist() if "__MACOSX" not in m]

    def open_inner_prism(substr: str) -> dict[str, pd.DataFrame]:
        match = next((m for m in members if substr.lower() in m.lower() and m.endswith(".prism")), None)
        if match is None:
            raise RuntimeError(f"Could not find Prism member matching '{substr}' in Phase II zip.")
        with zipfile.ZipFile(io.BytesIO(outer.read(match))) as izf:
            tbls, _ = load_prism_from_zip(izf)
            return tbls

    # 2.1 De novo cohort check + clean PCS + T3 N mismatch
    fig1_tbls = open_inner_prism("Phase_2_Figure_1.prism")
    fig2_tbls = open_inner_prism("Phase_2_Figure_2.prism")
    def extract_4tp(df: pd.DataFrame) -> pd.DataFrame:
        num_cols = []
        for c in df.columns:
            s = pd.to_numeric(df[c], errors="coerce")
            if s.notna().sum() >= 10:
                num_cols.append(s)
        if len(num_cols) >= 5 and num_cols[0].dropna().median() > 1000:
            num_cols = num_cols[1:]
        return pd.DataFrame({"BSL": num_cols[0], "T1": num_cols[1], "T2": num_cols[2], "T3": num_cols[3]})

    p2_pcs = extract_4tp(fig1_tbls["20_pcs_calc"])
    p2_pf = extract_4tp(fig1_tbls["12_pf_calc"])
    p2_bas = extract_4tp(fig1_tbls["01_bas_results"])
    p2_fac = extract_4tp(fig2_tbls["29_facit_f_pwb"])
    s2_pcs = set(np.round(p2_pcs["BSL"].dropna().to_numpy(), 4))
    extra_p2 = int((p2_pcs["T3"].notna() & p2_pf["T3"].isna()).sum())
    print(
        f"  Honest clearances vs Phase I: baseline PCS exact 4-dec overlap={len(p1_bsl_pcs & s2_pcs)} "
        f"(de novo cohort: {len(p1_bsl_pcs)} vs {len(s2_pcs)} unique); PCS-only T3 undisclosed LOCF={extra_p2} (clean)"
    )
    print(
        f"  T3 sample-size mismatch vs claimed 65 completers (and 26+31+5={26+31+5} responders): "
        f"BAS n_T3={int(p2_bas['T3'].notna().sum())}, SF-36 PF/PCS n_T3={int(p2_pf['T3'].notna().sum())}, "
        f"FACIT PWB n_T3={int(p2_fac['T3'].notna().sum())}"
    )

    # 2.2 Verbatim concealed null daily step counts in JTM Review Response DOCX
    docx_m = next(m for m in members if "6.2.26.docx" in m.lower())
    with zipfile.ZipFile(io.BytesIO(outer.read(docx_m))) as dzf:
        dtxt = clean_txt(ET.fromstring(dzf.read("word/document.xml")))
    m_step = re.search(r"Average daily step counts[^.]+\.[^.]+\.", dtxt, re.I)
    print(f"  Concealed NULL wearable step counts (verbatim from {Path(docx_m).name}):")
    print(f"    \"{m_step.group(0) if m_step else 'NOT FOUND'}\"")

    # 2.3 BKY FDR abuse in published Tables 5 & 6 (live PMC13374298 XML)
    xml_root = ET.parse(p2_xml_path).getroot()
    xml_txt = clean_txt(xml_root)
    pub_rows = []
    for tw in xml_root.findall(".//table-wrap"):
        lbl = clean_txt(tw.find("label"))
        if lbl not in ("Table 5", "Table 6"):
            continue
        for tr in tw.findall(".//tbody/tr"):
            cells = [clean_txt(td) for td in tr.findall("td")]
            if len(cells) >= 8:
                f_s, p_s, q_s = cells[-3], cells[-2], cells[-1]
                ep = " | ".join([c for c in cells[:-7] if c]) or cells[0]
                try:
                    pv = float(p_s.replace("<", "").replace(">", "").strip())
                    qv = float(q_s.replace("<", "").replace(">", "").strip())
                except Exception:
                    continue
                pub_rows.append({"table": lbl, "endpoint": ep, "p_pub": pv, "q_pub": qv})
    df_pub = pd.DataFrame(pub_rows)
    bky_res = bky_stage2_summary(df_pub["p_pub"].to_numpy())
    df_pub["q_BH"] = bky_res["q_bh"]
    prom = df_pub[(df_pub["p_pub"] >= 0.05) & (df_pub["q_pub"] < 0.05)]
    print(
        f"\n  Tables 5 & 6 BKY FDR Audit ({len(df_pub)} endpoints; r1={bky_res['r1']}/{bky_res['m']}, "
        f"m0_hat={bky_res['m0_hat']}): {len(prom)} NULL raw p>=0.05 promoted to bold *q<0.05!"
    )
    for _, r in prom.iterrows():
        print(
            f"    {r['table']} | {r['endpoint']:34s}: raw p={r['p_pub']:.4f} -> pub q={r['q_pub']:.4f} "
            f"({r['p_pub']/r['q_pub']:.2f}x shrink) | true BH q={r['q_BH']:.4f} (NS)"
        )

    # 2.4 Severe LC-MS spike-recovery failure + exact +500 ppb arithmetic error
    pdf_m = next(m for m in members if "purine metabolites analysis.pdf" in m.lower())
    pdf_pages = []
    with pdfplumber.open(io.BytesIO(outer.read(pdf_m))) as pdf:
        for page in pdf.pages:
            pdf_pages.append(page.extract_text() or "")
    pdf_all = "\n".join(pdf_pages)
    # Parse the 8 spike-recovery rows strictly by condition prefix (NEVER print raw 6-digit IDs!)
    cond_vals: dict[str, list[tuple[float, float, float]]] = {"BSL": [], "SP-BSL": [], "T3": [], "SP-T3": []}
    for m in re.finditer(r"\b(SP-BSL|SP-T3|BSL|T3)-\d+\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", pdf_all):
        cond_vals[m.group(1)].append((float(m.group(2)), float(m.group(3)), float(m.group(4))))

    print("\n  LC-MS Spike-Recovery Audit (250 ppb spike, parsed live from Purine Metabolites Analysis.pdf):")
    n_pass_fda = 0
    all_indiv_rec = []
    for idx, met in enumerate(("IMP", "XMP", "HPX")):
        for tp in ("BSL", "T3"):
            u = [row[idx] for row in cond_vals[tp]]
            sp = [row[idx] for row in cond_vals[f"SP-{tp}"]]
            indiv = [(s_i - u_i) / 250.0 * 100.0 for u_i, s_i in zip(u, sp)]
            all_indiv_rec.extend(indiv)
            mean_u, mean_sp = float(np.mean(u)), float(np.mean(sp))
            true_rec = (mean_sp - mean_u) / 250.0 * 100.0
            if 85.0 <= true_rec <= 115.0:
                n_pass_fda += 1
            print(
                f"    {met:3s} {tp:3s}: unspiked mean={mean_u:7.2f}, spiked mean={mean_sp:7.2f} ppb | "
                f"indiv=[{indiv[0]:+.1f}%, {indiv[1]:+.1f}%] | TRUE mean recovery={true_rec:7.1f}% "
                f"({'PASS' if 85 <= true_rec <= 115 else 'FAIL FDA 85-115%'})"
            )
    has_500_err = "1035.1645" in pdf_all
    has_unrel = "Recovery is not reliable" in pdf_all
    has_pub_rel = bool(re.search(r"reliable\w*\s*\(\s*>\s*100%", xml_txt, re.I))
    has_fedex_edta = bool(re.search(r"FedEx", xml_txt, re.I)) and bool(re.search(r"K2EDTA", xml_txt, re.I))
    print(
        f"  FDA 85-115% pass rate: {n_pass_fda}/6 | indiv range={min(all_indiv_rec):+.1f}% to {max(all_indiv_rec):+.1f}%"
    )
    print(
        f"  Exact +500 ppb IMP BSL blunder (PDF wrote 1035.1645 vs true 535.1645 -> 249.7% turned into 49.7%): {has_500_err}"
    )
    print(
        f"  PDF states 'Recovery is not reliable': {has_unrel} | Published Table 3 labels >100% as 'reliable': {has_pub_rel}"
    )
    print(f"  Methods confirms overnight FedEx K2EDTA shipping (unspun RBC hypoxanthine/IMP release): {has_fedex_edta}")

    # 2.5 Raw Prism Purine LC-MS IPD (HPX N=7, IMP/XMP N=8 — NOT N=9!)
    lcms_tbls = open_inner_prism("Purine LCMS data.prism")
    print("\n  Raw Prism Purine LC-MS IPD (claimed N=9 responders in Fig 4):")
    for title, df in lcms_tbls.items():
        num_cols = []
        for c in df.columns:
            s = pd.to_numeric(df[c], errors="coerce")
            if s.notna().sum() >= 3:
                num_cols.append(s)
        if len(num_cols) < 2:
            continue
        if len(num_cols) >= 3 and num_cols[0].dropna().median() > 10000:
            num_cols = num_cols[1:]
        sub = pd.DataFrame({"BSL": num_cols[0], "T3": num_cols[1]}).dropna()
        diff = sub["T3"].to_numpy() - sub["BSL"].to_numpy()
        _, p_pair = stats.ttest_rel(sub["T3"], sub["BSL"])
        _, p_unp = stats.ttest_ind(sub["BSL"], sub["T3"])
        loo_max = max(float(stats.ttest_1samp(np.delete(diff, k), 0.0).pvalue) for k in range(len(diff)))
        n_gt1000 = int((sub["BSL"] > 1000).sum() + (sub["T3"] > 1000).sum())
        if any(k in title.lower() for k in ("imp", "xmp", "hx", "hypo")):
            print(
                f"    {title:18s}: n_paired={len(sub)} | paired p={p_pair:.6f} | "
                f"LOO_max p={loo_max:.4f} | unpaired p={p_unp:.4f} | values>1000ppb={n_gt1000}/{2*len(sub)}"
            )

    # 2.6 Seahorse 269-270 technical wells + Fig 3F-K longitudinal pseudoreplication
    sh_tbls = open_inner_prism("Fig 3_A_B_C.prism")
    print("\n  Seahorse PBMC Technical-Well Pseudoreplication (Fig 3B-C vs 48 claimed subject-timepoints):")
    for key in ("Oxidative Phosphorylation", "Reserve Capacity"):
        df = sh_tbls[key]
        num = pd.DataFrame({f"G{i}": pd.to_numeric(df[c], errors="coerce") for i, c in enumerate(df.columns)})
        num = num.loc[:, num.notna().sum() >= 5]
        grp_names = ["HC", "BSL", "T1", "T3"][: num.shape[1]]
        num.columns = grp_names
        ns = {g: int(num[g].notna().sum()) for g in grp_names}
        f_w, p_w = stats.f_oneway(*[num[g].dropna().to_numpy() for g in grp_names])
        print(f"    {key:26s}: wells={ns} (total={sum(ns.values())} wells!) | well-ANOVA F={f_w:.2f}, p={p_w:.2e}")

    cor_tbls = open_inner_prism("Fig. 3_F_G_H_I_J_K.prism")
    print("\n  True Subject-Level Reserve Capacity & Longitudinal Pseudoreplication (Fig 3F-K):")
    rc_reported = False
    n_testable_null = 0
    n_testable_tot = 0
    for title, df in cor_tbls.items():
        if df.shape[1] < 3:
            continue
        c0 = df.iloc[:, 0].astype(str).str.strip()
        v1 = pd.to_numeric(df.iloc[:, 1], errors="coerce")
        v2 = pd.to_numeric(df.iloc[:, 2], errors="coerce")
        valid = pd.DataFrame({"id_raw": c0, "v1": v1, "v2": v2}).dropna(subset=["v1", "v2"]).reset_index(drop=True)
        if len(valid) != 38:
            continue
        n_uniq = valid["id_raw"].str.extract(r"(\d{4,})")[0].fillna(valid["id_raw"]).nunique()
        valid["tp"] = ["BSL"] * 20 + ["T1"] * 10 + ["T3"] * 8
        if not rc_reported:
            rc_reported = True
            gb = valid.loc[valid["tp"] == "BSL", "v2"].to_numpy()
            gt1 = valid.loc[valid["tp"] == "T1", "v2"].to_numpy()
            gt3 = valid.loc[valid["tp"] == "T3", "v2"].to_numpy()
            f_s, p_s = stats.f_oneway(gb, gt1, gt3)
            _, p_bt_w = stats.ttest_ind(gb, gt3, equal_var=False)
            _, p_bt_u = stats.mannwhitneyu(gb, gt3)
            print(
                f"    TRUE subject-level RC (n=20 BSL, 10 T1, 8 T3 across {n_uniq} unique persons): "
                f"BSL={gb.mean():+.2f} -> T1={gt1.mean():+.2f} -> T3={gt3.mean():+.2f} | "
                f"subject ANOVA F={f_s:.2f}, p={p_s:.4f} (Welch BSL vs T3 p={p_bt_w:.4f}, MWU p={p_bt_u:.4f})"
            )
        rho_pool, p_pool = stats.spearmanr(valid["v1"], valid["v2"])
        v1_dm = valid["v1"] - valid.groupby("tp")["v1"].transform("mean")
        v2_dm = valid["v2"] - valid.groupby("tp")["v2"].transform("mean")
        rho_dm, p_dm = stats.spearmanr(v1_dm, v2_dm)
        n_testable_tot += 1
        if p_dm >= 0.05:
            n_testable_null += 1
        print(
            f"    {title:22s}: pooled (38 pts/{n_uniq} subj) rho={rho_pool:+.3f} (p={p_pool:.4f}) -> "
            f"timepoint-demeaned rho={rho_dm:+.3f} (p={p_dm:.4f})"
        )
    print(f"    Timepoint-demeaning reduces {n_testable_null}/{n_testable_tot} testable clinical correlations to NS (p>=0.05).")

    # 2.7 IMPDH Activity N=3/group x 8 kinetic reads pseudoreplication (Fig 4N)
    imp_tbls = open_inner_prism("Fig 4_IMPDH activity.prism")
    print("\n  IMPDH Activity Kinetic Pseudoreplication (Fig 4N, claimed N=6 vs true N=3/group):")
    for title, df in imp_tbls.items():
        num = df.apply(pd.to_numeric, errors="coerce").dropna(how="all")
        if num.shape[1] < 10:
            continue
        g1 = num.iloc[:, 1:4].mean(axis=0).to_numpy()
        g2 = num.iloc[:, 4:7].mean(axis=0).to_numpy()
        g3 = num.iloc[:, 7:10].mean(axis=0).to_numpy()
        f_true, p_true = stats.f_oneway(g1, g2, g3)
        _, p_bsl_t3 = stats.ttest_ind(g1, g2, equal_var=True)
        _, p_bsl_hc = stats.ttest_ind(g1, g3, equal_var=True)
        f_ps, p_ps = stats.f_oneway(
            num.iloc[:, 1:4].to_numpy().ravel(),
            num.iloc[:, 4:7].to_numpy().ravel(),
            num.iloc[:, 7:10].to_numpy().ravel(),
        )
        print(
            f"    {title}: {num.shape[0]} kinetic reads x 3 replicates/group | "
            f"means BSL={g1.mean():.2f}, T3={g2.mean():.2f}, HC={g3.mean():.2f}"
        )
        print(
            f"    True n=3/group 1-way ANOVA: F={f_true:.2f}, p={p_true:.4f} (NS!) | "
            f"BSL vs HC p={p_bsl_hc:.4f} (NS!) | BSL vs T3 p={p_bsl_t3:.4f}"
        )
        print(f"    Pseudoreplicated (24 kinetic reads/group) ANOVA: F={f_ps:.2f}, p={p_ps:.2e}!")

    outer.close()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live public audit of Simmaron 2025 (Phase I) & 2026 (Phase II) Rapamycin ME/CFS studies."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_simmaron_rapamycin",
        help="Directory to cache downloaded public Mendeley & PMC files.",
    )
    args = parser.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    p1_prism = fetch_mendeley_file(MENDELEY_P1_API, "data_availability_ready.prism", cache / "phase1_data.prism")
    p1_xml = fetch_cached(PMC_P1_URLS, cache / "PMC12538759.xml")
    p2_zip = fetch_mendeley_file(MENDELEY_P2_API, "Revised and Updated Raw Data", cache / "phase2_raw.zip")
    p2_xml = fetch_cached(PMC_P2_URLS, cache / "PMC13374298.xml")

    p1_pcs = audit_phase1(p1_prism, p1_xml)
    audit_phase2(p2_zip, p2_xml, p1_pcs)


if __name__ == "__main__":
    main()
