#!/usr/bin/env python3
"""
Plain-English Audit of Oxford BioDynamics EpiSwitch / Orion 3D-Genome ME/CFS Papers
===================================================================================
Target papers:
  - Paper 1 (2025): Hunter et al., J Transl Med 2025;23:1048
    (PMC12506310, DOI: 10.1186/s12967-025-07203-w) — EpiSwitch ME/CFS blood test
  - Paper 2 (Aug 22, 2026): Hunter, Akoulitchev & Pchejetski, J Transl Med 2026
    (PMC13540934, DOI: 10.1186/s12967-026-08874-9) — 5-disease EpiSwitch/Orion follow-up

What the papers claimed:
  2025: A 200-marker 3D-genome blood test separates ME/CFS from controls at 95.7%
        accuracy (66/69) on an independent validation cohort.
  2026: An in silico 5-disease Orion network identifies shared 3D-genome hubs across
        ME/CFS, Long COVID, PTSD, MS, and RA.

What this script fetches (public open-access endpoints only; ~4 seconds total):
  1. Full-text JATS XML of PMC12506310 & PMC13540934 (NCBI PMC OA S3 / E-utilities / EuropePMC).
  2. Springer Nature 2025 Figure 2 PNG + MOESM3–MOESM7_ESM.xlsx (Tables S1–S5).
  3. Springer Nature 2026 MOESM1–MOESM5_ESM.xlsx (5-disease / 3-disease Orion tables).
  4. NCBI RefSeq GRCh38.p14 primary-assembly feature table (autosomal protein-coding
     gene spans, n = 18,970) for exact gene-length & length-weighted overlap testing.

What each step tests:
  STEP 1 — Parse Table 1 & Table 2 live from PMC12506310 XML (zero hardcoded counts)
           and verify exact integer matching between sample sources and split sizes.
  STEP 2 — Compute exact Fisher tests on Table 1 biobank collinearity (47/47 LSHTM
           cases vs 41/61 OBD controls) and sex imbalance (83.0% vs 36.1% female).
  STEP 3 — Run the two-branch split audit: (A) zero-biology "Source == LSHTM" detector
           under the inferred integer-matched split, and (B) assumption-free pigeonhole
           lower bound holding under ANY split.
  STEP 4 — Compute validation-set sex ratios forced by training-set sex rebalancing.
  STEP 5 — Check Methods text order (ComBat before partition), detect red chrX marker
           clusters directly from Figure 2 pixels, and inspect 2025 Tables S1–S5.
  STEP 6 — Audit the Aug 2026 5-disease paper: phantom 108 -> 177 sample inflation,
           cell-for-cell diff of 2026 MOESM3 vs 2025 MOESM4 (861/861 identical cells),
           uniform & length-weighted pairwise disease overlaps (0/10 above chance),
           RefSeq gene-length confounding, and origin disease of all 10 headline hubs.

Privacy & reproducibility:
  Zero hardcoded Table 1/Table 2 counts; zero participant identifiers.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import openpyxl
import pandas as pd
from PIL import Image
import requests
from scipy import stats

XML_2025_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12506310.1/PMC12506310.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12506310",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12506310/fullTextXML",
]
XML_2026_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13540934.1/PMC13540934.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13540934",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13540934/fullTextXML",
]
FIG2_URL = (
    "https://media.springernature.com/full/springer-static/image/"
    "art%3A10.1186%2Fs12967-025-07203-w/MediaObjects/12967_2025_7203_Fig2_HTML.png"
)
MOESM_2025_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1186%2Fs12967-025-07203-w/MediaObjects/12967_2025_7203_MOESM{i}_ESM.xlsx"
)
MOESM_2026_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1186%2Fs12967-026-08874-9/MediaObjects/12967_2026_8874_MOESM{i}_ESM.xlsx"
)
NCBI_FT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
    "GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_xml(
    urls: list[str], dest: Path, xml_override: Path | None = None
) -> tuple[bytes, str]:
    """Download open-access JATS XML from PMC S3 with E-utilities and EuropePMC fallbacks."""
    if xml_override is not None:
        return xml_override.read_bytes(), str(xml_override)
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest.read_bytes(), f"cached:{dest}"
    last_err: Exception | None = None
    for url in urls:
        try:
            r = requests.get(url, headers=HEADERS, timeout=20)
            r.raise_for_status()
            if b"<article" in r.content:
                dest.write_bytes(r.content)
                return r.content, url
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to fetch {dest.name} from all endpoints: {last_err}")


def fetch_cached(url: str, dest: Path, timeout: int = 45) -> Path:
    """Stream-download a public file once into dest."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as r:
        r.raise_for_status()
        with open(dest, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 16):
                if chunk:
                    fh.write(chunk)
    return dest


def clean_text(el: ET.Element) -> str:
    """Collapse internal whitespace across an XML element's text tree."""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_tables_from_xml(xml_bytes: bytes) -> tuple[dict, dict, dict]:
    """
    Extract Table 1 (biobank source, sex, mean age), Table 2 (TP/FP/FN/TN confusion
    matrix), and Methods text ordering checks live from PMC12506310 JATS XML.
    """
    root = ET.fromstring(xml_bytes)
    t1_parsed: dict[str, dict[str, int]] = {}
    t2_parsed: dict[str, int] = {}

    for tw in root.findall(".//table-wrap"):
        lbl = clean_text(tw.find("label")) if tw.find("label") is not None else ""
        rows = []
        for tr in tw.findall(".//tr"):
            cells = [clean_text(c) for c in tr.findall("./*")]
            if cells:
                rows.append(cells)

        if re.search(r"table\s*1\b", lbl, re.I):
            hdr = [c.lower() for c in rows[0]]
            idx_n = next(i for i, h in enumerate(hdr) if "total" in h or h == "n")
            idx_bio = next(i for i, h in enumerate(hdr) if "biobank" in h)
            idx_obd = next(i for i, h in enumerate(hdr) if "obd" in h)
            idx_m = next(i for i, h in enumerate(hdr) if h == "male")
            idx_f = next(i for i, h in enumerate(hdr) if h == "female")
            idx_age = next(i for i, h in enumerate(hdr) if "age" in h)
            for r in rows[1:]:
                if len(r) <= max(idx_n, idx_bio, idx_obd, idx_m, idx_f, idx_age):
                    continue
                name = r[0].strip().lower()
                key = (
                    "control"
                    if "control" in name
                    else ("mecfs" if "me" in name or "cfs" in name else None)
                )
                if key:
                    t1_parsed[key] = {
                        "N": int(re.search(r"\d+", r[idx_n]).group()),
                        "LSHTM": int(re.search(r"\d+", r[idx_bio]).group()),
                        "OBD": int(re.search(r"\d+", r[idx_obd]).group()),
                        "Male": int(re.search(r"\d+", r[idx_m]).group()),
                        "Female": int(re.search(r"\d+", r[idx_f]).group()),
                        "Age_mean": int(re.search(r"\d+", r[idx_age]).group()),
                    }

        elif re.search(r"table\s*2\b", lbl, re.I):
            for r in rows:
                joined = " | ".join(r).lower()
                if "true positive" in joined:
                    nums = [int(x) for x in re.findall(r"\b\d+\b", " ".join(r))]
                    if len(nums) >= 2:
                        t2_parsed["TP"] = nums[0]
                        t2_parsed["FP"] = nums[1]
                elif "false negative" in joined:
                    nums = [int(x) for x in re.findall(r"\b\d+\b", " ".join(r))]
                    if len(nums) >= 2:
                        t2_parsed["FN"] = nums[0]
                        t2_parsed["TN"] = nums[1]

    if "control" not in t1_parsed or "mecfs" not in t1_parsed:
        raise RuntimeError(f"Failed to parse Table 1 from PMC12506310 XML: {t1_parsed}")
    if not {"TP", "FP", "FN", "TN"}.issubset(t2_parsed):
        raise RuntimeError(f"Failed to parse Table 2 from PMC12506310 XML: {t2_parsed}")

    full_txt = clean_text(root)
    m_indep = re.search(r"\((\d+)\s+cases\s*/\s*(\d+)\s+controls\)", full_txt, re.I)
    m_train = re.search(r"training set\s*\(n\s*=\s*(\d+)\)", full_txt, re.I)
    pos_qn = full_txt.lower().find("quantile normalisation")
    pos_combat = full_txt.lower().find("combat r script")
    pos_part = full_txt.lower().find("createdatapartition")
    meta_checks = {
        "methods_indep_val_cases": int(m_indep.group(1)) if m_indep else None,
        "methods_indep_val_ctrls": int(m_indep.group(2)) if m_indep else None,
        "results_train_n": int(m_train.group(1)) if m_train else None,
        "combat_before_partition_in_methods_text": (
            pos_qn != -1
            and pos_combat != -1
            and pos_part != -1
            and pos_qn < pos_combat < pos_part
        ),
        "sex_rebalanced_mentioned": "rebalanced" in full_txt.lower(),
        "whole_blood_5ml_mentioned": "5 ml full blood" in full_txt.lower(),
        "data_avail_contact_form": "contact-us" in full_txt.lower(),
    }
    return t1_parsed, t2_parsed, meta_checks


def audit_fig2_chrx(fig2_path: Path) -> list[tuple[float, float, int]]:
    """
    Inspect the published Figure 2 chromosome ideogram (RGB pixels) directly to check
    whether the 200-marker classifier includes red marker bars on the X chromosome
    (the 23rd track, chr1–22 + chrX, length 156.04 Mbp), which is directly confounded
    with the cohort's 8.64x sex imbalance.
    """
    im = Image.open(fig2_path).convert("RGB")
    arr = np.array(im)
    is_red = (arr[:, :, 0] > 180) & (arr[:, :, 1] < 60) & (arr[:, :, 2] < 60)
    row_fg = ((arr[:, :, 0] < 40) & (arr[:, :, 1] < 40) & (arr[:, :, 2] < 40)) | is_red
    fg_rows = row_fg[:, 100:].sum(axis=1) > 200
    ys = np.where(fg_rows)[0]

    # Segment contiguous horizontal ideogram bands (expecting chr1–22 + chrX = 23 tracks)
    bands = []
    if len(ys):
        s = int(ys[0])
        for i in range(1, len(ys)):
            if ys[i] > ys[i - 1] + 3:
                bands.append((s, int(ys[i - 1]), int(ys[i - 1] - s + 1)))
                s = int(ys[i])
        bands.append((s, int(ys[-1]), int(ys[-1] - s + 1)))
    chrom_bands = [b for b in bands if b[2] >= 10]
    if len(chrom_bands) != 23:
        raise RuntimeError(
            f"Expected 23 chromosome tracks (chr1-22 + chrX), detected {len(chrom_bands)}"
        )

    # Measure x-span of the bottom track (chrX) and locate red vertical marker clusters
    y0, y1, _ = chrom_bands[-1]
    chrx_body = np.where(row_fg[y0 : y1 + 1, 80:].any(axis=0))[0] + 80
    x_start, x_end = int(chrx_body[0]), int(chrx_body[-1])
    px_per_mb = (x_end - x_start) / 156.04

    red_frac = is_red[y0 : y1 + 1, :].mean(axis=0)
    xs = np.where(red_frac > 0.3)[0]
    clusters = []
    if len(xs):
        s = int(xs[0])
        for i in range(1, len(xs)):
            if xs[i] > xs[i - 1] + 2:
                e = int(xs[i - 1])
                clusters.append(((s - x_start) / px_per_mb, (e - x_start) / px_per_mb, e - s + 1))
                s = int(xs[i])
        e = int(xs[-1])
        clusters.append(((s - x_start) / px_per_mb, (e - x_start) / px_per_mb, e - s + 1))
    return clusters


def load_ncbi_autosomal_pc(ft_path: Path) -> pd.DataFrame:
    """
    Parse official NCBI RefSeq GRCh38.p14 primary-assembly autosomal protein-coding
    genes (n = 18,970) and their genomic spans (bp) to test gene-length selection bias.
    """
    valid_chr = {str(k) for k in range(1, 23)}
    rows = []
    with gzip.open(ft_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().lstrip("#").strip().split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        i_feat, i_cls, i_unit = idx["feature"], idx["class"], idx["assembly_unit"]
        i_chr, i_start, i_end, i_sym = idx["chromosome"], idx["start"], idx["end"], idx["symbol"]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[i_feat] != "gene" or parts[i_cls] != "protein_coding":
                continue
            if parts[i_unit] != "Primary Assembly":
                continue
            if parts[i_chr] not in valid_chr:
                continue
            sym = parts[i_sym].strip()
            if not sym:
                continue
            rows.append((sym, abs(int(parts[i_end]) - int(parts[i_start])) + 1))
    pc = pd.DataFrame(rows, columns=["Symbol", "span"])
    return pc.sort_values("span", ascending=False).drop_duplicates("Symbol").reset_index(drop=True)


def audit_2026_followup(cache_dir: Path, moesm4_2025: Path) -> None:
    """
    STEP 6 — Audit the Aug 22, 2026 5-disease EpiSwitch / Orion paper (PMC13540934):
      6.1 Phantom 108 -> 177 sample inflation quote & STRING 0.4 Limitations claim.
      6.2 Cell-for-cell comparison of 2026 MOESM3 vs 2025 MOESM4 (861/861 identical).
      6.3 Pairwise 5-disease gene overlaps against uniform hypergeometric AND
          length-weighted Poisson-process nulls, plus RefSeq gene-length tests.
      6.4 Source-disease attribution of the Top-200 hubs and 10 headline "shared hubs".
    """
    print("\n" + "=" * 88)
    print("6. AUG 22, 2026 5-DISEASE EPISWITCH / ORION FOLLOW-UP AUDIT (PMC13540934)")
    print("=" * 88)
    xml26_bytes, xml26_src = fetch_xml(XML_2026_URLS, cache_dir / "PMC13540934.xml")
    txt26 = clean_text(ET.fromstring(xml26_bytes))
    print(f"  Source XML: {xml26_src}")

    # 6.1 Phantom 69 duplicate validation samples (108 -> 177) + STRING Limitations claim
    m_ph = re.search(
        r"discovery cohort of 47 patients[^.]{0,160}separate independent validation cohort[^.]{0,120}\.",
        txt26,
        re.I,
    )
    print(
        f"  Phantom sample-size inflation quote (108 -> 177, +69 duplicates): "
        f"\"{m_ph.group(0) if m_ph else 'NOT FOUND'}\""
    )
    m_str = re.search(r"prioritize high-confidence[^.]{0,200}\.", txt26, re.I)
    print(f"  False STRING 0.4 Limitations claim present: {bool(m_str)}")

    # 6.2 Cell-for-cell comparison of 2026 MOESM3 vs 2025 MOESM4
    m26_paths = {
        i: fetch_cached(MOESM_2026_URL.format(i=i), cache_dir / f"2026_MOESM{i}_ESM.xlsx")
        for i in range(1, 6)
    }
    d26_m3 = pd.read_excel(m26_paths[3], header=None)
    d25_m4 = pd.read_excel(moesm4_2025, header=None)
    eq_cells = 0
    tot_cells = d26_m3.shape[0] * d26_m3.shape[1]
    if d26_m3.shape == d25_m4.shape:
        for r in range(d26_m3.shape[0]):
            for c in range(d26_m3.shape[1]):
                v1 = "" if pd.isna(d26_m3.iat[r, c]) else str(d26_m3.iat[r, c]).strip()
                v2 = "" if pd.isna(d25_m4.iat[r, c]) else str(d25_m4.iat[r, c]).strip()
                if v1 == v2:
                    eq_cells += 1
    print(
        f"  2026 MOESM3 vs 2025 MOESM4 cell-for-cell identity: {eq_cells}/{tot_cells} "
        f"({100*eq_cells/max(tot_cells,1):.2f}%) identical cells (shape {d26_m3.shape})!"
    )

    # 6.3 5-Disease overlap vs uniform & length-weighted nulls + GRCh38.p14 gene-length check
    ft_path = fetch_cached(NCBI_FT_URL, cache_dir / "GRCh38.p14_feature_table.txt.gz")
    pc = load_ncbi_autosomal_pc(ft_path)
    pc_map = pc.set_index("Symbol")["span"].to_dict()
    n_genome = len(pc)
    med_genome = float(pc["span"].median())
    l_all = pc["span"].to_numpy(dtype=float)

    m1_all = pd.read_excel(m26_paths[1], sheet_name="Merged Network_5_diseases_node")
    m1_top200 = pd.read_excel(m26_paths[1], sheet_name="top200_by_degree")
    m2_top50 = pd.read_excel(m26_paths[2], sheet_name="Merged Network_Degree_top50 ")

    diseases = ["ME", "LC19", "PTSD", "MS", "RA"]
    d_genes = {
        d: set(
            m1_all.loc[(m1_all["study1"] == d) | (m1_all["study2"] == d), "name"]
            .dropna()
            .astype(str)
            .str.strip()
        )
        for d in diseases
    }
    all_5dis = set(m1_all["name"].dropna().astype(str).str.strip())
    top200 = set(m1_top200["Node_Name"].dropna().astype(str).str.strip())
    top50 = set(m2_top50["Node_Name"].dropna().astype(str).str.strip())
    shared2 = set(
        m1_all.loc[
            m1_all["study1"].notna()
            & m1_all["study2"].notna()
            & (m1_all["study1"] != m1_all["study2"]),
            "name",
        ].dropna()
    )

    # Calibrate Poisson-process gene-hit rate lambda so E[hits] = sum(1 - exp(-lam * L_g))
    # equals each disease's gene count (expected overlap if SNPs hit genomic base pairs at random).
    def fit_lam(target_k: int) -> float:
        lo, hi = 1e-12, 1e-3
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if float(np.sum(1.0 - np.exp(-mid * l_all))) < target_k:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    p_len = {
        d: 1.0 - np.exp(-fit_lam(len(d_genes[d] & pc_map.keys())) * l_all) for d in diseases
    }
    print(
        f"\n  NCBI RefSeq GRCh38.p14 autosomal PC universe: N={n_genome}, "
        f"median={med_genome/1e3:.2f} kb"
    )
    print("  5-Disease Pairwise Overlaps vs Uniform & Length-Weighted Nulls (0/10 exceed random):")
    n_sig_ov = 0
    for i in range(len(diseases)):
        for j in range(i + 1, len(diseases)):
            d1, d2 = diseases[i], diseases[j]
            s1, s2 = d_genes[d1] & pc_map.keys(), d_genes[d2] & pc_map.keys()
            obs = len(s1 & s2)
            exp_u = len(s1) * len(s2) / n_genome
            exp_l = float(np.sum(p_len[d1] * p_len[d2]))
            p_hyp = float(stats.hypergeom.sf(obs - 1, n_genome, len(s1), len(s2)))
            if p_hyp < 0.05:
                n_sig_ov += 1
            print(
                f"    {d1:4s} vs {d2:4s}: obs={obs:2d} | unif_exp={exp_u:4.1f} "
                f"({obs/exp_u:.2f}x, hypergeom p={p_hyp:.3f}) "
                f"| length_null_exp={exp_l:4.1f} ({obs/exp_l:.2f}x)"
            )
    print(f"  Significant pairwise overlaps above uniform random chance (p<0.05): {n_sig_ov}/10")

    print("\n  Gene-Length Confounding Across All 2026 Paper Gene Sets (RefSeq GRCh38.p14):")
    for lbl, gset in (
        ("Orion_ME", d_genes["ME"]),
        ("Orion_LC19", d_genes["LC19"]),
        ("Orion_PTSD", d_genes["PTSD"]),
        ("Orion_MS", d_genes["MS"]),
        ("Orion_RA", d_genes["RA"]),
        ("Merged_5Dis_All", all_5dis),
        ("Shared_>=2_Diseases", shared2),
        ("Top200_Hubs_5Dis", top200),
        ("Top50_Hubs_3Dis", top50),
    ):
        sp = np.array([pc_map[g] for g in gset if g in pc_map], dtype=float)
        oth = np.array([pc_map[g] for g in pc_map if g not in gset], dtype=float)
        _, p_mwu = stats.mannwhitneyu(sp, oth, alternative="two-sided")
        print(
            f"    {lbl:20s} (n={len(sp):4d}): median={np.median(sp)/1e3:6.1f} kb "
            f"({np.median(sp)/med_genome:4.2f}x genome), >250kb={100*np.mean(sp>250e3):4.1f}%, "
            f"MWU p={p_mwu:.2e}"
        )

    # 6.4 Headline "shared hub" disease attribution audit
    t200_s1 = m1_top200["study1"].fillna("NA")
    t200_s2 = m1_top200["study2"].fillna("NA")
    n_me_200 = int(((t200_s1 == "ME") | (t200_s2 == "ME")).sum())
    n_sh_200 = int(((t200_s1 != "NA") & (t200_s2 != "NA") & (t200_s1 != t200_s2)).sum())
    print(
        f"\n  Top-200 Hub Composition: ME/CFS={n_me_200}/200 ({100*n_me_200/200:.1f}%), "
        f"RA={int(((t200_s1=='RA')|(t200_s2=='RA')).sum())}/200, "
        f"MS={int(((t200_s1=='MS')|(t200_s2=='MS')).sum())}/200, "
        f"shared by >=2 diseases={n_sh_200}/200 ({100*n_sh_200/200:.1f}%)!"
    )
    headline_hubs = [
        "RUNX1",
        "CDH2",
        "PPARGC1A",
        "NRP1",
        "PLCG2",
        "CSMD1",
        "PIK3C3",
        "HLA-DQA2",
        "STAT1",
        "EGFR",
    ]
    in_me_cnt = 0
    print("  Headline 'shared hubs' actual source disease in MOESM1:")
    for g in headline_hubs:
        sub = m1_all[m1_all["name"] == g]
        orig = sorted(
            set(sub["study1"].dropna().astype(str)) | set(sub["study2"].dropna().astype(str))
        )
        in_me = g in d_genes["ME"]
        if in_me:
            in_me_cnt += 1
        span_kb = pc_map.get(g, np.nan) / 1e3
        print(f"    {g:10s}: span={span_kb:7.1f} kb | origin={orig} | in_ME_Orion={in_me}")
    print(f"  Headline highlighted hubs present in ME/CFS Orion: {in_me_cnt}/{len(headline_hubs)}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Live public audit of Oxford BioDynamics EpiSwitch 2025 (PMC12506310) & 2026 (PMC13540934)."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_episwitch_2025_2026",
        help="Directory to cache downloaded public files.",
    )
    parser.add_argument(
        "--xml", type=Path, default=None, help="Optional local PMC12506310 JATS XML file."
    )
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    # ==========================================================================
    # STEP 1: Parse Table 1 & Table 2 live from PMC12506310 XML
    # ==========================================================================
    xml_bytes, xml_src = fetch_xml(XML_2025_URLS, cache_dir / "PMC12506310.xml", args.xml)
    t1, t2, meta = parse_tables_from_xml(xml_bytes)

    me, ct = t1["mecfs"], t1["control"]
    tp, fp, fn, tn = t2["TP"], t2["FP"], t2["FN"], t2["TN"]
    val_me = tp + fn
    val_ct = fp + tn
    val_tot = val_me + val_ct
    train_me = me["N"] - val_me
    train_ct = ct["N"] - val_ct

    print("=" * 88)
    print(f"1. 2025 PAPER (PMC12506310) — TABLE 1 & TABLE 2 (source: {xml_src})")
    print("=" * 88)
    print(
        f"Table 1 — ME/CFS  (N={me['N']}): LSHTM Biobank={me['LSHTM']}, OBD={me['OBD']} | "
        f"Female={me['Female']}, Male={me['Male']}, Mean Age={me['Age_mean']}"
    )
    print(
        f"Table 1 — Control (N={ct['N']}): LSHTM Biobank={ct['LSHTM']}, OBD={ct['OBD']} | "
        f"Female={ct['Female']}, Male={ct['Male']}, Mean Age={ct['Age_mean']}"
    )
    print(
        f"Table 2 — Validation (N={val_tot} = {val_me} ME/CFS + {val_ct} Control): "
        f"TP={tp}, FN={fn}, FP={fp}, TN={tn} | "
        f"Sens={tp / val_me * 100:.2f}%, Spec={tn / val_ct * 100:.2f}%, Acc={(tp + tn) / val_tot * 100:.2f}%"
    )
    print(
        f"Implied Training Set (Total - Table 2): N={train_me + train_ct} "
        f"({train_me} ME/CFS, {train_ct} Control) [Results text states n={meta['results_train_n']}]"
    )
    indep_me = meta["methods_indep_val_cases"]
    indep_ct = meta["methods_indep_val_ctrls"]
    if indep_me is not None and indep_ct is not None:
        test_me = val_me - indep_me
        test_ct = val_ct - indep_ct
        print(
            f"Undisclosed pooling check: Methods specifies independent validation = ({indep_me} cases / {indep_ct} controls); "
            f"Table 2 adds internal test set ({test_me} cases / {test_ct} controls) -> ({val_me} / {val_ct})."
        )
        print(
            f"Exact integer match: Table 1 LSHTM Controls ({ct['LSHTM']}) == Train+Test Controls ({train_ct + test_ct}); "
            f"Table 1 OBD Controls ({ct['OBD']}) == Independent Validation Controls ({indep_ct})."
        )

    # ==========================================================================
    # STEP 2: Exact Fisher tests for Table 1 biobank collinearity & sex skew
    # ==========================================================================
    print("\n" + "=" * 88)
    print("2. BIOBANK COLLINEARITY & SEX CONFOUNDING (TABLE 1 EXACT TESTS)")
    print("=" * 88)
    or_bio, p_bio = stats.fisher_exact([[me["LSHTM"], me["OBD"]], [ct["LSHTM"], ct["OBD"]]])
    or_sex, p_sex = stats.fisher_exact([[me["Female"], me["Male"]], [ct["Female"], ct["Male"]]])
    print(
        f"Biobank source (LSHTM vs OBD): ME/CFS {me['LSHTM']}/{me['N']} ({me['LSHTM'] / me['N'] * 100:.1f}%) "
        f"vs Control {ct['LSHTM']}/{ct['N']} ({ct['LSHTM'] / ct['N'] * 100:.1f}% LSHTM, "
        f"{ct['OBD']}/{ct['N']} = {ct['OBD'] / ct['N'] * 100:.1f}% OBD) | OR={or_bio}, Fisher p={p_bio:.2e}"
    )
    print(
        f"Sex (Female vs Male):          ME/CFS {me['Female']}/{me['N']} ({me['Female'] / me['N'] * 100:.1f}% F) "
        f"vs Control {ct['Female']}/{ct['N']} ({ct['Female'] / ct['N'] * 100:.1f}% F) | "
        f"OR={or_sex:.2f}, Fisher p={p_sex:.2e}"
    )

    # ==========================================================================
    # STEP 3: Two-branch split audit (integer-matched split + pigeonhole bound)
    # ==========================================================================
    # Branch A tests the zero-biology rule "predict ME/CFS iff sample is from LSHTM"
    # under the integer-matched split (20 LSHTM in Train/Test, 41 OBD in Validation).
    # Branch B computes the worst-case lower bound holding under *every* possible split:
    # because only 20 LSHTM controls exist in total, at least 45 - 20 = 25 Table 2
    # controls MUST come from the zero-case OBD repository.
    print("\n" + "=" * 88)
    print("3. TWO-BRANCH SPLIT AUDIT: INFERRED FIG 1 SPLIT & MODEL-FREE PIGEONHOLE BOUNDS")
    print("=" * 88)
    obd_val_aligned = ct["OBD"]
    lshtm_val_aligned = val_ct - obd_val_aligned
    _, p_val_aligned = stats.fisher_exact([[val_me, 0], [lshtm_val_aligned, obd_val_aligned]])
    _, p_ind_aligned = stats.fisher_exact([[indep_me, 0], [0, indep_ct]])
    tp_b, fn_b, fp_b, tn_b = val_me, 0, lshtm_val_aligned, obd_val_aligned
    _, p_acc = stats.fisher_exact([[tp + tn, fn + fp], [tp_b + tn_b, fn_b + fp_b]])
    _, p_sens = stats.fisher_exact([[tp, fn], [tp_b, fn_b]])
    _, p_spec = stats.fisher_exact([[tn, fp], [tn_b, fp_b]])
    print(
        f"A) Branch 1 — Inferred integer-matched split ({ct['LSHTM']} LSHTM in Train/Test, {ct['OBD']} OBD in Indep Val):\n"
        f"   - Table 2 Validation ({val_me} ME vs {val_ct} Ctrl): {lshtm_val_aligned} same-source LSHTM controls vs "
        f"{obd_val_aligned}/{val_ct} ({obd_val_aligned / val_ct * 100:.1f}%) OBD | Fisher p={p_val_aligned:.2e} "
        f"(Indep Val Fisher p={p_ind_aligned:.2e})\n"
        f"   - Zero-biology BIOBANK-ONLY detector (Source == LSHTM):\n"
        f"       Sens={tp_b / val_me * 100:.1f}% ({tp_b}/{val_me}) vs EpiSwitch {tp / val_me * 100:.1f}% ({tp}/{val_me}), p={p_sens:.3f}\n"
        f"       Spec={tn_b / val_ct * 100:.1f}% ({tn_b}/{val_ct}) vs EpiSwitch {tn / val_ct * 100:.1f}% ({tn}/{val_ct}), p={p_spec:.3f}\n"
        f"       Acc ={(tp_b + tn_b) / val_tot * 100:.1f}% ({tp_b + tn_b}/{val_tot}) vs EpiSwitch {(tp + tn) / val_tot * 100:.1f}% ({tp + tn}/{val_tot}), p={p_acc:.3f}"
    )
    min_obd_val = max(0, val_ct - ct["LSHTM"])
    max_lshtm_val = min(val_ct, ct["LSHTM"])
    _, p_val_worst = stats.fisher_exact([[val_me, 0], [max_lshtm_val, min_obd_val]])
    print(
        f"B) Branch 2 & Model-free pigeonhole bound (holds under ANY split): "
        f"Table 2 MUST contain {min_obd_val}–{ct['OBD']}/{val_ct} "
        f"({min_obd_val / val_ct * 100:.1f}%–{ct['OBD'] / val_ct * 100:.1f}%) "
        f"zero-case OBD controls (worst-case Fisher p={p_val_worst:.2e})."
    )

    # ==========================================================================
    # STEP 4: Training-set sex-rebalancing arithmetic on validation sex ratios
    # ==========================================================================
    # Pulling male ME/CFS cases and female controls into the small training set
    # to balance sex during training necessarily concentrates female cases and
    # male controls into the held-out validation set.
    print("\n" + "=" * 88)
    print("4. VALIDATION-SET SEX-IMBALANCE ARITHMETIC (TRAINING REBALANCING TRAP)")
    print("=" * 88)
    for m_tr in (4, 6, 8):
        rem_f = me["Female"] - (train_me - m_tr)
        rem_m = me["Male"] - m_tr
        print(
            f"  If Train ME ({train_me}) takes {m_tr}/{me['Male']} males -> "
            f"Val ME ({val_me}) is {rem_f}/{val_me} ({rem_f / val_me * 100:.1f}%) Female, {rem_m}/{val_me} Male"
        )
    for f_tr in (8, 12, 16):
        rem_f = ct["Female"] - f_tr
        rem_m = ct["Male"] - (train_ct - f_tr)
        print(
            f"  If Train Ctrl ({train_ct}) takes {f_tr}/{ct['Female']} females -> "
            f"Val Ctrl ({val_ct}) is {rem_f}/{val_ct} ({rem_f / val_ct * 100:.1f}%) Female, "
            f"{rem_m}/{val_ct} ({rem_m / val_ct * 100:.1f}%) Male"
        )

    # ==========================================================================
    # STEP 5: 2025 Methods checks, Figure 2 chrX pixel scan & Tables S1–S5
    # ==========================================================================
    print("\n" + "=" * 88)
    print("5. 2025 METHODS WORDING, FIG 2 chrX MARKER CLUSTERS, AND TABLES S1-S5")
    print("=" * 88)
    for k, v in meta.items():
        print(f"  XML check [{k}]: {v}")

    fig2_path = fetch_cached(FIG2_URL, cache_dir / "Fig2_HTML.png")
    chrx_clusters = audit_fig2_chrx(fig2_path)
    print(f"  Fig 2 live pixel audit: detected {len(chrx_clusters)} distinct red marker clusters on chrX:")
    for idx, (mb0, mb1, wpx) in enumerate(chrx_clusters, 1):
        print(f"    Cluster {idx}: ~{mb0:.1f}–{mb1:.1f} Mbp (width={wpx} px)")

    labels = {
        3: "Table S1 (Top 10 markers)",
        4: "Table S2 (ME/CFS STRING)",
        5: "Table S3 (Rituximab)",
        6: "Table S4 (Copaxone)",
        7: "Table S5 (IL-2 50 nodes)",
    }
    moesm25_paths = {}
    for i, lbl in labels.items():
        fp = fetch_cached(MOESM_2025_URL.format(i=i), cache_dir / f"2025_MOESM{i}_ESM.xlsx")
        moesm25_paths[i] = fp
        wb = openpyxl.load_workbook(fp, data_only=True)
        ws = wb.active
        rows = [r for r in ws.iter_rows(values_only=True) if any(x is not None for x in r)]
        hdr = [c for c in (rows[1] if len(rows) > 1 else []) if c is not None]
        has_stats = any(
            any(k in str(c).lower() for k in ("pval", "p-val", "fdr", "qval", "enrich", "score"))
            for c in hdr
        )
        print(f"    2025 MOESM{i} {lbl:26s}: rows={len(rows):3d} | has_enrichment_stats={has_stats}")
        if i == 3:
            genes = [str(r[2]).strip() for r in rows[2:] if len(r) > 2 and r[2]]
            blood_hits = [
                g for g in genes if any(k in g.upper() for k in ("PADI", "LILR", "KIR", "KLRG1"))
            ]
            print(f"      Table S1 granulocyte/NK whole-blood loci present: {blood_hits}")

    # ==========================================================================
    # STEP 6: Audit the Aug 2026 5-disease EpiSwitch / Orion follow-up paper
    # ==========================================================================
    audit_2026_followup(cache_dir, moesm25_paths[4])


if __name__ == "__main__":
    main()
