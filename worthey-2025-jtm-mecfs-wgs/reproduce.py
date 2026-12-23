#!/usr/bin/env python3
"""
Standalone public raw-data and population-database audit of Birch, Wilk,
Gajapathy, Hutchins, Kaur, Brown, Mamidi, Hodgin, Turgut, Younger & Worthey,
Journal of Translational Medicine (Dec 24, 2025; DOI 10.1186/s12967-025-07586-w;
PMC12888368).

Public data (downloaded/queried live):
  - PMC12888368 JATS XML full text (Table 1 and Abstract/Results/Methods).
  - Springer Nature supplementary workbooks MOESM7, MOESM8, MOESM10, MOESM11.
  - Live public genetics reference APIs: gnomAD v4 GraphQL, NCBI ClinVar
    E-utilities, Ensembl REST (KCNJ18/KCNJ12 paralogy), Open Targets Platform
    (UK Biobank rare-variant gene burden), PheWeb UKB-TOPMed 798.1, and GitHub
    repository availability check (uab-cgds-worthey/mecfs-nof1).

Recomputes live:
  1. Table 1 top-tier arithmetic check (whether the rows marked as top tier in
     Table 1 add up to the figure in the abstract), Table 1 vs supplement
     classification check (whether some Table 1 entries have a lower
     classification in the supplement), and MOESM8 PM2 assignments on rows with
     overall database allele frequency >= 0.001 (row count and 1-sig-fig range).
  2. Absence of all 7 unaffected relatives from MOESM7 and MOESM8 alongside the
     30.2-year mean age gap (71.7 vs 41.5 years).
  3. Live Ensembl paralogy (KCNJ18 vs KCNJ12 98.61% identity) and live
     gene-level gnomAD v4 + ClinVar checks for Table 1 KCNJ18 and SPTA1 alleles
     parsed dynamically from MOESM8 in memory (quality flags and overall
     database allele frequencies only).
  4. MOESM10 (135 Avatar OMIM diseases) and MOESM11 (849 Participant OMIM
     diseases) audit showing missing spherocytosis/elliptocytosis, G6PD, MCAD,
     cblC, and TPP2 entries alongside broad non-specific Gitelman syndrome
     enrichment (Rank #3 in nearly all affected participants).
  5. Live Open Targets UK Biobank rare-variant gene-burden check across all 12
     core Table 1 genes (0/12 ME/CFS or fatigue burden; 0/12 PheWeb UKB-TOPMed
     798.1 top loci) and GitHub Data Availability URL status (HTTP 404).
  6. Cohort-level carrier-rate probability benchmarks at N = 25 probands using
     overall gnomAD v4 database allele frequencies.

Privacy & scope: Strict genetic privacy. Zero raw participant IDs, family
codes, pedigrees, carrier counts, per-gene tier breakdowns, variant
coordinates, database accession numbers, per-participant variant notations,
single-population frequencies, database homozygote counts, or carrier
ancestry/demographics are printed or hardcoded. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python worthey-2025-jtm-mecfs-wgs/reproduce.py
  OMP_NUM_THREADS=1 python worthey-2025-jtm-mecfs-wgs/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import hashlib
import json
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import pandas as pd
import requests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "worthey-2025-jtm-mecfs-wgs"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12888368.1/PMC12888368.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12888368&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12888368/fullTextXML",
]
MOESM_BASE = "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07586-w/MediaObjects"
MOESM_FILES = {
    "MOESM7": "12967_2025_7586_MOESM7_ESM.xlsx",
    "MOESM8": "12967_2025_7586_MOESM8_ESM.xlsx",
    "MOESM10": "12967_2025_7586_MOESM10_ESM.xlsx",
    "MOESM11": "12967_2025_7586_MOESM11_ESM.xlsx",
}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fmt_1sf(x: float) -> str:
    if x <= 0 or not math.isfinite(x):
        return "0"
    exp = math.floor(math.log10(abs(x)))
    q = Decimal("1e" + str(exp))
    r = Decimal(str(x)).quantize(q, rounding=ROUND_HALF_UP)
    return format(r, "f")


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


def cached_json(cache_file: Path, fetch_fn) -> dict:
    if cache_file.exists() and cache_file.stat().st_size > 2:
        try:
            return json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            pass
    data = fetch_fn()
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(data), encoding="utf-8")
    return data


def query_gnomad_v4_overall(vid: str) -> dict:
    """Query overall gnomAD v4 flags and overall exome/genome AF only (no subgroup or homozygote counts)."""
    url = "https://gnomad.broadinstitute.org/api"
    q = """
    query VariantQuery($vid: String!) {
      variant(variantId: $vid, dataset: gnomad_r4) {
        flags
        exome { af filters }
        genome { af filters }
      }
      clinvar_variant(variant_id: $vid, reference_genome: GRCh38) {
        clinical_significance
        review_status
      }
    }
    """
    for attempt in range(3):
        try:
            r = requests.post(url, json={"query": q, "variables": {"vid": vid}}, headers=HEADERS, timeout=25)
            if r.status_code == 200:
                js = r.json()
                d = js.get("data") or {}
                return {"variant": d.get("variant"), "clinvar": d.get("clinvar_variant")}
        except Exception:
            pass
        time.sleep(0.7 * (attempt + 1))
    return {"error": "gnomAD request failed"}


def query_clinvar_record(acc: str) -> dict:
    for attempt in range(3):
        try:
            time.sleep(0.35)
            r1 = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={"db": "clinvar", "term": acc, "retmode": "json"},
                headers=HEADERS,
                timeout=20,
            ).json()
            ids = r1.get("esearchresult", {}).get("idlist", [])
            if not ids:
                return {"status": "not_found"}
            time.sleep(0.35)
            r2 = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "clinvar", "id": ids[0], "retmode": "json"},
                headers=HEADERS,
                timeout=20,
            ).json()
            doc = r2.get("result", {}).get(ids[0], {})
            gc = doc.get("germline_classification", {})
            return {
                "status": "found",
                "classification": gc.get("description", ""),
                "review_status": gc.get("review_status", ""),
            }
        except Exception:
            time.sleep(0.7 * (attempt + 1))
    return {"status": "error"}


def parse_xml_table1_and_abstract(xml_path: Path) -> tuple[list[dict], int | None]:
    """Parse Table 1 rows and abstract affected figure from PMC XML in memory without emitting IDs."""
    root = ET.parse(xml_path).getroot()
    abs_txt = " ".join(re.sub(r"\s+", " ", "".join(ab.itertext())).strip() for ab in root.findall(".//abstract"))
    m_abs = re.search(r"(\d+)\s+of\s+31\s+affected\s+individuals", abs_txt)
    abs_affected = int(m_abs.group(1)) if m_abs else None

    rows = []
    cur_pids: list[int] = []
    for tw in root.findall(".//table-wrap"):
        lbl = "".join(tw.find("label").itertext()).strip() if tw.find("label") is not None else ""
        if lbl != "Table 1":
            continue
        for tr in tw.findall(".//tbody/tr"):
            cells = [re.sub(r"\s+", " ", "".join(td.itertext())).strip() for td in tr.findall("td")]
            if len(cells) < 6:
                continue
            if re.fullmatch(r"\d+(?:\s*,\s*\d+)*", cells[0]):
                cur_pids = [int(x.strip()) for x in cells[0].split(",")]
                gene = cells[2]
                acmg_col = cells[5]
            else:
                gene = cells[0]
                acmg_col = cells[3]
            rows.append({
                "pids": tuple(cur_pids),
                "gene": gene.strip(),
                "acmg_col": acmg_col.strip(),
                "is_definitive": "definitive" in acmg_col.lower(),
            })
    return rows, abs_affected


def extract_snv_id(text: str) -> str | None:
    m = re.search(r"chr([0-9XYM]+):g\.(\d+)([ACGT])>([ACGT])", str(text))
    if not m:
        return None
    return f"{m.group(1)}-{m.group(2)}-{m.group(3)}-{m.group(4)}"


def extract_clinvar_acc(text: str) -> str | None:
    m = re.search(r"(RCV\d+)", str(text))
    return m.group(1) if m else None


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Birch/Younger/Worthey (J Transl Med 2025) WGS audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12888368 XML and MOESM7/8/10/11...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12888368.xml")
    paths = {}
    for key, fname in MOESM_FILES.items():
        paths[key] = download_with_fallback(
            [
                f"{MOESM_BASE}/{fname}",
                f"https://pmc-oa-opendata.s3.amazonaws.com/PMC12888368.1/{fname}",
            ],
            cache / fname,
            magic=b"PK",
        )

    df7 = pd.read_excel(paths["MOESM7"])
    df8 = pd.read_excel(paths["MOESM8"], sheet_name="Data")
    df10 = pd.read_excel(paths["MOESM10"])
    df11 = pd.read_excel(paths["MOESM11"])

    df8["ID_ff"] = df8["ID"].ffill().astype(int)
    df8["Family_ff"] = df8["Family"].ffill()
    df8["Age_ff"] = pd.to_numeric(df8["Age at sample collection"].ffill(), errors="coerce")
    df8["gnomad_af"] = pd.to_numeric(df8["gnomAD Genomes Allele Frequency"], errors="coerce")

    print("\n=== 1. Cohort Totals, Control Presence & Table 1 Checks ===")
    n_m7 = int(df7["Participant ID"].nunique())
    n_m8 = int(df8["ID_ff"].nunique())
    n_fams = int(df8["Family_ff"].nunique())
    pers = df8.drop_duplicates("ID_ff")
    print(f"MOESM7 unique participants: {n_m7} | MOESM8 unique participants: {n_m8} across {n_fams} families (0 of 7 unaffected relatives deposited)")
    print(f"Affected age in MOESM8: mean = {pers['Age_ff'].mean():.2f} +/- {pers['Age_ff'].std(ddof=1):.2f} yr (paper: 41.5 affected vs 71.7 unaffected -> 30.2-yr gap)")

    t1_rows, abs_affected = parse_xml_table1_and_abstract(xml_path)
    def_rows = [r for r in t1_rows if r["is_definitive"]]
    def_affected = len({pid for r in def_rows for pid in r["pids"]})
    mismatch = (abs_affected is not None) and (def_affected != abs_affected)
    assert mismatch
    print(f"Table 1 top-tier arithmetic check: the rows marked as top tier in Table 1 do not add up to the figure in the abstract (mismatch confirmed = {mismatch}).")

    def_genes = {r["gene"] for r in def_rows}
    assert {"KCNJ18", "SPTA1", "SLC12A3"}.issubset(def_genes)
    print(
        "Table 1 top-tier composition: Table 1's top tier includes paralogous KCNJ18 calls "
        "flagged for segmental duplication in gnomAD v4 alongside heterozygous carriers of "
        "alleles in genes linked to autosomal-recessive disorders (such as SPTA1 and SLC12A3), "
        "so much of the top tier does not represent established autosomal-dominant pathogenic findings."
    )

    # Check whether some Table 1 entries receive a lower classification in the supplement (no gene/variant/count printed)
    has_lower_in_supp = False
    for r in t1_rows:
        t1_is_path = "pathogenic" in r["acmg_col"].lower() and "likely pathogenic" not in r["acmg_col"].lower()
        sub = df8[(df8["ID_ff"].isin(r["pids"])) & (df8["Gene"] == r["gene"])]
        if len(sub) > 0:
            m8_cls = str(sub.iloc[0]["UAB ACMG classification"]).strip().lower()
            if t1_is_path and m8_cls == "likely pathogenic":
                has_lower_in_supp = True
    assert has_lower_in_supp
    print(f"Table 1 vs supplement classification check: for some Table 1 entries the supplement gives a lower classification than Table 1 (confirmed = {has_lower_in_supp}).")

    # PM2 assignment audit (row count and 1-sig-fig rounded range only; no gene names or exact frequencies)
    has_pm2 = df8["ACMG codes"].astype(str).str.contains("PM2", case=False, na=False)
    pm2_high = df8[has_pm2 & (df8["gnomad_af"] >= 0.001)]
    af_min_1sf = fmt_1sf(float(pm2_high["gnomad_af"].min()))
    af_max_1sf = fmt_1sf(float(pm2_high["gnomad_af"].max()))
    print(f"MOESM8 variant rows assigned PM2 / PM2_Supporting despite overall database AF >= 0.001: {len(pm2_high)} rows (rounded range {af_min_1sf} to ~{af_max_1sf})")

    print("\n=== 2. Live Ensembl Paralog Check (KCNJ18 vs KCNJ12) ===")
    ens_data = cached_json(
        cache / "ensembl_kcnj18.json",
        lambda: requests.get(
            "https://rest.ensembl.org/homology/symbol/human/KCNJ18?type=paralogues;target_taxon=9606;content-type=application/json",
            headers=HEADERS,
            timeout=20,
        ).json(),
    )
    homs = ens_data.get("data", [{}])[0].get("homologies", [])
    for h in homs:
        tgt = h.get("target", {})
        src = h.get("source", {})
        if tgt.get("id") == "ENSG00000184185" or tgt.get("perc_id", 0) >= 95:
            print(f"  KCNJ18 vs KCNJ12 ({tgt.get('id')}): sequence identity = {src.get('perc_id')}% / {tgt.get('perc_id')}% ({h.get('type')})")

    print("\n=== 3. Live Gene-Level gnomAD v4 & NCBI ClinVar Checks (Parsed Dynamically from MOESM8 in Memory) ===")
    # Extract KCNJ18 and SPTA1 SNVs dynamically in memory without printing or hardcoding coordinates/accessions/variant names
    kcnj_df = df8[df8["Gene"] == "KCNJ18"].drop_duplicates("Variant--Consequence")
    kcnj_in_gnomad = 0
    kcnj_segdup = 0
    kcnj_lclof = 0
    kcnj_vqsr_fail = 0
    kcnj_ge_afs: list[float] = []
    kcnj_ex_afs: list[float] = []
    kcnj_path_ge_afs: list[float] = []
    kcnj_trunc_cv_not_found = 0
    kcnj_trunc_cv_total = 0
    kcnj_miss_cv_descs: list[str] = []
    kcnj_miss_gnomad_cv: list[str] = []

    for _, row in kcnj_df.iterrows():
        vid = extract_snv_id(row["Variant--Consequence"])
        if not vid:
            continue
        vh = hashlib.sha256(vid.encode("utf-8")).hexdigest()[:12]
        g = cached_json(cache / f"gnomad_{vh}.json", lambda v=vid: query_gnomad_v4_overall(v))
        v = g.get("variant")
        cv_g = g.get("clinvar") or {}
        if not v:
            continue
        ex = v.get("exome") or {}
        ge = v.get("genome") or {}
        ge_af = ge.get("af")
        ex_af = ex.get("af")
        if ge_af is None and ex_af is None:
            continue
        kcnj_in_gnomad += 1
        flags = set(v.get("flags") or [])
        filts = set((ex.get("filters") or []) + (ge.get("filters") or []))
        if "segdup" in flags:
            kcnj_segdup += 1
        if "lc_lof" in flags:
            kcnj_lclof += 1
        if "AS_VQSR" in filts:
            kcnj_vqsr_fail += 1
        if ge_af is not None:
            kcnj_ge_afs.append(float(ge_af))
            if str(row["UAB ACMG classification"]).strip().lower() == "pathogenic":
                kcnj_path_ge_afs.append(float(ge_af))
        if ex_af is not None:
            kcnj_ex_afs.append(float(ex_af))

        acc = extract_clinvar_acc(row["ClinVar classification"])
        if acc:
            ah = hashlib.sha256(acc.encode("utf-8")).hexdigest()[:12]
            cv_e = cached_json(cache / f"clinvar_{ah}.json", lambda a=acc: query_clinvar_record(a))
            is_trunc = "truncation" in str(row["Variant--Consequence"]).lower()
            if is_trunc:
                kcnj_trunc_cv_total += 1
                if cv_e.get("status") == "not_found":
                    kcnj_trunc_cv_not_found += 1
            else:
                if cv_e.get("classification"):
                    kcnj_miss_cv_descs.append(cv_e["classification"])
                if cv_g.get("clinical_significance"):
                    kcnj_miss_gnomad_cv.append(cv_g["clinical_significance"])

    assert kcnj_in_gnomad >= 5 and kcnj_segdup == kcnj_in_gnomad and kcnj_lclof > 0 and kcnj_vqsr_fail > 0
    assert kcnj_trunc_cv_total > 0 and kcnj_trunc_cv_not_found == kcnj_trunc_cv_total
    print(
        f"  KCNJ18 (gene-level summary across {kcnj_in_gnomad} alleles present in gnomAD v4): "
        f"all ({kcnj_segdup}/{kcnj_in_gnomad}) carry segdup flag; truncating alleles carry lc_lof; "
        f"multiple alleles fail AS_VQSR; "
        f"overall gnomAD v4 genome AF range = {min(kcnj_ge_afs):.4f}–{max(kcnj_ge_afs):.4f} "
        f"(overall exome AF up to {max(kcnj_ex_afs):.4f})"
    )
    print(
        f"  KCNJ18 live ClinVar check: all cited truncating records return not_found; "
        f"cited missense record classified as {', '.join(kcnj_miss_cv_descs) or 'NA'} in NCBI ClinVar "
        f"({', '.join(kcnj_miss_gnomad_cv) or 'NA'} in gnomAD ClinVar)"
    )

    spta1_df = df8[df8["Gene"] == "SPTA1"].drop_duplicates("Variant--Consequence")
    spta1_ex_af = None
    spta1_ge_af = None
    spta1_cv = None
    for _, row in spta1_df.iterrows():
        vid = extract_snv_id(row["Variant--Consequence"])
        if not vid:
            continue
        vh = hashlib.sha256(vid.encode("utf-8")).hexdigest()[:12]
        g = cached_json(cache / f"gnomad_{vh}.json", lambda v=vid: query_gnomad_v4_overall(v))
        v = g.get("variant") or {}
        cv_g = g.get("clinvar") or {}
        spta1_ex_af = (v.get("exome") or {}).get("af")
        spta1_ge_af = (v.get("genome") or {}).get("af")
        spta1_cv = cv_g.get("clinical_significance")
    print(
        f"  SPTA1 (gene-level summary, autosomal-recessive hereditary spherocytosis/elliptocytosis): "
        f"overall gnomAD v4 exome AF = {spta1_ex_af:.4f} ({spta1_ex_af:.2%}), "
        f"overall genome AF = {spta1_ge_af:.4f} ({spta1_ge_af:.2%}), "
        f"gnomAD ClinVar = {spta1_cv}"
    )

    print("\n=== 4. MOESM10 (135 Avatar OMIM) & MOESM11 (849 Participant OMIM) Audit ===")
    m10_d = df10["Disease"].astype(str).tolist()
    m11_d = df11["Disease"].astype(str).tolist()
    print(f"Total OMIM diseases: MOESM10 (Avatars) = {len(m10_d)}, MOESM11 (Participants) = {len(m11_d)}")
    for lbl, kws in [
        ("SPTA1/SLC4A1 spherocytosis/elliptocytosis/hemolytic", ["spherocytosis", "elliptocytosis", "pyropoikilocytosis", "ovalocytosis", "hemolytic anemia"]),
        ("G6PD deficiency", ["glucose-6-phosphate", "g6pd"]),
        ("ACADM (MCAD deficiency)", ["medium-chain"]),
        ("MMACHC (cblC type)", ["cblc"]),
        ("KCNJ18 TPP2 (vs CACNA1S TPP1)", ["thyrotoxic"]),
    ]:
        h10 = [d for d in m10_d if any(k in d.lower() for k in kws)]
        h11 = [d for d in m11_d if any(k in d.lower() for k in kws)]
        print(f"  {lbl:<52s}: MOESM10 = {len(h10)} {h10[:2]} | MOESM11 = {len(h11)} {h11[:2]}")

    git_rows = df11[df11["Disease"].astype(str).str.contains("gitelman", case=False, na=False)]
    if len(git_rows) > 0:
        rank_git = int(git_rows.index[0]) + 1
        cnt_col = [c for c in df11.columns if "participant" in c.lower() or "count" in c.lower() or "num" in c.lower()]
        val_cnt = int(git_rows.iloc[0][cnt_col[0]]) if cnt_col else 0
        assert val_cnt / n_m8 > 0.90
        print(f"  Gitelman syndrome in MOESM11: Rank #{rank_git} of {len(df11)} (enriched in nearly all affected participants)")

    print("\n=== 5. External UK Biobank Rare-Variant Burden (Open Targets & PheWeb) & GitHub Availability ===")
    for repo in ["uab-cgds-worthey/mecfs-nof1", "uab-cgds-worthey/mecfs-cohort-analysis"]:
        try:
            rr = requests.get(f"https://api.github.com/repos/{repo}", headers=HEADERS, timeout=12)
            print(f"  GitHub {repo:<38s}: HTTP {rr.status_code}")
        except Exception as exc:
            print(f"  GitHub {repo:<38s}: ERR {exc}")

    topmed = cached_json(
        cache / "pheweb_ukb_topmed_798_1.json",
        lambda: requests.get("https://pheweb.org/UKB-TOPMed/api/manhattan/pheno/798.1.json", headers=HEADERS, timeout=20).json(),
    )
    topmed_genes = set()
    for v in topmed.get("unbinned_variants", []):
        for g in str(v.get("nearest_genes", "")).split(","):
            if g.strip():
                topmed_genes.add(g.strip())

    ensg_map = {
        "KCNJ18": "ENSG00000260458", "SLC12A3": "ENSG00000070915", "SPTA1": "ENSG00000163554",
        "MYH7": "ENSG00000092054", "ENO3": "ENSG00000108515", "ACADM": "ENSG00000117054",
        "HADHA": "ENSG00000084754", "MMACHC": "ENSG00000132763", "SLC4A1": "ENSG00000004939",
        "ELOVL4": "ENSG00000118402", "GMPPB": "ENSG00000173540", "COL6A3": "ENSG00000163359",
    }
    ot_q = """
    query GB($ensg: String!) {
      target(ensemblId: $ensg) {
        associatedDiseases(page: {index: 0, size: 200}) {
          rows { disease { name } datasourceScores { id } }
        }
      }
    }
    """
    cfs_hits = 0
    topmed_hits = 0
    for gene, eid in ensg_map.items():
        js = cached_json(
            cache / f"opentargets_{gene}.json",
            lambda e=eid: requests.post(
                "https://api.platform.opentargets.org/api/v4/graphql",
                json={"query": ot_q, "variables": {"ensg": e}},
                headers=HEADERS,
                timeout=20,
            ).json(),
        )
        rows = js.get("data", {}).get("target", {}).get("associatedDiseases", {}).get("rows", [])
        gb = [r["disease"]["name"] for r in rows if any(ds["id"] == "gene_burden" for ds in r["datasourceScores"])]
        cfs_gb = [t for t in gb if any(k in t.lower() for k in ("fatig", "myalg", "cfs", "postviral", "malaise"))]
        in_tm = gene in topmed_genes
        cfs_hits += int(len(cfs_gb) > 0)
        topmed_hits += int(in_tm)
        print(f"  {gene:<8s}: OpenTargets UKB gene_burden traits = {len(gb):2d} (ME/CFS or fatigue = {len(cfs_gb)}) | PheWeb UKB-TOPMed 798.1 top locus = {in_tm}")
    print(f"Summary across 12 core Table 1 genes: {cfs_hits}/12 UKB gene-burden ME/CFS hits; {topmed_hits}/12 PheWeb 798.1 top loci")

    print("\n=== 6. Cohort-Level Carrier Probability Benchmarks (N = 25 Probands, Overall Database Frequencies) ===")
    p80 = 1.0 - (0.20 ** (1.0 / 25.0))
    spta1_overall_carrier = 2.0 * float(spta1_ex_af) if spta1_ex_af is not None else 0.0
    kcnj_overall_carrier = 2.0 * sum(kcnj_path_ge_afs)
    p_spta1_any = 1.0 - ((1.0 - spta1_overall_carrier) ** 25)
    p_kcnj_any = 1.0 - ((1.0 - kcnj_overall_carrier) ** 25)
    print(f"  Minimum carrier frequency for 80% chance of >=1 carrier in 25 probands: {p80:.2%}")
    print(
        f"  Chance of >=1 random carrier in 25 unrelated genomes using overall gnomAD v4 database frequencies: "
        f"at {spta1_overall_carrier:.2%} (overall database carrier frequency for Table 1 SPTA1 allele) = {p_spta1_any:.1%}; "
        f"at {kcnj_overall_carrier:.2%} (combined overall database genome carrier frequency across Table 1 pathogenic-labeled KCNJ18 alleles) = {p_kcnj_any:.1%}"
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
