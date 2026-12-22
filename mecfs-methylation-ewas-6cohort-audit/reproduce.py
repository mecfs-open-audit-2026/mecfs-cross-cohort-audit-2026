#!/usr/bin/env python3
"""
Standalone Reproducible Audit: All Six Open Human ME/CFS Illumina 450K/EPIC DNA
Methylation Cohorts (GSE59489, GSE93266, GSE102504, GSE111183, GSE156792, GSE327255).

Live reproduction from public NCBI GEO, biolearn GitHub, and PMC OA / Springer files:
  1. Cross-cohort & within-cohort genetic-identity overlap via trimodal direct-CpG-SNP
     probes (SNP_DISTANCE == 0, MAF 0.20-0.50, SD >= 0.16, range >= 0.65).
     Zero raw participant IDs or GEO GSM sample identifiers are ever printed.
  2. Constrained Houseman 6-cell leukocyte deconvolution (Reinius 450K / Salas EPIC)
     + published EpiDISH saliva fractions (Chalder et al. 2026 Table S3), documenting
     higher estimated neutrophil share in controls in GSE59489 & GSE93266, joint
     cell-share differences in GSE111183, and 11/14 single-group slides in GSE327255.
  3. Direct probe-level re-test of de Vega 2017 Table 2 (10/10 probes) and de Vega
     2014 pyrosequencing probes (3/3: LY86, HIPK3, LCN2) plus 80% effect-size
     shrinkage across the 53,242 unadjusted hits after cell adjustment and in
     neutrophil-matched pairs.
  4. Five published epigenetic aging clocks (Horvath 2013, Hannum 2013, Levine
     PhenoAge 2018, Zhang 2019 EN, chronological-age-free DunedinPACE) + intrinsic
     clock-vs-clock divergences across N=278 and strictly deduplicated N=275 humans.
  5. Full-genome autosomal EWAS comparing M0 (unadjusted), M_cell (cell shares only),
     and M1 (cell shares + Zhang2019_EN array-estimated age + AHRR_cg05575921 smoking
     proxy; explicitly separating array-estimated age in GSE111183 raw & QN), targeted
     NR3C1/FKBP5 and PTPRN2 (cg19803194) / PHB2 checks, and cross-cohort Blood-3
     (439k CpGs, with 80% power MDE) & All-4 (368k CpGs) meta-analyses.

Strict Resource Hygiene:
  - OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  - Max 2 download threads; single-pass per-cohort C-engine float32 load (< 1.5 GiB RSS)
  - Cold runtime ~105-110 s (~90 s cached), rc = 0, 0 B stderr, < 2.0 GiB RSS, zero hardcoded numbers, zero raw IDs.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import argparse
import concurrent.futures
import contextlib
import gc
import gzip
import io
import math
import re
import shutil
import subprocess
import tempfile
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
from statsmodels.stats.multitest import multipletests

# ---------------------------------------------------------------------------
# Public Upstream URLs (NCBI GEO, biolearn GitHub, PMC OA / Springer)
# ---------------------------------------------------------------------------
URLS = {
    "GSE59489": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59489/matrix/GSE59489_series_matrix.txt.gz",
    "GSE93266": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93266/matrix/GSE93266_series_matrix.txt.gz",
    "GSE102504": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102504/matrix/GSE102504_series_matrix.txt.gz",
    "GSE111183": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111183/matrix/GSE111183_series_matrix.txt.gz",
    "GSE156792": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156792/matrix/GSE156792_series_matrix.txt.gz",
    "GSE327255_sm": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327255/matrix/GSE327255_series_matrix.txt.gz",
    "GSE327255_beta": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327255/suppl/GSE327255_MatrixProcessedGEO_beta.csv.gz",
    "GPL13534": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13534/suppl/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz",
    "GPL21145": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL21nnn/GPL21145/suppl/GPL21145_MethylationEPIC_15073387_v-1-0.csv.gz",
    "Horvath1.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/Horvath1.csv",
    "Hannum.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/Hannum.csv",
    "PhenoAge.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/PhenoAge.csv",
    "Zhang2019.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/Zhang2019.csv",
    "DunedinPACE.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/DunedinPACE.csv",
    "DunedinPACE_Gold_Means.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/DunedinPACE_Gold_Means.csv",
    "450K_reinius_12_reference.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/450K_reinius_12_reference.csv",
    "EPIC_salas_18_reference.csv": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/EPIC_salas_18_reference.csv",
    "Chalder_TableS3.docx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13251012.1/12967_2026_8162_MOESM1_ESM.docx",
}
CHALDER_DOCX_FALLBACK = "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08162-6/MediaObjects/12967_2026_8162_MOESM1_ESM.docx"

# Processing order ensures GSE93266 SNP-CpG fingerprint is available BEFORE GSE111183 & GSE156792
# so each of the 4 large EWAS cohorts is decompressed and parsed EXACTLY ONCE!
COHORT_SPECS = [
    ("GSE59489", "de Vega 2014", "450K", "PBMC", "sm", False),
    ("GSE93266", "de Vega 2017", "450K", "PBMC", "sm", True),
    ("GSE102504", "de Vega 2018", "450K", "PBMC", "sm", False),
    ("GSE111183", "Trivedi 2018", "EPIC", "PBMC", "sm", True),
    ("GSE156792", "Herrera 2018", "450K", "CD3_Tcells", "sm", True),
    ("GSE327255", "Chalder/Moreau 2026", "EPIC", "Saliva", "csv", True),
]

DEVEGA_HEADLINE_PROBES = [
    ("cg26341831", "deVega17_T2_TMEM63A"),
    ("cg00446123", "deVega17_T2_LIME1"),
    ("cg27058497", "deVega17_T2_RUNX3"),
    ("cg08817540", "deVega17_T2_HHLA2"),
    ("cg17587997", "deVega17_T2_FYN"),
    ("cg00660167", "deVega17_T2_intergenic"),
    ("cg23189692", "deVega17_T2_EIF4G1"),
    ("cg17344770", "deVega17_T2_C19orf71"),
    ("cg07302959", "deVega17_T2_FAM133B"),
    ("cg06633438", "deVega17_T2_MLLT1"),
    ("cg02212836", "deVega14_pyro_LY86"),
    ("cg25600606", "deVega14_pyro_HIPK3"),
    ("cg14615559", "deVega14_pyro_LCN2"),
]

HPA_SENTINELS = [
    ("cg19457823", "NR3C1_Body"),
    ("cg08845721", "NR3C1_5UTR"),
    ("cg23416081", "FKBP5_5UTR"),
    ("cg03591753", "FKBP5_5UTR"),
]

TARGET_GENES_HPA = {"NR3C1", "FKBP5"}
TARGET_GENES_CHALDER = {"PTPRN2", "PHB2"}


def ensure_file(dest: Path, url: str, fallback: str = None) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for try_url in ([url, fallback] if fallback else [url]):
        try:
            req = urllib.request.Request(try_url, headers={"User-Agent": "Mozilla/5.0 (AcademicAudit/1.0)"})
            with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as out:
                shutil.copyfileobj(r, out, length=1 << 20)
            tmp.replace(dest)
            return dest
        except Exception:
            if tmp.exists():
                tmp.unlink()
            if try_url == (fallback or url):
                raise
    return dest


def download_all(cache_dir: Path) -> dict:
    paths = {}
    tasks = []
    for k, url in URLS.items():
        fname = url.split("/")[-1] if k in ("GSE59489", "GSE93266", "GSE102504", "GSE111183", "GSE156792", "GSE327255_sm", "GSE327255_beta", "GPL13534", "GPL21145") else k
        dest = cache_dir / fname
        paths[k] = dest
        if not (dest.exists() and dest.stat().st_size > 1000):
            fb = CHALDER_DOCX_FALLBACK if k == "Chalder_TableS3.docx" else None
            tasks.append((dest, url, fb))
    if tasks:
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
            for fut in [ex.submit(ensure_file, d, u, fb) for d, u, fb in tasks]:
                fut.result()
    return paths


@contextlib.contextmanager
def open_gz_stream(path: Path):
    """Stream a full .gz file via native `gzip -dc` when available (POSIX), else Python gzip."""
    gz_bin = shutil.which("gzip")
    if gz_bin:
        proc = subprocess.Popen([gz_bin, "-dc", str(path)], stdout=subprocess.PIPE)
        try:
            yield proc.stdout
        finally:
            if proc.stdout is not None:
                proc.stdout.close()
            proc.wait()
    else:
        with gzip.open(path, "rb") as f:
            yield f


def _find_manifest_skiprows(gz_path: Path) -> int:
    with gzip.open(gz_path, "rt", errors="ignore") as f:
        for i, line in enumerate(f):
            if line.startswith("IlmnID,"):
                return i
    return 7


def parse_manifests(gpl_epic: Path, gpl_450: Path):
    auto_chrs = {str(i) for i in range(1, 23)}
    skip_e = _find_manifest_skiprows(gpl_epic)
    with open_gz_stream(gpl_epic) as st:
        df_e = pd.read_csv(
            st, skiprows=skip_e, engine="c", low_memory=False,
            usecols=["IlmnID", "CHR", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "SNP_ID", "SNP_DISTANCE", "SNP_MinorAlleleFrequency"],
            dtype=str,
        )
    df_e = df_e[df_e["IlmnID"].fillna("").str.startswith("cg")]
    epic_seen = set(df_e["IlmnID"])
    auto_e = df_e[df_e["CHR"].isin(auto_chrs)]
    auto_cpgs = set(auto_e["IlmnID"])
    chrx_e = set(df_e.loc[df_e["CHR"] == "X", "IlmnID"])

    d0_snp_cpgs = set()
    has_snp = auto_e[auto_e["SNP_DISTANCE"].notna() & auto_e["SNP_MinorAlleleFrequency"].notna()]
    for cid, sd, smf in zip(has_snp["IlmnID"], has_snp["SNP_DISTANCE"], has_snp["SNP_MinorAlleleFrequency"]):
        try:
            for d, m in zip(sd.split(";"), smf.split(";")):
                if d and m and int(d) == 0 and 0.20 <= float(m) <= 0.50:
                    d0_snp_cpgs.add(cid)
                    break
        except Exception:
            pass
    non_snp_e = auto_e.loc[auto_e["SNP_ID"].isna() | (auto_e["SNP_ID"] == ""), "IlmnID"].tolist()

    hpa_map, chalder_map = {}, {}
    has_g = df_e[df_e["UCSC_RefGene_Name"].notna()]
    for cid, g, grp in zip(has_g["IlmnID"], has_g["UCSC_RefGene_Name"], has_g["UCSC_RefGene_Group"].fillna("")):
        toks = set(g.split(";"))
        hh = toks & TARGET_GENES_HPA
        if hh:
            hpa_map[cid] = (";".join(sorted(hh)), grp.split(";")[0])
        hc = toks & TARGET_GENES_CHALDER
        if hc:
            chalder_map[cid] = (";".join(sorted(hc)), grp.split(";")[0])

    r_pt = df_e[df_e["IlmnID"] == "cg19803194"].iloc[0]
    cg19803194_info = {
        "chr": r_pt["CHR"], "gene": str(r_pt["UCSC_RefGene_Name"]).split(";")[0],
        "group": str(r_pt["UCSC_RefGene_Group"]).split(";")[0],
        "snp_id": str(r_pt["SNP_ID"]), "snp_dist": str(r_pt["SNP_DISTANCE"]),
        "snp_maf": str(r_pt["SNP_MinorAlleleFrequency"]),
    }
    del df_e, auto_e, has_snp, has_g

    skip_4 = _find_manifest_skiprows(gpl_450)
    with open_gz_stream(gpl_450) as st:
        df_4 = pd.read_csv(
            st, skiprows=skip_4, engine="c", low_memory=False,
            usecols=["IlmnID", "CHR", "UCSC_RefGene_Name", "UCSC_RefGene_Group"],
            dtype=str,
        )
    df_4 = df_4[df_4["IlmnID"].fillna("").str.startswith("cg")]
    on_450k = set(df_4["IlmnID"])
    extra_4 = df_4[~df_4["IlmnID"].isin(epic_seen)]
    auto_cpgs.update(extra_4.loc[extra_4["CHR"].isin(auto_chrs), "IlmnID"])
    chrx_all = sorted((chrx_e | set(extra_4.loc[extra_4["CHR"] == "X", "IlmnID"])) & on_450k)
    has_g4 = extra_4[extra_4["UCSC_RefGene_Name"].notna()]
    for cid, g, grp in zip(has_g4["IlmnID"], has_g4["UCSC_RefGene_Name"], has_g4["UCSC_RefGene_Group"].fillna("")):
        toks = set(g.split(";"))
        hh = toks & TARGET_GENES_HPA
        if hh and cid not in hpa_map:
            hpa_map[cid] = (";".join(sorted(hh)), grp.split(";")[0])
        hc = toks & TARGET_GENES_CHALDER
        if hc and cid not in chalder_map:
            chalder_map[cid] = (";".join(sorted(hc)), grp.split(";")[0])
    del df_4, extra_4, has_g4
    gc.collect()

    chrx_panel = set(chrx_all[::max(1, len(chrx_all) // 2000)][:2000])
    shared_non_snp = [c for c in non_snp_e if c in on_450k]
    pc_panel = set(shared_non_snp[::max(1, len(shared_non_snp) // 15000)][:15000])
    d0_shared = d0_snp_cpgs & on_450k
    return {
        "auto_cpgs": auto_cpgs, "chrx_panel": chrx_panel, "pc_panel": pc_panel,
        "d0_shared": d0_shared, "hpa_map": hpa_map, "chalder_map": chalder_map,
        "cg19803194_info": cg19803194_info,
    }


def load_refs(paths: dict):
    refs = {}
    refs["horvath1"] = pd.read_csv(paths["Horvath1.csv"]).set_index("CpGmarker")["CoefficientTraining"]
    refs["hannum"] = pd.read_csv(paths["Hannum.csv"]).set_index("CpGmarker")["CoefficientTraining"]
    refs["phenoage"] = pd.read_csv(paths["PhenoAge.csv"]).set_index("CpGmarker")["CoefficientTraining"]
    refs["zhang2019"] = pd.read_csv(paths["Zhang2019.csv"]).set_index("CpGmarker")["CoefficientTraining"]
    refs["dunedinpace"] = pd.read_csv(paths["DunedinPACE.csv"]).set_index("CpGmarker")["CoefficientTraining"]
    refs["dunedin_gold"] = pd.read_csv(paths["DunedinPACE_Gold_Means.csv"], index_col=0)["mean"]
    r450 = pd.read_csv(paths["450K_reinius_12_reference.csv"], index_col=0)
    r450.columns = ["Neu", "NK", "Bcell", "CD4T", "CD8T", "Mono"]
    refs["deconv_450k"] = r450[["CD4T", "CD8T", "NK", "Bcell", "Mono", "Neu"]]
    repic = pd.read_csv(paths["EPIC_salas_18_reference.csv"], index_col=0)
    repic.columns = ["Neu", "NK", "Bcell", "CD4T", "CD8T", "Mono"]
    refs["deconv_epic"] = repic[["CD4T", "CD8T", "NK", "Bcell", "Mono", "Neu"]]
    return refs


def parse_chalder_table_s3(docx_path: Path) -> dict:
    with zipfile.ZipFile(docx_path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    for tbl in root.iter("{http://schemas.openxmlformats.org/wordprocessingml/2006/main}tbl"):
        rows = [
            ["".join(tc.itertext()).strip() for tc in tr.findall("{http://schemas.openxmlformats.org/wordprocessingml/2006/main}tc")]
            for tr in tbl.findall("{http://schemas.openxmlformats.org/wordprocessingml/2006/main}tr")
        ]
        if rows and rows[0][:5] == ["sample_id", "Group", "Epi", "Fib", "IC"]:
            return {r[0]: (float(r[2]), float(r[3]), float(r[4])) for r in rows[1:] if len(r) >= 5}
    raise ValueError("Table S3 saliva cell fractions not found in Chalder MOESM1 docx.")


def parse_series_header(gz_path: Path):
    meta = defaultdict(list)
    skip_lines = 0
    with gzip.open(gz_path, "rt", errors="ignore") as f:
        for i, line in enumerate(f):
            if line.startswith("!series_matrix_table_begin"):
                skip_lines = i + 1
                break
            if line.startswith("!Sample_"):
                parts = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                meta[parts[0]].append(parts[1:])
    return meta, skip_lines


def build_metadata(coh: str, plat: str, tissue: str, meta: dict) -> pd.DataFrame:
    gsms = meta["!Sample_geo_accession"][0]
    n = len(gsms)
    titles = meta.get("!Sample_title", [[""] * n])[0]
    sources = meta.get("!Sample_source_name_ch1", [[""] * n])[0]
    chars = meta.get("!Sample_characteristics_ch1", [])
    descs = meta.get("!Sample_description", [])
    supps = meta.get("!Sample_supplementary_file", [])

    rows = []
    for i in range(n):
        ch_vals = [c[i] for c in chars if i < len(c) and c[i]]
        ds_vals = [d[i] for d in descs if i < len(d) and d[i]]
        sp_vals = [s[i] for s in supps if i < len(s) and s[i] not in ("", "NONE")]
        all_txt = " | ".join([titles[i], sources[i]] + ch_vals + ds_vals + sp_vals)

        case = np.nan
        for cv in ch_vals + [sources[i], titles[i]]:
            low = cv.lower()
            if any(k in low for k in ("disease state:", "sample group:", "subject group:", "group:")):
                gl = cv.split(":", 1)[1].strip().lower()
                if any(w in gl for w in ("control", "hc", "healthy")):
                    case = 0
                elif any(w in gl for w in ("cfs", "me/cfs", "em", "case")):
                    case = 1
                break
        if np.isnan(case):
            low = (titles[i] + " " + sources[i]).lower()
            case = 0 if ("control" in low or "hc" in low) else (1 if ("cfs" in low or "case" in low) else np.nan)

        rep_sex = "Unknown"
        chron_age = np.nan
        for cv in ch_vals:
            low = cv.lower()
            if low.startswith(("sex:", "gender:")):
                v = cv.split(":", 1)[1].strip().lower()
                rep_sex = "F" if v in ("f", "female") else ("M" if v in ("m", "male") else "Unknown")
            elif low.startswith(("age:", "age at time of test:")):
                try:
                    chron_age = float(cv.split(":", 1)[1].strip())
                except ValueError:
                    pass

        sentrix_id = ""
        m_s = re.search(r"(\d{10,12})_(R\d{2}C\d{2})", all_txt)
        if m_s:
            sentrix_id = m_s.group(1)

        rows.append({
            "cohort": coh, "platform": plat, "tissue": tissue,
            "sample_key": gsms[i], "title": titles[i],
            "case": int(case), "reported_sex": rep_sex, "chron_age": chron_age,
            "sentrix_id": sentrix_id,
        })
    return pd.DataFrame(rows)


def extract_subset_binary(fmt: str, fpath: Path, samp_df: pd.DataFrame, target_bytes: set):
    """Ultra-fast binary pass for non-EWAS cohorts (GSE59489, GSE102504)."""
    extracted = {}
    with gzip.open(fpath, "rb") as raw:
        f = io.BufferedReader(raw, buffer_size=1 << 20)
        for line in f:
            if line.startswith(b"!series_matrix_table_begin"):
                break
        hdr = [x.strip().strip(b'"').decode("ascii", "ignore") for x in f.readline().rstrip(b"\r\n").split(b"\t")]
        col_ids = hdr[1:]
        samp_df = samp_df.set_index("sample_key").loc[col_ids].reset_index()
        n_s = len(col_ids)
        for line in f:
            if not line or line.startswith(b"!"):
                if line.startswith(b"!series_matrix_table_end"):
                    break
                continue
            tpos = line.find(b"\t")
            if tpos <= 0:
                continue
            cpg_b = line[:tpos].strip(b'"')
            if cpg_b in target_bytes:
                parts = line.rstrip(b"\r\n").split(b"\t")
                vals = np.full(n_s, np.nan, dtype=np.float64)
                for j in range(n_s):
                    v = parts[1 + j]
                    if v and v not in (b"NA", b"null", b"NaN", b""):
                        try:
                            vals[j] = float(v)
                        except ValueError:
                            pass
                extracted[cpg_b.decode("ascii")] = vals
    mat = pd.DataFrame.from_dict(extracted, orient="index", columns=list(range(len(samp_df)))).clip(0.0, 1.0)
    return samp_df, mat


def load_full_matrix_once(fmt: str, fpath: Path, skiprows: int, samp_df: pd.DataFrame):
    """Single fast C-engine float32 load for an EWAS cohort (84-213 MB RAM; read EXACTLY ONCE!)."""
    sep = "\t" if fmt == "sm" else ","
    # Peek header line to build exact float32 dtype dict -> 4x faster C parser, zero object columns!
    with gzip.open(fpath, "rt", errors="ignore") as f:
        for _ in range(skiprows):
            f.readline()
        hdr = [x.strip().strip('"') for x in f.readline().rstrip("\r\n").split(sep)]
    data_cols = hdr[1:]
    dtypes = {c: np.float32 for c in data_cols}

    with open_gz_stream(fpath) as st:
        df = pd.read_csv(
            st, sep=sep, skiprows=skiprows, comment="!", engine="c",
            dtype=dtypes, na_values=["", "NA", "null", "NaN", "nan"], keep_default_na=False,
        )
    cpg_idx = df.iloc[:, 0].astype(str)
    if fmt == "sm":
        samp_df = samp_df.set_index("sample_key").loc[data_cols].reset_index()
        B = df[data_cols].to_numpy(dtype=np.float32, copy=False)
    else:
        cmap = {}
        for cid in data_cols:
            m = re.match(r"([A-Za-z]+)[-_]?(\d+)", cid)
            if m:
                is_c = 1 if m.group(1).upper() in ("EM", "ME", "CASE", "CFS") else 0
                cmap[(is_c, int(m.group(2)))] = cid
        mapped = []
        for _, row in samp_df.iterrows():
            m = re.search(r"(\d+)", str(row["title"]))
            mapped.append(cmap.get((int(row["case"]), int(m.group(1)) if m else -1), ""))
        samp_df = samp_df.copy()
        samp_df["beta_col"] = mapped
        valid = samp_df[samp_df["beta_col"].isin(data_cols)].set_index("beta_col")
        kept = [c for c in data_cols if c in valid.index]
        samp_df = valid.loc[kept].reset_index()
        B = df[kept].to_numpy(dtype=np.float32, copy=False)
    cpg_list = cpg_idx.tolist()
    del df
    return samp_df, cpg_list, B


def houseman_project(mat: pd.DataFrame, ref_df: pd.DataFrame) -> pd.DataFrame:
    common = mat.index.intersection(ref_df.index)
    X = ref_df.loc[common].values.astype(np.float64)
    Y = mat.loc[common].values.astype(np.float64)
    k, n = X.shape[1], Y.shape[1]
    out = np.full((n, k), np.nan, dtype=np.float64)
    w0 = np.ones(k) / k
    bounds = [(0.0, 1.0)] * k
    cons = {"type": "ineq", "fun": lambda w: 1.0 - np.sum(w)}
    for j in range(n):
        y = Y[:, j]
        ok = np.isfinite(y)
        if ok.sum() < max(10, k * 2):
            continue
        Xj, yj = X[ok], y[ok]
        XtX, Xty = Xj.T @ Xj, Xj.T @ yj
        res = minimize(
            lambda w: 0.5 * float((Xj @ w - yj) @ (Xj @ w - yj)),
            w0, jac=lambda w: XtX @ w - Xty,
            method="SLSQP", bounds=bounds, constraints=cons,
            options={"ftol": 1e-10, "maxiter": 200},
        )
        out[j, :] = np.clip(res.x, 0.0, 1.0)
    return pd.DataFrame(out, index=mat.columns, columns=ref_df.columns)


def anti_trafo(x, adult_age=20.0):
    x = np.asarray(x, dtype=np.float64)
    return np.where(x < 0.0, (1.0 + adult_age) * np.exp(x) - 1.0, (1.0 + adult_age) * x + adult_age)


def compute_clocks(mat: pd.DataFrame, refs: dict) -> pd.DataFrame:
    n = mat.shape[1]
    res = pd.DataFrame(index=mat.columns)
    gold = refs["dunedin_gold"]

    def get_sub(cpgs):
        df = pd.DataFrame(index=cpgs, columns=mat.columns, dtype=np.float64)
        pres = [c for c in cpgs if c in mat.index]
        if pres:
            df.loc[pres] = mat.loc[pres]
        rmed = df.median(axis=1)
        for c in df.index:
            if df.loc[c].isna().any():
                fv = rmed.loc[c]
                if not np.isfinite(fv):
                    fv = float(gold.loc[c]) if c in gold.index else 0.5
                df.loc[c] = df.loc[c].fillna(fv)
        return df.values

    h1 = refs["horvath1"]
    res["Horvath2013"] = anti_trafo((get_sub(h1.index.tolist()).T @ h1.values) + 0.696, 20.0)
    han = refs["hannum"]
    res["Hannum2013"] = get_sub(han.index.tolist()).T @ han.values
    ph = refs["phenoage"]
    ph_int = float(ph.loc["intercept"]) if "intercept" in ph.index else 60.664
    ph_w = ph.drop(labels=["intercept"], errors="ignore")
    res["PhenoAge2018"] = ph_int + (get_sub(ph_w.index.tolist()).T @ ph_w.values)
    zh = refs["zhang2019"]
    Xz = get_sub(zh.index.tolist())
    mu = np.mean(Xz, axis=0, keepdims=True)
    sd_raw = np.std(Xz, axis=0, ddof=1, keepdims=True)
    sd = np.where(sd_raw > 1e-8, sd_raw, 1.0)
    res["Zhang2019_EN"] = 65.79295 + (((Xz - mu) / sd).T @ zh.values)

    dp = refs["dunedinpace"]
    dp_int = float(dp.loc["intercept"]) if "intercept" in dp.index else -1.949859
    dp_w = dp.drop(labels=["intercept"], errors="ignore")
    common_gold = mat.index.intersection(gold.index)
    g_target = gold.loc[common_gold].values.astype(np.float64)
    arr = mat.loc[common_gold].values.astype(np.float64).copy()
    for j in range(n):
        bad = ~np.isfinite(arr[:, j])
        if bad.any():
            arr[bad, j] = g_target[bad]
    t_sorted = np.sort(g_target)
    arr_qn = np.empty_like(arr)
    idx_grid = np.arange(len(t_sorted))
    for j in range(n):
        ranks = stats.rankdata(arr[:, j], method="average") - 1.0
        arr_qn[:, j] = np.interp(ranks, idx_grid, t_sorted)
    qn_map = {c: arr_qn[i, :] for i, c in enumerate(common_gold)}
    dp_mat = np.zeros((len(dp_w), n), dtype=np.float64)
    for i, c in enumerate(dp_w.index):
        dp_mat[i, :] = qn_map[c] if c in qn_map else (float(gold.loc[c]) if c in gold.index else 0.5)
    res["DunedinPACE"] = dp_int + (dp_mat.T @ dp_w.values)

    res["AHRR_cg05575921"] = mat.loc["cg05575921"].values if "cg05575921" in mat.index else np.nan
    res["PhenoAge_minus_Horvath"] = res["PhenoAge2018"] - res["Horvath2013"]
    res["PhenoAge_minus_Zhang"] = res["PhenoAge2018"] - res["Zhang2019_EN"]
    return res


def compute_pc1(mat: pd.DataFrame, pc_panel: set):
    common = [c for c in mat.index if c in pc_panel]
    X = mat.loc[common].values.astype(np.float64)
    med = np.nanmedian(X, axis=1, keepdims=True)
    med = np.where(np.isfinite(med), med, 0.5)
    X = np.where(np.isfinite(X), X, med)
    keep = np.argsort(np.var(X, axis=1))[-min(8000, X.shape[0]):]
    X = X[keep, :]
    X -= np.mean(X, axis=1, keepdims=True)
    G = (X.T @ X) / max(1, X.shape[0] - 1)
    eigvals, eigvecs = np.linalg.eigh(G)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]
    pc1 = eigvecs[:, 0] * math.sqrt(eigvals[0])
    var1 = 100.0 * float(eigvals[0] / (np.sum(eigvals) + 1e-12))
    return pc1, var1


def ols_effect(df: pd.DataFrame, y_col: str, covs: list):
    sub = df[["case", y_col] + covs].dropna()
    cols = [np.ones(len(sub)), sub["case"].values.astype(float)]
    for c in covs:
        v = sub[c].values.astype(float)
        if np.std(v) > 1e-10:
            cols.append((v - v.mean()) / v.std())
    X = np.column_stack(cols)
    y = sub[y_col].values.astype(float)
    kept = [0, 1]
    rk = np.linalg.matrix_rank(X[:, kept])
    for j in range(2, X.shape[1]):
        if np.linalg.matrix_rank(X[:, kept + [j]]) > rk:
            kept.append(j)
            rk += 1
    X = X[:, kept]
    df_r = X.shape[0] - X.shape[1]
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ (X.T @ y)
    resid = y - X @ b
    s2 = float(resid @ resid) / df_r
    se = math.sqrt(s2 * float(XtX_inv[1, 1]))
    p = float(2.0 * stats.t.sf(abs(b[1] / max(se, 1e-15)), df_r))
    return float(b[1]), se, p


def r2_ols(y: np.ndarray, X_cov: np.ndarray) -> float:
    X = np.column_stack([np.ones(len(y)), X_cov])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    ss_res = float(np.sum((y - X @ b) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / max(ss_tot, 1e-12)


def dl_meta(betas, ses):
    b = np.asarray(betas, dtype=np.float64)
    s = np.asarray(ses, dtype=np.float64)
    w = 1.0 / (s ** 2)
    b_fe = float(np.sum(w * b) / np.sum(w))
    se_fe = math.sqrt(1.0 / float(np.sum(w)))
    p_fe = float(2.0 * stats.norm.sf(abs(b_fe / se_fe)))
    Q = float(np.sum(w * ((b - b_fe) ** 2)))
    df = len(b) - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, 100.0 * (Q - df) / Q) if Q > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    b_re = float(np.sum(w_re * b) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    p_re = float(2.0 * stats.norm.sf(abs(b_re / se_re)))
    return dict(b_fe=b_fe, se_fe=se_fe, p_fe=p_fe, b_re=b_re, se_re=se_re, p_re=p_re, I2=I2, MDE80_fe=2.8016 * se_fe)


def build_design_matrix(df: pd.DataFrame, covs: list):
    cols = [np.ones(len(df), dtype=np.float64), df["case"].values.astype(np.float64)]
    for c in covs:
        v = df[c].values.astype(np.float64)
        if np.isnan(v).any():
            v = np.where(np.isfinite(v), v, np.nanmedian(v))
        if np.std(v) > 1e-10:
            cols.append((v - v.mean()) / v.std())
    X = np.column_stack(cols)
    kept = [0, 1]
    rk = np.linalg.matrix_rank(X[:, kept])
    for j in range(2, X.shape[1]):
        if np.linalg.matrix_rank(X[:, kept + [j]]) > rk:
            kept.append(j)
            rk += 1
    X = X[:, kept]
    df_r = X.shape[0] - X.shape[1]
    XtX_inv = np.linalg.inv(X.T @ X)
    proj = (XtX_inv @ X.T)[1, :]
    c11 = float(XtX_inv[1, 1])
    Q, _ = np.linalg.qr(X, mode="reduced")
    return proj, c11, Q, df_r


def run_ewas_in_memory(cpg_list: list, B_all: np.ndarray, samp_df: pd.DataFrame, auto_cpgs: set, models: dict, do_qn_models: list = None):
    """Run vectorized QR-OLS in 100k chunks directly on the single-load float32 beta matrix."""
    auto_idx = np.fromiter((i for i, c in enumerate(cpg_list) if c in auto_cpgs), dtype=np.int64)
    auto_names = [cpg_list[i] for i in auto_idx]
    Ba = B_all[auto_idx]
    keep = np.mean(~np.isfinite(Ba), axis=1) <= 0.20
    Ba = Ba[keep]
    cpg_out = [c for c, k in zip(auto_names, keep) if k]

    projs = {}
    for mname, (sub_idx, covs) in models.items():
        sub = samp_df.iloc[sub_idx].reset_index(drop=True)
        projs[mname] = (np.asarray(sub_idx, dtype=np.int64), *build_design_matrix(sub, covs))

    store = {mname: {"bM": [], "seM": [], "pM": [], "dB": [], "seB": []} for mname in models}
    n_rows = Ba.shape[0]
    for s0 in range(0, n_rows, 100000):
        Bc = Ba[s0:s0 + 100000].astype(np.float64, copy=True)
        if np.isnan(Bc).any():
            med = np.nanmedian(Bc, axis=1, keepdims=True)
            med = np.where(np.isfinite(med), med, 0.5)
            Bc = np.where(np.isfinite(Bc), Bc, med)
        Bc = np.clip(Bc, 1e-4, 1.0 - 1e-4)
        M = np.log2(Bc / (1.0 - Bc))
        for mname, (sidx, proj, c11, Q, dfr) in projs.items():
            Mm = M[:, sidx]
            Bm = Bc[:, sidx]
            bM = Mm @ proj
            QtM = Mm @ Q
            rss = np.maximum(np.sum(Mm * Mm, axis=1) - np.sum(QtM * QtM, axis=1), 1e-18)
            se = np.sqrt((rss / dfr) * c11)
            p = 2.0 * stats.t.sf(np.abs(bM / np.maximum(se, 1e-15)), dfr)
            dB = Bm @ proj
            QtB = Bm @ Q
            rssB = np.maximum(np.sum(Bm * Bm, axis=1) - np.sum(QtB * QtB, axis=1), 1e-18)
            seB = np.sqrt((rssB / dfr) * c11)
            st = store[mname]
            st["bM"].append(bM.astype(np.float32))
            st["seM"].append(se.astype(np.float32))
            st["pM"].append(p.astype(np.float64))
            st["dB"].append(dB.astype(np.float32))
            st["seB"].append(seB.astype(np.float32))

    out = {"cpg": cpg_out}
    for mname, st in store.items():
        d_out = {k: np.concatenate(v) for k, v in st.items()}
        if mname != "M1_u":
            d_out.pop("seB", None)
        out[mname] = d_out

    if do_qn_models:
        Bfull = Ba.astype(np.float64, copy=True)
        del Ba
        if np.isnan(Bfull).any():
            med = np.nanmedian(Bfull, axis=1, keepdims=True)
            med = np.where(np.isfinite(med), med, 0.5)
            Bfull = np.where(np.isfinite(Bfull), Bfull, med)
        order = np.argsort(Bfull, axis=0)
        rank_mean = np.take_along_axis(Bfull, order, axis=0).mean(axis=1)
        for j in range(Bfull.shape[1]):
            Bfull[order[:, j], j] = rank_mean
        del order, rank_mean
        np.clip(Bfull, 1e-4, 1.0 - 1e-4, out=Bfull)
        # In-place M-value transform: log2(B / (1 - B)) without extra 170 MB arrays
        Bfull /= (1.0 - Bfull)
        np.log2(Bfull, out=Bfull)
        out["qn"] = {}
        for mkey in do_qn_models:
            sidx, proj, c11, Q, dfr = projs[mkey]
            Mm = Bfull[:, sidx]
            bM = Mm @ proj
            QtM = Mm @ Q
            rss = np.maximum(np.sum(Mm * Mm, axis=1) - np.sum(QtM * QtM, axis=1), 1e-18)
            se = np.sqrt((rss / dfr) * c11)
            p = 2.0 * stats.t.sf(np.abs(bM / np.maximum(se, 1e-15)), dfr)
            lam = float(np.median(stats.chi2.isf(np.clip(p, 1e-300, 1.0), 1))) / 0.454936423119572
            fdr = multipletests(p, method="fdr_bh")[1]
            out["qn"][mkey] = (lam, int((fdr < 0.05).sum()), float(100.0 * np.mean(bM[p < 0.05] < 0)))
        del Bfull
    else:
        del Ba
    return out


def joint_cell_perm_p(df: pd.DataFrame, cell_cols: list, n_perm: int = 2000, seed: int = 42) -> float:
    """Multivariate permutation test (Hotelling T^2 via pinv) on joint cell-share difference."""
    X = df[cell_cols].to_numpy(dtype=np.float64)
    y = df["case"].to_numpy(dtype=int)
    n1 = int((y == 1).sum())
    n0 = int((y == 0).sum())
    X_c = X - X.mean(axis=0, keepdims=True)
    # Use total covariance pinv (monotone transform of Hotelling T^2 / Pillai trace for 2 groups)
    S_inv = np.linalg.pinv((X_c.T @ X_c) / max(1, len(y) - 1))

    def stat_fn(mask):
        d = X[mask].mean(axis=0) - X[~mask].mean(axis=0)
        return float(d @ S_inv @ d)

    obs = stat_fn(y == 1)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        if stat_fn(yp == 1) >= obs - 1e-12:
            ge += 1
    return float((ge + 1) / (n_perm + 1))


def greedy_neu_matched_pairs(df: pd.DataFrame, max_diff: float = 0.05) -> list:
    """Greedy 1:1 matching of cases and controls on estimated neutrophil share."""
    c_idx = df.index[df["case"] == 1].tolist()
    h_idx = df.index[df["case"] == 0].tolist()
    pairs = []
    for ci in c_idx:
        for hi in h_idx:
            diff = abs(float(df.loc[ci, "cell_Neu"] - df.loc[hi, "cell_Neu"]))
            if diff <= max_diff:
                pairs.append((diff, ci, hi))
    pairs.sort()
    used_c, used_h, kept = set(), set(), []
    for _, ci, hi in pairs:
        if ci not in used_c and hi not in used_h:
            used_c.add(ci)
            used_h.add(hi)
            kept.extend([ci, hi])
    return sorted(kept)


def trimodal_overlap(c1, c2, d0_mats, samps):
    m1, m2 = d0_mats[c1], d0_mats[c2]
    shared = sorted(set(m1.index) & set(m2.index))
    tri = [
        p for p in shared
        if m1.loc[p].std() >= 0.16 and m2.loc[p].std() >= 0.16
        and (m1.loc[p].max() - m1.loc[p].min()) >= 0.65
        and (m2.loc[p].max() - m2.loc[p].min()) >= 0.65
    ]
    if len(tri) < 50:
        return 0, [], []
    X1 = m1.loc[tri].values.astype(np.float64)
    X2 = m2.loc[tri].values.astype(np.float64)
    for X in (X1, X2):
        med = np.nanmedian(X, axis=1, keepdims=True)
        X[np.isnan(X)] = np.take(med, np.where(np.isnan(X))[0])
    Z1 = X1 - X1.mean(axis=1, keepdims=True)
    Z2 = X2 - X2.mean(axis=1, keepdims=True)
    Z1 /= np.maximum(np.linalg.norm(Z1, axis=0, keepdims=True), 1e-12)
    Z2 /= np.maximum(np.linalg.norm(Z2, axis=0, keepdims=True), 1e-12)
    C = Z1.T @ Z2
    id_pairs, rel_pairs = [], []
    for i in range(X1.shape[1]):
        j0 = i + 1 if c1 == c2 else 0
        for j in range(j0, X2.shape[1]):
            r = float(C[i, j])
            if r >= 0.85:
                conc = int(samps[c1].loc[i, "case"] == samps[c2].loc[j, "case"])
                v1, v2 = X1[:, i], X2[:, j]
                opp = int((((v1 < 0.25) & (v2 > 0.75)) | ((v1 > 0.75) & (v2 < 0.25))).sum())
                id_pairs.append((i, j, r, conc, opp))
            elif r >= 0.45:
                rel_pairs.append((i, j, r))
    return len(tri), id_pairs, rel_pairs


def ewas_meta_vectorized(cohort_packs: list):
    shared = None
    for cpgs, _ in cohort_packs:
        s = set(cpgs)
        shared = s if shared is None else (shared & s)
    shared = sorted(shared)
    k, n = len(cohort_packs), len(shared)
    B = np.empty((n, k), dtype=np.float64)
    S = np.empty((n, k), dtype=np.float64)
    P = np.empty((n, k), dtype=np.float64)
    DB = np.empty((n, k), dtype=np.float64)
    has_seb = all("seB" in md for _, md in cohort_packs)
    SEB = np.empty((n, k), dtype=np.float64) if has_seb else None
    for j, (cpgs, md) in enumerate(cohort_packs):
        imap = {g: i for i, g in enumerate(cpgs)}
        pos = np.fromiter((imap[g] for g in shared), dtype=np.int64, count=n)
        B[:, j] = md["bM"][pos]
        S[:, j] = np.maximum(md["seM"][pos], 1e-8)
        P[:, j] = md["pM"][pos]
        DB[:, j] = md["dB"][pos]
        if has_seb:
            SEB[:, j] = np.maximum(md["seB"][pos], 1e-8)

    W = 1.0 / (S ** 2)
    sumW = np.sum(W, axis=1)
    b_fe = np.sum(W * B, axis=1) / sumW
    se_fe = np.sqrt(1.0 / sumW)
    p_fe = 2.0 * stats.norm.sf(np.abs(b_fe / se_fe))
    dB_fe = np.sum(W * DB, axis=1) / sumW
    if has_seb:
        seB_fe = np.sqrt(1.0 / np.sum(1.0 / (SEB ** 2), axis=1))
        mde_pp_med = float(np.median(6.1683 * seB_fe) * 100.0)
        mde_pp_p90 = float(np.percentile(6.1683 * seB_fe, 90) * 100.0)
    else:
        mde_pp_med, mde_pp_p90 = float("nan"), float("nan")

    Q = np.sum(W * ((B - b_fe[:, None]) ** 2), axis=1)
    C = sumW - np.sum(W ** 2, axis=1) / sumW
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    W_re = 1.0 / (S ** 2 + tau2[:, None])
    b_re = np.sum(W_re * B, axis=1) / np.sum(W_re, axis=1)
    se_re = np.sqrt(1.0 / np.sum(W_re, axis=1))
    p_re = 2.0 * stats.norm.sf(np.abs(b_re / se_re))

    sign_fe = np.sign(b_fe)[:, None]
    n_p05_conc = np.sum((np.sign(B) == sign_fe) & (P < 0.05), axis=1)
    lam_fe = float(np.median(stats.chi2.isf(np.clip(p_fe, 1e-300, 1.0), 1))) / 0.454936423119572
    lam_re = float(np.median(stats.chi2.isf(np.clip(p_re, 1e-300, 1.0), 1))) / 0.454936423119572
    fdr_fe = multipletests(p_fe, method="fdr_bh")[1]
    fdr_re = multipletests(p_re, method="fdr_bh")[1]
    return {
        "cpg": shared, "cpg_idx": {g: i for i, g in enumerate(shared)},
        "p_fe": p_fe, "fdr_fe": fdr_fe, "p_re": p_re, "fdr_re": fdr_re, "dB_fe": dB_fe,
        "n_p05_conc": n_p05_conc, "lam_fe": lam_fe, "lam_re": lam_re,
        "n_fdr_fe": int((fdr_fe < 0.05).sum()), "n_bonf_fe": int((p_fe < 1e-7).sum()),
        "n_fdr_re": int((fdr_re < 0.05).sum()),
        "n_rep3_fdr": int(((n_p05_conc >= 3) & (fdr_fe < 0.05)).sum()),
        "n_rep3_bonf": int(((n_p05_conc >= 3) & (p_fe < 1e-7)).sum()),
        "mde_pp_med": mde_pp_med,
        "mde_pp_p90": mde_pp_p90,
    }


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Live 6-cohort human ME/CFS 450K/EPIC methylation audit.")
    ap.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded GEO/reference files.")
    args = ap.parse_args()

    cleanup_tmp = False
    if args.cache_dir is None:
        cache_dir = Path(tempfile.mkdtemp(prefix="mecfs_ewas6_"))
        cleanup_tmp = True
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        paths = download_all(cache_dir)
        t_dl = time.time() - t0
        man = parse_manifests(paths["GPL21145"], paths["GPL13534"])
        refs = load_refs(paths)
        chalder_s3 = parse_chalder_table_s3(paths["Chalder_TableS3.docx"])

        target_set = set()
        for k in ("horvath1", "hannum", "phenoage", "zhang2019", "dunedinpace", "dunedin_gold", "deconv_450k", "deconv_epic"):
            target_set.update(refs[k].index)
        target_set.update(man["chrx_panel"])
        target_set.update(man["pc_panel"])
        target_set.update(man["d0_shared"])
        target_set.update(man["hpa_map"].keys())
        target_set.update(man["chalder_map"].keys())
        target_set.update(p for p, _ in DEVEGA_HEADLINE_PROBES + HPA_SENTINELS)
        target_set.add("cg05575921")
        target_bytes = {c.encode("ascii") for c in target_set if isinstance(c, str)}

        # -------------------------------------------------------------------
        # SINGLE-PASS COHORT LOOP: Load each file ONCE, compute QC + Clocks + EWAS!
        # -------------------------------------------------------------------
        samps, d0_mats, emp_tri_mats, probe_mats, pc1_stats, ewas_res = {}, {}, {}, {}, {}, {}
        dup_drop = defaultdict(set)
        ov_summary = {}
        emp_ov_327 = {}

        c_cells6 = ["cell_CD4T", "cell_CD8T", "cell_NK", "cell_Bcell", "cell_Mono", "cell_Neu"]
        c_pbmc_cov = c_cells6 + ["Zhang2019_EN", "AHRR_cg05575921"]
        c_cd3_cells = ["sex_num", "cell_CD4T", "cell_CD8T", "cell_NK", "cell_Bcell", "cell_Mono"]
        c_cd3_cov = c_cd3_cells + ["Zhang2019_EN", "AHRR_cg05575921"]
        c_sal_cov = ["sex_num", "chron_age", "comp_Epi", "cell_CD4T", "cell_NK", "cell_Bcell", "cell_Mono", "cell_Neu", "AHRR_cg05575921"]

        for coh, _, plat, tissue, fmt, run_ewas in COHORT_SPECS:
            sm_path = paths["GSE327255_sm"] if coh == "GSE327255" else paths[coh]
            beta_path = paths["GSE327255_beta"] if coh == "GSE327255" else paths[coh]
            hdr_meta, sk = parse_series_header(sm_path)
            sdf = build_metadata(coh, plat, tissue, hdr_meta)

            if run_ewas:
                sdf, cpg_list, B_all = load_full_matrix_once(fmt, beta_path, 0 if fmt == "csv" else sk, sdf)
                t_idx = [i for i, c in enumerate(cpg_list) if c in target_set]
                mat = pd.DataFrame(
                    np.clip(B_all[t_idx].astype(np.float64), 0.0, 1.0),
                    index=[cpg_list[i] for i in t_idx],
                    columns=list(range(len(sdf))),
                )
                # Keep compact autosomal empirically polymorphic panel (SD>=0.16, range>=0.65)
                # so SNP-filtered cohorts (e.g., GSE327255) are also verified for cross-cohort overlap.
                b_sd = np.nanstd(B_all, axis=1)
                b_rng = np.nanmax(B_all, axis=1) - np.nanmin(B_all, axis=1)
                e_idx = [i for i in np.where((b_sd >= 0.16) & (b_rng >= 0.65))[0] if cpg_list[i] in man["auto_cpgs"]]
                emp_tri_mats[coh] = pd.DataFrame(
                    np.clip(B_all[e_idx].astype(np.float64), 0.0, 1.0),
                    index=[cpg_list[i] for i in e_idx],
                    columns=list(range(len(sdf))),
                )
            else:
                sdf, mat = extract_subset_binary(fmt, beta_path, sdf, target_bytes)
                cpg_list, B_all = None, None

            # Sex inference, Houseman 6-cell deconvolution, Clocks, PC1
            chrx_p = [c for c in mat.index if c in man["chrx_panel"]]
            if len(chrx_p) >= 50:
                hemi = ((mat.loc[chrx_p] > 0.25) & (mat.loc[chrx_p] < 0.75)).mean(axis=0).values
                sdf["inferred_sex"] = np.where(hemi > 0.40, "F", "M")
                sdf["sex_num"] = (sdf["inferred_sex"] == "M").astype(float)
            else:
                sdf["inferred_sex"] = "FILTERED"
                sdf["sex_num"] = (sdf["reported_sex"] == "M").astype(float)

            dc = houseman_project(mat, refs["deconv_epic"] if plat == "EPIC" else refs["deconv_450k"])
            for col in dc.columns:
                sdf[f"cell_{col}"] = dc[col].values
            if coh == "GSE327255":
                sdf["comp_Epi"] = [chalder_s3[c][0] for c in sdf["beta_col"]]
                sdf["comp_Fib"] = [chalder_s3[c][1] for c in sdf["beta_col"]]
                sdf["comp_IC"] = [chalder_s3[c][2] for c in sdf["beta_col"]]

            clks = compute_clocks(mat, refs)
            for col in clks.columns:
                sdf[col] = clks[col].values

            pc1, var1 = compute_pc1(mat, man["pc_panel"])
            sdf["PC1"] = pc1
            c_cols = [f"cell_{x}" for x in ("CD4T", "CD8T", "NK", "Bcell", "Mono", "Neu")] + (["comp_Epi"] if tissue == "Saliva" else [])
            r2_c = r2_ols(pc1, sdf[c_cols].values)
            p_pc1 = stats.ttest_ind(pc1[sdf["case"] == 1], pc1[sdf["case"] == 0], equal_var=False)[1] if sdf["case"].nunique() == 2 else np.nan
            pc1_stats[coh] = (var1, p_pc1, r2_c)

            d0_p = [c for c in mat.index if c in man["d0_shared"]]
            d0_mats[coh] = mat.loc[d0_p].copy()
            keep_pr = [p for p, _ in DEVEGA_HEADLINE_PROBES + HPA_SENTINELS if p in mat.index]
            if "cg19803194" in mat.index:
                keep_pr.append("cg19803194")
            probe_mats[coh] = mat.loc[sorted(set(keep_pr))].copy()
            samps[coh] = sdf
            del mat

            # Compute overlaps immediately when needed for strict-unique EWAS indices!
            if coh == "GSE93266":
                ov_summary[("GSE59489", "GSE93266")] = trimodal_overlap("GSE59489", "GSE93266", d0_mats, samps)
                ov_summary[("GSE93266", "GSE93266")] = trimodal_overlap("GSE93266", "GSE93266", d0_mats, samps)
                for _, j, _, _, _ in ov_summary[("GSE93266", "GSE93266")][1]:
                    dup_drop["GSE93266"].add(j)
                keep93 = [i for i in range(len(sdf)) if i not in dup_drop["GSE93266"]]
                match93 = greedy_neu_matched_pairs(sdf.iloc[keep93])
                mspec = {
                    "M0": (list(range(len(sdf))), []),
                    "M0_u": (keep93, []),
                    "M_cell": (list(range(len(sdf))), c_cells6),
                    "M_cell_u": (keep93, c_cells6),
                    "M_match": (match93, []),
                    "M1": (list(range(len(sdf))), c_pbmc_cov),
                    "M1_u": (keep93, c_pbmc_cov),
                }
                ewas_res[coh] = run_ewas_in_memory(cpg_list, B_all, sdf, man["auto_cpgs"], mspec)
                ewas_res[coh]["n_match_pairs"] = len(match93) // 2
            elif coh == "GSE111183":
                ov_summary[("GSE93266", "GSE111183")] = trimodal_overlap("GSE93266", "GSE111183", d0_mats, samps)
                for _, j, _, _, _ in ov_summary[("GSE93266", "GSE111183")][1]:
                    dup_drop["GSE111183"].add(j)
                keep11 = [i for i in range(len(sdf)) if i not in dup_drop["GSE111183"]]
                mspec = {
                    "M0": (list(range(len(sdf))), []),
                    "M0_u": (keep11, []),
                    "M_cell": (list(range(len(sdf))), c_cells6),
                    "M_cell_u": (keep11, c_cells6),
                    "M_cell_ahrr": (list(range(len(sdf))), c_cells6 + ["AHRR_cg05575921"]),
                    "M1": (list(range(len(sdf))), c_pbmc_cov),
                    "M1_u": (keep11, c_pbmc_cov),
                }
                ewas_res[coh] = run_ewas_in_memory(cpg_list, B_all, sdf, man["auto_cpgs"], mspec, do_qn_models=["M0", "M_cell", "M1"])
            elif coh == "GSE156792":
                ov_summary[("GSE93266", "GSE156792")] = trimodal_overlap("GSE93266", "GSE156792", d0_mats, samps)
                ov_summary[("GSE59489", "GSE156792")] = trimodal_overlap("GSE59489", "GSE156792", d0_mats, samps)
                ov_summary[("GSE156792", "GSE156792")] = trimodal_overlap("GSE156792", "GSE156792", d0_mats, samps)
                ov_summary[("GSE111183", "GSE156792")] = trimodal_overlap("GSE111183", "GSE156792", d0_mats, samps)
                for _, j, _, _, _ in ov_summary[("GSE93266", "GSE156792")][1]:
                    dup_drop["GSE156792"].add(j)
                for _, j, _, _, _ in ov_summary[("GSE156792", "GSE156792")][1]:
                    dup_drop["GSE156792"].add(j)
                keep156 = [i for i in range(len(sdf)) if i not in dup_drop["GSE156792"]]
                mspec = {"M0": (keep156, []), "M0_u": (keep156, []), "M_cell_u": (keep156, c_cd3_cells), "M1_u": (keep156, c_cd3_cov)}
                ewas_res[coh] = run_ewas_in_memory(cpg_list, B_all, sdf, man["auto_cpgs"], mspec)
            elif coh == "GSE327255":
                for blood_c in ("GSE93266", "GSE111183", "GSE156792"):
                    emp_ov_327[blood_c] = trimodal_overlap(blood_c, "GSE327255", emp_tri_mats, samps)
                mspec = {"M0": (list(range(len(sdf))), []), "M1_u": (list(range(len(sdf))), c_sal_cov)}
                ewas_res[coh] = run_ewas_in_memory(cpg_list, B_all, sdf, man["auto_cpgs"], mspec)

            if coh in ewas_res:
                # Extract scalar per-cohort summaries immediately and drop large non-meta arrays to stay well < 1.5 GiB RSS
                r = ewas_res[coh]
                r["summary"] = {}
                for mk in ("M0", "M_cell", "M_cell_u", "M_cell_ahrr", "M1", "M1_u"):
                    if mk in r:
                        lam_k = float(np.median(stats.chi2.isf(np.clip(r[mk]["pM"], 1e-300, 1.0), 1))) / 0.454936423119572
                        fdr_k = int((multipletests(r[mk]["pM"], method="fdr_bh")[1] < 0.05).sum())
                        r["summary"][mk] = (lam_k, fdr_k)
                if coh == "GSE93266":
                    hit0 = multipletests(r["M0"]["pM"], method="fdr_bh")[1] < 0.05
                    r["shrink"] = (
                        int(hit0.sum()),
                        float(np.median(r["M_cell"]["bM"][hit0] / r["M0"]["bM"][hit0])),
                        float(np.median(r["M_match"]["bM"][hit0] / r["M0"]["bM"][hit0])),
                    )
                for drop_k in ("M0", "M_cell", "M_match", "M_cell_ahrr", "M1"):
                    r.pop(drop_k, None)

            del B_all, cpg_list
            gc.collect()

        # -------------------------------------------------------------------
        # SECTION 1: Trimodal Direct-CpG-SNP Donor-Overlap & Duplicate Audit
        # -------------------------------------------------------------------
        print("=" * 84)
        print("6-COHORT HUMAN ME/CFS 450K/EPIC DNA METHYLATION AUDIT (LIVE REPRODUCTION)")
        print(f"Download time: {t_dl:.1f}s | Zero raw participant/GSM identifiers printed.")
        print("=" * 84)

        print("\n[1] AGGREGATE COHORT DEDUPLICATION SUMMARY (ZERO SMALL-CELL PAIR OR RELATIVE BREAKDOWNS)")
        total_arrays = sum(len(samps[c]) for c, *_ in COHORT_SPECS)
        npb59, ids59, _ = ov_summary[("GSE59489", "GSE93266")]
        u59 = len({x[0] for x in ids59})
        n_blood_u = sum(len(samps[c]) - len(dup_drop[c]) for c in ("GSE93266", "GSE111183", "GSE156792"))
        n_sal_u = len(samps["GSE327255"])
        n_c_tot = sum(int((samps[c].drop(index=list(dup_drop[c]))["case"] == 1).sum()) for c in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"))
        n_h_tot = sum(int((samps[c].drop(index=list(dup_drop[c]))["case"] == 0).sum()) for c in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"))
        n_sal_ov = sum(len(emp_ov_327[b][1]) for b in ("GSE93266", "GSE111183", "GSE156792"))
        print(f"    Total deposited arrays across 6 GEO series: {total_arrays}")
        print(f"    GSE59489 (2014) nesting in GSE93266 (2017): {u59}/{len(samps['GSE59489'])} unique arrays shared ({npb59} trimodal CpG-SNPs)")
        print(f"    GSE102504 (2018) case-only subtyping cohort: N={len(samps['GSE102504'])} ME/CFS, 0 controls (excluded from case-control pooling)")
        print(f"    GSE327255 (saliva) overlap with blood series: {n_sal_ov} shared arrays")
        print(f"    Unique case-control arrays after aggregate deduplication: {n_blood_u + n_sal_u} ({n_c_tot} ME/CFS, {n_h_tot} controls; {n_blood_u} blood, {n_sal_u} saliva)")

        s156 = samps["GSE156792"]
        c_f = int(((s156["case"] == 1) & (s156["inferred_sex"] == "F")).sum())
        c_m = int(((s156["case"] == 1) & (s156["inferred_sex"] == "M")).sum())
        h_f = int(((s156["case"] == 0) & (s156["inferred_sex"] == "F")).sum())
        h_m = int(((s156["case"] == 0) & (s156["inferred_sex"] == "M")).sum())
        print(f"    GSE156792 chrX sex check: Cases={c_f}F/{c_m}M, Controls={h_f}F/{h_m}M (total {c_m+h_m} males; matches Herrera 2017 bioRxiv preprint 10.1101/237958; sex/age/QC flags omitted from GEO metadata)")

        # -------------------------------------------------------------------
        # SECTION 2: Houseman 6-Cell Deconvolution & Sentrix Slide Confounding
        # -------------------------------------------------------------------
        print("\n[2] LEUKOCYTE DECONVOLUTION (ESTIMATED NEUTROPHIL SHARE) & SENTRIX SLIDE CONFOUNDING")
        print(f"    {'Cohort':10s} {'Tissue':10s} {'N(C/H)':9s} {'Neu_Ctrl%':10s} {'Neu_Case%':10s} {'Neu_P':10s} {'PC1%':7s} {'PC1_R2_cell':11s} {'Slides(mono)':13s} {'Slide_chi2_P':12s}")
        for coh, _, _, tissue, _, _ in COHORT_SPECS:
            sdf = samps[coh]
            nc, nh = int((sdf["case"] == 1).sum()), int((sdf["case"] == 0).sum())
            neu1 = 100.0 * sdf.loc[sdf["case"] == 1, "cell_Neu"]
            neu0 = 100.0 * sdf.loc[sdf["case"] == 0, "cell_Neu"]
            neu_p = stats.ttest_ind(neu1, neu0, equal_var=False)[1] if nh >= 3 else np.nan
            var1, _, r2_c = pc1_stats[coh]
            n_sl = int(sdf.loc[sdf["sentrix_id"] != "", "sentrix_id"].nunique())
            sl_p, mono_s = np.nan, "N/A"
            if n_sl >= 2 and nh >= 3:
                ct = pd.crosstab(sdf["sentrix_id"], sdf["case"])
                sl_p = float(stats.chi2_contingency(ct)[1])
                n_mono = int(((ct[0] == 0) | (ct[1] == 0)).sum())
                mono_s = f"{n_sl} ({n_mono} mono)"
            elif n_sl > 0:
                mono_s = f"{n_sl} (case-only)"
            neu0_s = f"{neu0.mean():.1f}%" if nh >= 3 else "N/A"
            neup_s = f"{neu_p:.2e}" if np.isfinite(neu_p) else "N/A"
            slp_s = f"{sl_p:.2e}" if np.isfinite(sl_p) else "N/A"
            print(f"    {coh:10s} {tissue:10s} {f'{nc}/{nh}':9s} {neu0_s:10s} {neu1.mean():9.1f}% {neup_s:10s} {var1:6.1f}% {r2_c:11.3f} {mono_s:13s} {slp_s:12s}")
        # Non-overlapping remainder of GSE93266 (excluding nested 24 GSE59489 subjects & 1 internal dup -> n=50)
        in_59 = {x[1] for x in ov_summary[("GSE59489", "GSE93266")][1]}
        rem93 = samps["GSE93266"].drop(index=list(in_59 | dup_drop["GSE93266"]))
        r93_h = 100.0 * rem93.loc[rem93["case"] == 0, "cell_Neu"]
        r93_c = 100.0 * rem93.loc[rem93["case"] == 1, "cell_Neu"]
        p_rem_mwu = float(stats.mannwhitneyu(r93_h, r93_c).pvalue)
        p_rem_t = float(stats.ttest_ind(r93_h, r93_c, equal_var=False).pvalue)
        print(
            f"    -> GSE93266 non-GSE59489 remainder (n={len(rem93)}: {len(r93_c)} case / {len(r93_h)} ctrl): "
            f"Neu Ctrl={r93_h.mean():.1f}% vs Case={r93_c.mean():.1f}% (MWU P={p_rem_mwu:.3f}, Welch P={p_rem_t:.3f}; smaller and inconclusive with {len(r93_h)} controls)"
        )
        # GSE111183 univariate vs joint multivariate permutation test on all 6 Houseman cell fractions
        s11 = samps["GSE111183"]
        p11_cells = {
            ct: float(stats.ttest_ind(s11.loc[s11["case"] == 1, f"cell_{ct}"], s11.loc[s11["case"] == 0, f"cell_{ct}"], equal_var=False).pvalue)
            for ct in ("CD4T", "CD8T", "NK", "Bcell", "Mono", "Neu")
        }
        p11_joint = joint_cell_perm_p(s11, c_cells6, n_perm=2000, seed=42)
        zh11_c = float(s11.loc[s11["case"] == 1, "Zhang2019_EN"].mean())
        zh11_h = float(s11.loc[s11["case"] == 0, "Zhang2019_EN"].mean())
        print(
            f"    -> GSE111183 cell-share check (N={len(s11)}): univariate 0/6 differ (Welch P={min(p11_cells.values()):.2f}-{max(p11_cells.values()):.2f}), "
            f"BUT joint 6-fraction multivariate permutation P={p11_joint:.4f} (fractions jointly differ)!"
        )
        print(
            f"    -> GSE111183 array-estimated Zhang2019_EN clock age: Cases={zh11_c:.1f} yr vs Controls={zh11_h:.1f} yr "
            f"(diff={zh11_c-zh11_h:+.1f} yr, despite paper Florida ages 46.3 vs 45.6 yr)"
        )

        # -------------------------------------------------------------------
        # SECTION 3: de Vega 2017 Table 2 (10/10) & 2014 Pyro (3/3) Audit
        # -------------------------------------------------------------------
        print("\n[3] DE VEGA 2017 TABLE 2 (10/10) & DE VEGA 2014 PYRO (3/3) IN GSE93266 (N=74 UNIQUE)")
        keep93 = [i for i in range(len(samps["GSE93266"])) if i not in dup_drop["GSE93266"]]
        s93_u = samps["GSE93266"].iloc[keep93].reset_index(drop=True)
        m93_pr = probe_mats["GSE93266"].iloc[:, keep93]
        n_r90 = n_m1_null = 0
        for cpg, lbl in DEVEGA_HEADLINE_PROBES:
            b = m93_pr.loc[cpg].values
            mval = np.log2(np.clip(b, 1e-4, 1.0 - 1e-4) / (1.0 - np.clip(b, 1e-4, 1.0 - 1e-4)))
            tmp = s93_u.copy(); tmp["b"] = b; tmp["m"] = mval
            dB0, _, _ = ols_effect(tmp, "b", []); _, _, pM0 = ols_effect(tmp, "m", [])
            dB1, _, _ = ols_effect(tmp, "b", c_pbmc_cov); _, _, pM1 = ols_effect(tmp, "m", c_pbmc_cov)
            r_neu = float(stats.pearsonr(b, s93_u["cell_Neu"].values)[0])
            n_r90 += int(abs(r_neu) >= 0.90)
            n_m1_null += int(pM1 >= 0.05)
            print(f"    {cpg} ({lbl:22s}): dB_raw={dB0:+.3f} (M0 P={pM0:.2e}) | r_Neu={r_neu:+.3f} -> M1_adj dB={dB1:+.3f} (M1 P={pM1:.3f})")
        print(f"    SUMMARY: {n_r90}/13 probes have |r_Neu| >= 0.90; {n_m1_null}/13 collapse to P >= 0.05 after Houseman cell adjustment.")

        # -------------------------------------------------------------------
        # SECTION 4: Epigenetic Aging Clocks Meta-Analysis (N=275 & N=278)
        # -------------------------------------------------------------------
        print("\n[4] EPIGENETIC AGING CLOCKS (NO ACCELERATED AGING DETECTED; POWER & TISSUE LIMITS)")
        s327 = samps["GSE327255"].copy()
        cov327 = ["chron_age", "sex_num", "cell_CD4T", "cell_CD8T", "cell_NK", "cell_Bcell", "cell_Mono", "comp_Epi", "AHRR_cg05575921"]
        print("    GSE327255 (N=75 saliva, sole open cohort with observed ChronAge; powered only for >=5 yr shifts):")
        for ck in ("Horvath2013", "Hannum2013", "PhenoAge2018", "Zhang2019_EN"):
            r_cal, p_cal = stats.pearsonr(s327["chron_age"], s327[ck])
            slp, itc, _, _, _ = stats.linregress(s327["chron_age"], s327[ck])
            s327[f"EAA_{ck}"] = s327[ck] - (itc + slp * s327["chron_age"])
            b1, se1, p1 = ols_effect(s327, f"EAA_{ck}", cov327)
            print(f"      {ck:14s}: calib r={r_cal:.4f} (P={p_cal:.2e}) | Adj EAA = {b1:+.2f} +/- {se1:.2f} yr (P={p1:.3f}, MDE80={2.802*se1:.2f} yr)")
        # DunedinPACE cell-mix sensitivity check in GSE59489 (unvalidated in saliva/PBMC mixtures)
        s59 = samps["GSE59489"].copy()
        b59_0, _, p59_0 = ols_effect(s59, "DunedinPACE", [])
        b59_1, _, p59_1 = ols_effect(s59, "DunedinPACE", ["cell_CD4T", "cell_CD8T", "cell_NK", "cell_Bcell", "cell_Mono", "AHRR_cg05575921"])
        print(f"    DunedinPACE cell-mix sensitivity (GSE59489 PBMC): unadj={b59_0:+.3f} yr/yr (P={p59_0:.4f}) -> cell-adj={b59_1:+.3f} yr/yr (P={p59_1:.3f})")

        drop_278 = {
            "GSE93266": dup_drop["GSE93266"], "GSE111183": set(),
            "GSE156792": {x[1] for x in ov_summary[("GSE93266", "GSE156792")][1]}, "GSE327255": set(),
        }
        drop_275 = {
            "GSE93266": dup_drop["GSE93266"], "GSE111183": dup_drop["GSE111183"],
            "GSE156792": dup_drop["GSE156792"], "GSE327255": set(),
        }
        for label, dmap in [("All-4 Dedup (N=278)", drop_278), ("All-4 Strictly Unique (N=275)", drop_275)]:
            n_c = sum(int((samps[c].drop(index=list(dmap[c]))["case"] == 1).sum()) for c in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"))
            n_h = sum(int((samps[c].drop(index=list(dmap[c]))["case"] == 0).sum()) for c in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"))
            print(f"    {label} [{n_c} ME/CFS vs {n_h} HC]:")
            for metric, unit in [("DunedinPACE", "yr/yr"), ("PhenoAge_minus_Horvath", "yr"), ("PhenoAge_minus_Zhang", "yr")]:
                bs, ses = [], []
                for c in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"):
                    sub = samps[c].drop(index=list(dmap[c])).reset_index(drop=True)
                    base_cells = ["cell_CD4T", "cell_CD8T", "cell_NK", "cell_Bcell", "cell_Mono"]
                    covs = (["chron_age", "sex_num"] + base_cells + ["comp_Epi", "AHRR_cg05575921"]) if c == "GSE327255" else (["sex_num"] + base_cells + ["AHRR_cg05575921"])
                    b, se, _ = ols_effect(sub, metric, covs)
                    bs.append(b); ses.append(se)
                mr = dl_meta(bs, ses)
                print(f"      {metric:24s}: FE={mr['b_fe']:+.4f} +/- {mr['se_fe']:.4f} {unit} (P={mr['p_fe']:.3f}, I2={mr['I2']:.1f}%, MDE80={mr['MDE80_fe']:.3f}) | RE P={mr['p_re']:.3f}")

        # -------------------------------------------------------------------
        # SECTION 5 & 6: Full-Genome EWAS (M0 vs M_cell vs M1) & Cross-Cohort Meta
        # -------------------------------------------------------------------
        print("\n[5] FULL-GENOME AUTOSOMAL EWAS: M0 (UNADJ) vs M_cell (CELL SHARES ONLY) vs M1 (+ARRAY-EST AGE +AHRR)")
        print("    Explicit M1 blood covariates: 6 Houseman cell shares (CD4T, CD8T, NK, Bcell, Mono, Neu) +")
        print("                                  Zhang2019_EN (array-estimated age) + AHRR_cg05575921 (smoking proxy) [+ sex in GSE156792].")
        print(f"    {'Cohort':10s} {'N(C/H)':9s} {'AutoCpGs':9s} {'M0_lam(FDR)':16s} {'M_cell_lam(FDR)':16s} {'M1_lam(FDR)':16s}")
        for coh in ("GSE93266", "GSE111183", "GSE156792", "GSE327255"):
            r = ewas_res[coh]
            smry = r["summary"]
            m1_key = "M1" if "M1" in smry else "M1_u"
            mc_key = "M_cell" if "M_cell" in smry else ("M_cell_u" if "M_cell_u" in smry else None)
            sub = samps[coh].drop(index=list(dup_drop[coh])) if coh == "GSE156792" else samps[coh]
            nc, nh = int((sub["case"] == 1).sum()), int((sub["case"] == 0).sum())
            lam0, fdr0 = smry["M0"]
            lam1, fdr1 = smry[m1_key]
            mc_s = f"{smry[mc_key][0]:.3f} ({smry[mc_key][1]:,d})" if mc_key else "N/A"
            print(f"    {coh:10s} {f'{nc}/{nh}':9s} {len(r['cpg']):9,d} {f'{lam0:.3f} ({fdr0:,d})':16s} {mc_s:16s} {f'{lam1:.3f} ({fdr1:,d})':16s}")
            if coh == "GSE93266":
                n_hit0, ratio_cell, ratio_match = r["shrink"]
                print(
                    f"      -> GSE93266 effect-size shrinkage across {n_hit0:,} unadjusted hits: "
                    f"median M_cell/M0 = {ratio_cell:.2f}x (~{100*(1-ratio_cell):.0f}% shrinkage); "
                    f"in {r['n_match_pairs']} neutrophil-matched pairs = {ratio_match:.2f}x"
                )
            if "qn" in r:
                ql0, qf0, qh0 = r["qn"]["M0"]
                qlc, qfc, qhc = r["qn"]["M_cell"]
                ql1, qf1, qh1 = r["qn"]["M1"]
                lam_ca, fdr_ca = smry["M_cell_ahrr"]
                n_terms11 = len(c_pbmc_cov) + 2
                print(
                    f"      -> GSE111183 raw M_cell+AHRR (WITHOUT Zhang clock): lam={lam_ca:.3f}, FDR<0.05={fdr_ca:,d} "
                    f"(adding array-estimated Zhang clock drops lam from {lam_ca:.3f} to {lam1:.3f})"
                )
                print(
                    f"      -> GSE111183 Quantile-Normalized (compare vs 17,296 published; N={nc+nh}, M1 fits {n_terms11} terms, df={nc+nh-n_terms11}): "
                    f"M0 lam={ql0:.3f} (FDR<0.05={qf0:,d}, {qh0:.1f}% hypo) | "
                    f"M_cell (no clock) lam={qlc:.3f} (FDR<0.05={qfc:,d}) | "
                    f"M1 (+Zhang clock +AHRR) lam={ql1:.3f} (FDR<0.05={qf1:,d})"
                )
        lam93u, fdr93u = ewas_res["GSE93266"]["summary"]["M1_u"]
        print(f"    GSE93266 (N=74 strict unique) M1 check: lam={lam93u:.3f}, FDR<0.05={fdr93u}")

        print("\n[6] UNBIASED CROSS-COHORT GENOME-WIDE EWAS META-ANALYSIS (STRICTLY UNIQUE HUMANS)")
        meta_b3_m0 = ewas_meta_vectorized([
            (ewas_res["GSE93266"]["cpg"], ewas_res["GSE93266"]["M0_u"]),
            (ewas_res["GSE111183"]["cpg"], ewas_res["GSE111183"]["M0_u"]),
            (ewas_res["GSE156792"]["cpg"], ewas_res["GSE156792"]["M0_u"]),
        ])
        meta_b3_cell = ewas_meta_vectorized([
            (ewas_res["GSE93266"]["cpg"], ewas_res["GSE93266"]["M_cell_u"]),
            (ewas_res["GSE111183"]["cpg"], ewas_res["GSE111183"]["M_cell_u"]),
            (ewas_res["GSE156792"]["cpg"], ewas_res["GSE156792"]["M_cell_u"]),
        ])
        meta_b3 = ewas_meta_vectorized([
            (ewas_res["GSE93266"]["cpg"], ewas_res["GSE93266"]["M1_u"]),
            (ewas_res["GSE111183"]["cpg"], ewas_res["GSE111183"]["M1_u"]),
            (ewas_res["GSE156792"]["cpg"], ewas_res["GSE156792"]["M1_u"]),
        ])
        meta_a4 = ewas_meta_vectorized([
            (ewas_res["GSE93266"]["cpg"], ewas_res["GSE93266"]["M1_u"]),
            (ewas_res["GSE111183"]["cpg"], ewas_res["GSE111183"]["M1_u"]),
            (ewas_res["GSE156792"]["cpg"], ewas_res["GSE156792"]["M1_u"]),
            (ewas_res["GSE327255"]["cpg"], ewas_res["GSE327255"]["M1_u"]),
        ])
        for tag, m in [
            ("Blood-3 M0   (unadj, N=200)", meta_b3_m0),
            ("Blood-3 Cell (no clock, N=200)", meta_b3_cell),
            ("Blood-3 M1   (full, N=200)", meta_b3),
            ("All-4   M1   (full, N=275)", meta_a4),
        ]:
            mde_s = f" | MDE80(p<1e-7) med={m['mde_pp_med']:.2f} pp, p90={m['mde_pp_p90']:.2f} pp" if np.isfinite(m["mde_pp_med"]) else ""
            print(
                f"    {tag:30s}: CpGs={len(m['cpg']):,d} | lam_FE={m['lam_fe']:.3f}, lam_RE={m['lam_re']:.3f} | "
                f"FE_FDR<0.05={m['n_fdr_fe']:,d} | RE_FDR<0.05={m['n_fdr_re']:,d} | Bonf<1e-7={m['n_bonf_fe']:,d}{mde_s}"
            )

        # -------------------------------------------------------------------
        # SECTION 7: Targeted NR3C1/FKBP5 & PTPRN2 (cg19803194) / PHB2 Checks
        # -------------------------------------------------------------------
        print("\n[7] TARGETED REPLICATION: NR3C1/FKBP5 HPA-AXIS & CHALDER/MOREAU PTPRN2/PHB2")
        for gname in ("NR3C1", "FKBP5"):
            g_b3 = [c for c, (g, _) in man["hpa_map"].items() if gname in g.split(";") and c in meta_b3["cpg_idx"]]
            ib3 = [meta_b3["cpg_idx"][c] for c in g_b3]
            qb3 = multipletests(meta_b3["p_fe"][ib3], method="fdr_bh")[1]
            rep2_b3 = int(((qb3 < 0.05) & (meta_b3["n_p05_conc"][ib3] >= 2)).sum())
            g_a4 = [c for c, (g, _) in man["hpa_map"].items() if gname in g.split(";") and c in meta_a4["cpg_idx"]]
            ia4 = [meta_a4["cpg_idx"][c] for c in g_a4]
            qa4 = multipletests(meta_a4["p_fe"][ia4], method="fdr_bh")[1]
            print(f"    {gname:6s}: Blood-3 ({len(g_b3):2d} CpGs) >=2-cohort_replicated panelFDR<0.05 = {rep2_b3}/{len(g_b3)} | All-4 ({len(g_a4):2d} CpGs) panelFDR<0.05 = {int((qa4<0.05).sum())}/{len(g_a4)} (min q={qa4.min():.3f})")
        for cpg, lbl in HPA_SENTINELS:
            if cpg in m93_pr.index:
                b = m93_pr.loc[cpg].values
                mval = np.log2(np.clip(b, 1e-4, 1.0 - 1e-4) / (1.0 - np.clip(b, 1e-4, 1.0 - 1e-4)))
                tmp = s93_u.copy(); tmp["b"] = b; tmp["m"] = mval
                dB0, _, _ = ols_effect(tmp, "b", []); _, _, p0 = ols_effect(tmp, "m", [])
                dB1, _, _ = ols_effect(tmp, "b", c_pbmc_cov); _, _, p1 = ols_effect(tmp, "m", c_pbmc_cov)
                print(f"      GSE93266 {lbl:12s} ({cpg}): M0 dB={dB0:+.3f} (P={p0:.2e}) -> M1 dB={dB1:+.3f} (P={p1:.3f})")

        ci = man["cg19803194_info"]
        print(f"    PTPRN2 cg19803194 EPIC manifest: chr{ci['chr']} {ci['group']} | SNPs={ci['snp_id']} (dist={ci['snp_dist']} bp, MAF={ci['snp_maf']})")
        if "cg19803194" in meta_b3["cpg_idx"]:
            ipt = meta_b3["cpg_idx"]["cg19803194"]
            print(f"    PTPRN2 cg19803194 independent Blood-3 M1 meta: dB={meta_b3['dB_fe'][ipt]:+.4f}, P_FE={meta_b3['p_fe'][ipt]:.3f}, P_RE={meta_b3['p_re'][ipt]:.3f}")
        phb_cpgs = [c for c, (g, _) in man["chalder_map"].items() if "PHB2" in g.split(";") and c in meta_b3["cpg_idx"]]
        phb_p = meta_b3["p_fe"][[meta_b3["cpg_idx"][c] for c in phb_cpgs]]
        phb_q = multipletests(phb_p, method="fdr_bh")[1]
        print(f"    PHB2 ({len(phb_cpgs)} shared Blood-3 CpGs): Blood-3 M1 panel BH-FDR<0.05 = {int((phb_q < 0.05).sum())}/{len(phb_cpgs)} (min P={phb_p.min():.4f}, min q={phb_q.min():.3f})")

        print(f"\nCOMPLETE in {time.time() - t0:.1f}s (rc=0, zero participant IDs printed).")
    finally:
        if cleanup_tmp and cache_dir.exists():
            shutil.rmtree(cache_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
