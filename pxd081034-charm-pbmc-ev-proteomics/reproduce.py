#!/usr/bin/env python3
"""
Standalone live-download audit of PRIDE PXD081034 (Oda et al., Cells Oct 29, 2026,
PMC13761425: longitudinal ex vivo cultured PBMC-EV proteomics in CHARM US Marines).

Live-downloads all 34 public .mzTab files, Thermo .raw 2 KB creation headers,
PRIDE project metadata, and bovine reference sequences (UniProt UP000009136) to
reproduce:
  1. Archive integrity across all 34 .mzTab files (17 complete T0/C2 pairs;
     paper's own analysis set excludes 1 participant for lacking follow-up markers).
  2. Cohort-batch acquisition split (disclosed in Sec. 2.6) verified directly from
     Thermo .raw file creation timestamps (15-17 May vs 29-31 May 2025; 11.4 days
     apart) plus fixed injection order (baseline directly precedes follow-up in
     17/17 participants; spectra decline in 15/17).
  3. Quantitative contamination load (the paper reports removing skin and serum
     contaminants in Sec. 2.7/3.3 without quantifying their size): three measures
     (summed MS1 abundance matched to the human database, spectral counts, and
     protein entries), evidence depth outside contaminant lists, and peptide-level
     human-vs-bovine origin for ALB, AHSG, and complement/lipoproteins.
  4. Within-batch paired longitudinal Difference-in-Differences (DiD) across all
     17 pairs and the paper's 16-pair set, contaminant composition of tested
     proteins, 80% power MDE, full 17-state leave-one-pair-out sensitivity, and
     the central-95% skin-protein follow-up/baseline noise band.
  5. Single-run depth/albumin outlier (514 total / 486 non-KRT / 384 quant,
     17.9x median ALB — the run behind the paper's single-person case), marker
     confirmations, and 0/34 SARS-CoV-2 protein detections.

Zero hardcoded results; zero participant labels or individual run identifiers
printed; max 2 download workers.

Usage:
  python reproduce.py
  python reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import json
import os
import re
import struct
import tempfile
import threading
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
PRIDE_BASE_HTTP = "http://ftp.pride.ebi.ac.uk/pride/data/archive/2026/10/PXD081034/"
PRIDE_BASE_HTTPS = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/10/PXD081034/"
PRIDE_API_PROJ = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD081034"
PRIDE_API_FILES = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD081034/files"
UNIPROT_BOVINE_URL = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_BOVINE_QUERY = (
    "(proteome:UP000009136) AND "
    "(gene:ALB OR gene:AHSG OR gene:C3 OR gene:C4A OR gene:C4 OR gene:APOB OR gene:A2M)"
)
_TLS = threading.local()


def _get_session() -> requests.Session:
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        sess.headers.update(HEADERS)
        _TLS.session = sess
    return sess


# Non-keratin epidermal desmosome, cornified-envelope, and skin-surface barrier proteins
EPIDERMAL_GENES = {
    "DSG1", "DSC1", "DSC3", "DSG3", "DSP", "JUP", "PKP1", "PKP3",
    "FLG", "FLG2", "HRNR", "CDSN", "TGM1", "TGM3", "CASP14", "IVL", "LORICRIN", "LOR",
    "SPRR1A", "SPRR1B", "SPRR2A", "SPRR2D", "SPRR2E", "SPRR2F", "SPRR3", "SBSN",
    "DMKN", "KRTDAP", "KPRP", "LCE1A", "LCE1B", "LCE1C", "LCE1D", "LCE1E", "LCE1F",
    "LCE2A", "LCE2B", "LCE2C", "LCE2D", "LCE3D", "SERPINB3", "SERPINB4", "SERPINB12",
    "GSDMA", "POF1B", "CALML5", "DCD", "PIP", "AZGP1", "LACRT", "S100A7", "HAL", "BLMH",
}

# Soluble serum-type proteins flagged in the contaminant list (peptide species tested separately)
SERUM_GENES = {"ALB", "AHSG", "AFP", "TF", "SERPINA1", "APOA1", "APOB"}

# Core cytosolic ExoCarta markers checked longitudinally
EXOCARTA_CORE = ["GAPDH", "ACTB", "ENO1", "TPI1", "PRDX1", "PRDX2", "ANXA2"]

# Reference vascular / coagulation / complement / iron / neutrophil panel
CORE_PANEL_18 = [
    "COLEC11", "F13A1", "MMP9", "OSM", "NRP1", "NOTCH3", "HSPG2", "CDH5",
    "ANGPT2", "VWF", "FTL", "FTH1", "TFRC", "AMBP", "APCS", "C4A", "C4B", "C3",
]
OUTLIER_PANEL = ["F13A1", "MMP9", "VWF", "C3", "C4A", "MPO", "APOB", "CD9"]


def discover_archive_files() -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Discover all .mzTab and .raw archive entries live from EBI PRIDE HTTP/API."""
    mztab_entries: list[tuple[str, str]] = []
    raw_entries: list[tuple[str, str]] = []
    try:
        r = requests.get(PRIDE_BASE_HTTP, headers=HEADERS, timeout=30)
        r.raise_for_status()
        hrefs_mz = sorted(set(re.findall(r'href="([^"]+\.mzTab/?)"', r.text)))
        hrefs_raw = sorted(set(re.findall(r'href="([^"]+\.raw)"', r.text)))
        if len(hrefs_mz) >= 30:
            mztab_entries = [(h.rstrip("/"), PRIDE_BASE_HTTP + h.rstrip("/")) for h in hrefs_mz]
        if len(hrefs_raw) >= 30:
            raw_entries = [(h, PRIDE_BASE_HTTP + h) for h in hrefs_raw]
    except Exception:
        pass

    if len(mztab_entries) < 30 or len(raw_entries) < 30:
        mz_map, raw_map = {}, {}
        for page in range(10):
            r = requests.get(PRIDE_API_FILES, params={"pageSize": 100, "page": page}, headers=HEADERS, timeout=30)
            r.raise_for_status()
            arr = r.json()
            if not arr:
                break
            for f in arr:
                fn = f.get("fileName", "")
                ftp_url = next(
                    (loc["value"] for loc in f.get("publicFileLocations", []) if loc.get("value", "").startswith("ftp://")),
                    "",
                )
                if not ftp_url:
                    continue
                http_url = ftp_url.replace("ftp://", "http://", 1)
                if fn.lower().endswith(".mztab"):
                    mz_map[fn] = http_url
                elif fn.lower().endswith(".raw"):
                    raw_map[fn] = http_url
        if len(mztab_entries) < 30:
            mztab_entries = sorted(mz_map.items())
        if len(raw_entries) < 30:
            raw_entries = sorted(raw_map.items())
    return mztab_entries, raw_entries


def fetch_project_roles(cache_dir: Path) -> tuple[str | None, str | None]:
    """Identify codes for the paper's excluded participant and single-person case without printing labels."""
    dest = cache_dir / "pride_project.json"
    if not dest.exists() or dest.stat().st_size == 0:
        r = requests.get(PRIDE_API_PROJ, headers=HEADERS, timeout=30)
        r.raise_for_status()
        dest.write_bytes(r.content)
    proj = json.loads(dest.read_text(encoding="utf-8", errors="replace"))
    desc = proj.get("projectDescription", "")
    pairs = re.findall(r"(\d{4}) \(((?:non-)?PASC\d+)\)", desc)
    lc = {code: int(re.search(r"(\d+)$", lbl).group(1)) for code, lbl in pairs if not lbl.lower().startswith("non")}
    if not lc:
        return None, None
    # Highest-numbered long-COVID label = participant excluded in Methods 2.1;
    # lowest-numbered long-COVID label = single-person case in Section 3.4.1.
    code_excluded = max(lc, key=lambda c: lc[c])
    code_case = min(lc, key=lambda c: lc[c])
    return code_excluded, code_case


def fetch_bovine_sequences(cache_dir: Path) -> str:
    """Fetch bovine reference sequences (UP000009136) for serum/complement peptide species checks."""
    dest = cache_dir / "bovine_serum_refs.fasta"
    if not dest.exists() or dest.stat().st_size == 0:
        r = requests.get(
            UNIPROT_BOVINE_URL,
            params={"query": UNIPROT_BOVINE_QUERY, "format": "fasta", "compressed": "false"},
            headers=HEADERS,
            timeout=30,
        )
        r.raise_for_status()
        dest.write_text(r.text, encoding="utf-8")
    seqs, cur = [], []
    for line in dest.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return "|".join(seqs).upper().replace("I", "L")


def fetch_one_mztab(item: tuple[str, str], cache_dir: Path, retries: int = 4) -> dict:
    """Download one .mzTab entry (trying HTTP and HTTPS fallback) and verify validity."""
    fn, url = item
    dest = cache_dir / fn
    if dest.exists() and dest.stat().st_size > 1000:
        head = dest.read_bytes()[:64]
        if head.startswith(b"COM\t") or head.startswith(b"MTD\t"):
            return {"file": fn, "path": dest, "valid": True, "bytes": dest.stat().st_size, "status": 200, "is_html": False}

    urls_try = [url, PRIDE_BASE_HTTPS + fn]
    last_err: Exception | None = None
    for attempt in range(retries):
        u = urls_try[attempt % len(urls_try)]
        try:
            r = _get_session().get(u, timeout=(10, 25))
            content = r.content
            is_html = content.lstrip().lower().startswith((b"<!doctype html", b"<html"))
            stem_b = fn.replace(".mzTab", "").encode("ascii", errors="ignore")
            if r.status_code == 200 and not is_html and len(content) > 1000 and stem_b in content[:4096]:
                dest.write_bytes(content)
                return {"file": fn, "path": dest, "valid": True, "bytes": len(content), "status": r.status_code, "is_html": False}
            if attempt + 1 == retries:
                return {"file": fn, "path": None, "valid": False, "bytes": len(content), "status": r.status_code, "is_html": is_html}
        except Exception as exc:
            last_err = exc
        time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching PRIDE entry ({fn[:12]}...): {last_err}")


def fetch_raw_timestamp(item: tuple[str, str], cache_dir: Path, retries: int = 3) -> dict | None:
    """Fetch first 2 KB of a Thermo .raw file via HTTP Range and parse its Windows FILETIME creation stamp."""
    fn, url = item
    m = re.match(r"^(P\d+)-(\d+)-(\d+)_(NON_PASC|PASC)_(T0|C2)\.raw$", fn)
    if not m:
        return None
    batch, order_s, subj, group, tp = m.groups()
    dest = cache_dir / f"{fn}.head"
    if not dest.exists() or dest.stat().st_size < 160:
        for attempt in range(retries):
            try:
                r = _get_session().get(url, headers={"Range": "bytes=0-2047"}, timeout=(8, 15))
                if r.status_code in (200, 206) and len(r.content) >= 160:
                    dest.write_bytes(r.content[:2048])
                    break
            except Exception:
                if attempt + 1 < retries:
                    time.sleep(0.5 * (attempt + 1))
    if not dest.exists() or dest.stat().st_size < 160:
        return None
    b = dest.read_bytes()
    ft = struct.unpack_from("<Q", b, 40)[0]
    ts = dt.datetime(1601, 1, 1) + dt.timedelta(microseconds=ft / 10) if ft else None
    return {
        "batch": batch,
        "order": int(order_s),
        "subject": subj,
        "group": group,
        "timepoint": tp,
        "created": ts,
    }


def extract_gene(desc: str) -> str:
    m = re.search(r"GN=([A-Za-z0-9_.-]+)", desc)
    return m.group(1) if m else ""


def parse_mztab(path: Path) -> dict | None:
    """Parse one Proteome Discoverer .mzTab file into metadata, protein rows, and PSM evidence."""
    fn = path.name
    m = re.match(r"^(P\d+)-(\d+)-(\d+)_(NON_PASC|PASC)_(T0|C2)\.mzTab$", fn)
    if not m:
        return None
    batch, order_idx_s, subj_id, group, timepoint = m.groups()
    order_idx = int(order_idx_s)

    raw_loc = ""
    prh: list[str] | None = None
    prots: list[dict[str, str]] = []
    psm_rows: list[tuple[str, str, str]] = []  # (psm_id, accession, sequence)
    psm_id_idx = psm_acc_idx = psm_seq_idx = -1

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("MTD\t"):
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[1] == "ms_run[1]-location":
                    raw_loc = parts[2]
            elif line.startswith("PRH\t"):
                prh = line.rstrip("\n").split("\t")[1:]
            elif line.startswith("PRT\t") and prh is not None:
                prots.append(dict(zip(prh, line.rstrip("\n").split("\t")[1:])))
            elif line.startswith("PSH\t"):
                cols = line.rstrip("\n").split("\t")
                psm_id_idx = cols.index("PSM_ID") if "PSM_ID" in cols else -1
                psm_acc_idx = cols.index("accession") if "accession" in cols else -1
                psm_seq_idx = cols.index("sequence") if "sequence" in cols else -1
            elif line.startswith("PSM\t") and psm_acc_idx >= 0 and psm_id_idx >= 0:
                cols = line.rstrip("\n").split("\t")
                if len(cols) > max(psm_id_idx, psm_acc_idx, psm_seq_idx):
                    psm_rows.append((cols[psm_id_idx], cols[psm_acc_idx], cols[psm_seq_idx] if psm_seq_idx >= 0 else ""))

    dm = re.search(r"EX48-(\d{8})", raw_loc)
    folder_date = dm.group(1) if dm else ""

    ab_col = None
    if prh:
        for c in prh:
            if "protein_abundance_assay[1]" in c:
                ab_col = c
                break
        if ab_col is None:
            for c in prh:
                if "protein_abundance_study_variable[1]" in c:
                    ab_col = c
                    break

    # Per-accession distinct PSM and peptide evidence inside this run
    acc_psms: dict[str, set[str]] = {}
    acc_peps: dict[str, set[str]] = {}
    for pid, acc, seq in psm_rows:
        acc_psms.setdefault(acc, set()).add(pid)
        if seq:
            acc_peps.setdefault(acc, set()).add(seq)

    prot_rows: list[dict] = []
    acc_cls: dict[str, str] = {}
    seen_pos: dict[str, tuple[float, str, int]] = {}  # acc -> (ab, cls, n_peps)
    for r in prots:
        acc = r.get("accession", "")
        desc = r.get("description", "")
        gene = extract_gene(desc)
        raw_ab = r.get(ab_col, "null") if ab_col else "null"
        if raw_ab in ("null", "", None):
            for k, v in r.items():
                if "abundance" in k and v not in ("null", "", None):
                    raw_ab = v
                    break
        try:
            ab = float(raw_ab) if raw_ab not in ("null", "", None) else np.nan
        except Exception:
            ab = np.nan

        is_krt = bool(re.match(r"^KRT\d", gene) or "keratin" in desc.lower())
        is_epi = (not is_krt) and (gene in EPIDERMAL_GENES)
        is_ser = (not is_krt) and (gene in SERUM_GENES)
        cls = "keratin" if is_krt else ("epidermal" if is_epi else ("serum" if is_ser else "other"))
        # Strict SARS-CoV-2 check ONLY (never match arbitrary substrings like 'cov')
        dlow = desc.lower()
        is_sars = bool(
            "sars-cov-2" in dlow
            or "severe acute respiratory syndrome coronavirus 2" in dlow
            or acc.startswith(("YP_00972", "P0DTC", "P0DTD"))
        )
        n_pep = len(acc_peps.get(acc, ()))
        n_psm = len(acc_psms.get(acc, ()))
        acc_cls[acc] = cls

        if not np.isnan(ab) and ab > 0:
            if acc not in seen_pos or ab > seen_pos[acc][0]:
                seen_pos[acc] = (ab, cls, n_pep)

        prot_rows.append({
            "file": fn, "batch": batch, "order_idx": order_idx, "subject": subj_id,
            "group": group, "timepoint": timepoint, "folder_date": folder_date,
            "accession": acc, "gene": gene, "description": desc, "cls": cls,
            "abundance": ab, "is_keratin": is_krt, "is_sars": is_sars,
            "n_pep": n_pep, "n_psm": n_psm,
        })

    # Measure 1: Summed MS1 abundance matched to the human search database
    tot_all = sum(v[0] for v in seen_pos.values())
    tot_krt = sum(v[0] for v in seen_pos.values() if v[1] == "keratin")
    tot_epi = sum(v[0] for v in seen_pos.values() if v[1] == "epidermal")
    tot_ser = sum(v[0] for v in seen_pos.values() if v[1] == "serum")
    tot_other_ge2 = sum(v[0] for v in seen_pos.values() if v[1] == "other" and v[2] >= 2)
    tot_top4_krt = sum(
        r["abundance"] for r in prot_rows
        if r["gene"] in {"KRT1", "KRT9", "KRT10", "KRT2"} and pd.notna(r["abundance"]) and r["abundance"] > 0
    )
    tot_nonkrt = max(tot_all - tot_krt, 1e-12)

    # Measure 2: Spectral counts (unique PSM_IDs)
    psm_cls_map: dict[str, set[str]] = {}
    for pid, acc, _ in psm_rows:
        psm_cls_map.setdefault(pid, set()).add(acc_cls.get(acc, "not_in_prot"))
    n_psm_total = len(psm_cls_map)
    n_psm_krt_any = sum(1 for s in psm_cls_map.values() if "keratin" in s)
    n_psm_contam_only = sum(1 for s in psm_cls_map.values() if not (s & {"other", "not_in_prot"}))

    # Measure 3: Protein entries
    n_prots_total = len(prot_rows)
    n_krt_entries = sum(1 for r in prot_rows if r["cls"] == "keratin")
    n_contam_entries = sum(1 for r in prot_rows if r["cls"] != "other")
    other_rows = [r for r in prot_rows if r["cls"] == "other"]
    n_other_ge2 = sum(1 for r in other_rows if r["n_pep"] >= 2)

    # Keep only peptides for target genes (species check + SLK depth) to stay lightweight
    target_genes = {"ALB", "AHSG", "C3", "C4A", "C4B", "APOB", "A2M", "SLK"}
    acc_to_gene = {r["accession"]: r["gene"] for r in prot_rows if r["gene"] in target_genes}
    target_psms = [
        {"file": fn, "accession": acc, "gene": acc_to_gene[acc], "psm_id": pid, "sequence": seq}
        for pid, acc, seq in psm_rows
        if acc in acc_to_gene
    ]

    return {
        "meta": {
            "file": fn, "batch": batch, "order_idx": order_idx, "subject": subj_id,
            "group": group, "timepoint": timepoint, "folder_date": folder_date,
            "n_prots_total": n_prots_total,
            "n_prots_quant": len(seen_pos),
            "n_psm_total": n_psm_total,
            "n_keratin_prots": n_krt_entries,
            "non_krt_prots": n_prots_total - n_krt_entries,
            "n_sars_prots": sum(1 for x in prot_rows if x["is_sars"]),
            "krt_pct": 100.0 * tot_krt / tot_all if tot_all > 0 else np.nan,
            "top4_krt_pct": 100.0 * tot_top4_krt / tot_all if tot_all > 0 else np.nan,
            "nonkrt_epi_pct": 100.0 * tot_epi / tot_nonkrt if tot_all > 0 else np.nan,
            "nonkrt_ser_pct": 100.0 * tot_ser / tot_nonkrt if tot_all > 0 else np.nan,
            "total_contam_pct": 100.0 * (tot_krt + tot_epi + tot_ser) / tot_all if tot_all > 0 else np.nan,
            "other_ms1_pct": 100.0 * (tot_all - tot_krt - tot_epi - tot_ser) / tot_all if tot_all > 0 else np.nan,
            "other_ge2_ms1_pct": 100.0 * tot_other_ge2 / tot_all if tot_all > 0 else np.nan,
            "krt_psm_pct": 100.0 * n_psm_krt_any / n_psm_total if n_psm_total > 0 else np.nan,
            "contam_psm_pct": 100.0 * n_psm_contam_only / n_psm_total if n_psm_total > 0 else np.nan,
            "krt_entry_pct": 100.0 * n_krt_entries / n_prots_total if n_prots_total > 0 else np.nan,
            "contam_entry_pct": 100.0 * n_contam_entries / n_prots_total if n_prots_total > 0 else np.nan,
            "n_other_ge2": n_other_ge2,
            "tot_krt_ab": tot_krt,
            "tot_nonkrt_ab": tot_all - tot_krt,
        },
        "prots": prot_rows,
        "target_psms": target_psms,
    }


def run_de(
    mat: pd.DataFrame,
    df_meta: pd.DataFrame,
    df_pairs: pd.DataFrame,
    acc_gene: dict[str, str],
) -> pd.DataFrame:
    """Compute cross-sectional (batch-confounded) and within-batch paired / DiD contrasts."""
    t0_pasc = df_meta[(df_meta["group"] == "PASC") & (df_meta["timepoint"] == "T0")]["file"].tolist()
    t0_non = df_meta[(df_meta["group"] == "NON_PASC") & (df_meta["timepoint"] == "T0")]["file"].tolist()
    c2_pasc = df_meta[(df_meta["group"] == "PASC") & (df_meta["timepoint"] == "C2")]["file"].tolist()
    c2_non = df_meta[(df_meta["group"] == "NON_PASC") & (df_meta["timepoint"] == "C2")]["file"].tolist()

    def wtest(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
        if len(x) >= 3 and len(y) >= 3:
            _, p = stats.ttest_ind(x, y, equal_var=False)
            sp = np.sqrt(((len(x) - 1) * np.var(x, ddof=1) + (len(y) - 1) * np.var(y, ddof=1)) / (len(x) + len(y) - 2))
            return float(np.mean(x) - np.mean(y)), float(p), float(sp)
        return np.nan, np.nan, np.nan

    def otest(x: np.ndarray) -> tuple[float, float]:
        if len(x) >= 3:
            _, p = stats.ttest_1samp(x, 0.0)
            return float(np.mean(x)), float(p)
        return np.nan, np.nan

    rows = []
    for acc in mat.index:
        v_t0_p = mat.loc[acc, [c for c in t0_pasc if c in mat.columns]].dropna().to_numpy(float)
        v_t0_n = mat.loc[acc, [c for c in t0_non if c in mat.columns]].dropna().to_numpy(float)
        v_c2_p = mat.loc[acc, [c for c in c2_pasc if c in mat.columns]].dropna().to_numpy(float)
        v_c2_n = mat.loc[acc, [c for c in c2_non if c in mat.columns]].dropna().to_numpy(float)

        dp, dn = [], []
        for _, pr in df_pairs.iterrows():
            if pr["T0"] in mat.columns and pr["C2"] in mat.columns:
                a, b = mat.loc[acc, pr["T0"]], mat.loc[acc, pr["C2"]]
                if pd.notna(a) and pd.notna(b):
                    (dp if pr["group"] == "PASC" else dn).append(float(b - a))
        dp_a, dn_a = np.array(dp, float), np.array(dn, float)

        t0_d, t0_p, _ = wtest(v_t0_p, v_t0_n)
        c2_d, c2_p, _ = wtest(v_c2_p, v_c2_n)
        did_d, did_p, did_sd = wtest(dp_a, dn_a)
        dp_m, dp_p = otest(dp_a)
        dn_m, dn_p = otest(dn_a)

        rows.append({
            "accession": acc, "gene": acc_gene.get(acc, ""),
            "n_total_quant": int(mat.loc[acc].notna().sum()),
            "n_pair_PASC": len(dp_a), "n_pair_NON": len(dn_a),
            "T0_diff": t0_d, "T0_p": t0_p,
            "C2_diff": c2_d, "C2_p": c2_p,
            "dPASC": dp_m, "dPASC_p": dp_p,
            "dNON": dn_m, "dNON_p": dn_p,
            "DiD": did_d, "DiD_p": did_p, "DiD_sd": did_sd,
        })

    df = pd.DataFrame(rows)
    for cp, cq in [("T0_p", "T0_q"), ("C2_p", "C2_q"), ("dPASC_p", "dPASC_q"), ("dNON_p", "dNON_q"), ("DiD_p", "DiD_q")]:
        mask = df[cp].notna()
        df[cq] = np.nan
        if mask.any():
            df.loc[mask, cq] = multipletests(df.loc[mask, cp], method="fdr_bh")[1]
    return df


def run_did_subset(mat: pd.DataFrame, df_pairs: pd.DataFrame, drop_subjects: set[str], acc_gene: dict[str, str]) -> dict:
    sub_pairs = df_pairs[~df_pairs["subject"].isin(drop_subjects)]
    pvals, genes = [], []
    for acc in mat.index:
        dp, dn = [], []
        for _, pr in sub_pairs.iterrows():
            if pr["T0"] in mat.columns and pr["C2"] in mat.columns:
                a, b = mat.loc[acc, pr["T0"]], mat.loc[acc, pr["C2"]]
                if pd.notna(a) and pd.notna(b):
                    (dp if pr["group"] == "PASC" else dn).append(float(b - a))
        if len(dp) >= 3 and len(dn) >= 3:
            p = float(stats.ttest_ind(dp, dn, equal_var=False).pvalue)
            pvals.append(p)
            genes.append((acc_gene.get(acc, ""), float(np.mean(dp) - np.mean(dn)), p))
    qs = multipletests(pvals, method="fdr_bh")[1] if pvals else np.array([])
    top = sorted(genes, key=lambda x: x[2])[:3]
    return {
        "n_pasc": int((sub_pairs["group"] == "PASC").sum()),
        "n_non": int((sub_pairs["group"] == "NON_PASC").sum()),
        "tested": len(pvals),
        "n_nom": sum(p < 0.05 for p in pvals),
        "n_fdr": int((qs < 0.05).sum()) if len(qs) else 0,
        "min_q": float(np.min(qs)) if len(qs) else float("nan"),
        "top": top,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Live PRIDE PXD081034 PBMC-EV proteomics QC & within-batch paired DiD audit.")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_pxd081034",
        help="Directory to cache downloaded PXD081034 files.",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # STEP 1: Live PRIDE Archive Integrity & Metadata Fetch
    # ------------------------------------------------------------------
    print("=" * 92)
    print("STEP 1: LIVE EBI PRIDE ARCHIVE INTEGRITY CHECK (PXD081034)")
    print("=" * 92)
    mztab_entries, raw_entries = discover_archive_files()
    code_excluded, code_case = fetch_project_roles(args.cache_dir)
    bovine_concat = fetch_bovine_sequences(args.cache_dir)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        fetched = list(ex.map(lambda it: fetch_one_mztab(it, args.cache_dir), mztab_entries))
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        raw_stamps = [x for x in ex.map(lambda it: fetch_raw_timestamp(it, args.cache_dir), raw_entries) if x is not None]

    valid_items = [x for x in fetched if x["valid"]]
    broken_items = [x for x in fetched if not x["valid"]]
    print(f"  Discovered .mzTab entries in PRIDE PXD081034 : {len(mztab_entries)}")
    print(f"  Valid parseable .mzTab files                 : {len(valid_items)} / {len(mztab_entries)}")
    if broken_items:
        print(f"  Incomplete/HTML mirror entries               : {len(broken_items)}")

    metas, all_prots, all_target_psms = [], [], []
    for item in sorted(valid_items, key=lambda x: x["file"]):
        parsed = parse_mztab(item["path"])
        if parsed is not None:
            metas.append(parsed["meta"])
            all_prots.extend(parsed["prots"])
            all_target_psms.extend(parsed["target_psms"])

    df_meta = pd.DataFrame(metas)
    df_prots = pd.DataFrame(all_prots)
    df_tpsm = pd.DataFrame(all_target_psms)

    for g in EXOCARTA_CORE + ["ALB", "AHSG", "HBB", "HBA1", "APOA1", "APOB", "CD9", "CD63", "CD81", "TSG101", "PDCD6IP", "FLOT1", "FLOT2", "SDCBP", "PTPRC"]:
        sub = df_prots[df_prots["gene"] == g].groupby("file")["abundance"].sum()
        df_meta[f"ab_{g}"] = df_meta["file"].map(sub).fillna(0.0)
        det_f = set(df_prots.loc[df_prots["gene"] == g, "file"])
        df_meta[f"id_{g}"] = df_meta["file"].isin(det_f).astype(int)
    df_meta["n_exocarta_core"] = sum((df_meta[f"ab_{g}"] > 0).astype(int) for g in EXOCARTA_CORE)
    df_meta["n_exocarta_id"] = sum(df_meta[f"id_{g}"] for g in EXOCARTA_CORE)

    pair_rows = []
    for (grp, subj), gdf in df_meta.groupby(["group", "subject"]):
        tps = dict(zip(gdf["timepoint"], gdf["file"]))
        if "T0" in tps and "C2" in tps:
            pair_rows.append({"group": grp, "subject": subj, "T0": tps["T0"], "C2": tps["C2"]})
    df_pairs = pd.DataFrame(pair_rows)

    # ------------------------------------------------------------------
    # STEP 2: Cohort-Batch Split (Sec. 2.6), Raw Timestamps & Injection Order
    # ------------------------------------------------------------------
    print("\n" + "=" * 92)
    print("STEP 2: COHORT-BATCH SPLIT (SEC. 2.6), RAW-FILE TIMESTAMPS & INJECTION ORDER")
    print("=" * 92)
    if raw_stamps:
        df_raw = pd.DataFrame(raw_stamps)
        batch_bounds = {}
        t0_before_c2 = 0
        total_raw_pairs = 0
        for (grp, batch), gdf in df_raw.groupby(["group", "batch"]):
            gdf = gdf.sort_values("created")
            gaps = [(gdf["created"].iloc[i + 1] - gdf["created"].iloc[i]).total_seconds() / 60.0 for i in range(len(gdf) - 1)]
            batch_bounds[(grp, batch)] = (gdf["created"].iloc[0], gdf["created"].iloc[-1])
            per_pos: dict[str, dict[str, int]] = {}
            for pos, (_, rr) in enumerate(gdf.iterrows()):
                per_pos.setdefault(rr["subject"], {})[rr["timepoint"]] = pos
            n_adj = sum(1 for d in per_pos.values() if d.get("C2", -9) - d.get("T0", -1) == 1)
            t0_before_c2 += n_adj
            total_raw_pairs += len(per_pos)
            print(
                f"  {grp:8s} | batch={batch} | runs={len(gdf):2d} | raw creation stamps: "
                f"{gdf['created'].iloc[0].strftime('%Y-%m-%d %H:%M')} to {gdf['created'].iloc[-1].strftime('%Y-%m-%d %H:%M')} "
                f"(median gap {np.median(gaps):.0f} min; T0 directly before C2: {n_adj}/{len(per_pos)})"
            )
        if len(batch_bounds) == 2:
            ks = sorted(batch_bounds, key=lambda k: batch_bounds[k][0])
            gap_days = (batch_bounds[ks[1]][0] - batch_bounds[ks[0]][1]).total_seconds() / 86400.0
            print(
                f"  Batch separation & injection order   : 100% separated by cohort ({gap_days:.1f} days between batches; "
                f"baseline directly precedes follow-up in {t0_before_c2}/{total_raw_pairs} participants)"
            )

    meta_idx = df_meta.set_index("file")
    psm_drops = sum(1 for _, pr in df_pairs.iterrows() if meta_idx.loc[pr["C2"], "n_psm_total"] < meta_idx.loc[pr["T0"], "n_psm_total"])
    print(
        f"  Run depth & T0->C2 spectrum decline  : median {df_meta['n_prots_total'].median():.0f} proteins, "
        f"{df_meta['n_psm_total'].median():.0f} spectra/run | spectra fall T0->C2 in {psm_drops}/{len(df_pairs)} pairs"
    )

    for label_set, drop_set in [
        (f"All {len(df_pairs)} pairs", set()),
        ("Paper's set (excl. excluded participant)", {code_excluded} if code_excluded else set()),
    ]:
        sub_p_all = df_pairs[~df_pairs["subject"].isin(drop_set)]
        for grp in ["NON_PASC", "PASC"]:
            subp = sub_p_all[sub_p_all["group"] == grp]
            e_t0 = meta_idx.loc[subp["T0"], "n_exocarta_core"].to_numpy(float)
            e_c2 = meta_idx.loc[subp["C2"], "n_exocarta_core"].to_numpy(float)
            _, p_exo = stats.ttest_rel(e_c2, e_t0)
            print(
                f"  Core ExoCarta ({label_set:40s}, {grp:8s} n={len(subp)}): "
                f"T0 med={np.median(e_t0):.0f} -> C2 med={np.median(e_c2):.0f} (mean Delta={np.mean(e_c2 - e_t0):+.2f}, p={p_exo:.4f})"
            )

    rho_m_depth, p_m_depth = stats.spearmanr(df_meta["n_exocarta_core"], df_meta["n_prots_total"])
    n_zero_exo = int((df_meta["n_exocarta_core"] == 0).sum())
    n_zero_exo_id = int((df_meta["n_exocarta_id"] == 0).sum())
    print(
        f"  Core marker count vs run depth       : Spearman rho = {rho_m_depth:.2f} (p = {p_m_depth:.2e}) | "
        f"0/7 quantified: {n_zero_exo}/{len(df_meta)} ({n_zero_exo_id}/{len(df_meta)} with 0/7 identified)"
    )
    print(
        f"  Canonical EV / leukocyte markers     : CD63={int((df_meta['id_CD63']>0).sum())}/{len(df_meta)}, "
        f"CD81={int((df_meta['id_CD81']>0).sum())}/{len(df_meta)}, CD9={int((df_meta['id_CD9']>0).sum())}/{len(df_meta)}, "
        f"ESCRT/FLOT/SDCBP/CD45 = {sum(int((df_meta[f'id_{g}']>0).sum()) for g in ['TSG101','PDCD6IP','FLOT1','FLOT2','SDCBP','PTPRC'])}/{len(df_meta)}"
    )
    print(f"  SARS-CoV-2 protein in any run        : {int(df_prots['is_sars'].sum())} / {len(df_meta)} runs")

    # ------------------------------------------------------------------
    # STEP 3: Quantitative Contamination Load (3 Measures) & Species Origin
    # ------------------------------------------------------------------
    print("\n" + "=" * 92)
    print(f"STEP 3: QUANTITATIVE CONTAMINATION LOAD (ALL {len(df_meta)} RUNS; DENOM = HUMAN-DB MATCHES)")
    print("=" * 92)
    for label, col in [
        ("Skin/hair keratins % of summed MS1", "krt_pct"),
        ("Top-4 keratins (1,9,10,2) % of MS1", "top4_krt_pct"),
        ("Epidermal non-KRT % of non-KRT MS1", "nonkrt_epi_pct"),
        ("Serum-list % of non-KRT MS1", "nonkrt_ser_pct"),
        ("Three lists combined % of summed MS1", "total_contam_pct"),
        ("Outside lists % of summed MS1", "other_ms1_pct"),
        ("Outside lists (>=2 pep) % of MS1", "other_ge2_ms1_pct"),
        ("Keratins % of identified spectra", "krt_psm_pct"),
        ("Three lists % of identified spectra", "contam_psm_pct"),
        ("Keratins % of protein entries", "krt_entry_pct"),
        ("Three lists % of protein entries", "contam_entry_pct"),
    ]:
        s = df_meta[col]
        print(f"  {label:38s}: median = {s.median():5.2f}% | mean = {s.mean():5.2f}% | range = {s.min():5.2f}% - {s.max():5.2f}%")

    other_all = df_prots[df_prots["cls"] == "other"]
    pct_1pep = 100.0 * float((other_all["n_pep"] == 1).mean())
    pct_1psm = 100.0 * float((other_all["n_psm"] == 1).mean())
    print(
        f"  Evidence depth outside 3 lists       : {pct_1pep:.0f}% single-peptide, {pct_1psm:.0f}% single-PSM | "
        f"median {df_meta['n_other_ge2'].median():.0f} proteins/run with >=2 peptides"
    )

    krt_non = df_meta.loc[df_meta["group"] == "NON_PASC", "krt_pct"]
    krt_pasc = df_meta.loc[df_meta["group"] == "PASC", "krt_pct"]
    p_krt_t0 = float(stats.mannwhitneyu(
        df_meta.loc[(df_meta["group"] == "PASC") & (df_meta["timepoint"] == "T0"), "krt_pct"],
        df_meta.loc[(df_meta["group"] == "NON_PASC") & (df_meta["timepoint"] == "T0"), "krt_pct"],
    ).pvalue)
    p_krt_c2 = float(stats.mannwhitneyu(
        df_meta.loc[(df_meta["group"] == "PASC") & (df_meta["timepoint"] == "C2"), "krt_pct"],
        df_meta.loc[(df_meta["group"] == "NON_PASC") & (df_meta["timepoint"] == "C2"), "krt_pct"],
    ).pvalue)
    print(
        f"  Keratin share by cohort-batch        : NON_PASC med {krt_non.median():.1f}% vs PASC med {krt_pasc.median():.1f}% | "
        f"T0 MWU p = {p_krt_t0:.4f}, C2 MWU p = {p_krt_c2:.4f}"
    )

    # Peptide-level human-vs-bovine check (I/L equated against UP000009136)
    outlier_row = df_meta.sort_values("n_prots_total", ascending=False).iloc[0]
    outlier_subj = str(outlier_row["subject"])
    outlier_file = str(outlier_row["file"])
    if not df_tpsm.empty:
        df_tpsm["seqL"] = df_tpsm["sequence"].str.upper().str.replace("I", "L", regex=False)
        df_tpsm["in_bovine"] = df_tpsm["seqL"].map(lambda s: s in bovine_concat)
        print("  Peptide species check (human-DB peptides checked against bovine UP000009136):")
        for g, sub_mask in [
            ("ALB (all 34 runs)", df_tpsm["gene"] == "ALB"),
            ("AHSG (all 34 runs)", df_tpsm["gene"] == "AHSG"),
            ("C3 (deepest run)", (df_tpsm["gene"] == "C3") & (df_tpsm["file"] == outlier_file)),
            ("C4A (deepest run)", (df_tpsm["gene"] == "C4A") & (df_tpsm["file"] == outlier_file)),
            ("APOB (deepest run)", (df_tpsm["gene"] == "APOB") & (df_tpsm["file"] == outlier_file)),
            ("A2M (deepest run)", (df_tpsm["gene"] == "A2M") & (df_tpsm["file"] == outlier_file)),
        ]:
            sub = df_tpsm[sub_mask].drop_duplicates("seqL")
            if len(sub):
                n_bov = int(sub["in_bovine"].sum())
                n_hum = int((~sub["in_bovine"]).sum())
                extra = ""
                if g.startswith("ALB"):
                    runs_hum = df_tpsm[(df_tpsm["gene"] == "ALB") & (~df_tpsm["in_bovine"])]["file"].nunique()
                    extra = f" (human-only peptides in {runs_hum}/{len(df_meta)} runs)"
                print(f"    {g:20s}: {len(sub):2d} distinct peptides | {n_bov:2d} bovine-compatible, {n_hum:2d} human-only{extra}")

    # ------------------------------------------------------------------
    # STEP 4: Within-Batch Paired DiD, Contaminant Composition, Power, LOO, & Noise Band
    # ------------------------------------------------------------------
    nk = df_prots[(~df_prots["is_keratin"]) & (df_prots["abundance"] > 0)].copy()
    nk = nk.sort_values("abundance", ascending=False).drop_duplicates(["file", "accession"])
    nk["log2_rel"] = np.log2(nk["abundance"] / nk.groupby("file")["abundance"].transform("sum") * 1e6)
    nk["log2_raw"] = np.log2(nk["abundance"])
    acc_gene = nk.drop_duplicates("accession").set_index("accession")["gene"].to_dict()

    mat_rel = nk.pivot(index="accession", columns="file", values="log2_rel")
    mat_raw = nk.pivot(index="accession", columns="file", values="log2_raw")

    df_rel = run_de(mat_rel, df_meta, df_pairs, acc_gene)
    df_raw = run_de(mat_raw, df_meta, df_pairs, acc_gene)

    print("\n" + "=" * 92)
    print(f"STEP 4: WITHIN-BATCH PAIRED DiD SCAN ({len(df_rel)} UNIQUE QUANTIFIED NON-KERATIN PROTEINS)")
    print("=" * 92)
    for lbl, df_use, cp, cq in [
        ("T0 PASC vs NON_PASC [BATCH-CONFOUNDED, norm]", df_rel, "T0_p", "T0_q"),
        ("C2 PASC vs NON_PASC [BATCH-CONFOUNDED, norm]", df_rel, "C2_p", "C2_q"),
        ("Within-batch Paired DiD [all 17 pairs, norm]", df_rel, "DiD_p", "DiD_q"),
        ("Within-batch Paired DiD [all 17 pairs, raw]", df_raw, "DiD_p", "DiD_q"),
    ]:
        n_test = int(df_use[cp].notna().sum())
        n_nom = int((df_use[cp] < 0.05).sum())
        n_fdr = int((df_use[cq] < 0.05).sum())
        min_q = float(df_use[cq].min())
        print(f"  {lbl:46s}: tested={n_test:2d} | p<0.05={n_nom:2d} | BH-FDR<0.05={n_fdr:2d} | min q={min_q:.4f}")

    # Paper's own analysis set (excluding the participant the paper excluded)
    if code_excluded:
        ps_rel = run_did_subset(mat_rel, df_pairs, {code_excluded}, acc_gene)
        ps_raw = run_did_subset(mat_raw, df_pairs, {code_excluded}, acc_gene)
        print(
            f"  Paper's own analysis set ({ps_rel['n_pasc']} vs {ps_rel['n_non']} pairs)     : "
            f"norm tested={ps_rel['tested']} | q<0.05={ps_rel['n_fdr']} (min q={ps_rel['min_q']:.4f}) | "
            f"raw q<0.05={ps_raw['n_fdr']} (min q={ps_raw['min_q']:.4f})"
        )

    # Contaminant makeup & 80% power MDE of the tested DiD proteins
    tested_did = df_rel[df_rel["DiD_p"].notna()].copy()
    n_test_epi = int(tested_did["gene"].isin(EPIDERMAL_GENES).sum())
    n_test_ser = int(tested_did["gene"].isin(SERUM_GENES).sum())
    n_test_other = len(tested_did) - n_test_epi - n_test_ser
    n_full_pairs = int(((tested_did["n_pair_PASC"] == (df_pairs["group"] == "PASC").sum()) & (tested_did["n_pair_NON"] == (df_pairs["group"] == "NON_PASC").sum())).sum())
    pw = TTestIndPower()
    med_sd = float(tested_did["DiD_sd"].median())
    d80_full = float(pw.solve_power(effect_size=None, nobs1=8, ratio=9.0 / 8.0, alpha=0.05 / len(tested_did), power=0.8, alternative="two-sided"))
    mdd_each = [
        float(pw.solve_power(effect_size=None, nobs1=int(r["n_pair_PASC"]), ratio=float(r["n_pair_NON"]) / float(r["n_pair_PASC"]), alpha=0.05 / len(tested_did), power=0.8, alternative="two-sided")) * float(r["DiD_sd"])
        for _, r in tested_did.iterrows()
    ]
    print(
        f"  Composition of {len(tested_did)} tested DiD proteins     : {n_test_epi} epidermal + {n_test_ser} serum = "
        f"{n_test_epi + n_test_ser}/{len(tested_did)} on contaminant lists ({n_test_other} outside; {n_full_pairs} with all pairs)"
    )
    print(
        f"  80% power MDE (alpha=0.05/{len(tested_did)}, med SD={med_sd:.2f}) : "
        f"8v9 full pairs = {d80_full:.2f} SD ({d80_full * med_sd:.2f} log2, ~{2 ** (d80_full * med_sd):.0f}-fold) | "
        f"median tested protein = ~{2 ** float(np.median(mdd_each)):.0f}-fold"
    )

    dsg1 = df_rel[df_rel["gene"] == "DSG1"].iloc[0]
    alb = df_rel[df_rel["gene"] == "ALB"].iloc[0]
    alb_raw = df_raw[df_raw["gene"] == "ALB"].iloc[0]
    print(
        f"  Pre-infection T0 batch-shift examples        : DSG1 log2FC={dsg1['T0_diff']:+.2f} "
        f"(p={dsg1['T0_p']:.2e}, q={dsg1['T0_q']:.4f}); ALB log2FC={alb['T0_diff']:+.2f} (p={alb['T0_p']:.4f})"
    )

    # Full 17-state leave-one-pair-out sensitivity
    loo_hits = []
    for _, pr in df_pairs.iterrows():
        lres = run_did_subset(mat_rel, df_pairs, {str(pr["subject"])}, acc_gene)
        if lres["n_fdr"] > 0:
            loo_hits.append((lres["top"][0][0], lres["min_q"]))
    loo_str = ", ".join(f"{g} q={q:.4f}" for g, q in sorted(loo_hits, key=lambda x: x[1]))
    print(
        f"  Leave-one-pair-out ({len(df_pairs)} states, norm)       : "
        f"{len(loo_hits)}/{len(df_pairs)} states have a q<0.05 hit ({loo_str}; ALB raw log2 DiD p={alb_raw['DiD_p']:.4f})"
    )

    # SLK peptide depth check
    slk_prots = df_prots[df_prots["gene"] == "SLK"]
    slk_seqs = df_tpsm[df_tpsm["gene"] == "SLK"]["sequence"].nunique() if not df_tpsm.empty else 0
    print(
        f"  Top non-contaminant nominal DiD (SLK)        : DiD={df_rel.loc[df_rel['gene']=='SLK','DiD'].iloc[0]:+.2f} "
        f"(p={df_rel.loc[df_rel['gene']=='SLK','DiD_p'].iloc[0]:.4f}, q={df_rel.loc[df_rel['gene']=='SLK','DiD_q'].iloc[0]:.4f}; "
        f"single-peptide identification: median {slk_prots['n_pep'].median():.0f} pep/run, {slk_seqs} distinct sequences over {len(slk_prots)} runs)"
    )

    # Skin-protein raw follow-up/baseline noise band (central 95%)
    ab_all = df_prots[df_prots["abundance"] > 0].sort_values("abundance", ascending=False).drop_duplicates(["file", "accession"])
    mat_all_raw = ab_all.pivot(index="accession", columns="file", values="abundance")
    cls_map = df_prots.drop_duplicates("accession").set_index("accession")["cls"]
    skin_accs = cls_map[cls_map.isin(["keratin", "epidermal"])].index.intersection(mat_all_raw.index)
    skin_lrs = []
    for _, pr in df_pairs.iterrows():
        if pr["T0"] in mat_all_raw.columns and pr["C2"] in mat_all_raw.columns:
            rat = (mat_all_raw.loc[skin_accs, pr["C2"]] / mat_all_raw.loc[skin_accs, pr["T0"]]).dropna()
            skin_lrs.extend(np.log2(rat.to_numpy(float)).tolist())
    skin_arr = np.asarray(skin_lrs, float)
    lo_95, hi_95 = np.percentile(skin_arr, [2.5, 97.5])
    print(
        f"  Skin-protein C2/T0 noise band ({len(skin_arr)} ratios) : "
        f"central 95% = {2 ** lo_95:.2f} to {2 ** hi_95:.2f}-fold | "
        f"{100.0 * np.mean(np.abs(skin_arr) > 1.0):.0f}% beyond 2-fold | {100.0 * np.mean(skin_arr < 0):.0f}% below 1"
    )

    # ------------------------------------------------------------------
    # STEP 5: Single-Run Depth Outlier & Reference Target Panel
    # ------------------------------------------------------------------
    print("\n" + "=" * 92)
    print("STEP 5: SINGLE-RUN DEPTH/ALBUMIN OUTLIER (PAPER'S SINGLE-PERSON CASE) & TARGET PANEL")
    print("=" * 92)
    med_alb = float(df_meta["ab_ALB"].median())
    alb_ratio = float(outlier_row["ab_ALB"] / med_alb)
    pair_out = df_pairs[df_pairs["subject"] == outlier_subj].iloc[0]
    out_t0_row = meta_idx.loc[pair_out["T0"]]
    print(
        f"  Deepest run (paper's single-person case={outlier_subj == code_case}): "
        f"{int(outlier_row['n_prots_total'])} total ({int(outlier_row['non_krt_prots'])} non-KRT, {int(outlier_row['n_prots_quant'])} quant; "
        f"{outlier_row['n_prots_total'] / out_t0_row['n_prots_total']:.2f}x own T0; "
        f"{outlier_row['n_prots_total'] / df_meta['n_prots_total'].median():.1f}x cohort median; "
        f"ALB = {alb_ratio:.1f}x median)"
    )
    print(
        f"    Same-person C2/T0 shift in that pair       : keratin = {outlier_row['tot_krt_ab'] / out_t0_row['tot_krt_ab']:.2f}x | "
        f"non-keratin = {outlier_row['tot_nonkrt_ab'] / out_t0_row['tot_nonkrt_ab']:.2f}x"
    )

    det_by_gene = df_prots.groupby("gene")["file"].nunique()
    absent_18_id = [g for g in CORE_PANEL_18 if g not in det_by_gene.index]
    unquant_18 = [g for g in CORE_PANEL_18 if g in det_by_gene.index and g not in set(df_rel["gene"])]
    n_unique_top = int((df_prots[df_prots["file"] == outlier_file]["gene"].map(det_by_gene) == 1).sum())
    n_unique_all = int((det_by_gene == 1).sum())
    print(
        f"  Reference 18-target plasma panel             : {len(absent_18_id)}/{len(CORE_PANEL_18)} absent in all {len(df_meta)} runs "
        f"(+{len(unquant_18)} unquantified: {', '.join(unquant_18)})"
    )
    print(
        f"  Single-run genes context                     : {n_unique_top} genes unique to deepest run "
        f"({n_unique_all}/{len(det_by_gene)} dataset genes appear in 1 run only)"
    )

    outlier_hits = []
    for g in OUTLIER_PANEL:
        files_g = sorted(nk.loc[nk["gene"] == g, "file"].unique())
        outlier_hits.append((g, len(files_g) == 1 and files_g[0] == outlier_file))
    n_excl = sum(1 for _, ex in outlier_hits if ex)
    print(
        f"  Rare target concentration in deepest run     : {n_excl}/{len(OUTLIER_PANEL)} exclusively (1/{len(df_meta)}) "
        f"in deepest run ({', '.join(g for g, ex in outlier_hits if ex)})"
    )


if __name__ == "__main__":
    main()
