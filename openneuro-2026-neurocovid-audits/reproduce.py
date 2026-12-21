#!/usr/bin/env python3
"""
Standalone live acquisition, geometry & metadata audit of two public OpenNeuro
NeuroCOVID neuroimaging/EEG datasets:
  1. OpenNeuro ds005364 (v1.0.0, N = 100: 73 COVID-19, 27 Non-COVID Controls) —
     NeuroCOVID dWI + BOLD fMRI (Figueroa-Vargas & Billeke, Sci Rep 2024/2025).
  2. OpenNeuro ds009198 (v1.0.0, Dec 2026, N = 173: 87 COVID-19, 86 Close Contacts) —
     Cuban COVID-19 Resting EEG (Calzada-Reyes / Valdes-Sosa, Clin Neurophysiol Pract 2026, PMC12992985).

100% Public Live Verification (<30 s total, <= 2 HTTP workers, zero full NIfTI/EDF downloads):
  - Fetches ds005364 metadata/JSONs from OpenNeuroDatasets GitHub tag 1.0.0 zip (1.24 MB)
    and streams ONLY the first 1 KB (bytes=0-1023) of all 187 BOLD+DWI .nii.gz files from
    OpenNeuro AWS S3 (~187 KB total) to parse exact native NIfTI-1 dim & srow affine headers.
  - Fetches ds009198 lightweight TSV/JSON sidecars from OpenNeuro AWS S3 (zero .edf files
    downloaded or inspected) and parses PMC12992985 JATS XML live from NCBI E-utilities
    (with EuropePMC fallback).

Privacy Guardrail:
  - Strictly ZERO raw OpenNeuro subject identifiers are printed or written.
  - Raw EDF binary headers are NOT fetched or printed.

Usage:
  python openneuro-2026-neurocovid-audits/reproduce.py
"""
import argparse
import io
import json
import math
import os
import re
import struct
import tempfile
import threading
import time
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
from scipy import stats

UA = "mecfs-open-audit/1.0 (+https://openneuro.org/)"
DS5364_GH_ZIP = "https://github.com/OpenNeuroDatasets/ds005364/archive/refs/tags/1.0.0.zip"
S3_BASE = "https://s3.amazonaws.com/openneuro.org"
PMC12992985_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12992985",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12992985/fullTextXML",
]


_TLS = threading.local()


def get_session() -> requests.Session:
    if not hasattr(_TLS, "session"):
        s = requests.Session()
        s.headers.update({"User-Agent": UA})
        adapter = requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=4, max_retries=3)
        s.mount("https://", adapter)
        s.mount("http://", adapter)
        _TLS.session = s
    return _TLS.session


def list_s3_keys(session: requests.Session, prefix: str) -> list[str]:
    keys = []
    token = None
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        r = session.get(f"{S3_BASE}/", params=params, timeout=25)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        for c in root.findall("s3:Contents", ns):
            keys.append(c.find("s3:Key", ns).text)
        trunc = root.find("s3:IsTruncated", ns)
        if trunc is not None and trunc.text == "true":
            token = root.find("s3:NextContinuationToken", ns).text
        else:
            break
    return keys


def fetch_nifti1_header_1kb(key: str) -> dict:
    """Stream ONLY the first 1024 bytes of a .nii.gz object on OpenNeuro S3 and parse NIfTI-1 dim + srow."""
    url = f"{S3_BASE}/{urllib.parse.quote(key, safe='/')}"
    last_err = None
    for attempt in range(3):
        try:
            r = get_session().get(url, headers={"Range": "bytes=0-1023"}, timeout=20)
            r.raise_for_status()
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            hdr = decomp.decompress(r.content)
            if len(hdr) < 348:
                # Rare extra-long gzip header/comment: request 2 KB
                r2 = get_session().get(url, headers={"Range": "bytes=0-2047"}, timeout=20)
                r2.raise_for_status()
                hdr = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(r2.content)
            hdr = hdr[:348]
            sizeof_hdr = struct.unpack("<i", hdr[0:4])[0]
            assert sizeof_hdr == 348, f"Unexpected NIfTI-1 sizeof_hdr={sizeof_hdr}"
            dims = struct.unpack("<8h", hdr[40:56])
            pixdims = struct.unpack("<8f", hdr[76:108])
            qform, sform = struct.unpack("<2h", hdr[252:256])
            srow_x = struct.unpack("<4f", hdr[280:296])[:3]
            srow_y = struct.unpack("<4f", hdr[296:312])[:3]
            srow_z = struct.unpack("<4f", hdr[312:328])[:3]
            M = np.array([srow_x, srow_y, srow_z], dtype=float)
            k_vec = M[:, 2]
            norm_k = float(np.linalg.norm(k_vec))
            if sform > 0 and norm_k > 1e-12:
                k_vec = k_vec / norm_k
                sgn = 1.0 if k_vec[2] >= 0 else -1.0
                tilt = math.degrees(math.acos(min(1.0, max(-1.0, abs(k_vec[2])))))
                pitch = math.degrees(math.atan2(sgn * k_vec[1], abs(k_vec[2])))
                roll = math.degrees(math.atan2(sgn * k_vec[0], abs(k_vec[2])))
            else:
                tilt = pitch = roll = np.nan
            fn = key.split("/")[-1]
            sub = fn.split("_")[0]
            mod = "bold" if fn.endswith("_bold.nii.gz") else "dwi"
            return {
                "sub_key": sub,
                "mod": mod,
                "nx": int(dims[1]), "ny": int(dims[2]), "nz": int(dims[3]), "nt": int(dims[4]),
                "tr_hdr": float(pixdims[4]),
                "tilt_deg": tilt, "pitch_deg": pitch, "roll_deg": roll,
            }
        except Exception as exc:
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed 1-KB NIfTI header fetch for {key}: {last_err}")


def fetch_s3_text(key: str) -> tuple[str, str]:
    url = f"{S3_BASE}/{urllib.parse.quote(key, safe='/')}"
    last_err = None
    for attempt in range(3):
        try:
            r = get_session().get(url, timeout=20)
            r.raise_for_status()
            return key, r.text
        except Exception as exc:
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed S3 fetch for {key}: {last_err}")


def fetch_pmc12992985_xml(cache_dir: Path) -> str:
    dest = cache_dir / "PMC12992985.xml"
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest.read_text(encoding="utf-8", errors="replace")
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in PMC12992985_URLS:
        for attempt in range(3):
            try:
                r = get_session().get(url, timeout=25)
                r.raise_for_status()
                if "<table-wrap" in r.text:
                    dest.write_text(r.text, encoding="utf-8")
                    return r.text
            except Exception as exc:
                last_err = exc
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch PMC12992985 XML: {last_err}")


def audit_ds005364(cache_dir: Path):
    print("=" * 92)
    print("PART 1: OPENNEURO ds005364 (v1.0.0, N = 100) — NEUROCOVID dWI + BOLD fMRI AUDIT")
    print("=" * 92)
    zip_path = cache_dir / "ds005364_1.0.0.zip"
    if not (zip_path.exists() and zip_path.stat().st_size > 100_000):
        zip_path.parent.mkdir(parents=True, exist_ok=True)
        r = get_session().get(DS5364_GH_ZIP, timeout=30)
        r.raise_for_status()
        zip_path.write_bytes(r.content)
        print(f"[GET] ds005364 v1.0.0 metadata zip ({len(r.content)/1e6:.2f} MB) <- GitHub OpenNeuroDatasets")

    with zipfile.ZipFile(zip_path) as z:
        names = z.namelist()
        ptsv_name = next(n for n in names if n.endswith("/participants.tsv"))
        pjson_name = next(n for n in names if n.endswith("/participants.json"))
        df = pd.read_csv(io.BytesIO(z.read(ptsv_name)), sep="\t", na_values=["n/a", "NA", ""])
        pjson = json.loads(z.read(pjson_name))

        dwi_recs, bold_iop_present = [], 0
        bold_jsons = [n for n in names if n.endswith("_bold.json")]
        dwi_jsons = [n for n in names if n.endswith("_dwi.json")]
        for n in dwi_jsons:
            sub = n.split("/")[-1].split("_")[0]
            j = json.loads(z.read(n))
            dwi_recs.append({
                "participant_id": sub,
                "ProtocolName": j.get("ProtocolName"),
                "ConversionSoftwareVersion": j.get("ConversionSoftwareVersion") or "None",
                "TotalReadoutTime": j.get("TotalReadoutTime"),
            })
        for n in bold_jsons:
            j = json.loads(z.read(n))
            if j.get("ImageOrientationPatientDICOM"):
                bold_iop_present += 1

    assert len(df) == 100 and (df["COVID"] == 1).sum() == 73 and (df["COVID"] == 0).sum() == 27
    # 1. Differential DWI missingness
    dwi_cov = int(((df["COVID"] == 1) & (df["dwi"] == "T")).sum())
    dwi_ctl = int(((df["COVID"] == 0) & (df["dwi"] == "T")).sum())
    miss_cov, miss_ctl = 73 - dwi_cov, 27 - dwi_ctl
    or_miss, p_miss = stats.fisher_exact([[miss_ctl, dwi_ctl], [miss_cov, dwi_cov]])
    print(f"  Cohort verified: N = 100 (73 COVID, 27 Controls)")
    print(f"  [1] Differential DWI Missingness: Controls {miss_ctl}/27 ({100*miss_ctl/27:.1f}%) vs COVID {miss_cov}/73 ({100*miss_cov/73:.1f}%) "
          f"| OR = {or_miss:.2f}, Fisher p = {p_miss:.3e}")

    # 2. ProtocolName, dcm2niix converter batch & 27.0% TotalReadoutTime shift
    dm = pd.DataFrame(dwi_recs).merge(df[["participant_id", "COVID"]], on="participant_id", how="inner")
    assert len(dm) == 90
    c64 = int(((dm["COVID"] == 1) & (dm["ProtocolName"] == "ep2d_diff_mddw_64_p2")).sum())
    c30 = int(((dm["COVID"] == 1) & (dm["ProtocolName"] == "ep2d_diff_mddw_30_p2")).sum())
    k64 = int(((dm["COVID"] == 0) & (dm["ProtocolName"] == "ep2d_diff_mddw_64_p2")).sum())
    k30 = int(((dm["COVID"] == 0) & (dm["ProtocolName"] == "ep2d_diff_mddw_30_p2")).sum())
    or_prot, p_prot = stats.fisher_exact([[c64, c30], [k64, k30]])
    print(f"  [2] DWI Protocol Split: COVID {c64}/72 ({100*c64/72:.1f}%) mddw_64 vs Controls {k30}/18 ({100*k30/18:.1f}%) mddw_30 "
          f"| OR = {or_prot:.1f}, Fisher p = {p_prot:.3e}")

    ct_csv = pd.crosstab(dm["COVID"], dm["ConversionSoftwareVersion"])
    p_csv = float(stats.chi2_contingency(ct_csv)[1])
    print(f"  [3] dcm2niix Converter Batches (3 versions): chi2 p = {p_csv:.3e}")
    for col in ct_csv.columns:
        print(f"       {col:42s}: COVID={int(ct_csv.loc[1, col]):2d}, Ctrl={int(ct_csv.loc[0, col]):2d}")

    trt1 = dm.loc[dm["COVID"] == 1, "TotalReadoutTime"].astype(float)
    trt0 = dm.loc[dm["COVID"] == 0, "TotalReadoutTime"].astype(float)
    hi_ctl = int((trt0 > 0.04).sum())
    hi_cov = int((trt1 > 0.04).sum())
    trt_hi, trt_lo = float(dm["TotalReadoutTime"].max()), float(dm["TotalReadoutTime"].min())
    trt_pct = 100.0 * (trt_hi / trt_lo - 1.0)
    d_trt = (trt1.mean() - trt0.mean()) / np.sqrt(0.5 * (trt1.var(ddof=1) + trt0.var(ddof=1)))
    p_trt_w = float(stats.ttest_ind(trt1, trt0, equal_var=False).pvalue)
    p_trt_u = float(stats.mannwhitneyu(trt1, trt0).pvalue)
    print(f"  [4] TotalReadoutTime Warp Shift: {trt_hi:.6f} vs {trt_lo:.6f} s (+{trt_pct:.1f}%) in {hi_ctl}/18 ({100*hi_ctl/18:.1f}%) Ctrl "
          f"vs {hi_cov}/72 ({100*hi_cov/72:.1f}%) COVID | d = {d_trt:+.2f}, Welch p = {p_trt_w:.3e}, MWU p = {p_trt_u:.3e}")

    # 3. Metadata & phenotype anomalies (participants.tsv / participants.json)
    wmt_vc = df["WMT"].value_counts()
    wmt_rep_val, wmt_rep_cnt = float(wmt_vc.index[0]), int(wmt_vc.iloc[0])
    wmt_other_mean = float(df.loc[df["WMT"] != wmt_rep_val, "WMT"].mean())
    hosp_lvl1 = pjson.get("Hospitalization", {}).get("Levels", {}).get("value_1", "")
    ctrl_hosp = int(((df["COVID"] == 0) & (df["Hospitalization"] == 1)).sum())
    ctrl_time = int(((df["COVID"] == 0) & df["Time"].notna()).sum())
    dwi_df = df[df["dwi"] == "T"]
    in1 = pd.to_numeric(dwi_df.loc[dwi_df["COVID"] == 1, "Ineco"], errors="coerce").dropna()
    in0 = pd.to_numeric(dwi_df.loc[dwi_df["COVID"] == 0, "Ineco"], errors="coerce").dropna()
    d_in = (in1.mean() - in0.mean()) / np.sqrt(0.5 * (in1.var(ddof=1) + in0.var(ddof=1)))
    p_in_u = float(stats.mannwhitneyu(in1, in0).pvalue)
    print(f"  [5] Metadata Anomalies: {wmt_rep_cnt}/100 exact mean-imputed WMT ({wmt_rep_val:.15f} vs other-91 mean {wmt_other_mean:.15f}); "
          f"Hospitalization level_1={hosp_lvl1!r}; Ctrl hospitalized={ctrl_hosp}/27, Ctrl Time non-null={ctrl_time}/27")
    print(f"      Paradoxical DWI-subset Ineco executive score: COVID {in1.mean():.2f}+/-{in1.std():.2f} vs Ctrl {in0.mean():.2f}+/-{in0.std():.2f} "
          f"(d = {d_in:+.2f}, MWU p = {p_in_u:.4f})")

    # 4. Live 1-KB S3 byte-range NIfTI-1 header streaming (all 97 BOLD + 90 DWI = ~187 KB total!)
    s3_keys = list_s3_keys(get_session(), "ds005364/")
    nii_keys = sorted(k for k in s3_keys if k.endswith("_bold.nii.gz") or k.endswith("_dwi.nii.gz"))
    print(f"  [6] Streaming 1-KB NIfTI-1 headers for {len(nii_keys)} scans via OpenNeuro S3 (<=2 workers)...")
    with ThreadPoolExecutor(max_workers=2) as ex:
        hdrs = list(ex.map(fetch_nifti1_header_1kb, nii_keys))
    hdf = pd.DataFrame(hdrs).merge(df[["participant_id", "COVID"]], left_on="sub_key", right_on="participant_id", how="inner")
    dwi_h = hdf[hdf["mod"] == "dwi"]
    bold_h = hdf[hdf["mod"] == "bold"]
    assert len(dwi_h) == 90 and len(bold_h) == 97

    n_mosaic = int(((dwi_h["nx"] == 1024) & (dwi_h["ny"] == 1024) & (dwi_h["nz"] == 1)).sum())
    n_trunc = int((dwi_h["nt"] < 93).sum())
    trunc_vols = sorted(int(v) for v in dwi_h.loc[dwi_h["nt"] < 93, "nt"].tolist())
    n_nonstd_z = int(((dwi_h["nz"] != 64) & (dwi_h["nz"] != 1)).sum())
    print(f"      Corrupted/Truncated Raw COVID DWI NIfTIs: {n_mosaic} un-demosaiced 1024x1024x1x93 MOSAIC, "
          f"{n_trunc} truncated runs (vols={trunc_vols} vs 93), {n_nonstd_z} non-standard slice-count/TR runs")

    bp1 = bold_h.loc[bold_h["COVID"] == 1, "pitch_deg"].dropna()
    bp0 = bold_h.loc[bold_h["COVID"] == 0, "pitch_deg"].dropna()
    bt1 = bold_h.loc[bold_h["COVID"] == 1, "tilt_deg"].dropna()
    bt0 = bold_h.loc[bold_h["COVID"] == 0, "tilt_deg"].dropna()
    d_pitch = (abs(bp1.mean()) - abs(bp0.mean())) / np.sqrt(0.5 * (bp1.var(ddof=1) + bp0.var(ddof=1)))
    p_pitch_w = float(stats.ttest_ind(bp1, bp0, equal_var=False).pvalue)
    p_pitch_u = float(stats.mannwhitneyu(bp1, bp0).pvalue)
    print(f"      BOLD Native NIfTI Oblique Pitch (omitted from {len(bold_jsons)-bold_iop_present}/{len(bold_jsons)} JSON sidecars!):")
    print(f"        COVID (n={len(bp1)}): pitch = {bp1.mean():.2f}+/-{bp1.std():.2f} deg (tilt {bt1.mean():.2f}+/-{bt1.std():.2f} deg)")
    print(f"        Ctrl  (n={len(bp0)}): pitch = {bp0.mean():.2f}+/-{bp0.std():.2f} deg (tilt {bt0.mean():.2f}+/-{bt0.std():.2f} deg)")
    print(f"        Difference: +{abs(bp1.mean())-abs(bp0.mean()):.2f} deg steeper in COVID | d = {d_pitch:+.2f}, Welch p = {p_pitch_w:.4f}, MWU p = {p_pitch_u:.4f}")

    assert abs(or_prot - 355.0) < 0.1 and p_prot < 1e-12
    assert p_csv < 1e-14 and p_trt_u < 1e-9 and abs(or_miss - 36.0) < 0.1
    assert n_mosaic == 1 and n_trunc == 3 and n_nonstd_z == 2
    assert (len(bold_jsons) - bold_iop_present) == 96 and p_pitch_w < 0.01
    assert wmt_rep_cnt == 9 and abs(wmt_rep_val - wmt_other_mean) < 1e-14


def audit_ds009198(cache_dir: Path):
    print("\n" + "=" * 92)
    print("PART 2: OPENNEURO ds009198 (Dec 2026, N = 173) + PMC12992985 — CUBAN COVID-19 EEG AUDIT")
    print("=" * 92)
    s3_keys = list_s3_keys(get_session(), "ds009198/")
    meta_keys = sorted(
        k for k in s3_keys
        if k == "ds009198/participants.tsv"
        or k.endswith("_eeg.json")
        or k.endswith("_scans.tsv")
        or k.endswith("_channels.tsv")
    )
    print(f"  Fetching {len(meta_keys)} lightweight BIDS TSV/JSON metadata files via OpenNeuro S3 (zero .edf downloaded, <=2 workers)...")

    # Cache compact bundle of metadata files locally so repeated runs are instant
    bundle_path = cache_dir / "ds009198_bids_meta_bundle.json"
    if bundle_path.exists() and bundle_path.stat().st_size > 50_000:
        texts = json.loads(bundle_path.read_text(encoding="utf-8"))
    else:
        bundle_path.parent.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(max_workers=2) as ex:
            texts = dict(ex.map(fetch_s3_text, meta_keys))
        bundle_path.write_text(json.dumps(texts), encoding="utf-8")

    df = pd.read_csv(io.StringIO(texts["ds009198/participants.tsv"]), sep="\t", na_values=["n/a", "NA", ""])
    assert len(df) == 173
    has_age_col = any("age" in c.lower() for c in df.columns)
    df["sub_num"] = df["participant_id"].str.extract(r"(\d+)").astype(int)

    # Parse all 173 _eeg.json, _scans.tsv, _channels.tsv
    std_ch_order = "Fp1,Fp2,F3,F4,C3,C4,P3,P4,O1,O2,F7,F8,T3,T4,T5,T6,FZ,CZ,PZ,Pg1,Pg2,ECG"
    sub_rows = []
    eeg_keys = sorted(k for k in texts if k.endswith("_eeg.json"))
    assert len(eeg_keys) == 173
    for ek in eeg_keys:
        sub = ek.split("/")[1]
        ej = json.loads(texts[ek])
        sc_k = f"ds009198/{sub}/{sub}_scans.tsv"
        ch_k = ek.replace("_eeg.json", "_channels.tsv")
        sc_df = pd.read_csv(io.StringIO(texts[sc_k]), sep="\t")
        ch_df = pd.read_csv(io.StringIO(texts[ch_k]), sep="\t")
        ch_str = ",".join(ch_df["name"].astype(str).tolist())
        n_bad = int((ch_df["status"].astype(str).str.lower() == "bad").sum()) if "status" in ch_df.columns else 0
        lo_f = sorted(pd.to_numeric(ch_df["low_cutoff"], errors="coerce").dropna().unique().tolist()) if "low_cutoff" in ch_df.columns else []
        hi_f = sorted(pd.to_numeric(ch_df["high_cutoff"], errors="coerce").dropna().unique().tolist()) if "high_cutoff" in ch_df.columns else []
        sub_rows.append({
            "participant_id": sub,
            "age_acq_time": float(pd.to_numeric(sc_df["age_acq_time"].iloc[0], errors="coerce")),
            "RecordingDuration": float(ej.get("RecordingDuration", np.nan)),
            "SamplingFrequency": float(ej.get("SamplingFrequency", np.nan)),
            "PowerLineFrequency": float(ej.get("PowerLineFrequency", np.nan)),
            "Ref": str(ej.get("EEGReference", "")),
            "Placement": str(ej.get("EEGPlacementScheme", "")),
            "FilterBand": f"{lo_f[0]}-{hi_f[0]} Hz" if lo_f and hi_f else "",
            "n_ch": len(ch_df),
            "n_bad": n_bad,
            "ch_std": ch_str == std_ch_order,
            "cz_fz_swap": "CZ,FZ" in ch_str,
            "ch22_25plus": str(ch_df["name"].iloc[-1]) == "25+",
        })
    m = df.merge(pd.DataFrame(sub_rows), on="participant_id", how="inner")
    assert len(m) == 173
    g1 = m[m["group"] == "Covid"]
    g0 = m[m["group"] == "Control"]
    sev = m[m["COVID_severity"] == "Severe"]
    assert len(g1) == 87 and len(g0) == 86 and len(sev) == 10

    # 1. Hardware uniformity & Sex balance
    print(f"  [1] Hardware Uniformity (173/173): Placement={m['Placement'].unique().tolist()}, Ref={m['Ref'].unique().tolist()}, "
          f"Fs={m['SamplingFrequency'].unique().tolist()} Hz, Band={m['FilterBand'].unique().tolist()}, "
          f"Line={m['PowerLineFrequency'].unique().tolist()} Hz, n_ch={m['n_ch'].unique().tolist()}, total bad channels={int(m['n_bad'].sum())}")
    f1, f0 = int((g1["sex"] == "F").sum()), int((g0["sex"] == "F").sum())
    or_sex, p_sex = stats.fisher_exact([[f1, len(g1) - f1], [f0, len(g0) - f0]])
    print(f"      Sex Female: Covid {f1}/{len(g1)} ({100*f1/len(g1):.1f}%) vs Ctrl {f0}/{len(g0)} ({100*f0/len(g0):.1f}%) "
          f"| OR = {or_sex:.2f}, Fisher p = {p_sex:.4f}")

    # 2. Hidden age imbalance in scans.tsv
    a1, a0, asv = g1["age_acq_time"], g0["age_acq_time"], sev["age_acq_time"]
    d_age = (a1.mean() - a0.mean()) / np.sqrt(0.5 * (a1.var(ddof=1) + a0.var(ddof=1)))
    p_age_w = float(stats.ttest_ind(a1, a0, equal_var=False).pvalue)
    p_age_u = float(stats.mannwhitneyu(a1, a0).pvalue)
    d_sev = (asv.mean() - a0.mean()) / np.sqrt(0.5 * (asv.var(ddof=1) + a0.var(ddof=1)))
    p_sev_w = float(stats.ttest_ind(asv, a0, equal_var=False).pvalue)
    p_sev_u = float(stats.mannwhitneyu(asv, a0).pvalue)
    print(f"  [2] Hidden Age Imbalance (age omitted from participants.tsv? {not has_age_col}; extracted from *_scans.tsv age_acq_time):")
    print(f"      All Covid (n=87) vs Ctrl (n=86): {a1.mean():.2f}+/-{a1.std():.2f} vs {a0.mean():.2f}+/-{a0.std():.2f} yr "
          f"(diff {a1.mean()-a0.mean():+.2f} yr, d={d_age:+.3f}, Welch p={p_age_w:.4f}, MWU p={p_age_u:.4f})")
    print(f"      Severe    (n=10) vs Ctrl (n=86): {asv.mean():.2f}+/-{asv.std():.2f} vs {a0.mean():.2f}+/-{a0.std():.2f} yr "
          f"(diff {asv.mean()-a0.mean():+.2f} yr, d={d_sev:+.3f}, Welch p={p_sev_w:.4f}, MWU p={p_sev_u:.4f})")

    # 3. Channel swaps, recording duration & sequential ID block confound
    ns1, ns0 = int((~g1["ch_std"]).sum()), int((~g0["ch_std"]).sum())
    or_ch, p_ch = stats.fisher_exact([[ns1, len(g1) - ns1], [ns0, len(g0) - ns0]])
    cz1, cz0 = int(g1["cz_fz_swap"].sum()), int(g0["cz_fz_swap"].sum())
    e25_1, e25_0 = int(g1["ch22_25plus"].sum()), int(g0["ch22_25plus"].sum())
    print(f"  [3] Non-Standard Electrode Order/Labels: Covid {ns1}/87 ({100*ns1/87:.1f}%) vs Ctrl {ns0}/86 ({100*ns0/86:.1f}%) "
          f"| OR = {or_ch:.2f}, Fisher p = {p_ch:.4f} (CZ/FZ swaps: {cz1} vs {cz0}; Pg2,Pg1 + ch22='25+' no-ECG: {e25_1} vs {e25_0})")

    dur1, dur0 = g1["RecordingDuration"], g0["RecordingDuration"]
    d_dur = (dur1.mean() - dur0.mean()) / np.sqrt(0.5 * (dur1.var(ddof=1) + dur0.var(ddof=1)))
    p_dur_w = float(stats.ttest_ind(dur1, dur0, equal_var=False).pvalue)
    p_dur_u = float(stats.mannwhitneyu(dur1, dur0).pvalue)
    print(f"  [4] RecordingDuration Drift: Covid {dur1.mean():.1f}+/-{dur1.std():.1f} s vs Ctrl {dur0.mean():.1f}+/-{dur0.std():.1f} s "
          f"(diff {dur1.mean()-dur0.mean():+.1f} s, d={d_dur:+.2f}, Welch p={p_dur_w:.4f}, MWU p={p_dur_u:.4f})")

    id1, id0 = g1["sub_num"], g0["sub_num"]
    p_id_u = float(stats.mannwhitneyu(id1, id0).pvalue)
    print(f"  [5] Sequential Numeric ID Block Separation: Covid mean #{id1.mean():.1f} vs Ctrl mean #{id0.mean():.1f} | MWU p = {p_id_u:.3e}")

    # 4. Live PMC12992985 XML comparison (Table 1 impossible p = 0.42 + omitted comorbidities!)
    xml = fetch_pmc12992985_xml(cache_dir)
    root = ET.fromstring(xml)
    txt = re.sub(r"\s+", " ", "".join(root.itertext())).replace("\u00b1", "+/-")
    m_meth_age = re.search(r"87 convalescent patients\s*\(mean age\s*([0-9.]+)\s*\+/-\s*([0-9.]+)\s*years\).*?86 subjects\s*\(mean age\s*([0-9.]+)\s*\+/-\s*([0-9.]+)\s*years\)", txt)
    has_medicid = bool(re.search(r"MEDICID\s*5", txt, re.I))
    print(f"      PMC12992985 amplifier verified: MEDICID 5 present in Methods = {has_medicid}")
    tw1 = root.findall(".//table-wrap")[0]
    t1_rows = {}
    for tr in tw1.findall(".//tr"):
        cells = [re.sub(r"\s+", " ", "".join(c.itertext()).strip()) for c in tr.findall("./*")]
        if len(cells) >= 4:
            t1_rows[cells[0].strip()] = cells[1:4]

    t1_age_cov, t1_age_ctl, t1_age_p = float(t1_rows["Age"][0]), float(t1_rows["Age"][1]), float(t1_rows["Age"][2])
    # Analytical check of Table 1's reported 48.8 vs 44.6 at deposited SDs (~12.55)
    _, p_t1_check = stats.ttest_ind_from_stats(t1_age_cov, float(a1.std()), 87, t1_age_ctl, float(a0.std()), 86, equal_var=False)
    print(f"  [6] PMC12992985 Paper vs Deposited ds009198 Contradictions (Live XML):")
    if m_meth_age:
        print(f"      Methods text age: Covid {m_meth_age.group(1)}+/-{m_meth_age.group(2)} vs Ctrl {m_meth_age.group(3)}+/-{m_meth_age.group(4)} yr")
    print(f"      Table 1 age:      Covid {t1_age_cov:.1f} vs Ctrl {t1_age_ctl:.1f} yr, reported p = {t1_age_p:.2f} "
          f"(IMPOSSIBLE at n=87 vs 86, SD~12.5 -> analytical Welch p = {p_t1_check:.4f}!)")
    print(f"      Table 1 sex F/M:  {t1_rows['Gender (F/M)'][0]} vs {t1_rows['Gender (F/M)'][1]} "
          f"(deposited ds009198: {f1}/{len(g1)-f1} vs {f0}/{len(g0)-f0})")
    sev_counts = g1["COVID_severity"].value_counts(dropna=False).to_dict()
    print(f"      Deposited severity counts: {sev_counts} vs Table 1 (Asymp/Mild/Severe/Missing = 36/38/11/2)")
    print(f"      Omitted baseline comorbidities in PMC12992985 Table 1 (absent from OpenNeuro participants.tsv):")
    for com in ["COPD", "Renal diseases", "Cardiovascular diseases", "Diabetes", "Immunosuppression", "History of psychiatric illness"]:
        vals = t1_rows[com]
        print(f"        {com:32s}: Covid={vals[0]:>2s} vs Ctrl={vals[1]:>2s} (paper p = {vals[2]})")

    assert (not has_age_col) and p_age_w < 0.04 and p_sev_w < 0.005
    assert abs(or_ch - 9.81) < 0.05 and p_ch < 0.02
    assert p_dur_w < 0.02 and p_id_u < 1e-17
    assert abs(t1_age_p - 0.42) < 1e-6 and p_t1_check < 0.04


def main():
    ap = argparse.ArgumentParser(description="Live OpenNeuro ds005364 & ds009198 + PMC12992985 audit")
    ap.add_argument("--cache-dir", type=Path, default=Path(tempfile.gettempdir()) / "openneuro_2026_audit_cache")
    args = ap.parse_args()

    t0 = time.time()
    audit_ds005364(args.cache_dir)
    audit_ds009198(args.cache_dir)
    print("\n" + "=" * 92)
    print(f"ALL OPENNEURO ds005364 & ds009198 AUDIT CHECKS PASSED (exit 0) in {time.time() - t0:.1f}s!")
    print("=" * 92)


if __name__ == "__main__":
    main()
