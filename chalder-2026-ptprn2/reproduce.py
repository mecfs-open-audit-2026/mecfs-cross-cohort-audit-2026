#!/usr/bin/env python3
"""
Reproduce the raw IDAT vs. released-matrix discrepancy and within-sample paired
difference regression at PTPRN2 (cg19803194) directly from public NCBI GEO files
and the open-access publication supplement:

  Chalder et al. (2026), Journal of Translational Medicine,
  DOI: 10.1186/s12967-026-08162-6 (PMC13251012)
  Public data: NCBI GEO GSE327255 (54 ME/CFS, 21 sedentary controls)

Streams the 150-file GSE327255_RAW.tar archive (~1.3 GB) from NCBI GEO FTP and
parses the 75 green-channel .idat.gz files without saving the tar to disk (or
reads a local --raw-tar if supplied).

Usage:
  python reproduce.py
  python reproduce.py --data-dir /path/to/cached_geo --raw-tar /path/to/GSE327255_RAW.tar
"""

import argparse
import csv
import gzip
import struct
import tarfile
import urllib.request
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import t as student_t

SITE = "cg19803194"
URLS = {
    "series": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327255/matrix/GSE327255_series_matrix.txt.gz",
    "beta": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327255/suppl/GSE327255_MatrixProcessedGEO_beta.csv.gz",
    "manifest": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL21nnn/GPL21145/suppl/GPL21145_MethylationEPIC_15073387_v-1-0.csv.gz",
    "supp_docx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13251012.1/12967_2026_8162_MOESM1_ESM.docx",
    "raw_tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327255/suppl/GSE327255_RAW.tar",
}


def ensure_file(path: Path, url: str) -> Path:
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {path.name}...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, path.open("wb") as out:
        out.write(resp.read())
    return path


def parse_series_matrix(path: Path) -> pd.DataFrame:
    d: dict[str, list[str]] = {}
    with gzip.open(path, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!Sample_characteristics_ch1":
                d[row[1].split(":")[0].lower()] = [v.split(": ")[-1] for v in row[1:]]
            elif row[0] == "!Sample_title":
                d["key"] = [("TEM-" if v.startswith("Control") else "EM-") + v.split()[-1] for v in row[1:]]
            elif row[0] == "!Sample_supplementary_file" and row[1].endswith("Grn.idat.gz"):
                d["file"] = [v.rsplit("/", 1)[1] for v in row[1:]]
                d["slide"] = [v.split("_")[-3] for v in row[1:]]
    q = pd.DataFrame(d)
    q["case"] = (q["subject group"] == "EM").astype(int)
    assert (q["case"] == q["key"].str.startswith("EM")).all()
    assert len(q) == q["key"].nunique() == q["file"].nunique() == 75 and int(q["case"].sum()) == 54
    assert q["slide"].nunique() == 14
    return q


def parse_cell_fractions(docx_path: Path, meta: pd.DataFrame) -> np.ndarray:
    with zipfile.ZipFile(docx_path) as zf:
        doc = ET.fromstring(zf.read("word/document.xml"))
    for table in doc.findall(".//{*}tbl"):
        rows = [["".join(c.itertext()) for c in r.findall("{*}tc")] for r in table.findall("{*}tr")]
        if rows and rows[0] == ["sample_id", "Group", "Epi", "Fib", "IC"]:
            tab = pd.DataFrame(rows[1:], columns=rows[0]).set_index("sample_id")
            assert tab.index.is_unique and set(tab.index) == set(meta["key"])
            tab = tab.loc[meta["key"]].reset_index(drop=True)
            assert tab["Group"].eq("ME").eq(meta["case"]).all()
            return tab[["Epi", "Fib"]].astype(float).to_numpy()
    raise ValueError("Cell-fraction Table S3 not found in supplement docx.")


def parse_idat_addresses(gz_bytes: bytes, addresses: list[int]) -> list[float]:
    b = gzip.decompress(gz_bytes)
    assert b[:4] == b"IDAT" and struct.unpack_from("<Q", b, 4)[0] == 3
    k = struct.unpack_from("<I", b, 12)[0]
    offsets = dict(struct.iter_unpack("<HQ", b[16 : 16 + 10 * k]))
    n = struct.unpack_from("<I", b, offsets[1000])[0]
    ids = np.frombuffer(b, dtype="<i4", count=n, offset=offsets[102])
    sig = np.frombuffer(b, dtype="<u2", count=n, offset=offsets[104])
    return [float(sig[np.flatnonzero(ids == a).item()]) for a in addresses]


def read_raw_idats(raw_tar: Path | None, addresses: list[int], expected_files: set[str]) -> dict[str, list[float]]:
    raw: dict[str, list[float]] = {}
    if raw_tar is not None:
        print(f"Reading 75 green IDATs from local archive {raw_tar}...")
        with tarfile.open(raw_tar, mode="r:*") as ar:
            for member in ar:
                key = Path(member.name).name
                if member.isfile() and key.endswith("Grn.idat.gz"):
                    assert key not in raw
                    raw[key] = parse_idat_addresses(ar.extractfile(member).read(), addresses)
    else:
        print("Streaming 150-file GSE327255_RAW.tar (~1.3 GB) from NCBI GEO FTP (parsing 75 green IDATs for cg19803194)...")
        with requests.get(URLS["raw_tar"], stream=True, timeout=600) as resp:
            resp.raise_for_status()
            resp.raw.decode_content = True
            with tarfile.open(fileobj=resp.raw, mode="r|") as ar:
                for member in ar:
                    key = Path(member.name).name
                    if member.isfile() and key.endswith("Grn.idat.gz"):
                        assert key not in raw
                        raw[key] = parse_idat_addresses(ar.extractfile(member).read(), addresses)
    assert set(raw) == expected_files
    return raw


def fit_hc3_case_1d(G: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    assert np.linalg.matrix_rank(G) == G.shape[1]
    A = np.linalg.pinv(G)
    beta = A @ y
    resid = y - G @ beta
    one_minus_h = 1.0 - np.diag(G @ A)
    ok = one_minus_h > 1e-8
    assert np.all(np.abs(A[1, ~ok]) < 1e-8)
    se = float(np.linalg.norm(A[1, ok] * resid[ok] / one_minus_h[ok]))
    hw = float(student_t.ppf(0.975, len(G) - G.shape[1]) * se)
    return float(beta[1]), se, hw


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    ap.add_argument("--raw-tar", type=Path, default=None, help="Optional local copy of GSE327255_RAW.tar")
    ap.add_argument("--supp-docx", type=Path, default=None, help="Optional local copy of 12967_2026_8162_MOESM1_ESM.docx")
    args = ap.parse_args()

    series_path = ensure_file(args.data_dir / "GSE327255_series_matrix.txt.gz", URLS["series"])
    beta_path = ensure_file(args.data_dir / "GSE327255_MatrixProcessedGEO_beta.csv.gz", URLS["beta"])
    manifest_path = ensure_file(args.data_dir / "GPL21145_MethylationEPIC_15073387_v-1-0.csv.gz", URLS["manifest"])
    supp_path = args.supp_docx if args.supp_docx is not None else ensure_file(
        args.data_dir / "12967_2026_8162_MOESM1_ESM.docx", URLS["supp_docx"]
    )

    meta = parse_series_matrix(series_path)
    cell = parse_cell_fractions(supp_path, meta)

    with gzip.open(manifest_path, "rt", errors="replace") as f:
        probe = next(row for row in csv.reader(f) if row and row[0] == SITE)
    assert probe[6] == "I" and probe[8] == "Grn"
    addresses = [int(probe[2]), int(probe[4])]  # unmethylated (A), methylated (B)
    print(f"Probe {SITE} (PTPRN2): Type I Green addresses (U, M) = {addresses}")

    with gzip.open(beta_path, "rt") as f:
        keys = next(csv.reader([f.readline()]))[1:]
        row = next(line for line in f if line.split(",", 1)[0].strip('"') == SITE)
        vals = next(csv.reader([row]))[1:]
    assert len(set(keys)) == len(keys) == len(vals) == 75 and set(keys) == set(meta["key"])
    y_rel = meta["key"].map(dict(zip(keys, map(float, vals)))).to_numpy()

    raw = read_raw_idats(args.raw_tar, addresses, set(meta["file"]))
    u, m = np.array([raw[fn] for fn in meta["file"]]).T
    b100 = m / (m + u + 100.0)
    b0 = m / (m + u)
    case = meta["case"].to_numpy().astype(bool)

    print("\n=== 1. Unadjusted group means at cg19803194 (percentage points) ===")
    for label, v, dec in [
        ("Raw IDAT beta (offset=100)", b100, 2),
        ("Raw IDAT beta (offset=0)", b0, 2),
        ("Released GEO matrix", y_rel, 1),
    ]:
        a, c = float(v[case].mean() * 100.0), float(v[~case].mean() * 100.0)
        diff = a - c
        if dec == 1:
            print(f"  {label:<28s}: ME/CFS = {a:6.1f}% | Controls = {c:6.1f}% | diff = {diff:+6.1f} pp")
        else:
            print(f"  {label:<28s}: ME/CFS = {a:6.2f}% | Controls = {c:6.2f}% | diff = {diff:+6.2f} pp")

    print("\n=== 2. BeadChip slide design (mixed slides only: cases, controls, mean diff pp raw100 / raw0 / released, reversed pairs) ===")
    mixed = []
    for idx in meta.groupby("slide").indices.values():
        a = idx[case[idx]]
        c = idx[~case[idx]]
        if a.size and c.size:
            delta = lambda v: v[a, None] - v[c]
            mixed.append((
                len(a),
                len(c),
                float(100.0 * delta(b100).mean()),
                float(100.0 * delta(b0).mean()),
                float(100.0 * delta(y_rel).mean()),
                int((delta(b100) * delta(y_rel) < 0).sum()),
                len(a) * len(c),
            ))
    assert len(mixed) == 3
    print(f"  Mixed slides: {len(mixed)} of {meta['slide'].nunique()}")
    for r in sorted(mixed, reverse=True):
        print(
            f"    n_ME={r[0]}, n_HC={r[1]} | raw100={r[2]:+6.2f} pp, raw0={r[3]:+6.2f} pp, "
            f"released={r[4]:+6.1f} pp | reversed={r[5]}/{r[6]}"
        )

    X_cell = np.column_stack([np.ones(len(meta)), case.astype(float), cell])
    demog = np.column_stack([
        meta["age at time of test"].astype(float),
        meta["sex"].eq("F").astype(float),
        meta["bmi"].astype(float),
    ])
    slides = meta["slide"].to_numpy()
    slide_dummies = pd.get_dummies(slides, drop_first=True, dtype=float).to_numpy()
    X_full = np.column_stack([X_cell, demog, slide_dummies])
    logit2 = lambda v: np.log2(v / (1.0 - v))
    Y = np.column_stack([b100 * 100.0, y_rel * 100.0, logit2(b100), logit2(y_rel)])
    y_names = ["Raw IDAT (pp)", "Released (pp)", "Raw IDAT (log2 odds)", "Released (log2 odds)"]

    print("\n=== 3. Adjusted case-control contrast (HC3 95% t-intervals; Table S4 match is log2 odds, pp intervals ours) ===")
    for name, Q in [("Cell-adjusted (Table S4 log2-odds match)", X_cell), ("Cells + age + sex + BMI + slide", X_full)]:
        assert np.linalg.matrix_rank(Q) == Q.shape[1]
        A = np.linalg.pinv(Q)
        est = A @ Y
        resid = Y - Q @ est
        one_minus_h = 1.0 - np.diag(Q @ A)
        ok = one_minus_h > 1e-8
        assert np.all(np.abs(A[1, ~ok]) < 1e-8)
        se = np.linalg.norm(resid[ok] * ((A[1, ok] / one_minus_h[ok])[:, None]), axis=0)
        hw = student_t.ppf(0.975, len(Y) - Q.shape[1]) * se
        print(f"  -- {name} --")
        for j, yn in enumerate(y_names):
            print(f"    {yn:<22s}: {est[1, j]:+7.3f}  95% CI [{est[1, j] - hw[j]:+7.3f}, {est[1, j] + hw[j]:+7.3f}]")

    print("\n=== 4. Within-sample paired difference regression: 100 * (released - raw_scanner) (HC3 95% CI & LOO slide range) ===")
    def build_design(which: str, mask: np.ndarray) -> np.ndarray:
        if which == "group":
            return X_cell[mask, :2]
        if which == "cells":
            return X_cell[mask]
        z = np.column_stack([X_cell, demog])[mask]
        return np.column_stack([z, pd.get_dummies(slides[mask], drop_first=True, dtype=float).to_numpy()])

    all_mask = np.ones(len(meta), dtype=bool)
    unique_slides = np.unique(slides)
    for offset, b_raw in [(100, b100), (0, b0)]:
        print(f"  -- Raw scanner offset = {offset} --")
        for which, label in [
            ("group", "Diagnosis only"),
            ("cells", "Diagnosis + Table S3 cells"),
            ("full", "Cells + age + sex + BMI + slide"),
        ]:
            G = build_design(which, all_mask)
            b_shift, se, hw = fit_hc3_case_1d(G, 100.0 * (y_rel - b_raw))
            b_raw_est = fit_hc3_case_1d(G, 100.0 * b_raw)[0]
            b_rel_est = fit_hc3_case_1d(G, 100.0 * y_rel)[0]
            assert np.isclose(b_rel_est - b_raw_est, b_shift)
            loo = [
                fit_hc3_case_1d(build_design(which, slides != s), 100.0 * (y_rel - b_raw)[slides != s])[0]
                for s in unique_slides
            ]
            print(
                f"    {label:<32s}: shift = {b_shift:+6.2f} pp  95% CI [{b_shift - hw:+6.2f}, {b_shift + hw:+6.2f}]  "
                f"| LOO slide [{min(loo):+6.2f}, {max(loo):+6.2f}]"
            )

    duration = meta.loc[case, "age at time of test"].astype(float) - meta.loc[case, "age of disease onset"].astype(float)
    Q_case = np.column_stack([X_full[case], duration])
    T = Y[case, :2]
    e = T - Q_case @ np.linalg.lstsq(Q_case, T, rcond=None)[0]
    print("\n=== 5. Within-case partial correlation (raw vs released after cells, demographics, duration, slide) ===")
    print(f"  r = {float(np.corrcoef(e.T)[0, 1]):.6f}")


if __name__ == "__main__":
    main()
