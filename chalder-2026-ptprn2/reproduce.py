#!/usr/bin/env python3
"""
Plain-English Audit of Chalder et al. (2026) Saliva Methylation at PTPRN2 (cg19803194)
======================================================================================
Target paper:
  Chalder et al., Journal of Translational Medicine (2026),
  DOI: 10.1186/s12967-026-08162-6 (PMC13251012)
  Public data: NCBI GEO GSE327255 (54 ME/CFS, 21 sedentary controls)

What the paper claimed:
  Saliva DNA methylation at PTPRN2 (probe cg19803194) is ~22 percentage points
  lower in ME/CFS patients than in sedentary controls.

What this script fetches (public files only; streams ~1.3 GB tar in ~1–3 min):
  - GSE327255_series_matrix.txt.gz          (sample metadata, diagnosis, BeadChip slide IDs)
  - GSE327255_MatrixProcessedGEO_beta.csv.gz (released processed beta values)
  - GPL21145_MethylationEPIC_...csv.gz       (Illumina probe manifest for cg19803194)
  - 12967_2026_8162_MOESM1_ESM.docx          (published Table S3 saliva cell fractions)
  - GSE327255_RAW.tar (~1.3 GB, streamed)    (raw scanner .idat.gz files; not saved to disk)

What each step tests:
  STEP 1 — Parse metadata, published cell fractions, EPIC probe bead addresses,
           released beta values, and raw green-channel Illumina IDAT intensities
           (cg19803194 is a Type I Green probe, so both U and M beads are in Grn.idat).
  STEP 2 — Compare unadjusted ME/CFS vs control means in raw IDATs vs released matrix.
  STEP 3 — Inspect BeadChip slide design (only 3/14 slides mix groups) and count
           within-slide case-vs-control rank reversals between raw and released values.
  STEP 4 — Recompute cell-adjusted and fully adjusted (cells + demographics + slide)
           case-control contrasts on both raw and released scales (matching Table S4).
  STEP 5 — Regress the within-sample paired difference (released - raw_scanner) on
           diagnosis, isolating what preprocessing changed independent of biology,
           with leave-one-slide-out sensitivity across all 14 slides.
  STEP 6 — Check within-case partial correlation (raw vs released) to keep continuous
           within-patient ordering distinct from the case-control level shift.

Usage:
  python reproduce.py
  python reproduce.py --data-dir /path/to/cached_geo --raw-tar /path/to/GSE327255_RAW.tar

Privacy & reproducibility:
  No participant identifiers are printed. All numbers are computed directly from
  upstream public NCBI GEO and PMC Open Access files.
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
    """Download a public file once if it is not already present locally."""
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {path.name}...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, path.open("wb") as out:
        out.write(resp.read())
    return path


def parse_series_matrix(path: Path) -> pd.DataFrame:
    """
    Extract sample diagnosis, demographics, green IDAT filename, and BeadChip
    slide barcode (the token 3rd from the end of each IDAT filename) from the
    GEO series matrix file.
    """
    fields: dict[str, list[str]] = {}
    with gzip.open(path, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            tag = row[0]
            if tag == "!Sample_characteristics_ch1":
                key_name = row[1].split(":")[0].lower()
                fields[key_name] = [v.split(": ")[-1] for v in row[1:]]
            elif tag == "!Sample_title":
                fields["key"] = [
                    ("TEM-" if v.startswith("Control") else "EM-") + v.split()[-1]
                    for v in row[1:]
                ]
            elif tag == "!Sample_supplementary_file" and row[1].endswith("Grn.idat.gz"):
                fields["file"] = [v.rsplit("/", 1)[1] for v in row[1:]]
                fields["slide"] = [v.split("_")[-3] for v in row[1:]]

    meta = pd.DataFrame(fields)
    meta["case"] = (meta["subject group"] == "EM").astype(int)
    assert (meta["case"] == meta["key"].str.startswith("EM")).all()
    assert len(meta) == meta["key"].nunique() == meta["file"].nunique() == 75
    assert int(meta["case"].sum()) == 54
    assert meta["slide"].nunique() == 14
    return meta


def parse_cell_fractions(docx_path: Path, meta: pd.DataFrame) -> np.ndarray:
    """
    Read published saliva cell-type fractions (Epi, Fib, IC) from supplement Table S3
    and align them strictly to the GEO sample order.
    Because Epi + Fib + IC = 1, only [Epi, Fib] enter the regression design matrix.
    """
    with zipfile.ZipFile(docx_path) as zf:
        doc = ET.fromstring(zf.read("word/document.xml"))

    for table in doc.findall(".//{*}tbl"):
        rows = [
            ["".join(cell.itertext()) for cell in tr.findall("{*}tc")]
            for tr in table.findall("{*}tr")
        ]
        if rows and rows[0] == ["sample_id", "Group", "Epi", "Fib", "IC"]:
            tab = pd.DataFrame(rows[1:], columns=rows[0]).set_index("sample_id")
            assert tab.index.is_unique and set(tab.index) == set(meta["key"])
            tab = tab.loc[meta["key"]].reset_index(drop=True)
            assert tab["Group"].eq("ME").eq(meta["case"]).all()
            return tab[["Epi", "Fib"]].astype(float).to_numpy()
    raise ValueError("Cell-fraction Table S3 not found in supplement docx.")


def parse_idat_addresses(gz_bytes: bytes, addresses: list[int]) -> list[float]:
    """
    Parse raw Illumina IDAT v3 binary bytes directly (zero external bioinformatics
    dependencies required) to read the mean scanner intensity at specific bead addresses:
      - Header magic 'IDAT', version 3 (uint64), field count k (uint32)
      - Field directory of (field_code: uint16, byte_offset: uint64) entries:
          1000 -> total number of bead types (uint32)
          102  -> Illumina bead address IDs (int32 array)
          104  -> raw mean scanner fluorescence intensities (uint16 array)
    """
    raw_bytes = gzip.decompress(gz_bytes)
    assert raw_bytes[:4] == b"IDAT" and struct.unpack_from("<Q", raw_bytes, 4)[0] == 3
    n_fields = struct.unpack_from("<I", raw_bytes, 12)[0]
    offsets = dict(struct.iter_unpack("<HQ", raw_bytes[16 : 16 + 10 * n_fields]))
    n_beads = struct.unpack_from("<I", raw_bytes, offsets[1000])[0]
    bead_ids = np.frombuffer(raw_bytes, dtype="<i4", count=n_beads, offset=offsets[102])
    intensities = np.frombuffer(raw_bytes, dtype="<u2", count=n_beads, offset=offsets[104])
    return [float(intensities[np.flatnonzero(bead_ids == addr).item()]) for addr in addresses]


def read_raw_idats(
    raw_tar: Path | None, addresses: list[int], expected_files: set[str]
) -> dict[str, list[float]]:
    """
    Read the 75 green-channel .idat.gz files from either a local --raw-tar archive
    or by streaming GSE327255_RAW.tar directly over HTTPS without saving ~1.3 GB to disk.
    """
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
        print(
            "Streaming 150-file GSE327255_RAW.tar (~1.3 GB) from NCBI GEO FTP "
            "(parsing 75 green IDATs for cg19803194)..."
        )
        with requests.get(URLS["raw_tar"], stream=True, timeout=600) as resp:
            resp.raise_for_status()
            resp.raw.decode_content = True
            with tarfile.open(fileobj=resp.raw, mode="r|") as ar:
                for member in ar:
                    key = Path(member.name).name
                    if member.isfile() and key.endswith("Grn.idat.gz"):
                        assert key not in raw
                        raw[key] = parse_idat_addresses(
                            ar.extractfile(member).read(), addresses
                        )
    assert set(raw) == expected_files
    return raw


def fit_hc3_case_1d(G: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """
    Fit OLS y ~ G and compute the HC3 heteroskedasticity-consistent standard error
    and 95% t-interval half-width for column 1 (the ME/CFS case indicator).
    """
    assert np.linalg.matrix_rank(G) == G.shape[1]
    pinv_G = np.linalg.pinv(G)
    beta = pinv_G @ y
    resid = y - G @ beta
    one_minus_h = 1.0 - np.diag(G @ pinv_G)

    # Observations with leverage h_ii == 1 (e.g., singleton slide) have zero weight on column 1
    ok = one_minus_h > 1e-8
    assert np.all(np.abs(pinv_G[1, ~ok]) < 1e-8)

    se = float(np.linalg.norm(pinv_G[1, ok] * resid[ok] / one_minus_h[ok]))
    half_width = float(student_t.ppf(0.975, len(G) - G.shape[1]) * se)
    return float(beta[1]), se, half_width


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "data",
    )
    ap.add_argument(
        "--raw-tar",
        type=Path,
        default=None,
        help="Optional local copy of GSE327255_RAW.tar",
    )
    ap.add_argument(
        "--supp-docx",
        type=Path,
        default=None,
        help="Optional local copy of 12967_2026_8162_MOESM1_ESM.docx",
    )
    args = ap.parse_args()

    # ==========================================================================
    # STEP 1: Fetch public metadata, probe manifest, released betas & raw IDATs
    # ==========================================================================
    series_path = ensure_file(args.data_dir / "GSE327255_series_matrix.txt.gz", URLS["series"])
    beta_path = ensure_file(
        args.data_dir / "GSE327255_MatrixProcessedGEO_beta.csv.gz", URLS["beta"]
    )
    manifest_path = ensure_file(
        args.data_dir / "GPL21145_MethylationEPIC_15073387_v-1-0.csv.gz", URLS["manifest"]
    )
    supp_path = (
        args.supp_docx
        if args.supp_docx is not None
        else ensure_file(args.data_dir / "12967_2026_8162_MOESM1_ESM.docx", URLS["supp_docx"])
    )

    meta = parse_series_matrix(series_path)
    cell = parse_cell_fractions(supp_path, meta)

    # Confirm from the official Illumina manifest that cg19803194 is a Type I Green probe
    # and extract its unmethylated (AddressA) and methylated (AddressB) bead IDs.
    with gzip.open(manifest_path, "rt", errors="replace") as f:
        probe = next(row for row in csv.reader(f) if row and row[0] == SITE)
    assert probe[6] == "I" and probe[8] == "Grn"
    addresses = [int(probe[2]), int(probe[4])]  # unmethylated (A), methylated (B)
    print(f"Probe {SITE} (PTPRN2): Type I Green addresses (U, M) = {addresses}")

    # Extract the single released beta row for cg19803194 from the processed GEO matrix
    with gzip.open(beta_path, "rt") as f:
        keys = next(csv.reader([f.readline()]))[1:]
        row = next(line for line in f if line.split(",", 1)[0].strip('"') == SITE)
        vals = next(csv.reader([row]))[1:]
    assert len(set(keys)) == len(keys) == len(vals) == 75 and set(keys) == set(meta["key"])
    y_rel = meta["key"].map(dict(zip(keys, map(float, vals)))).to_numpy()

    # Compute raw scanner methylation beta with Illumina's standard +100 offset and 0 offset:
    #   beta = M / (M + U + offset)
    raw = read_raw_idats(args.raw_tar, addresses, set(meta["file"]))
    u, m = np.array([raw[fn] for fn in meta["file"]]).T
    b100 = m / (m + u + 100.0)
    b0 = m / (m + u)
    case = meta["case"].to_numpy().astype(bool)

    # ==========================================================================
    # STEP 2: Unadjusted group means — raw scanner intensities vs released GEO
    # ==========================================================================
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

    # ==========================================================================
    # STEP 3: BeadChip slide confounding & within-slide cross-group reversals
    # ==========================================================================
    # Only 3 of 14 slides contain both ME/CFS and control samples. Checking whether
    # individual case-vs-control pairs flip sign on the same slide tests whether any
    # monotone slide-level rescaling could explain the discrepancy.
    print(
        "\n=== 2. BeadChip slide design "
        "(mixed slides only: cases, controls, mean diff pp raw100 / raw0 / released, reversed pairs) ==="
    )
    mixed = []
    for idx in meta.groupby("slide").indices.values():
        a = idx[case[idx]]
        c = idx[~case[idx]]
        if a.size and c.size:
            raw100_pairs = b100[a, None] - b100[c]
            raw0_pairs = b0[a, None] - b0[c]
            rel_pairs = y_rel[a, None] - y_rel[c]
            n_reversed = int((raw100_pairs * rel_pairs < 0).sum())
            mixed.append(
                (
                    len(a),
                    len(c),
                    float(100.0 * raw100_pairs.mean()),
                    float(100.0 * raw0_pairs.mean()),
                    float(100.0 * rel_pairs.mean()),
                    n_reversed,
                    len(a) * len(c),
                )
            )
    assert len(mixed) == 3
    print(f"  Mixed slides: {len(mixed)} of {meta['slide'].nunique()}")
    for r in sorted(mixed, reverse=True):
        print(
            f"    n_ME={r[0]}, n_HC={r[1]} | raw100={r[2]:+6.2f} pp, raw0={r[3]:+6.2f} pp, "
            f"released={r[4]:+6.1f} pp | reversed={r[5]}/{r[6]}"
        )

    # ==========================================================================
    # STEP 4: Covariate-adjusted case-control contrasts (matching Table S4)
    # ==========================================================================
    X_cell = np.column_stack([np.ones(len(meta)), case.astype(float), cell])
    demog = np.column_stack(
        [
            meta["age at time of test"].astype(float),
            meta["sex"].eq("F").astype(float),
            meta["bmi"].astype(float),
        ]
    )
    slides = meta["slide"].to_numpy()
    slide_dummies = pd.get_dummies(slides, drop_first=True, dtype=float).to_numpy()
    X_full = np.column_stack([X_cell, demog, slide_dummies])

    # M-values (log2 methylation odds) replicate the paper's Table S4 regression scale (-2.468)
    raw_mval = np.log2(b100 / (1.0 - b100))
    rel_mval = np.log2(y_rel / (1.0 - y_rel))
    Y = np.column_stack([b100 * 100.0, y_rel * 100.0, raw_mval, rel_mval])
    y_names = ["Raw IDAT (pp)", "Released (pp)", "Raw IDAT (log2 odds)", "Released (log2 odds)"]

    print(
        "\n=== 3. Adjusted case-control contrast "
        "(HC3 95% t-intervals; Table S4 match is log2 odds, pp intervals ours) ==="
    )
    for name, Q in [
        ("Cell-adjusted (Table S4 log2-odds match)", X_cell),
        ("Cells + age + sex + BMI + slide", X_full),
    ]:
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
            print(
                f"    {yn:<22s}: {est[1, j]:+7.3f}  "
                f"95% CI [{est[1, j] - hw[j]:+7.3f}, {est[1, j] + hw[j]:+7.3f}]"
            )

    # ==========================================================================
    # STEP 5: Within-sample paired difference regression (released - raw)
    # ==========================================================================
    # Subtracting each sample's raw beta from its released beta removes true biological
    # methylation and directly measures the group-differential preprocessing shift.
    # Leave-one-slide-out (LOO) checks how sensitive each estimate is to any single slide.
    print(
        "\n=== 4. Within-sample paired difference regression: "
        "100 * (released - raw_scanner) (HC3 95% CI & LOO slide range) ==="
    )

    def build_design(which: str, mask: np.ndarray) -> np.ndarray:
        if which == "group":
            return X_cell[mask, :2]
        if which == "cells":
            return X_cell[mask]
        z = np.column_stack([X_cell, demog])[mask]
        sub_slides = pd.get_dummies(slides[mask], drop_first=True, dtype=float).to_numpy()
        return np.column_stack([z, sub_slides])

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
            paired_pp = 100.0 * (y_rel - b_raw)
            b_shift, se, hw = fit_hc3_case_1d(G, paired_pp)

            # Linearity sanity check: OLS(released - raw) must equal OLS(released) - OLS(raw)
            b_raw_est = fit_hc3_case_1d(G, 100.0 * b_raw)[0]
            b_rel_est = fit_hc3_case_1d(G, 100.0 * y_rel)[0]
            assert np.isclose(b_rel_est - b_raw_est, b_shift)

            loo = [
                fit_hc3_case_1d(build_design(which, slides != s), paired_pp[slides != s])[0]
                for s in unique_slides
            ]
            print(
                f"    {label:<32s}: shift = {b_shift:+6.2f} pp  "
                f"95% CI [{b_shift - hw:+6.2f}, {b_shift + hw:+6.2f}]  "
                f"| LOO slide [{min(loo):+6.2f}, {max(loo):+6.2f}]"
            )

    # ==========================================================================
    # STEP 6: Within-case partial correlation (raw vs released)
    # ==========================================================================
    # Tests whether continuous variation *among ME/CFS patients* was preserved even
    # though the case-vs-control group level shifted by ~22 pp.
    duration = (
        meta.loc[case, "age at time of test"].astype(float)
        - meta.loc[case, "age of disease onset"].astype(float)
    )
    Q_case = np.column_stack([X_full[case], duration])
    T = Y[case, :2]
    e = T - Q_case @ np.linalg.lstsq(Q_case, T, rcond=None)[0]
    print(
        "\n=== 5. Within-case partial correlation "
        "(raw vs released after cells, demographics, duration, slide) ==="
    )
    print(f"  r = {float(np.corrcoef(e.T)[0, 1]):.6f}")


if __name__ == "__main__":
    main()
