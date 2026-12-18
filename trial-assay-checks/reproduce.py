#!/usr/bin/env python3
"""
Three standalone public methodological checks reproduced directly from open
upstream files (zero hardcoded results):

  1. RituxME 6-year follow-up workbook (Fluge et al., PLOS ONE 2024;
     DOI: 10.1371/journal.pone.0307484, S4 Dataset):
     Continuous vs. dichotomized SF-36 PF predicting 18-month daily step change.
  2. DePaul DSQ-SF 2018 Frontiers supplement (Jason & Sunnquist, Front Pediatr 2018;
     DOI: 10.3389/fped.2018.00330, Data Sheet 3) applied to Froehlich et al.
     (Medicina 2021; DOI: 10.3390/medicina57070646; OSF qkrwz, n = 499):
     Quantifies the SPSS '> 0' vs. prose '>= 2' screening discrepancy.
  3. Eldjarn et al. (Nature 2023; DOI: 10.1038/s41586-023-06563-x, ST6 & ST19):
     SomaScan 5412-53 (annotated CD27) Olink correlation and chr3 HRG trans-pQTLs.
"""

import argparse
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

URLS = {
    "rituxme": "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0307484.s004&type=supplementary",
    "dsq_docx": "https://public-pages-files-2025.frontiersin.org/articles/409729/file/data_sheet_3.docx/409729_supplementary-materials_datasheets_3_docx/1",
    "froehlich": "https://osf.io/download/qkrwz/",
    "eldjarn": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06563-x/MediaObjects/41586_2023_6563_MOESM3_ESM.xlsx",
}


def resolve_file(explicit: Path | None, data_dir: Path, names: list[str], url: str, download: bool = True) -> Path | None:
    if explicit is not None:
        if not explicit.exists():
            raise FileNotFoundError(f"Missing file: {explicit}")
        return explicit
    for name in names:
        if (data_dir / name).exists():
            return data_dir / name
    if not download:
        return None
    target = data_dir / names[0]
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {target.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, target.open("wb") as out:
        out.write(resp.read())
    return target


def run_rituxme_check(xlsx_path: Path) -> None:
    cols = ["SF36PF_0", "SF36PF_18", "Stepsmean_0m", "Stepsmean_18m", "Age_inclusion", "Sex", "treatment_group", "Trial", "Center"]
    df = pd.read_excel(xlsx_path, usecols=cols, na_values="!").query("Trial == 1").reset_index(drop=True)
    assert not df.isna().any().any(), "Unexpected missing values in RituxME Trial==1 subset."
    delta = (df["SF36PF_18"] - df["SF36PF_0"]).round(6)
    dy = (df["Stepsmean_18m"] - df["Stepsmean_0m"]).to_numpy(dtype=float)

    print(f"\n[1] RituxME 18-Month Concurrent Step-Change Prediction (n = {len(df)} returnees)")
    encodings = [
        ("Continuous delta SF-36 PF", delta.to_numpy(dtype=float)),
        ("Binary gain (delta >= 10)", delta.ge(10).to_numpy(dtype=float)),
        ("Signed three-level (-1/0/+1, |delta| >= 10)", (np.sign(delta) * delta.abs().ge(10)).to_numpy(dtype=float)),
    ]
    for split in ("treatment_group", "Center"):
        other = "Center" if split == "treatment_group" else "treatment_group"
        fe = pd.get_dummies(df[other], drop_first=True, dtype=float)
        X0 = np.column_stack([np.ones(len(df)), df[["SF36PF_0", "Stepsmean_0m", "Age_inclusion", "Sex"]], fe])

        def cv_sse(X: np.ndarray) -> float:
            r = np.zeros(len(dy))
            for g in df[split].unique():
                m = (df[split] == g).to_numpy()
                r[m] = dy[m] - X[m] @ np.linalg.lstsq(X[~m], dy[~m], rcond=None)[0]
            return float(r @ r)

        base = cv_sse(X0)
        print(f"  Held-out {split}:")
        for label, z in encodings:
            print(f"    {label:<44s} MSE reduction = {100.0 * (1.0 - cv_sse(np.column_stack([X0, z])) / base):6.2f}%")
    print("  Note: Concurrent step-change MSE reduction is not equivalent to randomized trial power.")


def run_dsq_sf_check(docx_path: Path, cohort_csv: Path) -> None:
    with zipfile.ZipFile(docx_path) as zf:
        paras = ["".join(p.itertext()) for p in ET.fromstring(zf.read("word/document.xml")).findall(".//{*}p")]
    prose_hits = sum("frequency and severity ratings >=2" in s for s in paras)
    i0 = next(i for i, s in enumerate(paras) if "COMPUTE Fatigue_22" in s)
    i1 = next(i for i, s in enumerate(paras) if "COMPUTE SF_Canadian" in s)
    spss = "\n".join(paras[i0:i1]).replace(")", "")
    gt0_items = sum(f"dsqsf_{j}f > 0" in spss and f"dsqsf_{j}s > 0" in spss for j in range(1, 15))

    df = pd.read_csv(
        cohort_csv, sep=";", decimal=",", na_values=["999"],
        usecols=lambda c: c in ("SF_Canadian", "SF_SR", "dRolePhy", "dSociFun", "dVitalit") or bool(re.fullmatch(r"DSQ\d+_(?:fre|sev)", c)),
    )
    sr = (df["dRolePhy"].le(50).astype(int) + df["dSociFun"].le(62.5).astype(int) + df["dVitalit"].le(35).astype(int)) >= 2
    assert sr.eq(df["SF_SR"]).all(), "SF-36 substantial-reduction indicator mismatch."

    def screens(j: int) -> tuple[pd.Series, pd.Series, pd.Series]:
        h = {k: df[f"DSQ{k}_fre"].ge(j) & df[f"DSQ{k}_sev"].ge(j) for k in range(1, 15)}
        core = sr & h[1] & (h[2] | h[3]) & h[4] & (h[7] | h[8])
        pain = h[5] | h[6]
        other = sum((h[k] | h[k + 1]).astype(int) for k in (9, 11, 13))
        return core & (pain | (other >= 1)), core & (pain.astype(int) + other >= 2), core & pain & (other >= 1)

    s_syn = screens(1)[0]
    s_prose, s_2019, s_2026 = screens(2)
    rows = [
        ("2018 SPSS syntax (both > 0, 1+ addl. domain)", int(s_syn.sum())),
        ("2018 written prose (both >= 2, 1+ addl. domain)", int(s_prose.sum())),
        ("2019 paper rule (both >= 2, 2+ of 4 addl. domains)", int(s_2019.sum())),
        ("2026 revised prose (both >= 2, pain + 1+ other)", int(s_2026.sum())),
    ]
    n = len(df)
    print(f"\n[2] DePaul DSQ-SF Scoring Audit (Frontiers 2018 Data_Sheet_3.docx + Froehlich n = {n})")
    print(f"    Prose lines requiring 'ratings >=2': {prose_hits} | SPSS items coding '> 0' on F&S: {gt0_items}/14")
    print(f"    2018 SPSS '> 0' syntax matches released SF_Canadian exactly: {bool(s_syn.eq(df['SF_Canadian']).all())}")
    for label, cnt in rows:
        print(f"    {label:<52s} {cnt:3d} / {n} ({100.0 * cnt / n:6.2f}%)")
    print(f"    Pure threshold discrepancy (2018 syntax vs 2018 prose): {rows[0][1] - rows[1][1]} / {n} = {100.0 * (rows[0][1] - rows[1][1]) / n:.2f} pp")


def run_eldjarn_check(xlsx_path: Path) -> None:
    print(f"\n[3] Eldjarn et al. (Nature 2023) SomaScan 5412-53 Specificity Check ({xlsx_path.name})")
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    st6 = next(r for r in wb[next(s for s in wb.sheetnames if s.startswith("ST6_"))].iter_rows(values_only=True) if r and r[0] == "SeqId.5412-53")
    st19 = [r for r in wb[next(s for s in wb.sheetnames if s.startswith("ST19_"))].iter_rows(values_only=True) if r and str(r[1]).startswith("5412_53_")]
    wb.close()
    print(f"    ST6  SeqId.5412-53 ({st6[3]}): Olink Spearman rho = {st6[8]:+.3f} (SMP-norm), {st6[6]:+.3f} (non-SMP)")
    print(f"    ST19 5412_53 pQTLs: {len(st19)} entries | locus = {sorted({r[0] for r in st19})} | class = {sorted({r[20] for r in st19})} | coding = {sorted({str(r[23]) for r in st19 if r[23]})}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce public DSQ-SF syntax, RituxME endpoint, and SomaScan 5412-53 checks.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    ap.add_argument("--rituxme-xlsx", type=Path, default=None)
    ap.add_argument("--dsq-docx", type=Path, default=None)
    ap.add_argument("--froehlich-csv", type=Path, default=None)
    ap.add_argument("--eldjarn-xlsx", type=Path, default=None)
    ap.add_argument("--download-eldjarn", action="store_true", help="Auto-download 144 MB Eldjarn 2023 Nature supplement.")
    args = ap.parse_args()

    run_rituxme_check(resolve_file(args.rituxme_xlsx, args.data_dir, ["pone.0307484.s004.xlsx", "longterm.xlsx"], URLS["rituxme"]))
    run_dsq_sf_check(
        resolve_file(args.dsq_docx, args.data_dir, ["Data_Sheet_3.docx"], URLS["dsq_docx"]),
        resolve_file(args.froehlich_csv, args.data_dir, ["froehlich_2021_dsq.csv", "source_DS.csv"], URLS["froehlich"]),
    )
    eld = resolve_file(args.eldjarn_xlsx, args.data_dir, ["41586_2023_6563_MOESM3_ESM.xlsx", "eld.xlsx"], URLS["eldjarn"], download=args.download_eldjarn)
    if eld is not None:
        run_eldjarn_check(eld)
    else:
        print("\n[3] Eldjarn 2023 check skipped (pass --eldjarn-xlsx or --download-eldjarn for the 144 MB Nature supplement).")


if __name__ == "__main__":
    main()
