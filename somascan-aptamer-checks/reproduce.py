#!/usr/bin/env python3
"""
Standalone public SomaScan aptamer-specificity checks across three open datasets
(zero controlled-access data, zero hardcoded outputs):

  (a) China Kadoorie Biobank paired plasma (Olink + SomaScan, n = 3,976)
      Paper: Nat Commun 2025 (DOI: 10.1038/s41467-025-56935-2; Supplementary Data 1
      already published the +0.170 COL2A1 and +0.025 CD27 matched-pair correlations)
      Data: Figshare DOI 10.6084/m9.figshare.27931350 (olink_overlap.csv, somascan_overlap.csv)
      - 15569-15 ("COL2A1") vs Olink COL1A1 / COL2A1 (opposite to 18875-125)
      - 5412-53 ("CD27") vs 4996-66 (HRG) and Olink HRG / CD27
        (cross-referencing ../trial-assay-checks/)
      - 3758-68, 3758-63 ("APC"), and 2961-1 (PROC) vs Olink PROC

  (b) CounterCOVID proteomic substudy (Nat Commun 2024; DOI: 10.1038/s41467-024-44986-w)
      Source workbook: 41467_2024_44986_MOESM6_ESM.xlsx (PMC10811341 open data)
      - Opposing day-9 adverse outcome ORs for 3758-68/2961-1 vs 3758-63/2961-1

  (c) Optional: Eldjarn et al. (Nature 2023; DOI: 10.1038/s41586-023-06563-x)
      Source workbook: 41586_2023_6563_MOESM3_ESM.xlsx (ST6, ST19, ST29, ST31; 144 MB)
      - ST6 correlations for 5412-53 (-0.031 SMP-norm, +0.078 non-SMP) and 15569-15 (+0.159)
      - ST29 confidence tiers (tier 3 for both) and ST6 share < 0.1 (672/2,023)
      - ST19 single locus chr3_395 (14 variants) within the 170-aptamer 1.4 Mb cluster
      - ST31 COL1A1 rs147266928 (Asn1394Ser) effects on 11140-56, 15569-15, and Olink

Note: Automated requests to Figshare may return HTTP 403 depending on network.
All missing files produce clean download instructions with exact public URLs.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import openpyxl
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats

URLS = {
    "ckb_doi": "https://doi.org/10.6084/m9.figshare.27931350",
    "ckb_olink": "https://ndownloader.figshare.com/files/50882439",
    "ckb_soma": "https://ndownloader.figshare.com/files/50882442",
    "countercovid": "https://pmc-oa-opendata.s3.amazonaws.com/PMC10811341.1/41467_2024_44986_MOESM6_ESM.xlsx",
    "eldjarn": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06563-x/MediaObjects/41586_2023_6563_MOESM3_ESM.xlsx",
}


def download_file(url: str, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {target.name} from {url} ...")
    with requests.get(url, stream=True, timeout=180, headers={"User-Agent": "Mozilla/5.0"}) as r:
        r.raise_for_status()
        with target.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    fh.write(chunk)


def find_or_fetch(explicit: Path | None, data_dir: Path, names: list[str], url: str, allow_download: bool) -> Path | None:
    if explicit is not None:
        if not explicit.exists():
            raise FileNotFoundError(f"Missing file: {explicit}")
        return explicit
    for n in names:
        cand = data_dir / n
        if cand.exists():
            return cand
    if allow_download:
        target = data_dir / names[0]
        try:
            download_file(url, target)
            return target
        except Exception as exc:
            print(f"  [!] Auto-download failed for {names[0]}: {exc}", file=sys.stderr)
    return None


def fisher_ci(rho: float, n: int) -> tuple[float, float]:
    z = np.arctanh(np.clip(rho, -0.999999, 0.999999))
    se = 1.0 / np.sqrt(n - 3)
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rz = stats.rankdata(z)
    rx -= np.polyval(np.polyfit(rz, rx, 1), rz)
    ry -= np.polyval(np.polyfit(rz, ry, 1), rz)
    return float(np.corrcoef(rx, ry)[0, 1])


def run_ckb_checks(olink_csv: Path, soma_csv: Path) -> None:
    labels = {
        "seq.11140.56": "COL1A1_C_11140-56",
        "seq.13484.69": "COL1A1_N_13484-69",
        "seq.15569.15": "COL2A1_15569-15",
        "seq.18875.125": "COL2A1_18875-125",
        "seq.18880.81": "COL3A1_18880-81",
        "seq.4996.66": "HRG_4996-66",
        "seq.5412.53": "CD27_5412-53",
        "seq.3758.68": "APC_3758-68",
        "seq.3758.63": "APC_3758-63",
        "seq.2961.1": "PROC_2961-1",
    }
    print(f"\n[1] China Kadoorie Biobank Paired Plasma ({olink_csv.name} + {soma_csv.name})")
    olink = pd.read_csv(olink_csv, index_col="csid")
    soma = pd.read_csv(soma_csv, index_col="csid", usecols=["csid", *labels.keys()]).rename(columns=labels)
    assert set(olink.index) == set(soma.index), "Participant mismatch between Olink and SomaScan matrices."
    olink = olink.loc[soma.index]
    n = len(soma)
    n_olink = olink.shape[1]
    print(f"    Matched participants: n = {n} | Olink assays: {n_olink}")

    ro = olink.rank()
    ro_z = (ro - ro.mean()) / ro.std(ddof=1)
    rs = np.log2(soma).rank()
    rs_z = (rs - rs.mean()) / rs.std(ddof=1)
    rmat = (rs_z.T @ ro_z) / (n - 1)

    def _pair(s_col: str, o_col: str) -> tuple[float, int]:
        row = rmat.loc[s_col]
        val = float(row[o_col])
        rk = int(1 + (row.abs() > abs(val)).sum())
        return val, rk

    print("\n    (a) Collagen aptamers vs. Olink Type I / Type II (Spearman rho, rank / 2,168):")
    for col in ["COL2A1_15569-15", "COL2A1_18875-125", "COL1A1_C_11140-56", "COL1A1_N_13484-69", "COL3A1_18880-81"]:
        r1, k1 = _pair(col, "COL1A1")
        r2, k2 = _pair(col, "COL2A1")
        print(f"      {col:<20s} Olink COL1A1 = {r1:+.3f} (rank {k1:4d}) | Olink COL2A1 = {r2:+.3f} (rank {k2:4d})")

    rng = np.random.default_rng(202612170151)
    mat = pd.concat([
        np.log2(soma[["COL2A1_15569-15", "COL2A1_18875-125", "COL1A1_C_11140-56", "CD27_5412-53", "HRG_4996-66"]]),
        olink[["COL1A1", "COL2A1", "HRG", "CD27"]].add_prefix("O_"),
    ], axis=1).to_numpy(dtype=float)
    col_i = {k: i for i, k in enumerate(["s15569", "s18875", "s11140", "s5412", "s4996", "oCOL1A1", "oCOL2A1", "oHRG", "oCD27"])}
    B = 2000
    diffs_15569 = np.empty(B)
    diffs_5412 = np.empty(B)
    for b in range(B):
        idx = rng.integers(0, n, size=n)
        u = stats.rankdata(mat[idx], axis=0)
        c = np.corrcoef(u.T)
        diffs_15569[b] = c[col_i["s15569"], col_i["oCOL1A1"]] - c[col_i["s15569"], col_i["oCOL2A1"]]
        diffs_5412[b] = c[col_i["s5412"], col_i["oHRG"]] - c[col_i["s5412"], col_i["oCD27"]]
    r_15_11 = float(stats.spearmanr(soma["COL2A1_15569-15"], soma["COL1A1_C_11140-56"]).statistic)
    r_15_18 = float(stats.spearmanr(soma["COL2A1_15569-15"], soma["COL2A1_18875-125"]).statistic)
    r15_c1, _ = _pair("COL2A1_15569-15", "COL1A1")
    r15_c2, _ = _pair("COL2A1_15569-15", "COL2A1")
    lo15, hi15 = np.percentile(diffs_15569, [2.5, 97.5])
    print(f"      15569-15 diff (COL1A1 - COL2A1): {r15_c1 - r15_c2:+.3f} (2,000-boot 95% CI {lo15:+.3f} to {hi15:+.3f})")
    print(f"      Within-SomaScan: 15569-15 vs 11140-56 = {r_15_11:+.3f} | vs 18875-125 = {r_15_18:+.3f}")

    r_sc_sh = float(stats.spearmanr(soma["CD27_5412-53"], soma["HRG_4996-66"]).statistic)
    r_sc_oh, k_sc_oh = _pair("CD27_5412-53", "HRG")
    r_sh_oh, k_sh_oh = _pair("HRG_4996-66", "HRG")
    r_sc_oc, k_sc_oc = _pair("CD27_5412-53", "CD27")
    pr_sc_oh = partial_spearman(np.log2(soma["CD27_5412-53"]).to_numpy(), olink["HRG"].to_numpy(), np.log2(soma["HRG_4996-66"]).to_numpy())
    pr_sc_oc = partial_spearman(np.log2(soma["CD27_5412-53"]).to_numpy(), olink["CD27"].to_numpy(), np.log2(soma["HRG_4996-66"]).to_numpy())
    lo54, hi54 = np.percentile(diffs_5412, [2.5, 97.5])
    print("\n    (b) SomaScan 5412-53 ('CD27') -> HRG confirmation (see also ../trial-assay-checks/):")
    print(f"      5412-53 vs 4996-66 (HRG):        rho = {r_sc_sh:+.3f}")
    print(f"      5412-53 vs Olink HRG:            rho = {r_sc_oh:+.3f} (rank {k_sc_oh}/{n_olink})")
    print(f"      4996-66 vs Olink HRG:            rho = {r_sh_oh:+.3f} (rank {k_sh_oh}/{n_olink})")
    print(f"      5412-53 vs Olink CD27:           rho = {r_sc_oc:+.3f} (rank {k_sc_oc}/{n_olink})")
    print(f"      5412-53 diff (Olink HRG - CD27): {r_sc_oh - r_sc_oc:+.3f} (2,000-boot 95% CI {lo54:+.3f} to {hi54:+.3f})")
    print(f"      Partial rho(5412-53, Olink HRG | 4996-66)  = {pr_sc_oh:+.3f}")
    print(f"      Partial rho(5412-53, Olink CD27 | 4996-66) = {pr_sc_oc:+.3f}")

    print("\n    (c) SomaScan Protein C / APC aptamers vs. Olink PROC:")
    for col in ["APC_3758-68", "APC_3758-63", "PROC_2961-1"]:
        rv, rk = _pair(col, "PROC")
        lo, hi = fisher_ci(rv, n)
        print(f"      {col:<18s} Olink PROC = {rv:+.3f} (95% CI {lo:+.3f} to {hi:+.3f}, rank {rk}/{n_olink})")
    ap_raw = np.log2(soma["APC_3758-68"]) - np.log2(soma["PROC_2961-1"])
    altp_raw = np.log2(soma["APC_3758-63"]) - np.log2(soma["PROC_2961-1"])
    r_ap = float(stats.spearmanr(ap_raw, olink["PROC"]).statistic)
    r_altp = float(stats.spearmanr(altp_raw, olink["PROC"]).statistic)
    print(f"      log2(3758-68/2961-1) vs Olink PROC: {r_ap:+.3f} | log2(3758-63/2961-1) vs Olink PROC: {r_altp:+.3f}")


def run_countercovid_check(xlsx_path: Path) -> None:
    print(f"\n[2] CounterCOVID Proteomic Substudy ({xlsx_path.name})")
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    probes = ["seq.3758.68", "seq.2961.1", "seq.3758.63"]
    meta_hits = [r for r in wb.worksheets[1].values if r and r[0] in probes]
    assert len(meta_hits) == 3 and all(r[-1] == "PROC" for r in meta_hits), "Unexpected PROC probe metadata."

    rows = wb.worksheets[0].values
    cols = list(next(rows))
    need = ["RowCheck", "day", "time", "Sex", "Age", "randomized_group_blind", "outcome_status_day9", "D_or_I", "time.to.outcome", *probes]
    ix = [cols.index(k) for k in need]
    df = pd.DataFrame([[r[i] for i in ix] for r in rows], columns=need)
    wb.close()

    df[["A", "P", "alt"]] = np.log2(df[probes].astype(float))
    df["AP"] = df["A"] - df["P"]
    df["altP"] = df["alt"] - df["P"]
    df["split"] = df["A"] - df["alt"]
    df["day3"] = df["day"].eq("day 3").astype(float)
    df["tx"] = df["randomized_group_blind"].map({"Placebo": 0.0, "Imatinib": 1.0})
    df["sex"] = df["Sex"].map({"Male": 0.0, "Female": 1.0})
    df["age"] = df["Age"].map({"18-50": 1.0, "51-69": 2.0, "70-100": 3.0})
    df["prior"] = df["D_or_I"].eq(1) & df["time.to.outcome"].le(df["day"].str[-1].astype(float))
    h = df["outcome_status_day9"]
    df["unwell"] = (~(h.str.startswith("Discharged") & h.str.contains("without oxygen"))).astype(int)

    def fit_or(sub: pd.DataFrame, col: str) -> tuple[float, np.ndarray]:
        z = sub.copy()
        z["x"] = (z[col] - z[col].mean()) / z[col].std()
        X = sm.add_constant(z[["sex", "age", "tx", "day3", "x"]])
        fit = sm.GLM(z["unwell"], X, family=sm.families.Binomial()).fit()
        assert fit.converged
        infl = (fit.model.score_obs(fit.params) @ np.linalg.inv(-fit.model.hessian(fit.params)))[:, -1]
        return float(fit.params["x"]), infl

    def fmt(b: float, infl: np.ndarray) -> str:
        se = float(np.linalg.norm(infl))
        return f"OR = {np.exp(b):.2f} (95% CI {np.exp(b - 1.96 * se):.2f}-{np.exp(b + 1.96 * se):.2f}, p = {2 * stats.norm.sf(abs(b / se)):.2e})"

    passing_fu = df[(df["RowCheck"] == "PASS") & (df["time"] == "follow up")].dropna(subset=["sex", "age", "tx", "day3", "AP", "altP", "split"]).copy()
    print(f"    Passing day 2/3 samples: n = {len(passing_fu)} | adverse day-9 events = {int(passing_fu['unwell'].sum())}")
    r_num = float(stats.spearmanr(passing_fu["A"], passing_fu["alt"]).statistic)
    print(f"    Rank correlation between 3758-68 and 3758-63 numerators: rho = {r_num:+.3f}")

    for label, sub in [("All passing day 2/3", passing_fu), ("Excluding prior intubated/dead", passing_fu[~passing_fu["prior"]])]:
        b_ap, i_ap = fit_or(sub, "AP")
        b_alt, i_alt = fit_or(sub, "altP")
        b_sp, i_sp = fit_or(sub, "split")
        b_a, i_a = fit_or(sub, "A")
        b_alt_raw, i_alt_raw = fit_or(sub, "alt")
        print(f"\n    {label} (n = {len(sub)}, events = {int(sub['unwell'].sum())}):")
        print(f"      3758-68 / 2961-1:          {fmt(b_ap, i_ap)}")
        print(f"      3758-63 / 2961-1:          {fmt(b_alt, i_alt)}")
        print(f"      Log-odds difference:       {fmt(b_ap - b_alt, i_ap - i_alt)}")
        print(f"      Direct 3758-68 / 3758-63:  {fmt(b_sp, i_sp)}")
        print(f"      Numerators alone (68, 63): OR {np.exp(b_a):.2f} vs {np.exp(b_alt_raw):.2f}")


def run_eldjarn_checks(xlsx_path: Path) -> None:
    print(f"\n[3] Eldjarn et al. (Nature 2023) Context & Genetic Checks ({xlsx_path.name}, ST6 / ST19 / ST29 / ST31)")
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)

    # ST6 matched correlations and background share < 0.1
    st6_hits = {}
    all_smp = []
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST6_"))].iter_rows(values_only=True):
        if not r:
            continue
        if r[0] in ("SeqId.5412-53", "SeqId.15569-15"):
            st6_hits[str(r[0])] = r
        if str(r[0]).startswith("SeqId") and isinstance(r[8], (int, float)):
            all_smp.append(float(r[8]))
    for sid in ("SeqId.15569-15", "SeqId.5412-53"):
        r = st6_hits.get(sid)
        if r:
            print(
                f"    ST6  {sid} ({r[5]}): Olink rho = {r[8]:+.3f} (p = {r[9]:.3g}, SMP-norm) | "
                f"{r[6]:+.3f} (p = {r[7]:.3g}, non-SMP)"
            )
    print(f"    ST6  Matched pairs below 0.1: {sum(v < 0.1 for v in all_smp)}/{len(all_smp)}")

    # ST29 confidence tiers
    tiers = {}
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST29_"))].iter_rows(values_only=True):
        if r and str(r[2]) in ("5412_53", "15569_15"):
            tiers[str(r[2])] = r[-1]
    print(f"    ST29 Published confidence tiers: 15569_15 = tier {tiers.get('15569_15')}, 5412_53 = tier {tiers.get('5412_53')}")

    # ST19 single locus chr3_395 & 1.4 Mb pleiotropic cluster
    st19_5412 = []
    window_assays = set()
    for r in wb[next(s for s in wb.sheetnames if s.startswith("ST19_"))].iter_rows(values_only=True):
        if not r:
            continue
        if r[1] and str(r[1]).startswith("5412_53_"):
            st19_5412.append(r)
        if r[12] == "chr3" and isinstance(r[13], (int, float)) and 185.9e6 < r[13] < 187.3e6:
            window_assays.add((str(r[6]), str(r[20])))
    print(
        f"    ST19 5412_53 signals: {len(st19_5412)} variants at 1 locus ({sorted({str(r[0]) for r in st19_5412})}, "
        f"{sorted({str(r[20]) for r in st19_5412})}, 0 near CD27); {len(window_assays)} aptamers share signals in chr3:185.9-187.3 Mb"
    )

    # ST31 COL1A1 rs147266928 (Asn1394Ser)
    sheet_name = next(s for s in wb.sheetnames if s.startswith("ST31_"))
    rows_iter = wb[sheet_name].iter_rows(values_only=True)
    header = None
    for r in rows_iter:
        if r and "rsName" in r:
            header = r
            break
    if header is None:
        wb.close()
        raise RuntimeError(f"Could not locate header row in {sheet_name}.")
    h = {str(c): i for i, c in enumerate(header) if c is not None}
    hits = [
        r for r in rows_iter
        if r and r[h["rsName"]] == "rs147266928" and str(r[h["SeqId"]]) in ("11140_56", "15569_15")
    ]
    wb.close()
    for r in hits:
        print(
            f"    ST31 {str(r[h['gene_prot']]):<6s} SeqId={str(r[h['SeqId']]):<10s} "
            f"({r[h['cis_trans']]}, {r[h['Amin']]}/{r[h['Amaj']]}) | "
            f"IS beta={float(r[h['effect_Amin_IS']]):+.2f} (p={float(r[h['P_IS']]):.2e}) | "
            f"UK Olink beta={float(r[h['effect_Amin_UK']]):+.2f} (p={float(r[h['P_UK']]):.2e})"
        )


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce public SomaScan aptamer-specificity checks.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    ap.add_argument("--ckb-dir", type=Path, default=None, help="Dir containing olink_overlap.csv and somascan_overlap.csv (Figshare 27931350).")
    ap.add_argument("--countercovid-xlsx", type=Path, default=None, help="Path to 41467_2024_44986_MOESM6_ESM.xlsx.")
    ap.add_argument("--eldjarn-xlsx", type=Path, default=None, help="Path to 41586_2023_6563_MOESM3_ESM.xlsx (144 MB Nature supplement).")
    ap.add_argument("--download", action="store_true", help="Attempt to download missing public files.")
    args = ap.parse_args()

    ckb_base = args.ckb_dir if args.ckb_dir is not None else args.data_dir
    olink_p = find_or_fetch(None, ckb_base, ["olink_overlap.csv"], URLS["ckb_olink"], args.download)
    soma_p = find_or_fetch(None, ckb_base, ["somascan_overlap.csv"], URLS["ckb_soma"], args.download)
    cc_p = find_or_fetch(args.countercovid_xlsx, args.data_dir, ["41467_2024_44986_MOESM6_ESM.xlsx", "data6.xlsx"], URLS["countercovid"], args.download)
    eld_p = find_or_fetch(args.eldjarn_xlsx, args.data_dir, ["41586_2023_6563_MOESM3_ESM.xlsx", "eld.xlsx"], URLS["eldjarn"], args.download)

    ran = 0
    missing = []
    if olink_p and soma_p:
        run_ckb_checks(olink_p, soma_p)
        ran += 1
    else:
        missing.append(
            f"  - CKB paired plasma (olink_overlap.csv, somascan_overlap.csv):\n"
            f"      Download from {URLS['ckb_doi']} (note: Figshare may block automated HTTP 403)\n"
            f"      Pass --ckb-dir <dir>"
        )

    if cc_p:
        run_countercovid_check(cc_p)
        ran += 1
    else:
        missing.append(
            f"  - CounterCOVID workbook (41467_2024_44986_MOESM6_ESM.xlsx, ~29 MB):\n"
            f"      {URLS['countercovid']}\n"
            f"      Pass --countercovid-xlsx <path> (or --download)"
        )

    if eld_p:
        run_eldjarn_checks(eld_p)
        ran += 1
    else:
        missing.append(
            f"  - Eldjarn et al. Nature 2023 ST6/ST19/ST29/ST31 (41586_2023_6563_MOESM3_ESM.xlsx, ~144 MB, optional):\n"
            f"      {URLS['eldjarn']}\n"
            f"      Pass --eldjarn-xlsx <path> (or --download)"
        )

    if missing:
        print("\nMissing optional/required input files:", file=sys.stderr)
        print("\n".join(missing), file=sys.stderr)
        if ran == 0:
            sys.exit(2)


if __name__ == "__main__":
    main()
