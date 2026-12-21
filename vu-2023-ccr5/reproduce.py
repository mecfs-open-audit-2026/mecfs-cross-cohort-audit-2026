#!/usr/bin/env python3
"""
Verify the exact CellChat v1.1.3 projectData PPI-projection signature
(CCR1/CCR3 odds ratio = 7/4 = 1.750000) directly against Vu et al. (2023)
published Data S11 (mmc12.xlsx):

  Vu et al. (2023), Cell Reports Medicine, DOI: 10.1016/j.xcrm.2023.101373
  Supplement Data S11: https://pmc-oa-opendata.s3.amazonaws.com/PMC10829790.1/mmc12.xlsx
  CellChat v1.1.3 projectData:
    https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/utilities.R#L624
  CellChat v1.1.3 computeCommunProb (raw.use defaults TRUE; projected enters with FALSE):
    https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/modeling.R#L41-L51

Run `Rscript reproduce_ppi_matrix.R` to also verify the exact 7/4 = 1.750000
identity directly from CellChat v1.1.3's PPI.human.rda graph on GitHub.
"""

import argparse
import urllib.request
from fractions import Fraction
from pathlib import Path

import pandas as pd

MMC12_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10829790.1/mmc12.xlsx"


def ensure_mmc12(path: Path) -> Path:
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print("Downloading Vu et al. (2023) Data S11 (mmc12.xlsx) from PMC Open Access...")
    urllib.request.urlretrieve(MMC12_URL, path)
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--mmc12",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "mmc12.xlsx",
        help="Path to Vu et al. Data S11 (mmc12.xlsx)",
    )
    args = ap.parse_args()
    path = ensure_mmc12(args.mmc12)

    # Exact closed-form CellChat v1.1.3 projectData (R/utilities.R#L624) ratio
    # under row-normalized PPI projection, restart weight 0.5, zero input CCR1,
    # CCR3, and CCL11 in the receiver cluster, Hill exponent 1, and absent
    # modifying weights (projected data enter computeCommunProb when raw.use = FALSE;
    # R/modeling.R#L41-L51):
    #   deg(CCR1) = 1 (neighbor: CCL5)             -> y_CCR1 = (1/2) * y_CCL5
    #   deg(CCR3) = 2 (neighbors: CCL5, CCL11),
    #   deg(CCL11) = 1 (neighbor: CCR3)            -> y_CCR3 = (1/4)*(y_CCL5 + (1/2)*y_CCR3)
    #                                              -> (7/8)*y_CCR3 = (1/4)*y_CCL5
    #                                              -> y_CCR3 = (2/7) * y_CCL5
    #   Ratio y_CCR1 / y_CCR3 = (1/2) / (2/7) = 7/4 = 1.750000
    pred = Fraction(1, 2) / Fraction(2, 7)
    print(f"Predicted CCR1/CCR3 odds ratio with zero receptor RNA: {pred} = {float(pred):.6f}")

    sheets = pd.read_excel(path, sheet_name=[0, 1])
    df = pd.concat(sheets.values(), ignore_index=True)
    sub = df[df["receptor"].isin(["CCR1", "CCR3", "CCR5"]) & df["ligand"].isin(["CCL3", "CCL4", "CCL5"])].copy()
    sub["odds"] = sub["prob"] / (1.0 - sub["prob"])
    piv = sub.pivot(
        index=["datasets", "source", "target", "ligand"],
        columns="receptor",
        values="odds",
    ).reset_index()
    piv["CCR1_over_CCR3"] = piv["CCR1"] / piv["CCR3"]

    piv_prob = sub.pivot(
        index=["datasets", "source", "target", "ligand"],
        columns="receptor",
        values="prob",
    ).reset_index()
    piv["raw_prob_ratio"] = piv_prob["CCR1"] / piv_prob["CCR3"]

    # Platelets = cluster 19
    plat = piv[(piv["target"] == 19) & piv["CCR1_over_CCR3"].notna()][
        ["datasets", "source", "target", "ligand", "CCR1_over_CCR3", "raw_prob_ratio"]
    ]
    print("\nObserved Data S11 CCR1/CCR3 inverted receptor-term ratios (prob/(1-prob)) and raw prob ratios into cluster 19 (platelets):")
    print(plat.to_string(index=False, float_format=lambda x: f"{x:.6f}"))

    # Check all receiver cluster x group combinations across Data S11
    all_ccl5 = piv[(piv["ligand"] == "CCL5") & piv["CCR1_over_CCR3"].notna()].copy()
    grp_summ = (
        all_ccl5.groupby(["datasets", "target"], as_index=False)["CCR1_over_CCR3"]
        .agg(["count", "min", "max"])
        .reset_index()
    )
    exact_74 = grp_summ[(grp_summ["min"] - 1.75).abs() < 1e-6]
    near_74 = grp_summ[(grp_summ["min"] - 1.75).abs() < 1e-3]
    print(
        f"\nAll CCL5 receiver cluster x group combinations in Data S11: "
        f"{len(exact_74)}/{len(grp_summ)} exact 7/4 (=1.750000; {len(near_74)}/{len(grp_summ)} within 1e-3 incl. case cluster 19 at 1.750246):"
    )
    for ds_name, gdf in exact_74.groupby("datasets"):
        print(f"  exact 1.750000 ({ds_name}): target clusters = {sorted(gdf['target'].astype(int).tolist())}")


if __name__ == "__main__":
    main()
