# Vu et al. (2024) — CellChat PPI-Smoothing Signature in Platelet `CCL5` Signaling (`PMC10829790`)

Vu et al. *Cell Reports Medicine* (Jan 2024; online Dec 2023), DOI
[`10.1016/j.xcrm.2023.101373`](https://doi.org/10.1016/j.xcrm.2023.101373),
[`PMC10829790`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10829790/) (Data S11
`mmc12.xlsx`). Pinned CellChat v1.1.3 source (`fea1c8e`):
[`PPI.human.rda`](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/data/PPI.human.rda),
[`projectData`](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/utilities.R#L624),
[`computeCommunProb`](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/modeling.R#L41-L51).

## Summary

Vu et al. used single-cell RNA sequencing and CellChat to infer immune-to-platelet
`CCL5` chemokine signaling in ME/CFS. CellChat has an optional protein-interaction
smoothing step (`projectData`, enabled when `raw.use = FALSE`) that spreads expression
values across neighboring genes in a reference network, which can generate non-zero
receptor scores even when receiving cells express zero measured receptor RNA. Solving
CellChat v1.1.3's network diffusion matrix shows that zero receiver input for `CCR1`,
`CCR3`, and `CCL11` forces the inverted `CCR1 / CCR3` receptor ratio to equal exactly
7/4 (1.750000). All four `CCL5`-to-platelet rows in Data S11 match this exact 7/4
signature (1.750000 in all three control sources; 1.750246 in ME/CFS), as do 7 of 16
`CCL5` receiver cluster-by-group combinations overall.

## Main findings

In CellChat v1.1.3 (`PPI.human.rda`), the local neighborhoods are `CCR1 -> CCL5`,
`CCR3 -> CCL11, CCL5`, `CCL11 -> CCR3`, and `CCR5 -> CCL3, CCL4, CCL5, CXCR4`. Solving
the row-normalized random-walk operator `0.5 * (I - 0.5 * A)^(-1)` in
`reproduce_ppi_matrix.R` verifies algebraically that `B[CCR1, CCL5] / B[CCR3, CCL5] =
7/4 = 1.7500000000`. Inverting CellChat's Hill saturation curve via `prob / (1 - prob)`
recovers the underlying receptor-term ratio directly from published probabilities.

Auditing Data S11 (`mmc12.xlsx`) in `reproduce.py` confirms that all four `CCL5` rows
into cluster 19 (platelets) match 7/4 (raw probability ratios 1.685–1.720; inverted
ratios 1.750000 for all three control sources and 1.750246 for ME/CFS). Across all 16
`CCL5` receiver cluster-by-group pairs, 7 of 16 hit exact 1.750000 (control clusters
3, 4, 5, 13, 19; case clusters 3, 5) and 8 of 16 fall within 0.001 including case
cluster 19, showing the smoothing signature is not limited to platelets.

| Dataset | Source -> target | Ligand | Inverted ratio (`prob / (1 - prob)`) | Raw ratio (`CCR1 / CCR3`) |
|---|---|---|---:|---:|
| `case` | `17 -> 19` | `CCL5` | 1.750246 | 1.719513 |
| `ctrl` | `3 -> 19` | `CCL5` | 1.750000 | 1.688732 |
| `ctrl` | `5 -> 19` | `CCL5` | 1.750000 | 1.684751 |
| `ctrl` | `13 -> 19` | `CCL5` | 1.750000 | 1.686912 |

## What holds up and limits

The 7/4 identity holds under row-normalized `projectData` smoothing (restart weight
0.5), zero receiver `CCR1`/`CCR3`/`CCL11` input, Hill exponent 1, and no modifying
weights. This ratio match cannot confirm the authors' exact runtime flags or zero
input, and it does not derive `CCR5` or the Figure 5 group difference; the monocyte
`CCL3`/`CCL4` ligand findings are an independent question.

## Questions for the authors

1. Was `computeCommunProb` run with `raw.use = FALSE` (PPI-projected expression) for
   Data S11?
2. Holding cells, downsampling, settings, and ligand pairs fixed, do platelet `CCL5`
   receiver scores persist under unprojected expression (`raw.use = TRUE`)?

## Reproduce

Run both standalone scripts (fetching Data S11 from PMC and `PPI.human.rda` from
GitHub):

```bash
python reproduce.py
Rscript reproduce_ppi_matrix.R
```
