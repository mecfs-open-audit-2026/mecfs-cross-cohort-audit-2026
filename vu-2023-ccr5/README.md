# Vu et al. (2024) — CellChat v1.1.3 `projectData` PPI signature in platelet `CCL5` signaling

- **Publication:** Vu et al., *Cell Reports Medicine* (Jan 2024; online Dec 2023), DOI [`10.1016/j.xcrm.2023.101373`](https://doi.org/10.1016/j.xcrm.2023.101373) (`PMC10829790`, Data S11 `mmc12.xlsx`)
- **Pinned CellChat v1.1.3 source (commit `fea1c8e`):**
  - Human PPI graph: [`data/PPI.human.rda`](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/data/PPI.human.rda)
  - PPI projection: [`projectData` (`R/utilities.R#L624`)](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/utilities.R#L624)
  - Communication inference: [`computeCommunProb` (`R/modeling.R#L41-L51`)](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/R/modeling.R#L41-L51) (`raw.use` defaults to `TRUE`; projected expression enters when `raw.use = FALSE`)

**Bottom line:** All four `CCL5` communication rows into cluster 19 (platelets) in published Data S11 match the exact **`7/4 = 1.750000`** algebraic ratio predicted for `CCR1 / CCR3` by CellChat v1.1.3's `projectData` diffusion graph when receiver `CCR1`, `CCR3`, and `CCL11` inputs are zero: **`1.750246`** for the ME/CFS source (`17 -> 19`) and **`1.750000`** across all three control sources (`3, 5, 13 -> 19`, sharing the same platelet receiver).

Two standalone scripts reproduce both halves directly from upstream files:

1. `reproduce_ppi_matrix.R` downloads `PPI.human.rda` from CellChat v1.1.3 on GitHub, verifies the exact PPI neighborhoods (`CCR1 -> CCL5`; `CCR3 -> CCL11, CCL5`; `CCL11 -> CCR3`; `CCR5 -> CCL3, CCL4, CCL5, CXCR4`), solves the row-normalized random-walk-with-restart matrix `0.5 * (I - 0.5 * A)^(-1)`, and proves `B[CCR1, CCL5] / B[CCR3, CCL5] = 7/4 = 1.7500000000`.
2. `reproduce.py` downloads Vu et al.'s Data S11 (`mmc12.xlsx`) from PMC Open Access and computes the observed `CCR1 / CCR3` communication odds ratios (`prob / (1 - prob)`) for `CCL5` into cluster 19 (platelets):

| Dataset | Source -> Target | Ligand | Observed `CCR1 / CCR3` odds ratio |
|---|---|---|---:|
| `case` | `17 -> 19` | `CCL5` | `1.750246` |
| `ctrl` | `3 -> 19` | `CCL5` | `1.750000` |
| `ctrl` | `5 -> 19` | `CCL5` | `1.750000` |
| `ctrl` | `13 -> 19` | `CCL5` | `1.750000` |

**Exact conditions and scope:**
- The `7/4` identity holds specifically for `CCR1 / CCR3` under row-normalized PPI projection (`projectData`), restart weight `0.5`, zero input `CCR1`, `CCR3`, and `CCL11` in the receiver cluster, Hill exponent `1`, and absent modifying weights.
- This match cannot establish the authors' exact runtime settings or prove zero input in their run, and it does **not** derive `CCR5` or the published Figure 5 group difference.
- What would directly resolve the platelet receptor finding is comparing platelet receiver scores under unprojected (`raw.use = TRUE`) versus projected (`raw.use = FALSE`) normalized expression while holding cells, downsampling, settings, and ligand pairs fixed. The separate monocyte `CCL3`/`CCL4` ligand findings are an independent question.

```bash
python reproduce.py
Rscript reproduce_ppi_matrix.R
```
