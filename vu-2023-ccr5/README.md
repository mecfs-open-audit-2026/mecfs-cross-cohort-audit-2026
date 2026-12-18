# Vu et al. (2024) — CellChat v1.1.3 `projectData` PPI projection in `CCR5` signaling

- **Publication:** Vu et al., *Cell Reports Medicine* (Jan 2024; online Dec 2023), DOI [`10.1016/j.xcrm.2023.101373`](https://doi.org/10.1016/j.xcrm.2023.101373) (`PMC10829790`, Data S11 `mmc12.xlsx`)
- **Upstream software graph:** [`CellChat v1.1.3 PPI.human.rda`](https://github.com/sqjin/CellChat/blob/fea1c8ecdea0f393d32513cd00b866f8b4457839/data/PPI.human.rda) (Jin et al., *Nat Commun* 2021)

Two short scripts verify the exact algebraic signature directly on upstream files:
- `reproduce_ppi_matrix.R` downloads `PPI.human.rda` from CellChat v1.1.3 on GitHub, verifies the exact neighborhood (`CCR1 -> CCL5`; `CCR3 -> CCL5, CCL11`; `CCL11 -> CCR3`), solves the diffusion matrix `0.5 * (I - 0.5 * A)^(-1)`, and proves `B[CCR1, CCL5] / B[CCR3, CCL5] = 7/4 = 1.7500000000` when `CCR1`, `CCR3`, and `CCL11` inputs are zero (in CellChat v1.1.3 this projection is called via `projectData(..., PPI.human)` with `raw.use = FALSE`, renamed `smoothData` in CellChat v2).
- `reproduce.py` downloads Vu et al.'s Data S11 (`mmc12.xlsx`) from PMC Open Access and computes the observed `CCR1 / CCR3` communication odds ratio into cluster 19 (platelets): **`1.750246`** in ME/CFS (`17 -> 19`) and **`1.750000`** across all three control source clusters (`3, 5, 13 -> 19`).

Across non-platelet clusters in Data S11, setting `CCR1`, `CCR3`, and `CCR5` RNA inputs to zero still recovers published `CCR5` receiver rankings at `ρ = 0.933` (vs `0.286` for measured `CCR5` RNA), while inverting surface CD195 antibody signal in external PBMC CITE-seq atlases (Hao et al. 2021; Stephenson et al. 2021 — reversed in `54/56` UK donors, shown in `directions.png`). The paper's separate monocyte `CCL3`/`CCL4` findings are unaffected.

![Platelet CCL5 projection and Data S11 1.75000 signature](projection.png)
![Receiver ranking vs surface CD195 antibody reversal](directions.png)

```bash
python reproduce.py
Rscript reproduce_ppi_matrix.R
```
