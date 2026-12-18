# Xiong et al. (2025) — `k=6` RAND-36 nearest-neighbor recovery in released BioMapAI outcomes

- **Publication:** Xiong et al., *Nature Medicine* (2025), DOI [`10.1038/s41591-025-03788-3`](https://doi.org/10.1038/s41591-025-03788-3), [`PMC12416096`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12416096/)
- **Upstream public files:** [`ohlab/BioMapAI`](https://github.com/ohlab/BioMapAI/tree/dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b) commit `dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b`:
  - `codes/AI/input/score.csv`
  - `codes/AI/input/metadata.csv`
  - `codes/AI/output/cross_validation/score_pred.csv`

## Finding

Applying a single unweighted `k=6` Euclidean nearest-neighbor average across the eight RAND-36 scores (dividing the two role-limitation scales by `4` and `3`, matching the repository's plotting notebook) over the `270` rows whose standing score lies on the empirical entry lattice (`j = 2520s / (103 - 63s)` within `1e-8` of an integer; `53` unique levels; `245/249` entry, `25/162` visit 2, `0/95` visits 3–4) recovers the released follow-up clinical scores to floating-point precision (maximum absolute error `2.220e-16` across all matched cells; `tol = 1e-12`):

| Subset | Visits | Standing exact | Cognitive exact | Both exact |
|---|---:|---:|---:|---:|
| Entry (visit 1) | 249 | 3 | 3 | 3 |
| Visit 2 | 162 | 127 | 92 | 92 |
| Visits 3–4 (also verified with all v3–4 outcomes masked jointly) | 95 | 86 | 75 | 75 |
| All follow-ups | 257 | **213** | **167** | **167** |
| All follow-ups (no distance ties) | 256 | 212 | 166 | 166 |
| ME/CFS follow-ups | 189 | **154** | **147** | **147** |
| Control follow-ups | 68 | 59 | 20 | 20 |
| All follow-ups, excluding same person from pool | 257 | 155 | 107 | 107 |
| All follow-ups, entry rows only as pool | 257 | 90 | 84 | 84 |
| All follow-ups, `k=5` or `k=7` | 257 | 0 | 0 | 0 |

Additional checks reproduced directly from the three GitHub CSVs:
- `score_pred.csv` targets agree with `score.csv` (`max abs diff = 0.000e+00`). Exact matches cover **200/242** follow-up rows with `immune|NLT.Orthostatic Intolerance` predictions (`202/481` overall) and **165/253** follow-up rows with `quest|DANA.Cognitive Efficiency` predictions (`167/495` overall).
- Deliberately mispairing predictions within follow-up visit and diagnosis yields `42` standing and `4` joint matches across `20,554` pairs.
- Every off-grid follow-up standing score (**232/232**) lies within `2.220e-16` of an equally weighted mean of `6` of the `53` observed lattice levels (`0/232` after shifting targets by `+1e-8`). Off-grid entry rows are `4/4` within `7.401e-17` of a mean of `6`.

## What This Does NOT Show

This script reports exact numerical relationships in the publicly released CSV files. It does **not** establish intent, identify who ran a preprocessing step or which software package produced it, or prove whether the investigators hold separate un-imputed laboratory or test values. An unmatched value is not proof of direct observation, and the rule was discovered exploratorily from the released data. It does not evaluate the case–control classification claims or discard the biological datasets.

## Run

```bash
python biomap-2025-knn/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache   (default: system temp directory)
#   --skip-arithmetic            (skip the k=1..7 53-level sum enumeration)
```
