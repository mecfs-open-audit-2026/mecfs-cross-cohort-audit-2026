# Baker et al. (2023) — Twitch-interpolation z-score halving and negative-ratio sign audit

- **Publications:**
  - Baker et al., *Brain Communications* (2023), `5(3):fcad122`, DOI [`10.1093/braincomms/fcad122`](https://doi.org/10.1093/braincomms/fcad122), [`PMC10257363`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10257363/)
  - Public supplement zip (631 KB, PMC Open Access S3): [`fcad122_supplementary_data.zip`](https://pmc-oa-opendata.s3.amazonaws.com/PMC10257363.1/fcad122_supplementary_data.zip)
  - Companion control workbook (26 KB, Springer Nature): Maffitt et al., *Scientific Reports* (2024), [`PMC11024107`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11024107/), `41598_2024_59232_MOESM3_ESM.xlsx`

## Reproduced Findings

1. **Table 2 `Z Mean` is exactly half of Table 1's pCF z-score mean across all 31 matched metrics.**
   - `max |ratio - 0.5| = 1.199e-13`, while Table 2 `Z Stand. Dev` matches Table 1 `SD` (`max diff = 6.661e-16`):

   | Metric | `n` (pCF) | Table 1 `z` mean | Table 2 `Z` mean | Ratio | SD (`T1` = `T2`) |
   |---|---:|---:|---:|---:|---:|
   | `TI_PeriphFatigue` | 34 | `-0.736124` | `-0.368062` | `0.500000` | `1.219381` |
   | `TI_CA_fatigued` | 34 | `-0.330100` | `-0.165050` | `0.500000` | `0.439226` |
   | `TI_CA_baseline` | 34 | `-0.213527` | `-0.106764` | `0.500000` | `0.787239` |

   This halving does not reverse the sign of any metric or explain negative `TI_PeriphFatigue` values.

2. **Algebraic sign constraint on negative `TI_PeriphFatigue` rows.**
   - Under the published definitions on page 9 of `Supplementary_material.pdf`:
     - `P = 100 * (R1 / R0)` (`TI_PeriphFatigue`)
     - `A1 = 100 * (1 - S1 / R1)` (`TI_CA_fatigued`), so `S1 / R1 = 1 - A1 / 100`
   - Assuming baseline resting twitch `R0 > 0`: `P < 0` forces `R1 < 0`, and `A1 < 100` forces `S1 / R1 > 0` — hence **simultaneous `R1 < 0` and `S1 < 0`**.
   - Directly on the reconstructed raw-unit Baker et al. workbook (`n = 84`: `34` pCF, `50` Control):
     - `TI_PeriphFatigue` ranges from **`-47.28%` to `98.18%`** (`4/84` negative: `3` pCF, `1` Control).
     - **`4/4`** rows with `P < 0` also have `A1 < 100` (algebraically forcing `R1 < 0` and `S1 < 0`).
     - `TI_CA_fatigued` reaches **`367.08%`** in controls (`137.67%` in pCF).
   - Maffitt et al. (2024) ESM3 controls (`n = 50`) match Baker et al. controls: mean `67.09`, SD `25.24`, min `-47.28`, max `98.18`, `1` negative.

3. **Optional quantization test (`--check-quantization`).**
   - Searching all shared integer denominators `N <= 1e8` (`tol = 2e-14`) for `(P/100, 1 - A0/100)` finds `0/84` rows (100 nonzero cyclic shifts: mean `0.03`, max `1`; synthetic positive control: `100/100`). This provides no evidence for or against either sign convention.

## Scope & Caveats

- **Unresolved sign:** Neither `P < 0` nor `A1 > 100` is a literal physical proportion. Without the original MATLAB extraction script or raw force waveforms paired to released scores, noise, baseline shifts, artifact handling, or a different code convention remain possible. This script preserves the published numbers and does **not** substitute `100 - P`.
- **Voluntary-strength `Δlog(TA)` MSE check omitted from default download:** Baker et al. (2023)'s public workbook does not contain maximal voluntary contraction (`MVC`) or `TI_TwitchMax` columns. The Germann et al. (2025) / PAuSing-pCF Figshare deposits (`10.6084/m9.figshare.30959933`, `30993514`, `31446116`) return HTTP `403` to automated HTTP clients; download them in a browser and pass `--include-germann --germann-dir PATH` to check negative-`P` pairs on those files.

## Run

```bash
python baker-2023-twitch/reproduce.py
# Optional flags:
#   --check-quantization               (run N <= 1e8 Farey common-denominator test)
#   --skip-maffitt                     (skip Maffitt et al. 2024 ESM3 check)
#   --cache-dir /path/to/cache         (default: system temp directory)
#   --include-germann --germann-dir D  (audit browser-downloaded Figshare workbooks)
```
