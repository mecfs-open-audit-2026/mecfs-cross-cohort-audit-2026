# Cossu, Kalcev, Carta et al. (2025, *J. Clin. Med.*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed dynamically in memory by `reproduce.py` directly from `PMC12347631` JATS XML (`DOI 10.3390/jcm14155363`) and ClinicalTrials.gov v2 JSON (`NCT05793736`). No raw cell counts or cell-level percentages are reproduced. No small counts or range ends are printed.

## 1. Table 1 Copy-Paste & Baseline-to-Follow-Up Stat Duplication

- **Impossible `PHQ-9` row (`Table 1`):** Both `Brief Fatigue Inventory` (`0–10` scale) and `PHQ-9` (`0–27` scale) print identical group means and SDs (`6.44 ± 1.94` vs `6.36 ± 1.29`) and identical Shapiro–Wilk p-values (`0.850`, `0.430`). Given the printed proportion of control participants exceeding the `PHQ-9 > 10` cut-off, even assigning `0` to every remaining control participant forces a control mean strictly above `6.36` and a standard deviation exceeding `3.0` (more than double the printed `1.29`), showing the `PHQ-9` continuous cells are copied verbatim from `BFI`.
- **Baseline `T0` statistics pasted verbatim into `T1` prose (Section 3.4) & `Table 2`:**

| Secondary outcome | Table 1 (`T0` baseline) | Section 3.4 (`T1` prose) | Table 2 (`T1` change) | Audit finding |
|---|---|---|---|---|
| Depression (`PHQ-9`) | `H = 0.079, p = 0.701` | `H = 0.079, p = 0.701` | `H = 0.079, p = 0.701` | `T0` stat copied into both prose and Table 2 |
| Anxiety (`SAS`) | `H = 0.194, p = 0.658` | `H = 0.194, p = 0.658` | `H = 0.231, p = 0.630` | `T0` stat copied into `T1` prose |
| Low H-QoL (`SF-12`) | `H = 0.007, p = 0.929` | `H = 0.007, p = 0.929` | `H = 0.836, p = 0.360` | `T0` stat copied into `T1` prose |
| Pain (`PVAS`) | `H = 0.175, p = 0.894` | `H = 0.175, p = 0.0.894` | `H = 0.187, p = 0.669` | `T0` stat copied into `T1` prose (with `0.0.894` typo) |

## 2. Dynamic Table 2 Aggregate Test Verification & Arithmetic Checks (`N = 17`: `8` vs `9`)

| Table 2 domain | Printed `H`, `p` | Uncorrected KW `H`, `p` | Tie-corrected KW `p` | Exact two-sided MWU `p` | Exact `2×3` Fisher `p` | Audit finding |
|---|---|---|---|---|---|---|
| Severe Fatigue | `H = 4.083, p = 0.043` | `H = 3.169, p = 0.075` | `0.026` | `0.093` | `0.062` | Printed `4.083` matches neither formula; both exact small-sample tests are non-significant |
| Depression | `H = 0.079, p = 0.701` | `H = 1.333, p = 0.248` | `0.082` | `0.277` | `0.329` | Printed value is verbatim `T0` baseline stat |
| Anxiety State | `H = 0.231, p = 0.630` | `H = 0.231, p = 0.630` | `0.467` | `0.673` | `0.576` | Matches uncorrected KW to 3 decimals |
| Low H-QoL | `H = 0.836, p = 0.360` | `H = 0.836, p = 0.361` | `0.214` | `0.423` | `0.294` | Matches uncorrected KW to 3 decimals |
| Moderate Pain+ | `H = 0.187, p = 0.669` | `H = 0.188, p = 0.665` | `0.289` | `0.743` | `0.471` | Matches uncorrected KW closely |
| Total (5 domains) | `H = 4.136, p = 0.041` | `H = 4.137, p = 0.042` | — | — | — | Pools 5 correlated outcomes per person (`85` observations from `17` people — `5×` pseudoreplication) |

- **Baseline-imbalance checks on Severe Fatigue:** Baseline severe fatigue was twice as prevalent in the experimental arm as in controls, doubling eligibility to remit and reducing eligibility to worsen. Conditional remission among baseline-severe participants (exact Fisher `p = 0.40`), conditional worsening among baseline non-severe participants (`p = 0.49`), and `T1` severe-fatigue point prevalence (`p = 0.29`) are all non-significant.
- **Impossible binomial test (`p < 0.0001`):** For `5` of `5` outcomes trending in the same direction, exact binomial `p = 0.0625` two-sided (`0.03125` one-sided). Reaching `p < 0.0001` requires at least `14/14` unanimous outcomes one-sided (`15/15` two-sided).
- **Table 2 percentage-sum errors:** Control percentages sum to `91.11%` on Severe Fatigue and `100.8%` on Depression, and Experimental Depression percentages use a denominator of `9` instead of `8`.

## 3. ClinicalTrials.gov `NCT05793736` Audit & Statistical Power (`MDE80`)

| Registry field | Live `NCT05793736` | Published article (`PMC12347631`) |
|---|---|---|
| Registration timing | Start `2023-02-02`; first submitted `2023-03-21` (posted `2023-03-31`) | Retrospective by `47` days |
| Design & population | `NON_RANDOMIZED`, `Phase NA (DEVICE_FEASIBILITY)`, Long COVID only | Alternating 1:1 *"quasirandom"* assignment; ME/CFS criteria added in text |
| Registered primary outcomes (`13` total) | Includes `6` objective cognitive tests: Matrix test, Trail Making Test, Digit Span, Stroop Test, Frontal Assessment Battery (`FAB`), Rey's Word Test | `0` of `6` cognitive tests reported anywhere in Results or Discussion |
| Follow-up & metric | Continuous change from baseline to `5` weeks (`T1`) and `9` weeks (`T2`) | `9`-week `T2` follow-up promised in Methods 2.1 but omitted from Results and Table 2; switched to `T1` cutoff categories |

- **Author disclosures credited (`PMC12347631`):** Discussion states the trial was not powered to evaluate clinical efficacy and calls cutoff-based comparisons *"purely exploratory and descriptive, not inferential."*
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t, rounded to 1 decimal):** `n = 8` vs `9` gives `MDE80 ≈ 1.5 SD`.
