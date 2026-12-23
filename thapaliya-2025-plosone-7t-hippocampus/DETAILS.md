# Thapaliya, Barnden et al. (2025, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed by `reproduce.py` directly from `PMC11729965` JATS XML (`DOI 10.1371/journal.pone.0316625`) and `S1 Table` (`pone.0316625.s001.docx`). No individual-level participant data are publicly deposited. No small counts or range ends are printed.

## 1. Table 1 Age Mismatch, Swapped `a`/`b` Superscripts & Duration `p` (`n = 29, 15, 15`)

Table 1 caption defines `a = Long COVID vs HC`, `b = ME/CFS vs HC`, and `c = Long COVID vs ME/CFS`:

| Table 1 row | ME/CFS (`n = 29`) | Long COVID (`n = 15`) | HC (`n = 15`) | Printed `p` | Recomputed pairwise `p` | Audit finding |
|---|---:|---:|---:|---|---|---|
| Age (yr) | `43.31 ± 11.24` | `51.65 ± 11.26` | `38.26 ± 12.74` | `0.18a, 0.004b, 0.023c` | LC–HC (`+13.39 yr`): Welch `0.0050`, Student `0.0050`; ME–HC (`+5.05 yr`): Student `0.184`; LC–ME (`+8.34 yr`): Welch `0.0271` | `a` and `b` are swapped, disguising a `+13.39`-year mismatch in *"age-matched HC"* |
| ICV (mm³) | `974,631 ± 165,764` | `1,085,129 ± 262,362` | `990,049 ± 132,754` | `0.94a, 0.22b, 0.16c` | LC–HC Welch `0.224`; ME–HC Welch `0.740`; LC–ME Welch `0.155` | `a` and `b` are also swapped (`+110,498 mm³` LC–ME gap) |
| Duration (yr) | `13.24 ± 11.13` | `0.60 ± 0.46` | — | `0.15c` | Welch `t = -6.11`, **`p = 1.34e-6`** (Student `t = -4.37`, `p = 7.95e-5`) | Printed `0.15c` is mathematically incompatible with the means and SDs |

- **Sample-size consistency:** Pre-exclusion totals vary across Abstract, Methods, and Table 1, and one group's printed sex counts in Table 1 do not sum to its stated analyzed sample size.

## 2. All 44 Hippocampal Subfields (`S1 Table`) & GLM Multiplicity Sensitivity

| Test family | Number of tests (`m`) | Nominal hits (`p < 0.05`) | Pass `5%` BH-FDR | Smallest `q` | Interpretation |
|---|---:|---:|---:|---:|---|
| Unadjusted `S1 Table` ME/CFS vs HC (Welch) | `44` | `2` (Student `1`; min `0.0347`, `L_Subiculum-head`) | **`0 / 44`** | `0.575` | No unadjusted subfield passes FDR |
| Unadjusted `S1 Table` Long COVID vs HC (Welch) | `44` | `0` (min `0.0896`, `L_HATA`) | **`0 / 44`** | `0.904` | No unadjusted subfield is even nominally significant |
| Unadjusted `S1 Table` all 3 pairwise contrasts | `132` | `2` | **`0 / 132`** | `0.997` | Null across all unadjusted pairwise tests |
| Printed GLM hits (`Bonferroni ×3` across groups only) — direct BH-FDR | `44` per contrast | `5` ME (`0.002–0.011`), `4` LC (`0.004–0.014`) | **`0 / 44`** ME, **`0 / 44`** LC | `0.088` ME, `0.147` LC | None pass 5% FDR if printed p-values are adjusted directly |
| Printed GLM hits — favorable un-Bonferronized `p / 3` within contrast | `44` per contrast | `5` ME, `4` LC | `5 / 5` ME, `3 / 4` LC | `0.029` ME, `0.049` LC | Survives within-contrast `m = 44` if printed p-values were multiplied by 3, relying entirely on linear Age/Sex/ICV adjustment across a `13.4`-year gap |
| Printed GLM hits — favorable un-Bonferronized `p / 3` across all contrasts | `132` (`44 × 3`) | `9` | **`0 / 9`** | `0.060` (`0.060–0.068`) | None pass 5% FDR across all 132 subfield-by-pair tests |

## 3. Clinical Severity Correlations (`528` Tests = `44 × 6 × 2`) & Reporting Checks

| Correlation family | Tests (`m`) | Expected `p < 0.05` by chance | Reported hits | Pass `5%` BH-FDR | Exact top-r `min q` |
|---|---:|---:|---:|---:|---:|
| All correlations (44 subfields × 6 scales × 2 groups) | `528` | `26.4` | `14` (`7` LC, `7` ME) | **`0 / 528`** | `1.000` |
| Within Long COVID (44 × 6) | `264` | `13.2` | `7` (`0.008–0.045`) | **`0 / 264`** | `1.000` |
| Within ME/CFS (44 × 6) | `264` | `13.2` | `7` (`0.010–0.034`) | **`0 / 264`** | `1.000` |
| Within best single scale — LC Pain (44 subfields) | `44` | `2.2` | `4` (`0.008–0.045`) | **`0 / 44`** | `0.337` |
| Within best single scale — ME/CFS Sleep (44 subfields) | `44` | `2.2` | `2` (`0.010, 0.022`) | **`0 / 44`** | `0.440` |

- **Additional Figure 3 & Discussion checks:** Partial-correlation degrees of freedom indicate undisclosed missing survey observations; `Fig. 3` Left Panel D (`LC Fatigue`, `r = -0.65`) concentrates on two x-values (`3.0` and `4.0`); `Fig. 3` Right Panel C caption names *"left subiculum and fimbria"* when the plot displays `Left presubiculum head`; minor p-value discrepancies appear between text and `Fig. 3`/Discussion (`0.020` vs `0.022`; `0.045` vs `0.044`); and Discussion cites enlarged-hippocampus chronic-pain studies as supporting ME/CFS's opposite-polarity `SF-36 Pain` association (`r = +0.47`, where higher SF-36 score means *less* pain).

## 4. Author Disclosures & Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC11729965`):** Adjusted GLMs for Age, Sex, and ICV; disclosed limited sample size preventing sex/handedness modeling, cross-sectional design, and online survey limitations.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t, rounded to 1 decimal):** Long COVID (`15`) vs HC (`15`) `MDE80 ≈ 1.1 SD`; ME/CFS (`29`) vs HC (`15`) `≈ 0.9 SD`.
