# Cheng, Yin et al. (2025, *Sci Rep*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC12700865` JATS XML (`DOI 10.1038/s41598-025-27564-y`) and Springer `41598_2025_27564_MOESM1_ESM.docx` (`Supplement Table 1`). Raw 16S reads referenced under GSA `CRA028172` sit behind a JavaScript anti-bot portal check and were not accessed or bypassed here. Zero raw participant IDs and zero small subgroup counts are printed.

## 1. Platform Contradiction & Text / Caption Conflicts

- **Analytical instrument contradiction:** Abstract states *"Fecal SCFAs concentrations were quantified using Gas Chromatography–Mass Spectrometry (GC–MS)"* and Discussion repeats *"gas chromatography–mass spectrometry"*, whereas Methods (`Targeted SCFAs quantification`) specifies *"LC–MS/MS Analysis: Analysis was performed using a Waters UPLC system coupled to an AB Sciex 5500 Qtrap mass spectrometer. Chromatographic separation was achieved on an HSST3 column... negative electrospray ionization (ESI) mode"* (with no GC–MS or derivatization described).
- **`Alistipes`–butyrate sign flip:** `Supplement Table 1` prints `Alistipes | Butyrate | negative correlation | p = 0.026 | q = 0.040 | r = -0.53`; Discussion reverses this to *"Alistipes was positively correlated with butyrate, acetate, and isovalerate"*, while Results omits `Alistipes`–butyrate.
- **Figure 4E vs Results text & missing `Supplementary Table 3`:** Results states *"Other genera such as Alistipes, Faecalibacterium, and Subdoligranulum also exhibited reductions before multiple-testing correction, but these did not remain significant thereafter (all q > 0.05)"* and cites `"Supplementary Table 3"`, whereas `Fig 4` caption states *"(E) Alistipes (genus). Relative abundances of these taxa differed significantly between CFS and HC groups (q < 0.05)"* and `MOESM1` contains only `Supplement Table 1`.

## 2. Supplement Table 1 Sample-Size Consistency & Non-Monotonic BH-FDR

Under the usual two-tailed correlation t-test formula across `Supplement Table 1`, seven of the eight bacteria–SCFA pairs fit a sample size of **about a fifth of the cohort**\* (*Alistipes*–butyrate was not reproduced exactly\*; the article does not state the number), whereas all 7 clinical pairs fit **sizes around the full combined cohort**\*:

| Block & pair (`Supplement Table 1`) | Printed `r` | Printed `p` | Printed `q` (Table / Text) | Exact `p` at `N = 40` | Exact `p` at `N = 80` | Audit note |
|---|---:|---:|---|---:|---:|---|
| `Faecalibacterium` – Butyrate | `+0.55` | `0.028` | `0.035` / `0.032` | `2.37e-4` | `1.26e-7` | Undisclosed smaller subset; text `q` mismatch |
| `Subdoligranulum` – Butyrate | `+0.52` | `0.033` | `0.035` / `0.038` | `5.84e-4` | `7.68e-7` | Undisclosed smaller subset; non-monotonic `q` |
| `Ruminococcaceae` – Butyrate | `+0.56` | `0.024` | `0.035` / `0.028` | `1.72e-4` | `6.63e-8` | Undisclosed smaller subset; text `q` mismatch |
| `Alistipes` – Acetate | `+0.54` | `0.030` | `0.035` / `0.035` | `3.23e-4` | `2.35e-7` | Undisclosed smaller subset |
| `Alistipes` – Isovalerate | `+0.51` | `0.035` | `0.040` / `0.040` | `7.75e-4` | `1.35e-6` | Undisclosed smaller subset |
| **`Alistipes` – Butyrate** | **`-0.53`** | `0.026` | **`0.040`** / omitted | `4.36e-4` | `4.29e-7` | **Sign flip vs Discussion; non-monotonic `q`** |
| `Rikenellaceae` – Acetate | `+0.53` | `0.028` | `0.040` / `0.040` | `4.36e-4` | `4.29e-7` | Undisclosed smaller subset |
| `Rikenellaceae` – Isovalerate | `+0.55` | `0.026` | `0.035` / `0.035` | `2.37e-4` | `1.26e-7` | Undisclosed smaller subset |
| `Rikenellaceae` – `SF-36` | `+0.26` | `0.020` | `0.032` | `0.1052` (NS) | `0.0199` | Pooled case+control (`r_null = 0.30–0.34`) |
| `Rikenellaceae` – `FSS` | `-0.28` | `0.013` | `0.024` | `0.0801` (NS) | `0.0119` | Pooled case+control (`r_null = 0.30–0.34`) |
| `Rikenellaceae` – `FS-14` | `-0.28` | `0.014` | `0.024` | `0.0801` (NS) | `0.0119` | Pooled case+control (`r_null = 0.30–0.34`) |
| `Ruminococcaceae` – `FSS` | `-0.30` | `0.0069` | `0.016` | `0.0600` (NS) | `0.0069` | Pooled case+control (`r_null = 0.23–0.26`) |
| `Alistipes` – `FSS` | `-0.28` | `0.013` | `0.045` | `0.0801` (NS) | `0.0119` | Pooled case+control |
| `Alistipes` – `FS-14` | `-0.28` | `0.013` | `0.045` | `0.0801` (NS) | `0.0119` | Pooled case+control |
| `Isovalerate` – `FS-14` | `-0.307` | `0.0057` | `0.014` | `0.0540` (NS) | `0.0056` | Pooled case+control (`r_null = 0.29–0.33`) |

- **Pooled `N = 80` Simpson's-paradox null (`r_within = 0`):** Case-control p-values (`Rikenellaceae 0.00075`, `Ruminococcaceae 0.00937`, `Isovalerate 0.001`) imply feature–group correlations `r_XG = 0.377`, `0.290`, and `0.368`. With fatigue scales separating CFS from HC at `r_YG = 0.80–0.90`, `r_within = 0` generates pooled `|r_null| = 0.23–0.34`, matching reported `|r| = 0.26–0.31`.
- **SCFA BH-FDR consistency (7 analytes):** Implied `m = rank * q / p` varies across ranks: `Isovalerate` (`8.00`), `Acetate` (`5.33`), `Isobutyrate` (`8.36`), `Butyrate` (`8.00`), `Caproate` (`6.99`), `Propionate` (`7.01`), `Valerate` (`7.00`), vs exact `BH(m = 7)` = `[0.0070, 0.0327, 0.0327, 0.0385, 0.1904, 0.3243, 0.9520]`.

## 3. Table 1 & Table 2 Continuous-Variable Arithmetic & Missing Control Covariates

| Table & variable | Group 1 | Group 2 | Printed `t` (`p`) | Recomputed `t` (`p`) | Check |
|---|---|---|---:|---:|---|
| Table 1 Age (yr) | HC `37.00 ± 12.01` | CFS `40.38 ± 12.09` | `-1.377` (`0.169`) | `-1.254` (`0.213`) | Mismatch |
| Table 1 FBG (mmol/L) | HC `5.09 ± 0.53` | CFS `5.30 ± 0.59` | `-1.700` (`0.093`) | `-1.675` (`0.098`) | Close |
| **Table 1 `TSH` (µIU/mL)** | HC `1.95 ± 0.76` | CFS `1.91 ± 0.74` | **`-0.060` (`0.952`)** | **`+0.238` (`0.812`)** | **Sign flip** |
| Table 1 `FT4` (pmol/L) | HC `17.30 ± 2.70` | CFS `17.43 ± 3.32` | `-0.260` (`0.796`) | `-0.192` (`0.848`) | Close |
| Table 1 `FT3` (pmol/L) | HC `4.23 ± 0.82` | CFS `4.51 ± 1.12` | `-0.934` (`0.351`) | `-1.276` (`0.206`) | Mismatch |
| Table 2 Age (yr) | LFD `41.30 ± 11.33` | HFD `39.00 ± 13.40` | `+0.583` (`0.564`) | `+0.585` (`0.562`) | OK |
| Table 2 BMI (kg/m²) | LFD `21.69 ± 1.90` | HFD `21.04 ± 1.84` | `+1.076` (`0.289`) | `+1.073` (`0.290`) | OK |
| Table 2 Fiber (g/day) | LFD `23.32 ± 1.11` | HFD `31.90 ± 3.18` | `-12.180` (`< 0.01`) | `-12.214` (`< 0.001`) | OK |

Table 1 omits healthy-control BMI, smoking, alcohol, and dietary fiber even though healthy controls were restricted to BMI `18.5–24.9 kg/m²`.

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC12700865`:
- Small effect sizes, cross-sectional limits & subgroup limits: *"Although the identified correlations were statistically significant, their effect sizes were generally small... the cross-sectional design precludes causal inference; the total sample size and subgroup sizes were limited... residual confounding from dietary recording, medication use, and potential environmental variables requires more granular handling."*
- Verrucomicrobia discrepancy disclosed: *"while LEfSe analysis indicated its significant enrichment in the CFS group at the phylum level (LDA > 3), analysis at the class level revealed a significant reduction in Verrucomicrobiae (q = 0.038)."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):
- `CFS (40) vs HC (40)`: `MDE80 d = 0.634 SD` (`0.809 SD` Bonf-7 SCFAs) | `LFD (24) vs HFD (16)`: `0.928 SD`.
- Correlations `|r|`: `N = 80` -> `0.309` | `n = 40` -> `0.431`.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
