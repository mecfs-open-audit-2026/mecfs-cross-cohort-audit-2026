# Wyns, Polli, Nijs et al. (2026, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC12840744` JATS XML (`DOI 10.3390/ijms27020826`), MDPI supplementary PDF (`ijms-27-00826-s001.zip` -> `ijms-4052861-supplementary.pdf`), and `PMC13625321` `MOESM5`. No individual-level participant data are deposited. Only medication classes with at least five patients are tabulated (without per-class control counts for imbalanced classes); zero small cells and zero raw IDs are printed.

## 1. Table S1 Imbalanced Medications (`>= 5` Patient Classes) & Doehring Opioid Calibration

| Medication class (`Table S1`) | Patients (`n = 28`) | Adjusted in models? |
|---|---:|:---:|
| Opioids | `5 / 28` (`17.9%`) | No |
| Antidepressants | `12 / 28` (`42.9%`) | No |
| Benzodiazepines / sedative-hypnotics | `7 / 28` (`25.0%`) | No |
| Gastrointestinal medications | `7 / 28` (`25.0%`) | No |
| Vitamins & supplements | `11 / 28` (`39.3%`) | No |

Medication use differed sharply between groups (see Table S1 of the article); vitamins and supplements were the only listed class with at least five users in controls (`7 / 26`, `26.9%`, exact Fisher `p = 0.3955`). Main-text keyword audit confirms `antidepressant = 0`, `benzodiazepine = 0`, and `cell composition / cell-type / EpiDISH = 0` occurrences across the article XML.

**Quantitative opioid-confounding calibration using Section 4.3's own cited Doehring et al. (2013) [Ref 22]:**
- Quoted benchmark in Section 4.3: chronic pain with opioids `15.81% ± 9.76` vs without opioids `12.23% ± 5.10` (`+3.58%` absolute; `+29.27%` relative).
- Observed Wyns et al. `OPRM1` mean difference (`Table 2`): `+0.524%` (`SE = 0.2312%`, `F = 5.136`, `p = 0.026`, HC baseline `4.349%`).
- **Model A (absolute `+3.58%` in the 5 opioid-using patients, `0%` disease effect):** `(5 / 28) × 3.58% = +0.639%` = **`122.0%`** of observed gap (residual `-0.115%`).
- **Model B (proportional `+29.27%` of `4.349%` = `+1.273%` in 5 users):** `(5 / 28) × 1.273% = +0.227%` = **`43.4%`** of observed gap (residual `+0.297%`, `t = 1.28`, **`p = 0.205` NS**).
- **Threshold for nullification:** An opioid shift of just `+0.33%` among those 5 users suffices to move the headline `p = 0.026` above `0.05`.

## 2. Table 2 Multiplicity (`BH-FDR`), Sign/CI Errors & Assay Noise (`Table S3`)

Methods 4.6 uses uncorrected Fisher's least significant difference (`LSD`). Applying Benjamini–Hochberg FDR across every natural testing family yields zero survivors at `5%`:

| Table 2 measure | Patients (`n = 28`) | Controls (`n = 26`) | Exact `PT - HC` | Printed diff (`95% CI`) | Error check | Raw `p` | `BH q` (all 6) | `BH q` (4 `OPRM1`) | `BH q` (3 CpGs) |
|---|---:|---:|---:|---|---|---:|---:|---:|---:|
| `Global 5mC` | `3.781 ± 0.053` | `3.721 ± 0.053` | `+0.060` | `+0.061 (-0.089–0.211)` | OK | `0.424` | `0.4240` | `--` | `--` |
| `Global 5hmC` | `0.106 ± 0.012` | `0.133 ± 0.012` | **`-0.027`** | **`+0.026 (-0.008–0.061)`** | **Sign flip** | `0.127` | `0.1905` | `--` | `--` |
| `OPRM1 CpG1` | `4.191 ± 0.167` | `3.880 ± 0.175` | `+0.311` | `+0.311 (0.795–-0.172)` | **Reversed CI** | `0.205` | `0.2460` | `0.2050` | `0.2050` |
| `OPRM1 CpG2` | `6.286 ± 0.259` | `5.458 ± 0.272` | `+0.828` | `+0.829 (0.076–1.581)` | OK | `0.031` | `0.0760` | `0.0507` | `0.0570` |
| `OPRM1 CpG3` | `4.132 ± 0.141` | `3.701 ± 0.147` | `+0.431` | `+0.432 (0.023–0.840)` | OK | `0.038` | `0.0760` | `0.0507` | `0.0570` |
| `OPRM1 mean` | `4.874 ± 0.158` | `4.349 ± 0.166` | `+0.525` | `+0.524 (0.065–0.983)` | OK | `0.026` | `0.0760` | `0.0507` | `--` |

- Non-redundant 3-test family (`Global 5mC`, `Global 5hmC`, `OPRM1 mean`): `q = [0.4240, 0.1905, 0.0780]` (`0 / 3 < 0.05`).
- **`Table S3` positive-control readings:** One pair of `OPRM1` positive-control readings across wells (`93.28%` and `94.57%`) differed by `1.29%` — larger than the `+0.524%` patient–control gap, though measured on assay control wells at a far higher methylation level (above `90%`, vs `4%–6%` in participants). For context, Polli et al.'s August 2026 EWAS (`PMC13625321`) powered for *"a mean between-group methylation difference of 2%"* (`3.82×` larger; its region-filtering thresholds sit in Supplementary Material S2 rather than the main text).

## 3. Clinical Nulls, Day-4 Non-Replication, Cross-Study EWAS & Reporting Checks

- **Clinical & QST links (`Tables 3–4`):** `0 / 6` associations reach significance (PCA symptom factor `beta = -0.269, p = 0.210`; CPT `p = 0.122`; HPT `p = 0.529`; PPT `p = 0.420`; C-CPM `p = 0.165`; H-CPM `p = 0.616`). Adding CPM (`Table 4`) lowers the group estimate by `12%`\* to `+0.460%` (`95% CI -0.011 to 0.930`, `p = 0.055` NS) — as the authors state, *"the between-group difference in methylation disappeared."*
- **Day-4 temporal instability (`Table 5`):** None of the three Day-1 `OPRM1–COMT` correlations (`S-COMT Amp2 r = -0.484, p < 0.001`; `S-COMT Amp3 p = 0.035`; `Exon IV p = 0.037`) replicates 4 days later (`p = 0.496`, `0.856`, `0.197`). Additionally, `MB-COMT Amp1` at T1 (`r = -0.188, p = 0.416`) implies `n ~ 21` rather than `54` (`p = 0.173` at `n = 54`), consistent with the failed `MB-COMTa` positive control noted in `Table S3`.
- **Cross-study lookup in Polli et al. (Aug 2026, `PMC13625321`):** Live scan of `12967_2026_8824_MOESM5_ESM.pdf` (`844` reported high-confidence DMRs across 5 sheets + `5,960` top `PC5`/`PC6` CpGs) shows `OPRM1`, `BDNF`, and `COMT` do not appear among the reported regions or top CpGs.
- **Chronology & miscited references:** Section 4.1 dates data collection from `August 2015` to `March 2017` while dating ethics approval (`ref. 2016/134`) to `8 July 2016` (11 months after recruitment began). `Ref 44` (cited for age/BMI epigenetics) is Alshehri et al. (2024) on sitting posture in low back pain; `Ref 56` (cited as `"Jones et al."` for 1–2% methylation relevance) is Linnstaedt et al. (2016) on `CRHBP` genetic variants.

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC12840744`:
- Sample-size framing & pain-modulation attenuation: sample size was *"primarily calculated to measure differences in OPRM1 methylation"*, and after adding CPM the authors state *"the between-group difference in methylation disappeared."*
- Three-CpG snapshot, blood vs CNS, and missing functional readouts: *"we analysed three CpG sites in the OPRM1 promoter region... this 'snapshot' approach is a limitation... we used epigenetic markers in peripheral blood cells as a measure for the epigenetic state in the central nervous system... no transcriptional (mRNA) or translational (protein) analyses were performed... not in a position to investigate OPRM1 polymorphisms."*
- Plate randomization (`Table S3` footnote): *"all samples are randomised, and the repeated measure design allowed us to test each subject twice."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):
- `Patients (28) vs HC (26)`: `MDE80 d = 0.777 SD` (`0.981 SD` Bonferroni-adjusted across 6 tests).
- Correlations `|r|`: pooled `N = 54` -> `0.373` | within patients `n = 28` -> `0.508`.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
