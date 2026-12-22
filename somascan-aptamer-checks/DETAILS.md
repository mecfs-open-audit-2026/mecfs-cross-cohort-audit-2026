# Detailed Verification Notes — SomaScan Aptamer-Specificity Checks

Technical supplement to [README.md](README.md). All figures below reproduce via
[`reproduce.py`](reproduce.py) from China Kadoorie Biobank paired plasma (*Nature
Communications* 2025, DOI `10.1038/s41467-025-56935-2`; `olink_overlap.csv` and
`somascan_overlap.csv`, Figshare DOI `10.6084/m9.figshare.27931350`, n = 3,976),
CounterCOVID (`41467_2024_44986_MOESM6_ESM.xlsx`, DOI `10.1038/s41467-024-44986-w`,
n = 231, 98 events), and Eldjarn et al. (*Nature* 2023, DOI
`10.1038/s41586-023-06563-x`, `ST6`, `ST19`, `ST29`, `ST31`).

## 1. Published Source-Paper Context (Kadoorie 2025 & Eldjarn 2023)

- China Kadoorie Biobank (*Nat Commun* 2025, `10.1038/s41467-025-56935-2`) already
  publishes the low matched-pair correlations in Supplementary Data 1: +0.170 for
  `15569-15` vs Olink `COL2A1` and +0.025 for `5412-53` vs Olink `CD27`.
- Eldjarn et al. (*Nature* 2023) `ST6` reports Olink correlations of +0.159
  (p = 3.22e-09, SMP-norm; +0.274 non-SMP) for `SeqId.15569-15` (`COL2A1`) and -0.031
  (p = 0.239, SMP-norm; **+0.078**, p = 0.00284, non-SMP) for `SeqId.5412-53` (`CD27`).
- Across all 2,023 matched pairs in Eldjarn `ST6`, 672 (33.2%) correlate below 0.1. In
  `ST29`, Eldjarn et al. already classify both `15569_15` and `5412_53` in confidence
  tier 3 (lowest tier, no cis pQTL).
- Our cross-checks add which other protein (`COL1A1` or `HRG`) each reagent tracks.
  Correlation and genetics suggest what a reagent binds, but do not prove physical
  binding without direct biochemical assays.

## 2. Collagen II (`15569-15`) vs Collagen I (`COL1A1`) in Kadoorie (n = 3,976)

- `15569-15` (annotated `COL2A1`): Spearman +0.684 (rank 1 of 2,168) with Olink
  `COL1A1` vs +0.170 (rank 127) with Olink `COL2A1` (difference +0.514, 2,000-bootstrap
  95% CI +0.477 to +0.548).
- `18875-125` (second `COL2A1`-labeled aptamer): +0.005 (rank 2,037) with Olink
  `COL1A1` vs +0.756 (rank 1) with Olink `COL2A1`.
- Within SomaScan: `15569-15` correlates +0.896 with `11140-56` (`COL1A1` C-propeptide,
  itself +0.767 with Olink `COL1A1`) vs +0.171 with `18875-125`. N-propeptide
  `13484-69` correlates -0.018 with Olink `COL1A1`.
- Genetic check (`COL1A1 rs147266928`, `Asn1394Ser`, Eldjarn 2023 `ST31`): shifts
  `11140-56` (-2.77 SD) and `15569-15` (-2.41 SD) in Iceland vs divergent UK Biobank
  Olink effects (+1.60, p = 6.82e-57 vs +0.10, p = 0.251).

## 3. Activated Protein C (`3758-68` vs `3758-63`) in CounterCOVID (n = 231, 98 Events)

- Day 2/3 log2 ratios relative to `2961-1` (`PROC`) predict day-9 adverse outcomes in
  opposite directions (numerator rho = -0.086):
  - `3758-68` / `2961-1`: OR = 2.30 (95% CI 1.50–3.53, p = 1.42e-04).
  - `3758-63` / `2961-1`: OR = 0.75 (95% CI 0.57–0.99, p = 4.02e-02).
  - Paired log-odds contrast: OR = 3.08 (95% CI 1.78–5.33, p = 5.92e-05).
  - Direct `3758-68` / `3758-63`: OR = 2.26 (95% CI 1.56–3.27, p = 1.46e-05).
  - Numerators alone: OR = 1.62 vs 0.52.
- Excluding prior intubated/dead (n = 207, 74 events): OR = 1.80 vs 0.84 (contrast
  OR = 2.14, 95% CI 1.27–3.58, p = 4.01e-03).
- In Kadoorie paired plasma, Olink `PROC` correlates +0.173 (rank 261) with `3758-68`,
  +0.758 (rank 1 of 2,168) with `3758-63`, and +0.573 (rank 1 of 2,168) with `2961-1`
  (ratio correlations -0.263 vs +0.528).

## 4. `5412-53` ("CD27") -> `HRG` Link Across Eldjarn & Kadoorie (n = 3,976)

- Cross-references [`../trial-assay-checks/`](../trial-assay-checks/).
- In Eldjarn `ST19`, all 14 association signals for `5412_53` lie at one trans locus
  (`chr3_395`, near `HRG`) with zero cis signals near `CD27`. Because 170 aptamer
  assays share signals in the surrounding 1.4 Mb region (`chr3:185.9–187.3 Mb`,
  `HRG`/`KNG1`/`AHSG`/`FETUB` cluster), the locus alone casts doubt on the `CD27` label
  without identifying `HRG`.
- Kadoorie paired plasma supplies the specific `HRG` link: `5412-53` correlates +0.920
  with SomaScan `4996-66` (`HRG`), +0.412 (rank 1 of 2,168) with Olink `HRG` (`4996-66`
  itself correlates +0.467 with Olink `HRG`), and +0.025 (rank 1,472 of 2,168) with
  Olink `CD27` (difference +0.387, 95% CI +0.344 to +0.427).
- Partial Spearman given `4996-66`: -0.051 vs Olink `HRG` and -0.002 vs Olink `CD27`.
