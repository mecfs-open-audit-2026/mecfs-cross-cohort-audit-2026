# Detailed Verification Notes — SomaScan Aptamer-Specificity Checks

Technical supplement to [README.md](README.md). All figures below reproduce via
[`reproduce.py`](reproduce.py) from China Kadoorie Biobank paired plasma
(`olink_overlap.csv`, `somascan_overlap.csv`, DOI `10.6084/m9.figshare.27931350`,
n = 3,976), CounterCOVID (`41467_2024_44986_MOESM6_ESM.xlsx`, DOI
`10.1038/s41467-024-44986-w`, n = 231, 98 events), and optional Eldjarn et al.
(*Nature* 2023, DOI `10.1038/s41586-023-06563-x`, `ST31`).

## 1. Collagen II (`15569-15`) vs Collagen I (`COL1A1`) in CKB (n = 3,976)

- `15569-15` (annotated `COL2A1`): Spearman +0.684 (rank 1 of 2,168) with Olink
  `COL1A1` vs +0.170 (rank 127) with Olink `COL2A1` (difference +0.514, 2,000-bootstrap
  95% CI +0.477 to +0.548).
- `18875-125` (second `COL2A1`-labeled aptamer): +0.005 (rank 2,037) with Olink
  `COL1A1` vs +0.756 (rank 1) with Olink `COL2A1`.
- Within SomaScan: `15569-15` correlates +0.896 with `11140-56` (`COL1A1`
  C-propeptide, itself +0.767 with Olink `COL1A1`) vs +0.171 with `18875-125`.
  N-propeptide `13484-69` correlates -0.018 with Olink `COL1A1`.
- Genetic check (`COL1A1 rs147266928`, `Asn1394Ser`, Eldjarn 2023 `ST31`): shifts
  `11140-56` (-2.77 SD) and `15569-15` (-2.41 SD) in Iceland vs divergent Olink
  effects in UK Biobank (+1.60 vs +0.10, p = 0.25).

## 2. Activated Protein C (`3758-68` vs `3758-63`) in CounterCOVID (n = 231, 98 Events)

- Day 2/3 log2 ratios relative to `2961-1` (`PROC`) predict day-9 adverse outcomes in
  opposite directions (numerator rho = -0.086):
  - `3758-68` / `2961-1`: OR = 2.30 (95% CI 1.50–3.53, p = 1.42e-04).
  - `3758-63` / `2961-1`: OR = 0.75 (95% CI 0.57–0.99, p = 4.02e-02).
  - Paired log-odds contrast: OR = 3.08 (95% CI 1.78–5.33, p = 5.92e-05).
  - Direct `3758-68` / `3758-63`: OR = 2.26 (95% CI 1.56–3.27).
  - Numerators alone: OR = 1.62 vs 0.52.
- Excluding prior intubated/dead (n = 207, 74 events): OR = 1.80 vs 0.84 (contrast
  OR = 2.14, 95% CI 1.27–3.58).
- In CKB paired plasma, Olink `PROC` correlates +0.173 with `3758-68`, +0.758 (rank 1
  of 2,168) with `3758-63`, and +0.573 (rank 1 of 2,168) with `2961-1` (ratio
  correlations -0.263 vs +0.528).

## 3. `5412-53` ("CD27") -> `HRG` Confirmation in CKB (n = 3,976)

- Cross-references [`../trial-assay-checks/`](../trial-assay-checks/).
- `5412-53` correlates +0.920 with `4996-66` (`HRG`), +0.412 (rank 1 of 2,168) with
  Olink `HRG`, and +0.025 (rank 1,472 of 2,168) with Olink `CD27` (difference +0.387,
  95% CI +0.344 to +0.427).
- Partial Spearman given `4996-66`: -0.051 vs Olink `HRG` and -0.002 vs Olink `CD27`.
