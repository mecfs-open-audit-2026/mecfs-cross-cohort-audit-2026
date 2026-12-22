# SomaScan Aptamer-Specificity Checks

Target-label checks for three SomaScan aptamer families using China Kadoorie Biobank
paired plasma (n = 3,976; [`10.6084/m9.figshare.27931350`](https://doi.org/10.6084/m9.figshare.27931350)),
CounterCOVID (*Nat Commun* 2024, [`10.1038/s41467-024-44986-w`](https://doi.org/10.1038/s41467-024-44986-w),
n = 231), and optionally Eldjarn et al. (*Nature* 2023,
[`10.1038/s41586-023-06563-x`](https://doi.org/10.1038/s41586-023-06563-x), `ST31`).

## Summary

Aptamer proteomics platforms assign a gene label to each binding reagent, but some
aptamers bind a different protein or isoform than their label implies. Checking three
cited aptamer families in paired SomaScan–Olink plasma data and an acute COVID-19
cohort shows clear mismatches in all three: `15569-15` (labeled `COL2A1`, cartilage
collagen II) tracks type I collagen (`COL1A1`); two Activated Protein C aptamers
(`3758-68` and `3758-63`) predict day-9 COVID-19 outcomes in opposite directions; and
`5412-53` (labeled `CD27`) tracks histidine-rich glycoprotein (`HRG`) rather than
`CD27`.

## Main findings

In China Kadoorie Biobank (n = 3,976), SomaScan `15569-15` (labeled `COL2A1`)
correlates +0.684 (rank 1 of 2,168) with Olink `COL1A1` vs +0.170 (rank 127) with
Olink `COL2A1` (diff +0.514, 95% CI +0.477 to +0.548), and +0.896 with SomaScan
`11140-56` (`COL1A1` C-propeptide). A second `COL2A1` aptamer (`18875-125`) behaves as
labeled (+0.756 with Olink `COL2A1`; +0.005 with `COL1A1`). In Eldjarn et al.,
`COL1A1` variant `rs147266928` shifts both `11140-56` (-2.77 SD) and `15569-15`
(-2.41 SD) in Iceland.

In CounterCOVID (n = 231, 98 events), two Activated Protein C aptamers (`3758-68` and
`3758-63`) are uncorrelated (rho = -0.086) and predict day-9 adverse outcomes in
opposite directions as log2 ratios to `2961-1` (`PROC`): `3758-68` / `2961-1` gives
OR = 2.30 (p = 1.42e-4) vs `3758-63` / `2961-1` OR = 0.75 (p = 0.0402; paired contrast
OR = 3.08, p = 5.92e-5). The split holds excluding prior intubated/dead patients
(n = 207: OR 1.80 vs 0.84). In CKB, Olink `PROC` tracks `3758-63` (+0.758) far better
than `3758-68` (+0.173).

Confirming [`../trial-assay-checks/`](../trial-assay-checks/), SomaScan `5412-53`
(labeled `CD27`) in CKB correlates +0.920 with SomaScan `4996-66` (`HRG`) and +0.412
(rank 1) with Olink `HRG`, vs +0.025 (rank 1,472) with Olink `CD27` (diff +0.387);
conditioning on `4996-66` removes both correlations (-0.051 and -0.002).

| SomaScan aptamer (label) | Cohort | Primary finding |
|---|---|---|
| `15569-15` (`COL2A1`) | CKB (3,976) & Eldjarn | Tracks Olink `COL1A1` (+0.684) over `COL2A1` (+0.170); `COL1A1` variant -2.41 SD |
| `3758-68` vs `3758-63` (`PROC`) | CounterCOVID (231) & CKB | Opposite outcome ORs (2.30 vs 0.75; paired 3.08); Olink `PROC` +0.173 vs +0.758 |
| `5412-53` (`CD27`) | CKB (3,976) | Correlates +0.920 SomaScan `HRG`, +0.412 Olink `HRG`, +0.025 Olink `CD27` |

## What holds up and limits

Paired platform cohorts and genetic pQTLs flag reagent ambiguity without private
clinical records, though exact epitope confirmation requires mass spectrometry or
orthogonal immunoassays.

## Questions for the authors

1. Should studies citing `15569-15` (`COL2A1`) or `5412-53` (`CD27`) confirm target
   identity against orthogonal `COL1A1` and `HRG` assays?
2. Should SomaScan studies always report exact `SeqId`s rather than grouping reagents
   by gene symbol?

## Reproduce

Run [`reproduce.py`](reproduce.py). Full ranks, CIs, and sensitivity subsets are in
[DETAILS.md](DETAILS.md).

```bash
python reproduce.py --ckb-dir /path/to/ckb --countercovid-xlsx /path/to/41467_2024_44986_MOESM6_ESM.xlsx
# Add --download to fetch CounterCOVID (~29 MB) and optionally Eldjarn 2023 (~144 MB).
# Note: Figshare may return HTTP 403 to automated requests for CKB files; download manually from DOI 10.6084/m9.figshare.27931350.
```
