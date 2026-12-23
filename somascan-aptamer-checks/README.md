# SomaScan Aptamer-Specificity Checks

Target-label checks for three SomaScan aptamer families using China Kadoorie Biobank
paired plasma (*Nature Communications* 2025,
[`10.1038/s41467-025-56935-2`](https://doi.org/10.1038/s41467-025-56935-2); open matrix
DOI [`10.6084/m9.figshare.27931350`](https://doi.org/10.6084/m9.figshare.27931350),
3,976 participants), CounterCOVID (*Nat Commun* 2024,
[`10.1038/s41467-024-44986-w`](https://doi.org/10.1038/s41467-024-44986-w), 231
participants), and Eldjarn et al. (*Nature* 2023,
[`10.1038/s41586-023-06563-x`](https://doi.org/10.1038/s41586-023-06563-x), `ST6`,
`ST19`, `ST29`, and `ST31`).

**Verdict:** **Reference** (cross-study benchmark) — extends published low cross-platform correlations for three SomaScan aptamer families (`COL2A1`, `CD27`, `APC`), identifying alternative targets (`COL1A1`, `HRG`, opposing mortality); biochemical binding requires direct experimental confirmation.

## Summary

Aptamer proteomics platforms assign a gene label to each binding reagent, but some
reagents track a different protein or isoform than their label implies. Low
cross-platform agreement for SomaScan `15569-15` (labeled COL2A1) and `5412-53`
(labeled CD27) was already published by the China Kadoorie Biobank and Eldjarn et al.
source papers; cross-checking against the full paired Olink panel adds which other
protein each reagent appears to track. In paired plasma, `15569-15` tracks type I
collagen (COL1A1) rather than cartilage collagen II (COL2A1), `5412-53` tracks
histidine-rich glycoprotein (HRG) rather than CD27, and two Activated Protein C
aptamers (`3758-68` and `3758-63`) predict day-9 COVID-19 outcomes in opposite
directions. Correlation and genetic signals suggest what a reagent binds, but do not
prove physical binding without direct biochemical assays.

## Main findings

In China Kadoorie Biobank paired plasma (3,976 participants, 2,168 Olink assays),
SomaScan `15569-15` (labeled COL2A1) correlates +0.684 (rank 1 of 2,168) with Olink
COL1A1 vs +0.170 (rank 127) with Olink COL2A1 (difference +0.514, 95% CI +0.477 to
+0.548), and +0.896 with SomaScan `11140-56` (COL1A1 C-propeptide). A second COL2A1
aptamer (`18875-125`) behaves as labeled (+0.756 with Olink COL2A1; +0.005 with COL1A1).
In Eldjarn et al. (`ST31`), the COL1A1 variant `rs147266928` shifts both `11140-56`
(-2.77 SD) and `15569-15` (-2.41 SD) in Iceland.

In CounterCOVID (231 passing day 2/3 samples, 98 adverse day-9 events), two Activated
Protein C aptamers (`3758-68` and `3758-63`) are uncorrelated (rho = -0.086) and
predict day-9 adverse outcomes in opposite directions as log2 ratios to `2961-1`
(PROC): `3758-68` / `2961-1` gives OR = 2.30 (p = 1.42e-4) vs `3758-63` / `2961-1`
OR = 0.75 (p = 0.040; paired contrast OR = 3.08, p = 5.92e-5). The split persists after
excluding patients already intubated or deceased (207 patients: OR 1.80 vs 0.84). In
Kadoorie paired plasma, Olink PROC tracks `3758-63` (+0.758) far better than `3758-68`
(+0.173).

Complementing [`../trial-assay-checks/`](../trial-assay-checks/), Eldjarn et al. (`ST6`,
`ST19`) show that SomaScan `5412-53` (labeled CD27) correlates -0.031 (p = 0.239,
SMP-normalized) and +0.078 (p = 0.003, non-SMP) with Olink CD27, and all of its genetic
signals lie at a single trans locus (14 variants at `chr3_395`, near HRG) with none
near CD27. Because 170 aptamers share signals across that 1.4 Mb region (HRG, KNG1,
AHSG, and FETUB cluster), the genetic locus alone casts doubt on the CD27 label without
pinpointing HRG. The Kadoorie paired plasma provides the specific HRG link: `5412-53`
correlates +0.920 with SomaScan `4996-66` (HRG) and +0.412 (rank 1 of 2,168) with Olink
HRG, vs +0.025 (rank 1,472) with Olink CD27 (difference +0.387); conditioning on
`4996-66` removes both correlations (-0.051 and -0.002).

| SomaScan aptamer (label) | Cohort | Primary finding |
|---|---|---|
| `15569-15` (COL2A1) | Kadoorie (3,976) & Eldjarn | Tracks Olink COL1A1 (+0.684) over COL2A1 (+0.170); COL1A1 variant -2.41 SD |
| `3758-68` vs `3758-63` (PROC) | CounterCOVID (231) & Kadoorie | Opposite outcome ORs (2.30 vs 0.75; paired 3.08); Olink PROC +0.173 vs +0.758 |
| `5412-53` (CD27) | Kadoorie (3,976) & Eldjarn | Kadoorie HRG +0.920 (SomaScan) / +0.412 (Olink) vs +0.025 CD27; 1 locus (`chr3_395`, 14 variants) |

## What holds up and limits

The low matched-target correlations were already published by the source papers:
Supplementary Data 1 of the China Kadoorie Biobank paper (*Nat Commun* 2025,
`10.1038/s41467-025-56935-2`) lists +0.170 for `15569-15` and +0.025 for `5412-53`, and
Eldjarn et al. already assign both aptamers to confidence tier 3 (`ST29`; 672 of 2,023
matched pairs in `ST6` correlate below 0.1). Our checks add which alternative proteins
each reagent appears to track. Correlation and genetics suggest what a reagent binds,
but do not prove physical target binding without mass spectrometry or orthogonal
immunoassays.

## Questions for the authors

1. Should studies citing `15569-15` (COL2A1) or `5412-53` (CD27) confirm target
   identity against orthogonal COL1A1 and HRG assays?
2. Should SomaScan studies report exact `SeqId`s alongside gene symbols so readers can
   distinguish reagents with divergent target profiles?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~42 s across all three datasets). Full ranks, CIs,
Eldjarn `ST6`/`ST19`/`ST29`/`ST31` numbers, and sensitivity subsets are in
[DETAILS.md](DETAILS.md).

```bash
python3 somascan-aptamer-checks/reproduce.py \
  --ckb-dir /path/to/ckb \
  --countercovid-xlsx /path/to/41467_2024_44986_MOESM6_ESM.xlsx \
  --eldjarn-xlsx /path/to/41586_2023_6563_MOESM3_ESM.xlsx
# Add --download to fetch CounterCOVID (~29 MB) and Eldjarn 2023 (~144 MB).
# Note: Figshare may return HTTP 403 to automated requests for CKB files; download manually from DOI 10.6084/m9.figshare.27931350.
```
