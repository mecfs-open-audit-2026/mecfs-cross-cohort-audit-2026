# Post-COVID POTS Serum Proteomics Handling Audit (`PXD052725` / `PMC13832274`)

*Autonomic Neuroscience: Basic and Clinical* (May 2025),
[`PMC13832274`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13832274/), PRIDE
[`PXD052725`](https://www.ebi.ac.uk/pride/archive/projects/PXD052725). External public
references: Geyer et al. (*EMBO Mol Med* 2019,
[`PMC6835559`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6835559/), Table EV2
plasma-quality panels) and the Bergen ME/CFS SomaScan 7k serum cohort (Hoel et al.,
*Cell Reports Medicine* 2026,
[`PMC13006441`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13006441/), `mmc2.xlsx`,
N = 79).

## Summary

A May 2025 serum proteomics pilot compared 9 Post-COVID POTS patients with 9 healthy
controls, reporting 31 altered serum proteins (28 increased, 3 decreased) and a
14-protein network module (`M7`) as POTS biomarkers. Cross-checking the 28 upregulated
proteins against a pre-specified external reference panel of blood-processing quality
markers (Geyer et al. 2019) matches 12 of 28 upregulated proteins (42.9%) to platelet,
clotting, and red-blood-cell contamination lists, versus 0 of 3 downregulated proteins.
Because patients were recruited from the Johns Hopkins POTS Registry while controls
came from a separate NYU study, differences in blood clotting, centrifugation, or
freezing between hospitals cannot be separated from biological platelet activation
using the published tables.

## Main findings

Parsing the published XML confirms 31 Table 1 proteins (28 higher, 3 lower in POTS)
and 14 `M7` module proteins, along with separate institutional recruitment sources for
cases (Johns Hopkins POTS Registry) and controls (NYU School of Medicine). Matching
those 28 upregulated proteins against Geyer et al.'s 94-gene quality-control reference
(Table EV2) identifies 12 direct overlaps: 7 platelet proteins (`CFL1`, `FLNA`,
`PFN1`, `PLEK`, `TAGLN2`, `TLN1`, `TPM4`), 4 coagulation proteins (`F11`, `FGA`,
`GP1BA`, `SERPINA5`), and 1 red-blood-cell protein (`CA2`). Three of the 14 `M7`
module proteins sit on the Geyer panel (`GP1BA`, `TAGLN2`, `TLN1`), and several other
upregulated entries (`GP6`, `TREML1`, `COTL1`, `CNN2`, `PDLIM1`, `TUBA4A`) are also
platelet or cytoskeletal proteins.

To check how these proteins behave in independent human serum, we tested all 28
upregulated POTS proteins across the 7,326 SomaScan aptamers in the 79-person Bergen
ME/CFS serum cohort (`PMC13006441`). The 28 mapped aptamers (22 genes) show modest
enrichment for correlation with canonical platelet markers (`PF4`, `PPBP`, `THBS1`:
median r = +0.159 vs +0.005 background, one-sided Mann–Whitney p = 3.96e-4; `M7`
median r = +0.170, p = 2.97e-3) and red-blood-cell markers (median r = +0.125 vs
-0.005, p = 0.039). In that independent ME/CFS serum dataset (a different condition on
a different platform), 19 of the 22 mapped proteins are lower rather than higher in
patients (median -0.527 SD), while the Bergen platelet score itself does not differ
between ME/CFS and controls (p = 0.49).

| Audit check (`PMC13832274`, `PMC6835559`, `PMC13006441`) | Recomputed result |
|---|---|
| Table 1 hits (N = 9 vs 9) & recruitment sites | 31 proteins (28 up, 3 down); cases from Johns Hopkins, controls from NYU |
| Overlap with Geyer et al. (2019) quality panels (94 genes) | 12 of 28 (42.9%) up (7 platelet, 4 coagulation, 1 RBC); 0 of 3 down; 3 of 14 `M7` |
| Bergen serum platelet-marker correlation (28 aptamers / 22 genes) | Median r = +0.159 vs +0.005 background (p = 3.96e-4; 4/28 > 0.30, 6/28 < 0) |
| Bergen serum RBC-marker correlation | Median r = +0.125 vs -0.005 background (p = 0.039) |
| Direction in Bergen ME/CFS serum (other disease & platform) | 19 of 22 mapped proteins lower, not higher (median -0.527 SD; platelet score p = 0.49) |

## What holds up and limits

Because PRIDE `PXD052725` deposits large raw vendor archives (13.7 GB `.pdResult`,
13.9 GB `.msf`, and 24 `.raw` files) without a lightweight per-sample protein
intensity matrix, this check cannot evaluate per-sample handling drift directly.
Without single-site, double-spun platelet-poor EDTA plasma or matched clotting and
processing logs from both hospitals, the published tables cannot distinguish
pre-analytical site handling from true platelet activation in POTS. With only 9
patients and 9 controls, the 3 downregulated proteins (`IGHG4`, `IGHG2`, `SFTPB`) also
require independent single-site replication.

## Questions for the authors

1. Were blood-collection tubes, room-temperature clotting times, centrifugation
   speeds, time-to-freezing, and freeze-thaw cycles matched between the Johns Hopkins
   POTS cases and NYU healthy controls?
2. Do any of the 28 upregulated proteins or `M7` module proteins replicate in
   single-site, double-spun platelet-poor EDTA plasma (>= 2,500 x g)?
3. Will the team deposit a lightweight per-sample protein quantification table (with
   anonymized site and processing metadata) in `PXD052725` so pre-analytical
   sensitivity can be tested directly?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~12 s live download from PMC Open Access). Full
protein overlap lists, IRB identifiers, and Bergen correlation details are in
[DETAILS.md](DETAILS.md).

```bash
python pcpots-2026-serum-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
