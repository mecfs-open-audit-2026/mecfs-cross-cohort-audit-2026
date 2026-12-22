# Post-COVID POTS Serum Proteomics (`PXD052725` / `PMC13832274`)

*Autonomic Neuroscience: Basic and Clinical* (April 2025 issue; published online
8 February 2025), DOI
[`10.1016/j.autneu.2025.103247`](https://doi.org/10.1016/j.autneu.2025.103247),
[`PMC13832274`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13832274/), journal
supplement (`mmc2.xlsx`), and PRIDE
[`PXD052725`](https://www.ebi.ac.uk/pride/archive/projects/PXD052725) (deposited
May 2025). External references: Geyer et al. (*EMBO Mol Med* 2019,
[`PMC6835559`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6835559/), Table EV2) and
the Bergen ME/CFS serum cohort (Hoel et al., *Cell Reports Medicine* 2026,
[`PMC13006441`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13006441/), `mmc2.xlsx`,
79 participants).

## Summary

A serum proteomics pilot compared 9 Post-COVID POTS patients with 9 healthy controls
and reported 31 altered proteins (28 higher, 3 lower) plus the 14 driving proteins of
the 94-protein network module `M7`. Against the 720 quantified proteins in the journal's
supplementary workbook (`mmc2.xlsx`), 12 of the 28 elevated proteins appear on a
pre-specified external list of blood-processing quality markers (Geyer et al. 2019),
against 2.8 expected by chance (p = 3.4e-6). The excess is mainly platelet proteins,
with no red-cell excess. Because patients came from the Johns Hopkins POTS Registry and
controls came from an NYU study, handling differences between sites cannot be separated
from biological platelet activation, though the study's own protein pattern does not
identify a specific handling fault.

## Main findings

Parsing the published XML and `mmc2.xlsx` (Tables S5 and S10) confirms 720 quantified
proteins, 31 significant hits (28 up, 3 down), and 94 proteins in module `M7` (of which
Table 2 highlights 14 driving proteins). Of the 720 quantified proteins, 72 (10.0%) sit
on Geyer et al.'s 94-gene blood-processing reference panels. Among the 28 elevated POTS
proteins, 12 overlap that list vs 2.8 expected (hypergeometric p = 3.4e-6): 7 platelet
proteins vs 1.0 expected (p = 2.4e-5), 4 coagulation proteins vs 1.2 expected
(p = 0.025), and 1 red-cell protein vs 0.8 expected (p = 0.57). Three of the 14 `M7`
driving proteins (and 29 of all 94 in full `M7`) sit on the Geyer list.

Per-sample values in `mmc2.xlsx` (`Table S5`) show a mixed pattern rather than one clear
processing artifact. The 26 quantified Geyer platelet proteins are elevated as a group
(+1.10 SD in POTS, permutation p = 0.034), yet three canonical secreted platelet-granule
markers are not raised: PF4 (log2FC -0.17, p = 0.12), PPBP (-0.12, p = 0.25), and THBS1
(+0.06, p = 0.58). The rise sits mainly in platelet cell-body proteins. The four
coagulation hits also mix plasma-vs-serum directions — FGA, F11, and SERPINA5 are
plasma-high while GP1BA is serum-high, yet all four rose — so the pattern does not
identify a specific handling fault.

In the independent 79-person Bergen ME/CFS serum cohort (`PMC13006441`, 7,326 aptamers),
the 28 aptamers mapping to 22 elevated POTS genes correlate modestly with a canonical
platelet score (median r = +0.159 vs +0.005 background, person-permutation one-sided
p = 0.030; `M7` driving proteins median r = +0.170, p = 0.033). Correlation with a
red-cell score does not pass 0.05 under person permutation (median r = +0.125 vs -0.005,
p = 0.053).

| Check (`PMC13832274`, `mmc2.xlsx`, `PMC6835559`, `PMC13006441`) | Recomputed result |
|---|---|
| Quantified proteins & hits (9 POTS vs 9 HC) | 720 tested; 31 hits (28 up, 3 down); Hopkins cases vs NYU controls |
| Geyer overlap vs 720-protein background (72/720 on list) | 12 of 28 up vs 2.8 expected (p = 3.4e-6); 29 of 94 in full `M7` (3 of 14 driving) |
| Geyer breakdown by panel (observed vs expected) | Platelet 7 vs 1.0 (p = 2.4e-5); coag 4 vs 1.2 (p = 0.025); RBC 1 vs 0.8 (p = 0.57) |
| Internal POTS marker pattern (`Table S5`) | Platelet panel +1.10 SD (p = 0.034); PF4 -0.17, PPBP -0.12, THBS1 +0.06; mixed coag polarity |
| Bergen serum correlation (person-permutation p) | Platelet r = +0.159 vs +0.005 (p = 0.030); RBC r = +0.125 vs -0.005 (p = 0.053) |

## What holds up and limits

The paper reports its recruitment sites and describes one serum protocol for both groups:
clotting at room temperature for at least 30 minutes, centrifugation at 1,300 x g for
10 minutes (up to 20 minutes), and storage at -80 °C. PRIDE `PXD052725` holds only vendor
files, but Tables S3 and S5 of `mmc2.xlsx` give the full per-sample protein table. The
paper does not give tube type, time to freezing, or freeze-thaw cycles, or say whether
both sites followed the protocol identically.

With 9 patients and 9 controls from two separate hospitals, neither site-level handling
differences nor true platelet activation can be excluded. Bergen profiles a different
illness (ME/CFS) on a different platform with no handling record, so its direction
neither supports nor contradicts the POTS result.

## Questions for the authors

1. Although one serum protocol is described, were tube type, exact clotting time, time
   to freezing, and freeze-thaw cycles identical across the Hopkins and NYU sites, and
   can anonymized processing details be shared?
2. Do the 28 elevated proteins or `M7` driving proteins replicate in single-site,
   double-spun platelet-poor EDTA plasma (>= 2,500 x g)?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~13 s live download). Full gene lists, IRB codes,
internal marker checks, and Bergen permutation details are in [DETAILS.md](DETAILS.md).

```bash
python3 pcpots-2026-serum-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
