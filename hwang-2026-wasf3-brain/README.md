# Syed et al. / Hwang Lab (2026) — WASF3 Brain Metabolism & Behavior Audit (`PMC13732061`)

Syed et al. (Paul M. Hwang lab, NHLBI/NIH). *PNAS* (Oct/Nov 2026), PMID 42945241,
[`PMC13732061`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13732061/), DOI
[`10.1073/pnas.2617198123`](https://doi.org/10.1073/pnas.2617198123). Public data:
Figshare `34050537`
([`figshare.com/s/40162a666abbe33b0a6b`](https://figshare.com/s/40162a666abbe33b0a6b);
14 workbooks + 980-metabolite hippocampal dataset).

**Verdict:** **Main result holds** (secondary claim affected) — the paper's core respiration, tone-cued fear conditioning, and knockout upper-glycolysis results reproduce; overexpression hippocampal metabolomics sits at chance (42 of 980 nominal hits), and the Figure 3 summary sheet has four cell discrepancies (whether those cells were used in the published figure is unknown).

## Summary

Syed et al. reported that raising a stress-induced protein (`WASF3`) in mouse brain
lowers cellular oxygen consumption, shifts hippocampal sugar metabolism, and impairs
tone-cued fear memory, while removing `WASF3` reverses the respiration drop and raises
upper-glycolysis sugars. Recomputing every panel from the authors' Excel workbooks
confirms that the respiration results, tone-cued fear conditioning, and within-line
knockout sugar ordering all reproduce. However, whole-hippocampal metabolomics in the
overexpression mice yields no more nominal hits than expected by chance (42 of 980 vs
49 expected), the Figure 3 summary sheet has four cell discrepancies (whether those
cells were used in the published figure is unknown), and
neither glycolytic acid release (`ECAR`) nor contextual fear and 6-day maze tests
differ significantly.

## Main findings

Three core findings reproduce directly from the released spreadsheets. Cellular oxygen
consumption (`Fig 2C` Seahorse OCR) drops 46.6% in overexpressing mice (p = 0.0125)
and rises 61.4% in knockouts (p = 0.0126). Cued fear freezing falls in overexpressing
mice (`Fig 1i`, p = 0.0011) and rises in CMV-Cre knockouts vs CMV-Cre controls
(`Fig 4a`, p = 0.0117), while CRISPR knockouts match wild-type controls (p = 0.451).
Inside the knockout line alone, knockouts exceed heterozygotes nominally for fructose
6-phosphate (p = 0.0019), cytidine (p = 0.0041), and galactose 1-phosphate
(p = 0.0165), with monotonic `WT < HET < KO` order across upper-glycolysis sugars.

In whole-hippocampal metabolomics (`NHLB-01-25VW+`, 980 biochemicals, n = 5–6/group,
no males in `KO/HET`), overexpression ANOVA gives 42 of 980 hits at p <= 0.05 (vs 49
expected), and 0 of 17 Figure 3 glycolysis, TCA, or CoA metabolites reach p < 0.05 in
either sex (`F1,6BP` in females is p = 0.135 despite text citing depletion). Inside
the knockout line, `galactose 1-phosphate` (q = 0.020) and `cytidine` (q = 0.028) pass
false-discovery rate (FDR) while other upper-glycolytic sugars are nominal (q = 0.268–0.403). Because the two
wild-type control lines differ > 1.5-fold on 16.6% of metabolites (163 of 980) —
reflecting different ages (~6 mo vs ~12 wk) and strains — the lines cannot be compared
directly.

Checking the Figure 3 summary sheet (`Filter by name of compound `) against
`HEATMAP.XLSX` reveals four cell discrepancies (whether those cells were used in
the published figure is unknown): `Gal-1P` (`TG_F`) is blank vs 0.68, `F6P` (`TG_F`)
is stored as 0.04791667 (Excel `'1:09'` time serial) vs 0.69, `PEP` (`TG_F`) is 0.14
vs 0.74, and `F1,6BP` (`HET_F`) is text `'1,54'`. Glycolytic `ECAR`, contextual fear,
and the 6-day maze show no significant differences (wide CIs), and `Figure 1i.xlsx`
has 12 controls and 10 transgenic mice versus the legend's 10 per group.

| Panel / assay | Recomputed result | Audit note |
|---|---|---|
| `Fig 2C` Seahorse OCR / ECAR | OCR: Tg -46.6% (p = 0.0125), KO +61.4% (p = 0.0126) | OCR reproduces; ECAR not sig. (p = 0.166 / 0.967) |
| `Fig 1i` / `4a` cued fear | Tg -20.5 (p = 0.0011); CMV-Cre KO +25.2 (p = 0.0117) | Reproduces; CRISPR KO similar to WT (p = 0.451) |
| Contextual fear & `S2` maze | Contextual p = 0.295 / 0.098; maze p = 0.147–0.839 | Not sig.; `Fig 1i` deposit 12v10 vs legend 10v10 |
| Metabolomics `TG` vs `WT` | 42/980 p <= 0.05 (49 null); 0/17 Fig 3 hits | Lone q < 0.05 (`azelate`) flips direction by sex |
| Metabolomics `KO_F` vs `WT` | 97/976 p <= 0.05; 2 pass q < 0.05 (`Gal-1P`, `cytidine`) | Within-line `WT < HET < KO` ordering holds |
| Fig 3 tab vs `HEATMAP.XLSX` | 4 cell discrepancies (`Gal-1P`, `F6P`, `PEP`, `F1,6BP`) | Unknown whether those cells were used in the published figure |

## What holds up and limits

Respiration, cued fear conditioning, and within-line knockout sugar ordering hold up
cleanly, and the authors appropriately described `ECAR` as a trend, disclosed age and
strain differences in legends, and centered behavioral claims on cued freezing.
Individual per-mouse Metabolon peak areas are not deposited, and n = 5–6/group cannot
rule out moderate shifts. With null contextual/maze tests and lower male transgenic
open-field activity (`Fig S3`), hippocampal learning claims need larger replication
with locomotor controls.

## Questions for the authors

1. Were the transgenic (~6 mo) and knockout (~12 wk) cohorts run in separate Metabolon
   batches, and why does `Figure 1i.xlsx` have 12 controls vs the legend's 10?
2. Were the four discrepant summary cells (including `'1:09'` for `F6P`) used to draw
   Figure 3?
3. What mouse-level p-values result when `Fig 1f` ROIs are aggregated by mouse and
   `Fig 1h` blots are analyzed without per-blot control rescaling?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~3 s once downloaded). Full metabolomics, Western
blot, open-field, workbook-hygiene, and human genetics notes are in
[DETAILS.md](DETAILS.md).

```bash
python hwang-2026-wasf3-brain/reproduce.py
# If Figshare returns HTTP 403 to automated HTTP clients, download the public archive
# from https://figshare.com/s/40162a666abbe33b0a6b and pass --zip or --data-dir:
python hwang-2026-wasf3-brain/reproduce.py --zip /path/to/figshare_34050537.zip
python hwang-2026-wasf3-brain/reproduce.py --data-dir /path/to/extracted_source_data
```
