# Wyns, Polli, Nijs et al. (2026): OPRM1 Promoter Methylation in ME/CFS and Fibromyalgia Audit

Paper: Arne Wyns, Jolien Hendrix, Jente Van Campenhout, Yanthe Buntinx, Huan-Yu Xiong, Elke De Bruyne, Lode Godderis, Jo Nijs, David Rice, Daniel Chiang, and Andrea Polli, *International Journal of Molecular Sciences* (Jan 14, 2026; vol. 27, issue 2, 826), [DOI 10.3390/ijms27020826](https://doi.org/10.3390/ijms27020826) (`PMC12840744`, PMID `41596476`). Cross-referenced with Polli et al. (Aug 2026, `PMC13625321`; [polli-2026-jtm-mecfs-fm-epicv2-ewas](../polli-2026-jtm-mecfs-fm-epicv2-ewas/)).  
Public data: `PMC12840744` XML, MDPI supplementary PDF (`Tables S1` & `S3`), and `PMC13625321` `MOESM5`. No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — the +0.524% `OPRM1` promoter methylation gap (p = 0.026) is unadjusted for opioid use in 5 of 28 patients (plus 12 on antidepressants and 7 on benzodiazepines), where medication use differed sharply between groups (see Table S1 of the article), which alone explains 43%–122% of the gap under the authors' own cited opioid effect; 0 of 6 Table 2 tests pass 5% false-discovery adjustment, assay plate drift is 2.46× larger (1.29%), 0 of 6 clinical or pain-testing links hold, and `OPRM1` fails to replicate in Polli et al.'s N = 188 EWAS.

## Summary

Wyns and colleagues measured blood DNA methylation at three CpG sites in the mu-opioid receptor gene (`OPRM1`) across two visits in 28 women with ME/CFS and fibromyalgia and 26 controls (N = 54), reporting +0.524% higher mean methylation in patients (p = 0.026). Auditing the paper and supplementary tables uncovers four linked problems. Supplementary Table S1 shows 5 of 28 patients took opioids, 12 took antidepressants, and 7 took benzodiazepines, and medication use differed sharply between groups (see Table S1 of the article) — unadjusted in every model and omitted from Discussion and Limitations — even though Section 4.3 cites Doehring et al. (2013) for opioid-induced `OPRM1` hypermethylation (+3.58% absolute, +29.3% relative). Models used uncorrected Fisher's least significant difference, leaving 0 of 6 Table 2 tests significant after 5% false-discovery adjustment, with zero blood-cell adjustment. The +0.524% shift is 2.46× smaller than `Table S3`'s inter-plate `OPRM1` control variability (1.29%) and 3.82× below Polli 2026's 2% filter. Finally, 0 of 6 symptom or sensory-testing correlations reach significance, pain-modulation adjustment yields p = 0.055, and `OPRM1` has 0 of 844 regions in Polli et al.'s August 2026 EWAS.

## Main findings

| Check (`PMC12840744`, `Tables S1 & S3`, `PMC13625321`) | Paper reported | Public-file audit |
|---|---|---|
| Opioid & psychotropic confounding (`Table S1`) | Noted in Methods; omitted from models and Limitations | Patient counts >= 5: opioids 5/28, antidepressants 12/28, benzodiazepines 7/28, GI drugs 7/28; medication use differed sharply between groups (see Table S1 of the article); Doehring effect in 5 users predicts +0.639% (122% abs) or +0.227% (43% rel, residual p = 0.205 NS); zero blood-cell adjustment |
| Multiple testing (`Table 2`) | `"Corrected using the least significant difference method"` (p = 0.026) | Fisher's LSD is uncorrected; 5% BH-FDR leaves 0 of 6 all rows (min q = 0.076), 0 of 4 `OPRM1` (q = 0.0507), 0 of 3 CpGs (q = 0.057), and 0 of 3 non-redundant rows (q = 0.078) |
| Assay noise vs effect size (`Table S3`) | +0.524% (4.874% vs 4.349%) | `Table S3` `OPRM1` inter-plate positive control shifts 1.29% (93.28% vs 94.57%, 2.46× larger than +0.524%); Polli 2026 uses a 2.0% filter (3.82× larger) |
| Clinical links & replication | Deregulation of endogenous opioid pathway | 0 of 6 clinical/QST/CPM associations (symptom PCA beta = -0.269, p = 0.210); CPM adjustment shifts group p to 0.055 NS; 0 of 3 `COMT` correlations repeat at Day 4; 0 of 844 DMRs hit `OPRM1` in Polli 2026 (N = 188) |
| Reporting & chronology | Table 2 differences, ethics 2016/134, Refs 44 & 56 | `Global 5hmC` sign flip (-0.027 printed +0.026); `CpG1` reversed CI (0.795 to -0.172); Aug 2015 data collection precedes Jul 8, 2016 ethics approval by 11 months; Ref 44 (Alshehri 2024, sitting posture) and Ref 56 (Linnstaedt 2016, cited as `"Jones"`) miscited |

## What holds up and limits

The authors transparently published `Table S1` medication counts and `Table S3` positive controls, randomized plates with four-day repeated sampling (converting plate drift into random variance rather than systematic bias), and disclosed the three-CpG scope, blood-versus-brain gap, and missing mRNA, protein, and genotype readouts. Without individual-level data, we cannot directly test whether the five opioid users drove the +0.524% shift, though omitting opioid adjustment on the opioid-receptor promoter leaves the result confounded. At 80% power (two-sided alpha = 0.05), 28 patients versus 26 controls detects effects of 0.777 standard deviations nominally (0.981 Bonferroni-adjusted across 6 tests) and correlations of |r| = 0.373 pooled (0.508 within patients).

## Questions for the authors

1. What is the `OPRM1` methylation group difference and p-value after excluding the 5 opioid-using patients or adjusting for opioids, antidepressants, benzodiazepines, and blood-cell composition?
2. Why does `OPRM1` fail to appear among all 844 regions and 5,960 top CpGs in the group's larger August 2026 N = 188 EWAS (`PMC13625321`)?
3. Could the `Global 5hmC` sign flip, reversed `CpG1` CI, 11-month gap between August 2015 recruitment and July 2016 ethics approval (2016/134), and References 44 and 56 be clarified, and could de-identified data be shared under controlled access?

## Reproduce

Runs cold in about 16 seconds (~208 MiB peak RSS), downloading `PMC12840744` XML, the MDPI supplementary PDF, and `PMC13625321` `MOESM5` live. Only medication classes with at least five patients are printed (without per-class control counts for imbalanced classes); zero small cells and zero raw participant IDs are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python wyns-2026-ijms-mecfs-oprm1-methylation/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
