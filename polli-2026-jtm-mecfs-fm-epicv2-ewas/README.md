# Polli et al. (2026): PBMC EPICv2 DNA-Methylation Axes in ME/CFS and Fibromyalgia Audit

Paper: Andrea Polli, Jolien Hendrix, Arne Wyns, Jente Van Campenhout, Sabine Allard, Joeri L. Aerts, Thessa Laeremans, Huanyu Xiong, Yanthe Buntinx, Joni Michiels, Jinane Ben Amar, Lode Godderis, Bernard Thienpont, and Jo Nijs, *Journal of Translational Medicine* (Aug 22, 2026; vol. 24, 1222), [DOI 10.1186/s12967-026-08824-5](https://doi.org/10.1186/s12967-026-08824-5) (`PMC13625321`, PMID `42811334`).  
Public data: `PMC13625321` XML, Springer `MOESM1–MOESM8`, and live ClinicalTrials.gov records (`NCT04378634` `EPIME`, `NCT06475859` `EPISIP`). Raw scanner files and participant-level betas are not deposited.  
Research use only; not clinical advice.

**Verdict:** **Confounded** (specifically for `PC5` separating ME/CFS from fibromyalgia; each study had its own matched controls) — as the authors state, ME/CFS came from `EPIME` and fibromyalgia from `EPISIP`, two studies run on separate plates in nearly separate two-year eras (overlapping only in April 2023).

Illness and study coincide completely across that comparison, with zero comparison of healthy controls across studies.

An approximate decomposition assigns 91%–99% of headline `PC5` symptom slopes to group means (rounding ranges 82%–101%\* and 87%–110%\*; within-group r CIs -0.10 to +0.19\* and -0.14 to +0.15\*, so small links are not excluded), smoking is omitted from sensitivity models despite linking to `PC6`, and 0 of 68 KEGG pathway tests pass 5% false-discovery adjustment.

`PC6` versus temporal pain summation retains an implied within-group link (~0.24, p = 0.0014), and without raw scanner files, project confounding on `PC5` stays unexcluded rather than settled.

## Summary

Polli and colleagues profiled blood DNA methylation on Illumina EPICv2 arrays in 188 women (73 controls, 71 ME/CFS, 44 fibromyalgia), reporting that component `PC5` separates ME/CFS and tracks post-exertional malaise and cognition while `PC6` tracks pain and immune pathways. Checking the published tables, supplements, and registries shows four major issues. As the authors state, ME/CFS patients came from `EPIME` (April 2021 to April 2023, Plates 1–2, with matched healthy controls) whereas fibromyalgia patients came from `EPISIP` (April 2023 to April 2025, Plates 3–4, also with matched healthy controls); the batch-correction covariate matrix is unspecified, the two studies' healthy controls are never compared, and six of the first eight components still separate groups (the authors themselves note that *"PC2, PC3, and PC7 were found significantly different between groups in the 3-group model, but showed no associations with clinical symptoms"*). Pooling patients and controls without a group term gives an approximate decomposition assigning 91.3% (rounding range 82%–101%\*) of the `PC5`–malaise slope and 98.6% (87%–110%\*) of the `PC5`–cognition slope to group means (within-group r CIs -0.10 to +0.19\* and -0.14 to +0.15\*, so small within-group links are not excluded; `PC6`–temporal summation retains a clear within-group link). Finally, cigarette pack-years associate with `PC6` after adjustment yet smoking is omitted from sensitivity models, and 0 of 68 KEGG pathway tests pass 5% false-discovery adjustment.

## Main findings

| Check (`PMC13625321`, `MOESM1–8`, `NCT04378634`/`NCT06475859`) | Paper reported | Public-file audit |
|---|---|---|
| Study, era & plate overlap | Two pooled studies (`EPIME` ME/CFS + matched HC; `EPISIP` FM + matched HC) corrected with ComBat | Illness and study coincide completely for ME/CFS vs FM (almost entirely separate 2021–2023 Plates 1–2 vs 2023–2025 Plates 3–4, overlapping Apr 2023); ComBat `mod` omitted; 0 control-vs-control checks; 6 of 8 top PCs separate groups (`PC2, PC3, PC7` null on symptoms, as authors state) |
| Pooled symptom links (N = 188) | `PC5`–PEM (r = 0.29), `PC5`–cognition (0.28), `PC6`–temporal summation (0.32) | Approximate decomposition assigns 91.3% (82%–101%\*) of `PC5`–PEM (within-group r = +0.048, CI -0.10 to +0.19\*, p = 0.52) and 98.6% (87%–110%\*) of `PC5`–cognition (+0.006, CI -0.14 to +0.15\*, p = 0.94; small links not excluded); `PC6`–pain 63%–89% group-driven; `PC6`–temporal summation 33.2% group-driven (r = +0.237, p = 0.0014) |
| Smoking confounding | Medication and comorbidity sensitivity models | `Pack years` links to `PC6` (p = 7.12e-4, FDR = 0.0137) and `PC8` (FDR = 0.0278); smoking is 15.9% in FM vs 6.8%–7.0% in HC/ME yet omitted from `MOESM8` models; smoking locus `F2RL3` hits `PC5` |
| Pathways & region calling | 591 `PC5` & 54 `PC6` regions; 6 `PC6` KEGG immune pathways | `DMRcate` ran with `fdr = 1`; 591 of 591 `PC5` regions are negative; 0 of 32 `PC5` and 0 of 36 `PC6` KEGG pathways pass 5% FDR (all 6 highlighted `PC6` immune pathways sit at FDR = 0.403); 0 of 149 CpG terms pass (while 453\* broad region-level GO terms pass; see [DETAILS.md](DETAILS.md)) |
| Reporting & candidate overlap | Results prints `"FDR-adjusted p"`; cites `OPRM1`, `BDNF`, `COMT` | Five printed `"FDR-adjusted"` p-values match raw unadjusted values (true FDR 0.003–0.034); Declarations cites a different ethics reference from Methods (`ref. 2016/134`); 0 of 844 regions and 0 of 5,960 top CpGs hit `OPRM1`, `BDNF`, or `COMT` (see [wyns-2026-ijms-mecfs-oprm1-methylation](../wyns-2026-ijms-mecfs-oprm1-methylation/)) |

## What holds up and limits

The authors transparently state that ME/CFS came from `EPIME` and fibromyalgia from `EPISIP` (each with its own matched healthy controls, so patient-versus-control contrasts lie partly within one study) and that `PC2`, `PC3`, and `PC7` separated groups without clinical associations; they also disclose the female-only cohort, cross-sectional design, lack of external validation, small per-component variance, absence of expression readouts, and attenuation of `PC6`–widespread pain after opioid adjustment, and note these axes are not validated biomarkers. `PC6` versus temporal pain summation retains an implied within-group link (~+0.24). Without raw scanner files, project confounding on `PC5` remains unexcluded rather than settled. At 80% power (two-sided alpha = 0.05), the sample detects group differences of 0.470 to 0.542 standard deviations and within-group correlations of |r| = 0.327 in ME/CFS or 0.412 in fibromyalgia.

## Questions for the authors

1. Did cross-project ComBat include a diagnostic-group covariate matrix (`mod`), and do `EPIME` and `EPISIP` healthy controls separate on `PC2`, `PC3`, `PC5`, `PC6`, `PC7`, `PC8`, or high-confidence regions?
2. Do `PC5` and `PC6` symptom slopes hold after adjusting for diagnostic group or within ME/CFS and fibromyalgia separately?
3. How do models shift when smoking and pack-years are added to `MOESM8`, and why were `KEGG_DMR_PC6` pathways at false-discovery rate (FDR) = 0.403 highlighted in the Abstract?
4. Could the de-identified EPICv2 matrix, study/plate labels, and analysis code be shared under controlled access?

## Reproduce

Runs cold in about 18 seconds (~134 MiB peak memory), downloading `PMC13625321` XML, six supplements, and live ClinicalTrials.gov JSONs (`NCT04378634`, `NCT06475859`). No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python polli-2026-jtm-mecfs-fm-epicv2-ewas/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
