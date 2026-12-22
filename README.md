# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 53 standalone Python and R scripts checking technical,
statistical, and data-processing issues in published and pre-publication ME/CFS,
fibromyalgia, and Long COVID studies. Every script downloads or streams the
original public files directly (GEO, ENA/SRA, MassIVE, PRIDE, OpenNeuro,
Dataverse, Mendeley, Zenodo, OSF, ClinicalTrials.gov, PMC, and GitHub) with no
controlled-access data and no hardcoded answers. Each folder holds a short
`README.md` readable in a minute, a `reproduce.py` script that recomputes every
number from scratch, and a `DETAILS.md` file with full technical tables where
needed.

*Transparency note:* These checks began as an AI-assisted audit of public ME/CFS
datasets. Because AI-assisted reviews can make mistakes or overreach, every
check is paired with a standalone script running directly on the upstream public
files so any reader can verify or refute each number independently.

## Start here (9 clearest findings)

| Module | Study | Summary | Runtime |
|---|---|---|---|
| [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026) | The 22-point saliva methylation gap at PTPRN2 is absent in raw scanner files (-0.10 points), tracing it to processing across unmixed slides. | 1–3 min |
| [`targene-2026-gwas/`](targene-2026-gwas/) | Slaughter et al., *medRxiv* v2 (2026) | Exact tests on the preprint's own genotype counts overturn all 7 claimed replications (0 of 5 in All of Us reach p < 0.05). | 5 s |
| [`oxaloacetate-2024-restore-me/`](oxaloacetate-2024-restore-me/) | Cash et al., *Front Neurol* (2024) | All 7 Excel formulas used one-sided tests (halving p-values), and the "intergroup p = 0.0039" was within-arm; placebo scored higher between arms. | 2 s |
| [`episwitch-2025-3dgenome/`](episwitch-2025-3dgenome/) | Hunter et al., *J Transl Med* (2025, 2026) | All 47 cases came from one biobank while 41 of 61 controls came from the company's archive; the 2026 follow-up adds no samples and 0 of 10 ME/CFS hubs. | 4 s |
| [`beimers-2026-longcovid-multiomics-n299/`](beimers-2026-longcovid-multiomics-n299/) | Beimers et al., *Sci Rep* (2026) | Every primary patient RNA sample ran in one lab batch and controls in another; the classifier tracks batch (0.97 on 35 held-out follow-ups), unlike proteomics. | 5–12 min |
| [`biomap-2025-knn/`](biomap-2025-knn/) | Xiong et al., *Nat Med* (2025) | Most follow-up standing scores (213 of 257) average 6 similar health surveys, 12 predicted scores act like one, and the external sheet shifts 591 labels. | 10–13 s |
| [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026) | One scan batch tilted MRI slices ~30 degrees steeper (shifting controls -1.3 SD); adjusting for header angle cuts the gap from -0.39 to -0.09 SD. | 13 s |
| [`huang-2026-ukb-nmr-mgwas/`](huang-2026-ukb-nmr-mgwas/) | Huang et al., *iScience* (2026) | Ordinary regression on the authors' full Mendeley stats gives 0 of 65 (0 of 4,050) gene-by-disease hits; unequal proxy conditioning drives the 65. | 3.5 min |
| [`aer002-2026-natcommun-rct/`](aer002-2026-natcommun-rct/) | Peluso et al., *Nat Commun* (2026) | Reproduces null Table 2 clinical outcomes (`WHO-DAS` p = 0.051), shows proteomics pooled 6,204 model terms (0 of 1,034 per contrast), and checks PET and Fig. 8. | 4 s |

## All other checks (44 modules)

### Clinical trials and symptom studies

| Module | Study | Summary |
|---|---|---|
| [`clinical-trials-2025-2026-benchmark/`](clinical-trials-2025-2026-benchmark/) | 24 blinded RCTs (2025–2026, N = 3,402) | 23 of 24 blinded trials missed primary benefit; all 24 missed durable, clinically meaningful efficacy. |
| [`zenodo21570751-tpe-longcovid-rct/`](zenodo21570751-tpe-longcovid-rct/) | Bihariesingh-Sanchit et al. (2026) | Pilot sham plasma-exchange trial (N = 18; 80% power needs 1.44 SD) confirms 0 of 24 between-arm gains. |
| [`efgartigimod-2025-pcpots-rct/`](efgartigimod-2025-pcpots-rct/) | Efgartigimod & IVIG POTS trials | Anti-FcRn cut IgG by 75 points (N = 53) without changing symptoms (p = 0.32–0.78); 3.3x higher dropout. |
| [`niagen-2025-nr-rct/`](niagen-2025-nr-rct/) | Wu et al., *eClinicalMedicine* (2025) | Nicotinamide riboside missed all 14 primary endpoints with 3.1x dropout; open-label gains fit expectation. |
| [`simmaron-2025-2026-rapamycin/`](simmaron-2025-2026-rapamycin/) | Ruan (2025) & Gile/Gottschalk (2026) | Uncontrolled rapamycin trials have copied visits, omitted wearables, and failed spike checks; BECLIN-1 holds. |
| [`paceme-2025-pem/`](paceme-2025-pem/) | UK Pace Me RCT, *Nat Commun* (2025) | 42%–56% of "recovered" PEM rows logged zero severity despite crashes; full-baseline app gap is -0.95 pts. |
| [`ensanut-2022-pem/`](ensanut-2022-pem/) | Bello-Chavolla et al. (2024) | Reported 3.16x PEM-to-disability risk falls to 1.19x once the disability item leaves the PEM score. |
| [`trial-assay-checks/`](trial-assay-checks/) | Fluge; Jason; Systrom; Eldjarn | Four checks: continuous RituxME scoring, DSQ-SF coding, 6 of 6 men in placebo (Systrom), SomaScan HRG. |

### Proteomics, metabolomics, and laboratory assays

| Module | Study | Summary |
|---|---|---|
| [`pxd081034-charm-pbmc-ev-proteomics/`](pxd081034-charm-pbmc-ev-proteomics/) | Oda et al., *Cells* (2026) | Skin/serum carry-over is 97% of MS1 signal (92.5% spectra, 38% entries); 34-file paired tests give 0 of 37. |
| [`corsip-2026-lc-metabolomics/`](corsip-2026-lc-metabolomics/) | Espín, Yang et al. (2026) | NanoString reproduces but is fragile to one record; metabolomics reuses screening data (shuffled ~1 in 8). |
| [`hwang-2026-wasf3-brain/`](hwang-2026-wasf3-brain/) | Syed et al. / Hwang Lab, *PNAS* (2026) | Oxygen use and cued fear reproduce; Tg brain metabolites sit at chance (42 of 980 p <= 0.05) with 4 sheet errors. |
| [`scheibenbogen-2025-ebv-gpcr-autoantibodies/`](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Hoheisel, Scheibenbogen et al. (2025) | 24 of 25 controls ran on four days before any patient, so day-to-day drift matches the reported group gap. |
| [`pmc13826043-fm-drg-multiomics/`](pmc13826043-fm-drg-multiomics/) | Hall et al., *Neurobiol Pain* (2026) | Post-mortem nerve sheet uses undeclared one-tailed tests (0 of 335 two-tailed hits) with +10.3 BMI gap. |
| [`pxd059686-pcc-vitd-serum/`](pxd059686-pcc-vitd-serum/) | Xie et al., *J Proteome Res* (2025) | Open serum tables use unadjusted p < 0.05 with fewer hits than chance (0 of 336 adjusted) and 7.6% floor fill. |
| [`pxd054533-postcovid-plasma-subtypes/`](pxd054533-postcovid-plasma-subtypes/) | Liu, Yang et al., *J Med Virol* (2025) | 442 draws come from 226 donors with 12.8% minimum fill; platelet score and fill predict subtype S3 (0.97). |
| [`pcpots-2026-serum-proteomics/`](pcpots-2026-serum-proteomics/) | *Auton Neurosci* (2025, `PXD052725`) | 12 of 28 elevated POTS proteins match platelet/clotting panels; cases and controls came from two sites. |
| [`ljungstrom-2026-ev-alphascreen/`](ljungstrom-2026-ev-alphascreen/) | Ljungström / Oltra et al. (2026) | Treating duplicate wells as separate people and trimming outliers drive claims; person tests give 0 of 60. |
| [`somascan-aptamer-checks/`](somascan-aptamer-checks/) | SomaScan COL2A1, APC, CD27 probes | Three cited SomaScan probes track different proteins than labeled (`COL1A1`, `HRG`, opposing mortality). |
| [`vu-2023-ccr5/`](vu-2023-ccr5/) | Vu et al., *Cell Rep Med* (2024) | Platelet CCL5 ratios match CellChat v1.1.3's exact 7/4 identity whenever receptor expression is zero. |

### Gene expression, epigenetics, miRNA, and immune sequencing

| Module | Study | Summary |
|---|---|---|
| [`mecfs-methylation-ewas-6cohort-audit/`](mecfs-methylation-ewas-6cohort-audit/) | All 6 open GEO methylation cohorts | Deduplicating 333 arrays to 275 unique donors and adjusting for shipped-blood neutrophils leaves 0 blood hits. |
| [`gse339049-lc-monocyte-atac/`](gse339049-lc-monocyte-atac/) | Velthuijs et al. (`GSE339049`, 2026) | Severe IDs do not overlap controls, yet Mild sits halfway between groups; 8 of 10 Severe-vs-Mild hits are snRNAs. |
| [`gse221921-fm-blood-rnaseq/`](gse221921-fm-blood-rnaseq/) | Mohapatra et al., *Sci Rep* (2024) | Blood RNA-seq has a disclosed 51-point sex imbalance, 9 sex mismatches, and large blood-cell shifts. |
| [`gse297499-yale-csf-rnaseq/`](gse297499-yale-csf-rnaseq/) | Yale COVID Mind (`GSE297499`, 2026) | 71 of 85 extreme spinal-fluid genes are zero in one group; quality adjustment leaves 0 at 5% (236 at 10%). |
| [`gse350411-ont-pccfs-isoforms/`](gse350411-ont-pccfs-isoforms/) | Long-read PBMC RNA (`GSE350411`) | Inferred sex is 4F/1M vs 1F/4M despite "sex-matched" text, 99% of hits used raw p < 0.05, and sums diverge. |
| [`eguchi-2026-ev-mirna/`](eguchi-2026-ev-mirna/) | Eguchi et al., *J Transl Med* (2026) | 30x–65x vesicle miRNA gap tracks one low-RNA abundance axis (75% variance); 0 of 7 tested markers hold. |
| [`gse352406-icancme-discovery-mirna/`](gse352406-icancme-discovery-mirna/) | Vahdani et al. (`GSE352406`, 2026) | Pilot array screen (n = 5/group, 0 adjusted hits) has 10x–147x lower POTS RNA yield, inverted by scaling. |
| [`icancme-2026-mirna/`](icancme-2026-mirna/) | Vahdani et al. (ICanCME, 2026) | Reported 0.94–0.99 miRNA scores track Calgary-vs-Montreal site (0.85 within one group), age, sex, row shift. |
| [`john-2026-kcn-repurposing/`](john-2026-kcn-repurposing/) | John et al., *Front Bioinform* (2026) | R scripts leak diagnosis into batch removal and omit FDR (Dalfampridine q = 0.80); 5 of 7 KCN absent. |
| [`tate-2025-rrbs-methylation/`](tate-2025-rrbs-methylation/) | Peppercorn, Tate et al., *IJMS* (2025) | Both RRBS methylomes yield 0 complete-case adjusted hits (n = 5/group); PCA stops without pre-selection. |
| [`precisionlife-2026-combinatorial/`](precisionlife-2026-combinatorial/) | Sardell et al., *J Transl Med* (2026) | A 27x gene-length bias removes all 259-gene pathway enrichments once length is controlled (neuro OR 0.90). |
| [`dibble-2024-tcr/`](dibble-2024-tcr/) | Dibble et al., *BMC Res Notes* (2024) | 10.9% of T-cell receptor reads (96% of shared sequences) are carry-over contamination; balanced, null holds. |
| [`walitt-2024-muscle-rnaseq/`](walitt-2024-muscle-rnaseq/) | Walitt et al., *Nat Commun* (2024) | Three of 25 NIH muscle libraries carry 14%–53% foreign mitochondrial reads, one swaps sex, 0 of 16,107 pass. |

### Brain imaging, exercise physiology, and diagnostic models

| Module | Study | Summary |
|---|---|---|
| [`mwgch-2026-2day-cpet-osf-deposit/`](mwgch-2026-2day-cpet-osf-deposit/) | Bomans et al., *PLOS ONE* (2026) | All 13 of 13 Table 4 reliability rows reproduce after fixing shifted columns; notes missing IDs and 1-sided tests. |
| [`marinkovic-2023-pasc-mrs-gaba/`](marinkovic-2023-pasc-mrs-gaba/) | Marinkovic et al., *Brain Sci* (2023) | Adjusted brain GABA gap reproduces (p = 0.019, N = 38), but unadjusted GABA is p = 0.101 and rests on alcohol. |
| [`yu-2026-fmri-rrf/`](yu-2026-fmri-rrf/) | Qiang Yu (`zenodo:19078496`, 2026) | The same 30-degree MRI tilt (127 of 127 scans) hits Yu's fMRI release and removes all 264 adjusted voxels. |
| [`osf4t259-fm-eeg-type1ss/`](osf4t259-fm-eeg-type1ss/) | `OSF:4t259` fibromyalgia EEG (2026) | Putting diagnosis first in Jamovi MANCOVA outputs unadjusted Type-I tests; partial Type-III gives p = 0.295, 0.912. |
| [`michigan-hpa-2004-2020/`](michigan-hpa-2004-2020/) | Pednekar (*IEEE TBME* 2020) / Crofford | Average serum cortisol steps up at all 12 even hours and down at odd hours (equal in controls); Fig. 6 repeats Energy. |
| [`dti-alps-2026/`](dti-alps-2026/) | DTI-ALPS check (*Front Neurosci* 2026) | DTI-ALPS genetics closely track fiber shape (r = 0.83; mode R² 44.6%) with no detectable link to DecodeME. |
| [`openneuro-2026-neurocovid-audits/`](openneuro-2026-neurocovid-audits/) | OpenNeuro `ds005364` & `ds009198` | `ds005364` has a 355x scan-protocol split and 5.9-degree tilt; `ds009198` has a 14.8-year age gap and swaps. |
| [`griffith-2026-mri-ml-noddi/`](griffith-2026-mri-ml-noddi/) | Huynh (2026) & Singh (2026) | Sex/age alone score 0.74 and noise selection hits 0.87 in Huynh; Singh applied correction only to 11 hits. |
| [`cai-2025-pasc-metabolite-ml/`](cai-2025-pasc-metabolite-ml/) | Cai et al., *Metabolites* (2025) | Random lipid controls are 6x heavier than patient metabolites; molecular weight alone scores 0.96 vs 0.90 model. |
| [`todorova-2026-maes-classifier/`](todorova-2026-maes-classifier/) | Todorova, Maes et al., *IJMS* (2026) | Table 2 degrees of freedom imply 87% missing data (38 of 294); age alone (0.80) beats the Long COVID model (0.58). |
| [`baker-2023-twitch/`](baker-2023-twitch/) | Baker et al., *Brain Commun* (2023) | All 31 Table 2 patient z-scores are half of Table 1, and all 4 negative fatigue rows imply negative twitches. |
| [`cpet-get-2026/`](cpet-get-2026/) | `get_GET` (*Sports Med - Open*, 2026) | Published gas-exchange threshold code ignores carbon dioxide (max diff 1.5e-11) and shifts 18–35 s if trimmed. |

## Quick start

```bash
pip install -r requirements.txt
python <module-folder>/reproduce.py
```

Most scripts finish in 2–15 seconds using live public downloads. A few stream
larger archives or take optional `--cache-dir` or `--data-dir` flags (and
`vu-2023-ccr5/` adds an R script); see each folder's `README.md` for exact
commands, upstream DOIs, and runtimes.

## Scope and limits

All checks rely exclusively on public files and never print participant
identifiers; please cite the original publications. A null or underpowered check
in a small cohort does not rule out a modest treatment or biological effect.
Scripts are released under the [MIT License](LICENSE) for methodological
replication and scientific review only, not clinical or medical advice.
