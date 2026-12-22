# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 37 standalone Python scripts checking technical,
statistical, and data-processing issues in published and pre-publication ME/CFS,
fibromyalgia, and Long COVID studies. Every script downloads or streams the
original public files directly (GEO, ENA/SRA, MassIVE, PRIDE, Dataverse,
Mendeley, Zenodo, Figshare, ClinicalTrials.gov, Springer Nature, PMC, and
GitHub) with no controlled-access data and no hardcoded answers. Each folder
holds a short `README.md` with an explicit verdict stating both what is
challenged and what holds up, a `reproduce.py` script that recomputes every
number from scratch, and a `DETAILS.md` file with full technical tables where
needed.

*Transparency note:* These checks began as an AI-assisted audit of public ME/CFS
datasets. Because AI-assisted reviews can make mistakes or overreach, every
check is paired with a standalone script running directly on the upstream public
files so any reader can verify or refute each number independently.

*Verdict labels:* Every module carries one of three explicit labels:
**Main claim affected** (a headline finding does not hold as reported on the
public files), **Secondary claim affected — main conclusion holds** (a
secondary table, biomarker sub-analysis, or reuse caveat needs correction while
the paper's core conclusion stands), or **Cross-study benchmark** (a multi-trial
or assay-level methodological reference).

## Start here (10 clearest findings)

| Module | Study | Verdict | Summary | Runtime |
|---|---|---|---|---|
| [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026) | Main claim affected | The 22-point saliva methylation gap at PTPRN2 is absent in raw scanner files (-0.10 points), tracing it to processing across unmixed slides. | 1–3 min |
| [`targene-2026-gwas/`](targene-2026-gwas/) | Slaughter et al., *medRxiv* v2 (2026) | Main claim affected | Exact tests on the preprint's own genotype counts overturn all 7 claimed replications (0 of 5 in All of Us reach p < 0.05). | 5 s |
| [`oxaloacetate-2024-restore-me/`](oxaloacetate-2024-restore-me/) | Cash et al., *Front Neurol* (2024) | Main claim affected | All 7 Excel formulas used one-sided tests (halving p-values), and the "intergroup p = 0.0039" was within-arm; placebo scored higher between arms. | 2 s |
| [`episwitch-2025-3dgenome/`](episwitch-2025-3dgenome/) | Hunter et al., *J Transl Med* (2025, 2026) | Main claim affected | All 47 cases came from one biobank while 41 of 61 controls came from the company's archive; the 2026 follow-up adds no samples or ME/CFS hubs. | 4 s |
| [`beimers-2026-longcovid-multiomics-n299/`](beimers-2026-longcovid-multiomics-n299/) | Beimers et al., *Sci Rep* (2026) | Main claim affected | Every primary patient RNA sample ran in one lab batch and controls in another; the classifier tracks batch (0.97 on 35 held-out follow-ups), unlike proteomics. | 5–12 min |
| [`biomap-2025-knn/`](biomap-2025-knn/) | Xiong et al., *Nat Med* (2025) | Main claim affected | Most follow-up standing scores (213 of 257) average 6 similar health surveys, 12 predicted scores act like one, and the external sheet shifts 591 labels. | 10–13 s |
| [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026) | Main claim affected | One scan batch tilted MRI slices ~30 degrees steeper (shifting controls -1.3 SD); adjusting for header angle cuts the gap from -0.39 to -0.09 SD. | 13 s |
| [`huang-2026-ukb-nmr-mgwas/`](huang-2026-ukb-nmr-mgwas/) | Huang et al., *iScience* (2026) | Main claim affected | Ordinary regression on the authors' full Mendeley stats gives 0 of 65 (0 of 4,050) gene-by-disease hits; unequal proxy conditioning drives the 65. | 3.5 min |
| [`han-2026-postcov-mirna-ratios/`](han-2026-postcov-mirna-ratios/) | Han et al., *Commun Med* (2026) | Main claim affected | Discovery RNA-seq and both PCR cohorts point in opposite directions (180-deg flip on all 4 miRNAs and both ratios); batch drift is 2.3–4.0x the disease gap. | 3 s |
| [`moustardas-2026-ocular-postcovid/`](moustardas-2026-ocular-postcovid/) | Moustardas et al., *Nat Commun* (2026) | Main claim affected | Nested CV cuts diagnostic AUC from 0.91 to 0.742 (no gain over corneal DCs alone, 0.751) and tear-load adjustment leaves 0 of 768 proteins; corneal DCs and nerves hold. | 25 s |

## All other checks (27 modules)

### Clinical trials and symptom studies

| Module | Study | Verdict | Summary |
|---|---|---|---|
| [`aer002-2026-natcommun-rct/`](aer002-2026-natcommun-rct/) | Peluso et al., *Nat Commun* (2026) | Secondary claim affected — main conclusion holds | Reproduces null Table 2 clinical outcomes (`WHO-DAS` p = 0.051); proteomics pooled 6,204 terms (0 of 1,034 per contrast), PET changes are flat, and Fig. 8 responder coding differs. |
| [`clinical-trials-2025-2026-benchmark/`](clinical-trials-2025-2026-benchmark/) | 29 core blinded RCTs (N = 4,244; 33 w/ prev, 6,409) | Cross-study benchmark | 27 of 29 core blinded chronic trials missed primary benefit; the other 2 are transient/sub-threshold or small per-protocol. |
| [`simmaron-2025-2026-rapamycin/`](simmaron-2025-2026-rapamycin/) | Ruan (2025) & Gile/Gottschalk (2026) | Main claim affected | Uncontrolled rapamycin trials have copied visits, omitted null step counts, and failed purine spike checks; `BECLIN-1` and PBMC reserve leads hold. |
| [`paceme-2025-pem/`](paceme-2025-pem/) | UK Pace Me RCT, *Nat Commun* (2025) | Main claim affected | 42%–56% of "recovered" PEM rows logged zero severity despite crashes; full-baseline app gap shrinks to -0.95 pts. |
| [`ensanut-2022-pem/`](ensanut-2022-pem/) | Bello-Chavolla et al. (2024) | Main claim affected | Reported 3.16x PEM-to-disability risk falls to 1.19x once the disability item leaves the PEM score (non-circular broad RR = 1.67). |
| [`trial-assay-checks/`](trial-assay-checks/) | Fluge; Jason; Systrom; Eldjarn | Cross-study benchmark | Four checks: continuous vs binary `RituxME` (~13 pts from dichotomizing), `DSQ-SF` coding, 6 of 6 men in placebo, and `HRG` aptamer correlation. |

### Proteomics, metabolomics, antibodies, and laboratory assays

| Module | Study | Verdict | Summary |
|---|---|---|---|
| [`choudhury-2026-recover-hhv6-iga/`](choudhury-2026-recover-hhv6-iga/) | Choudhury et al., *eBioMedicine* (2026) | Main claim affected | IgA binding to scrambled controls is higher in Long COVID (p = 0.019), leaving `HHV-6` linked to `HHV-8` (rho = 0.53); median subtraction + 2-sided FDR drops `HHV-6` IgA to 0.057 and 0 of 63 IgA peptides pass. |
| [`pxd081034-charm-pbmc-ev-proteomics/`](pxd081034-charm-pbmc-ev-proteomics/) | Oda et al., *Cells* (2026) | Main claim affected | Skin/serum carry-over is 97% of MS1 signal (92.5% spectra, 38% entries); 34-file paired tests give 0 of 37 adjusted hits. |
| [`corsip-2026-lc-metabolomics/`](corsip-2026-lc-metabolomics/) | Espín, Yang et al. (2026) | Main claim affected | Metabolomics reuses screening data on 12 people (shuffled labels match ~1 in 8, p = 0.12); NanoString reproduces though fragile to one record. |
| [`hwang-2026-wasf3-brain/`](hwang-2026-wasf3-brain/) | Syed et al. / Hwang Lab, *PNAS* (2026) | Secondary claim affected — main conclusion holds | Oxygen use, cued fear, and knockout sugars reproduce; Tg brain metabolites sit at chance (42 of 980 p <= 0.05) with 4 sheet errors. |
| [`scheibenbogen-2025-ebv-gpcr-autoantibodies/`](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Hoheisel, Scheibenbogen et al. (2025) | Main claim affected | 24 of 25 controls ran on four days before any patient in the protein-IgG assay, so day-to-day drift matches the reported group gap. |
| [`pxd054533-postcovid-plasma-subtypes/`](pxd054533-postcovid-plasma-subtypes/) | Liu, Yang et al., *J Med Virol* (2025) | Main claim affected | Same-donor subtype barely persists 6 to 12 months (kappa = 0.12); subtypes track platelet proteins (0.975) and floor-value fill. |
| [`ljungstrom-2026-ev-alphascreen/`](ljungstrom-2026-ev-alphascreen/) | Ljungström / Oltra et al. (2026) | Main claim affected | Treating duplicate wells as separate people and trimming outliers drive claims; person-level tests give 0 of 60 adjusted hits. |
| [`somascan-aptamer-checks/`](somascan-aptamer-checks/) | SomaScan COL2A1, APC, CD27 probes | Cross-study benchmark | Extending published low correlations, three cited aptamers track different targets (`COL1A1`, `HRG`, opposing mortality). |

### Gene expression, epigenetics, miRNA, and immune sequencing

| Module | Study | Verdict | Summary |
|---|---|---|---|
| [`mecfs-methylation-ewas-6cohort-audit/`](mecfs-methylation-ewas-6cohort-audit/) | All 6 open GEO methylation cohorts | Main claim affected | Deduplicating 333 arrays to 275 unique donors and adjusting for control neutrophil share (>80% shrinkage) leaves 0 blood hits. |
| [`eguchi-2026-ev-mirna/`](eguchi-2026-ev-mirna/) | Eguchi et al., *J Transl Med* (2026) | Main claim affected | 30x–65x vesicle miRNA gap tracks one low-RNA abundance axis (75% variance); 0 of 7 tested markers hold and 0 of 9 replicate in `GSE141770`. |
| [`icancme-2026-mirna/`](icancme-2026-mirna/) | Vahdani et al. (ICanCME, 2026) | Main claim affected | Sample-code format completely confounds ME vs POTS and POTS vs HC; ME+POTS vs ME holds at AUC 0.81–0.90 within one format. |
| [`george-2026-kcn-repurposing/`](george-2026-kcn-repurposing/) | George et al., *Front Bioinform* (2026) | Main claim affected | No multiple-testing control (33 of 715 genes, 0 of 18 ion channels, 2 of 970 terms pass adjusted columns) and circular WGCNA. |
| [`precisionlife-2026-combinatorial/`](precisionlife-2026-combinatorial/) | Sardell et al., *J Transl Med* (2026) | Main claim affected | A 27x gene-length bias accounts for all 259-gene pathway enrichments (neuro OR 0.90) and most Long COVID overlap. |
| [`dibble-2024-tcr/`](dibble-2024-tcr/) | Dibble et al., *BMC Res Notes* (2024) | Secondary claim affected — main conclusion holds | Main repertoire-diversity null holds; 10.9% of T-cell reads carry Ion-format adapters (caution for secondary shared-clonotype scans). |
| [`walitt-2024-muscle-rnaseq/`](walitt-2024-muscle-rnaseq/) | Walitt et al., *Nat Commun* (2024) | Secondary claim affected — main conclusion holds | Muscle gene-expression null holds (0 of 16,107 pass); 3 of 25 libraries carry 14%–53% foreign mitochondrial reads and 1 swaps sex. |

### Brain imaging, exercise physiology, and diagnostic models

| Module | Study | Verdict | Summary |
|---|---|---|---|
| [`michigan-hpa-2004-2020/`](michigan-hpa-2004-2020/) | Pednekar (*IEEE TBME* 2020) / Crofford | Secondary claim affected — main conclusion holds | Clock-locked 2-hour cortisol sawtooth is equal in patients and controls (p = 0.856) but concentrates estimated pulses before even hours; Fig. 6 repeats Energy. |
| [`griffith-2026-mri-ml-noddi/`](griffith-2026-mri-ml-noddi/) | Huynh (2026) & Singh (2026) | Main claim affected | Sex/age alone score 0.74 and pre-CV selection inflates noise to 0.87 in Huynh; Singh corrected only 11 hits (ME/CFS drops out, 3 Long COVID clusters hold). |
| [`cai-2025-pasc-metabolite-ml/`](cai-2025-pasc-metabolite-ml/) | Cai et al., *Metabolites* (2025) | Main claim affected | Heavy lipid controls (6x heavier) let weight alone score 0.96 vs 0.98 on training (test controls undeposited); chemical class differs too. |
| [`todorova-2026-maes-classifier/`](todorova-2026-maes-classifier/) | Todorova, Maes et al., *IJMS* (2026) | Main claim affected | Table 2 degrees of freedom imply 87% missing data (38 of 294); age alone (0.80) beats the Long COVID model (0.58). |
| [`baker-2023-twitch/`](baker-2023-twitch/) | Baker et al., *Brain Commun* (2023) | Secondary claim affected — main conclusion holds | Group directions hold, but all 31 Table 2 patient z-scores are half of Table 1 and 4 negative fatigue rows imply negative twitches. |
| [`cpet-get-2026/`](cpet-get-2026/) | `get_GET` (*Sports Med - Open*, 2026) | Secondary claim affected — main conclusion holds | Published gas-exchange threshold code algebraically ignores carbon dioxide (max diff 1.5e-11) and shifts 18–35 s if ramp ends are trimmed. |

## Quick start

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <module-folder>/reproduce.py
```

Most scripts finish in 2–25 seconds using live public downloads. A few stream
larger archives or take optional `--cache-dir` or `--data-dir` flags; see each
folder's `README.md` for exact commands, upstream DOIs, and runtimes.

## Scope and limits

All checks rely exclusively on public files and never print participant
identifiers; please cite the original publications. A null or underpowered check
in a small cohort does not rule out a modest treatment or biological effect.
Scripts are released under the [MIT License](LICENSE) for methodological
replication and scientific review only, not clinical or medical advice.
