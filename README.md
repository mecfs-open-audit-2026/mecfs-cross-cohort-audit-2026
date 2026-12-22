# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 37 standalone Python scripts that re-check published ME/CFS, fibromyalgia, and Long COVID papers directly against their open public data. Each folder has a short plain-English summary, a `reproduce.py` script that downloads and recomputes every number from scratch, and full technical tables in `DETAILS.md`.

*Transparency note:* These checks began as an AI-assisted audit of public datasets. Because AI-assisted reviews can make mistakes or overreach, every claim here is backed by code you can run yourself to verify or refute it. A null or underpowered check here does not rule out a modest or subgroup effect; see each folder for confidence intervals and power limits.

## Start here — 5 clearest findings

- **[Oxaloacetate trial (Cash et al., *Front Neurol* 2024)](oxaloacetate-2024-restore-me/)** — *Not supported.* No two-sided between-arm test supports a benefit over placebo (mean fatigue improvement favored oxaloacetate numerically, p = 0.11 to 0.79, difference -0.85 to +3.00 points of 11); the reported "intergroup p = 0.0039" was a within-arm test, all 7 spreadsheet formulas used one-sided tests, and a benefit up to 3 points of 11 is not excluded.
- **[EpiSwitch blood test (Hunter et al., *J Transl Med* 2025/2026)](episwitch-2025-3dgenome/)** — *Confounded.* Reported a 95.7%-accurate ME/CFS blood test, but all 47 patients came from one biobank while 41 of 61 controls came from the company's own archive, so biobank source cannot be separated from illness.
- **[Rapamycin trials (Simmaron, 2025–2026)](simmaron-2025-2026-rapamycin/)** — *Uncontrolled — clinical benefit not established.* Open-label trials lack a placebo control arm (the primary limit); the authors noted no significant step-count change in a subset of unknown size (unreported in deposit), five Phase I follow-up scores were copied forward, and Phase II purine spike checks failed (three lab findings survive).
- **[Six open DNA-methylation series (blood and saliva, 2014–2026)](mecfs-methylation-ewas-6cohort-audit/)** — *Confounded.* The 2014 and 2017 blood hits shrink by over 80% after cell-mix adjustment, and pooling the unique blood donors leaves zero hits in a model that also includes array-estimated age.
- **[PTPRN2 saliva biomarker (Chalder et al., *J Transl Med* 2026)](chalder-2026-ptprn2/)** — *Confounded.* The reported 22-point saliva methylation gap is absent in the raw scanner files (-0.10 points, 95% CI -2.5 to +2.3) and created by a slide-wise correction that had diagnosis in its model (11 of 14 slides held one group; a standard re-run on the deposited arrays does not reproduce the size, so the exact cause remains open).

## Other audits where a main claim is affected (20 studies)

Ordered by importance. **Not supported** means the audit found statistical, coding, imputation, or data-leakage problems leaving a headline result unsupported on the public files as reported; **Confounded** means the claimed effect cannot be separated from unmixed batches, sample sources, scanner differences, or background signals; **Partial** means one headline figure is affected while other core findings hold.

| Study | Verdict | Why it changes the paper |
|---|---|---|
| [Beimers et al., *Sci Rep* (2026)](beimers-2026-longcovid-multiomics-n299/) | Confounded | Every primary patient RNA sample ran in one batch and controls in another, so the RNA classifier cannot be separated from batch (proteomics plates were randomized). |
| [Choudhury et al., *eBioMedicine* (2026)](choudhury-2026-recover-hhv6-iga/) | Confounded | Reported elevated early HHV-6 IgA in Long COVID; patient sera also bind scrambled controls more strongly, and median subtraction with two-sided testing moves HHV-6 IgA to FDR 0.057 (borderline HHV-4 IgA and HHV-1–3 IgG shifts remain). |
| [Hoheisel, Scheibenbogen et al. (2025)](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Confounded | 24 of 25 healthy controls were tested on four days before any patients, and normal day-to-day assay drift matches the reported autoantibody gap (true difference neither confirmed nor ruled out). |
| [Yu et al., *Hum Brain Mapp* (2026)](yu-2026-mri/) | Confounded | Patients were disproportionately scanned in a batch with MRI slices tilted 30 degrees steeper; comparing at the same angle removes most of the white-matter gap (modest deficit still open). |
| [Xiong et al. / BioMapAI, *Nat Med* (2025)](biomap-2025-knn/) | Not supported (symptom scores) | Symptom-score prediction not supported (classifier accuracy not tested here): 213 of 257 follow-up standing-test scores equal the mean of the 6 participants with the closest baseline survey answers, 12 predicted scores mostly reflect diagnosis (with a weak overall-severity signal in 3 of 6 models), and the external sheet shifts 591 labels. |
| [Moustardas et al., *Nat Commun* (2026)](moustardas-2026-ocular-postcovid/) | Partial | The 0.91 diagnostic AUC is inflated by about 0.14–0.15 (at most about 0.74–0.75 with selection inside folds; proteins add nothing shown over clinical measures chosen the same way) and tear-protein differences shrink ~78% around one shared shift; corneal findings hold, and a clinical-only model with selection inside folds gives about 0.75–0.78. |
| [Sardell et al. / PrecisionLife, *J Transl Med* (2026)](precisionlife-2026-combinatorial/) | Confounded | The 259 nominated ME/CFS risk genes are about five times longer than the average gene (the chance of being listed rises 27-fold from the shortest to the longest tenth); correcting for gene length removes the neurological pathway hits and most Long COVID overlap. |
| [Huang et al., *iScience* (2026)](huang-2026-ukb-nmr-mgwas/) | Not supported | Standard testing on the authors' own UK Biobank summary data gives 0 of 65 claimed gene-metabolite links; the hits came from adjusting patients and controls unequally. |
| [Slaughter et al. / TarGene, *medRxiv* (2026)](targene-2026-gwas/) | Not supported | Exact tests on the preprint's own genotype counts leave 0 of 15 discovery and 0 of 7 claimed ME/CFS genetic replications (0 of 5 reach p < 0.05 in All of Us). |
| [Bello-Chavolla et al. / ENSANUT (2024)](ensanut-2022-pem/) | Partial | A circular item in the PEM score inflates the reported disability risk ratio (removing the overlap lowers it, though a link still holds). |
| [Liu, Yang et al., *J Med Virol* (2025)](pxd054533-postcovid-plasma-subtypes/) | Confounded | Claimed Long COVID blood-protein subtypes rarely stay the same in the same patient 6–12 months later and track a platelet-related axis and missing-value fill (handling and biology cannot be told apart). |
| [Vahdani et al. / ICanCME (2026)](icancme-2026-mirna/) | Confounded | Sample-code formats (collection site inferred, not stated in deposit) completely confound ME vs POTS and POTS vs controls, though ME+POTS vs ME holds within one code format. |
| [Eguchi et al., *J Transl Med* (2026)](eguchi-2026-ev-mirna/) | Confounded | Reported 30x–65x jumps in vesicle microRNAs track one overall-abundance axis of unknown cause (low-RNA comparison samples are the simplest account); none hold after adjusting for it or replicate in an independent cohort on a different platform and control type. |
| [Oda et al., *Cells* (2026)](pxd081034-charm-pbmc-ev-proteomics/) | Confounded | 97% of raw protein signal comes from skin keratin and serum-list proteins; paired tests across all 34 files leave zero adjusted hits (changes below ~10-fold cannot be excluded). |
| [Huynh (2026) & Singh (2026) MRI studies](griffith-2026-mri-ml-noddi/) | Partial | In Singh, the two ME/CFS clusters are fragile rather than refuted (surviving correction over the paper's 18 maps, not wider families, while 3 Long COVID clusters hold); in Huynh, sex/age alone separate groups strongly (sex-only AUC 0.69) and pre-CV selection yields ~0.87 on simulated noise. |
| [Ljungström / Oltra et al. (2026)](ljungstrom-2026-ev-alphascreen/) | Not supported | Duplicate lab wells were treated as separate patients and outliers were trimmed; person-level tests leave zero adjusted hits. |
| [Espín, Yang et al. / CORSIP (2026)](corsip-2026-lc-metabolomics/) | Not supported | The blood-metabolite test reused the same 12 people used to pick the markers (random labels match ~1 in 8 times); the NanoString gene panel reproduces. |
| [George et al., *Front Bioinform* (2026)](george-2026-kcn-repurposing/) | Not supported | Proposed potassium-channel drug repurposing skipped multiple-testing correction (0 of 18 ion channels survive adjustment) and double-dipped network modules. |
| [Cai et al., *Metabolites* (2025)](cai-2025-pasc-metabolite-ml/) | Confounded | Random control compounds were heavy lipids averaging 6x heavier than the literature-listed Long COVID molecules, so molecular weight alone nearly matches the model on the training set (not a patient diagnostic test). |
| [Todorova, Maes et al., *IJMS* (2026)](todorova-2026-maes-classifier/) | Not supported | The age-adjusted tests rest on about 38 of 294 people (complete-case selection); controls are 15 to 18 years younger and age alone gives AUC 0.74 to 0.85, so the classifiers are not shown to do more than separate older from younger people. |

## Studies with secondary-only or data-recording notes (9 studies)

In these nine papers, no problem was found with the authors' core conclusion (or it was not rerun where noted). Each script flags a specific secondary table, data-recording note, sub-analysis, or raw-file data-reuse caution.

| Study | Secondary issue, data-recording note, or reuse caution |
|---|---|
| [Han et al., *Commun Med* (2026)](han-2026-postcov-mirna-ratios/) | Both microRNA ratios stay lower in Long COVID across both PCR cohorts as the abstract reports, but the deposited RNA-seq counts contradict the Discussion's claim that miR-484/miR-126-3p was lower on both platforms. |
| [Peluso et al. / AER002 RCT, *Nat Commun* (2026)](aer002-2026-natcommun-rct/) | Null primary trial outcomes reproduce; secondary proteomics pooled 6,204 model terms (0 of 1,034 pass per contrast), the 10-person PET sub-study is too small to decide either way (spinal change scores flat; baseline-adjusted uptake lower in all 4 regions, none passing correction), and Fig. 8 counts placebo responders differently than Fig. 2. |
| [Syed et al. / Hwang Lab WASF3, *PNAS* (2026)](hwang-2026-wasf3-brain/) | Mouse oxygen-use, cued-fear, and knockout-sugar results reproduce; secondary transgenic hippocampal metabolomics sits at chance (42 of 980 at p <= 0.05), and the Figure 3 summary sheet has four cell discrepancies (whether those cells were used in the published figure is unknown). |
| [Walitt et al., *Nat Commun* (2024)](walitt-2024-muscle-rnaseq/) | No problem found in the muscle RNA comparison (0 of 15,617–16,107 genes pass correction); for raw-data reuse, 3 of 25 libraries carry over 10% foreign mitochondrial reads and 1 library's recorded sex disagrees with its RNA. |
| [UK Pace Me RCT, *Nat Commun* (2025)](paceme-2025-pem/) | Data-recording note (trial efficacy is not inferred): about four in ten apparent recoveries on the screening item rest on a severity of 0 beside a frequent symptom, equally in both arms; month-to-month swings do not differ between arms once the first month is included (-0.95, 95% CI -3.09 to +1.17). |
| [Dibble et al., *BMC Res Notes* (2024)](dibble-2024-tcr/) | Data-reuse caution: no diagnosis difference detected in carry-over or cleaned diversity (the paper's own analysis was not rerun); 10.9% of public reads carry leftover Ion Torrent adapter sequences. |
| [Pednekar (*IEEE TBME* 2020) / Michigan HPA](michigan-hpa-2004-2020/) | A 2-hour clock-locked cortisol sawtooth is equal in patients and controls (whether reported group differences survive removing it is untested), clusters estimated pulses before even hours, and Fig. 6 repeats the Energy plot. |
| [Baker et al., *Brain Commun* (2023)](baker-2023-twitch/) | No sign changes between the two tables (all 31 Table 2 patient z-scores are half of Table 1's values; whether any reported test used the halved values is not known); a few negative fatigue rows yield negative twitch values whose cause is open. |
| [`get_GET` package (*Sports Med - Open* 2026)](cpet-get-2026/) | The first tangent candidate in `get_GET` does not depend on carbon dioxide (`VCO2`, a property of the method; `VCO2` still enters preprocessing and fallbacks) and shifts 18–35 s if ramp ends are trimmed. |

## Cross-study references (3 modules)

Broader benchmarks summarizing outcomes across clinical trials or checking commonly cited assays.

| Reference | What it shows |
|---|---|
| [29 blinded Long COVID RCTs (2025–2026)](clinical-trials-2025-2026-benchmark/) | Of 29 listed Long COVID trials (no ME/CFS trial in table), 27 found no significant primary advantage; not a complete census (at least ten further published blinded trials, including republished REVIVE and ME/CFS solriamfetol, are not yet audited here). |
| [SomaScan aptamer checks (COL2A1, APC, CD27)](somascan-aptamer-checks/) | Three protein probes cited as ME/CFS markers each track a different protein or show opposite biology on orthogonal assays. |
| [Trial & assay methodology checks](trial-assay-checks/) | Four quick checks: continuous vs binary `RituxME` scores show a 23-point gap (about half expected from dichotomizing alone), `DSQ-SF` coding choices, all 6 men landing in placebo in one trial, and `HRG` aptamer correlation. |

## How to run

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <folder-name>/reproduce.py
```

Most scripts finish in 2–25 seconds using live public downloads (a few larger archives take 1–12 minutes; see each folder's `README.md`). All scripts use public files only, never print participant IDs, and are released under the [MIT License](LICENSE) for research and methodological review — not clinical advice.
