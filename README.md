# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 37 standalone Python scripts that re-check published ME/CFS, fibromyalgia, and Long COVID papers directly against their open public data. Each folder has a short plain-English summary, a `reproduce.py` script that downloads and recomputes every number from scratch, and full technical tables in `DETAILS.md`.

*Transparency note:* These checks began as an AI-assisted audit of public datasets. Because AI-assisted reviews can make mistakes or overreach, every claim here is backed by code you can run yourself to verify or refute it.

## Start here — 5 clearest findings

- **[Oxaloacetate trial (Cash et al., *Front Neurol* 2024)](oxaloacetate-2024-restore-me/)** — *Not supported.* Widely cited as beating placebo for ME/CFS fatigue, but placebo patients actually improved more between groups; the headline p-value compared treated patients only to themselves, and every spreadsheet formula used one-sided tests.
- **[EpiSwitch blood test (Hunter et al., *J Transl Med* 2025/2026)](episwitch-2025-3dgenome/)** — *Confounded.* Marketed as a 96%-accurate ME/CFS blood test, but all 47 patients came from one biobank while 41 of 61 controls came from the company's own archive, so the test may simply separate sample sources.
- **[Rapamycin trials (Simmaron, 2025–2026)](simmaron-2025-2026-rapamycin/)** — *Not supported.* Uncontrolled trials driving off-label rapamycin use omit null step-count data, reuse identical visit numbers across months, and fail metabolite quality checks, leaving clinical benefit unverified (two lab markers hold).
- **[All 6 blood DNA-methylation studies (2014–2023)](mecfs-methylation-ewas-6cohort-audit/)** — *Confounded.* Removing duplicate participants across open cohorts and adjusting for normal white-blood-cell differences shrinks reported blood methylation signals by over 80%, leaving zero hits.
- **[PTPRN2 saliva biomarker (Chalder et al., *J Transl Med* 2026)](chalder-2026-ptprn2/)** — *Confounded.* The reported 22-point saliva methylation gap disappears in the raw scanner files (-0.10 points) because patients and controls were run on separate chips and shifted during processing.

## Other audits where the main claim is affected (22 studies)

Ordered by importance. **Not supported** means statistical, coding, imputation, or data-leakage errors overturn the headline result; **Confounded** means unmixed lab batches, sample sources, scanner differences, or background noise explain it.

| Study | Verdict | Why it changes the paper |
|---|---|---|
| [Beimers et al., *Sci Rep* (2026)](beimers-2026-longcovid-multiomics-n299/) | Confounded | Every primary patient RNA sample ran in one batch and controls in another, so the RNA classifier detects batch rather than Long COVID (proteomics was mixed). |
| [Choudhury et al., *eBioMedicine* (2026)](choudhury-2026-recover-hhv6-iga/) | Confounded | Patient antibodies also stick more to dummy scrambled peptides; subtracting typical background removes the claimed HHV-6 viral-reactivation signal. |
| [Hoheisel, Scheibenbogen et al. (2025)](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Confounded | 24 of 25 healthy controls were tested on four days before any patients, and normal day-to-day assay drift matches the reported autoantibody gap. |
| [Yu et al., *Hum Brain Mapp* (2026)](yu-2026-mri/) | Confounded | Patients were disproportionately scanned in a batch with MRI slices tilted 30 degrees steeper; comparing at the same angle removes most of the white-matter gap. |
| [Xiong et al. / BioMapAI, *Nat Med* (2025)](biomap-2025-knn/) | Not supported | 213 of 257 follow-up standing-test scores were filled in by averaging baseline surveys instead of measured, and the external validation sheet shifts 591 labels. |
| [Moustardas et al., *Nat Commun* (2026)](moustardas-2026-ocular-postcovid/) | Not supported | Removing data leakage drops the 91% diagnostic model to 74% (no better than eye-scan cells alone) and tear-concentration adjustment leaves zero proteins; corneal nerve and immune-cell changes hold. |
| [UK Pace Me RCT, *Nat Commun* (2025)](paceme-2025-pem/) | Not supported | About half of "recovered" entries logged zero crash severity despite reporting crashes; including all baseline patients shrinks the pacing-app gain to under one point. |
| [Sardell et al. / PrecisionLife, *J Transl Med* (2026)](precisionlife-2026-combinatorial/) | Confounded | The 259 nominated ME/CFS risk genes are 27 times longer than average; correcting for gene length removes the neurological pathway hits and most Long COVID overlap. |
| [Huang et al., *iScience* (2026)](huang-2026-ukb-nmr-mgwas/) | Not supported | Standard testing on the authors' own UK Biobank summary data gives 0 of 65 claimed gene-metabolite links; the hits came from adjusting patients and controls unequally. |
| [Han et al., *Commun Med* (2026)](han-2026-postcov-mirna-ratios/) | Not supported | The claimed microRNA biomarkers actually go up in sequencing and down in PCR (an exact 180-degree flip), and PCR batch drift is 2–4x larger than the disease gap. |
| [Slaughter et al. / TarGene, *medRxiv* (2026)](targene-2026-gwas/) | Not supported | Exact tests on the preprint's own genotype counts overturn all 7 claimed ME/CFS genetic replications (0 of 5 replicate in All of Us). |
| [Bello-Chavolla et al. / ENSANUT (2024)](ensanut-2022-pem/) | Not supported | The post-exertional malaise score included the disability question itself; removing that circular overlap cuts the claimed 3.2x disability risk to 1.2x–1.7x. |
| [Liu, Yang et al., *J Med Virol* (2025)](pxd054533-postcovid-plasma-subtypes/) | Confounded | Claimed Long COVID blood-protein subtypes rarely stay the same in the same patient 6–12 months later and mainly reflect platelet contamination and missing-value fill. |
| [Vahdani et al. / ICanCME (2026)](icancme-2026-mirna/) | Confounded | Sample-code formats completely separate ME/CFS, POTS, and controls by collection source, though ME/CFS+POTS vs ME/CFS holds within one consistent format. |
| [Eguchi et al., *J Transl Med* (2026)](eguchi-2026-ev-mirna/) | Confounded | Reported 30x–65x jumps in vesicle microRNAs track one global low-RNA yield artifact; none hold after adjusting for it or replicate in an independent cohort. |
| [Oda et al., *Cells* (2026)](pxd081034-charm-pbmc-ev-proteomics/) | Confounded | 97% of raw protein signal comes from skin keratin and culture-serum carry-over; paired tests across all 34 files leave zero adjusted hits. |
| [Huynh (2026) & Singh (2026) MRI studies](griffith-2026-mri-ml-noddi/) | Not supported | In Huynh, age/sex alone score 74% and data leakage turns noise into 87%; in Singh, correcting across all regions removes the ME/CFS hit while 3 Long COVID clusters hold. |
| [Ljungström / Oltra et al. (2026)](ljungstrom-2026-ev-alphascreen/) | Not supported | Duplicate lab wells were treated as separate patients and outliers were trimmed; person-level tests leave zero adjusted hits. |
| [Espín, Yang et al. / CORSIP (2026)](corsip-2026-lc-metabolomics/) | Not supported | The blood-metabolite test reused the same 12 people used to pick the markers (random labels match ~1 in 8 times); the NanoString gene panel reproduces. |
| [George et al., *Front Bioinform* (2026)](george-2026-kcn-repurposing/) | Not supported | Proposed potassium-channel drug repurposing skipped multiple-testing correction (0 of 18 ion channels survive adjustment) and double-dipped network modules. |
| [Cai et al., *Metabolites* (2025)](cai-2025-pasc-metabolite-ml/) | Confounded | Control compounds were heavy lipids averaging 6x heavier than patient compounds, so molecular weight alone nearly matches the machine-learning model. |
| [Todorova, Maes et al., *IJMS* (2026)](todorova-2026-maes-classifier/) | Not supported | Table 2 sample sizes imply 87% missing data (38 of 294 people), and age alone (80%) beats the reported Long COVID biomarker model (58%). |

## Studies where the main result holds (7 secondary-only notes)

In these seven papers, the authors' core conclusion stands. Each script flags a specific secondary table, sub-analysis, or raw-file trap worth knowing before reusing the data.

| Study | Secondary issue found (main result holds) |
|---|---|
| [Peluso et al. / AER002 RCT, *Nat Commun* (2026)](aer002-2026-natcommun-rct/) | Null primary trial outcomes reproduce; secondary proteomics pooled 6,204 model terms (0 of 1,034 pass per contrast), PET changes are flat, and Fig. 8 counts placebo responders differently than Fig. 2. |
| [Syed et al. / Hwang Lab WASF3, *PNAS* (2026)](hwang-2026-wasf3-brain/) | Mouse oxygen-use, cued-fear, and knockout-sugar results reproduce; secondary transgenic brain metabolomics sits at chance (42 of 980 at p <= 0.05) and Table 3 has 4 spreadsheet errors. |
| [Walitt et al., *Nat Commun* (2024)](walitt-2024-muscle-rnaseq/) | Null muscle gene-expression result holds; for raw-data reuse, 3 of 25 libraries carry 14%–53% foreign mitochondrial reads and 1 sample has a swapped sex label. |
| [Dibble et al., *BMC Res Notes* (2024)](dibble-2024-tcr/) | Null T-cell diversity result holds; 10.9% of sequencing reads carry leftover adapter sequences, which can distort secondary shared-clonotype re-analyses. |
| [Pednekar (*IEEE TBME* 2020) / Michigan HPA](michigan-hpa-2004-2020/) | Group cortisol comparisons hold (a 2-hour clock-locked sawtooth is equal in both groups), but that sawtooth clusters estimated pulses before even hours and Fig. 6 repeats the Energy plot. |
| [Baker et al., *Brain Commun* (2023)](baker-2023-twitch/) | Group directions hold, but all 31 Table 2 patient z-scores are half of Table 1's values and 4 negative fatigue rows imply physically impossible negative muscle twitches. |
| [`get_GET` package (*Sports Med - Open* 2026)](cpet-get-2026/) | The exercise-threshold tool works as a V-slope package, but its published formula algebraically cancels out carbon dioxide and shifts 18–35 s if ramp ends are trimmed. |

## Cross-study references (3 modules)

Broader benchmarks summarizing outcomes across clinical trials or checking commonly cited assays.

| Reference | What it shows |
|---|---|
| [29 blinded ME/CFS & Long COVID RCTs (2025–2026)](clinical-trials-2025-2026-benchmark/) | Across 29 blinded chronic trials (4,244 patients; 33 with prevention trials, 6,409 patients), 27 missed their primary benefit and the other 2 are transient/sub-threshold or small per-protocol results. |
| [SomaScan aptamer checks (COL2A1, APC, CD27)](somascan-aptamer-checks/) | Three protein probes cited as ME/CFS markers each track a different protein or show opposite biology on orthogonal assays. |
| [Trial & assay methodology checks](trial-assay-checks/) | Four quick checks: dichotomizing continuous `RituxME` scores causes ~13-point swings, `DSQ-SF` coding choices, all 6 men landing in placebo in one trial, and `HRG` aptamer correlation. |

## How to run

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <folder-name>/reproduce.py
```

Most scripts finish in 2–25 seconds using live public downloads (a few larger archives take 1–12 minutes; see each folder's `README.md`). All scripts use public files only, never print participant IDs, and are released under the [MIT License](LICENSE) for research and methodological review — not clinical advice.
