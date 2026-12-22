# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 37 standalone Python scripts that re-check published ME/CFS, fibromyalgia, and Long COVID papers directly against their open public data. Each folder has a short plain-English summary, a `reproduce.py` script that downloads and recomputes every number from scratch, and full technical tables in `DETAILS.md`.

*Transparency note:* These checks began as an AI-assisted audit of public datasets. Because AI-assisted reviews can make mistakes or overreach, every claim here is backed by code you can run yourself to verify or refute it. A null or underpowered check here does not rule out a modest or subgroup effect; see each folder for confidence intervals and power limits.

## Start here — 5 clearest findings

- **[Oxaloacetate trial (Cash et al., *Front Neurol* 2024)](oxaloacetate-2024-restore-me/)** — *Not supported.* Reported "intergroup p = 0.0039" was a within-arm test and all 7 spreadsheet formulas used one-sided tests; two-sided between-arm tests give p = 0.11 to 0.79 (mean fatigue difference -0.85 to +3.00 points of 11, so a benefit up to 3 points is not excluded).
- **[EpiSwitch blood test (Hunter et al., *J Transl Med* 2025/2026)](episwitch-2025-3dgenome/)** — *Confounded.* Reported 95.7% accuracy for an ME/CFS blood test, but all 47 patients came from one biobank while 41 of 61 controls came from the company's own archive, so biobank source cannot be separated from illness.
- **[Rapamycin trials (Simmaron, 2025–2026)](simmaron-2025-2026-rapamycin/)** — *Uncontrolled — clinical benefit not established.* Open-label trials lack a placebo arm (the primary limit); the authors noted no significant step-count change in a subset of unknown size (unreported in deposit), five Phase I follow-up scores were copied forward, and Phase II purine spike checks failed (three lab findings survive).
- **[Six open DNA-methylation series (blood and saliva, 2014–2026)](mecfs-methylation-ewas-6cohort-audit/)** — *Confounded.* Adjusting for white-blood-cell mix shrinks the 2014 (12,608 sites) and 2017 (1,191 sites) blood hits by over 80%, and pooling the unique blood donors leaves 0 hits in a model that also includes array-estimated age.
- **[PTPRN2 saliva biomarker (Chalder et al., *J Transl Med* 2026)](chalder-2026-ptprn2/)** — *Confounded.* The reported -22.0-point saliva methylation gap drops to -0.10 points (95% CI -2.5 to +2.3) in the raw scanner files and was created by a slide-wise correction that included diagnosis (11 of 14 slides held one group; a standard re-run does not reproduce the size, so the exact cause stays open).

## Main re-analyses (20 studies)

Ordered by importance. **Not supported** means statistical, coding, imputation, or data-leakage issues leave a headline figure unsupported on the public files as reported; **Confounded** means the claimed effect cannot be separated from unmixed batches, sample sources, scanner differences, or background signals; **Partial** means one headline figure shifts while other core findings hold.

| Study | Verdict | What the re-analysis found |
|---|---|---|
| [Beimers et al., *Sci Rep* (2026)](beimers-2026-longcovid-multiomics-n299/) | Confounded | Every primary patient RNA sample ran in one batch and controls in another, so the RNA model tracks batch (AUC 0.97 on 35 held-out follow-ups); proteomics plates were randomized, and 40 pooled lipids shift to 0 of 1,729 at 5% within-assay FDR. |
| [Choudhury et al., *eBioMedicine* (2026)](choudhury-2026-recover-hhv6-iga/) | Confounded | Long COVID sera bind scrambled control IgA peptides more strongly (p = 0.019); median background subtraction and two-sided testing move HHV-6 IgA to FDR 0.057 (mean p = 0.115) and 0 of 63 IgA peptides pass full-panel correction, while borderline HHV-4 IgA and HHV-1–3 IgG shifts remain. |
| [Hoheisel, Scheibenbogen et al. (2025)](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Confounded | 24 of 25 healthy controls ran on four days before any patients, and within-group day-to-day drift matches the reported autoantibody gap, leaving any true group difference unmeasured on shared plates. |
| [Yu et al., *Hum Brain Mapp* (2026)](yu-2026-mri/) | Confounded | More patients fell in a batch with MRI slices tilted ~30 degrees steeper; adjusting for slice angle shifts the brain white-matter difference from -0.39 to -0.09 SD (95% CI -0.41 to +0.25, leaving a modest deficit open). |
| [Xiong et al. / BioMapAI, *Nat Med* (2025)](biomap-2025-knn/) | Not supported (symptom scores) | 213 of 257 follow-up standing scores equal the mean of the 6 closest baseline surveys, 12 predicted scores mostly reflect diagnosis (weak severity signal in 3 of 6 models), and the external sheet shifts 591 labels (main classifier accuracy not tested here). |
| [Moustardas et al., *Nat Commun* (2026)](moustardas-2026-ocular-postcovid/) | Partial | Selecting features inside folds moves diagnostic AUC from 0.91 to at most ~0.74–0.75 (no gain shown over clinical measures alone), and tear-protein gaps shrink ~78% around one shared shift; corneal immune-cell and nerve findings hold, and clinical-only inside-fold AUC is ~0.75–0.78. |
| [Sardell et al. / PrecisionLife, *J Transl Med* (2026)](precisionlife-2026-combinatorial/) | Confounded | The 259 core ME/CFS genes are ~5x longer than average (listing rate rises 27-fold from shortest to longest tenth); adjusting for gene length moves neurological enrichment from OR 1.81 to 0.90 (p = 0.56) and accounts for most Long COVID overlap. |
| [Huang et al., *iScience* (2026)](huang-2026-ukb-nmr-mgwas/) | Not supported | Standard regression on the authors' full UK Biobank summary data moves 65 claimed gene-metabolite hits to 0 of 65 (0 of 4,050), tracing them to unequal covariate adjustment between patients and controls. |
| [Slaughter et al. / TarGene, *medRxiv* (2026)](targene-2026-gwas/) | Not supported | Exact tests on the preprint's own genotype counts move discovery hits from 15 to 0 and claimed replications from 7 to 0 (0 of 5 reach p < 0.05 in All of Us). |
| [Bello-Chavolla et al. / ENSANUT (2024)](ensanut-2022-pem/) | Partial | Removing a disability item shared with the PEM score moves the disability risk ratio from 3.16x to 1.19x (or 1.67x on a broader non-circular score, our re-computation), so a weaker link remains. |
| [Liu, Yang et al., *J Med Virol* (2025)](pxd054533-postcovid-plasma-subtypes/) | Confounded | Long COVID blood-protein subtypes show low 6–12 month stability within the same donor (kappa = 0.12) and track a platelet-related axis (r = 0.975) and missing-value fill (handling and biology cannot be separated). |
| [Vahdani et al. / ICanCME (2026)](icancme-2026-mirna/) | Confounded | Sample-code formats (collection site inferred, not stated) separate ME, POTS, and controls completely, while ME+POTS vs ME holds within one code format (AUC 0.81–0.90). |
| [Eguchi et al., *J Transl Med* (2026)](eguchi-2026-ev-mirna/) | Confounded | Reported 30x–65x vesicle microRNA differences track one overall-abundance axis of unknown cause (75% variance); 0 of 7 tested markers hold after adjusting for it, and 0 of 9 replicate in `GSE141770` (different platform and control type). |
| [Oda et al., *Cells* (2026)](pxd081034-charm-pbmc-ev-proteomics/) | Confounded | 97% of raw protein signal comes from skin keratin and serum-list proteins; paired tests across all 34 files yield 0 of 37 adjusted hits (changes below ~10-fold cannot be excluded). |
| [Huynh (2026) & Singh (2026) MRI studies](griffith-2026-mri-ml-noddi/) | Partial | In Singh, both ME/CFS clusters survive correction over 18 named maps but drop under 70/Bonferroni (fragile, not refuted; 3 Long COVID clusters hold); in Huynh, reported AUC is 0.86 while sex alone scores 0.69 and pre-CV selection yields ~0.87 on simulated noise. |
| [Ljungström / Oltra et al. (2026)](ljungstrom-2026-ev-alphascreen/) | Not supported | Duplicate lab wells were analyzed as separate patients with outlier trimming; person-level tests without trimming yield 0 of 60 adjusted hits. |
| [Espín, Yang et al. / CORSIP (2026)](corsip-2026-lc-metabolomics/) | Not supported | The blood-metabolite model was evaluated on the same 12 people used for feature selection (shuffled labels match ~1 in 8 times, p = 0.12); the NanoString gene panel reproduces. |
| [George et al., *Front Bioinform* (2026)](george-2026-kcn-repurposing/) | Not supported | Adding multiple-testing adjustment moves 715 unadjusted genes to 33 adjusted and 18 ion channels to 0 adjusted; network modules also reused the same filtering step. |
| [Cai et al., *Metabolites* (2025)](cai-2025-pasc-metabolite-ml/) | Confounded | Random control compounds were heavy lipids averaging 6x heavier than literature-listed Long COVID molecules, so molecular weight alone scores AUC 0.96 vs 0.98 on training (not a patient diagnostic test). |
| [Todorova, Maes et al., *IJMS* (2026)](todorova-2026-maes-classifier/) | Not supported | Age-adjusted tests use ~38 of 294 people (complete-case selection); controls are 15–18 years younger and age alone scores AUC 0.74–0.85 (vs headline 0.92), so biomarkers are not shown to add to age. |

## Studies with secondary-only or data-recording notes (9 studies)

In these nine papers, no problem was found with the authors' core conclusion (or it was not rerun where noted). Each script flags a specific secondary table, data-recording note, sub-analysis, or raw-file data-reuse caution.

| Study | Secondary issue, data-recording note, or reuse caution |
|---|---|
| [Han et al., *Commun Med* (2026)](han-2026-postcov-mirna-ratios/) | Both microRNA ratios stay lower in Long COVID across both PCR cohorts (-0.58 and -0.34 for miR-484/miR-126-3p) as the abstract reports, but deposited RNA-seq counts go the opposite way (+0.96 higher), contradicting one Discussion claim. |
| [Peluso et al. / AER002 RCT, *Nat Commun* (2026)](aer002-2026-natcommun-rct/) | Null primary trial outcomes reproduce (`WHO-DAS` p = 0.051); secondary proteomics pooled 6,204 model terms (3 reported hits -> 0 of 1,034 per contrast), the 10-person PET sub-study is too small to decide (change scores flat; baseline-adjusted lower in 4 regions, 0 adjusted), and Fig. 8 counts placebo responders differently than Fig. 2. |
| [Syed et al. / Hwang Lab WASF3, *PNAS* (2026)](hwang-2026-wasf3-brain/) | Mouse oxygen-use, cued-fear, and knockout-sugar results reproduce; secondary transgenic hippocampal metabolomics sits at chance (42 of 980 at p <= 0.05), and the Figure 3 summary sheet has four cell discrepancies (whether used in the figure is unknown). |
| [Walitt et al., *Nat Commun* (2024)](walitt-2024-muscle-rnaseq/) | No problem found in the muscle RNA comparison (0 of 15,617–16,107 genes pass correction); for raw-data reuse, 3 of 25 libraries carry over 10% foreign mitochondrial reads and 1 library's recorded sex disagrees with its RNA. |
| [UK Pace Me RCT, *Nat Commun* (2025)](paceme-2025-pem/) | Data-recording note (trial efficacy is not inferred): ~4 in 10 apparent recoveries on the screening item rest on severity 0 beside a frequent symptom, equally in both arms; adding month 1 shifts month-to-month swings from -2.53 to -0.95 (95% CI -3.09 to +1.17, no arm difference). |
| [Dibble et al., *BMC Res Notes* (2024)](dibble-2024-tcr/) | Data-reuse caution: no diagnosis difference detected in carry-over or cleaned diversity (the paper's own analysis was not rerun); 10.9% of public reads carry leftover Ion Torrent adapter sequences. |
| [Pednekar (*IEEE TBME* 2020) / Michigan HPA](michigan-hpa-2004-2020/) | A 2-hour clock-locked cortisol sawtooth is equal in patients and controls (p = 0.856; whether reported group differences survive removing it is untested), clusters estimated pulses before even hours, and Fig. 6 repeats the Energy plot. |
| [Baker et al., *Brain Commun* (2023)](baker-2023-twitch/) | No sign changes between the two tables (all 31 Table 2 patient z-scores are half of Table 1's values; whether any reported test used the halved values is unknown); a few negative fatigue rows yield negative twitch values whose cause is open. |
| [`get_GET` package (*Sports Med - Open* 2026)](cpet-get-2026/) | The first tangent candidate in `get_GET` does not depend on carbon dioxide (`VCO2`, max diff 1.5e-11, a property of the method; `VCO2` still enters preprocessing and fallbacks) and shifts 18–35 s if ramp ends are trimmed. |

## Cross-study references (3 modules)

Broader benchmarks summarizing outcomes across clinical trials or checking commonly cited assays.

| Reference | What it shows |
|---|---|
| [29 blinded Long COVID RCTs (2025–2026)](clinical-trials-2025-2026-benchmark/) | Of 29 listed Long COVID trials (no ME/CFS trial in table), 27 found no significant primary advantage; not a complete census (at least ten further published blinded trials, including republished REVIVE and ME/CFS solriamfetol, are not yet audited here). |
| [SomaScan aptamer checks (COL2A1, APC, CD27)](somascan-aptamer-checks/) | Three protein probes cited as ME/CFS markers each track a different protein or show opposite biology on orthogonal assays (`COL1A1`, `HRG`, opposing mortality sign). |
| [Trial & assay methodology checks](trial-assay-checks/) | Four quick checks: continuous vs binary `RituxME` scores show a 23-point gap (about half expected from dichotomizing alone), `DSQ-SF` coding choices, all 6 men landing in placebo in one trial, and `HRG` aptamer correlation. |

## How to run

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <folder-name>/reproduce.py
```

Most scripts finish in 2–25 seconds using live public downloads (a few larger archives take 1–12 minutes; see each folder's `README.md`). All scripts use public files only, never print participant IDs, and are released under the [MIT License](LICENSE) for research and methodological review — not clinical advice.
