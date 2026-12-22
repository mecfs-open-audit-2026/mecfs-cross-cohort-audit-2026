# Public Raw-Data Audits of ME/CFS and Long COVID Studies

This repository contains 37 standalone Python scripts checking published and pre-publication ME/CFS, fibromyalgia, and Long COVID studies directly against their open public data (GEO, ENA/SRA, MassIVE, PRIDE, Dataverse, Mendeley, Zenodo, Figshare, ClinicalTrials.gov, Springer Nature, PMC, and GitHub). Nothing uses private data or hardcoded answers: each folder holds a short plain-English `README.md`, a `reproduce.py` script that recomputes every number from scratch, and a `DETAILS.md` file with full technical tables.

*Transparency note:* These checks began as an AI-assisted audit of public ME/CFS datasets. Because AI-assisted reviews can make mistakes or overreach, every check is paired with a standalone script running directly on the original public files so any reader can verify or refute each finding independently.

*How to read the verdicts:*
- **Not supported** — statistical, coding, imputation, or data-leakage errors overturn the headline claim on the public files.
- **Confounded** — unmixed lab batches, separate sample sources, scanner differences, cell-mix shifts, or background noise explain the headline signal.
- **Main result holds** — the paper's core conclusion stands; only a secondary table, sub-analysis, or raw-file reuse issue needs fixing.

## Main audits (27 modules, ordered by importance)

| Module | Study | Verdict | What the paper claimed and why this changes it |
|---|---|---|---|
| [`oxaloacetate-2024-restore-me/`](oxaloacetate-2024-restore-me/) | Cash et al., *Front Neurol* (2024) | Not supported | Claimed oxaloacetate significantly beat placebo for ME/CFS fatigue (p = 0.0039); that p-value compared treated patients only to themselves, all 7 Excel formulas halved p-values with one-sided tests, and placebo improved more between arms. |
| [`episwitch-2025-3dgenome/`](episwitch-2025-3dgenome/) | Hunter et al., *J Transl Med* (2025, 2026) | Confounded | Marketed a 96%-accurate blood test for ME/CFS; all 47 patients came from one biobank while 41 of 61 controls came from the company's own archive, so the test may simply separate sample sources. |
| [`simmaron-2025-2026-rapamycin/`](simmaron-2025-2026-rapamycin/) | Ruan (2025) & Gile/Gottschalk (2026) | Not supported | Claimed clinical improvement in open-label rapamycin trials; the posted data omit null step counts, copy visit values across months, and fail metabolite quality checks, leaving clinical benefit unverified (two lab markers hold). |
| [`mecfs-methylation-ewas-6cohort-audit/`](mecfs-methylation-ewas-6cohort-audit/) | All 6 open GEO methylation cohorts | Confounded | Multiple papers reported widespread blood DNA-methylation hits in ME/CFS; deduplicating 333 arrays to 275 unique people and adjusting for white-blood-cell mix shrinks signals by >80% and leaves 0 blood hits. |
| [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026) | Confounded | Claimed a 22-point saliva DNA-methylation marker at PTPRN2; the gap vanishes in the raw scanner files (-0.10 points) because patients and controls were run on separate chips and shifted during processing. |
| [`beimers-2026-longcovid-multiomics-n299/`](beimers-2026-longcovid-multiomics-n299/) | Beimers et al., *Sci Rep* (2026) | Confounded | Built an RNA-and-protein Long COVID classifier across 299 people; every primary patient RNA sample ran in one lab batch and controls in another, so the RNA model detects batch (0.97 on held-out follow-ups) rather than disease, unlike proteomics. |
| [`choudhury-2026-recover-hhv6-iga/`](choudhury-2026-recover-hhv6-iga/) | Choudhury et al., *eBioMedicine* (2026) | Confounded | Claimed elevated HHV-6 IgA antibodies prove viral reactivation in Long COVID; patient antibodies also stick more to dummy scrambled peptides, and subtracting typical background removes the HHV-6 signal (0 of 63 IgA peptides survive). |
| [`scheibenbogen-2025-ebv-gpcr-autoantibodies/`](scheibenbogen-2025-ebv-gpcr-autoantibodies/) | Hoheisel, Scheibenbogen et al. (2025) | Confounded | Reported elevated GPCR autoantibodies in ME/CFS; 24 of 25 healthy controls were assayed on four days before any patient was tested, and day-to-day lab drift is as large as the reported disease gap. |
| [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026) | Confounded | Claimed brain white-matter damage on MRI; patients were disproportionately scanned in a batch whose image slices were tilted ~30 degrees steeper, and adjusting for slice angle removes most of the gap (-0.39 to -0.09 SD). |
| [`biomap-2025-knn/`](biomap-2025-knn/) | Xiong et al., *Nat Med* (2025) | Not supported | Claimed an AI model predicted follow-up standing-test scores; 213 of 257 follow-up values were filled in by averaging 6 baseline surveys instead of measured, 12 predicted scores act like one, and the external check shifts 591 labels. |
| [`moustardas-2026-ocular-postcovid/`](moustardas-2026-ocular-postcovid/) | Moustardas et al., *Nat Commun* (2026) | Not supported | Claimed a 91%-accurate eye-and-tear diagnostic model and tear protein markers; removing data leakage drops accuracy to 74% (no better than eye-scan immune cells alone) and adjusting for dry-eye tear concentration leaves 0 of 768 proteins, though corneal immune-cell and nerve changes hold. |
| [`paceme-2025-pem/`](paceme-2025-pem/) | UK Pace Me RCT, *Nat Commun* (2025) | Not supported | Claimed a pacing app reduced post-exertional crash severity; 42%–56% of "recovered" rows logged zero severity despite reporting crashes, and including all baseline patients shrinks the app benefit to -0.95 points. |
| [`precisionlife-2026-combinatorial/`](precisionlife-2026-combinatorial/) | Sardell et al., *J Transl Med* (2026) | Confounded | Claimed 259 ME/CFS risk genes enriched in neurological pathways and Long COVID; the selected genes are 27 times longer than average, and correcting for gene length eliminates the pathway enrichments and most Long COVID overlap. |
| [`huang-2026-ukb-nmr-mgwas/`](huang-2026-ukb-nmr-mgwas/) | Huang et al., *iScience* (2026) | Not supported | Claimed 65 ME/CFS-specific gene-metabolite links in UK Biobank; running standard regression on the authors' own full statistics gives 0 of 65 (0 of 4,050), showing the hits came from adjusting patient and control genetic data unequally. |
| [`han-2026-postcov-mirna-ratios/`](han-2026-postcov-mirna-ratios/) | Han et al., *Commun Med* (2026) | Not supported | Claimed two blood microRNA ratios were consistently lower in Long COVID across sequencing and PCR; in the deposited files they actually go up in sequencing and down in PCR (a 180-degree flip on all 4 microRNAs), and PCR batch drift is 2.3–4.0x larger than the disease gap. |
| [`targene-2026-gwas/`](targene-2026-gwas/) | Slaughter et al., *medRxiv* v2 (2026) | Not supported | Claimed 7 new replicated ME/CFS genetic risk variants across UK Biobank and All of Us; exact tests on the preprint's own genotype counts overturn all 7 (0 of 5 in All of Us reach p < 0.05). |
| [`ensanut-2022-pem/`](ensanut-2022-pem/) | Bello-Chavolla et al. (2024) | Not supported | Claimed post-exertional malaise raised disability risk 3.16-fold; the PEM definition included the disability question itself, and removing that overlap drops the risk ratio to 1.19x (or 1.67x on a broader non-circular score). |
| [`pxd054533-postcovid-plasma-subtypes/`](pxd054533-postcovid-plasma-subtypes/) | Liu, Yang et al., *J Med Virol* (2025) | Confounded | Claimed stable blood-protein subtypes of Long COVID; the same person rarely stays in the same subtype 6 to 12 months later (agreement 0.12), because the clusters mainly track platelet contamination (r = 0.975) and missing-value fill. |
| [`icancme-2026-mirna/`](icancme-2026-mirna/) | Vahdani et al. (ICanCME, 2026) | Confounded | Claimed blood microRNAs distinguish ME/CFS from POTS and healthy controls; sample-ID naming splits the groups completely across collection sources, though ME/CFS+POTS vs ME/CFS holds within one consistent format (AUC 0.81–0.90). |
| [`eguchi-2026-ev-mirna/`](eguchi-2026-ev-mirna/) | Eguchi et al., *J Transl Med* (2026) | Confounded | Claimed 30x–65x jumps in vesicle microRNAs as ME/CFS markers; the signal tracks one global low-RNA yield axis (75% of variance), 0 of 7 markers hold after adjusting for it, and 0 of 9 replicate in an independent cohort (`GSE141770`). |
| [`pxd081034-charm-pbmc-ev-proteomics/`](pxd081034-charm-pbmc-ev-proteomics/) | Oda et al., *Cells* (2026) | Confounded | Claimed blood-vesicle proteins track ME/CFS symptom changes; 97% of raw protein signal comes from skin keratin and culture-serum carry-over, and paired tests across all 34 files leave 0 of 37 adjusted hits. |
| [`griffith-2026-mri-ml-noddi/`](griffith-2026-mri-ml-noddi/) | Huynh (2026) & Singh (2026) | Not supported | Claimed MRI brain classifiers (Huynh) and white-matter lesions (Singh); in Huynh, age/sex alone score 0.74 and selecting features before cross-validation turns random noise into 0.87; in Singh, correcting across all regions removes the ME/CFS hit while 3 Long COVID clusters hold. |
| [`ljungstrom-2026-ev-alphascreen/`](ljungstrom-2026-ev-alphascreen/) | Ljungström / Oltra et al. (2026) | Not supported | Claimed vesicle-marker differences in severe ME/CFS; the analysis treated duplicate lab wells as separate patients and trimmed outliers, and person-level tests leave 0 of 60 adjusted hits. |
| [`corsip-2026-lc-metabolomics/`](corsip-2026-lc-metabolomics/) | Espín, Yang et al. (2026) | Not supported | Claimed blood metabolite and gene markers of Long COVID; the metabolite test reused the same 12 people used to pick the markers (random labels match ~1 in 8 times, p = 0.12), while the NanoString gene panel reproduces though sensitive to one record. |
| [`george-2026-kcn-repurposing/`](george-2026-kcn-repurposing/) | George et al., *Front Bioinform* (2026) | Not supported | Proposed repurposing potassium-channel drugs for Long COVID from RNA-seq; the code skipped multiple-testing correction (0 of 18 ion channels survive adjustment) and double-dipped network modules. |
| [`cai-2025-pasc-metabolite-ml/`](cai-2025-pasc-metabolite-ml/) | Cai et al., *Metabolites* (2025) | Confounded | Built a machine-learning classifier separating Long COVID from control metabolites; control compounds were heavy lipids (6x heavier on average), so molecular weight alone scores 0.96 vs 0.98 on training (test controls were not deposited). |
| [`todorova-2026-maes-classifier/`](todorova-2026-maes-classifier/) | Todorova, Maes et al., *IJMS* (2026) | Not supported | Claimed a lab-based Long COVID classifier; Table 2 sample sizes show 87% missing data (38 of 294 people), and age alone (0.80) outperforms the reported biomarker score (0.58). |

## Secondary-only notes — main results hold (7 modules, ordered by importance)

In these seven studies, the paper's core conclusion stands. Each script documents a specific secondary table, biomarker sub-analysis, or data-reuse issue worth correcting before others build on the files.

| Module | Study | Verdict | What holds up and what secondary issue needs fixing |
|---|---|---|---|
| [`aer002-2026-natcommun-rct/`](aer002-2026-natcommun-rct/) | Peluso et al., *Nat Commun* (2026) | Main result holds | Null primary clinical trial outcomes reproduce (`WHO-DAS` p = 0.051); secondary proteomics pooled 6,204 model terms (0 of 1,034 pass per contrast), PET changes are flat, and Fig. 8 counts placebo responders differently than Fig. 2. |
| [`hwang-2026-wasf3-brain/`](hwang-2026-wasf3-brain/) | Syed et al. / Hwang Lab, *PNAS* (2026) | Main result holds | Mouse oxygen-use, cued-fear, and knockout-sugar results reproduce; secondary transgenic brain metabolomics sits at pure chance (42 of 980 at p <= 0.05) and Table 3 has 4 spreadsheet errors. |
| [`walitt-2024-muscle-rnaseq/`](walitt-2024-muscle-rnaseq/) | Walitt et al., *Nat Commun* (2024) | Main result holds | The paper's null muscle gene-expression result holds (0 of 16,107 pass); for anyone reusing the raw sequencing files, 3 of 25 libraries carry 14%–53% foreign mitochondrial reads and 1 patient sample has a swapped sex label. |
| [`dibble-2024-tcr/`](dibble-2024-tcr/) | Dibble et al., *BMC Res Notes* (2024) | Main result holds | The main T-cell diversity null holds; 10.9% of sequencing reads carry residual adapter sequences, which is a trap for secondary shared-clonotype re-analyses. |
| [`michigan-hpa-2004-2020/`](michigan-hpa-2004-2020/) | Pednekar (*IEEE TBME* 2020) / Crofford | Main result holds | Group cortisol comparisons hold (the 2-hour clock-locked sawtooth is equal in patients and controls, p = 0.856); that sawtooth clusters estimated pulses right before even hours, and Fig. 6 repeats the Energy panel. |
| [`baker-2023-twitch/`](baker-2023-twitch/) | Baker et al., *Brain Commun* (2023) | Main result holds | Overall group differences hold; all 31 Table 2 patient z-scores are half of Table 1's values, and 4 negative fatigue rows mathematically imply physically impossible negative muscle twitches. |
| [`cpet-get-2026/`](cpet-get-2026/) | `get_GET` (*Sports Med - Open*, 2026) | Main result holds | The exercise-threshold package works as a V-slope tool, but its published formula algebraically cancels out carbon dioxide (max diff 1.5e-11) and shifts 18–35 s if ramp ends are trimmed. |

## Cross-study references (3 modules)

These three scripts summarize outcomes across clinical trials or compare lab assays rather than auditing a single paper's error.

| Module | Scope | What it shows |
|---|---|---|
| [`clinical-trials-2025-2026-benchmark/`](clinical-trials-2025-2026-benchmark/) | 29 blinded chronic RCTs (N = 4,244; 33 w/ prevention, 6,409) | 27 of 29 blinded chronic ME/CFS and Long COVID trials missed their primary benefit; the other 2 are transient/below threshold or small per-protocol results. |
| [`somascan-aptamer-checks/`](somascan-aptamer-checks/) | SomaScan COL2A1, APC, CD27 probes | Three protein probes cited as ME/CFS biomarkers each track a different protein or show opposite biology on orthogonal assays (`COL1A1`, `HRG`, opposite mortality sign). |
| [`trial-assay-checks/`](trial-assay-checks/) | Fluge; Jason; Systrom; Eldjarn | Four methodological checks: turning continuous `RituxME` scores into yes/no creates ~13-point swings, `DSQ-SF` coding choices, 6 of 6 men placed in placebo in one trial, and `HRG` aptamer correlation. |

## Quick start

```bash
pip install -r requirements.txt
OMP_NUM_THREADS=1 python <module-folder>/reproduce.py
```

Most scripts run in 2–25 seconds on live public downloads (a few larger archives take 1–12 minutes or accept `--cache-dir` / `--data-dir`; see each folder's `README.md`).

## Scope and limits

All checks rely exclusively on public files and never print participant identifiers; please cite the original publications. A null or underpowered check in a small cohort does not rule out a modest treatment or biological effect. Scripts are released under the [MIT License](LICENSE) for methodological replication and scientific review only, not clinical or medical advice.
