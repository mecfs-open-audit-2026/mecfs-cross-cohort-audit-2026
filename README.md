# Public Raw-Data Audits of ME/CFS and Long COVID Studies

Short, standalone Python and R scripts checking concrete technical, statistical, and contamination issues in published ME/CFS and Long COVID datasets. Every number is computed directly from the original public files (NCBI GEO, ENA/SRA, Harvard Dataverse, ClinicalTrials.gov, Zenodo, PMC Open Access, Springer ESM, Gene Ontology, OSF, GitHub, Figshare, INSP) — no controlled-access data and no precomputed fallbacks.

*Transparency note:* These checks originated from an AI-assisted audit of public ME/CFS datasets. Because AI-assisted reviews can easily overreach, we stripped this repository down strictly to standalone scripts that run directly on upstream public files so any researcher can verify or refute every number in minutes.

---

## Audits (Ordered by Impact)

| # | Module | Target Study | Plain-English Takeaway (Computed Directly From Public Files) |
|---:|---|---|---|
| 1 | [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026) | **The paper's headline `-22.0 pp` saliva methylation gap at `PTPRN2` vanishes in the raw green-channel scanner files (`-0.10 pp`).** Regressing the within-sample shift (`released - raw`) on diagnosis + Table S3 cells gives **`-21.52 pp [-27.61, -15.43]`** (LOO slide `-26.60` to `-16.86`; offset 0: `-21.66`; `+` age/sex/BMI/slide: **`-9.64 [-19.25, -0.02]`**, fragile since only `3/14` slides mix groups; `4/8` reversed pairs on the `2/4` slide at `-25.0 pp` released). Within cases, raw and released still correlate (`r = 0.977`). |
| 2 | [`oxaloacetate-2024-restore-me/`](oxaloacetate-2024-restore-me/) | Cash et al., *Front Neurol* (2024, `RESTORE ME`) & Vernon et al. (2025, `REGAIN`) | **Every headline efficacy claim in the RESTORE ME oxaloacetate RCT collapses in its own Harvard Dataverse Excel file (`doi:10.7910/DVN/KBCE6H`) and registry record (`NCT05273372`).** All `7/7` Excel `T.TEST` formulas hardcode undisclosed **one-tailed** tests (`H55 = 0.0569` -> true two-tailed completers `p = 0.1138`, ANCOVA `0.2497`; ITT `p = 0.2690`, ANCOVA `0.4172`; baseline-fatigued `Base >= 4` ITT diff `+0.251 pts/11`, `p = 0.7877`, ANCOVA `0.6756`). The headline *"intergroup `p = 0.0039`"* is a **within-group McNemar test** — between groups, **placebo beat oxaloacetate** (`34.3%` vs `27.5%`, Fisher `p = 0.6184`). Day-90 `p = 0.0441` (exact Fisher `0.0564`, Bonferroni `×4 = 0.1763`) depends on coding `3` recovered control dropouts (`Final = 0`) as failures (ITT LOCF Fisher `p = 0.2500`); pre-registered `0–33` Likert + `PGIC` were dropped (and `REGAIN` `0–33` primary was null, `p = 0.710`). |
| 3 | [`episwitch-2025-3dgenome/`](episwitch-2025-3dgenome/) | Hunter et al. (Oxford BioDynamics), *J Transl Med* (2025, `PMC12506310`) | **A zero-biology rule that simply predicts `ME/CFS` whenever a blood sample came from the LSHTM Biobank matches the EpiSwitch blood test's headline 96% accuracy (`94.2%` [`65/69`] vs `95.7%` [`66/69`], `Fisher p = 1.000`).** Programmatic parsing of Table 1 & Table 2 proves `47/47 (100%)` cases came from LSHTM vs `41/61 (67.2%)` controls from OBD (`Fisher p = 8.28e-15`; exact `20/41` integer match to Fig 1, model-free worst-case `25–41/45` OBD in validation, `p <= 8.50e-7`), alongside an `8.64×` sex imbalance (`83.0%` vs `36.1%` F, `p = 8.74e-7`), `5` `chrX` clusters in Fig 2, pre-split quantile-norm/ComBat wording, and zero enrichment stats in Tables S2–S4. |
| 4 | [`biomap-2025-knn/`](biomap-2025-knn/) | Xiong et al. (BioMapAI), *Nat Med* (2025) | **Over 80% of follow-up standing scores (`213/257`) in the public BioMapAI repo look like they were filled in from the RAND-36 health survey rather than measured.** Averaging the `6` nearest RAND-36 rows matches `213/257` standing scores and `167/257` joint cognitive + standing pairs to `2.2e-16` (`k=5` and `k=7`: `0/257`), overlapping `score_pred.csv` targets (`200/242` immune→standing). |
| 5 | [`precisionlife-2026-combinatorial/`](precisionlife-2026-combinatorial/) | Sardell et al. (PrecisionLife / DecodeME), *J Transl Med* (2026, `PMC13235158`) | **Extreme genomic-length selection (`24.9 kb` genome median -> `100.7 kb` ME -> `132.8 kb` core -> `371.3 kb` Long COVID overlap; `27.0×` decile jump) explains away the 259-core-gene GO enrichments and Long COVID overlap.** Cubic `log10(length)` adjustment collapses PrecisionLife's own `Ext T10` Neurological group (`OR 1.81 -> 0.90, p = 0.563`) and broad GOA Neurological (`1.59 -> 0.84`) / Cell adhesion (`1.77 -> 0.96`); residual length bias breaks their `Table S10` 3-bin permutation inside every bin (`>250 kb` LC×ME `p = 4.26e-11`); a zero-biology length-Poisson null predicts `96.2` LC×ME overlaps vs `102` observed (`1.06×`), while A1 vs A2 reproduce only `15/22,411 (0.067%)` signatures and `0/22` TLR3 phenotypes reach `p < 0.05`. |
| 6 | [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026; corr. [`PMC13239124`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239124/)) | **The white-matter MRI difference in the `134` Zenodo scans (`0.35 < FA < 1`, `0.00012 < MD < 0.0025`) disappears after accounting for image-grid orientation — including a non-circular NIfTI header-only split blind to voxel intensities.** Header-only 2nd-axis grouping (`15.59°` cutoff, `131/134` agreement; `28/67` ME/CFS vs `15/67` controls) shifts the 6-covariate contrast from **`-0.387 SD [-0.750, -0.024]`** to **`-0.085 SD [-0.414, +0.245]`** (paired shift **`+0.302 SD [+0.065, +0.539]`**; continuous header angle **`-0.072 SD`**; anatomy-to-array group **`+0.003 SD`**, whose axes sit `28.67°` apart with a `6.20°` gap while header angles overlap `12.04°`–`19.03°`). Diffusion NII only (not `1H-MRS`). |
| 7 | [`dibble-2024-tcr/`](dibble-2024-tcr/) | Dibble et al., *BMC Res Notes* (2024) | **`10.9%` of UK ME/CFS Biobank T-cell receptor reads (`96.2%` of shared sequences) are unreported chimeric Ion-Torrent library contamination from other people.** Live ENA streaming shows `89.0%` and `86.5%` chimeric product in heavily affected runs vs `1.3%` in a clean run (`73/302` libraries `>10%`, `13` CD8 `>50%`). Group-balanced (`p = 0.46`/`0.73`), so the original diversity null is unbiased, but naive shared-clonotype scans fail badly. |
| 8 | [`vu-2023-ccr5/`](vu-2023-ccr5/) | Vu et al., *Cell Rep Med* (Jan 2024) | **All four platelet (`cluster 19`) `CCL5` communication rows in published Data S11 match the exact `7/4 = 1.750000` algebraic constant of CellChat v1.1.3 `projectData` under zero `CCR1`/`CCR3`/`CCL11` input.** Observed `CCR1/CCR3` odds ratios into platelets are **`1.750246`** in ME/CFS and **`1.750000`** across all `3` control sources (`projectData` enters `computeCommunProb` when `raw.use = FALSE`). Does not derive `CCR5` or Fig. 5 group differences directly; separate monocyte `CCL3`/`CCL4` findings are unaffected. |
| 9 | [`paceme-2025-pem/`](paceme-2025-pem/) | UK Pace Me RCT, *Nat Commun* (2025) | **`42%–56%` of "PEM-recovered" participants recorded zero severity despite still reporting frequent symptoms and `≥14h` crashes.** `13/31` (`41.9%`) entry→M6 and `30/54` (`55.6%`) consecutive switches have all-zero severity alongside ≥ half-the-time symptom frequency. Smaller app-arm monthly swings (`-2.15`) reflect smaller improvements (`-2.53`), not milder crashes (`+0.38`). |
| 10 | [`walitt-2024-muscle-rnaseq/`](walitt-2024-muscle-rnaseq/) | Walitt et al., *Nat Commun* (2024) | **Flagship NIH muscle RNA-seq (`GSE245661`) has a male-labeled patient with female RNA, cross-library RNA mixtures (`~14%–53%` in 3 runs), and `0` FDR-significant genes.** Live GEO check flags `1/13` patient libraries (`XIST = 68.8 CPM`, Y-genes `0.92 CPM`) and `0/16,107` DE genes at `FDR < 0.10`; live ENA streaming confirms chrM mixtures in the top 3 mixed libraries (`median 2.84%` across 25 runs, balanced `p = 0.71`). |
| 11 | [`ensanut-2022-pem/`](ensanut-2022-pem/) | Bello-Chavolla et al. (2024, `PMC10847769`) | **Reported `3.16×` Long COVID PEM-to-disability risk collapses to `1.19×` once the disability answer itself is removed from the PEM predictor.** The released R script awards `7/12` score points for self-care incapacity and then regresses self-care incapacity on that score (`14/21` disabled positives qualified solely via disability; `AUC 0.858 -> 0.481`). Residual `RR 1.67` persists in a broader `n=2,890` sample. |
| 12 | [`michigan-hpa-2004-2020/`](michigan-hpa-2004-2020/) | Pednekar et al. (2020) / Crofford (2004) | **24-hour cortisol traces jump UP at all 12 even hours and DOWN at all 12 odd hours (`24/24` boundaries), driving `36.6%` vs `5.6%` of inferred pulses.** Extracted directly from the supplement's vector PDF (`r = 0.905` matched pair; `0` effect in `ULTRADIAN n=212`), plus 17 duplicated trace segments in Fig. 6. *Caveat:* removing the 2h cycle still leaves positive ACTH→cortisol lead (`0.185` vs `0.248`). |
| 13 | [`baker-2023-twitch/`](baker-2023-twitch/) | Baker et al., *Brain Commun* (2023) | **All `31/31` Table 2 patient z-scores are exactly half (`0.500000×`) of Table 1, and all `4/4` negative peripheral-fatigue entries force physically negative evoked twitches.** Every row with `P < 0` also has `A1 < 100%`, algebraically forcing `R1 < 0` and `S1 < 0` simultaneously when `R0 > 0`. |
| 14 | [`cpet-get-2026/`](cpet-get-2026/) | `get_GET` (2026, *Sports Med - Open*) | **Published 2026 CPET gas-exchange threshold code does not depend on `VCO2` at all (`max diff 1.5e-11`) and shifts `18–35s` earlier if the last 60s of a test are cut.** Verified across `pyoxynet` (`88` ramps, `21.5s`), PhysioNet Málaga (`807`, `18.1s`; `24.2%` lose `≥100 mL/min`), and Brno (`42`, `20.0s`). |
| 15 | [`somascan-aptamer-checks/`](somascan-aptamer-checks/) | SomaScan `COL2A1`, `APC`, `CD27` annotations | **Three widely cited SomaScan probes don't measure what their labels imply.** In CKB (`n=3,976`), `15569-15` ("Type II collagen") tracks Type I (`+0.684` vs `+0.170`) and drops `-2.41 SD` on `COL1A1 rs147266928`; `5412-53` ("CD27") tracks `HRG` (`+0.920`, Olink `HRG` rank `1/2,168`); in CounterCOVID (`n=231`), two "Activated Protein C" probes predict opposite mortality (`OR 2.30` vs `0.75`). |
| 16 | [`dti-alps-2026/`](dti-alps-2026/) | Methodological check on `DTI-ALPS` (*Front Neurosci* 2026) | **`DTI-ALPS` genetically tracks white-matter crossing-fiber geometry (`r_g = +0.827`), not glymphatic clearance, and is null in `DecodeME` (`r_g = +0.027`).** Across `987,858` SNPs, ALPS tracks the `λ2 - λ3` eigenvalue gap (`MO`+CSF `53.1%` vs `ISOVF`+PVS `0.9%`). |
| 17 | [`trial-assay-checks/`](trial-assay-checks/) | Fluge (2024); Jason (2018); Eldjarn (2023) | **Continuous `SF-36 PF` predicts `RituxME` step gains `4.4×` better than binary `≥10` cutoffs (`29.8%` vs `6.7%` MSE reduction), and a `DSQ-SF` SPSS `>0` vs prose `≥2` mismatch shifts screening by `19.2 pp` (`499` vs `403`).** Also verifies `SomaScan 5412-53 -> chr3 HRG` in Eldjarn et al. (`Nature` 2023). |

---

## Quick Start

```bash
pip install -r requirements.txt

# Fast checks (seconds to ~1 min, direct live public downloads):
python oxaloacetate-2024-restore-me/reproduce.py
python episwitch-2025-3dgenome/reproduce.py
python precisionlife-2026-combinatorial/reproduce.py
python biomap-2025-knn/reproduce.py
python dibble-2024-tcr/reproduce.py
python vu-2023-ccr5/reproduce.py && Rscript vu-2023-ccr5/reproduce_ppi_matrix.R
python walitt-2024-muscle-rnaseq/reproduce.py --ena-check
python ensanut-2022-pem/reproduce.py --download
python michigan-hpa-2004-2020/reproduce.py
python baker-2023-twitch/reproduce.py --check-quantization
python cpet-get-2026/reproduce.py
python trial-assay-checks/reproduce.py

# Larger downloads or browser-fetched Figshare/GWAS archives (see each folder README):
python chalder-2026-ptprn2/reproduce.py
python yu-2026-mri/reproduce.py
python paceme-2025-pem/reproduce.py --xlsx /path/to/figshare_30053614.xlsx
python somascan-aptamer-checks/reproduce.py --download --ckb-dir /path/to/ckb_27931350
python dti-alps-2026/reproduce.py --download
```

See each subfolder's `README.md` for CLI options, exact upstream DOIs, and explicit limitations.

---

## Citations & License

All analyses rely exclusively on publicly deposited upstream datasets; please cite the original publications listed above. Scripts are released under the [MIT License](LICENSE) for methodological replication and critical review only (not clinical or medical advice).
