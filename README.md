# Public Raw-Data Audits of Published ME/CFS Studies and Assay Tools

Standalone Python and R scripts checking concrete technical artifacts in public ME/CFS datasets, published supplements, and clinical screening/assay tools. Every number reported here is computed directly from open public upstream files — no controlled-access data, no precomputed fallback summaries, and no trust in any external pipeline required.

*Transparency note:* These checks surfaced during an extended AI-assisted systematic review of public ME/CFS datasets. Because AI-assisted reviews can easily overreach, this repository is deliberately limited to self-contained scripts that run directly on the original public files so any researcher can verify or refute every number directly.

---

## Included Checks (100% Public Upstream Data)

### Wave 1 — Core Imaging, Epigenetics, Single-Cell & Clinical Tool Audits

| Folder | Target Publication / Tool | Public Data Source | Core Reproduced Finding |
|---|---|---|---|
| [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026), `10.1002/hbm.70505` | [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (`134` scans) | Native image grids split into two non-overlapping pitch orientations `~29°` apart (`29/67` ME/CFS vs `15/67` controls), while physical scanner head pitch differs by `<0.7°`. Mean white-matter restricted fraction reverses within both orientations (`0.081570` vs `0.081192` negative; `0.084268` vs `0.084245` positive; `0.083101` vs `0.083562` combined), and six-covariate OLS shifts from **`-0.387 SD [-0.750, -0.024]`** to **`+0.003 SD [-0.313, +0.320]`** after adding the orientation indicator. Diffusion-grid NII metrics only (not `1H-MRS`). |
| [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026), `10.1186/s12967-026-08162-6` | [`GEO GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) (`150` raw `.idat.gz`) + PMC Table S3 | Streaming all `150` raw BeadChip scanner files shows that the reported `-22.00 pp` saliva hypomethylation at `PTPRN2 (cg19803194)` (`63.57%` vs `85.56%` released) is **`-0.10 pp`** (`74.97%` vs `75.07%`) in raw IDAT readings (`-21.85` vs `-0.33 pp` cell-adjusted). Only `3/14` slides contain both groups. Within cases, continuous raw and released values still correlate (`r = 0.9768`). |
| [`vu-2023-ccr5/`](vu-2023-ccr5/) | Vu et al., *Cell Rep Med* (Jan 2024; online Dec 2023), `10.1016/j.xcrm.2023.101373` | [`PMC10829790`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10829790/) Data S11 + `CellChat v1.1.3` | In `CellChat v1.1.3` `PPI.human.rda`, `CCL5` is the sole neighbor of `CCR1` and `CCL5 + CCL11` are the sole neighbors of `CCR3`, fixing the zero-receptor `projectData` (`raw.use = FALSE`; renamed `smoothData` in v2) `CCR1/CCR3` odds ratio algebraically at `7/4 = 1.750000`. Published Data S11 into platelets (cluster 19) gives **`1.750246`** in ME/CFS (`17 -> 19`) and **`1.750000`** across all three control sources. Separate monocyte `CCL3`/`CCL4` findings are unaffected. |
| [`trial-assay-checks/`](trial-assay-checks/) | Fluge et al. (*PLOS ONE* 2024); Jason & Sunnquist (*Front Pediatr* 2018); Eldjarn et al. (*Nature* 2023) | PLOS ONE S4, Frontiers `Data_Sheet_3.docx`, OSF `qkrwz`, Nature `ST6`/`ST19` | Continuous `ΔSF-36 PF` cuts out-of-arm MSE predicting 18-month `RituxME` step change by **`29.80%`** vs **`6.72%`** for binary `≥10` gain; the 2018 `DSQ-SF` SPSS `> 0` vs prose `≥ 2` discrepancy shifts screening by **`19.24 pp`** (`499` vs `403`) in Froehlich et al.; `SomaScan 5412-53` (annotated `CD27`) correlates at **`ρ = −0.031`** with Olink `CD27` and maps `14/14` trans-pQTLs to `chr3` `HRG`. |

### Wave 2 — Imputation, HPA Pulsatility, Neuromuscular, CPET, RCT Scoring, Aptamer, DTI-ALPS & TCR Audits

| Folder | Target Publication / Tool | Public Data Source | Core Reproduced Finding |
|---|---|---|---|
| [`biomap-2025-knn/`](biomap-2025-knn/) | Xiong et al. (BioMapAI), *Nat Med* (2025), `10.1038/s41591-025-03788-3` | `ohlab/BioMapAI` GitHub (`score.csv`, `metadata.csv`, `score_pred.csv`) | Averaging the `k = 6` nearest scaled RAND-36 donor rows reproduces **`213/257`** follow-up NASA Lean Test standing scores and **`167/257`** joint DANA + standing pairs to machine precision (`max err = 2.22e-16`; ME/CFS **`154/189`** & **`147/189`**; Visits 3–4 **`86/95`** & **`75/95`**; `k = 5` and `k = 7` give `0/257`), overlapping `score_pred.csv` with no disclosure of imputation in the paper or code. Does not establish intent or whether un-imputed values exist offline. |
| [`michigan-hpa-2004-2020/`](michigan-hpa-2004-2020/) | Crofford/Young (*Brain Behav Immun* 2004); Liu et al. (2014); Pednekar et al. (2020) | Pednekar 2020 supplement vector PDF + NSF PAR + `ULTRADIAN` (`n = 212`) + optional `PMC3979568`/`PMC4592415` | Extracting `8,979/8,990` cortisol markers and `1,051` pulse stems directly from the published vector PDF shows cortisol jumping UP at all 12 even hours and DOWN at all 12 odd hours (**`24/24` boundaries**, `84.3%`, **`+0.311` log**, paired **`r = 0.905`**; `0` systematic effect in `ULTRADIAN`, `10/24`, `-0.0010`), driving **`36.56%` vs `5.62%`** of inferred pulses before even vs odd hours (plus duplicated Fig. 6 lines). In Liu 2014/2015 ACTH moves oppositely (`22/24`–`24/24`; 11/12/13 cpd cosines `+0.392 / -0.330 / +0.340`). *Important caveat:* removing the 2h profile still leaves positive ACTH-to-cortisol lead in both groups (`0.185` vs `0.248`, ratio `0.75 [0.44, 1.18]`). |
| [`baker-2023-twitch/`](baker-2023-twitch/) | Baker et al., *Brain Commun* (2023), `10.1093/braincomms/fcad122` (+ optional Germann Figshare) | PMC OA S3 `fcad122_supplementary_data.zip` + Maffitt et al. (2024) `ESM3` | All **`31/31`** matched metrics in Baker Table 2 have patient `Z_mean` equal to exactly **`0.500000×`** Table 1 (`max |ratio - 0.5| = 1.20e-13`; `Z_SD` matches to `6.66e-16`). Algebraically and directly on the workbook rows (`n = 84`), **`4/4`** negative `TI_PeriphFatigue` values (`P = 100 R1/R0 < 0`) have `A1 < 100%`, forcing simultaneous negative resting and superimposed evoked twitches (`R1 < 0, S1 < 0`) when `R0 > 0`. |
| [`cpet-get-2026/`](cpet-get-2026/) | `get_GET` (2026), `10.1186/s40798-026-01124-8` | `vj-sarthy/get_GET` + `pyoxynet` (`n = 88`) + optional PhysioNet Málaga (`n = 807`) & Brno (`n = 42`) | Proves algebraically and numerically (`2,000` ramps, `max |diff| = 1.48e-11 mL/min`) that the published tangent `get_GET` function is **strictly independent of `VCO2`** once retained `VO2` points are fixed. Deleting only the final 60 s of real public CPET ramps shifts the detected threshold earlier by **`21.5 s`** (`pyoxynet`, `88/88`), **`18.1 s`** (Málaga, `772/807`; `24.2%` lose `≥ 100 mL/min`), and **`20.0 s`** (Brno, `39/42`) for tangent (and `15.8`–`35.1 s` for hinge). |
| [`paceme-2025-pem/`](paceme-2025-pem/) | UK Pace Me RCT, *Nat Commun* (2025), `10.1038/s41467-025-64831-y` | Figshare [`30053614`](https://doi.org/10.6084/m9.figshare.30053614) (`--xlsx` if Figshare blocks automated download) | Among participants switching from positive to negative PEM screen between entry and month 6 (`n = 161`), **`13/31` (`41.9%`, 95% CI `26.4–59.2%`)** recorded all five severity ratings as `0` despite reporting symptom frequency ≥ half the time (`11/13` nonzero on all 5 frequency items; `9/13` reporting `≥ 14 h` crashes). For consecutive-survey first switches, **`30/54` (`55.6%`)** entry–M6 (`16/34`, `47.1%` M1–M6) show the same discordance. Smaller app-arm monthly swings (`-2.15`) are driven by smaller improvements (`-2.53`), not milder deteriorations (`+0.38`). |
| [`somascan-aptamer-checks/`](somascan-aptamer-checks/) | SomaScan collagen (`15569-15`), APC (`3758-68`/`3758-63`), and `CD27`/`HRG` (`5412-53`) annotations | China Kadoorie Biobank (`n = 3,976`, Figshare `27931350`), CounterCOVID (`n = 231`, Mendeley), Eldjarn `ST31` (`Nature` 2023) | In CKB (`n = 3,976`), SomaScan `15569-15` (labeled `COL2A1`) correlates **`ρ = +0.684`** with Olink Type I collagen (`COL1A1`) vs **`+0.170`** with Type II (`COL2A1`) — opposite to `18875-125` (`+0.005` vs `+0.756`) — and drops **`-2.41 SD`** on `COL1A1 rs147266928` (`ST31`); `5412-53` correlates **`+0.920`** with `HRG` (`4996-66`) and **`+0.412`** (rank `1/2,168`) with Olink `HRG` vs **`+0.025`** with Olink `CD27`. In CounterCOVID (`n = 231`, `98` events), the two "Activated Protein C" aptamers predict opposite mortality: `3758-68/2961-1` **OR `2.30 [1.50, 3.53]`** vs `3758-63/2961-1` **OR `0.75 [0.57, 0.99]`** (contrast **`3.08 [1.78, 5.33]`**). |
| [`dti-alps-2026/`](dti-alps-2026/) | Methodological critique of `DTI-ALPS` (*Front Neurosci* 2026, `10.3389/fnins.2026.1875420`) | UKB ALPS GWAS (`GCST90454293..4295`, `GCST90244151`), Oxford BIG40 DTI eigenvalues, `DecodeME` (`OSF rgqs3`) | Across `987,858` SNPs, genetic variation in the ALPS index tracks the crossing-fiber eigenvalue gap (`λ2 - λ3`, **`r_g = +0.827 [+0.782, +0.871]`** in superior corona radiata; `λ1 = -0.1057`, `λ2 = +0.0476`, `λ3 = -0.1173`, Wald `p = 1.02e-8`; 4-region `MO`+CSF explains `53.1%` vs `0.9%` for `ISOVF`+PVS). Against `DecodeME` (`917,486` SNPs), ALPS genetic correlation is null (**`r_g = +0.027 [-0.065, +0.118]`**, `p = 0.571`). Critique of the ALPS biomarker only (not positive glymphatic evidence). |
| [`dibble-2024-tcr/`](dibble-2024-tcr/) | Dibble et al., *BMC Res Notes* (2024), `10.1186/s13104-023-06616-4` | ENA/SRA [`PRJNA940635`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA940635) (`302` CD8/CD4 TCR libraries; live ENA FASTQ stream + `--data-dir`) | Live HTTPS gzip streaming of public FASTQs detects chimeric `6-nt UMI + ATAG + Ion Torrent (A/P1) + linker + nested inner UMI + ATAG` library-pool carry-over directly in raw reads (**`89.0%`** in `SRR23693623`, **`86.5%`** in `SRR23693633` vs **`1.3%`** in `SRR23693601`). Across all `302` libraries: **`10.9%`** of receptor pairs are Ion-format product (median `2.2%`, `73` `>10%`, `13` CD8 `>50%`, max `94.3%`), **`19.0%`** whole-fragment cross-recurrence, **`12.4%`–`13.0%`** PCR recombinants, **`96.2%`** of `≥10`-person TRB sequences on product (`1.1%` own vs `14.3%` other participant). *Scope note:* balanced across groups (`p = 0.46` / `0.73`), so Dibble et al.'s diversity null is unbiased (scrubbed CD8 top clone `6.3%` vs `6.9%`, `p = 0.76`; shared-clonotype `min FWER p = 0.27`–`0.28`), while naive raw-read public-clonotype scans suffer severe false positives (`~57%`). |

<p align="center">
  <img src="yu-2026-mri/grid.png" width="48%" alt="Yu 2026 MRI grid orientation split" />
  <img src="chalder-2026-ptprn2/saliva.png" width="48%" alt="Chalder 2026 raw IDAT vs released PTPRN2" />
</p>
<p align="center">
  <img src="vu-2023-ccr5/projection.png" width="48%" alt="Vu 2023 platelet CCL5 projection" />
  <img src="vu-2023-ccr5/directions.png" width="48%" alt="Vu 2023 receiver ranking vs surface CD195" />
</p>

---

## Quick Start

```bash
pip install -r requirements.txt

# Fast checks (seconds to ~2 minutes each, direct public downloads):
python vu-2023-ccr5/reproduce.py
Rscript vu-2023-ccr5/reproduce_ppi_matrix.R
python biomap-2025-knn/reproduce.py
python michigan-hpa-2004-2020/reproduce.py
python baker-2023-twitch/reproduce.py --check-quantization
python cpet-get-2026/reproduce.py
python trial-assay-checks/reproduce.py
python dibble-2024-tcr/reproduce.py

# Larger downloads or browser-fetched Figshare/GWAS archives (see each subfolder README):
python yu-2026-mri/reproduce.py
python chalder-2026-ptprn2/reproduce.py
python paceme-2025-pem/reproduce.py --xlsx /path/to/figshare_30053614.xlsx
python somascan-aptamer-checks/reproduce.py --download --ckb-dir /path/to/ckb_27931350
python dti-alps-2026/reproduce.py --download
```

See each subfolder's `README.md` for local-cache CLI flags, optional external datasets, and explicit scope limitations.

---

## Citations & License

All analyses rely exclusively on publicly deposited upstream datasets; please cite the original publications listed in the tables above. Scripts are released under the [MIT License](LICENSE) for methodological replication and critical review only (not clinical or medical advice).
