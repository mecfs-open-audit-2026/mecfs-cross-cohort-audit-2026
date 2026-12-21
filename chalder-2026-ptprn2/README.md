# Chalder et al. (2026) — Saliva `PTPRN2 (cg19803194)` Raw IDATs vs. Released Matrix

- **Publication:** Chalder et al., *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08162-6`](https://doi.org/10.1186/s12967-026-08162-6) (`PMC13251012`)
- **Public Upstream Data (Streamed Live; `~1.3 GB` tar, no disk save required):** [`GEO GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) (`54` ME/CFS, `21` sedentary controls; `GPL21145` MethylationEPIC manifest) and open-access supplement Table S3 (`12967_2026_8162_MOESM1_ESM.docx`)

---

## Plain-English Summary

Chalder et al. (*Journal of Translational Medicine*, 2026) reported a large **`-22.0` percentage-point (`pp`)** difference in saliva DNA methylation between ME/CFS patients and sedentary controls at `PTPRN2 (cg19803194)`. However, when we read the raw Illumina scanner files (`.idat.gz`) directly from NCBI GEO — before any downstream software preprocessing — that gap completely vanishes (**`-0.10 pp`**, `74.97%` vs `75.07%`). Comparing each person's released value against their own raw scanner value shows that preprocessing itself shifted patients relative to controls by **`-21.52 pp`** (`95% CI [-27.61, -15.43]` after cell-type adjustment), while only `3` of `14` microarray slides even mixed cases and controls and `4/8` cross-group pairs reversed order on one mixed slide. This matters because the headline case–control difference reflects a processing step rather than raw scanner signal, though continuous within-case ranking remains strongly correlated (`r = 0.977`) and cannot be tested against clinical severity without linked outcomes.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - In the raw green-channel scanner files (`cg19803194` is a Type I Green probe), unadjusted methylation is `74.97%` in ME/CFS vs `75.07%` in controls (`-0.10 pp`; `+0.06 pp` at `offset = 0`), compared with `63.6%` vs `85.6%` (`-22.0 pp`) in the released GEO beta matrix.
  - Regressing the within-sample paired difference (`released_beta - raw_scanner_beta`) on diagnosis plus published Table S3 cell fractions yields **`-21.52 pp [-27.61, -15.43]`** (`+` age/sex/BMI/slide: **`-9.64 pp [-19.25, -0.02]`**, fragile because only `3/14` BeadChip slides mix groups).
  - On the `n_ME = 2, n_HC = 4` mixed slide, raw difference is `+1.47 pp` (`+1.98 pp` at `offset = 0`) vs **`-25.0 pp`** released, reversing `4/8` cross-group pairs and ruling out any shared strictly increasing transformation on that slide.
- **Remains open (not established by this check):**
  - The raw IDATs and released matrix do **not** identify *which* specific normalization, batch-correction, or code step created the `-21.52 pp` shift or imply intent.
  - Within ME/CFS cases alone, raw and released values still correlate strongly (`r = 0.977` after cells, demographics, illness duration, and slide), leaving open whether continuous within-case variation tracks clinical severity (untestable from GEO without linked symptom scores).

## Specific Questions for Authors / Reviewers

1. **Preprocessing code & exact step:** Which exact normalization or batch-correction pipeline (including package versions and design-matrix arguments) transformed `GSE327255_RAW.tar` into `GSE327255_MatrixProcessedGEO_beta.csv.gz`, and which step introduced the `-21.52 pp` shift at `cg19803194`?
2. **Slide confounding & mixed-slide reversals:** Given that `11` of `14` BeadChip slides contain only one diagnostic group and `4/8` cross-group pairs reverse direction on the `n_ME = 2, n_HC = 4` mixed slide, was group-specific processing or slide-level batch adjustment (`ComBat` or similar) applied across confounded slides?
3. **Raw-IDAT robustness across top hits:** Which reported differentially methylated probes remain significant when re-analyzed from standard raw IDAT preprocessing (e.g., `minfi` `preprocessNoob` without case–control-confounded batch adjustments) while adjusting for slide?

---

## Exact Numbers & Reproduction

`reproduce.py` downloads the public GEO series matrix, released beta matrix, EPIC probe manifest, and Table S3 cell fractions, then streams the `150`-file `GSE327255_RAW.tar` archive (`~1.3 GB`) and parses the `75` green-channel `.idat.gz` files (`cg19803194` is a Type I Green probe) without saving the archive to disk:

### 1. Released GEO Matrix vs. Direct Raw IDATs

| ME/CFS minus controls at `cg19803194` | Released GEO matrix | Direct raw IDAT (`offset = 100`) |
|---|---|---|
| Unadjusted means | `63.6%` vs `85.6%` (**`-22.0 pp`**) | `74.97%` vs `75.07%` (**`-0.10 pp`**; `+0.06 pp` at `offset = 0`) |
| Cell-adjusted (Table S4 `log2`-odds match = `-2.468`) | **`-21.85 pp`** `[-27.76, -15.94]` (`log2 odds -2.468`) | **`-0.33 pp`** `[-2.81, +2.16]` (`log2 odds -0.020`) |
| Cells + age + sex + BMI + slide | `-11.99 pp` `[-25.33, +1.35]` (`log2 odds -1.418`) | `-2.36 pp` `[-9.42, +4.71]` (`log2 odds -0.189`) |

*Note:* The match to the paper's Table S4 is on the `log2`-odds coefficient (`-2.468`); the percentage-point HC3 95% intervals are ours.

### 2. Within-Sample Paired Difference (`released_beta - raw_scanner_beta`)

| Model (percentage points, HC3 95% CI) | Paired shift (`offset = 100`) | Leave-one-slide-out range (`14` slides) | Paired shift (`offset = 0`) |
|---|---:|---:|---:|
| Diagnosis only | `-21.89 [-28.11, -15.67]` | `-26.69` to `-16.87` | `-22.06 [-28.49, -15.63]` |
| Diagnosis + published Table S3 cell fractions | **`-21.52 [-27.61, -15.43]`** | **`-26.60` to `-16.86`** | **`-21.66 [-27.91, -15.40]`** |
| `+` age, sex, BMI, and slide indicators | **`-9.64 [-19.25, -0.02]`** | **`-14.51` to `-2.40`** | `-10.24 [-19.93, -0.56]` |

- **Slide confounding & fragility:** Only `3` of `14` BeadChip slides contain both ME/CFS and control samples, so the full slide-adjusted model (`-9.64 pp`, LOO `-14.51` to `-2.40`) is fragile. HC3 intervals assume independent participants conditional on the design and omit shared processing error.
- **Within-slide reversals:** On the `n_ME = 2, n_HC = 4` mixed slide, the raw mean difference is `+1.47 pp` (`+1.98 pp` at `offset = 0`) vs **`-25.0 pp`** in the released matrix, reversing `4/8` cross-group pairs. Those reversals exclude any common strictly increasing transformation of the values on that slide, though they do not by themselves identify which preprocessing step created the shift.
- **Scope note (continuous variation vs. group threshold):** Within cases, continuous raw and released values still correlate strongly (`r = 0.977` after cells, demographics, illness duration, and slide), leaving room for a real within-case correlation that cannot be tested from GEO alone without linked clinical outcomes. Keep continuous within-case variation separate from the case–control threshold.

### Run

```bash
python chalder-2026-ptprn2/reproduce.py
# Or reuse local copies:
python chalder-2026-ptprn2/reproduce.py --data-dir /path/to/gse327255_dir --raw-tar /path/to/GSE327255_RAW.tar
```
