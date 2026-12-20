# Chalder et al. (2026) — Saliva `PTPRN2 (cg19803194)` raw IDATs vs. released matrix

- **Publication:** Chalder et al., *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08162-6`](https://doi.org/10.1186/s12967-026-08162-6) (`PMC13251012`)
- **Data:** [`GEO GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) (`54` ME/CFS, `21` sedentary controls; `GPL21145` MethylationEPIC manifest) and open-access supplement Table S3 (`12967_2026_8162_MOESM1_ESM.docx`)

**Bottom line:** The paper's headline **`-22.0`** percentage-point (`pp`) saliva methylation gap at `PTPRN2 (cg19803194)` is absent in the raw green-channel scanner files (**`-0.10 pp`**). Regressing the **within-sample paired difference (`released_beta - raw_scanner_beta`)** on diagnosis and the published cell fractions gives a shift of **`-21.52 pp [-27.61, -15.43]`**.

`reproduce.py` downloads the public GEO series matrix, released beta matrix, EPIC probe manifest, and Table S3 cell fractions, then streams the `150`-file `GSE327255_RAW.tar` archive (`~1.3 GB`) and parses the `75` green-channel `.idat.gz` files (`cg19803194` is a Type I Green probe) without saving the archive to disk:

### 1. Released GEO matrix vs. direct raw IDATs

| ME/CFS minus controls at `cg19803194` | Released GEO matrix | Direct raw IDAT (`offset = 100`) |
|---|---|---|
| Unadjusted means | `63.6%` vs `85.6%` (**`-22.0 pp`**) | `74.97%` vs `75.07%` (**`-0.10 pp`**; `+0.06 pp` at `offset = 0`) |
| Cell-adjusted (Table S4 `log2`-odds match = `-2.468`) | **`-21.85 pp`** `[-27.76, -15.94]` (`log2 odds -2.468`) | **`-0.33 pp`** `[-2.81, +2.16]` (`log2 odds -0.020`) |
| Cells + age + sex + BMI + slide | `-11.99 pp` `[-25.33, +1.35]` (`log2 odds -1.418`) | `-2.36 pp` `[-9.42, +4.71]` (`log2 odds -0.189`) |

*Note:* The match to the paper's Table S4 is on the `log2`-odds coefficient (`-2.468`); the percentage-point HC3 95% intervals are ours.

### 2. Within-sample paired difference (`released_beta - raw_scanner_beta`)

| Model (percentage points, HC3 95% CI) | Paired shift (`offset = 100`) | Leave-one-slide-out range (`14` slides) | Paired shift (`offset = 0`) |
|---|---:|---:|---:|
| Diagnosis only | `-21.89 [-28.11, -15.67]` | `-26.69` to `-16.87` | `-22.06 [-28.49, -15.63]` |
| Diagnosis + published Table S3 cell fractions | **`-21.52 [-27.61, -15.43]`** | **`-26.60` to `-16.86`** | **`-21.66 [-27.91, -15.40]`** |
| `+` age, sex, BMI, and slide indicators | **`-9.64 [-19.25, -0.02]`** | **`-14.51` to `-2.40`** | `-10.24 [-19.93, -0.56]` |

- **Slide confounding & fragility:** Only `3` of `14` BeadChip slides contain both ME/CFS and control samples, so the full slide-adjusted model (`-9.64 pp`, LOO `-14.51` to `-2.40`) is fragile. HC3 intervals assume independent participants conditional on the design and omit shared processing error.
- **Within-slide reversals:** On the `n_ME = 2, n_HC = 4` mixed slide, the raw mean difference is `+1.47 pp` (`+1.98 pp` at `offset = 0`) vs **`-25.0 pp`** in the released matrix, reversing `4/8` cross-group pairs. Those reversals exclude any common strictly increasing transformation of the values on that slide, though they do not by themselves identify which preprocessing step created the shift.
- **Scope note (continuous variation vs. group threshold):** Within cases, continuous raw and released values still correlate strongly (`r = 0.977` after cells, demographics, illness duration, and slide), leaving room for a real within-case correlation that cannot be tested from GEO alone without linked clinical outcomes. Keep continuous within-case variation separate from the case–control threshold.

```bash
python reproduce.py
# Or reuse local copies:
python reproduce.py --data-dir /path/to/gse327255_dir --raw-tar /path/to/GSE327255_RAW.tar
```
