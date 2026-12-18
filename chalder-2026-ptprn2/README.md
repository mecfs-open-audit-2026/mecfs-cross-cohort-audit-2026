# Chalder et al. (2026) — Saliva `PTPRN2 (cg19803194)` raw IDATs vs. released matrix

- **Publication:** Chalder et al., *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08162-6`](https://doi.org/10.1186/s12967-026-08162-6) (`PMC13251012`)
- **Data:** [`GEO GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) (`54` ME/CFS, `21` sedentary controls; `GPL21145` MethylationEPIC manifest) and open-access supplement Table S3 (`12967_2026_8162_MOESM1_ESM.docx`)

`reproduce.py` downloads the public GEO series matrix, released beta matrix, EPIC probe manifest, and Table S3 cell fractions, then streams all `150` raw `.idat.gz` scanner files directly from `GSE327255_RAW.tar` to extract raw `cg19803194` intensities without storing the `~1.3 GB` archive:

| ME/CFS minus controls at `cg19803194` | Released GEO matrix | Direct raw IDAT |
|---|---|---|
| Unadjusted means | `63.57%` vs `85.56%` (**`-22.00 pp`**) | `74.97%` vs `75.07%` (**`-0.10 pp`**; `+0.06 pp` offset 0) |
| Cell-adjusted (reproduces Table S4 `log2 odds = -2.468`) | **`-21.85 pp`** `[-27.76, -15.94]` | **`-0.33 pp`** `[-2.81, +2.16]` (`log2 odds -0.020`) |
| Cells, age, sex, BMI, and slide | `-11.99 pp` `[-25.33, +1.35]` | `-2.36 pp` `[-9.42, +4.71]` |

- **Slide layout:** Only `3` of `14` BeadChip slides contain both ME/CFS and control samples (on the `n_ME = 2, n_HC = 4` mixed slide, raw difference is `+1.47 pp` vs `-24.99 pp` released, reversing `4/8` cross-group pairs).
- **Important scope note:** Within cases, continuous raw and released values still correlate strongly (`r = 0.9768` after cells, demographics, illness duration, and slide), so linked symptom/miRNA relationships could not be retested from GEO alone.

![Raw IDAT vs released matrix at PTPRN2](saliva.png)

```bash
python reproduce.py
# Or reuse local copies:
python reproduce.py --data-dir /path/to/gse327255_dir --raw-tar /path/to/GSE327255_RAW.tar
```
