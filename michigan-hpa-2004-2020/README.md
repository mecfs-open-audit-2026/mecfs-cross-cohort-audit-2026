# Michigan 24-Hour HPA-Axis Series (2004–2020) — Alternating two-hour boundary audit

- **Primary publications (same inpatient plasma study, 10-minute sampling 09:00–09:00):**
  - Crofford et al. (2004), `PMID 15157948` (original cohort; CFS, FM, or CFS+FM vs matched controls)
  - Liu et al. (2014), *JASA*, [`PMC3979568`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3979568/), DOI `10.1080/01621459.2013.830071`
  - 2015 ACTH-only visualization, *Stat Med*, [`PMC4592415`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4592415/), DOI `10.1002/sim.6579`
  - Pednekar et al. (2020), *Sci Rep*, `PMID 32149617`; preprint [`NSF PAR 10141525`](https://par.nsf.gov/servlets/purl/10141525); vector Supplemental Fig. 5 ([Google Drive PDF](https://drive.google.com/uc?export=download&id=1FtbImnF5Tb2MXz6KzXEJKSWLy25U07TW))
- **Independent comparator:** ULTRADIAN ambulatory 20-minute interstitial fluid cortisol (`n = 212`), DataverseNO DOI [`10.18710/5TW8YF`](https://doi.org/10.18710/5TW8YF) (`md_data_controls.csv`, file ID `185909`)

## Reproduced Findings

### 1. Default live-HTTP audit (Pednekar et al. 2020 vector PDF + ULTRADIAN)

Extracted directly from `michigan2020_supp.pdf` with `pdfplumber` (`8,979 / 8,990` observed cortisol diamond markers and `1,051` model-estimated pulse stems across `31` matched pairs; SHA-256 verified):

- **Held-12-hour boundary excess** (`740` complete person-hours outside event windows): mean `|Δlog cortisol|` is **`0.411`** ending on the hour vs **`0.194`** inside the same hours (excess **`0.217 [0.155, 0.278]`**).
- **Alternating even (+up) vs odd (−down) hour boundaries:**
  - `10`-min cadence: **`24/24`** boundaries agree across mean log, median log, and raw concentration changes; **`84.3%`** of `1,485` individual boundaries; signed mean **`+0.311 [+0.242, +0.380]`** log units.
  - `20`-min subsample: **`24/24`**, signed mean **`+0.317`**. Whole-hour mean contrast: **`+0.308 [+0.237, +0.378]`** log units.
- **Matched-pair correlation:** alternating log-cortisol jump correlates **`r = 0.905`** (`p = 2.923e-12`, `n = 31` pairs) between each patient and their paired control.
- **Cross-member block-withheld shift MAE (`µg/dL`):** linear `1.699`, log `1.468`, competitive-RIA example curve `1.360`, `log(x + 3)` `1.349`. Block-orientation check: **`7/7`** alternative 6-sample orientations produce larger mean `|Δlog|` jumps than observed (`0.368`).
- **Model-estimated pulse concentration (20 min before even vs odd hours, `31` pairs):**
  - Amplitude share: **`36.56%`** vs **`5.62%`** (`+30.95 pp [+22.83, +39.06]`).
  - Pulse count share: **`35.92%`** vs **`5.91%`** (`+30.01 pp [+23.25, +36.77]`).
  - Cross-partner gain-scale shift → pulse excess: control→patient **`r = 0.797`**, patient→control **`r = 0.697`**. Disjoint-clock (excluding 21:00 boundary) control(day)→patient(night): **`r = 0.673`**; mean of 4 opposite-half pairings **`r = 0.607`**.
- **13 CFS-only pairs (04:00–09:00 displayed pulse sums):** patient mean **`38.43`** vs control mean **`30.64`** (`11/13` patients higher, median diff **`+5.04`**, Wilcoxon `W = 17`, asymptotic **`p = 0.04639946`**, exact `p = 0.047852`), resolving the sign contradiction in the 2020 preprint text.
- **Preprint Fig. 6 duplication:** both panels at `x = 341.54` and `x = 463.44` carry `Energy of Hormone Secretion Events` labels and `17` identical line segments (`max abs diff = 0.005003 pt` after horizontal translation).
- **Independent ULTRADIAN comparator (`212` adults, `4,847` boundaries, 20-min cadence):** **`10/24`** boundaries match the alternating sign; signed mean **`-0.0010`**.

### 2. Optional cross-publication figure checks (`--liu2014-pdf`, `--acth2015-pdf`)

Because PMC and EuropePMC return HTTP `403` to automated HTTP clients, `reproduce.py` accepts the open-access PDFs downloaded in a browser and pairs them with pure pixel-axis calibration tables in `calibration/` (`ticks_patients.tsv`, `ticks_controls.tsv`, `axis_2015.tsv`):

- **Liu et al. (2014) `PMC3979568` Figs. 1–2 (`n = 71`: `36` patients, `35` controls):**
  - On-the-hour alternating means: cortisol **`24/24`** positive, ACTH **`19/24`** opposite-sign.
  - Mean cosine of the ACTH–cortisol phase gap at `11 / 12 / 13` cycles per day:
    - Patients: `+0.439 / -0.379 / +0.306`
    - Controls: `+0.343 / -0.280 / +0.375`
    - Combined: `+0.392 / -0.330 / +0.340`
- **2015 ACTH-only plot `PMC4592415` Fig. 1 (`36` paired panels):**
  - Opposite-sign hourly boundaries: light (patients) **`22/24`** (`-0.058 [-0.085, -0.032]`), dark (controls) **`22/24`** (`-0.066 [-0.086, -0.045]`), combined (`72` curves) **`24/24`** (`-0.062 [-0.078, -0.046]`); paired light-vs-dark **`r = 0.524`** (`p = 1.038e-03`).

## Important Caveat: Directed ACTH Lead Survives Dephasing

Removing each participant's repeating 2-hour profile and slow drift in Liu et al. (2014) leaves a **positive ACTH lead over cortisol** in both groups (`10–30 min` lag asymmetry, `10,000` whole-panel bootstrap resamples):
- Before removing the 2-hour profile: patients **`0.156`**, controls **`0.179`**, diff `-0.023 [-0.113, +0.068]`, ratio **`0.87 [0.45, 1.49]`**.
- After removing the 2-hour profile: patients **`0.185`**, controls **`0.248`**, diff `-0.063 [-0.160, +0.036]`, ratio **`0.75 [0.44, 1.18]`**.

There is no clear evidence that the alternating 2-hour clock pattern produces the reported patient–control gap, and the estimates remain compatible with equal coupling. All figures come from the same historical study (CFS, FM, or both) and cannot identify the source of the boundary step (assay run order, calibration, shared processing, or transformation) without original instrument records. Raster separation introduces gaps and damping; treat figure-derived estimates as approximate.

## Dependencies & Run

Requires `numpy`, `pandas`, `scipy`, `requests`, `pdfplumber`, and `Pillow` (plus `poppler-utils` `pdfimages` or `pypdf` for the optional PMC PDF flags).

```bash
# Default (100% live HTTP downloads, no manual files):
python michigan-hpa-2004-2020/reproduce.py

# Optional browser-downloaded PMC PDFs:
python michigan-hpa-2004-2020/reproduce.py \
  --liu2014-pdf /path/to/PMC3979568.pdf \
  --acth2015-pdf /path/to/PMC4592415.pdf
```
