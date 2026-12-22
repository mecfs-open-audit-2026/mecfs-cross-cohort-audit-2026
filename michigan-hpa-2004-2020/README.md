# Michigan 24-Hour HPA-Axis Series (2004–2020) — Alternating Two-Hour Boundary Audit

> **Research use only — not clinical advice.** This methodological audit inspects public figures and open comparator data for scientific verification only.

- **Primary publications (same inpatient blood-sampling study — serum cortisol, plasma ACTH, 10-minute sampling 09:00–09:00):**
  - Crofford et al. (2004), `PMID 15157948` (original cohort; CFS, FM, or CFS+FM vs matched controls)
  - Liu et al. (2014), *JASA*, [`PMC3979568`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3979568/), DOI `10.1080/01621459.2013.830071` *(Section 5 noted synchronized pulses, suggested the data-collection environment as a cause, and modeled them with a group-level AR(1) term; they did not describe the two-hour alternation.)*
  - 2015 ACTH-only visualization, *Stat Med*, [`PMC4592415`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4592415/), DOI `10.1002/sim.6579`
  - Pednekar et al. (2020), *IEEE Transactions on Biomedical Engineering* `67(11):3163–3172`, DOI [`10.1109/TBME.2020.2978801`](https://doi.org/10.1109/TBME.2020.2978801), `PMID 32149617`; accepted preprint [`NSF PAR 10141525`](https://par.nsf.gov/servlets/purl/10141525); vector Supplemental Fig. 5 ([Google Drive PDF](https://drive.google.com/uc?export=download&id=1FtbImnF5Tb2MXz6KzXEJKSWLy25U07TW))
- **Independent comparator:** ULTRADIAN ambulatory 20-minute interstitial fluid cortisol (`n = 212`), DataverseNO DOI [`10.18710/5TW8YF`](https://doi.org/10.18710/5TW8YF) (`md_data_controls.csv`, file ID `185909`)

## Reproduced Findings

### 1. Default live-HTTP audit (Pednekar et al. 2020 vector PDF + ULTRADIAN)

Extracted directly from `michigan2020_supp.pdf` with `pdfplumber` (`8,979 / 8,990` observed cortisol diamond markers and `1,051` model-estimated pulse stems across `31` matched pairs; SHA-256 verified):

- **Held-12-hour boundary excess** (`740` complete person-hours outside event windows): mean `|Δlog cortisol|` is **`0.411`** ending on the hour vs **`0.194`** inside the same hours (excess **`0.217 [0.155, 0.278]`**).
- **Alternating even (+up) vs odd (−down) hour boundaries (supported by step size and phase, not the count alone):**
  - On average across `62` traces, cortisol steps up at all `12` even hours and down at all `12` odd hours: `10`-min cadence gives **`24/24`** boundaries agreeing across mean log, median log, and raw concentration changes; **`84.3%`** of `1,485` individual boundaries agree (`13/62` individual traces show every observed boundary in the alternating direction); signed mean **`+0.311 [+0.242, +0.380]`** log units (`28/31` pairs positive).
  - **Phase-shift nulls (keeping each series intact):** shifting the hour grid by `10–50` minutes gives `10–17/24` and a maximum signed mean step of **`+0.027`** (vs observed `+0.311`); shifting each pair's clock at random (`5,000` runs) yields `24/24` in **`1.4%`** of runs but never a mean step above **`0.110`** (`0/5,000 >= 0.311`).
  - `20`-min subsample: **`24/24`**, signed mean **`+0.317`**. Whole-hour mean contrast: **`+0.308 [+0.237, +0.378]`** log units.
- **Matched-pair correlation & equality across groups:**
  - Alternating log-cortisol jump correlates **`r = 0.905`** (`p = 2.923e-12`, `n = 31` pairs) between each patient and their paired control.
  - **The step is the same size in patients and controls** (patient minus control difference **`-0.003 [-0.037, +0.031]`** log units, `p = 0.856`). Whether Pednekar et al.'s reported clearance and amplitude differences survive removing the step needs the authors' own code; an approximate refit suggests they may be sensitive to it.
- **Cross-member block-withheld shift MAE (`µg/dL`):** linear `1.699`, log `1.468`, `log(x + 1)` `1.361`, competitive-RIA example curve `1.360`, `log(x + 3)` `1.349`. **Several compressive transforms fit about equally well; this does not identify an assay mechanism.** Block-orientation check: **`7/7`** alternative 6-sample orientations produce larger mean `|Δlog|` jumps than observed (`0.368`).
- **Model-estimated pulse concentration (20 min before even vs odd hours, `31` pairs):**
  - The step concentrates inferred pulses before even hours: **`36.56%`** of pulse **amplitude** falls in the 20-minute windows before even hours and **`5.62%`** before odd hours (`+30.95 pp [+22.83, +39.06]`), against **`16.7%` expected in each** window.
  - By pulse **count**, **`35.92%`** falls before even hours and **`5.91%`** before odd hours (`+30.01 pp [+23.25, +36.77]`), again against `16.7%` expected in each.
  - Cross-partner gain-scale shift → pulse excess: control→patient **`r = 0.797`**, patient→control **`r = 0.697`**. Disjoint-clock (excluding 21:00 boundary) control(day)→patient(night): **`r = 0.673`**; mean of 4 opposite-half pairings **`r = 0.607`**.
- **13 CFS-only pairs (04:00–09:00 displayed pulse sums & energy):**
  - Pulse amplitude sums: patient mean **`38.43`** vs control mean **`30.64`** (`11/13` patients higher, median diff **`+5.04`**, Wilcoxon `W = 17`, asymptotic **`p = 0.04639946`**, exact `p = 0.047852`), resolving the sign contradiction in the preprint and the published abstract.
  - Displayed pulse energy (`L2` norm) gives asymptotic `p = 0.0392` vs printed `p = 0.0277` (unexplained minor discrepancy).
- **Preprint Fig. 6 box-plot duplication:** In the accepted preprint, both panels of Fig. 6 (`x = 341.54` and `x = 463.44`) show the same box plot, both labelled `Energy of Hormone Secretion Events` (`17` matching line segments after horizontal translation — `12` frame/tick marks and `5` box-plot data segments, `max abs diff = 0.005003 pt`); the `absolute value` panel described in the caption is missing. The journal version was not checked.
- **Drawn pulse count question:** The drawn Supplemental Fig. 5 shows fewer than `15` pulses in **`11 / 62`** people (`0 / 62` above `22`), whereas the paper describes `15–22` as its range; faint or overlapping stems may have been lost in rendering, so this is flagged as a question for the authors.
- **Independent ULTRADIAN comparator (`212` adults, `4,847` boundaries, 20-min cadence):** **`10/24`** boundaries match the alternating sign; signed mean **`-0.0010`**.

### 2. Optional cross-publication figure checks (`--liu2014-pdf`, `--acth2015-pdf`)

Because PMC and EuropePMC return HTTP `403` to automated HTTP clients, `reproduce.py` accepts the open-access PDFs downloaded in a browser and pairs them with pure pixel-axis calibration tables in `calibration/` (`ticks_patients.tsv`, `ticks_controls.tsv`, `axis_2015.tsv`):

- **Liu et al. (2014) `PMC3979568` Figs. 1–2 (`n = 71`: `36` patients, `35` controls):**
  - Liu et al. (Section 5) noted synchronized pulses, suggested the data-collection environment as a cause, and modeled them with a group-level AR(1) term; they did not describe the two-hour alternation.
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

There is no clear evidence that the alternating 2-hour clock pattern produces the reported patient–control ACTH–cortisol coupling gap, and the estimates remain compatible with equal coupling. All figures come from the same historical study (CFS, FM, or both) and cannot identify the source of the boundary step (assay run order, calibration, shared processing, or transformation) without original instrument records. Raster separation introduces gaps and damping; treat figure-derived estimates as approximate.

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
