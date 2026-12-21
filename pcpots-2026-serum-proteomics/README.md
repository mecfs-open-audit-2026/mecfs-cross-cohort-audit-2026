# Post-COVID POTS Serum Proteomics (`PXD052725` / `PMC13832274`) — Platelet, Coagulation & Multi-Institution Handling Audit

- **Publication:** *Autonomic Neuroscience: Basic and Clinical* (May 2025), [`PMC13832274`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13832274/), PRIDE [`PXD052725`](https://www.ebi.ac.uk/pride/archive/projects/PXD052725) (`N = 9` Post-COVID POTS vs `N = 9` healthy controls, serum LC-MS/MS).
- **Public Upstream Data (Auto-Downloaded Live, `~12 s`):** Open-access `PMC13832274` JATS XML (Tables 1 & 2 and Methods), Geyer et al. (*EMBO Mol Med* 2019, [`PMC6835559`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6835559/)) published plasma-quality erythrocyte/platelet/coagulation panels (`EMMM-11-e10427-s003.xlsx`, Table EV2), and the independent Bergen ME/CFS SomaScan 7k serum cohort (`Hoel et al., Cell Reports Medicine 2026`, [`PMC13006441`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13006441/) `mmc2.xlsx`, `N = 79` [`50` ME/CFS, `29` HC], `7,326` aptamers).

---

## Plain-English Summary

A May 2025 serum proteomics study (`PMC13832274`, `N = 9` Post-COVID POTS vs `9` healthy controls) reported `31` significantly altered serum proteins (`28` increased, `3` decreased) and a `14`-protein network module (`M7`) as biomarkers of Post-COVID POTS. Comparing the `28` upregulated Table 1 proteins directly against the external, pre-specified **Geyer et al. (2019, `PMC6835559`, Table EV2)** plasma-quality contamination panels (`94` unique genes across erythrocyte, platelet, and coagulation panels) matches **`12 / 28` (`42.9%`) upregulated proteins** (`7` platelet: `CFL1`, `FLNA`, `PFN1`, `PLEK`, `TAGLN2`, `TLN1`, `TPM4`; `4` coagulation: `F11`, `FGA`, `GP1BA`, `SERPINA5`; `1` erythrocyte: `CA2`) versus `0 / 3` downregulated proteins, while module `M7` includes `3 / 14` Geyer EV2 genes (`GP1BA`, `TAGLN2`, `TLN1`) alongside additional platelet receptors (`GP6`, `TREML1`). Crucially, **cases were recruited from the Johns Hopkins POTS Registry and controls from an NYU study (different institutions)**, so pre-analytical handling differences cannot be separated from biological platelet activation using the published summary tables alone. Testing the `28` upregulated proteins across all `7,326` aptamers in the Bergen ME/CFS serum cohort (`PMC13006441`, `N = 79`) shows they are **modestly enriched for correlation with canonical platelet markers (`PF4`/`PPBP`/`THBS1`: `28` aptamers / `22` genes, median `r = +0.159` vs `+0.005` background, one-sided `MWU p = 3.96e-4`; `4` of `28` aptamers `> 0.30`, `6` negative)** and RBC markers (`median r = +0.125` vs `-0.005`, `p = 0.039`), and **`19` of `22` mapped proteins are lower, not higher, in an ME/CFS serum cohort measured on another platform (`median -0.527 SD`)**.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Live parsing of `PMC13832274` XML confirms `31` Table 1 proteins (`28` UP, `3` DOWN), `14` `M7` module proteins, and two distinct institutional sources: cases from the Johns Hopkins POTS Registry (`IRB00294192`) and controls from an NYU School of Medicine study (`s21-00463`).
  - Live cross-check against Geyer et al. (2019, `PMC6835559`, Table EV2, `94` unique genes across erythrocyte, platelet, and coagulation quality panels) matches **`12 / 28` (`42.9%`)** Table 1 UP proteins (`7` platelet, `4` coagulation, `1` erythrocyte; `0 / 3` Table 1 DOWN) and `3 / 14` `M7` proteins (`GP1BA`, `TAGLN2`, `TLN1`), while other upregulated entries (`GP6`, `TREML1`, `COTL1`, `CNN2`, `PDLIM1`, `TUBA4A`) are also platelet/cytoskeletal proteins.
  - Across all `7,326` serum aptamers in the independent Bergen cohort (`PMC13006441`, `N = 79`), the upregulated PC-POTS panel (`28` aptamers covering `22` genes) is modestly enriched for correlation with canonical platelet markers (`PF4`/`PPBP`/`THBS1`: `median r = +0.159` vs `+0.005` background, one-sided `MWU p = 3.96e-4`; `4/28` above `0.30`, `6/28` negative; `M7` `13` aptamers `median r = +0.170, p = 2.97e-3`) and RBC markers (`HBA1`/`HBB`/`CA1`: `median r = +0.125` vs `-0.005`, `p = 0.039`).
  - In that Bergen ME/CFS serum cohort (a different condition measured on SomaScan rather than LC-MS), `19 / 22` mapped upregulated PC-POTS proteins are lower, not higher, in ME/CFS (`median raw beta = -0.527 SD`), even though the Bergen platelet score itself does not differ significantly between ME/CFS and controls (`+0.17 SD, Welch p = 0.49`).
- **Remains open (not established by this check):**
  - PRIDE `PXD052725` deposits large vendor files (`13.7 GB` `.pdResult`, `13.9 GB` `.msf`, and `24` `.raw` files) without a lightweight per-sample protein intensity matrix; without sample-level clotting-time / transport logs or paired platelet-poor EDTA plasma collected under a single institutional protocol, the public tables cannot separate pre-analytical handling differences between Johns Hopkins and NYU from biological platelet activation in POTS.
  - Because `N = 9` vs `9` is very small, the `3` downregulated proteins (`IGHG4`, `IGHG2`, `SFTPB`) also require independent replication in single-site platelet-poor plasma before biological interpretation.

## Specific Questions for Authors / Reviewers

1. **Multi-institution blood collection (Johns Hopkins vs NYU):** Were blood-draw tubes, room-temperature clotting duration, centrifugation speed/temperature, time-to-freezing, and freeze-thaw cycles matched across the Johns Hopkins POTS Registry cases and NYU healthy controls?
2. **Pre-analytical quality-marker sensitivity:** Given that `12 / 28` upregulated Table 1 proteins appear in Geyer et al.'s (2019) erythrocyte/platelet/coagulation quality panels, do any of the `28` upregulated proteins or module `M7` replicate in single-site, double-spun platelet-poor EDTA plasma (`>= 2,500 × g`)?
3. **Open quantification matrix:** Will the authors deposit the per-sample protein quantification TSV (with anonymized collection/processing batch metadata) alongside the `.raw` files in `PXD052725` so independent researchers can test pre-analytical sensitivity directly?

---

## Exact Numbers & Reproduction

| Check (Computed Live From `PMC13832274`, `PMC6835559` Table EV2 & `PMC13006441` `mmc2.xlsx`) | Observed Value |
|---|---|
| Table 1 significant proteins (`PMC13832274`, `N = 9 vs 9`) & recruitment sites | `31` total (`28` UP, `3` DOWN); **cases: Johns Hopkins POTS Registry; controls: NYU study** |
| Overlap with published Geyer et al. (2019) Table EV2 (`94` quality-panel genes) | **`12 / 28` (`42.9%`) Table 1 UP** (`7` platelet, `4` coagulation, `1` erythrocyte); `0 / 3` DOWN; `3 / 14` `M7` |
| Bergen serum (`PMC13006441`) platelet-score correlation (`28` aptamers / `22` genes) | Modest enrichment: median **`r = +0.159`** vs `+0.005` bg (one-sided **`MWU p = 3.96e-4`**; `4/28 > 0.30`, `6/28 < 0`) |
| Bergen serum RBC-score correlation (`28` aptamers vs `~7,300` bg) | median `r = +0.125` vs `-0.005` (one-sided `MWU p = 0.039`) |
| Direction in Bergen ME/CFS serum (different disease & platform) | **`19 / 22` lower, not higher** (`median -0.527 SD`; Bergen platelet score `+0.17 SD, p = 0.49`) |

### Run

```bash
python pcpots-2026-serum-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
