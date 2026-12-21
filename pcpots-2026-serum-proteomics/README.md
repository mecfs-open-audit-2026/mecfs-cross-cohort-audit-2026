# Post-COVID POTS Serum Proteomics (`PXD052725` / `PMC13832274`) — Platelet Degranulation & Hemolysis Audit

- **Publication:** *Autonomic Neuroscience: Basic and Clinical* (May 2025), [`PMC13832274`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13832274/), PRIDE [`PXD052725`](https://www.ebi.ac.uk/pride/archive/projects/PXD052725) (`N = 9` Post-COVID POTS vs `N = 9` healthy controls, serum LC-MS/MS).
- **Public Upstream Data (Auto-Downloaded Live, `~12 s`):** Open-access `PMC13832274` JATS XML (Tables 1 & 2 and Methods) and the independent Bergen ME/CFS SomaScan 7k serum cohort (`Hoel et al., Cell Reports Medicine 2026`, [`PMC13006441`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13006441/) `mmc2.xlsx`, `N = 79` [`50` ME/CFS, `29` HC], `7,326` aptamers).

---

## Plain-English Summary

A May 2025 serum proteomics study (`PMC13832274`, `N = 9` Post-COVID POTS vs `9` healthy controls) reported `31` significantly altered serum proteins (`28` increased, `3` decreased) and a `14`-protein network module (`M7`) as biomarkers of Post-COVID POTS. Almost every increased protein (`26 / 28` in Table 1 and `13 / 14` in module `M7`, including `GP1BA`, `GP6`, `TREML1`, `PLEK`, `TLN1`, `FLNA`, `PFN1`, `TPM4`, `CFL1`, `TUBA4A`, `FGA`, `F11`, `CA2`, `PARK7`) is a classic **pre-analytical platelet-degranulation, coagulation, or red-blood-cell lysis marker** released when whole blood clots in serum tubes (`>= 30 min` at room temperature followed by low-speed `1,300 × g` centrifugation, as described in the paper's own Methods). Testing these proteins independently across all `7,326` aptamers in the Bergen ME/CFS serum cohort (`PMC13006441`, `N = 79`) shows they are strongly enriched for correlation with canonical platelet markers (`PF4`/`PPBP`/`THBS1`, `MWU p = 3.96e-4`; M7 module `p = 2.97e-3`) and RBC-lysis markers (`HBA1`/`HBB`/`CA1`, `MWU p = 0.039`), and **`19 / 22` measured upregulated PC-POTS proteins shift in the opposite (downward) direction in ME/CFS serum (`median -0.527 SD`)**, illustrating how serum tube handling drives group-level shifts in opposite directions across small cohorts.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Live parsing of `PMC13832274` confirms `28 / 31` Table 1 proteins are upregulated (`26 / 28` canonical platelet-degranulation, actin-cytoskeleton, coagulation, or RBC-lysis proteins) and `13 / 14` `M7` module proteins (including platelet-specific receptors `GP1BA` and `GP6` and alpha-granule receptor `TREML1`) belong to the same contamination panel.
  - Across all `7,326` serum aptamers in the independent Bergen cohort (`PMC13006441`, `N = 79`), the upregulated PC-POTS panel (`28` matched aptamers) is significantly enriched for Spearman correlation with canonical platelet markers (`median r = +0.159` vs background `+0.005`, one-sided `MWU p = 3.96e-4`; M7 module `median r = +0.170, p = 2.97e-3`) and RBC-lysis markers (`median r = +0.125` vs `-0.005`, `p = 0.039`).
  - In the Bergen ME/CFS serum cohort, `19 / 22` measured upregulated PC-POTS proteins shift in the opposite (negative) direction (`median raw beta = -0.527 SD`; `PFN1 -1.03 SD`, `RAB7A -0.82 SD`, `FLNA -0.81 SD`, `ILK -0.77 SD`, `PPIA -0.74 SD`, `TPM4 -0.74 SD`, `PLEK -0.72 SD`), contradicting a reproducible post-infectious upregulation signature.
- **Remains open (not established by this check):**
  - PRIDE `PXD052725` deposits large vendor files (`13.7 GB` `.pdResult`, `13.9 GB` `.msf`, and `24` `.raw` files) without a lightweight per-sample protein intensity matrix; without sample-level clotting-time logs or paired platelet-poor EDTA plasma, we cannot determine whether a small subset of proteins reflects genuine in-vivo platelet hyperreactivity in POTS versus differential ex-vivo tube clotting between clinic patients and healthy controls.
  - Because `N = 9` vs `9` is very small, the `3` downregulated proteins (`IGHG4`, `IGHG2`, `SFTPB`) also require independent replication in platelet-poor plasma before biological interpretation.

## Specific Questions for Authors / Reviewers

1. **Pre-analytical clotting times:** Were clotting duration (`>= 30 min`), time-to-centrifugation, phlebotomy site, and draw order recorded and matched between the `9` Post-COVID POTS patients and `9` healthy controls?
2. **Quality-control contamination panel:** When standard plasma/serum contamination panels (Geyer et al., *EMBO Mol Med* 2019: platelet activation, coagulation, erythrocyte lysis) are regressed out—or when platelet-poor EDTA plasma (`>= 2,500 × g` double-spin) is assayed—do any of the `28` upregulated Table 1 proteins or module `M7` remain significant?
3. **Open quantification matrix:** Will the authors deposit the per-sample protein quantification TSV (with anonymized sample clotting/centrifugation metadata) alongside the `.raw` files in `PXD052725` so independent researchers can test pre-analytical sensitivity directly?

---

## Exact Numbers & Reproduction

| Check (Computed Live From `PMC13832274` XML & `PMC13006441` `mmc2.xlsx`) | Observed Value |
|---|---|
| Table 1 significant proteins (`PMC13832274`, `N = 9 vs 9`) | `31` total (`28` UP, `3` DOWN) |
| Canonical platelet / clotting / RBC-lysis markers in Table 1 UP | **`26 / 28`** (plus `13 / 14` in WGCNA `M7`, including `GP1BA`, `GP6`, `TREML1`) |
| Bergen serum (`PMC13006441`) platelet-score enrichment (Table 1 UP vs `~7,300` bg) | median `r = +0.159` vs `+0.005` (**one-sided `MWU p = 3.96e-4`**) |
| Bergen serum RBC-lysis enrichment (Table 1 UP vs `~7,300` bg) | median `r = +0.125` vs `-0.005` (**one-sided `MWU p = 0.039`**) |
| Sign reversal in Bergen ME/CFS serum (opposite to PC-POTS UP claim) | **`19 / 22` shift DOWN** (`median -0.527 SD`: `PFN1 -1.03`, `FLNA -0.81`, `TPM4 -0.74`, `PLEK -0.72`) |

### Run

```bash
python pcpots-2026-serum-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
