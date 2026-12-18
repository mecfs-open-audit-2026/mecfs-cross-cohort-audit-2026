# Public Raw-Data Audits of Published ME/CFS Studies and Assay Tools

Standalone Python and R scripts checking concrete technical artifacts in public ME/CFS datasets, published supplements, and clinical screening/assay tools. Every number reported here is computed directly from open public downloads — no controlled-access data, no precomputed summaries, and no trust in any external pipeline required.

*Transparency note:* These checks surfaced during an extended AI-assisted systematic review of public ME/CFS datasets. Because AI-assisted reviews can easily overreach, this repository is deliberately limited to self-contained scripts that run directly on the original public files so any researcher can verify or refute every number in minutes.

---

## Included Checks (100% Public Downloads)

| Folder | Target Publication / Tool | Public Data Source | Core Reproduced Finding |
|---|---|---|---|
| [`yu-2026-mri/`](yu-2026-mri/) | Yu et al., *Hum Brain Mapp* (2026), `10.1002/hbm.70505` | [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (`134` scans) | Native image grids split into two non-overlapping pitch orientations `~29°` apart (`29/67` ME/CFS vs `15/67` controls), while physical scanner head pitch differs by `<0.7°`. Mean white-matter restricted fraction reverses within both orientations (`0.081570` vs `0.081192` negative; `0.084268` vs `0.084245` positive; `0.083101` vs `0.083562` combined), and six-covariate OLS shifts from **`-0.387 SD [-0.750, -0.024]`** to **`+0.003 SD [-0.313, +0.320]`** after adding the orientation indicator. Diffusion-grid NII metrics only (not `1H-MRS`). |
| [`chalder-2026-ptprn2/`](chalder-2026-ptprn2/) | Chalder et al., *J Transl Med* (2026), `10.1186/s12967-026-08162-6` | [`GEO GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) (`150` raw `.idat.gz`) + PMC Table S3 | Streaming all `150` raw BeadChip scanner files shows that the reported `-22.00 pp` saliva hypomethylation at `PTPRN2 (cg19803194)` (`63.57%` vs `85.56%` released) is **`-0.10 pp`** (`74.97%` vs `75.07%`) in raw IDAT readings (`-21.85` vs `-0.33 pp` cell-adjusted). Only `3/14` slides contain both groups. Within cases, continuous raw and released values still correlate (`r = 0.9768`). |
| [`vu-2023-ccr5/`](vu-2023-ccr5/) | Vu et al., *Cell Rep Med* (2023), `10.1016/j.xcrm.2023.101373` | [`PMC10829790`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10829790/) Data S11 + `CellChat v1.1.3` | In `CellChat v1.1.3` `PPI.human.rda`, `CCL5` is the sole neighbor of `CCR1` and `CCL5 + CCL11` are the sole neighbors of `CCR3`, fixing the zero-receptor `smoothData` `CCR1/CCR3` odds ratio algebraically at `7/4 = 1.750000`. Published Data S11 into platelets (cluster 19) gives **`1.750246`** in ME/CFS (`17 -> 19`) and **`1.750000`** across all three control sources. Separate monocyte `CCL3`/`CCL4` findings are unaffected. |
| [`trial-assay-checks/`](trial-assay-checks/) | Fluge et al. (*PLOS ONE* 2024); Jason & Sunnquist (*Front Pediatr* 2018); Eldjarn et al. (*Nature* 2023) | PLOS ONE S4, Frontiers `Data_Sheet_3.docx`, OSF `qkrwz`, Nature `ST6`/`ST19` | Continuous `ΔSF-36 PF` cuts out-of-arm MSE predicting 18-month `RituxME` step change by **`29.80%`** vs **`6.72%`** for binary `≥10` gain; the 2018 `DSQ-SF` SPSS `> 0` vs prose `≥ 2` discrepancy shifts screening by **`19.24 pp`** (`499` vs `403`) in Froehlich et al.; `SomaScan 5412-53` (annotated `CD27`) correlates at **`ρ = −0.031`** with Olink `CD27` and maps `14/14` trans-pQTLs to `chr3` `HRG`. |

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

python vu-2023-ccr5/reproduce.py
Rscript vu-2023-ccr5/reproduce_ppi_matrix.R
python yu-2026-mri/reproduce.py
python chalder-2026-ptprn2/reproduce.py
python trial-assay-checks/reproduce.py
# Optional 144 MB Eldjarn et al. (2023) Nature supplement check:
python trial-assay-checks/reproduce.py --download-eldjarn
```

See each subfolder's `README.md` for local-cache CLI flags and scope notes.

---

## Citations & License

All analyses rely exclusively on publicly deposited upstream datasets; please cite the original publications listed in the table above. Scripts are released under the [MIT License](LICENSE) for methodological replication and critical review only (not clinical or medical advice).
