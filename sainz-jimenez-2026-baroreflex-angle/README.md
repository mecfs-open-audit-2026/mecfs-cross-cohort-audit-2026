# Sáinz-Jiménez et al. (2026): Long COVID Geometric Baroreflex Angle Audit

Paper: Sáinz-Jiménez, Romero Fragoso, Salazar Calderon, ..., Estañol & Aceves-Buendia, *Frontiers in Cardiovascular Medicine* (Jul 14, 2026; Vol. 13, `1830347`), [DOI 10.3389/fcvm.2026.1830347](https://doi.org/10.3389/fcvm.2026.1830347) (`PMC13410891`, PMID `42524295`).  
Public data: OSF project [`hb6mn`](https://osf.io/hb6mn/) (50 paired supine and active-standing Finapres beat-to-beat recordings analysed: 36 Long COVID patients and 14 controls).  
Research use only; not clinical advice.

**Verdict:** Confounded (the geometric baroreflex angle `θ` and its bimodal 40.65° subgroup split) — in `OSF:hb6mn`, `θ` tracks the ratio of heartbeat-interval spread to blood-pressure spread (`γ = SD(ΔIBI) / [10 × SD(ΔSBP)]`) rather than blood-pressure-to-heart-rate coupling; destroying beat-to-beat synchronization via circular shifts leaves 50 of 50 supine and 48 of 50 standing `< 40°` classifications unchanged (standing AUC 0.897 vs 0.901 observed), while standard regression baroreflex sensitivity falls to chance, and `log(γ)` is unimodal (p = 0.512) rather than bimodal; raw resting heart rate, heart-rate variability, and standard baroreflex sensitivity do differ strongly in the deposited recordings, alongside a complete CSV export-format split and no main-text demographic matching table.

## Summary

Sáinz-Jiménez et al. proposed a geometric baroreflex metric — the tilt angle `θ` of a 95% confidence ellipse fitted to beat-to-beat changes in blood pressure (`ΔSBP`) and heartbeat interval (`ΔIBI`, divided by 10) — and used a reported bimodal split at 40.65° to classify Long COVID patients into autonomic subgroups. Re-deriving `θ` from the 50 paired recordings in `OSF:hb6mn` reproduces Table 1's averages and heart-rate variability correlations, but shows that `θ` does not isolate baroreflex coupling. Algebraically, `θ` is driven mainly by how widely heartbeat intervals vary relative to blood pressure (`γ`), a ratio that uses zero covariance between the two signals. Destroying beat-to-beat pairing by shifting or shuffling the recordings preserves 50 of 50 supine and 47–48 of 50 standing `< 40°` classifications and retains standing discrimination (~0.90 AUC), whereas true coupling metrics fall to zero and chance. Moreover, the apparent bimodal split near 40.65° arises from passing a unimodal `log(γ)` through a steep eigenvector transition centered at `γ = 1` (45°), and unshifted supine coupling `r(ΔSBP, ΔIBI)` does not differ between patients and controls (0.50 vs 0.53, p = 0.991).

## Main findings

The published conic formula `cot(2θ) = (A* - C*) / B*` equals the leading principal-component eigenvector angle of `Cov(ΔSBP, ΔIBI / 10)` to machine precision (1.3e-13° when covariance is positive) and reproduces Table 1 closely (controls 77.28° supine and 55.75° standing vs published 76.71° and 57.32°; `< 40°` patient group 19.17° vs 19.81°; `RMSSD` correlation 0.921 vs 0.90). Because `cot(2θ) = [Var(ΔSBP) - Var(ΔIBI/10)] / [2·Cov]`, the angle crosses 45° whenever `γ = 1` regardless of covariance. In the deposited traces, the variance gap dominates covariance in most supine recordings (median `|2·Cov| / |Var(ΔIBI/10) - Var(ΔSBP)|` = 0.765; below 1.0 in 34 of 50 supine and 23 of 50 standing recordings). Consequently, the zero-covariance ratio `γ` matches `θ` closely (`ρ = 0.958` supine, `0.968` standing), reproduces all 50 of 50 supine `< 40°` and `< 45°` labels, and achieves higher standing separation (AUC 0.921) than `θ` itself (0.901).

| Audit check (`OSF:hb6mn`, 36 paired patients vs 14 controls) | Observed result | Context |
|---|---|---|
| Zero-covariance spread ratio `γ` vs `θ` | `ρ = 0.958` sup / `0.968` ortho; `γ < 1` matches `50/50` sup `< 40°` | `γ` standing AUC 0.921 > `θ` AUC 0.901 |
| 50 random circular shifts (`>= 30` beats) | `θ` keeps `50/50` sup & `48/50` ortho `< 40°`; ortho AUC 0.897 (half-shift 0.913) | OLS BRS falls 9.12 -> -0.01 (AUC 0.869 -> 0.500); `r` -> 0.00; BEI 0.55 -> 0.25 |
| 50 random `ΔIBI` shuffles (exact marginal SD) | `θ` keeps `50/50` sup & `47/50` ortho `< 40°`; ortho AUC 0.902 vs 0.901 obs | OLS BRS falls to -0.03 (AUC 0.467); `r` -> 0.00 |
| Bimodal 40.65° split check (`n = 36` patients) | `log(γ)` Shapiro-Wilk p = 0.512 (unimodal) vs `θ` p = 0.011 | Eigenvector slope peaks at 53.9°/unit near `γ = 1` (45°), hollowing center |
| Unshifted beat-to-beat coupling `r(ΔSBP, ΔIBI)` | Supine 0.50 (patients) vs 0.53 (controls), MW p = 0.991, AUC 0.498 | Lag-1 supine `r` also null (+0.13 vs -0.01, p = 0.133) |
| Export format & quantization (`50` paired CSVs) | All 14 controls use 2-col seconds CSV vs all 36 paired patients multi-col ms CSV | Control median step 7.5 ms (9/14 at 5–10 ms) vs patient 1.0 ms (88.9% at 1 ms; cause not recorded) |

Destroying beat-to-beat pairing separates genuine coupling from spread-ratio effects. Across 50 random circular shifts (`>= 30` beats), `θ` keeps 50 of 50 supine and 48 of 50 standing `< 40°` classifications (standing AUC 0.897; half-window shift 0.913), and random `ΔIBI` shuffles preserve 50 of 50 supine and 47 of 50 standing labels (standing AUC 0.902). Meanwhile, true regression baroreflex slope (`Cov(ΔSBP, ΔIBI) / Var(ΔSBP)`) falls from 9.12 to -0.01 ms/mmHg (AUC 0.869 to 0.500), `r(ΔSBP, ΔIBI)` drops from 0.51 to 0.00, and the Baroreflex Effectiveness Index halves (0.55 to 0.25 supine). Un-normalized Sequence BRS slope also retains `ρ = 0.946` and AUC 0.927 under circular shift because chance aligned ramps still scale with `SD(ΔIBI)/SD(ΔSBP)`, explaining why validating `θ` against Sequence BRS did not detect this confound. In the 36 paired patients, `log(γ)` is consistent with a unimodal normal distribution (p = 0.512; 14 patients `< 40°` vs 22 `>= 40°`), while the steep eigenvector slope at `γ = 1` (53.9° per unit `log(γ)`) mechanically empties the middle angles around 40°–45°.

## What holds up and limits

The authors openly released the raw beat-to-beat recordings and noted in *Future directions* that larger cohorts are needed to evaluate age, sex, and severity. The deposited files do show large raw differences in resting heart rate (73.3 vs 58.4 bpm, d = +1.74, p = 7.3e-6), heart-rate variability (`SDNN` 40.2 vs 84.0 ms, d = -2.91, p = 2.3e-7; `RMSSD` 34.1 vs 79.6 ms, d = -2.03, p = 4.4e-6), Sequence BRS (11.8 vs 28.0 ms/mmHg, d = -2.49, p = 7.9e-7), and ordinary least-squares BRS (supine AUC 0.869, standing 0.861; 80% power covers d >= 0.901). However, the main text includes no age, sex, or BMI comparison table between groups (patients are 82% female; controls average 58 bpm and 80 ms `RMSSD`), and all 14 control CSVs use a two-column seconds-formatted export with coarser quantization whereas all 36 paired patient CSVs use multi-column millisecond exports (cause not recorded), leaving the role of selection or recording pipeline open.

## Questions for the authors

1. Because `θ` keeps 50 of 50 supine and 48 of 50 standing `< 40°` classifications (~0.90 standing AUC) after circular shifts that remove beat-to-beat coupling, while unshifted supine `r(ΔSBP, ΔIBI)` does not differ between groups (p = 0.991), what does `θ` add beyond `SD(ΔIBI) / [10 × SD(ΔSBP)]`?
2. Since `log(γ)` is unimodal in the 36 paired patients (p = 0.512) and the eigenvector transition peaks at `γ = 1` (`θ = 45°`) set by `k = 10`, does the bimodal split at 40.65° persist if `k` changes or when tested directly on `log(γ)`?
3. Why do all 14 control sequence CSVs use a two-column seconds-formatted export (median step 7.5 ms) whereas all 36 paired patient CSVs use multi-column millisecond exports (median 1.0 ms), and could age-, sex-, and BMI-matched comparisons be shared publicly or under controlled access?

## Reproduce

Runs cold in about 71 seconds (~198 MiB peak RSS; ~42 seconds compute after OSF streams `hb6mn-osfstorage-archive.zip`), downloading `OSF:hb6mn` directly with zero folder names or filenames printed. Full Table 1 checks, decoupling grids, and unshifted coupling tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python sainz-jimenez-2026-baroreflex-angle/reproduce.py
# Optional flags: --cache-dir /path/to/cache --zip /path/to/hb6mn-osfstorage-archive.zip --data-dir /path/to/extracted
```
