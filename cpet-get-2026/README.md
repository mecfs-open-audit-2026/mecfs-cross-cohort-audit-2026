# `get_GET` Parallel-Tangent Gas Exchange Threshold Audit

Mathematical and truncation audit of [`vj-sarthy/get_GET`](https://github.com/vj-sarthy/get_GET/blob/fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98/gas_exchange_threshold.py)
(commit `fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98`) on open CPET ramps
(`pyoxynet`, Málaga v1.0.1, Brno v1.0.0). Research use only; characterizes
endpoint sensitivity, not clinical accuracy.

**Verdict:** **Main result holds** (methodological note) — the first tangent candidate in `get_GET` does not depend on carbon dioxide (`VCO2`, a property of the method; `VCO2` still enters preprocessing and fallbacks) and shifts 18–35 seconds earlier if ramp ends are trimmed; this characterizes endpoint and truncation sensitivity rather than refuting underlying CPET physiology.

## Summary

During a ramped exercise test (CPET), the gas exchange threshold marks where
carbon dioxide output (`VCO2`) begins rising faster than oxygen uptake (`VO2`).
Auditing the `get_GET` parallel-tangent algorithm reveals an exact algebraic
property: once the retained `VO2` readings are fixed, the first threshold
candidate depends only on `VO2` and not on `VCO2`. As a result, stopping a test
earlier shifts the estimated threshold earlier even when every prior breath is
identical. Trimming the last 60 seconds from open exercise records shifts the
tangent threshold 18–22 seconds earlier on average — and a continuous two-line
hinge fit shifts 16–35 seconds earlier — so shorter Day-2 tests can produce
artificial threshold drops without physiological change.

## Main findings

Under least-squares linear and quadratic fits of `VCO2` on `VO2` with
intercepts (full rank, nonzero curvature), the first parallel-tangent candidate
`X` satisfies an exact identity independent of `VCO2`:

$$
X = \frac{m - b}{2a} = \frac{\operatorname{Cov}(x, x^2)}{2\operatorname{Var}(x)} = \bar{x} + \frac{\operatorname{mean}\!\left((x - \bar{x})^3\right)}{2\operatorname{Var}(x)} = \frac{\sum_{i,j}(x_i - x_j)^2\,\frac{x_i + x_j}{2}}{\sum_{i,j}(x_i - x_j)^2}.
$$

Across 2,000 irregular simulated ramps (with duplicate `VO2` values and both
curvature signs), these expressions match within 1.48e-11 mL/min. On noiseless
ramps spanning 400–2,400 mL/min with true knots at 1,200 and 1,600 mL/min, both
tangent estimates return 1,400.0 mL/min (slope jumps 0.531 and 0.549); cutting
the last 100 s of the second ramp drops its estimate to 1,200.0 mL/min (slope
jump 0.323). Deleting the final 60 s (six 10 s bins) while leaving earlier bins
unchanged shifts both tangent and hinge thresholds earlier across three open
datasets.

### Effect of trimming the final 60 seconds on open CPET recordings

| Dataset | Tangent earlier [95% CI] | Tangent >=100 mL/min | Hinge earlier [95% CI] | Hinge >=100 mL/min |
|---|---:|---:|---:|---:|
| `pyoxynet` (88/88, live) | 21.5 s [14.7, 28.3] | 41/88 (46.6%) | 15.8 s [5.1, 26.5] | 26/88 (29.5%) |
| Málaga v1.0.1 (local) | 18.1 s [15.6, 20.6] (772/807) | 187/772 (24.2%) | 26.1 s [21.3, 30.9] (789/807) | 246/789 (31.2%) |
| Brno v1.0.0 (local) | 20.0 s [10.8, 29.2] (39/42) | 7/39 (17.9%) | 35.1 s [-1.1, 71.4] (39/42) | 12/39 (30.8%) |

## What holds up and limits

In `get_GET`, `VCO2` still enters preprocessing, the slope-jump gate
(`Δslope > 0.1`), and fallbacks; invariance applies specifically to the initial
candidate `X`. Openly releasing `get_GET` enabled this check. Controlled-access
clinical datasets (such as Cornell 2-day CPET) are omitted, and this audit
measures endpoint sensitivity rather than clinical validity.

## Questions for the authors

1. In two-day CPET studies where Day-2 tests end earlier, should automated GET
   rules match the upper `VO2` or time window across days?
2. Should `get_GET` flag when its initial `VO2`-only tangent candidate is used?

## Reproduce

Default run fetches `pyoxynet` (`9113d9dca8b54eb0bd5822f611d83f0bfb48f8b7`)
live (`--cache-dir` overrides temp cache). Optional local PhysioNet archives:
Málaga ([DOI 10.13026/7ezk-j442](https://doi.org/10.13026/7ezk-j442)) and Brno
([DOI 10.13026/hv8f-3w60](https://doi.org/10.13026/hv8f-3w60)):

```bash
python reproduce.py
# Optional local PhysioNet archives:
python reproduce.py --malaga-dir /path/to/malaga --brno-dir /path/to/brno
```
