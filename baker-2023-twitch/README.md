# Baker et al. (2023) — Twitch-Interpolation Z-Score Halving and Negative-Ratio Audit

Audit of Baker et al., *Brain Communications* (2023, 5(3):fcad122,
[DOI 10.1093/braincomms/fcad122](https://doi.org/10.1093/braincomms/fcad122),
[`PMC10257363`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10257363/)) using
[`fcad122_supplementary_data.zip`](https://pmc-oa-opendata.s3.amazonaws.com/PMC10257363.1/fcad122_supplementary_data.zip)
(631 KB) and controls from Maffitt et al., *Sci Rep* (2024,
[`PMC11024107`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11024107/),
`41598_2024_59232_MOESM3_ESM.xlsx`, 26 KB). Research use only; not clinical
advice.

**Verdict:** Secondary claim affected — the core group comparisons and direction of post-COVID fatigue findings hold (no sign flips); all 31 Table 2 patient z-score means are halved relative to Table 1, and 4 of 84 participants have negative peripheral fatigue values implying negative fatigued twitch forces under the published equations.

## Summary

Baker et al. used electrical nerve stimulation during muscle contraction
(twitch interpolation) to separate brain-driven from muscle-level fatigue in 34
people with post-COVID fatigue (pCF) and 50 controls. Auditing the public
supplementary tables reveals two exact arithmetic properties. First, every
`Z Mean` in Table 2 across all 31 matched metrics is exactly half of Table 1's
pCF z-score mean, while standard deviations match identically (no sign flips).
Second, 4 of 84 participants (3 pCF, 1 control) have negative peripheral
fatigue values down to -47.28% paired with fatigued central activation below
100% — which under the supplement's published equations forces both fatigued
twitch forces to be negative. Without the original MATLAB code or raw force
traces, the cause of those negative values remains open.

## Main findings

Across all 31 matched metrics, Table 2 `Z Mean` equals 0.5 times Table 1's pCF
z-score mean (`max |ratio - 0.5|` = 1.199e-13), while Table 2 `Z Stand. Dev`
matches Table 1 `SD` (`max diff` = 6.661e-16). This halving scales down Table 2
means without reversing signs or explaining negative peripheral fatigue values.

Page 9 of `Supplementary_material.pdf` defines `P = 100 * (R1 / R0)`
(`TI_PeriphFatigue`) and `A1 = 100 * (1 - S1 / R1)` (`TI_CA_fatigued`), so
`S1 / R1 = 1 - A1 / 100`. Assuming `R0 > 0`, `P < 0` forces `R1 < 0` and
`A1 < 100` forces `S1 / R1 > 0` — requiring both `R1 < 0` and `S1 < 0`. In the
raw-unit Baker workbook (n = 84: 34 pCF, 50 controls), `TI_PeriphFatigue` spans
-47.28% to 98.18% with 4 negative rows (3 pCF, 1 control), all 4 with
`A1 < 100`; `TI_CA_fatigued` reaches 367.08% in controls (137.67% in pCF).
Maffitt et al. (2024) ESM3 controls (n = 50) match Baker controls identically
(mean 67.09, SD 25.24, min -47.28, max 98.18, 1 negative). An optional Farey
quantization test (`--check-quantization`, N <= 1e8, tol 2e-14) on `(P/100,
1 - A0/100)` finds 0 of 84 rows (100 shifts: mean 0.03, max 1; positive control
100 of 100), giving no evidence for or against either sign convention.

### Table 1 vs Table 2 z-score halving on twitch-interpolation metrics

| Metric | n (pCF) | Table 1 z mean | Table 2 Z mean | Ratio | SD (T1 = T2) |
|---|---:|---:|---:|---:|---:|
| `TI_PeriphFatigue` | 34 | -0.736124 | -0.368062 | 0.500000 | 1.219381 |
| `TI_CA_fatigued` | 34 | -0.330100 | -0.165050 | 0.500000 | 0.439226 |
| `TI_CA_baseline` | 34 | -0.213527 | -0.106764 | 0.500000 | 0.787239 |

## What holds up and limits

Credit belongs to the authors for openly releasing participant-level workbooks.
Neither `P < 0` nor `A1 > 100` is a literal physical proportion, yet without
MATLAB code or raw force traces, baseline shifts, noise, artifact handling, or
another formula convention remain possible; this script preserves published
numbers without substituting `100 - P`. Baker omits `MVC` and `TI_TwitchMax`;
optional Germann et al. (2025) Figshare checks (DOIs
10.6084/m9.figshare.30959933, 30993514, 31446116; HTTP 403 to bots) use
`--include-germann`.

## Questions for the authors

1. Was the exact factor-of-2 reduction in Table 2 z-score means across all 31
   metrics an unintended summary-table calculation error?
2. Could the MATLAB script be shared to clarify what produces negative
   `TI_PeriphFatigue` (-47.28%) and `TI_CA_fatigued` up to 367.08%?

## Reproduce

```bash
python baker-2023-twitch/reproduce.py
# Optional flags:
#   --check-quantization               (run N <= 1e8 Farey common-denominator test)
#   --skip-maffitt                     (skip Maffitt et al. 2024 ESM3 check)
#   --cache-dir /path/to/cache         (default: system temp directory)
#   --include-germann --germann-dir D  (audit browser-downloaded Figshare workbooks)
```
