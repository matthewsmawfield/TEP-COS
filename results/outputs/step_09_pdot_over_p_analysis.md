# Step 09: Pdot/P Parallel Observable Analysis

**Timestamp:** 2026-12-05T18:56:12.879474+00:00

## Base Sample (step_02)

Counts: 197 GC MSPs, 347 field MSPs

### Base Comparison (log|Pdot/P|)

| Statistic | GC | Field | Difference |
|-----------|-----|-------|------------|
| Mean (dex) | -16.831 | -17.514 | 0.684 |
| Std (dex) | 0.731 | 0.494 | — |
| t-test | — | — | t = 11.70, p = 2.77e-26 |
| Mann-Whitney | — | — | p = 6.91e-31 |

### Controls on log|Pdot/P|

| Control | Diff (dex) | 16th–84th CI | p (two-sided) |
|---------|------------|--------------|---------------|
| Period-matched | 0.731 | [0.677, 0.784] | 0.0000 |
| Period+B-proxy | 0.512 | [0.469, 0.555] | 0.0000 |

## Hybrid Sample (step_06)

Counts: 198 GC MSPs, 347 field MSPs

### Base Comparison (log|Pdot/P|)

| Statistic | GC | Field | Difference |
|-----------|-----|-------|------------|
| Mean (dex) | -16.825 | -17.514 | 0.689 |
| Std (dex) | 0.733 | 0.494 | — |
| t-test | — | — | t = 11.79, p = 1.29e-26 |
| Mann-Whitney | — | — | p = 3.55e-31 |

### Hybrid Period-Matched Control

- Mean difference: 0.736 dex
- 16th–84th percentile CI: [0.682, 0.789]
- Two-sided p: 0.0000

## Manuscript Summary

| Observable | Raw diff (dex) | Controlled residual (dex) | p-value |
|------------|----------------|---------------------------|---------|
| log|Pdot| (existing) | 0.59 | 0.606 (period-matched) | < 10⁻¹³ |
| log|Pdot/P| (this work) | 0.68 | 0.73 (period-matched) | 0.0000 |
| log|Pdot/P| hybrid | 0.69 | 0.74 (period-matched) | 0.0000 |
