# Step 55: Cluster Bootstrap

**Generated:** 2026-12-05T18:57:42.306278+00:00

Cluster-level bootstrap (resampling clusters with replacement) to account for
within-cluster dependence.

## Results

| Test | Mean | Std | 95% CI Lower | 95% CI Upper | p-value |
|------|------|-----|--------------|--------------|---------|
| Raw diff (dex) | +0.659 | 0.113 | +0.416 | +0.861 | 0.0000 |
| Period-only resid (dex) | +0.728 | 0.100 | +0.509 | +0.899 | 0.0000 |
| Period+B resid (dex) | +0.177 | 0.033 | +0.106 | +0.236 | 0.0000 |
| Gamma raw | 0.327 | 0.118 | 0.119 | 0.588 | 0.0008 |
| Gamma period-only | 0.406 | 0.093 | 0.242 | 0.610 | 0.0000 |

## Interpretation

- If cluster-bootstrap p-values are **larger** than pulsar-bootstrap p-values,
  the original analysis was inflating significance by treating within-cluster
  pulsars as independent.
- The 95% CI should be used for robust inference.
