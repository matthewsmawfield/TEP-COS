# Step 51: Matching Leakage Audit

**Generated:** 2026-12-05T18:54:31.631957+00:00

## Results

| Variant | Residual (dex) | Gamma | Gamma err |
|---------|----------------|-------|-----------|
| Raw (no matching) | +0.672 | 0.322 | +/- 0.108 |
| Period-only matching (5 NN) | +0.740 | 0.402 | +/- 0.089 |
| Period + log(tau_c) matching (5 NN) | +0.169 | 0.079 | +/- 0.015 |
| Period + B-proxy matching (5 NN) | +0.190 | 0.101 | +/- 0.026 |
| Period + B-proxy matching (15 NN) | +0.288 | 0.162 | +/- 0.032 |
| Period + B-proxy cluster-residualized (5 NN) | +0.163 | 0.114 | +/- 0.025 |

## Interpretation

- **Raw** gives the unattenuated signal.
- **Period-only** should recover nearly the full amplitude if matching is clean.
- **Period + B-proxy** will attenuate if B-proxy leaks outcome information.
- **Expanded NN (15)** may over-smooth and further suppress amplitude.
- **Cluster-residualized** subtracts the field mean per cluster; if the field mean
carries density-correlated structure, this will attenuate the slope.
