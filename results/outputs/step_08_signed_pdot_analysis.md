# Step 08: Signed P-dot Latent-Mixture Analysis

**Timestamp:** 2026-12-05T18:56:01.526178+00:00

## Sample Counts

- GC MSPs: 197
- Field MSPs: 347

## Sign Analysis (Signed Pdot/P)

| Environment | N | Positive | Negative | Frac. Positive | Median signed Pdot/P (s⁻¹) |
|-------------|---|----------|----------|----------------|----------------------------|
| GC          | 197 | 108 | 89 | 0.548 | 2.698e-18 |
| Field       | 347 | 343 | 4 | 0.988 | 2.831e-18 |

**Difference in positive fraction:** -0.440  
**Fisher exact test p-value:** 5.25e-41

## Latent Mixture (2-component Gaussian on log|Pdot/P|)

### GC Mixture
- Means (dex): ['-17.238', '-16.591']
- Stds (dex): ['0.802', '0.558']
- Weights: ['0.371', '0.629']

### Field Mixture
- Means (dex): ['-17.559', '-17.392']
- Stds (dex): ['0.302', '0.799']
- Weights: ['0.733', '0.267']

### Inferred Acceleration Component
- Mean offset (dex): 0.154
- Std (dex): 0.062

## log|Pdot/P| Base Comparison

- GC mean: -16.831 dex
- Field mean: -17.514 dex
- Difference: 0.684 dex
- t-statistic: 11.70, p = 2.77e-26
- Mann-Whitney U p = 6.91e-31

## Controls on log|Pdot/P|

### Period-Matched Bootstrap (N_boot=2000)
- Mean difference: 0.731 dex
- 16th–84th percentile CI: [0.677, 0.784]
- Two-sided p: 0.0000

### Period+B-Proxy Matched Bootstrap (N_boot=2000)
- Mean difference: 0.512 dex
- 16th–84th percentile CI: [0.469, 0.555]
- Two-sided p: 0.0000
