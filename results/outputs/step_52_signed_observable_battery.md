# Step 52: Signed Observable Battery

**Generated:** 2026-12-05T18:56:58.725237+00:00

## Raw Comparisons

| Observable | GC | Field | Delta | N_GC | N_Field |
|------------|----|-------|-------|------|---------|
| log|Ṗ| | -19.168 | -19.841 | +0.672 | 197 | 347 |
| log|Ṗ/P| | -16.831 | -17.514 | +0.684 | 197 | 347 |
| signed Ṗ/P | 6.333e-18 | 7.039e-18 | -7.063e-19 | 197 | 347 |
| positive-only Ṗ | -19.069 | -19.840 | +0.770 | 108 | 343 |
| negative-only Ṗ | -19.288 | -19.940 | +0.651 | 89 | 4 |
| width / MAD | 0.504 | 0.282 | +0.222 | 197 | 347 |

## Matched Battery

| Variant | Residual | Gamma | Gamma err |
|---------|----------|-------|-----------|
| log|Ṗ|  raw | +0.672 | 0.322 | +/- 0.108 |
| log|Ṗ|  period-only | +0.740 | 0.402 | +/- 0.089 |
| log|Ṗ|  period+B-proxy | +0.190 | 0.101 | +/- 0.026 |
| log|Ṗ/P| raw | +0.684 | 0.342 | +/- 0.089 |
| log|Ṗ/P| period-only | +0.740 | 0.402 | +/- 0.089 |
| log|Ṗ/P| period+B-proxy | +0.220 | 0.123 | +/- 0.032 |
| signed Ṗ/P raw | -0.000 | 0.000 | +/- 0.000 |
| signed Ṗ/P period-only | +0.000 | 0.000 | +/- 0.000 |
| signed Ṗ/P period+B-proxy | -0.000 | 0.000 | +/- 0.000 |

## Interpretation

- **log|Ṗ/P|** is the direct acceleration observable; if TEP acts on Ṗ/P, this
  should show the cleanest signal.
- **signed Ṗ/P** preserves direction; an excess of negative values in GCs
  indicates acceleration-dominated line-of-sight components.
- **positive-only / negative-only** isolate the intrinsic and acceleration
  branches respectively.
- **width / MAD** tests whether the effect manifests as broadening rather than
  a mean shift (expected if TEP is a stochastic or multi-component process).
