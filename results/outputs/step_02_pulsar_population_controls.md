# Pulsar Population Controls (Freire + ATNF)
**Freire GCpsr URL:** https://www3.mpifr-bonn.mpg.de/staff/pfreire/GCpsr.txt\
**Freire SHA256:** `a8520b1133eb7d16cec8f6ede01e9248141e4aa806915ade6a21e1eae6cecf3e`\
**ATNF psrcat_pkg URL:** https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz\
**ATNF SHA256:** `2ea143fc2c9a01184f5a94715422351c49ecf97cae26004ea4897e56421d4cbd`\

## Sample sizes
- **GC MSPs (Freire, P<30 ms, measured Pdot):** 197
- **Field MSPs (ATNF, P<30 ms, Pdot present, non-GC ASSOC):** 347

## Base test (log10|Pdot|)
- **GC mean:** -19.168\
- **Field mean:** -19.841\
- **Difference (GC-Field):** 0.672 dex\
- **Welch t-test p:** 7.15e-22\
- **Mann-Whitney p:** 2.42e-26\

## Controls
### Period-matched bootstrap
- **Mean diff:** 0.731 dex (16–84%: 0.677 to 0.784)\
- **Two-sided p:** 0.0005\

### Period + B-proxy matched bootstrap
- **Mean diff:** 0.449 dex (16–84%: 0.411 to 0.488)\
- **Two-sided p:** 0.0005\

## Period Cut Sensitivity Analysis
Testing robustness of signal to MSP period boundary choice.

| Period Cut | GC N | Field N | Raw Diff (dex) | Period-Matched (dex) | 2D-Matched (dex) | p-value |
|------------|------|---------|----------------|----------------------|------------------|---------|
| P < 10 ms | 176 | 294 | 0.747 | 0.749 [0.693, 0.806] | 0.548 [0.499, 0.597] | 0.0005 |
| P < 30 ms | 197 | 347 | 0.672 | 0.731 [0.677, 0.784] | 0.449 [0.411, 0.488] | 0.0005 |
| P < 50 ms | 200 | 383 | 0.471 | 0.709 [0.653, 0.766] | 0.458 [0.417, 0.499] | 0.0005 |

**Interpretation:** The signal persists across period cut choices, demonstrating robustness to the P < 30 ms boundary definition.
