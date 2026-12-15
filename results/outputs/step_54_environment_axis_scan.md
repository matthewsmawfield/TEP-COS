# Step 54: Environment Axis Scan

**Generated:** 2026-12-05T18:54:30.749040+00:00

## Results

| Variable | Gamma | Std Err | R^2 | p-value |
|----------|-------|---------|-----|---------|
| Central luminosity density (current) | +0.322 | 0.108 | 0.224 | 0.0054 |
| Mass density M/Rc^3 | +0.268 | 0.085 | 0.242 | 0.0037 |
| Potential depth M/Rc | +0.571 | 0.214 | 0.187 | 0.0119 |
| Acceleration scale M/Rc^2 | +0.401 | 0.126 | 0.247 | 0.0032 |
| Escape velocity v_esc | +1.051 | 0.540 | 0.109 | 0.0607 |
| Velocity dispersion sigma_v | +1.142 | 0.427 | 0.187 | 0.0119 |
| Relaxation time proxy Rc/sigma_v | -0.535 | 0.170 | 0.242 | 0.0037 |

## Interpretation

- If TEP is **density-driven**, the strongest correlation should be with
  **central luminosity density** or **mass density**.
- If TEP is **potential-driven** (coherence / potential depth), the signal
  should strengthen against **M/Rc** or **escape velocity**.
- If TEP is **dynamical-state-driven**, look for correlation with
  **velocity dispersion** or **relaxation time**.
- The axis with the highest R^2 and steepest positive slope is the preferred
  environmental variable for TEP.

## Channel Decomposition

Bivariate decomposition `excess ~ a·log(ρc) + b·log(Rc)` measured on the
cluster-mean log|Pdot| and on the per-cluster controlled residuals
(step_07). Channel predictions: acceleration a ∝ ρc·Rc → (a,b) = (1,1);
potential depth |Φ| ∝ ρc·Rc² → (a,b) = (1,2); ρ² variance bias → (a,b) = (2,0).

| Estimand | Fit | a (ρc) | b (Rc) | R² |
|----------|-----|--------|--------|----|
| cluster_mean_logPdot | ols | +0.287 ± 0.238 | -0.090 ± 0.527 | 0.225 |
| cluster_mean_logPdot | wls_n | +0.229 ± 0.136 | -0.476 ± 0.322 | 0.494 |
| controlled_residuals | wls_1_over_sem2 | +0.266 ± 0.143 | -0.327 ± 0.362 | 0.499 |
| controlled_residuals | ols | +0.421 ± 0.201 | -0.069 ± 0.439 | 0.502 |

| Estimand | Fit | accel (1,1) F/p | potential (1,2) F/p | ρ² (2,0) F/p |
|----------|-----|-----------------|---------------------|--------------|
| cluster_mean_logPdot | ols | 5.3 / 1.1e-02 | 8.5 / 1.2e-03 | 117.3 / 6.6e-15 |
| cluster_mean_logPdot | wls_n | 16.2 / 1.7e-05 | 30.4 / 6.2e-08 | 224.7 / 8.9e-19 |
| controlled_residuals | wls_1_over_sem2 | 13.6 / 1.4e-04 | 20.7 / 8.9e-06 | 201.5 / 7.1e-15 |
| controlled_residuals | ols | 4.2 / 2.9e-02 | 14.6 / 9.1e-05 | 132.3 / 5.4e-13 |


The fitted Rc exponent is consistent with zero across estimands and weightings, while the unsuppressed channel predictions (b = +1 acceleration, b = +2 potential depth) are rejected by the joint tests. The measured excess is a saturated density response rather than a linear response to any unsuppressed field variable.
