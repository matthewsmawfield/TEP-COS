#!/usr/bin/env python3
"""
Step 37b: Enclosed-Mass Normalization Benchmark on the 20 CMC Realizations
=========================================================================

Deterministic benchmark of four enclosed-mass normalizations on the identical
20 Kremer et al. (2020) CMC cluster selections (14 unique N-body realizations)
and pulsar core samples (x = r / r_{c,CMC} <= 3.0) analyzed in Step 37:

  1. plummer_at_rc_step37:
       Step 37 Plummer-at-R_c upper-envelope profile,
       M_enc(r) = M_obs * x^3 / (1 + x^2)^(3/2), placing 2^(-3/2) = 35.4%
       of total cluster mass inside R_c.
  2. nbody_snapshot_mass_shape_rescaled:
       Exact final-snapshot N-body cumulative mass-shape rescaling,
       f_M(r / R_c) = M_snap(<r) / M_tot,snap (explicitly summing binary
       component masses m_0 + m_1 when binflag == 1), scaled to each
       cluster's observed Harris/Baumgardt (M_obs, R_c).
  3. unscaled_native_cmc_snapshot:
       Native unscaled CMC snapshot cumulative mass profile M_snap(<r_cmc)
       evaluated directly at each pulsar's native CMC radius r_cmc.
  4. harris_king_core_density_ml2:
       Analytical King / modified-Hubble core-density profile anchored
       directly to observed Harris central luminosity density rho_c with
       M/L = 2 M_sun / L_sun:
       M_enc(r) = 4 pi rho_0 R_c^3 [arcsinh(x) - x / sqrt(1 + x^2)].

Outputs:
  results/outputs/step_37b_cmc_enclosed_mass_normalizations.json
"""

from __future__ import annotations

import glob
import gzip
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from step_01_cmc_parser import CMCParser
from step_37_cmc_gold_standard_analysis import OBS_CLUSTER_STRUCT

DATA_DIR = REPO_ROOT / "data" / "cmc"
RESULTS_DIR = REPO_ROOT / "results" / "outputs"
OUTPUT_JSON = RESULTS_DIR / "step_37b_cmc_enclosed_mass_normalizations.json"

# Physical constants matching Step 37 identically
G_PC_KMS2_MSUN = 4.302e-3
MS2_CONV = 1.0e3 / 3.086e13
C_LIGHT = 3.0e8
P_MSP = 0.005
FIELD_LOG_PDOT = -19.7
FIELD_PDOT = 10.0 ** FIELD_LOG_PDOT
ML_RATIO_KING = 2.0

SIX_DENSEST_CLUSTERS = [
    "Terzan_5",
    "NGC_6517",
    "NGC_6388",
    "NGC_6441",
    "NGC_6440",
    "NGC_6624",
]


def load_last_snapshot_mass_profile(
    cluster_dir: Path, length_unit_pc: float
) -> Tuple[str, np.ndarray, np.ndarray, int, int]:
    """Load the final N-body snapshot (.dat.gz) and return sorted (r_pc, M_cum_msun).

    Properly sums binary component masses m_0 + m_1 whenever binflag == 1.
    """
    snaps = sorted(glob.glob(str(cluster_dir / "initial.snap*.dat.gz")))
    if not snaps:
        raise FileNotFoundError(f"No initial.snap*.dat.gz found in {cluster_dir}")
    last_snap = snaps[-1]

    r_vals: List[float] = []
    m_vals: List[float] = []
    n_binaries = 0
    with gzip.open(last_snap, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split(None, 10)
            if len(parts) < 10:
                continue
            r_code = float(parts[2])
            bf = int(float(parts[7]))
            if bf == 1:
                n_binaries += 1
                m0 = float(parts[8])
                m1 = float(parts[9])
                m_obj = (m0 if m0 > 0.0 else 0.0) + (m1 if m1 > 0.0 else 0.0)
                if m_obj <= 0.0:
                    m_obj = float(parts[1])
            else:
                m_obj = float(parts[1])
            if m_obj > 0.0 and r_code >= 0.0:
                r_vals.append(r_code * length_unit_pc)
                m_vals.append(m_obj)

    r_arr = np.asarray(r_vals, dtype=np.float64)
    m_arr = np.asarray(m_vals, dtype=np.float64)
    order = np.argsort(r_arr)
    r_sorted = r_arr[order]
    m_cum = np.cumsum(m_arr[order])
    return os.path.basename(last_snap), r_sorted, m_cum, int(len(r_sorted)), int(n_binaries)


def compute_excess_dex(
    m_enc_msun: np.ndarray,
    r_eval_pc: np.ndarray,
    rc_soft_pc: float,
    cos_theta: np.ndarray,
) -> float:
    """Compute mean log10|Pdot_obs| - field_log_pdot using Step 37's exact prescription."""
    r_soft = np.sqrt(r_eval_pc ** 2 + (0.05 * rc_soft_pc) ** 2)
    a_3d = G_PC_KMS2_MSUN * m_enc_msun / (r_soft ** 2)
    a_los = a_3d * cos_theta * MS2_CONV
    pdot_obs = FIELD_PDOT + a_los * P_MSP / C_LIGHT
    log_pdot_obs = np.log10(np.abs(pdot_obs))
    return float(np.mean(log_pdot_obs) - FIELD_LOG_PDOT)


def summarize_normalization(
    df: pd.DataFrame,
    col: str,
    obs_excess: float,
    obs_excess_err: float,
    obs_slope: float,
    obs_slope_err: float,
) -> Dict[str, Any]:
    vals = df[col].values.astype(float)
    rhos = df["log_rho_c"].values.astype(float)
    n = len(vals)
    mean_ex = float(np.mean(vals))
    std_ex = float(np.std(vals, ddof=1))
    sem_ex = float(std_ex / math.sqrt(n))
    diff_obs = float(mean_ex - obs_excess)
    combined_se = float(math.hypot(sem_ex, obs_excess_err))
    sigma_vs_obs = float(diff_obs / combined_se) if combined_se > 0 else float("nan")

    lin = stats.linregress(rhos, vals)
    slope = float(lin.slope)
    slope_err = float(lin.stderr)
    slope_sigma_vs_obs = float((slope - obs_slope) / math.hypot(slope_err, obs_slope_err))

    dense6_df = df[df["cluster"].isin(SIX_DENSEST_CLUSTERS)]
    dense6_map = {row["cluster"]: float(row[col]) for _, row in dense6_df.iterrows()}
    diffuse_df = df[df["log_rho_c"] < 4.0]
    dense_df = df[df["log_rho_c"] >= 5.0]

    return {
        "n_clusters": int(n),
        "mean_excess_dex": mean_ex,
        "std_excess_dex": std_ex,
        "sem_excess_dex": sem_ex,
        "diff_vs_observed_dex": diff_obs,
        "combined_se_with_obs_dex": combined_se,
        "sigma_vs_observed": sigma_vs_obs,
        "ols_slope_vs_log_rho_c": slope,
        "ols_slope_err": slope_err,
        "pearson_r": float(lin.rvalue),
        "p_value": float(lin.pvalue),
        "slope_sigma_vs_observed": slope_sigma_vs_obs,
        "six_densest_clusters": {
            "clusters": SIX_DENSEST_CLUSTERS,
            "per_cluster_excess_dex": dense6_map,
            "min_excess_dex": float(min(dense6_map.values())),
            "max_excess_dex": float(max(dense6_map.values())),
            "mean_excess_dex": float(np.mean(list(dense6_map.values()))),
        },
        "diffuse_subset_log_rho_lt_4": {
            "n_clusters": int(len(diffuse_df)),
            "mean_excess_dex": float(diffuse_df[col].mean()),
            "sem_excess_dex": float(diffuse_df[col].std(ddof=1) / math.sqrt(len(diffuse_df))),
        },
        "dense_subset_log_rho_ge_5": {
            "n_clusters": int(len(dense_df)),
            "mean_excess_dex": float(dense_df[col].mean()),
            "sem_excess_dex": float(dense_df[col].std(ddof=1) / math.sqrt(len(dense_df))),
        },
    }


def main() -> int:
    manifest_path = DATA_DIR / "model_dedup_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    step37 = json.loads((RESULTS_DIR / "step_37_cmc_gold_standard.json").read_text(encoding="utf-8"))
    obs_excess = float(step37["tests"]["raw_excess"]["observed_excess"])
    obs_excess_err = 0.10  # Observed period-matched bootstrap SE (Step 37/40 convention)
    obs_slope = float(step37["tests"]["density_scaling"]["observed_slope"])
    obs_slope_err = float(step37["tests"]["density_scaling"]["observed_error"])
    lit_slope = float(step37["tests"]["density_scaling"]["cmc_slope"])
    lit_slope_err = float(step37["tests"]["density_scaling"]["cmc_slope_error"])

    # Cache parsed pulsars & final snapshots by unique Kremer et al. (2020) realization MD5
    pulsar_cache: Dict[str, Tuple[pd.DataFrame, Dict[str, float]]] = {}
    snap_cache: Dict[str, Tuple[str, np.ndarray, np.ndarray, int, int]] = {}

    per_cluster: List[Dict[str, Any]] = []
    for cname, struct in OBS_CLUSTER_STRUCT.items():
        mhash = manifest["cluster_to_model"][cname]
        cdir = DATA_DIR / cname
        if mhash not in pulsar_cache:
            print(f"[Step 37b] Loading unique CMC realization {mhash[:8]} via {cname}...", flush=True)
            parser = CMCParser(cdir)
            conv = parser._read_conv_file()
            df_p = parser.parse_morepulsars()
            if df_p is None or len(df_p) == 0:
                raise RuntimeError(f"Failed to parse initial.morepulsars.dat for {cname}")
            snap_info = load_last_snapshot_mass_profile(cdir, conv["lengthunitparsec"])
            pulsar_cache[mhash] = (df_p, conv)
            snap_cache[mhash] = snap_info

        df_p, conv = pulsar_cache[mhash]
        snap_name, r_snap, m_cum, n_snap_obj, n_snap_bin = snap_cache[mhash]
        m_tot_snap = float(m_cum[-1])
        rc_cmc = float(df_p["r_core_pc"].iloc[0])
        m_inside_rc_snap = float(np.interp(rc_cmc, r_snap, m_cum))
        f_m_inside_rc = float(m_inside_rc_snap / m_tot_snap)

        r_p_cmc = df_p["r_pc"].values.astype(np.float64)
        x = r_p_cmc / rc_cmc
        mask = x <= 3.0
        x_core = x[mask]
        r_p_core_cmc = r_p_cmc[mask]
        r_phys = x_core * struct["Rc"]

        rng = np.random.RandomState(42)
        cos_theta = rng.uniform(-1.0, 1.0, size=len(df_p))[mask]

        # 1. Step 37 Plummer-at-R_c upper envelope (M(<R_c) = 35.36% M_tot)
        m_enc_plummer = struct["M"] * (x_core ** 3) / ((1.0 + x_core ** 2) ** 1.5)
        ex_plummer = compute_excess_dex(m_enc_plummer, r_phys, struct["Rc"], cos_theta)

        # 2. Exact N-body snapshot cumulative mass-shape rescaling f_M(r/R_c) = M_snap(<r)/M_tot
        f_m_core = np.interp(r_p_core_cmc, r_snap, m_cum) / m_tot_snap
        m_enc_shape = struct["M"] * f_m_core
        ex_shape = compute_excess_dex(m_enc_shape, r_phys, struct["Rc"], cos_theta)

        # 3. Unscaled native CMC snapshot mass profile
        m_enc_native = np.interp(r_p_core_cmc, r_snap, m_cum)
        ex_native = compute_excess_dex(m_enc_native, r_p_core_cmc, rc_cmc, cos_theta)

        # 4. Analytical Harris/King core-density profile anchored to observed rho_c (M/L = 2)
        rho0_ml2 = ML_RATIO_KING * (10.0 ** struct["rho_c"])
        m_enc_king = (
            4.0
            * math.pi
            * rho0_ml2
            * (struct["Rc"] ** 3)
            * (np.arcsinh(x_core) - x_core / np.sqrt(1.0 + x_core ** 2))
        )
        ex_king = compute_excess_dex(m_enc_king, r_phys, struct["Rc"], cos_theta)

        per_cluster.append({
            "cluster": cname,
            "grid_model": struct["grid_model"],
            "model_md5": mhash,
            "last_snapshot_file": snap_name,
            "n_snapshot_objects": n_snap_obj,
            "n_snapshot_binaries": n_snap_bin,
            "n_core_pulsars": int(mask.sum()),
            "M_obs_msun": float(struct["M"]),
            "Rc_obs_pc": float(struct["Rc"]),
            "log_rho_c": float(struct["rho_c"]),
            "rc_cmc_pc": rc_cmc,
            "m_tot_snap_msun": m_tot_snap,
            "m_inside_rc_snap_msun": m_inside_rc_snap,
            "f_m_inside_rc_snap": f_m_inside_rc,
            "plummer_at_rc_step37_dex": ex_plummer,
            "nbody_snapshot_mass_shape_rescaled_dex": ex_shape,
            "unscaled_native_cmc_snapshot_dex": ex_native,
            "harris_king_core_density_ml2_dex": ex_king,
        })

    df_res = pd.DataFrame(per_cluster)

    # Deduplicated 14-realization snapshot core mass fractions
    unique_f_rc = (
        df_res.drop_duplicates(subset=["model_md5"])["f_m_inside_rc_snap"].values.astype(float)
    )

    norms = {
        "plummer_at_rc_step37": summarize_normalization(
            df_res, "plummer_at_rc_step37_dex", obs_excess, obs_excess_err, obs_slope, obs_slope_err
        ),
        "nbody_snapshot_mass_shape_rescaled": summarize_normalization(
            df_res,
            "nbody_snapshot_mass_shape_rescaled_dex",
            obs_excess,
            obs_excess_err,
            obs_slope,
            obs_slope_err,
        ),
        "unscaled_native_cmc_snapshot": summarize_normalization(
            df_res,
            "unscaled_native_cmc_snapshot_dex",
            obs_excess,
            obs_excess_err,
            obs_slope,
            obs_slope_err,
        ),
        "harris_king_core_density_ml2": summarize_normalization(
            df_res,
            "harris_king_core_density_ml2_dex",
            obs_excess,
            obs_excess_err,
            obs_slope,
            obs_slope_err,
        ),
    }

    payload = {
        "step": "step_37b_cmc_enclosed_mass_normalizations",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "description": (
            "Deterministic four-normalization enclosed-mass benchmark on the 20 mapped "
            "Kremer et al. (2020) CMC cluster selections (14 unique N-body realizations), "
            "explicitly summing binary masses m_0 + m_1 in the final N-body snapshots."
        ),
        "n_clusters": int(len(df_res)),
        "n_unique_realizations": int(df_res["model_md5"].nunique()),
        "observed_benchmarks": {
            "observed_period_matched_excess_dex": obs_excess,
            "observed_excess_bootstrap_se_dex": obs_excess_err,
            "observed_mixed_effects_density_slope": obs_slope,
            "observed_density_slope_err": obs_slope_err,
            "cmc_148_model_literature_slope": lit_slope,
            "cmc_148_model_literature_slope_err": lit_slope_err,
            "literature_slope_tension_sigma": float(
                (lit_slope - obs_slope) / math.hypot(lit_slope_err, obs_slope_err)
            ),
        },
        "snapshot_core_mass_fraction_summary": {
            "plummer_at_rc_enclosed_fraction": float(1.0 / (2.0 ** 1.5)),
            "n_unique_realizations": int(len(unique_f_rc)),
            "min_fraction": float(np.min(unique_f_rc)),
            "max_fraction": float(np.max(unique_f_rc)),
            "median_fraction": float(np.median(unique_f_rc)),
            "min_percent": float(100.0 * np.min(unique_f_rc)),
            "max_percent": float(100.0 * np.max(unique_f_rc)),
        },
        "normalizations": norms,
        "per_cluster": per_cluster,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print("\n=== STEP 37b ENCLOSED-MASS NORMALIZATION SUMMARY ===")
    print(
        f"Snapshot M(<R_c)/M_tot across 14 unique realizations: "
        f"{payload['snapshot_core_mass_fraction_summary']['min_percent']:.2f}% - "
        f"{payload['snapshot_core_mass_fraction_summary']['max_percent']:.2f}% "
        f"(Plummer-at-R_c = {100.0 / (2.0 ** 1.5):.2f}%)"
    )
    for k, v in norms.items():
        print(
            f"  {k:36s}: mean={v['mean_excess_dex']:+.3f} +/- {v['sem_excess_dex']:.3f} dex "
            f"(diff={v['diff_vs_observed_dex']:+.3f}, {v['sigma_vs_observed']:+.2f} sigma); "
            f"slope={v['ols_slope_vs_log_rho_c']:.3f} +/- {v['ols_slope_err']:.3f} "
            f"(r={v['pearson_r']:.3f}); dense6=[{v['six_densest_clusters']['min_excess_dex']:+.2f}, "
            f"{v['six_densest_clusters']['max_excess_dex']:+.2f}]"
        )
    print(f"Wrote {OUTPUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
