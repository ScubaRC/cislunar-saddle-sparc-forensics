# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
SPARC Rotation-Curve Acceleration-vs-Potential Residual Audit and Shuffled-Halo Control
=======================================================================================
1. Evaluates empirical log10(g_obs / g_bar) scatter across 2,700 quality-cut radial
   measurements from 149 SPARC galaxies (Lelli, McGaugh & Schombert 2016) when
   parameterized by Newtonian potential depth Phi/c^2, galactocentric radius R, or
   local baryonic acceleration g_bar.
2. Compares the blind 1-parameter RAR fit against fixed cosmological acceleration
   benchmarks a_0 = c H_0 / (2*pi) (Planck 2018 and SH0ES 2022).
3. Evaluates a radius-matched cross-galaxy shuffled-halo null control.
4. Computes baseline two-body Earth-Sun gravitational saddle parameters (258,809 km).
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

REPO_ROOT = Path(__file__).resolve().parent.parent
WORK_DIR = REPO_ROOT / "data"

C_LIGHT = 299792458.0
G_SI = 6.67430e-11
M_SUN = 1.98847e30
M_EARTH = 5.97217e24
AU_M = 1.495978707e11
KPC_M = 3.08567758149e19
ACC_CONV = (1000.0**2) / KPC_M

H0_PLANCK_SI = 67.4 * 1000.0 / (1.0e6 * 3.08567758149e16)
H0_SHOES_SI = 73.04 * 1000.0 / (1.0e6 * 3.08567758149e16)
A0_PLANCK = C_LIGHT * H0_PLANCK_SI / (2.0 * math.pi)
A0_SHOES = C_LIGHT * H0_SHOES_SI / (2.0 * math.pi)


def parse_sparc() -> tuple[dict[str, dict], list[dict]]:
    gal_meta = {}
    for line in (WORK_DIR / "SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
        s = line.strip()
        if not s:
            continue
        parts = s.split()
        gid = parts[0]
        gal_meta[gid] = {
            "h_type": int(parts[1]),
            "dist_mpc": float(parts[2]),
            "inc_deg": float(parts[5]),
            "lum_36_1e9Lsun": float(parts[7]),
            "q_flag": int(parts[17]),
        }

    pts = []
    ups_disk = 0.50
    ups_bul = 0.70

    for line in (WORK_DIR / "MassModels_Lelli2016c.mrt").read_text().splitlines()[25:]:
        s = line.strip()
        if not s or s.startswith("-"):
            continue
        parts = s.split()
        if len(parts) < 9:
            continue
        gid = parts[0]
        if gid not in gal_meta:
            continue
        meta = gal_meta[gid]
        r_kpc = float(parts[2])
        v_obs = float(parts[3])
        e_vobs = float(parts[4])
        v_gas = float(parts[5])
        v_disk = float(parts[6])
        v_bul = float(parts[7])

        if meta["q_flag"] > 2 or meta["inc_deg"] < 30.0:
            continue
        if r_kpc <= 0.0 or v_obs <= 0.0 or (e_vobs / v_obs) > 0.10:
            continue

        v_bar_sq = (
            v_gas * abs(v_gas)
            + ups_disk * v_disk * abs(v_disk)
            + ups_bul * v_bul * abs(v_bul)
        )
        if v_bar_sq <= 0.0:
            continue

        g_obs = (v_obs**2 / r_kpc) * ACC_CONV
        g_bar = (v_bar_sq / r_kpc) * ACC_CONV
        geff_ratio = g_obs / g_bar
        phi_c2_proxy = (v_obs * 1000.0 / C_LIGHT) ** 2

        pts.append({
            "gid": gid,
            "r_kpc": r_kpc,
            "v_obs_kms": v_obs,
            "g_obs": g_obs,
            "g_bar": g_bar,
            "geff_ratio": geff_ratio,
            "phi_c2": phi_c2_proxy,
            "lum_1e9": meta["lum_36_1e9Lsun"],
        })
    return gal_meta, pts


def rar_geff_ratio(g_bar: np.ndarray, a_star: float) -> np.ndarray:
    x = np.sqrt(np.maximum(g_bar / a_star, 1e-12))
    return 1.0 / (-np.expm1(-x))


def poly_residual_dex(x_log: np.ndarray, y_log: np.ndarray, deg: int = 3) -> float:
    coeffs = np.polyfit(x_log, y_log, deg=deg)
    pred = np.polyval(coeffs, x_log)
    return float(np.sqrt(np.mean((y_log - pred) ** 2)))


def main() -> None:
    gal_meta, pts = parse_sparc()
    n_gals_clean = len({p["gid"] for p in pts})
    n_pts = len(pts)

    r_arr = np.array([p["r_kpc"] for p in pts])
    gbar_arr = np.array([p["g_bar"] for p in pts])
    gobs_arr = np.array([p["g_obs"] for p in pts])
    geff_arr = np.array([p["geff_ratio"] for p in pts])
    phi_arr = np.array([p["phi_c2"] for p in pts])

    log_r = np.log10(r_arr)
    log_phi = np.log10(phi_arr)
    log_gbar_a0 = np.log10(gbar_arr / A0_PLANCK)
    log_geff = np.log10(geff_arr)

    rms_vs_radius_dex = poly_residual_dex(log_r, log_geff, deg=3)
    rms_vs_potential_dex = poly_residual_dex(log_phi, log_geff, deg=3)
    rms_vs_accel_poly_dex = poly_residual_dex(log_gbar_a0, log_geff, deg=3)

    def loss_astar(log10_a: float) -> float:
        a_val = 10.0**log10_a
        pred_log = np.log10(rar_geff_ratio(gbar_arr, a_val))
        return float(np.mean((log_geff - pred_log) ** 2))

    opt = minimize_scalar(loss_astar, bounds=(-11.5, -9.0), method="bounded")
    a_star_fit = 10.0 ** float(opt.x)
    rms_fit_dex = math.sqrt(float(opt.fun))
    rms_zero_param_planck_dex = float(np.sqrt(np.mean((log_geff - np.log10(rar_geff_ratio(gbar_arr, A0_PLANCK))) ** 2)))
    rms_zero_param_shoes_dex = float(np.sqrt(np.mean((log_geff - np.log10(rar_geff_ratio(gbar_arr, A0_SHOES))) ** 2)))

    low_mask = gbar_arr < (0.15 * A0_PLANCK)
    high_mask = gbar_arr > (5.0 * A0_PLANCK)
    low_slope = float(np.polyfit(np.log10(gbar_arr[low_mask]), log_geff[low_mask], 1)[0])
    high_median_geff = float(np.median(geff_arr[high_mask]))

    # Radius-matched shuffled-halo null control
    rng = np.random.default_rng(20261227)
    dg_dm = np.maximum(gobs_arr - gbar_arr, 0.0)
    order_r = np.argsort(r_arr)
    dg_shuffled = np.empty_like(dg_dm)
    win = 60
    for start in range(0, n_pts, win):
        sl = order_r[start : min(start + win, n_pts)]
        perm = rng.permutation(len(sl))
        dg_shuffled[sl] = dg_dm[sl[perm]]
    geff_shuffled = (gbar_arr + dg_shuffled) / gbar_arr
    rms_shuffled_halo_dex = float(
        np.sqrt(np.mean((np.log10(geff_shuffled) - np.log10(rar_geff_ratio(gbar_arr, a_star_fit))) ** 2))
    )

    x_cent = log_gbar_a0 - np.mean(log_gbar_a0)
    y_cent = log_geff - np.mean(log_geff)
    r_corr = float(np.corrcoef(x_cent, y_cent)[0, 1])

    d_earth_null_m = AU_M / (1.0 + math.sqrt(M_SUN / M_EARTH))
    grad_g_earth_saddle = 2.0 * G_SI * M_EARTH / (d_earth_null_m**3) + 2.0 * G_SI * M_SUN / ((AU_M - d_earth_null_m) ** 3)

    summary = {
        "sparc_sample": {
            "n_total_catalog_galaxies": len(gal_meta),
            "n_quality_cut_galaxies": n_gals_clean,
            "n_radial_measurements": n_pts,
        },
        "potential_vs_acceleration_scatter": {
            "rms_scatter_vs_radius_R_dex": round(rms_vs_radius_dex, 4),
            "rms_scatter_vs_potential_Phi_c2_dex": round(rms_vs_potential_dex, 4),
            "rms_scatter_vs_accel_gbar_a0_dex": round(rms_vs_accel_poly_dex, 4),
            "variance_reduction_over_potential_pct": round(100.0 * (1.0 - (rms_vs_accel_poly_dex / rms_vs_potential_dex) ** 2), 2),
        },
        "horizon_scale_rar_fit": {
            "blind_sparc_fitted_a_star_m_s2": float(f"{a_star_fit:.4e}"),
            "benchmark_planck_cH0_2pi_m_s2": float(f"{A0_PLANCK:.4e}"),
            "benchmark_shoes_cH0_2pi_m_s2": float(f"{A0_SHOES:.4e}"),
            "ratio_sparc_fit_to_shoes_cH0_2pi": round(a_star_fit / A0_SHOES, 4),
            "rms_sparc_fit_dex": round(rms_fit_dex, 4),
            "rms_shoes_cH0_2pi_dex": round(rms_zero_param_shoes_dex, 4),
            "rms_planck_cH0_2pi_dex": round(rms_zero_param_planck_dex, 4),
            "high_accel_median_Geff_over_G0": round(high_median_geff, 4),
            "low_accel_log_slope_observed_vs_minus0p5": round(low_slope, 4),
        },
        "shuffled_halo_null_control": {
            "coupled_sparc_rms_dex": round(rms_fit_dex, 4),
            "shuffled_halo_null_rms_dex": round(rms_shuffled_halo_dex, 4),
            "shuffled_halo_scatter_ratio_x": round(rms_shuffled_halo_dex / rms_fit_dex, 2),
            "log_gbar_geff_abs_correlation": round(abs(r_corr), 5),
        },
        "cislunar_saddle_parameters": {
            "earth_sun_inertial_null_distance_from_earth_km": round(d_earth_null_m / 1000.0, 2),
            "moon_orbit_distance_km": 384400.0,
            "inside_lunar_orbit": bool(d_earth_null_m < 384400.0e3),
            "axial_tidal_gradient_2gamma_s_minus2": float(f"{grad_g_earth_saddle:.4e}"),
            "sub_a0_axial_half_width_m": round(A0_SHOES / grad_g_earth_saddle, 2),
            "sub_a0_axial_diameter_m": round(2.0 * A0_SHOES / grad_g_earth_saddle, 2),
        },
    }
    (WORK_DIR / "sparc_rar_audit_results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
