# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Cassini Q_2 vs. SPARC Bulge-Spiral Interpolation Pinch, Off-Axis Cislunar Saddle
Targeting Sweep (0-3.0 m), and Saturn-vs-Saddle Vainshtein Curvature Comparison
================================================================================
1. Evaluates the exponential interpolation family nu_alpha(y) = [1 - exp(-y^(alpha/2))]^(-1/alpha)
   (Hees et al. 2014, PRD 89, 102002; Desmond, Hees & Famaey 2024, MNRAS 530, 1781)
   across alpha in [1.0, 2.0, 3.0, 4.0] on:
     - 2,700 quality-cut SPARC radii (149 galaxies; e_V/V <= 0.10) and full Q<=2, i>=30 sample
     - 286 M/L-free HI gas-dominated radii (50 dwarf galaxies)
     - Bulge-hosting spirals vs. bulge-free disks (quantifying the 0.8-4.0 a_0 transition-knee bias)
     - Cassini Saturn radio-tracking quadrupole Q_2 = (3 +- 3) x 10^-27 s^-2.
2. Solves the 4-level nested 3D QUMOND cislunar saddle PDE (128 -> 32 -> 12 -> 6 m, dx = 0.25 m)
   for alpha = 1.0 and Cassini-compatible sharp alpha = 4.0 across spacecraft targeting misses
   b in [0.0, 0.5, 1.0, 2.0, 3.0] m.
3. Computes the Saturn-vs-Cislunar tidal curvature ratio governing Vainshtein curvature screening
   vs. trajectory-dependent Modified Inertia.
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize_scalar

REPO_ROOT = Path(__file__).resolve().parent.parent
WORK_DIR = REPO_ROOT / "data"

C_LIGHT = 299792458.0
AU_M = 1.495978707e11
KPC_M = 3.08567758149e19
MPC_M = 3.08567758149e22
ACC_CONV = (1000.0**2) / KPC_M
GM_SUN = 1.32712440041279419e20
GM_EARTH = 3.986004418e14

H0_SHOES_SI = (73.04 * 1000.0) / MPC_M
A0_SHOES = C_LIGHT * H0_SHOES_SI / (2.0 * math.pi)
G_MW_GAIA = ((232.8e3) ** 2) / (8.178 * KPC_M)  # 2.148e-10 m/s^2


def nu_alpha_family(y: np.ndarray, alpha: float) -> np.ndarray:
    ys = np.maximum(np.asarray(y, dtype=float), 1e-18)
    u = np.power(ys, 0.5 * alpha)
    return np.where(
        u > 45.0,
        1.0 + (1.0 / alpha) * np.exp(-np.minimum(u, 500.0)),
        np.power(-np.expm1(-np.minimum(u, 45.0)), -1.0 / alpha),
    )


def compute_qumond_q2_alpha(alpha: float, a0: float, g_ext: float) -> float:
    u_log = np.linspace(math.log(0.2 * AU_M), math.log(5.0e5 * AU_M), 1600)
    r_grid = np.exp(u_log)
    mu_gl, w_gl = np.polynomial.legendre.leggauss(80)

    rr = r_grid[:, None]
    mm = mu_gl[None, :]
    g_sun = GM_SUN / (rr**2)
    gr = -g_sun + g_ext * mm
    g_mag = np.sqrt(gr**2 + (g_ext**2) * (1.0 - mm**2))

    nu_m1 = nu_alpha_family(g_mag / a0, alpha) - 1.0
    p2 = 1.5 * (mm**2) - 0.5
    bracket = nu_m1 * (-3.0 * p2 * gr + 3.0 * g_ext * mm * (1.0 - mm**2))
    ang_int = bracket @ w_gl
    return float(np.trapezoid(ang_int / r_grid, u_log))


def solve_3d_qumond_saddle_targeting(alpha: float, a0: float = A0_SHOES) -> dict:
    d0 = AU_M / (1.0 + math.sqrt(GM_SUN / GM_EARTH))
    gamma = (GM_SUN / ((AU_M - d0) ** 3)) + (GM_EARTH / (d0**3))

    levels = [128.0, 32.0, 12.0, 6.0]
    n_pts = 49
    prev_coords = None
    prev_dphi = None
    final_dx = 0.25

    for half_L in levels:
        coords = np.linspace(-half_L, half_L, n_pts)
        dx = float(coords[1] - coords[0])
        final_dx = dx
        X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")

        gx_N = 2.0 * gamma * X
        gy_N = -gamma * Y
        gz_N = -gamma * Z
        g_mag = np.sqrt(gx_N**2 + gy_N**2 + gz_N**2)

        nu_m1 = nu_alpha_family(g_mag / a0, alpha) - 1.0
        fx, fy, fz = nu_m1 * gx_N, nu_m1 * gy_N, nu_m1 * gz_N

        rhs = np.zeros_like(X)
        rhs[1:-1, 1:-1, 1:-1] = -(
            (fx[2:, 1:-1, 1:-1] - fx[:-2, 1:-1, 1:-1])
            + (fy[1:-1, 2:, 1:-1] - fy[1:-1, :-2, 1:-1])
            + (fz[1:-1, 1:-1, 2:] - fz[1:-1, 1:-1, :-2])
        ) / (2.0 * dx)

        if prev_dphi is None:
            dphi = np.zeros_like(X)
        else:
            interp = RegularGridInterpolator(
                (prev_coords, prev_coords, prev_coords), prev_dphi, bounds_error=False, fill_value=0.0
            )
            pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=-1)
            dphi = interp(pts).reshape(X.shape)

        idx_sum = (
            np.arange(n_pts)[:, None, None]
            + np.arange(n_pts)[None, :, None]
            + np.arange(n_pts)[None, None, :]
        )
        red = idx_sum % 2 == 0
        red[0, :, :] = red[-1, :, :] = red[:, 0, :] = red[:, -1, :] = red[:, :, 0] = red[:, :, -1] = False
        black = idx_sum % 2 == 1
        black[0, :, :] = black[-1, :, :] = black[:, 0, :] = black[:, -1, :] = black[:, :, 0] = black[:, :, -1] = False

        dx2_rhs = (dx**2) * rhs
        for _ in range(900):
            nb_sum = (
                np.roll(dphi, 1, 0) + np.roll(dphi, -1, 0)
                + np.roll(dphi, 1, 1) + np.roll(dphi, -1, 1)
                + np.roll(dphi, 1, 2) + np.roll(dphi, -1, 2)
            )
            dphi[red] = (nb_sum[red] - dx2_rhs[red]) / 6.0
            nb_sum = (
                np.roll(dphi, 1, 0) + np.roll(dphi, -1, 0)
                + np.roll(dphi, 1, 1) + np.roll(dphi, -1, 1)
                + np.roll(dphi, 1, 2) + np.roll(dphi, -1, 2)
            )
            dphi[black] = (nb_sum[black] - dx2_rhs[black]) / 6.0

        prev_coords = coords
        prev_dphi = dphi.copy()

    mid = n_pts // 2
    step_1m = int(round(1.0 / final_dx))
    asd_lpf = 1.0e-15
    dt = final_dx / 5.0
    snrs_by_miss = {}
    for b_m in [0.0, 0.5, 1.0, 2.0, 3.0]:
        j_off = mid + int(round(b_m / final_dx))
        gxa = -(prev_dphi[2:, j_off, mid] - prev_dphi[:-2, j_off, mid]) / (2.0 * final_dx)
        gr2 = gxa[2 * step_1m :] - gxa[: -2 * step_1m]
        snr_val = math.sqrt(2.0 * float(np.sum(gr2**2)) * dt) / asd_lpf
        snrs_by_miss[f"miss_{b_m:.1f}m"] = {
            "peak_2m_gradiometer_jump_pm_s2": round(float(np.max(gr2)) * 1e12, 3),
            "single_pass_SNR_at_5m_s": round(snr_val, 1),
        }
    return {
        "alpha": alpha,
        "finest_dx_m": final_dx,
        "flyby_targeting_sweep": snrs_by_miss,
    }


def main() -> None:
    gal_meta = {}
    for line in (WORK_DIR / "SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
        s = line.strip()
        if not s:
            continue
        p = s.split()
        gal_meta[p[0]] = {"inc": float(p[5]), "q": int(p[17])}

    # Load clean 2,700-point quality-cut sample (matching Table 1: Q <= 2, inc >= 30, e_V/V <= 0.10)
    pts_by_gal: dict[str, list[tuple[float, float, bool, float]]] = {}
    for line in (WORK_DIR / "MassModels_Lelli2016c.mrt").read_text().splitlines()[25:]:
        s = line.strip()
        if not s or s.startswith("-"):
            continue
        p = s.split()
        if len(p) < 9 or p[0] not in gal_meta:
            continue
        m = gal_meta[p[0]]
        r_kpc, v_obs, e_v, v_gas, v_disk, v_bul = map(float, p[2:8])
        if m["q"] <= 2 and m["inc"] >= 30.0 and r_kpc > 0 and v_obs > 0 and (e_v / v_obs) <= 0.10:
            vg2 = v_gas * abs(v_gas)
            vs2 = 0.50 * v_disk * abs(v_disk) + 0.70 * v_bul * abs(v_bul)
            if (vg2 + vs2) > 0:
                gb = ((vg2 + vs2) / r_kpc) * ACC_CONV
                go = (v_obs**2 / r_kpc) * ACC_CONV
                pts_by_gal.setdefault(p[0], []).append((gb, go, vg2 > 1.5 * max(vs2, 0.0), abs(v_bul)))

    gb_all, go_all, gas_mask, bul_gal_mask = [], [], [], []
    n_bul_gals, n_disk_gals = 0, 0
    for gid, plist in pts_by_gal.items():
        has_bul = any(x[3] > 0.0 for x in plist)
        if has_bul:
            n_bul_gals += 1
        else:
            n_disk_gals += 1
        for gb, go, is_gas, _ in plist:
            gb_all.append(gb)
            go_all.append(go)
            gas_mask.append(is_gas)
            bul_gal_mask.append(has_bul)

    gbar = np.array(gb_all)
    gobs = np.array(go_all)
    log_gobs = np.log10(gobs)
    g_mask = np.array(gas_mask, dtype=bool)
    b_mask = np.array(bul_gal_mask, dtype=bool)
    knee_mask = (gbar >= 0.8 * A0_SHOES) & (gbar <= 4.0 * A0_SHOES)
    bul_knee_mask = b_mask & knee_mask

    sweep = []
    for alpha in [1.0, 2.0, 3.0, 4.0]:
        gpred_fixed = gbar * nu_alpha_family(gbar / A0_SHOES, alpha)
        res_fixed = log_gobs - np.log10(gpred_fixed)
        rms_all = float(np.sqrt(np.mean(res_fixed**2)))
        rms_gas = float(np.sqrt(np.mean(res_fixed[g_mask] ** 2)))
        knee_bias_all_dex = float(np.mean(res_fixed[knee_mask]))
        knee_bias_bulge_dex = float(np.mean(res_fixed[bul_knee_mask]))

        opt = minimize_scalar(
            lambda la: float(np.mean((log_gobs - np.log10(gbar * nu_alpha_family(gbar / (10.0**la), alpha))) ** 2)),
            bounds=(-11.2, -9.2),
            method="bounded",
        )
        a0_best = 10.0 ** float(opt.x)
        q2_fixed = compute_qumond_q2_alpha(alpha, A0_SHOES, G_MW_GAIA) * 1e27
        q2_fitted = compute_qumond_q2_alpha(alpha, a0_best, G_MW_GAIA) * 1e27

        sweep.append({
            "alpha": alpha,
            "sparc_2700_rms_fixed_a0_dex": round(rms_all, 4),
            "sparc_286_gas_rms_fixed_a0_dex": round(rms_gas, 4),
            "all_knee_0p8_to_4a0_bias_dex": round(knee_bias_all_dex, 4),
            "all_knee_underprediction_pct": round((10.0**knee_bias_all_dex - 1.0) * 100.0, 1),
            "bulge_spiral_knee_0p8_to_4a0_bias_dex": round(knee_bias_bulge_dex, 4),
            "bulge_spiral_knee_underprediction_pct": round((10.0**knee_bias_bulge_dex - 1.0) * 100.0, 1),
            "sparc_fitted_a0_m_s2": float(f"{a0_best:.4e}"),
            "Q2_QUMOND_fixed_a0_1e_minus27_s_minus2": round(q2_fixed, 2),
            "Q2_QUMOND_fitted_a0_1e_minus27_s_minus2": round(q2_fitted, 2),
            "Cassini_tension_sigma_fixed_a0": round(abs(q2_fixed - 3.0) / 3.0, 2),
            "Cassini_tension_sigma_fitted_a0": round(abs(q2_fitted - 3.0) / 3.0, 2),
        })

    # Saturn vs Cislunar Saddle tidal curvature Vainshtein screening comparison
    r_saturn = 9.5826 * AU_M
    gamma_sat_trans = GM_SUN / (r_saturn**3)
    gamma_sat_radial = 2.0 * gamma_sat_trans
    d0_sad = AU_M / (1.0 + math.sqrt(GM_SUN / GM_EARTH))
    gamma_sad_trans = (GM_EARTH / (d0_sad**3)) + (GM_SUN / ((AU_M - d0_sad) ** 3))
    gamma_sad_axial = 2.0 * gamma_sad_trans

    out = {
        "sample_counts": {
            "n_quality_cut_points": int(len(gbar)),
            "n_gas_dominated_points": int(np.sum(g_mask)),
            "n_bulge_spiral_galaxies": n_bul_gals,
            "n_bulge_free_disk_galaxies": n_disk_gals,
            "n_bulge_spiral_knee_points_0p8_to_4a0": int(np.sum(bul_knee_mask)),
        },
        "cassini_vs_sparc_alpha_pinch": sweep,
        "cislunar_saddle_off_axis_targeting_survival": {
            "alpha1_gradual": solve_3d_qumond_saddle_targeting(1.0, A0_SHOES),
            "alpha4_cassini_compatible_sharp": solve_3d_qumond_saddle_targeting(4.0, A0_SHOES),
        },
        "saturn_vs_cislunar_tidal_curvature_vainshtein_split": {
            "saturn_transverse_tidal_s_minus2": float(f"{gamma_sat_trans:.4e}"),
            "saturn_radial_tidal_2gamma_s_minus2": float(f"{gamma_sat_radial:.4e}"),
            "cislunar_saddle_transverse_tidal_s_minus2": float(f"{gamma_sad_trans:.4e}"),
            "cislunar_saddle_axial_tidal_2gamma_s_minus2": float(f"{gamma_sad_axial:.4e}"),
            "like_for_like_curvature_ratio_saddle_over_saturn_x": round(gamma_sad_axial / gamma_sat_radial, 1),
            "axial_saddle_over_transverse_saturn_ratio_x": round(gamma_sad_axial / gamma_sat_trans, 1),
        },
    }
    (WORK_DIR / "cassini_pinch_and_saddle_targeting.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
