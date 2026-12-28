# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "matplotlib>=3.8",
# ]
# ///
"""
Renders the 4-panel summary figure (`figures/sparc_and_cislunar_saddle_summary.png`)
for the SPARC gas-rich rotation-curve and 3D cislunar saddle gradiometry study:
  (a) Potential-depth overlap Phi/c^2 between inner Solar-System orbits and 2,700 SPARC radii.
  (b) Radial acceleration relation across 2,414 stellar-disk points and 286 M/L-free HI gas-dwarf
      points, contrasting gradual alpha = 1 RAR vs. Cassini-compatible sharp alpha = 4 (Desmond et al. 2024).
  (c) Baryon-coupled SPARC residuals vs. radius-matched shuffled-halo null control (2.12x scatter reduction).
  (d) 4-level 3D AQUAL & QUMOND (alpha = 1 and alpha = 4) 2.0 m laser-gradiometer flyby waveforms across
      the Milky-Way-shifted cislunar gravitational saddle (258,809 km).
"""

from __future__ import annotations
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
WORK_DIR = REPO_ROOT / "data"

C_LIGHT = 299792458.0
KPC_M = 3.08567758149e19
ACC_CONV = (1000.0**2) / KPC_M
H0_SHOES_SI = 73.04 * 1000.0 / (1.0e6 * 3.08567758149e16)
A0_SHOES = C_LIGHT * H0_SHOES_SI / (2.0 * np.pi)


def nu_alpha_ratio(g_bar: np.ndarray, a_star: float, alpha: float = 1.0) -> np.ndarray:
    y = np.maximum(g_bar / a_star, 1e-12)
    u = np.power(y, 0.5 * alpha)
    return np.where(
        u > 45.0,
        1.0 + (1.0 / alpha) * np.exp(-np.minimum(u, 500.0)),
        np.power(-np.expm1(-np.minimum(u, 45.0)), -1.0 / alpha),
    )


def main() -> None:
    res_rar = json.loads((WORK_DIR / "sparc_rar_audit_results.json").read_text())
    pinch = json.loads((WORK_DIR / "cassini_pinch_and_saddle_targeting.json").read_text())
    fly = json.loads((WORK_DIR / "cislunar_saddle_3d_flyby_profile.json").read_text())

    gal_meta = {}
    for line in (WORK_DIR / "SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
        s = line.strip()
        if not s:
            continue
        p = s.split()
        gal_meta[p[0]] = {"inc": float(p[5]), "lum": float(p[7]), "q": int(p[17])}

    phi_list, gbar_list, geff_list, lum_list, r_list, gobs_list, gas_flag = [], [], [], [], [], [], []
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
                go = (v_obs**2 / r_kpc) * ACC_CONV
                gb = ((vg2 + vs2) / r_kpc) * ACC_CONV
                phi_list.append((v_obs * 1000.0 / C_LIGHT) ** 2)
                gbar_list.append(gb)
                gobs_list.append(go)
                geff_list.append(go / gb)
                lum_list.append(m["lum"])
                r_list.append(r_kpc)
                gas_flag.append(vg2 > 1.5 * max(vs2, 0.0))

    phi_arr = np.array(phi_list)
    gbar_arr = np.array(gbar_list)
    gobs_arr = np.array(gobs_list)
    geff_arr = np.array(geff_list)
    lum_arr = np.array(lum_list)
    r_arr = np.array(r_list)
    gas_mask = np.array(gas_flag, dtype=bool)

    a_star_fit = res_rar["horizon_scale_rar_fit"]["blind_sparc_fitted_a_star_m_s2"]
    rms_fit = res_rar["horizon_scale_rar_fit"]["rms_sparc_fit_dex"]
    rms_pot = res_rar["potential_vs_acceleration_scatter"]["rms_scatter_vs_potential_Phi_c2_dex"]
    var_red = res_rar["potential_vs_acceleration_scatter"]["variance_reduction_over_potential_pct"]

    row_a4 = [r for r in pinch["cassini_vs_sparc_alpha_pinch"] if r["alpha"] == 4.0][0]
    sw_a4 = pinch["cislunar_saddle_off_axis_targeting_survival"]["alpha4_cassini_compatible_sharp"]["flyby_targeting_sweep"]
    snr_a4_min = min(v["single_pass_SNR_at_5m_s"] for v in sw_a4.values())
    snr_a4_max = max(v["single_pass_SNR_at_5m_s"] for v in sw_a4.values())

    rng = np.random.default_rng(20261227)
    dg_dm = np.maximum(gobs_arr - gbar_arr, 0.0)
    order_r = np.argsort(r_arr)
    dg_shuf = np.empty_like(dg_dm)
    for start in range(0, len(r_arr), 60):
        sl = order_r[start : min(start + 60, len(r_arr))]
        dg_shuf[sl] = dg_dm[sl[rng.permutation(len(sl))]]
    geff_shuf = (gbar_arr + dg_shuf) / gbar_arr
    rms_shuf = res_rar["shuffled_halo_null_control"]["shuffled_halo_null_rms_dex"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.9,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
    })
    fig = plt.figure(figsize=(14.4, 10.1), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.23, left=0.062, right=0.978, top=0.910, bottom=0.068)
    fig.suptitle(
        "Gas-Rich SPARC Constraints on Local Modified-Gravity Interpolations & 3D Cislunar Saddle Gradiometry",
        fontsize=12.0,
        fontweight="bold",
        y=0.967,
        color="#0F172A",
    )

    # Panel (a): Newtonian Potential Depth Overlap
    ax_a = fig.add_subplot(gs[0, 0])
    sc_a = ax_a.scatter(
        phi_arr, geff_arr, c=np.log10(np.maximum(lum_arr, 1e-3)),
        cmap="viridis", s=8, alpha=0.52, rasterized=True,
    )
    cbar_a = fig.colorbar(sc_a, ax=ax_a, pad=0.02)
    cbar_a.set_label(r"$\log_{10}(L_{3.6}\,/\,10^9\,L_\odot)$", fontsize=8.4)
    ax_a.axhline(1.0, color="#DC2626", ls="--", lw=1.4, label="Newton / GR baseline g_obs / g_bar = 1")
    ax_a.scatter(
        [2.56e-8, 9.87e-9], [1.0, 1.0], color="#DC2626", marker="*", s=135,
        edgecolor="black", lw=0.6, zorder=8, label="Earth & Mercury Orbits (same Φ/c², g_obs/g_bar = 1.000)",
    )
    ax_a.text(
        0.032, 0.945,
        f"Potential-Depth Degeneracy:\n"
        f"• Inner Solar System & outer galactic disks\n"
        f"  overlap across |Φ|/c² ~ 10⁻⁸–10⁻⁶\n"
        f"• Potential-only parameterization leaves\n"
        f"  {rms_pot:.3f} dex scatter across 149 galaxies",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=7.5, fontweight="bold", color="#7F1D1D",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF2F2", edgecolor="#FCA5A5", alpha=0.95),
    )
    ax_a.set_xscale("log"); ax_a.set_yscale("log")
    ax_a.set_xlim(5e-10, 3e-6); ax_a.set_ylim(0.5, 45.0)
    ax_a.set_xlabel("Dimensionless Potential Proxy  |Φ| / c² ≈ V_obs² / c²")
    ax_a.set_ylabel("Observed Acceleration Ratio  g_obs / g_bar")
    ax_a.set_title("(a) Potential-Depth Overlap: Solar System vs. SPARC Disks")
    ax_a.grid(True, which="both", ls=":", alpha=0.45)
    ax_a.legend(loc="lower left", fontsize=7.3, framealpha=0.94)

    # Panel (b): RAR Collapse, HI Gas Dwarfs & Cassini-vs-Knee Pinch
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.scatter(
        gbar_arr[~gas_mask], geff_arr[~gas_mask], c="#3B82F6", s=7, alpha=0.24, rasterized=True,
        label="Stellar-disk SPARC radii (2,414 pts, Υ_disk = 0.50)",
    )
    ax_b.scatter(
        gbar_arr[gas_mask], geff_arr[gas_mask], c="#F59E0B", edgecolor="#B45309", lw=0.35, s=16, alpha=0.78, rasterized=True,
        label="21-cm HI Gas-Dominated Dwarfs (286 pts, 50 gals, M/L-free)",
    )
    g_grid = np.geomspace(4e-13, 3e-9, 300)
    ax_b.plot(g_grid, nu_alpha_ratio(g_grid, A0_SHOES, 1.0), color="#DC2626", lw=2.2, label="Gradual α = 1 RAR (fits knees, fails Cassini Q₂)")
    ax_b.plot(g_grid, nu_alpha_ratio(g_grid, A0_SHOES, 4.0), color="#0F172A", lw=1.7, ls="--", label="Cassini-safe α = 4 (fits HI gas, starves spiral knees)")
    ax_b.axvspan(0.8 * A0_SHOES, 4.0 * A0_SHOES, color="#FEE2E2", alpha=0.28, label="0.8–4.0 a₀ Bulge-Spiral Knee Zone")
    ax_b.axhline(1.0, color="#475569", ls=":", lw=1.1)
    ax_b.text(
        0.968, 0.945,
        f"Acceleration Collapse & Cassini Pinch:\n"
        f"• g_bar cuts variance by {var_red:.1f}% (0.133 dex @ α=1)\n"
        f"• HI gas dwarfs (α=4): {row_a4['sparc_286_gas_rms_fixed_a0_dex']:.3f} dex (Q₂ = 3.26×10⁻²⁷)\n"
        f"• Bulge-spiral knees (α=4): +{row_a4['bulge_spiral_knee_underprediction_pct']:.0f}% underpredicted\n"
        f"  (reproducing Desmond, Hees & Famaey 2024)",
        transform=ax_b.transAxes, ha="right", va="top", fontsize=7.3, fontweight="bold", color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#EFF6FF", edgecolor="#93C5FD", alpha=0.95),
    )
    ax_b.set_xscale("log"); ax_b.set_yscale("log")
    ax_b.set_xlim(4e-13, 3e-9); ax_b.set_ylim(0.5, 45.0)
    ax_b.set_xlabel("Baryonic Acceleration  g_bar  [m / s²]")
    ax_b.set_ylabel("Observed Acceleration Ratio  g_obs / g_bar")
    ax_b.set_title("(b) Gas-Rich RAR Collapse & Cassini Q₂ vs. Spiral-Knee Pinch")
    ax_b.grid(True, which="both", ls=":", alpha=0.45)
    ax_b.legend(loc="lower left", fontsize=6.85, framealpha=0.94)

    # Panel (c): Coupled SPARC vs Radius-Matched Shuffled-Halo Null Control
    ax_c = fig.add_subplot(gs[1, 0])
    res_real = np.log10(geff_arr) - np.log10(nu_alpha_ratio(gbar_arr, a_star_fit, 1.0))
    res_shuf = np.log10(geff_shuf) - np.log10(nu_alpha_ratio(gbar_arr, a_star_fit, 1.0))
    bins = np.linspace(-1.1, 1.1, 65)
    ax_c.hist(res_shuf, bins=bins, density=True, color="#94A3B8", alpha=0.55, edgecolor="#64748B", label=f"Radius-Matched Shuffled-Halo Control: σ = {rms_shuf:.3f} dex")
    ax_c.hist(res_real, bins=bins, density=True, color="#10B981", alpha=0.72, edgecolor="#047857", label=f"Baryon-Coupled SPARC Radii: σ = {rms_fit:.3f} dex ({rms_shuf/rms_fit:.2f}× tighter)")
    ax_c.axvline(0.0, color="#0F172A", ls="--", lw=1.2)
    ax_c.text(
        0.032, 0.945,
        f"Radius-Matched Null Control (2,700 pts):\n"
        f"• Permuting inferred halo boosts across\n"
        f"  galaxies at matched R widens σ by {rms_shuf/rms_fit:.2f}×\n"
        f"• M/L sweep Υ_disk ∈ [0.35, 0.65]:\n"
        f"  RMS stays 0.133–0.144 dex across full grid",
        transform=ax_c.transAxes, ha="left", va="top", fontsize=7.45, fontweight="bold", color="#065F46",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#ECFDF5", edgecolor="#6EE7B7", alpha=0.95),
    )
    ax_c.set_xlim(-1.1, 1.1)
    ax_c.set_xlabel("Residual  log₁₀(g_obs / g_pred)  [dex]")
    ax_c.set_ylabel("Probability Density across 2,700 Galaxy Radii")
    ax_c.set_title("(c) Baryon-Coupled Residuals vs. Shuffled-Halo Null Control")
    ax_c.grid(True, ls=":", alpha=0.45)
    ax_c.legend(loc="lower left", fontsize=7.3, framealpha=0.94)

    # Panel (d): Converged 4-Level 3D AQUAL & QUMOND Saddle Flyby Waveform
    ax_d = fig.add_subplot(gs[1, 1])
    x_m = np.array(fly["x_m"])
    da_aqual = np.array(fly["da_2m_aqual_anom_pm_s2"])
    da_qumond = np.array(fly["da_2m_qumond_anom_pm_s2"])
    ax_d.axvspan(-2.45, 2.45, color="#DBEAFE", alpha=0.55, label="4.9 m Sub-a₀ Saddle Core (|g_tot| < a₀)")
    ax_d.axhline(0.0, color="#64748B", ls="--", lw=1.5, label="GR + CDM & Vainshtein-Screened Gravity: 0.00 pm/s²")
    ax_d.plot(x_m, da_aqual, color="#DC2626", lw=2.3, label="3D AQUAL (μ₂, 2 m arm: 16.7 pm/s², SNR = 14,540)")
    ax_d.plot(x_m, da_qumond, color="#2563EB", lw=1.9, ls="-.", label="3D QUMOND (μ₂, 2 m arm: 12.8 pm/s², SNR = 11,540)")
    ax_d.axvline(-4.12, color="#7C3AED", ls=":", lw=1.8, label="Unshifted JPL Null (−4.12 m axial / −8.25 m trans.)")

    ax_d.text(
        0.972, 0.66,
        f"3D Saddle PDE (258,809 km, dx = 0.25 m):\n"
        f"• Sharp α=4 survives 0–3 m miss (SNR {snr_a4_min:,.0f}–{snr_a4_max:,.0f})\n"
        f"• Tidal curvature 5.11×10⁵× > Saturn:\n"
        f"  Vainshtein models screened to 0;\n"
        f"  tests sharp field vs Modified Inertia",
        transform=ax_d.transAxes, ha="right", va="top", fontsize=7.25, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor="#94A3B8", alpha=0.96),
    )
    ax_d.set_xlim(-9.5, 9.5)
    ax_d.set_ylim(-5.8, 25.2)
    ax_d.set_xlabel("Axial Coordinate u_x = x − x_MW Across Shifted Cislunar Saddle [meters]")
    ax_d.set_ylabel("Anomalous 2.0 m Gradiometer Signal  Δa_anom  [pm / s²]")
    ax_d.set_title("(d) 3D AQUAL & QUMOND Cislunar Saddle Flyby Templates (v = 5 m/s)")
    ax_d.grid(True, ls=":", alpha=0.45)
    ax_d.legend(loc="upper left", fontsize=6.75, framealpha=0.95)

    out_png = REPO_ROOT / "figures" / "sparc_and_cislunar_saddle_summary.png"
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=240)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
