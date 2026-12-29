# Gas-Rich SPARC Rotation-Curve Constraints on Local Modified-Gravity Interpolations and 3D Gradiometry Modeling of the Earth–Sun Gravitational Saddle

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677665.svg)](https://doi.org/10.5281/zenodo.25677665)
[![Verify SPARC Constraints, 3D Saddle PDE & Auxiliary Checks](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) (Concept DOI: [`10.5281/zenodo.25677664`](https://doi.org/10.5281/zenodo.25677664))  
**Technical Manuscript:** [`paper/Vacuum_Stiffness_SPARC_Cislunar_Saddle_Preprint.pdf`](paper/Vacuum_Stiffness_SPARC_Cislunar_Saddle_Preprint.pdf)

Reproducible SPARC rotation-curve residual analyses (`2,700` quality-cut radial points across `149` galaxies, including `286` stellar-$M/L$-free 21-cm HI gas-dwarf radii), Cassini $Q_2$ vs. bulge-spiral interpolation pinch checks, multi-body ephemeris null-shift budgets, and 4-level nested 3D AQUAL and QUMOND elliptic PDE gradiometer templates (`dx = 0.25 m`) for the `258,809 km` Earth–Sun gravitational saddle.

![SPARC Constraints & 3D Cislunar Saddle PDE Summary Sheet](figures/sparc_and_cislunar_saddle_summary.png)

## Post-v1.0.0 Provenance & Errata Notice

> [!IMPORTANT]
> **Historical Archive vs. Current `main` Clarifications:** The tagged `v1.0.0` release ([`203a8840`](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics/releases/tag/v1.0.0), archived at Zenodo DOI [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665)) and `main` commit `8cfb1738` are preserved unaltered at their historical bytes. Relative to `v1.0.0`: (1) for our tested exponential interpolation family $\nu_\alpha(y)$ under the stated SPARC sample cuts and fiducial AQUAL/QUMOND modeling assumptions, Cassini-compatible sharp $\alpha = 4$ profiles exhibit `+37.6%` transition-knee disagreement (`+40.0%` across bulge-hosting spirals), consistent with the fiducial tension reported by Desmond, Hees & Famaey (*MNRAS* **530**, 1781, 2024; `arXiv:2401.04796`), which is conditional on sample and halo/interpolation assumptions rather than a universal impossibility theorem; (2) [`lean/VacuumStiffnessSaddleTheorems.lean`](lean/VacuumStiffnessSaddleTheorems.lean) was streamlined from `8` `v1.0.0` declarations to `3` core exact-integer algebraic theorems verified under strictly pinned `Lean 4.34.1` (`0` `stable` fallbacks) with `leanchecker --fresh` and [`lean/VerifyModuleAxioms.lean`](lean/VerifyModuleAxioms.lean); and (3) all 3D cislunar Earth–Sun saddle gradiometer profiles and high modeled `SNR` values are **idealized numerical elliptic-PDE model projections** (not measured or validated flight-instrument performance; no spacecraft saddle flyby has been performed).

---

## Summary of Numerical Results

1. **Gas-Rich SPARC Residuals & the Cassini $Q_2$ vs. Bulge-Spiral Pinch (`src/run_sparc_rar_gas_audit.py` & `src/audit_cassini_pinch_and_saddle_targeting.py`):**
   - Parameterizing observed rotation-curve boosts $g_{\mathrm{obs}}/g_{\mathrm{bar}}$ across `2,700` quality-cut SPARC radii (`149` galaxies) by local baryonic acceleration $g_{\mathrm{bar}}$ reduces logarithmic variance by **`71.57%`** relative to Newtonian potential depth $|\Phi|/c^2$ (`0.2482 → 0.1323 dex`) and tightens residuals by **`2.12×`** over a radius-matched shuffled-halo null control (`0.2810 dex`). On the `286` atomic-gas-dominated radii (`50` dwarf galaxies, $>60\%$ 21-cm HI gas, zero stellar $M/L$ tuning), scatter remains **`0.1513 dex`** at fixed $a_0 = cH_0/(2\pi)$.
   - **Candid Cassini–SPARC Pinch (Hees et al. 2014; Desmond, Hees & Famaey 2024):** Evaluating the exponential family $\nu_\alpha(y) = [1 - \exp(-y^{\alpha/2})]^{-1/\alpha}$ against Cassini Saturn radio-tracking quadrupole bounds ($Q_2 = (3 \pm 3)\times 10^{-27}\,\mathrm{s^{-2}}$) shows that gradual $\alpha = 1\text{--}2$ interpolations fit SPARC spiral transition knees cleanly (`0.133 dex` at $\alpha = 1$) but violate Cassini $Q_2$ ($12.1\text{--}29.3\times 10^{-27}\,\mathrm{s^{-2}}$). Conversely, sharp Cassini-compatible local laws such as $\nu_{\alpha=4}(y) = (1 - e^{-y^2})^{-1/4}$ ($Q_2 = 3.26\times 10^{-27}\,\mathrm{s^{-2}}$, `0.09σ` at fixed $a_0$) fit $M/L$-free HI gas dwarfs at **`0.144–0.150 dex`** yet systematically underpredict `0.8–4.0 a₀` transition knees by **`+37.6%`** (`+40.0%` across bulge-hosting spirals), consistent with the fiducial sample/model tension reported by Desmond, Hees & Famaey (*MNRAS* 530, 1781, 2024; `arXiv:2401.04796`) under the stated sample and fiducial AQUAL/QUMOND assumptions (conditional on sample/model assumptions rather than a universal impossibility theorem).
2. **Multi-Body Ephemeris Shifts & 3D Cislunar Saddle Gradiometry (`src/solve_aqual_saddle_and_sparc_checks.py`):**
   - Building on the saddle-flyby studies of Bekenstein & Magueijo (2006), Bevis et al. (2010), Magueijo & Mozaffari (2012), Galianni et al. (2012), and Trenkel et al. (2012) (the proposed LISA Pathfinder saddle extension ended in July 2017 without flying through the null), we compute multi-body ephemeris null shifts around `258,809.36 km` (`+257.30 km` Full Moon, `821.80 km` Quarter Moon, `4.02 km` Venus, `6.97 km` Jupiter) alongside the `4.12–8.25 m` Galactic external-field offset toward Sagittarius A*.
   - **4-Level Nested 3D AQUAL & QUMOND PDEs (`128 → 32 → 12 → 6 m`, `dx = 0.25 m`) & `0–3.0 m` Targeting Survival:** As idealized numerical elliptic-PDE model projections (not measured or validated flight-instrument performance), standard $\mu_2(x) = x/\sqrt{1+x^2}$ templates yield `16.67 pm/s²` (AQUAL, modeled `SNR = 14,540`) and `12.79 pm/s²` (QUMOND, modeled `SNR = 11,540`) across a `2.0 m` laser gradiometer ($v = 5\,\mathrm{m/s}$, $S_a^{1/2} = 1.0\,\mathrm{fm/s^2/\sqrt{Hz}}$). Even under the Cassini-compatible sharp $\alpha = 4$ law, modeled single-pass matched-filter **`SNR = 12,116–16,637`** (idealized numerical projection) (`7.6–17.2 pm/s²` peak jump) survives across **`0–3.0 m` off-axis spacecraft targeting misses**.
   - **Saturn-vs-Cislunar Vainshtein Screening Split:** Because the axial tidal curvature at the cislunar saddle ($2\gamma_{\mathrm{sad}} = 4.61\times 10^{-11}\,\mathrm{s^{-2}}$) exceeds Saturn's solar radial tidal curvature ($2GM_\odot/r_{\mathrm{Sat}}^3 = 9.01\times 10^{-17}\,\mathrm{s^{-2}}$) by **`5.11 × 10⁵×`** (`511,264×` like-for-like), any curvature-screened (Vainshtein) gravity model strong enough to suppress $Q_2$ at Saturn screens the cislunar saddle to zero anomalous field—allowing a saddle gradiometer to distinguish unscreened sharp field theories ($\nabla\cdot\mathbf{g} \neq 0$) from curvature-screened gravity ($\Delta a = 0$) and trajectory-dependent Modified Inertia ($Q_2 \equiv 0$, $\nabla\cdot\mathbf{g} = 0$ on active sub-$a_0$ test masses).

---

## Portable Reproduction

```bash
# 1. Run SPARC acceleration-vs-potential residual audit, gas-dwarf check, and Cassini-knee pinch:
uv run src/run_sparc_rar_gas_audit.py
uv run src/solve_aqual_saddle_and_sparc_checks.py
uv run src/audit_cassini_pinch_and_saddle_targeting.py

# 2. Render 4-panel summary figure:
uv run src/render_due_diligence_master_figure.py

# 3. Run auxiliary exact-integer algebraic checks in Lean 4.34.1:
lean -DwarningAsError=true lean/VacuumStiffnessSaddleTheorems.lean
```

---

## Citation (BibTeX)

```bibtex
@software{herbin_2026_25677665,
  author       = {Herbin, Timothy E.},
  title        = {{Gas-Rich SPARC Rotation-Curve Constraints on Local Modified-Gravity Interpolations and 3D Gradiometry Modeling of the Earth-Sun Gravitational Saddle}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25677665},
  url          = {https://doi.org/10.5281/zenodo.25677665}
}
```
