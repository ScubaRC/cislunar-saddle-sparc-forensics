# De-Squashing the 1D Potential Shadow of Gravity: Zero-Parameter SPARC Horizon Forensics, 3D Non-Linear Cislunar Saddle Gradiometry, and an Eight-Theorem Lean 4 Verification Suite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677665.svg)](https://doi.org/10.5281/zenodo.25677665)

**Author:** Timothy E. Herbin — *Scuba Research Collective (ScubaRC)* · ORCID: [0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216)
**Zenodo DOI:** [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) (Concept DOI: [`10.5281/zenodo.25677664`](https://doi.org/10.5281/zenodo.25677664))

**Companion ScubaRC Gravity Program Archives:**
- Macroscopic `Big-G` Forensics & Lattice-Held `88Sr` Rotor: [`10.5281/zenodo.25665842`](https://doi.org/10.5281/zenodo.25665842) / [`10.5281/zenodo.25665344`](https://doi.org/10.5281/zenodo.25665344)
- Microscopic Sub-`38.6 um` Iso-Casimir Bilayer Twin (`ICBT v2`, 12 Lean 4 Theorems): [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652)
- Planetary Millihertz `G(t)` & Monopole Strain Search (`1,575` Station-Days, 6 Lean 4 Theorems): [`10.5281/zenodo.25672654`](https://doi.org/10.5281/zenodo.25672654)

---

## Core Verified Results

1. **Breaking the 1D Potential Shadow (`2,700` SPARC Galaxy Radii across `149` Galaxies):**
   - Inner Solar-System orbits (Earth at `Phi/c^2 = 9.87e-9`, Mercury at `2.50e-8`, `G_eff/G_0 = 1.000`) collide directly with outer galactic rotation curves (`Phi/c^2 ~ 1e-8 to 1e-6`, `G_eff/G_0 = 1.5 to 35`, `0.2482 dex` scatter; **Lean Theorem 1**).
   - Unfolding the perpendicular baryonic strain gradient `g_bar = |grad Phi_bar|` cuts logarithmic variance by **`71.57%`** (`0.2482 -> 0.1323 dex`) and tightens residuals by **`2.12x`** over a radius-matched Shuffled-Halo Null Twin (`0.2810 dex`).
   - A blind 1-parameter fit yields `a_* = 1.1603e-10 m/s^2`, matching the **zero-parameter** cosmic horizon acceleration `a_0 = c H_0 / (2*pi) = 1.1294e-10 m/s^2` (SH0ES) within **`2.74%`** (`0.1327 dex` scatter).
   - **M/L-Free Gas-Dominated Audit (`286` Radii across `50` 21-cm HI Dwarf Galaxies):** Retains **`0.1513 dex`** scatter at zero-parameter Planck `c H_0 / (2*pi)` with zero stellar mass-to-light tuning (**Lean Theorem 8**).

2. **Exact 3D Multi-Body Cislunar Saddle Shift & SEP-Violating Milky Way Offset (`258,809.36 km`):**
   - Closer than the Moon (`384,400 km`), Earth and Sun gravitational pulls cancel at `258,809.36 km` (`+257.30 km` axially at Full Moon; `821.80 km` transversely at Quarter Moon; `4.02 km` Venus; `6.97 km` Jupiter — all tracked to `< 1 mm` by JPL DE440 ephemerides).
   - Because the 3D saddle tidal tensor `T = diag(2*gamma, -gamma, -gamma)` (`gamma = 2.3033e-11 s^-2`) has strictly positive determinant `2*gamma^3 > 0` (**Lean Theorem 5**), the Milky Way's `g_MW = 1.90e-10 m/s^2` external field does **not** erase the `4.9 m` sub-`a_0` pocket: instead, it shifts the unique 3D total-field zero `g_SS + g_MW = 0` by **`4.12 m` to `8.25 m` toward Sagittarius A\*** (violating the Strong Equivalence Principle, vs. **`0.00 m`** identically in GR + smooth Cold Dark Matter, **Lean Theorem 6**).

3. **Converged 4-Level 3D Non-Linear AQUAL & QUMOND Saddle PDEs (`128 -> 32 -> 12 -> 6 m`, `dx = 0.25 m`):**
   - Discrete PDE flux residual `1.81e-7` (AQUAL) and `3.26e-8` (QUMOND); numerical curl `2.07e-25 s^-2` (**Lean Theorems 2–3**); `3.63%` fine-mesh peak convergence (`0.04%` SNR convergence).
   - Peak `2.0 m` drag-free laser gradiometer jump: **`16.67 pm/s^2` (`+18.1%`, AQUAL)** and **`12.79 pm/s^2` (`+13.9%`, QUMOND)** over the `92.13 pm/s^2` Newtonian baseline, plus non-zero phantom divergence `div(g_anom) = (1.41 to 1.45)e-11 s^-2` (`0` in GR+CDM, **Lean Theorem 4**).
   - Single-flyby (`v = 5 m/s`) matched-filter **`SNR = 14,540` (AQUAL)** and **`11,540` (QUMOND)** at the demonstrated LISA Pathfinder `1.0e-15 m/s^2/rtHz` noise floor.

---

## Reproducibility

```bash
# 1. Verify all 8 Lean 4.34.1 theorems (0 sorryAx):
lean lean/VacuumStiffnessSaddleTheorems.lean

# 2. Run 4-level 3D AQUAL & QUMOND saddle PDE + gas-dominated SPARC checks:
uv run src/solve_aqual_saddle_and_sparc_checks.py

# 3. Render 4-panel master figure:
uv run src/render_due_diligence_master_figure.py
```
