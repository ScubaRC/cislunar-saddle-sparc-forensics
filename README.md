# Horizon-Scale Gravity Across `2,700` SPARC Galaxy Radii and 3D Non-Linear Cislunar Saddle Gradiometry (`258,809 km`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677665.svg)](https://doi.org/10.5281/zenodo.25677665)
[![Verify SPARC Audit, 3D Saddle PDE & Lean 4 Proofs](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![Lean 4.34.1: 8 Theorems (0 sorryAx)](https://img.shields.io/badge/Lean%204.34.1-8%20Theorems%20(0%20sorryAx)-success.svg)](lean/VacuumStiffnessSaddleTheorems.lean)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) (Concept DOI: [`10.5281/zenodo.25677664`](https://doi.org/10.5281/zenodo.25677664))  
**Preprint Manuscript:** [`paper/Vacuum_Stiffness_SPARC_Cislunar_Saddle_Preprint.pdf`](paper/Vacuum_Stiffness_SPARC_Cislunar_Saddle_Preprint.pdf)

Zero-parameter SPARC rotation-curve horizon forensics (`2,700` radial points across `149` galaxies + `286` stellar-$M/L$-free 21-cm gas-dwarf points), full Moon/planet/Milky-Way cislunar saddle shift budget, converged 4-level 3D non-linear AQUAL & QUMOND saddle PDEs (`dx = 0.25 m`), and **8 kernel-checked Lean 4.34.1 theorems (`0 sorryAx`)** (**Gate 4** of the **ScubaRC 4-Gate Gravity Program**).

![SPARC Horizon Forensics & 3D Cislunar Saddle PDE Master Sheet](figures/four_skill_pipeline_on_G_sheet.png)

---

## ScubaRC 4-Gate Gravitational Elimination Program

| Program Component | Physical Scale | Primary Result | Lean 4 | Repository & Zenodo DOI |
| :--- | :--- | :--- | :--- | :--- |
| **Gate 1: Tabletop Big-$G$** | `6–15 cm`, $g_\oplus$ | Exotic $G(d,a,t)$ fails `LOOCV`/`LOIO`; $^{88}\mathrm{Sr}$ `MAGIA-4f` (`2.12–6.63 ppm`) | 13 decls | [`ScubaRC/codata-bigg-commutator-audit`](https://github.com/ScubaRC/codata-bigg-commutator-audit) · [`10.5281/zenodo.25665842`](https://doi.org/10.5281/zenodo.25665842) |
| **Gate 2: Sub-50 μm Chip** | `4.55–38.6 μm`, $g_\oplus$ | Cryogenic Iso-Casimir Bilayer (`ICBT v2`): $\|\alpha\|=1$ to `4.55 μm`, Ghost-Free $\ell_c \ge 5.55\,\mu\mathrm{m}$ | 12 thms | [`ScubaRC/iso-casimir-sub50um-twin`](https://github.com/ScubaRC/iso-casimir-sub50um-twin) · [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) |
| **Gate 3: Planetary $G(t)$** | `0.2–10 mHz`, $R_\oplus$ | `1,575` station-days EarthScope: $\|\delta G/G_0\| \le 2.75\times 10^{-17}$ (`20.2×` vs *PRL* **116**, 031102) | 6 thms | [`ScubaRC/planetary-am-carrier-gravimetry`](https://github.com/ScubaRC/planetary-am-carrier-gravimetry) · [`10.5281/zenodo.25672654`](https://doi.org/10.5281/zenodo.25672654) |
| **Gate 4 (This Repo)** | `0.25 m` Saddle → `149` Galaxies | Zero-param $a_0 = cH_0/2\pi$ (`0.1327 dex`; `0.1513` HI gas); `258,809 km` 3D AQUAL/QUMOND PDE (`SNR > 11,500`) | 8 thms | [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) |
| **Two-Boundary Synthesis** | `10⁻⁶ m` → `10²¹ m` | Ghost-Free $e^{-\ell_c^2\Box}$ UV softening ($\ell_c = 18.05\text{--}18.79\,\mu\mathrm{m}$, `8.6σ–133σ` in `ICBT v2`) + `<10⁻²²` UV–IR decoupling | 8 thms | [`ScubaRC/two-boundary-gravity-synthesis`](https://github.com/ScubaRC/two-boundary-gravity-synthesis) · [`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331) |

---

## Core Verified Results

1. **Resolving Potential-Depth Overlap Across `2,700` SPARC Galaxy Radii (`149` Galaxies):**
   - Inner Solar-System orbits (Earth at $|\Phi|/c^2 = 9.87\times 10^{-9}$, Mercury at $2.50\times 10^{-8}$, $G_{\mathrm{eff}}/G_0 = 1.000$) overlap directly in scalar potential depth with outer galactic rotation curves ($|\Phi|/c^2 \sim 10^{-8}\text{--}10^{-6}$, $G_{\mathrm{eff}}/G_0 = 1.5\text{--}35$, `0.2482 dex` scatter; **Lean Theorem 1**).
   - Parametrizing by the local baryonic acceleration gradient $g_{\mathrm{bar}} = |\nabla \Phi_{\mathrm{bar}}|$ cuts logarithmic variance by **`71.57%`** (`0.2482 → 0.1323 dex`) and tightens residuals by **`2.12×`** over a radius-matched Shuffled-Halo Null Twin (`0.2810 dex`).
   - A blind 1-parameter fit yields $a_* = 1.1603\times 10^{-10}\,\mathrm{m/s^2}$, matching the **zero-parameter** cosmic horizon acceleration $a_0 = c H_0 / (2\pi) = 1.1294\times 10^{-10}\,\mathrm{m/s^2}$ (SH0ES) within **`2.74%`** (`0.1327 dex` scatter).
   - **Stellar-$M/L$-Free Gas-Dominated Audit (`286` Radii across `50` 21-cm HI Dwarf Galaxies):** Retains **`0.1513 dex`** scatter at zero-parameter Planck $c H_0 / (2\pi)$ with zero stellar mass-to-light tuning (**Lean Theorem 8**).
2. **Exact 3D Multi-Body Cislunar Saddle Shift & SEP-Violating Milky Way Offset (`258,809.36 km`):**
   - Closer than the Moon (`384,400 km`), Earth and Sun gravitational pulls cancel at `258,809.36 km` (`+257.30 km` axially at Full Moon; `821.80 km` transversely at Quarter Moon; `4.02 km` Venus; `6.97 km` Jupiter — all tracked to `< 1 mm` by JPL DE440 ephemerides).
   - Because the 3D saddle tidal tensor $T = \mathrm{diag}(2\gamma, -\gamma, -\gamma)$ ($\gamma = 2.3033\times 10^{-11}\,\mathrm{s^{-2}}$) has strictly positive determinant $2\gamma^3 > 0$ (**Lean Theorem 5**), the Milky Way's $g_{\mathrm{MW}} = 1.90\times 10^{-10}\,\mathrm{m/s^2}$ external field does **not** erase the `4.9 m` sub-$a_0$ pocket: instead, it shifts the unique 3D total-field zero $\mathbf{g}_{\mathrm{SS}} + \mathbf{g}_{\mathrm{MW}} = \mathbf{0}$ by **`4.12 m` to `8.25 m` toward Sagittarius A\*** (violating the Strong Equivalence Principle, vs. **`0.00 m`** identically in GR + smooth Cold Dark Matter, **Lean Theorem 6**).
3. **Converged 4-Level 3D Non-Linear AQUAL & QUMOND Saddle PDEs (`128 → 32 → 12 → 6 m`, `dx = 0.25 m`):**
   - Discrete PDE flux residual `1.81e-7` (AQUAL) and `3.26e-8` (QUMOND); numerical curl `2.07e-25 s⁻²` (**Lean Theorems 2–3**); `3.63%` fine-mesh peak convergence (`0.04%` SNR convergence).
   - Peak `2.0 m` drag-free laser gradiometer jump: **`16.67 pm/s²` (`+18.1%`, AQUAL)** and **`12.79 pm/s²` (`+13.9%`, QUMOND)** over the `92.13 pm/s²` Newtonian baseline, plus non-zero phantom divergence $\nabla\cdot\mathbf{g}_{\mathrm{anom}} = (1.41\text{--}1.45)\times 10^{-11}\,\mathrm{s^{-2}}$ (`0` in GR+CDM, **Lean Theorem 4**).
   - Single-flyby ($v = 5\,\mathrm{m/s}$) matched-filter **`SNR = 14,540` (AQUAL)** and **`11,540` (QUMOND)** at the demonstrated LISA Pathfinder $1.0\times 10^{-15}\,\mathrm{m/s^2/\sqrt{Hz}}$ noise floor.

---

## One-Command Portable Reproduction

```bash
# 1. Verify all 8 Lean 4.34.1 theorems (0 sorryAx):
lean lean/VacuumStiffnessSaddleTheorems.lean

# 2. Run SPARC audit + 4-level 3D AQUAL & QUMOND saddle PDE + M/L-free gas-dwarf checks:
uv run src/run_4skill_sparc_g_audit.py
uv run src/solve_aqual_saddle_and_sparc_checks.py

# 3. Render 4-panel master figure:
uv run src/render_due_diligence_master_figure.py
```

---

## Citation (BibTeX)

```bibtex
@software{herbin_2026_25677665,
  author       = {Herbin, Timothy E.},
  title        = {{Horizon-Scale Gravity Across 2,700 SPARC Galaxy Radii and 3D Non-Linear Cislunar Saddle Gradiometry}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25677665},
  url          = {https://doi.org/10.5281/zenodo.25677665}
}
```
