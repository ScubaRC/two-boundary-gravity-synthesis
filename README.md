# Two-Boundary Vacuum Gravity Across 27 Orders of Magnitude: Ghost-Free Sub-50 μm Softening, Horizon-Scale Strain Stiffness, and a Four-Gate Experimental Elimination Map

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25700331.svg)](https://doi.org/10.5281/zenodo.25700331)
[![Verify Two-Boundary Ghost-Free Synthesis & Lean 4 Proofs](https://github.com/ScubaRC/two-boundary-gravity-synthesis/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/two-boundary-gravity-synthesis/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![Lean 4.34.1: 8 Theorems (0 sorryAx)](https://img.shields.io/badge/Lean%204.34.1-8%20Theorems%20(0%20sorryAx)-success.svg)](lean/TwoBoundaryVacuumTheorems.lean)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331) (Concept DOI: [`10.5281/zenodo.25700330`](https://doi.org/10.5281/zenodo.25700330))  
**Preprint Manuscript:** [`paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf`](paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf)

Capstone theoretical and numerical synthesis unifying the four-scale **ScubaRC Gravity Program** (`10⁻⁶ m` to `10²¹ m`, **38 kernel-checked Lean 4.34.1 theorems, `0 sorryAx`**). Maps where constant-$G_0$ gravity holds (`Gate 1` tabletop metrology and `Gate 3` global millihertz seismology) and isolates the only two physical boundaries where it can break: **ghost-free ultraviolet curvature softening** at $\ell_c = \sqrt{\ell_P R_H / (2\pi)} = 18.05\text{--}18.79\,\mu\mathrm{m}$ (`Gate 2`) and **infrared horizon strain stiffness** below $a_0 = cH_0/(2\pi) = (1.042\text{--}1.129)\times 10^{-10}\,\mathrm{m/s^2}$ (`Gate 4`).

![Two-Boundary 4-Gate Master Sheet](figures/two_boundary_4gate_master_sheet.png)

---

## The ScubaRC 4-Gate Gravitational Elimination Map

| Program Component | Physical Regime | Primary Data / Solver | Key Result | Lean 4 (`0 sorryAx`) | Archive / Zenodo DOI |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Gate 1: Tabletop Big-$G$** | `r = 6–15 cm`, $g_\oplus$ | CODATA 2022 + $^{88}\mathrm{Sr}$ `MAGIA-4f` | Exotic $G(d,a,t)$ fails `LOOCV`/`LOIO` ($p = 0.145\text{--}0.505$); `2.12 ppm` rotor | 13 decls | [`ScubaRC/codata-bigg-commutator-audit`](https://github.com/ScubaRC/codata-bigg-commutator-audit) · [`10.5281/zenodo.25665842`](https://doi.org/10.5281/zenodo.25665842) |
| **Gate 2: Sub-50 μm Chip** | `s = 8–120 μm`, $g_\oplus$ | 3D Hankel–Bessel `ICBT v2` | $\|\alpha\|=1$ to `4.55 μm`; Ghost-Free $\ell_c \ge 5.55\,\mu\mathrm{m}$ (`45 mK`) | 12 thms | [`ScubaRC/iso-casimir-sub50um-twin`](https://github.com/ScubaRC/iso-casimir-sub50um-twin) · [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) |
| **Gate 3: Planetary $G(t)$** | `0.2–10 mHz`, $R_\oplus$ | `1,575` station-days EarthScope | $\|\delta G/G_0\| \le 2.75\times 10^{-17}$; $\|h_0\| \le 2.23\times 10^{-18}$ (`20.2×` vs *PRL* '16) | 6 thms | [`ScubaRC/planetary-am-carrier-gravimetry`](https://github.com/ScubaRC/planetary-am-carrier-gravimetry) · [`10.5281/zenodo.25672654`](https://doi.org/10.5281/zenodo.25672654) |
| **Gate 4: Saddle & SPARC** | $\|\mathbf{g}\| < a_0$, `0.25 m–kpc` | `2,700` SPARC + 3D AQUAL PDE | `0.1327 dex` (`0.1513` HI gas); `258,809 km` flyby `SNR = 11,540–14,540` | 8 thms | [`ScubaRC/cislunar-saddle-sparc-forensics`](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics) · [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) |
| **Capstone Synthesis** | **UV $\ell_c \leftrightarrow$ IR $a_0$** | **Ghost-Free $e^{-\ell_c^2\Box}$ Slab Kernel** | **$\ell_c = 18.05\text{--}18.79\,\mu\mathrm{m}$: Eöt-Wash blind (`0.025σ`), `ICBT v2` hits `8.6σ–133σ`** | **8 thms** | **[`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331)** |

---

## Core Findings & Field-Theory Break-Test

1. **Ghost-Free Resolution of the Local 4th-Order Pais–Uhlenbeck Trap (`Lean Theorems 2–4`):**
   - Naive local fourth-order curvature bending $(1 - \ell_c^2 \nabla^2)\nabla^2 \Phi = 4\pi G_0 \rho$ produces Yukawa $\alpha = -1$ static softening, but splits in Lorentzian spacetime into a massless graviton (`+1`) plus a negative-residue (`-1`) massive spin-2 ghost at $m_g = \hbar/(c\ell_c) = 10.50\text{--}10.93\,\mathrm{meV}/c^2$.
   - Replacing $(1 + \ell_c^2 \Box)^{-1} \to e^{-\ell_c^2 \Box}$ (Ghost-Free Infinite-Derivative Gravity) preserves the exact $\mathcal{O}(\ell_c^2 k^2)$ infrared stiffness with **zero finite complex poles** and yields a nonsingular Gaussian core $\Phi_{\mathrm{GF}}(r) = -(G_0 M/r)\,\mathrm{erf}(r/2\ell_c)$ where $G_{\mathrm{eff}}(r)/G_0 = \frac{r^3}{6\sqrt{\pi}\ell_c^3} + \mathcal{O}(r^5) \to 0$ as $r \to 0$.
2. **Exact 3D Cylindrical Slab Kernel (`5.83 × 10⁻¹⁶` Quadrature Parity, `Lean Theorems 5–6`):**
   - Because Eöt-Wash 2020 operates at $s \ge 52\,\mu\mathrm{m} \approx 2.83\,\ell_c$, the Gaussian factor $\mathrm{erfc}(s/2\ell_c)$ suppresses the Ghost-Free anomaly by `91–92%` relative to Yukawa, leaving Eöt-Wash at **`0.021σ–0.028σ`** (`95% CL` reach limited to $\ell_c \ge 46.67\,\mu\mathrm{m}$).
   - Operating across a mid-ribbed crash-safe window at $s_{\min} = 8.0\,\mu\mathrm{m} = 0.43\,\ell_c$ ($98.9\%$ softened core) with 4-nuisance cleanroom etch self-calibration, `ICBT v2` detects $\ell_c = 18.05\text{--}18.79\,\mu\mathrm{m}$ at **`8.63σ–9.39σ` (`4.2 K` LHe)** and **`121.2σ–133.0σ` (`45 mK` JPA)**.
3. **Orthogonal Experimental Decoupling (`< 10⁻²²` Cross-Talk, `Lean Theorems 7–8`):**
   - Inside terrestrial labs (`Gate 1` & `Gate 2`), Earth's $9.81\,\mathrm{m/s^2}$ background field screens quadratic IR MOND deviations below $6.1 \times 10^{-23}$, isolating pure UV softening. Conversely, inside the `4.9 m` cislunar Earth–Sun saddle (`Gate 4`), meter-scale baselines suppress UV Gaussian softening completely while $|\mathbf{g}| < a_0$ unmasks pure IR horizon stiffness.

---

## One-Command Reproduction

```bash
# 1. Run Ghost-Free 3D Hankel-Bessel slab solver, quadrature check & 4-Gate orthogonality audit (~16s):
uv run src/audit_two_boundary_uv_ir_synthesis.py

# 2. Render 4-panel master synthesis figure:
uv run src/render_two_boundary_master_figure.py

# 3. Kernel-verify all 8 formal theorems in Lean 4.34.1 (0 sorryAx):
lean lean/TwoBoundaryVacuumTheorems.lean
```

---

## Repository Layout

| Path | Description |
| :--- | :--- |
| [`paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf`](paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf) | 4-page two-column technical synthesis manuscript (`.tex` source included). |
| [`src/audit_two_boundary_uv_ir_synthesis.py`](src/audit_two_boundary_uv_ir_synthesis.py) | Closed-form overflow-safe 3D Ghost-Free slab Green's function, machine-precision quadrature check, Eöt-Wash vs. `ICBT v2` profile-Fisher SNR solver, and 4-Gate decoupling audit. |
| [`src/render_two_boundary_master_figure.py`](src/render_two_boundary_master_figure.py) | Generates `figures/two_boundary_4gate_master_sheet.png`. |
| [`lean/TwoBoundaryVacuumTheorems.lean`](lean/TwoBoundaryVacuumTheorems.lean) | 8 kernel-checked Lean 4.34.1 theorems (`0 sorryAx`). |
| [`data/two_boundary_synthesis_results.json`](data/two_boundary_synthesis_results.json) | Verified numerical output archive. |

---

## Methods & AI-Assistance Disclosure

Analytical synthesis, adversarial field-theory break-testing, Python numerical solvers, and Lean 4 formal proof scripts were co-developed by Timothy E. Herbin (*Scuba Research Collective — ScubaRC*) using AI-assisted research tooling (Google DeepMind Antigravity) and deterministically verified by `numpy`/`scipy` quadrature and the Lean 4.34.1 proof kernel (`verify.yml` runs automatically on GitHub Actions).

---

## Citation (BibTeX)

```bibtex
@software{herbin_2026_25700331,
  author       = {Herbin, Timothy E.},
  title        = {{Two-Boundary Vacuum Gravity Across 27 Orders of Magnitude: Ghost-Free Sub-50 um Softening, Horizon-Scale Strain Stiffness, and a Four-Gate Experimental Elimination Map}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25700331},
  url          = {https://doi.org/10.5281/zenodo.25700331}
}
```
