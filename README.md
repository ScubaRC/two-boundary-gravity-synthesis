# Exploratory Note on Finite-Slab Nonlocal Infinite-Derivative Gravity Bounds and Cross-Scale Gravitational Parameterizations

> **Repository Status & Scoping Erratum (Archived Read-Only Working Note):**  
> This repository is preserved in **archived (read-only)** state on GitHub so that permanent Zenodo DOI [`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331) (Concept DOI [`10.5281/zenodo.25700330`](https://doi.org/10.5281/zenodo.25700330)) and its reproduction scripts continue to resolve cleanly. Readers should note three explicit scoping corrections relative to the initial `v1.0.0` draft:
> 1. **Buckingham-$\Pi$ Free Exponent (`lean/TwoBoundaryVacuumTheorems.lean`):** Four dimensional constants $(\hbar, c, G_0, H_0)$ across three SI base dimensions $[M, L, T]$ span a **one-parameter family** of length scales $\ell(\beta) = \ell_P^{1-\beta} R_H^\beta$ (with dimensionless factors such as $2\pi$ unfixed by dimensional analysis). Setting $\beta = 1/2$ ($\ell_c = \sqrt{\ell_P R_H / (2\pi)} \approx 18.05\text{--}18.79\,\mu\mathrm{m}$) is therefore a **geometric-mean vacuum-energy ansatz** (cf. Beane 1997; Hossenfelder 2006), *not* uniquely selected by dimensional analysis.
> 2. **Prior Art on Short-Range Nonlocal IDG Bounds & Standalone Apparatus Repo:** The static nonlocal infinite-derivative gravity (IDG) error-function potential $\Phi_{\mathrm{GF}}(r) = -(G_0 M / r)\,\mathrm{erf}(r / 2\ell_c)$ and point-mass short-range torsion-balance constraints ($\ell_c \lesssim 50\,\mu\mathrm{m}$, $M_* \gtrsim 0.004\,\mathrm{eV}$) were established by **Edholm, Koshelev & Mazumdar (2016, *Phys. Rev. D* 94, 104033)** and **Perivolaropoulos (2017, *Phys. Rev. D* 95, 084050)**. The specific numerical contribution of `src/audit_two_boundary_uv_ir_synthesis.py`—an overflow-safe closed-form **3D cylindrical `erfc` finite-slab Green's function** quantifying finite-gap attenuation for annular torsion gratings—has been folded directly into [`ScubaRC/iso-casimir-sub50um-twin`](https://github.com/ScubaRC/iso-casimir-sub50um-twin).
> 3. **Cassini $Q_2$ vs. SPARC Bulge-Spiral Pinch & Standalone Saddle Repo:** As shown by **Hees et al. (2014, *Phys. Rev. D* 89, 102002)** and **Desmond, Hees & Famaey (2024, *MNRAS* 530, 1781)**, gradual local MOND interpolations ($\alpha = 1$) violate Cassini Saturn radio-tracking quadrupole bounds ($Q_2$), whereas sharp Cassini-compatible local interpolations ($\alpha \ge 4$) underpredict SPARC bulge-spiral transition knees (`0.8–4.0 a₀`) by `+37%` despite fitting gas-dominated dwarfs (`0.15 dex`). Each empirical and modeling study—[`ScubaRC/iso-casimir-sub50um-twin`](https://github.com/ScubaRC/iso-casimir-sub50um-twin) and [`ScubaRC/cislunar-saddle-sparc-forensics`](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics)—is maintained as an independent, standalone technical repository without unified two-boundary program assumptions.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25700331.svg)](https://doi.org/10.5281/zenodo.25700331)
[![Verify Finite-Slab Nonlocal IDG Note & Auxiliary Checks](https://github.com/ScubaRC/two-boundary-gravity-synthesis/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/two-boundary-gravity-synthesis/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Archival Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331) (Concept DOI: [`10.5281/zenodo.25700330`](https://doi.org/10.5281/zenodo.25700330))  
**Working Note PDF:** [`paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf`](paper/Two_Boundary_Ghost_Free_Gravity_Synthesis_Preprint.pdf)

![Exploratory Finite-Slab Nonlocal IDG & Scoping Summary Sheet](figures/two_boundary_4gate_master_sheet.png)

---

## Technical Scope Preserved in This Working Note

1. **Overflow-Safe 3D Cylindrical `erfc` Finite-Slab Green's Function (`src/audit_two_boundary_uv_ir_synthesis.py`):**
   - Extends the point-mass nonlocal infinite-derivative gravity potential $\Phi_{\mathrm{GF}}(r) = -(G_0 M/r)\,\mathrm{erf}(r/2\ell_c)$ of Edholm, Koshelev & Mazumdar (2016) and Perivolaropoulos (2017) to finite-thickness annular gratings by evaluating the vertical $k_z$ Fourier integral analytically via `scipy.special.erfcx`, matching direct numerical quadrature to `5.83 × 10⁻¹⁶` relative error.
   - Quantifies why a `52 μm` minimum foil gap (Eöt-Wash 2020, Lee et al. *PRL* 124, 101101) attenuates Gaussian `erfc` softening by `91–92%` relative to Yukawa ($\alpha = -1$), yielding `95% CL` sensitivity down to $\ell_c \ge 46.67\,\mu\mathrm{m}$ (`0.021σ–0.028σ` at the $\beta = 1/2$ benchmark $\ell_c = 18.05\text{--}18.79\,\mu\mathrm{m}$), whereas an `8.0 μm` iso-Casimir bilayer geometry projects sensitivity down to $\ell_c \ge 10.71\,\mu\mathrm{m}$ at `4.2 K` and $\ell_c \ge 5.55\,\mu\mathrm{m}$ at `45 mK`.
2. **Scale Decoupling & Standalone Follow-Up Repositories:**
   - Short-range apparatus and `erfc` slab systematics: [`ScubaRC/iso-casimir-sub50um-twin`](https://github.com/ScubaRC/iso-casimir-sub50um-twin).
   - Gas-rich SPARC rotation-curve interpolation constraints (including the Cassini $Q_2$ vs. spiral-knee tension of Desmond, Hees & Famaey 2024) and 3D Earth–Sun saddle gradiometry templates: [`ScubaRC/cislunar-saddle-sparc-forensics`](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics).
   - Auxiliary exact-integer dimensional and polynomial checks (`lean/TwoBoundaryVacuumTheorems.lean`) are verified in CI with `lean -DwarningAsError=true` and `#print axioms`.

---

## One-Command Reproduction

```bash
uv run src/audit_two_boundary_uv_ir_synthesis.py
uv run src/render_two_boundary_master_figure.py
lean -DwarningAsError=true lean/TwoBoundaryVacuumTheorems.lean
```

---

## Citation (BibTeX)

```bibtex
@misc{herbin_2026_25700331,
  author       = {Herbin, Timothy E.},
  title        = {{Exploratory Note on Finite-Slab Nonlocal Infinite-Derivative Gravity Bounds and Cross-Scale Gravitational Parameterizations}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25700331},
  url          = {https://doi.org/10.5281/zenodo.25700331}
}
```
