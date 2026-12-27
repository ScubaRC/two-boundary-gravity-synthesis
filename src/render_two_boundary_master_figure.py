# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "matplotlib>=3.8",
# ]
# ///
"""
Renders the 4-Panel Capstone Master Figure unifying the ScubaRC 4-Gate Gravity Program
under the Ghost-Free Two-Boundary Vacuum-Dielectric Framework:
  figures/two_boundary_4gate_master_sheet.png
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = REPO_ROOT / "data" / "two_boundary_synthesis_results.json"
FIG_DIR = REPO_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    res = json.loads(DATA_FILE.read_text())

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 7.6,
        "figure.dpi": 240,
    })

    fig = plt.figure(figsize=(15.2, 10.6), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig, hspace=0.32, wspace=0.30, left=0.065, right=0.978, top=0.912, bottom=0.070
    )

    fig.suptitle(
        "Two-Boundary Vacuum-Dielectric Synthesis Across 27 Orders of Magnitude: Ghost-Free UV Softening (18.4 μm) & Horizon IR Stiffness (cH₀/2π)",
        fontsize=12.1,
        fontweight="bold",
        y=0.967,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.938,
        "ScubaRC 4-Gate Elimination Architecture · 38 Kernel-Checked Lean 4.34.1 Theorems (0 sorryAx) · Exact 3D Hankel–Bessel & Multigrid Saddle Solvers",
        ha="center",
        fontsize=9.1,
        color="#475569",
    )

    # =========================================================================
    # PANEL (a): 27-Order-of-Magnitude 2x2 Phase Diagram (r [m] vs |g_tot| [m/s^2])
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    lc_m = 18.42e-6
    a0_val = 1.086e-10

    # Shaded UV and IR regimes
    ax_a.axvspan(1e-6, 2.0 * lc_m, color="#FEF3C7", alpha=0.55, label="UV Softening Regime (r < 2ℓ_c ≈ 36.8 μm)")
    ax_a.axhspan(1e-13, a0_val, color="#DBEAFE", alpha=0.55, label="IR Horizon-Stiffness Regime (|g| < a₀ = cH₀/2π)")

    ax_a.axvline(lc_m, color="#D97706", ls="--", lw=1.8)
    ax_a.axhline(a0_val, color="#1D4ED8", ls="--", lw=1.8)

    ax_a.text(3.0e-5, 2.5e-7, "ℓ_c = √(ℓ_P R_H / 2π)\n= 18.05–18.79 μm", fontsize=7.6, fontweight="bold", color="#B45309")
    ax_a.text(2.0e2, 2.4e-10, "a₀ = cH₀/(2π) = (1.04–1.13)×10⁻¹⁰ m/s²", fontsize=7.6, fontweight="bold", color="#1E40AF")

    # Plot the 4 Gates + Solar System + SPARC Galaxies with non-overlapping callouts
    landmarks = [
        (1.2e-5, 9.81, "#DC2626", "*", 155, "Gate 2: ICBT v2 Chip\n(8–35 μm, pure UV)", (2.5e-4, 1.2e-4)),
        (1.0e-1, 9.81, "#0F172A", "s", 68, "Gate 1: CODATA Big-G &\n⁸⁸Sr MAGIA-4f (6–15 cm)", (2.5e0, 2.2e0)),
        (6.37e6, 9.81, "#059669", "D", 68, "Gate 3: EarthScope ₀S₀\n(|δG(t)/G₀| ≤ 2.75×10⁻¹⁷)", (2.5e9, 2.6)),
        (1.50e11, 5.93e-3, "#64748B", "o", 52, "Earth Orbit (1 AU)", (2.0e12, 3.5e-5)),
        (2.0, 4.6e-11, "#2563EB", "*", 155, "Gate 4a: Cislunar Saddle\n(258,809 km, 4.9 m pocket)", (2.5e2, 2.2e-12)),
        (3.0e20, 2.5e-11, "#7C3AED", "^", 85, "Gate 4b: 149 SPARC Galaxies\n(2,700 radii + 286 HI gas)", (8.0e11, 2.2e-12)),
    ]
    for rx, gy, col, mk, sz, lbl, txt_xy in landmarks:
        ax_a.scatter([rx], [gy], color=col, marker=mk, s=sz, zorder=8, edgecolors="white", linewidths=0.7)
        ax_a.annotate(
            lbl,
            xy=(rx, gy),
            xytext=txt_xy,
            arrowprops=dict(arrowstyle="->", color=col, lw=1.0, alpha=0.85),
            fontsize=7.3,
            fontweight="bold",
            color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col, alpha=0.92, lw=0.8),
        )

    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(1e-6, 3e21)
    ax_a.set_ylim(1e-13, 1e2)
    ax_a.set_xlabel("Characteristic Interaction Scale  r  [meters]  (27 Orders of Magnitude)")
    ax_a.set_ylabel("Total Local Gravitational Field  |g_tot|  [m / s²]")
    ax_a.set_title("(a) Orthogonal 4-Gate Phase Map & UV–IR Branch Decoupling (Lean Thms 7–8)")
    ax_a.grid(True, which="both", ls=":", alpha=0.38)
    ax_a.legend(loc="center left", bbox_to_anchor=(0.015, 0.34), fontsize=7.0, framealpha=0.95)

    # =========================================================================
    # PANEL (b): Radial Softening G_eff(r)/G_0 (Ghost-Free erf vs Local Yukawa)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    rad = res["radial_softening_curves"]
    r_um = np.array(rad["r_um"], dtype=float)
    g_yuk = np.array(rad["Geff_over_G0_yukawa_alpha_minus1"], dtype=float)
    g_gf = np.array(rad["Geff_over_G0_ghost_free_erf"], dtype=float)

    ax_b.axvspan(8.0, 35.0, color="#DCFCE7", alpha=0.60, label="ICBT v2 Active Bilayer Gap Window (s_min = 8.0 μm)")
    ax_b.axvspan(52.0, 300.0, color="#FEE2E2", alpha=0.45, label="Eöt-Wash 2020 Operating Range (s ≥ 52 μm: Blind to Ghost-Free!)")
    ax_b.axvspan(18.05, 18.79, color="#F59E0B", alpha=0.38, label="Zero-Param Prediction ℓ_c = 18.05–18.79 μm")

    ax_b.axhline(1.0, color="#64748B", ls=":", lw=1.4, label="Newtonian Constant Gravity (G_eff / G₀ = 1)")
    ax_b.plot(r_um, g_gf, color="#DC2626", lw=2.5, label="Ghost-Free Non-Local exp(−ℓ_c²□): erf(r/2ℓ_c) Core (0 Ghosts, ∝ r³)")
    ax_b.plot(r_um, g_yuk, color="#2563EB", ls="--", lw=2.0, label="Local 4th-Order Yukawa (α = −1, ∝ r², Spin-2 Ghost Residue −1)")

    ax_b.annotate(
        "At s = 52 μm (Eöt-Wash min gap):\nGhost-Free G_eff/G₀ = 0.963\n(92% suppressed vs Yukawa!)",
        xy=(52.0, 0.963),
        xytext=(38.0, 0.54),
        arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.15),
        fontsize=7.4,
        fontweight="bold",
        color="#7F1D1D",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF2F2", edgecolor="#FCA5A5", alpha=0.95),
    )
    ax_b.annotate(
        "At s = 8.0 μm (ICBT v2):\nG_eff/G₀ = 0.011 (98.9% softened!)\nNonsingular r → 0 core (Lean Thm 4)",
        xy=(8.0, 0.011),
        xytext=(1.05, 0.34),
        arrowprops=dict(arrowstyle="->", color="#065F46", lw=1.15),
        fontsize=7.4,
        fontweight="bold",
        color="#064E3B",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#ECFDF5", edgecolor="#6EE7B7", alpha=0.95),
    )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.8, 250.0)
    ax_b.set_ylim(-0.04, 1.12)
    ax_b.set_xlabel("Source–Test Separation  r  [micrometers]")
    ax_b.set_ylabel("Effective Gravitational Coupling  G_eff(r) / G₀")
    ax_b.set_title("(b) Ghost-Free Infinite-Derivative Core Softening vs. Local Yukawa (ℓ_c = 18.42 μm)")
    ax_b.grid(True, which="both", ls=":", alpha=0.42)
    ax_b.legend(loc="lower right", fontsize=7.0, framealpha=0.95)

    # =========================================================================
    # PANEL (c): Direct Ghost-Free IDG Detection SNR vs Bending Scale l_c
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    gf_scan = res["ghost_free_idg_95CL_reach_um"]
    lc_arr = np.array(gf_scan["scan_lc_um"], dtype=float)
    snr_ew = np.maximum(np.array(gf_scan["eotwash_2020_SNR"], dtype=float), 1e-4)
    snr_4k = np.maximum(np.array(gf_scan["icbt_v2_4p2K_4nuis_SNR"], dtype=float), 1e-4)
    snr_45 = np.maximum(np.array(gf_scan["icbt_v2_45mK_4nuis_SNR"], dtype=float), 1e-4)

    ax_c.axvspan(18.05, 18.79, color="#F59E0B", alpha=0.35, label="Predicted ℓ_c = 18.05–18.79 μm (SH0ES–Planck)")
    ax_c.axhline(1.96, color="#0F172A", ls=":", lw=1.5, label="95% CL Detection Threshold (1.96σ)")
    ax_c.axhline(5.0, color="#059669", ls="--", lw=1.3, label="5σ Discovery Threshold")

    ax_c.plot(lc_arr, snr_45, color="#DC2626", lw=2.5, marker="o", ms=4.0,
              label="ICBT v2 (45 mK, 10 dB JPA, 4-Nuisance Etch-Calibrated): ℓ_c ≥ 5.55 μm")
    ax_c.plot(lc_arr, snr_4k, color="#2563EB", lw=2.2, marker="s", ms=3.8,
              label="ICBT v2 (4.2 K LHe, 0 dB SQUID, 4-Nuisance Etch-Calibrated): ℓ_c ≥ 10.71 μm")
    ax_c.plot(lc_arr, snr_ew, color="#64748B", lw=2.0, ls="-.", marker="^", ms=3.8,
              label="Eöt-Wash 2020 Torsion Balance (s ≥ 52 μm): ℓ_c ≥ 46.67 μm")

    ax_c.annotate(
        "At ℓ_c = 18.05–18.79 μm:\n• ICBT 45 mK: 121.2σ – 133.0σ\n• ICBT 4.2 K:  8.63σ – 9.39σ\n• Eöt-Wash:   0.021σ – 0.028σ (Blind!)",
        xy=(18.42, 9.0),
        xytext=(3.1, 18.0),
        arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.2),
        fontsize=7.5,
        fontweight="bold",
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor="#94A3B8", alpha=0.96),
    )

    ax_c.set_xscale("log")
    ax_c.set_yscale("log")
    ax_c.set_xlim(2.5, 50.0)
    ax_c.set_ylim(1e-3, 900.0)
    ax_c.set_xlabel("Ghost-Free Non-Local UV Bending Length  ℓ_c  [micrometers]")
    ax_c.set_ylabel("4-Nuisance Profile-Likelihood Detection Significance [σ]")
    ax_c.set_title("(c) Ghost-Free exp(−ℓ_c²□) Detection Reach: ICBT v2 vs. Eöt-Wash 2020 (Lean Thm 6)")
    ax_c.grid(True, which="both", ls=":", alpha=0.42)
    ax_c.legend(loc="lower right", fontsize=6.9, framealpha=0.95)

    # =========================================================================
    # PANEL (d): Unified 4-Gate ScubaRC Gravity Program Quantitative Scoreboard
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    gates = [
        "Gate 1: Tabletop Big-G\n(⁸⁸Sr MAGIA-4f)",
        "Gate 2: UV 18.4 μm Chip\n(ICBT v2 Bilayer)",
        "Gate 3: Planetary G(t)\n(EarthScope ₀S₀)",
        "Gate 4: IR Saddle/SPARC\n(258,809 km Flyby)",
    ]
    # Plot decisive leverage / SNR metrics on log scale:
    # Gate 1: 550 ppm CODATA scatter / 2.12 ppm asymptotic precision = 259x leverage (83x near-term)
    # Gate 2: Ghost-Free 18.4 um SNR: 9.0 sigma (4.2K) to 127.1 sigma (45mK)
    # Gate 3: 20.2x tighter |h_0| than PRL 116, 031102 (145.5x lower ASD than Weiss & Block 1965)
    # Gate 4: 11,540 (QUMOND) to 14,540 (AQUAL) single-pass gradiometer SNR
    conservative_vals = [83.0, 9.0, 20.2, 11540.0]
    full_vals = [259.4, 127.1, 145.5, 14540.0]
    y_pos = np.arange(len(gates))

    bars_full = ax_d.barh(y_pos - 0.17, full_vals, height=0.32, color="#2563EB", alpha=0.88,
                          label="Full / Stage-2 Capability (18 dB Sr / 45 mK JPA / vs. 1965 / AQUAL)")
    bars_cons = ax_d.barh(y_pos + 0.17, conservative_vals, height=0.32, color="#059669", alpha=0.88,
                          label="Baseline / Conservative Tier (6 dB Sr / 4.2 K LHe / vs. PRL 2016 / QUMOND)")

    annotations = [
        ("259× (2.12 ppm)", "83× (6.63 ppm)"),
        ("127σ @ 45 mK", "9.0σ @ 4.2 K"),
        ("145.5× vs 1965", "20.2× vs PRL '16"),
        ("SNR 14,540 (AQUAL)", "SNR 11,540 (QUMOND)"),
    ]
    for idx, (txt_f, txt_c) in enumerate(annotations):
        ax_d.text(full_vals[idx] * 1.15, y_pos[idx] - 0.17, txt_f, va="center", fontsize=7.6, fontweight="bold", color="#1E3A8A")
        ax_d.text(conservative_vals[idx] * 1.15, y_pos[idx] + 0.17, txt_c, va="center", fontsize=7.6, fontweight="bold", color="#065F46")

    ax_d.set_xscale("log")
    ax_d.set_xlim(1.0, 6.0e5)
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(gates, fontsize=8.0, fontweight="bold")
    ax_d.set_ylim(3.60, -0.92)
    ax_d.set_xlabel("Decisive Experimental SNR or Sensitivity Gain Factor [Dimensionless]")
    ax_d.set_title("(d) ScubaRC 4-Gate Quantitative Leverage & Formal Verification (38 Lean Thms)")
    ax_d.grid(True, axis="x", which="both", ls=":", alpha=0.42)
    ax_d.legend(loc="upper right", fontsize=6.9, framealpha=0.95)

    out_png = FIG_DIR / "two_boundary_4gate_master_sheet.png"
    fig.savefig(out_png, dpi=240)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
