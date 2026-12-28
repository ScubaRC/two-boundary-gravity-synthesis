# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "matplotlib>=3.8",
# ]
# ///
"""
Renders the 4-panel summary figure for the archived exploratory working note on
finite-slab nonlocal infinite-derivative gravity (IDG) erfc Green's functions and
cross-scale gravitational parameterizations:
  figures/two_boundary_4gate_master_sheet.png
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
DATA_FILE = REPO_ROOT / "data" / "two_boundary_synthesis_results.json"
FIG_DIR = REPO_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    res = json.loads(DATA_FILE.read_text())

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.1,
        "axes.titlesize": 10.1,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "legend.fontsize": 7.4,
        "figure.dpi": 240,
    })

    fig = plt.figure(figsize=(15.2, 10.6), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig, hspace=0.32, wspace=0.30, left=0.065, right=0.978, top=0.908, bottom=0.070
    )

    fig.suptitle(
        "Exploratory Working Note: Finite-Slab Nonlocal IDG Bounds (erfc Kernel) & Cross-Scale Regime Decoupling",
        fontsize=11.9,
        fontweight="bold",
        y=0.967,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.936,
        "Archived Note (DOI 10.5281/zenodo.25700331) · Geometric-Mean Ansatz ℓ_c = √(ℓ_P R_H / 2π) (β = 1/2) · Cassini–SPARC Pinch Disclosed",
        ha="center",
        fontsize=8.9,
        color="#475569",
    )

    # =========================================================================
    # PANEL (a): Length-vs-Acceleration Regime Diagram (r [m] vs |g_tot| [m/s^2])
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    lc_m = 18.42e-6
    a0_val = 1.086e-10

    ax_a.axvspan(1e-6, 2.0 * lc_m, color="#FEF3C7", alpha=0.55, label="Short-Range Nonlocal IDG Regime (r < 2ℓ_c ≈ 36.8 μm)")
    ax_a.axhspan(1e-13, a0_val, color="#DBEAFE", alpha=0.55, label="Low-Acceleration Regime (|g| < a₀ = cH₀/2π)")

    ax_a.axvline(lc_m, color="#D97706", ls="--", lw=1.8)
    ax_a.axhline(a0_val, color="#1D4ED8", ls="--", lw=1.8)

    ax_a.text(3.0e-5, 2.5e-7, "β = 1/2 Ansatz:\nℓ_c = √(ℓ_P R_H / 2π)\n= 18.05–18.79 μm", fontsize=7.5, fontweight="bold", color="#B45309")
    ax_a.text(2.0e2, 2.4e-10, "a₀ = cH₀/(2π) = (1.04–1.13)×10⁻¹⁰ m/s²", fontsize=7.5, fontweight="bold", color="#1E40AF")

    landmarks = [
        (1.2e-5, 9.81, "#DC2626", "*", 150, "Cryogenic Bilayer Torsion\n(s = 8–35 μm, pure short-range)", (2.5e-4, 1.2e-4)),
        (1.0e-1, 9.81, "#0F172A", "s", 66, "Tabletop G Metrology\n(CODATA / ⁸⁸Sr, 6–15 cm)", (2.5e0, 2.2e0)),
        (6.37e6, 9.81, "#059669", "D", 66, "EarthScope Normal Modes\n(|δG(t)/G₀| ≤ 2.75×10⁻¹⁷)", (2.5e9, 2.6)),
        (1.50e11, 5.93e-3, "#64748B", "o", 52, "Earth Orbit (1 AU)", (2.0e12, 3.5e-5)),
        (2.0, 4.6e-11, "#2563EB", "*", 150, "Cislunar Earth–Sun Null\n(258,809 km, 4.9 m pocket)", (2.5e2, 2.2e-12)),
        (3.0e20, 2.5e-11, "#7C3AED", "^", 82, "SPARC Disk & Gas Galaxies\n(Cassini–knee pinch noted)", (8.0e11, 2.2e-12)),
    ]
    for rx, gy, col, mk, sz, lbl, txt_xy in landmarks:
        ax_a.scatter([rx], [gy], color=col, marker=mk, s=sz, zorder=8, edgecolors="white", linewidths=0.7)
        ax_a.annotate(
            lbl,
            xy=(rx, gy),
            xytext=txt_xy,
            arrowprops=dict(arrowstyle="->", color=col, lw=1.0, alpha=0.85),
            fontsize=7.2,
            fontweight="bold",
            color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col, alpha=0.92, lw=0.8),
        )

    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(1e-6, 3e21)
    ax_a.set_ylim(1e-13, 1e2)
    ax_a.set_xlabel("Characteristic Interaction Scale  r  [meters]")
    ax_a.set_ylabel("Total Local Gravitational Field  |g_tot|  [m / s²]")
    ax_a.set_title("(a) Scale Separation Between Short-Range and Low-Acceleration Regimes")
    ax_a.grid(True, which="both", ls=":", alpha=0.38)
    ax_a.legend(loc="center left", bbox_to_anchor=(0.015, 0.34), fontsize=6.9, framealpha=0.95)

    # =========================================================================
    # PANEL (b): Radial Softening G_eff(r)/G_0 (Nonlocal IDG erf vs Local Yukawa)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    rad = res["radial_softening_curves"]
    r_um = np.array(rad["r_um"], dtype=float)
    g_yuk = np.array(rad["Geff_over_G0_yukawa_alpha_minus1"], dtype=float)
    g_gf = np.array(rad["Geff_over_G0_ghost_free_erf"], dtype=float)

    ax_b.axvspan(8.0, 35.0, color="#DCFCE7", alpha=0.60, label="ICBT v2 Active Bilayer Gap Window (s_min = 8.0 μm)")
    ax_b.axvspan(52.0, 300.0, color="#FEE2E2", alpha=0.45, label="Eöt-Wash 2020 Foil Gap Range (s ≥ 52 μm)")
    ax_b.axvspan(18.05, 18.79, color="#F59E0B", alpha=0.38, label="β = 1/2 Benchmark ℓ_c = 18.05–18.79 μm")

    ax_b.axhline(1.0, color="#64748B", ls=":", lw=1.4, label="Newtonian Inverse-Square Baseline (G_eff / G₀ = 1)")
    ax_b.plot(r_um, g_gf, color="#DC2626", lw=2.5, label="Nonlocal IDG exp(−ℓ_c²□): erf(r/2ℓ_c) Potential (Edholm et al. 2016)")
    ax_b.plot(r_um, g_yuk, color="#2563EB", ls="--", lw=2.0, label="Local 4th-Order Yukawa (α = −1, ∝ r², Spin-2 Ghost Pole)")

    ax_b.annotate(
        "At s = 52 μm (Eöt-Wash min gap):\nNonlocal IDG G_eff/G₀ = 0.963\n(91–92% attenuated vs Yukawa)",
        xy=(52.0, 0.963),
        xytext=(38.0, 0.54),
        arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.15),
        fontsize=7.3,
        fontweight="bold",
        color="#7F1D1D",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF2F2", edgecolor="#FCA5A5", alpha=0.95),
    )
    ax_b.annotate(
        "At s = 8.0 μm (ICBT v2):\nG_eff/G₀ = 0.011 (98.9% softened)\nCubic r³ core scaling",
        xy=(8.0, 0.011),
        xytext=(1.05, 0.34),
        arrowprops=dict(arrowstyle="->", color="#065F46", lw=1.15),
        fontsize=7.3,
        fontweight="bold",
        color="#064E3B",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#ECFDF5", edgecolor="#6EE7B7", alpha=0.95),
    )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.8, 250.0)
    ax_b.set_ylim(-0.04, 1.12)
    ax_b.set_xlabel("Source–Test Separation  r  [micrometers]")
    ax_b.set_ylabel("Effective Gravitational Coupling  G_eff(r) / G₀")
    ax_b.set_title("(b) Nonlocal IDG erf(r/2ℓ_c) Core Softening vs. Local Yukawa (ℓ_c = 18.42 μm)")
    ax_b.grid(True, which="both", ls=":", alpha=0.42)
    ax_b.legend(loc="lower right", fontsize=6.9, framealpha=0.95)

    # =========================================================================
    # PANEL (c): Finite-Slab erfc Green's Function Detection SNR vs l_c
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    gf_scan = res["ghost_free_idg_95CL_reach_um"]
    lc_arr = np.array(gf_scan["scan_lc_um"], dtype=float)
    snr_ew = np.maximum(np.array(gf_scan["eotwash_2020_SNR"], dtype=float), 1e-4)
    snr_4k = np.maximum(np.array(gf_scan["icbt_v2_4p2K_4nuis_SNR"], dtype=float), 1e-4)
    snr_45 = np.maximum(np.array(gf_scan["icbt_v2_45mK_4nuis_SNR"], dtype=float), 1e-4)

    ax_c.axvspan(18.05, 18.79, color="#F59E0B", alpha=0.35, label="β = 1/2 Benchmark ℓ_c = 18.05–18.79 μm")
    ax_c.axhline(1.96, color="#0F172A", ls=":", lw=1.5, label="95% CL Threshold (1.96σ)")
    ax_c.axhline(5.0, color="#059669", ls="--", lw=1.3, label="5σ Threshold")

    ax_c.plot(lc_arr, snr_45, color="#DC2626", lw=2.5, marker="o", ms=4.0,
              label="Projected ICBT v2 (45 mK, 10 dB JPA, 4-Nuisance): ℓ_c ≥ 5.55 μm")
    ax_c.plot(lc_arr, snr_4k, color="#2563EB", lw=2.2, marker="s", ms=3.8,
              label="Projected ICBT v2 (4.2 K LHe, 0 dB SQUID, 4-Nuisance): ℓ_c ≥ 10.71 μm")
    ax_c.plot(lc_arr, snr_ew, color="#64748B", lw=2.0, ls="-.", marker="^", ms=3.8,
              label="Eöt-Wash 2020 Finite-Slab Model (s ≥ 52 μm): ℓ_c ≥ 46.67 μm")

    ax_c.annotate(
        "Finite-Slab erfc Benchmark (ℓ_c ≈ 18.4 μm):\n• ICBT 45 mK (sim.): 121.2σ – 133.0σ\n• ICBT 4.2 K (sim.):  8.63σ – 9.39σ\n• Eöt-Wash (52 μm):  0.021σ – 0.028σ",
        xy=(18.42, 9.0),
        xytext=(3.1, 18.0),
        arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.2),
        fontsize=7.4,
        fontweight="bold",
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor="#94A3B8", alpha=0.96),
    )

    ax_c.set_xscale("log")
    ax_c.set_yscale("log")
    ax_c.set_xlim(2.5, 50.0)
    ax_c.set_ylim(1e-3, 900.0)
    ax_c.set_xlabel("Nonlocal IDG Length Scale  ℓ_c  [micrometers]")
    ax_c.set_ylabel("4-Nuisance Profile-Likelihood Significance [σ]")
    ax_c.set_title("(c) Finite-Slab erfc Green's Function Reach: 8 μm Bilayer vs. 52 μm Foil")
    ax_c.grid(True, which="both", ls=":", alpha=0.42)
    ax_c.legend(loc="lower right", fontsize=6.8, framealpha=0.95)

    # =========================================================================
    # PANEL (d): Scoping Summary & Standalone Technical Repository Routing
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axis("off")
    ax_d.set_title("(d) Scoping Erratum & Standalone Technical Repository Map", pad=8)

    col_labels = ["Regime / Calculation", "Key Prior Art", "Scoping Status & Standalone Repo"]
    table_rows = [
        [
            "Nonlocal IDG erf(r/2ℓ_c)\n& 3D erfc Slab Kernel",
            "Edholm et al. (2016)\nPerivolaropoulos (2017)",
            "3D cylindrical erfc slab kernel folded into\nScubaRC/iso-casimir-sub50um-twin",
        ],
        [
            "Buckingham-Π Scaling\nℓ(β) = ℓ_P^(1−β) R_H^β",
            "Beane (1997)\nHossenfelder (2006)",
            "β = 1/2 (18.4 μm) is a geometric-mean ansatz,\nNOT uniquely fixed by dimensional analysis",
        ],
        [
            "Cassini Q₂ vs. SPARC\nSpiral-Knee Pinch",
            "Hees et al. (2014)\nDesmond et al. (2024)",
            "Sharp α = 4 passes Q₂ & gas dwarfs (0.15 dex)\nbut underpredicts spiral knees by +37%",
        ],
        [
            "3D Cislunar Saddle PDE\n(258,809 km Null)",
            "Bekenstein & Magueijo '06\nMagueijo & Mozaffari '12",
            "Standalone 3D AQUAL/QUMOND templates in\nScubaRC/cislunar-saddle-sparc-forensics",
        ],
    ]
    tbl = ax_d.table(
        cellText=table_rows,
        colLabels=col_labels,
        cellLoc="left",
        loc="center",
        bbox=[0.0, 0.02, 1.0, 0.94],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.5)
    col_widths = [0.28, 0.27, 0.45]
    for (row_i, col_j), cell in tbl.get_celld().items():
        cell.set_width(col_widths[col_j])
        cell.set_edgecolor("#CBD5E1")
        if row_i == 0:
            cell.set_facecolor("#0F172A")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
            cell.set_height(0.16)
        else:
            cell.set_height(0.20)
            cell.set_facecolor("#F8FAFC" if row_i % 2 == 1 else "white")
            cell.get_text().set_color("#0F172A")
            if col_j == 0:
                cell.get_text().set_weight("bold")

    out_png = FIG_DIR / "two_boundary_4gate_master_sheet.png"
    fig.savefig(out_png, dpi=240)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
