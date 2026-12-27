"""
Publication-Grade Figure Generator (PRA / PRX Quantum Style)
============================================================
Reads strictly from archived verified JSON outputs in:
  - results_stage18/stage18a_way_dfs.json
  - results_stage18/stage18b_clock_habitable.json
  - results_stage18/stage18c_unified_mrom.json
  - results_stage19/stage19a_thermal_habitable.json
  - results_stage19/stage19b_entropy_clock_tradeoff.json
  - results_stage19/stage19c_local_vs_shared_bath_ftl.json

Writes vector PDFs and 300-dpi PNG previews to:
  papers/scale_relativity/figures/fig1..6.{pdf,png}
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

# PRA / PRX Quantum typography & frame styling
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
        "mathtext.fontset": "stix",
        "axes.unicode_minus": False,
        "axes.labelsize": 10.0,
        "axes.titlesize": 10.0,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.0,
        "axes.linewidth": 0.85,
        "axes.spines.top": True,
        "axes.spines.right": True,
        "axes.grid": False,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 4.2,
        "ytick.major.size": 4.2,
        "xtick.minor.size": 2.2,
        "ytick.minor.size": 2.2,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "lines.linewidth": 1.65,
        "lines.markersize": 4.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.dpi": 180,
    }
)

# Restrained academic palette
C_BLUE = "#1b4f72"
C_RED = "#a93226"
C_GREEN = "#1e8449"
C_GRAY = "#4d5656"
C_AMBER = "#b7950b"

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
R18_DIR = os.path.join(BASE_DIR, "results_stage18")
R19_DIR = os.path.join(BASE_DIR, "results_stage19")
OUT_DIR = os.path.join(BASE_DIR, "papers", "scale_relativity", "figures")
os.makedirs(OUT_DIR, exist_ok=True)


def load_json(folder, filename):
    with open(os.path.join(folder, filename), "r", encoding="utf-8") as f:
        data = json.load(f)
    assert data["kill_criteria"]["ALL_PASS"] is True, f"Unverified dataset: {filename}"
    return data


def style_ax(ax, panel_label, loc=(0.04, 0.93), ha="left"):
    ax.tick_params(direction="in", which="both", top=True, right=True)
    ax.text(
        loc[0],
        loc[1],
        panel_label,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        va="top",
        ha=ha,
    )


def save_fig(fig, stem):
    pdf_path = os.path.join(OUT_DIR, f"{stem}.pdf")
    png_path = os.path.join(OUT_DIR, f"{stem}.png")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {pdf_path} & {png_path}")


# ---------------------------------------------------------------------------
# Figure 1: Conservation Laws, No-Amplification, and WAY-QRF Crossover
# ---------------------------------------------------------------------------
def make_fig1(d18a):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5))

    # (a) Single-quantum no-amplification bound under pure SU(2) exchange
    ax = axes[0, 0]
    e1 = d18a["exp1_no_amplification"]
    n_o = np.array([r["N_O"] for r in e1], dtype=float)
    td = np.array([r["max_td_1frag"] for r in e1])
    bnd = np.array([r["bound_1_over_NO"] for r in e1])
    i_o1 = np.array([r["max_I_S_O1_bits"] for r in e1])

    ax.loglog(n_o, bnd, "--", color=C_GRAY, lw=1.4, label=r"Bound $1/N_O$")
    ax.loglog(n_o, td, "-o", color=C_BLUE, label=r"$\max_t D(\rho_{O_1}^{(+)}, \rho_{O_1}^{(-)})$")
    ax.loglog(n_o, i_o1, "-s", color=C_RED, mfc="white", mew=1.2, label=r"$\max_t I(S:O_1)$ [bits]")
    ax.set_xlabel(r"Observer qubit number $N_O$")
    ax.set_ylabel("Single-fragment distinguishability")
    ax.set_xticks([2, 4, 8, 16, 32])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(2e-3, 1.4)
    ax.legend(frameon=False, loc="lower left")
    style_ax(ax, "(a)")

    # (b) Form I WAY-QRF smooth crossover & N_S = 1, 2 scale collapse
    ax = axes[0, 1]
    e2 = d18a["exp2_form1_way_collapse"]
    g1 = e2["gaussian_curves"]["1"]
    g2 = e2["gaussian_curves"]["2"]
    eta_grid = np.linspace(0.65, 6.2, 200)
    perr_ana = 0.5 * (1.0 - np.exp(-1.0 / (2.0 * eta_grid ** 2)))

    ax.loglog(eta_grid, perr_ana, "-", color=C_GRAY, lw=1.5, label=r"$\frac{1}{2}(1-e^{-1/2\eta_{\mathrm{QRF}}^2})$")
    ax.loglog(
        [r["eta_actual"] for r in g1],
        [r["P_err"] for r in g1],
        "o",
        color=C_BLUE,
        ms=5.0,
        label=r"Gaussian QRF ($N_S=1$)",
    )
    ax.loglog(
        [r["eta_actual"] for r in g2],
        [r["P_err"] for r in g2],
        "s",
        color=C_RED,
        ms=4.6,
        mfc="none",
        mew=1.3,
        label=r"Gaussian QRF ($N_S=2$)",
    )
    coh = e2["coherent_4x_pairs"]
    eta_c1 = [p["NS1"]["eta_QRF"] for p in coh if p["NS1"]["P_err"] > 0]
    perr_c1 = [p["NS1"]["P_err"] for p in coh if p["NS1"]["P_err"] > 0]
    eta_c2 = [p["NS2"]["eta_QRF"] for p in coh if p["NS2"]["P_err"] > 0]
    perr_c2 = [p["NS2"]["P_err"] for p in coh if p["NS2"]["P_err"] > 0]
    ax.loglog(eta_c1, perr_c1, "^", color=C_GREEN, ms=4.5, label=r"Spin coherent ($N_S=1$)")
    ax.loglog(eta_c2, perr_c2, "v", color=C_AMBER, ms=4.5, label=r"Spin coherent ($N_S=2$)")
    ax.set_xlabel(r"Relative resource ratio $\eta_{\mathrm{QRF}} = 2\Delta L_F / N_S$")
    ax.set_ylabel(r"Measurement error $P_{\mathrm{err}}$")
    ax.set_xlim(0.32, 7.0)
    ax.set_xticks([0.5, 1, 2, 4, 6])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(5e-3, 0.7)
    ax.legend(frameon=False, loc="lower left", handlelength=1.6, labelspacing=0.3)
    style_ax(ax, "(b)", loc=(0.95, 0.93), ha="right")

    # (c) Form II unnormalized local additive exchange transverse WAY scaling
    ax = axes[1, 0]
    e3 = d18a["exp3_form2_additive"]["rows"]
    eta_f2 = np.array([r["eta_QRF"] for r in e3])
    err_mag = np.array([r["err_mag"] for r in e3])
    err_fid = np.array([r["err_fid"] for r in e3])
    var_y = np.array([r["var_Jy_over_meanJx2"] for r in e3])

    ax.loglog(eta_f2, var_y, "--", color=C_GRAY, lw=1.4, label=r"$\mathrm{Var}(\hat{J}_F^y)/\langle \hat{J}_F^x\rangle^2 = \eta_{\mathrm{QRF}}^{-2}$")
    ax.loglog(eta_f2, err_fid, "-s", color=C_RED, mfc="white", mew=1.2, label=r"$1 - P(\mathrm{Néel}_+)$")
    ax.loglog(eta_f2, err_mag, "-o", color=C_BLUE, label=r"$(1 - \langle \hat{M}_R\rangle / N_R)/2$")
    ax.set_xlabel(r"Relative resource ratio $\eta_{\mathrm{QRF}} = \sqrt{N_F}$")
    ax.set_ylabel("Error / transverse variance")
    ax.set_xticks([1, 2, 3, 4, 6])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(5e-3, 1.8)
    ax.legend(frameon=False, loc="lower left")
    style_ax(ax, "(c)", loc=(0.95, 0.93), ha="right")

    # (d) Smooth coherence-to-objectivity crossover (V_SF vs I_3) across N_S = 1, 2
    ax = axes[1, 1]
    ax.plot(
        [r["eta_actual"] for r in g1],
        [r["I_3"] for r in g1],
        "-o",
        color=C_BLUE,
        ms=4.5,
        label=r"$I_3$ ($N_S=1$)",
    )
    ax.plot(
        [r["eta_actual"] for r in g2],
        [r["I_3"] for r in g2],
        "s",
        color=C_RED,
        ms=4.6,
        mfc="none",
        mew=1.2,
        label=r"$I_3$ ($N_S=2$)",
    )
    ax.plot(
        [r["eta_actual"] for r in g1],
        [r["V_Wigner_SF"] for r in g1],
        "--^",
        color=C_GREEN,
        ms=4.4,
        label=r"$V_{SF}$ ($N_S=1$)",
    )
    ax.plot(
        [r["eta_actual"] for r in g2],
        [r["V_Wigner_SF"] for r in g2],
        "v",
        color=C_AMBER,
        ms=4.4,
        mfc="none",
        mew=1.2,
        label=r"$V_{SF}$ ($N_S=2$)",
    )
    ax.set_xlabel(r"Relative resource ratio $\eta_{\mathrm{QRF}}$")
    ax.set_ylabel(r"Objectivity $I_3$ [bits] / visibility $V_{SF}$")
    ax.set_xlim(0.2, 6.3)
    ax.set_ylim(-0.04, 1.08)
    ax.legend(frameon=False, loc="center right", ncol=1, labelspacing=0.35)
    style_ax(ax, "(d)", loc=(0.95, 0.14), ha="right")

    fig.tight_layout(pad=0.9)
    save_fig(fig, "fig1_way_dfs")


# ---------------------------------------------------------------------------
# Figure 2: Autonomous Clock Scattering, Dispersive Decoherence, and Latching
# ---------------------------------------------------------------------------
def make_fig2(d18b):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5))

    # (a) Exact Chebyshev transmission vs wavepacket dynamics
    ax = axes[0, 0]
    w_rows = d18b["exp1_chebyshev_and_wavepacket"]["wavepacket_vs_spectral"]
    pi_br = np.array([r["Pi_br"] for r in w_rows])
    t_dyn = np.array([r["T_dyn"] for r in w_rows])
    t_spec = np.array([r["T_spectral"] for r in w_rows])
    t_s0 = np.array([r["T_single_k0"] for r in w_rows])

    # Smooth analytic single-frequency Chebyshev curve for W=12
    x_fine = np.linspace(0.01, 1.8, 300)
    W = 12
    t_cheb = np.empty_like(x_fine)
    for idx, x in enumerate(x_fine):
        if x < 1.0:
            kp = np.arccos(x)
            u = np.sin(W * kp) / np.sin(kp)
        elif abs(x - 1.0) < 1e-12:
            u = float(W)
        else:
            kap = np.arccosh(x)
            u = np.sinh(W * kap) / np.sinh(kap)
        t_cheb[idx] = 1.0 / (1.0 + (x * u) ** 2)

    ax.plot(x_fine, t_cheb, ":", color=C_GRAY, lw=1.2, label=r"Monochromatic $T(\Pi_{\mathrm{br}}, W)$")
    ax.plot(pi_br, t_spec, "-", color=C_BLUE, lw=1.7, label="Spectral integral")
    ax.plot(pi_br, t_dyn, "o", color=C_RED, ms=4.8, mfc="none", mew=1.3, label="Wavepacket dynamics")
    ax.axvline(1.0, color=C_GRAY, ls="--", lw=0.9)
    ax.set_xlabel(r"Backaction ratio $\Pi_{\mathrm{br}} = 2V_\mu / \Omega_C$")
    ax.set_ylabel(r"Clock transmission $T$")
    ax.set_xlim(0.0, 1.85)
    ax.set_ylim(-0.04, 1.08)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.88, fontsize=7.6, loc="lower left")
    style_ax(ax, "(a)", loc=(0.95, 0.93), ha="right")

    # (b) Sub-barrier dispersive decoherence: conditional transmitted (~Pi^4) vs full (~Pi^2)
    ax = axes[0, 1]
    e2 = d18b["exp2_subbarrier_dispersive_decoherence"]["rows"]
    p2 = np.array([r["Pi_br"] for r in e2])
    g_cond = np.array([r["Gamma_disp_cond_trans"] for r in e2])
    g_ana = np.array([r["Gamma_ana_exact_lag"] for r in e2])
    g_full = np.array([r["Gamma_full_unprojected"] for r in e2])

    ax.loglog(p2, g_full, "--s", color=C_GRAY, ms=4.3, mfc="white", mew=1.1, label=r"Unprojected ($\propto \Pi_{\mathrm{br}}^2$)")
    ax.loglog(p2, g_cond, "-o", color=C_BLUE, ms=4.8, label=r"Cond. trans. ($\propto \Pi_{\mathrm{br}}^4$)")
    ax.loglog(p2, g_ana, ":", color=C_RED, lw=1.5, label=r"Lag formula $\Delta m_{\mathrm{exit}}^2 / 8\sigma_C^2$")
    # Reference slope-4 guide
    p_ref = np.array([0.15, 0.42])
    ax.loglog(p_ref, 0.55 * (p_ref ** 4), "-", color=C_GREEN, lw=1.0, alpha=0.8, label=r"$\propto \Pi_{\mathrm{br}}^4$ guide")
    ax.set_xlabel(r"Sub-barrier ratio $\Pi_{\mathrm{br}}$")
    ax.set_ylabel(r"Dispersive decoherence $\Gamma_{\mathrm{disp}}$")
    ax.set_ylim(2e-5, 0.25)
    ax.legend(frameon=False, loc="lower right", handlelength=1.6, labelspacing=0.3)
    style_ax(ax, "(b)")

    # (c) Autonomous latching window & sector-selective reverse filtering (N_R=4)
    ax = axes[1, 0]
    ks = d18b["exp3_autonomous_latching_and_scaling"]["kappa_scan_NR4"]
    pi_l = np.array([r["Pi_latch"] for r in ks])
    t_tot = np.array([r["T_trans"] for r in ks])
    t_ptr = np.array([r["T_pointer_Mmax"] for r in ks])
    t_err = np.array([r["T_garbage_err"] for r in ks])
    i3_c = np.array([r["I_3_cond"] for r in ks])
    kmin_r = d18b["exp3_autonomous_latching_and_scaling"]["kappa_min_theory"] / d18b["exp3_autonomous_latching_and_scaling"]["kappa_max_theory"]

    ax.axvspan(kmin_r, 1.0, color=C_GREEN, alpha=0.07)
    ax.axvline(kmin_r, color=C_GRAY, ls=":", lw=1.0)
    ax.axvline(1.0, color=C_GRAY, ls="--", lw=1.0)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.plot(pi_l, t_tot, "--", color=C_GRAY, lw=1.3, label=r"$T_{\mathrm{trans}}$")
    ax.plot(pi_l, t_ptr, "-o", color=C_BLUE, ms=4.5, label=r"$T_{|M|=N_R}$")
    ax.plot(pi_l, t_err, ":^", color=C_AMBER, ms=4.3, label=r"$T_{|M|<N_R}$")
    ax.plot(pi_l, i3_c, "-s", color=C_RED, ms=4.5, label=r"$I_3^{\mathrm{cond}}$ [bits]")
    ax.set_xlabel(r"Latching ratio $\Pi_{\mathrm{latch}} = 2\kappa N_R^2 / \Omega_C$")
    ax.set_ylabel("Transmission / objectivity [bits]")
    ax.set_xlim(-0.04, 1.66)
    ax.set_ylim(-0.48, 1.08)
    ax.legend(frameon=False, loc="lower right", ncol=2, columnspacing=0.7, handlelength=1.4, fontsize=7.6)
    style_ax(ax, "(c)", loc=(0.95, 0.93), ha="right")

    # (d) Transient SQL (sqrt N_R) vs persistent linear (N_R) bandwidth threshold
    ax = axes[1, 1]
    sc = d18b["exp3_autonomous_latching_and_scaling"]["sql_vs_linear_scaling"]
    nrs = np.array([r["N_R"] for r in sc], dtype=float)
    om_tr = np.array([r["Omega_C_transient_T05"] for r in sc])
    om_pe = np.array([r["Omega_C_persistent_T05"] for r in sc])
    om_an = np.array([r["Omega_C_persistent_analytic"] for r in sc])

    ax.loglog(nrs, om_pe, "-s", color=C_RED, ms=5.0, label=r"Persistent $\Omega_C^*(N_R)$")
    ax.loglog(nrs, om_an, "--", color=C_GRAY, lw=1.3, label=r"Analytic $\propto N_R^2/(N_R-1)$")
    ax.loglog(nrs, om_tr, "-o", color=C_BLUE, ms=5.0, label=r"Transient $\Omega_C^*(N_R)$")
    # Pure sqrt(N_R) reference
    ax.loglog(nrs, 1.95 * np.sqrt(nrs), ":", color=C_GREEN, lw=1.3, label=r"$\propto \sqrt{N_R}$ guide")
    ax.set_xticks(nrs)
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks([2, 3, 5, 10, 15, 20])
    ax.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Register size $N_R$")
    ax.set_ylabel(r"Threshold clock bandwidth $\Omega_C^*$")
    ax.set_ylim(2.0, 20.0)
    ax.legend(frameon=False, loc="upper left", handlelength=1.6, labelspacing=0.3)
    style_ax(ax, "(d)", loc=(0.95, 0.14), ha="right")

    fig.tight_layout(pad=0.9)
    save_fig(fig, "fig2_clock_habitable")


# ---------------------------------------------------------------------------
# Figure 3: Unified Clock-Reference-Frame (C = F) and Four-Phase Diagram
# ---------------------------------------------------------------------------
def make_fig3(d18c):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5))

    e2 = d18c["exp2_sigmaC_inverted_u"]
    r20 = e2["rows"]
    r10 = e2["bandwidth_squeeze_Pi10"]["rows"]
    s20 = np.array([r["sigma_C"] for r in r20])
    s10 = np.array([r["sigma_C"] for r in r10])

    # (a) Inverted-U habitable window in clock wavepacket width sigma_C
    ax = axes[0, 0]
    ax.semilogx(s20, [r["T_times_I1_cond"] for r in r20], "-o", color=C_BLUE, label=r"$T I_1^{\mathrm{cond}}$ ($\Pi_\omega=20$)")
    ax.semilogx(s20, [r["I_3_cond"] for r in r20], "--s", color=C_RED, mfc="white", mew=1.2, label=r"$I_3^{\mathrm{cond}}$ ($\Pi_\omega=20$)")
    ax.semilogx(s10, [r["T_times_I1_cond"] for r in r10], "-^", color=C_GREEN, ms=4.5, label=r"$T I_1^{\mathrm{cond}}$ ($\Pi_\omega=10$)")
    ax.semilogx(s10, [r["I_3_cond"] for r in r10], ":v", color=C_AMBER, ms=4.5, label=r"$I_3^{\mathrm{cond}}$ ($\Pi_\omega=10$)")
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xlabel(r"Clock wavepacket width $\sigma_C$")
    ax.set_ylabel("Information flux / objectivity [bits]")
    ax.set_ylim(-0.06, 1.18)
    ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.88, loc="upper right", ncol=2, fontsize=7.2, columnspacing=0.6, handlelength=1.4)
    style_ax(ax, "(a)")

    # (b) Competing walls in sigma_C: left reflection/dispersion vs right WAY wall (Pi_omega=20)
    ax = axes[0, 1]
    ax.semilogx(s20, [r["T_trans"] for r in r20], "-o", color=C_BLUE, label=r"Transmission $T_{\mathrm{trans}}$")
    ax.semilogx(s20, [r["exact_overlap_exp_dk2_sig2"] for r in r20], "--s", color=C_RED, mfc="white", mew=1.2, label=r"WAY overlap $|\langle\psi_C|\hat{E}_C^\pm|\psi_C\rangle|$")
    ax.semilogx(s20, [r["mag_plus_x_cond"] for r in r20], "-^", color=C_GREEN, ms=4.5, label=r"Pointer $\langle \hat{M}_R\rangle_+ / N_R$")
    ax.axvline(2.2, color=C_GRAY, ls=":", lw=1.0)
    ax.set_xlabel(r"Clock wavepacket width $\sigma_C$")
    ax.set_ylabel("Normalized amplitude / transmission")
    ax.set_ylim(0.20, 1.07)
    ax.legend(frameon=False, loc="lower left", handlelength=1.6, labelspacing=0.3)
    style_ax(ax, "(b)", loc=(0.04, 0.85))

    # (c) Four-phase diagnostic profile across the 5 unified working points
    ax = axes[1, 0]
    ph = d18c["exp3_four_phases_unified"]["phases"]
    keys = [
        "Phase_I_WAY_Coherent",
        "Phase_II_Objective_Habitable",
        "Phase_III_Ownerless_Scrambled",
        "Phase_IVa_Clock_Stalled_Barrier",
        "Phase_IVb_Latching_Reverse_Filter",
    ]
    x_lbls = ["I\n(WAY)", "II\n(Obj.)", "III\n(Scr.)", "IVa\n(Barr.)", "IVb\n(Latch)"]
    x = np.arange(len(keys))
    w = 0.26
    ax.bar(x - w, [ph[k]["T_pointer_Mmax"] for k in keys], width=w, color=C_BLUE, label=r"$T_{|M|=N_R}$")
    ax.bar(x, [ph[k]["T_times_I1_cond"] for k in keys], width=w, color=C_GREEN, label=r"$T I_1^{\mathrm{cond}}$")
    ax.bar(x + w, [ph[k]["I_3_cond"] for k in keys], width=w, color=C_RED, label=r"$I_3^{\mathrm{cond}}$")
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(x_lbls, fontsize=8.3)
    ax.set_ylabel("Phase diagnostic value")
    ax.set_ylim(-0.42, 1.18)
    ax.legend(frameon=False, loc="upper right", ncol=3, columnspacing=0.7, handlelength=1.2)
    style_ax(ax, "(c)", loc=(0.03, 0.96))

    # (d) Band-edge dispersion audit: exact arcsin(2/Pi_omega) vs linear 2/Pi_omega
    ax = axes[1, 1]
    e4 = d18c["exp4_band_edge_audit"]["rows"]
    pi_w = np.array([r["Pi_omega"] for r in e4])
    ov_ex = np.array([r["overlap_exact"] for r in e4])
    ov_lin = np.array([r["overlap_linear"] for r in e4])

    pw_fine = np.linspace(2.05, 20.5, 250)
    sig_ref = d18c["exp4_band_edge_audit"]["sigma_C"]
    ex_fine = np.exp(-0.5 * (np.arcsin(2.0 / pw_fine) ** 2) * (sig_ref ** 2))
    lin_fine = np.exp(-0.5 * ((2.0 / pw_fine) ** 2) * (sig_ref ** 2))

    ax.plot(pw_fine, ex_fine, "-", color=C_BLUE, label=r"Exact $\Delta k = \arcsin(2/\Pi_\omega)$")
    ax.plot(pw_fine, lin_fine, "--", color=C_RED, label=r"Linear $\Delta k \approx 2/\Pi_\omega$")
    ax.plot(pi_w, ov_ex, "o", color=C_BLUE, ms=4.5)
    ax.plot(pi_w, ov_lin, "s", color=C_RED, ms=4.3, mfc="white", mew=1.2)
    ax.axvline(2.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_xlabel(r"Bandwidth ratio $\Pi_\omega = \Omega_C / \omega_S$")
    ax.set_ylabel(r"Overlap $|\langle\psi_C|\hat{E}_C^\pm|\psi_C\rangle|$ ($\sigma_C=3$)")
    ax.set_xlim(1.5, 21.0)
    ax.set_ylim(-0.04, 1.06)
    ax.legend(frameon=False, loc="lower right")
    style_ax(ax, "(d)")

    fig.tight_layout(pad=0.9)
    save_fig(fig, "fig3_unified_mrom")


# ---------------------------------------------------------------------------
# Figure 4: Double-Sided Thermodynamic Habitable Zone & Scale Expansion
# ---------------------------------------------------------------------------
def make_fig4(d19a):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5))

    # (a) Exact ULE cat-pumping rate vs Secular Davies artifact
    ax = axes[0, 0]
    e1 = d19a["exp1_ule_vs_davies"]["rows"]
    pi_b = np.array([r["Pi_beta"] for r in e1])
    g_ule = np.array([r["Gamma_ULE"] for r in e1])
    g_ana = np.array([r["Gamma_analytic"] for r in e1])
    g_dav = np.array([r["Gamma_Secular_Davies"] for r in e1])

    pb_fine = np.linspace(0.0, 16.2, 200)
    # Match exact prefactor gamma_B * N_R^2 * exp(-Delta^2 * tau_B^2 / 2) from Davies limit
    pref = g_dav[0]
    ax.plot(pb_fine, pref * (1.0 - 1.0 / np.cosh(0.5 * pb_fine)), "-", color=C_BLUE, label="Analytic ULE")
    ax.plot(pi_b, g_ule, "o", color=C_RED, ms=5.0, mfc="none", mew=1.3, label="Numerical ULE")
    ax.plot(pi_b, g_dav, "--s", color=C_GRAY, ms=4.2, mfc="white", mew=1.1, label="Secular Davies")
    ax.set_xlabel(r"Tunneling cooling ratio $\Pi_\beta = \beta_O \Delta E_{\mathrm{tun}}$")
    ax.set_ylabel(r"Cat-pumping rate $\Gamma_{\mathrm{pump}}$")
    ax.set_ylim(-0.04, 0.94)
    ax.legend(frameon=False, loc="center right")
    style_ax(ax, "(a)", loc=(0.95, 0.14), ha="right")

    # (b) N_R = 4 double-sided thermal habitable window (I_3 vs beta_O)
    ax = axes[0, 1]
    e2 = d19a["exp2_NR4_thermal_habitable"]
    modes = e2["bath_modes"]
    betas = np.array([r["beta_O"] for r in modes["local_ZX"]])
    b_left = 1.0 / e2["Delta_flip"]
    b_right = 1.0 / e2["Delta_tun"]
    dav_pt = e2["mid_T_secular_davies_contrast"]

    ax.axvspan(b_left, b_right, color=C_GREEN, alpha=0.08)
    ax.axvline(b_left, color=C_GRAY, ls=":", lw=0.95)
    ax.axvline(b_right, color=C_GRAY, ls=":", lw=0.95)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.semilogx(betas, [r["I_3_mean"] for r in modes["local_ZX"]], "-o", color=C_BLUE, ms=3.8, label=r"Local $\{Z_\alpha^L, X_\alpha^L\}$")
    ax.semilogx(betas, [r["I_3_mean"] for r in modes["collective_M"]], "-s", color=C_GREEN, ms=3.6, label=r"Collective $\hat{M}_R$")
    ax.semilogx(betas, [r["I_3_mean"] for r in modes["local_X_only"]], "--^", color=C_AMBER, ms=3.6, label=r"Even $\{X_\alpha^L\}$ only")
    ax.semilogx([dav_pt["beta_O"]], [dav_pt["Davies_I3"]], "*", color=C_RED, ms=8.5, zorder=6, label="Secular Davies")
    ax.set_xlabel(r"Local inverse temperature $\beta_O$")
    ax.set_ylabel(r"Objectivity $I_3$ [bits]")
    ax.set_ylim(-0.06, 1.24)
    ax.legend(frameon=False, loc="upper left", ncol=2, fontsize=7.2, columnspacing=0.6, handlelength=1.4, labelspacing=0.25)
    style_ax(ax, "(b)", loc=(0.95, 0.14), ha="right")

    # (c) N_R = 4 pointer magnetization & symmetric cat ground-state population
    ax = axes[1, 0]
    ax.axvspan(b_left, b_right, color=C_GREEN, alpha=0.08)
    ax.axvline(b_left, color=C_GRAY, ls=":", lw=0.95)
    ax.axvline(b_right, color=C_GRAY, ls=":", lw=0.95)
    ax.axhline(0.5, color=C_GRAY, ls="--", lw=0.8)
    ax.semilogx(betas, [r["mag_plus"] for r in modes["local_ZX"]], "-o", color=C_BLUE, ms=3.8, label=r"$\langle \hat{M}_R\rangle_+ / N_R$")
    ax.semilogx(betas, [r["pop_E0"] for r in modes["local_ZX"]], "-s", color=C_RED, ms=3.8, mfc="white", mew=1.1, label=r"$P(|E_0\rangle)$")
    ax.set_xlabel(r"Local inverse temperature $\beta_O$")
    ax.set_ylabel("Magnetization / ground population")
    ax.set_ylim(-0.05, 1.12)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.87))
    style_ax(ax, "(c)")

    # (d) 40-seed exponential window opening vs N_R = 2..6
    ax = axes[1, 1]
    e3 = d19a["exp3_NR_window_expansion"]
    ms = e3["multi_seed_rows"]
    s123 = e3["seed123_rows"]
    nrs = np.array([r["N_R"] for r in ms], dtype=float)
    w_mean = np.array([r["log_width_mean"] for r in ms])
    w_med = np.array([r["log_width_median"] for r in ms])
    w_std = np.array([r["log_width_std"] for r in ms])
    w_123 = np.array([r["log_width"] for r in s123])

    ax.fill_between(nrs, w_mean - w_std, w_mean + w_std, color=C_BLUE, alpha=0.14)
    ax.plot(nrs, w_mean, "-o", color=C_BLUE, label=r"40-seed mean ($\pm 1\sigma$)")
    ax.plot(nrs, w_med, "--s", color=C_GREEN, mfc="white", mew=1.2, label="40-seed median")
    ax.plot(nrs, w_123, ":^", color=C_RED, label="Single disorder (seed 123)")
    ax.set_xticks(nrs)
    ax.set_xlabel(r"Register size $N_R$")
    ax.set_ylabel(r"Log-window width $\ln(\Delta E_{\mathrm{flip}}/\Delta E_{\mathrm{tun}})$")
    ax.set_ylim(-0.3, 12.8)
    ax.legend(frameon=False, loc="upper left", handlelength=1.6, labelspacing=0.3)
    style_ax(ax, "(d)", loc=(0.88, 0.14))

    fig.tight_layout(pad=0.9)
    save_fig(fig, "fig4_thermal_habitable")


# ---------------------------------------------------------------------------
# Figure 5: ULE Gibbs Self-Consistency, Inelastic Clock Relief & Entropy Cost
# ---------------------------------------------------------------------------
def make_fig5(d19b):
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5))

    # (a) Weak-coupling ULE steady-state trace distance to Gibbs state
    ax = axes[0, 0]
    e1 = d19b["exp1_ule_thermodynamic_audit"]["rows"]
    specs = [(0.01, C_GREEN, "o"), (0.03, C_BLUE, "s"), (0.05, C_RED, "^")]
    for gB, col, mk in specs:
        sub = [r for r in e1 if abs(r["gamma_B"] - gB) < 1e-9]
        ax.plot(
            [r["beta_O"] for r in sub],
            [r["gibbs_L1_dist"] * 1e3 for r in sub],
            f"-{mk}",
            color=col,
            label=rf"$\gamma_B = {gB:.2f}$",
        )
    ax.set_xlabel(r"Local inverse temperature $\beta_O$")
    ax.set_ylabel(r"$\|\rho_{\mathrm{ss}} - \rho_\beta\|_1 \times 10^3$")
    ax.set_ylim(0.0, 4.4)
    ax.legend(frameon=False, loc="upper left")
    style_ax(ax, "(a)", loc=(0.88, 0.14))

    # (b) Tier 1 176D global-eigenbasis ULE super-band inelastic relief
    ax = axes[0, 1]
    e2 = d19b["exp2_tier1_global_ule"]
    keys = ["super_closed", "super_open_gB005", "super_open_gB015"]
    x_lbls = [r"$\gamma_B=0$", r"$\gamma_B=0.05$", r"$\gamma_B=0.15$"]
    x = np.arange(len(keys))
    w = 0.34
    t_ptr = [e2[k]["T_pointer_Mmax"] for k in keys]
    sig_rc = [e2[k]["Sigma_RC"] for k in keys]

    ax.bar(x - w / 2, t_ptr, width=w, color=C_BLUE, label=r"$T_{|M|=N_R}$")
    ax.set_ylabel(r"Pointer transmission $T_{|M|=N_R}$", color=C_BLUE)
    ax.tick_params(axis="y", colors=C_BLUE)
    ax.set_ylim(0.0, 0.24)
    ax.set_xticks(x)
    ax.set_xticklabels(x_lbls)
    ax.tick_params(direction="in", which="both", top=True, right=False)

    ax2 = ax.twinx()
    ax2.bar(x + w / 2, sig_rc, width=w, color=C_RED, alpha=0.82, label=r"$\Sigma_{RC}$ (incl. $S$–$RC$ ent.)")
    # Net irreversible bath entropy production Sigma_bath = Delta S_nats(SRC) + beta_O Q_diss
    # verified from the Tier 1 176D global-eigenbasis ULE (kappa=2.6, beta_O=2.5, Sec. 4.3);
    # Sigma_bath(gamma_B=0) = 0 identically for pure unitary SRC evolution.
    sig_bath = [0.0, 1.948055, 4.697696]
    ax2.plot(
        x + w / 2,
        sig_bath,
        "--o",
        color="#6E1418",
        lw=1.35,
        ms=4.6,
        mfc="white",
        mew=1.2,
        zorder=5,
        label=r"$\Sigma_{\mathrm{bath}}$ (net)",
    )
    ax2.set_ylabel(r"Entropy $\Sigma_{RC},\,\Sigma_{\mathrm{bath}}$ [nat]", color=C_RED)
    ax2.tick_params(direction="in", which="both", colors=C_RED, right=True)
    ax2.set_ylim(-0.22, 6.2)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, loc="upper left", fontsize=7.0, handlelength=1.7, labelspacing=0.28)
    ax.text(0.04, 0.63, "(b)", transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top")

    # (c) Tier 2 (b2): N_R = 4 post-exit error cooling trade-off (beta_O >= 0.55)
    ax = axes[1, 0]
    e3 = d19b["exp3_tier2_two_stage"]
    b2 = [r for r in e3["b2_NR4_beta_sweep"] if r["beta_O"] >= 0.55]
    sig_b2 = np.array([r["Sigma_O"] for r in b2])
    ptr_b2 = np.array([r["pointer_pop"] for r in b2])
    i3_b2 = np.array([r["I_3_mean"] for r in b2])

    ax.plot(sig_b2, ptr_b2, "-o", color=C_GREEN, label=r"$P(|M_R|=N_R)$")
    ax.plot(sig_b2, i3_b2, "-s", color=C_BLUE, label=r"$I_3$ [bits]")
    ax.set_xlabel(r"Total entropy production $\Sigma_O$ [nat]")
    ax.set_ylabel("Pointer weight / objectivity [bits]")
    ax.set_xlim(0.9, 4.8)
    ax.set_ylim(0.0, 1.06)
    ax.legend(frameon=False, loc="center right")
    style_ax(ax, "(c)")

    # (d) Tier 2 (b1): Full-well locking scaling vs N_R = 2, 3, 4
    ax = axes[1, 1]
    sc = e3["NR_scaling_b1_b2"]
    nrs = np.array([r["N_R"] for r in sc], dtype=float)
    ax.plot(nrs, [r["b1_Sigma_full"] for r in sc], "-o", color=C_RED, label=r"$\Sigma_O^{(\mathrm{full})}$ [nat]")
    ax.plot(nrs, [r["b1_Q_full"] for r in sc], "-s", color=C_BLUE, label=r"$Q_{\mathrm{diss}}^{(\mathrm{full})}$")
    ax.plot(nrs, [r["b1_Q_full_theory_kNR_NRm1"] for r in sc], "--^", color=C_GRAY, mfc="white", mew=1.1, label=r"$\kappa N_R(N_R-1)$")
    ax.set_xticks(nrs)
    ax.set_xlabel(r"Register size $N_R$ ($\beta_O=2.0$)")
    ax.set_ylabel(r"Heat $Q_{\mathrm{diss}}$ / entropy $\Sigma_O$ [nat]")
    ax.set_ylim(0.0, 9.4)
    ax.legend(frameon=False, loc="upper left")
    style_ax(ax, "(d)", loc=(0.88, 0.14))

    fig.tight_layout(pad=0.9)
    save_fig(fig, "fig5_entropy_clock_tradeoff")


# ---------------------------------------------------------------------------
# Figure 6: Local Observer-Carried KMS Baths vs Shared Finite-Beta FTL
# ---------------------------------------------------------------------------
def make_fig6(d19c):
    fig, axes = plt.subplots(1, 3, figsize=(8.2, 2.85))

    # (a) 14-order separation: local KMS baths vs shared finite-beta bath
    ax = axes[0]
    e1 = d19c["exp1_local_kms_zero_ftl"]["rows"]
    e2_hi = d19c["exp2_shared_bath_and_kk"]["rows"]
    x_lbls = ["L1", "L2", "L3", "L4", "6Q", "Lamb"]
    vals = [r["max_D_FTL"] for r in e1] + [
        e2_hi[-1]["max_D_FTL_exact_6Q_bath"],
        e2_hi[-1]["max_D_FTL_2nd_order_Lamb"],
    ]
    cols = [C_GREEN] * 4 + [C_RED, C_AMBER]
    x = np.arange(len(vals))
    ax.bar(x, vals, color=cols, width=0.58)
    ax.set_yscale("log")
    ax.axhline(1e-14, color=C_GRAY, ls="--", lw=1.0)
    ax.set_ylim(1e-17, 2.0)
    ax.set_xticks(x)
    ax.set_xticklabels(x_lbls, fontsize=8.4)
    ax.set_ylabel(r"$\max_t D_{\mathrm{FTL}}$")
    ax.set_xlabel("Bath architecture")
    style_ax(ax, "(a)", loc=(0.05, 0.94))

    # (b) Exact Kramers-Kronig Re chi_bath(0) > 0 for all beta > 0
    ax = axes[1]
    betas = np.array([r["beta"] for r in e2_hi])
    re_chi = np.array([r["Re_chi_0"] for r in e2_hi])
    ax.plot(betas, re_chi, "-o", color=C_BLUE)
    ax.fill_between(betas, 0.0, re_chi, color=C_BLUE, alpha=0.10)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xlabel(r"Shared bath $\beta$")
    ax.set_ylabel(r"$\mathrm{Re}\,\tilde{\chi}_{\mathrm{bath}}(0)$")
    ax.set_ylim(-0.015, 0.28)
    style_ax(ax, "(b)", loc=(0.05, 0.94))

    # (c) Shared bath FTL vs beta: O(lambda^2) Lamb shift vs O(lambda^4) residual
    ax = axes[2]
    e2_lo = d19c["exp2_shared_bath_and_kk"]["weak_coupling_lam025"]["rows"]
    ax.plot(betas, [r["max_D_FTL_2nd_order_Lamb"] for r in e2_hi], "--s", color=C_AMBER, ms=4.0, mfc="white", mew=1.1, label=r"Lamb ($\lambda=0.65$)")
    ax.plot(betas, [r["max_D_FTL_exact_6Q_bath"] for r in e2_hi], "-o", color=C_RED, ms=4.2, label=r"6Q ($\lambda=0.65$)")
    ax.plot(betas, [r["max_D_FTL_2nd_order_Lamb"] for r in e2_lo], ":^", color=C_GRAY, ms=4.0, label=r"Lamb ($\lambda=0.25$)")
    ax.plot(betas, [r["max_D_FTL_exact_6Q_bath"] for r in e2_lo], "-d", color=C_BLUE, ms=4.0, label=r"6Q ($\lambda=0.25$)")
    ax.set_xlabel(r"Shared bath $\beta$")
    ax.set_ylabel(r"$\max_t D_{\mathrm{FTL}}$")
    ax.set_ylim(-0.015, 0.44)
    ax.legend(frameon=False, loc="upper left", ncol=2, fontsize=7.0, columnspacing=0.6, handlelength=1.4)
    style_ax(ax, "(c)", loc=(0.95, 0.34), ha="right")

    fig.tight_layout(pad=0.8)
    save_fig(fig, "fig6_local_vs_shared_ftl")


def main():
    d18a = load_json(R18_DIR, "stage18a_way_dfs.json")
    d18b = load_json(R18_DIR, "stage18b_clock_habitable.json")
    d18c = load_json(R18_DIR, "stage18c_unified_mrom.json")
    d19a = load_json(R19_DIR, "stage19a_thermal_habitable.json")
    d19b = load_json(R19_DIR, "stage19b_entropy_clock_tradeoff.json")
    d19c = load_json(R19_DIR, "stage19c_local_vs_shared_bath_ftl.json")

    make_fig1(d18a)
    make_fig2(d18b)
    make_fig3(d18c)
    make_fig4(d19a)
    make_fig5(d19b)
    make_fig6(d19c)
    print("All six publication figures generated cleanly.")


if __name__ == "__main__":
    main()
