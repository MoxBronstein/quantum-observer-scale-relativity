"""
Stage 19A: Mesoscopic Bistable Memory Thermodynamic Habitable Window & N_R Expansion
====================================================================================
Exact numerical verification (full ULE Liouvillian superoperators, zero secular
artifact) of Lemma 19A.1, Lemma 19A.2, and Theorem 19A from:
    papers/scale_relativity/stage19_thermodynamic_observer_scale_relativity_draft.md

Kill Criteria (strictly enforced, raw JSON preserved on failure):
  - KC-19A: At N_R=4 (fixed kappa=0.35, J_scr=0.70, gamma_B=0.05, t_hold=60.0),
            sweeping beta_O under the physical local KMS bath {Z_a^L, X_a^L} must
            exhibit a genuine double-sided inverted-U thermodynamic window:
              (i)  high-T melting (I_3 -> 0, low I_1),
              (ii) mid-T persistent objectivity (I_3 > +0.30, high pointer mag),
              (iii) low-T KMS cat-pumping into |E_0> (I_3 -> 0, P(E_0) -> 1);
            AND the logarithmic habitable window width ln(Delta E_flip / Delta E_tun)
            must expand strictly monotonically and substantially across N_R = 2 -> 5.
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy.linalg import expm
from scipy.special import expit

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def von_neumann_entropy_bits(rho):
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def partial_trace(rho, dims, keep):
    n = len(dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    arr = rho.reshape(dims + dims)
    cur_dims = list(dims)
    for idx in sorted(trace_out, reverse=True):
        n_cur = len(cur_dims)
        arr = np.trace(arr, axis1=idx, axis2=idx + n_cur)
        cur_dims.pop(idx)
    d_keep = int(np.prod(cur_dims)) if cur_dims else 1
    return arr.reshape((d_keep, d_keep))


def build_register_dense(N_R, seed=123):
    """Exact Stage 18B zero-uniform-bias all-to-all disordered Z2-symmetric H_scr (RMS=1)."""
    d_R = 2 ** N_R
    X_list, Y_list, Z_list = [], [], []
    M_R = np.zeros((d_R, d_R), dtype=complex)
    for a in range(N_R):
        ox = [I2] * N_R
        ox[a] = SX
        X_list.append(kron_list(ox))
        oy = [I2] * N_R
        oy[a] = SY
        Y_list.append(kron_list(oy))
        oz = [I2] * N_R
        oz[a] = SZ
        Za = kron_list(oz)
        Z_list.append(Za)
        M_R += Za

    rng = np.random.default_rng(seed)
    H_scr = np.zeros((d_R, d_R), dtype=complex)
    hx = rng.uniform(-0.75, 0.75, size=N_R)
    hx = hx - np.mean(hx)
    for a in range(N_R):
        H_scr += hx[a] * X_list[a]

    std_diag = 0.8 / math.sqrt(N_R)
    std_yz = 0.6 / math.sqrt(N_R)
    for a in range(N_R):
        for b in range(a + 1, N_R):
            H_scr += rng.normal(0.0, std_diag) * (X_list[a] @ X_list[b])
            H_scr += rng.normal(0.0, std_diag) * (Y_list[a] @ Y_list[b])
            H_scr += rng.normal(0.0, std_diag) * (Z_list[a] @ Z_list[b])
            H_scr += rng.normal(0.0, std_yz) * (Y_list[a] @ Z_list[b])
            H_scr += rng.normal(0.0, std_yz) * (Z_list[a] @ Y_list[b])

    P_Z2 = kron_list([SX] * N_R)
    assert np.linalg.norm(H_scr @ P_Z2 - P_Z2 @ H_scr) < 1e-12
    rms = float(np.linalg.norm(H_scr, "fro") / math.sqrt(d_R))
    if rms > 1e-15:
        H_scr /= rms

    return M_R, H_scr, X_list, Z_list, P_Z2


def kms_spectral_J(omega, beta_O, gamma_B, tau_B):
    """J(w) = 2 * gamma_B / (1 + exp(-beta_O * w)) * exp(-w^2 * tau_B^2 / 2), 100% overflow-free."""
    sig = expit(beta_O * omega)
    return 2.0 * gamma_B * sig * np.exp(-0.5 * (omega ** 2) * (tau_B ** 2))


def build_ule_jump_op(evals, evecs, X_op, beta_O, gamma_B, tau_B):
    """L_ULE = sum_{i,j} sqrt(J(E_j - E_i)) X_{ij} |E_i><E_j| transformed back to comp basis."""
    X_eig = evecs.conj().T @ X_op @ evecs
    # omega_{ij} = E_j - E_i
    omega_mat = evals[None, :] - evals[:, None]
    J_mat = kms_spectral_J(omega_mat, beta_O, gamma_B, tau_B)
    L_eig = np.sqrt(np.maximum(J_mat, 0.0)) * X_eig
    return evecs @ L_eig @ evecs.conj().T


def build_liouvillian(H, jump_ops):
    """Exact dense Liouvillian superoperator (d^2 x d^2) using column-major vec(A X B) = (B^T x A) vec(X)."""
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    L_sup = -1j * (np.kron(Id, H) - np.kron(H.T, Id))
    for L in jump_ops:
        LdL = L.conj().T @ L
        L_sup += np.kron(L.conj(), L) - 0.5 * np.kron(Id, LdL) - 0.5 * np.kron(LdL.T, Id)
    return L_sup


def evolve_rho_with_superop(U_sup, rho0):
    d = rho0.shape[0]
    vec0 = rho0.reshape((d * d,), order="F")
    vect = U_sup @ vec0
    return vect.reshape((d, d), order="F")


def compute_sr_qd_metrics(rho00, rho11, rho01, N_R):
    """Reconstruct exact rho_SR (2*d_R x 2*d_R) from S-blocks and compute I_1, I_3, I_tot."""
    d_R = rho00.shape[0]
    rho_SR = np.zeros((2 * d_R, 2 * d_R), dtype=complex)
    rho_SR[:d_R, :d_R] = 0.5 * rho00
    rho_SR[d_R:, d_R:] = 0.5 * rho11
    rho_SR[:d_R, d_R:] = 0.5 * rho01
    rho_SR[d_R:, :d_R] = 0.5 * rho01.conj().T
    rho_SR = 0.5 * (rho_SR + rho_SR.conj().T)

    dims = [2] + [2] * N_R
    rho_S = partial_trace(rho_SR, dims, [0])
    H_S = von_neumann_entropy_bits(rho_S)

    # Average I(S:R_a) across all a=1..N_R and I_3 across adjacent pairs for disordered H_scr
    I1_list = []
    for a in range(1, N_R + 1):
        rho_SRa = partial_trace(rho_SR, dims, [0, a])
        rho_Ra = partial_trace(rho_SRa, [2, 2], [1])
        I1_list.append(H_S + von_neumann_entropy_bits(rho_Ra) - von_neumann_entropy_bits(rho_SRa))

    I3_list = []
    for a in range(1, N_R + 1):
        for b in range(a + 1, N_R + 1):
            rho_SRab = partial_trace(rho_SR, dims, [0, a, b])
            rho_Rab = partial_trace(rho_SRab, [2, 2, 2], [1, 2])
            Iab = H_S + von_neumann_entropy_bits(rho_Rab) - von_neumann_entropy_bits(rho_SRab)
            I3_list.append(I1_list[a - 1] + I1_list[b - 1] - Iab)

    rho_R = partial_trace(rho_SR, dims, list(range(1, N_R + 1)))
    I_tot = H_S + von_neumann_entropy_bits(rho_R) - von_neumann_entropy_bits(rho_SR)

    return {
        "H_S": H_S,
        "I_1_mean": float(np.mean(I1_list)),
        "I_3_mean": float(np.mean(I3_list)),
        "I_tot": float(I_tot),
    }


# ---------------------------------------------------------------------------
# Experiment 1: Lemma 19A.1 — Exact ULE Cat-Pumping Law vs Secular Davies Artifact
# ---------------------------------------------------------------------------
def run_exp1_ule_vs_davies():
    print("\n[Exp 1] Lemma 19A.1: Exact ULE cat-pumping rate vs Secular Davies artifact...")
    Delta = 0.05
    N_R = 4
    gamma_B = 0.05
    tau_B = 0.10
    H2 = np.diag([-0.5 * Delta, +0.5 * Delta]).astype(complex)  # |E0>, |E1>
    evals = np.array([-0.5 * Delta, +0.5 * Delta])
    evecs = np.eye(2, dtype=complex)
    X_coll = N_R * SX

    # Initial pointer eigenstate |+_x><+_x|
    plus_x = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    rho0 = np.outer(plus_x, plus_x.conj())
    dt = 1e-4

    rows = []
    max_ana_err = 0.0
    for pi_b in [0.0, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
        beta_O = pi_b / Delta
        L_ule = build_ule_jump_op(evals, evecs, X_coll, beta_O, gamma_B, tau_B)
        # Instantaneous dissipative decay rate of <tau_x>: -Tr(tau_x D[L](rho0))
        D_ule = L_ule @ rho0 @ L_ule.conj().T - 0.5 * (
            L_ule.conj().T @ L_ule @ rho0 + rho0 @ L_ule.conj().T @ L_ule
        )
        gamma_ule = float(-np.real(np.trace(SX @ D_ule)))

        # Secular Davies (two separate jumps, dropping cross-term +ab!)
        J_down = float(kms_spectral_J(+Delta, beta_O, gamma_B, tau_B))
        J_up = float(kms_spectral_J(-Delta, beta_O, gamma_B, tau_B))
        L_dn = N_R * math.sqrt(J_down) * np.array([[0, 1], [0, 0]], dtype=complex)
        L_up = N_R * math.sqrt(J_up) * np.array([[0, 0], [1, 0]], dtype=complex)
        D_dav = np.zeros((2, 2), dtype=complex)
        for L in (L_dn, L_up):
            D_dav += L @ rho0 @ L.conj().T - 0.5 * (L.conj().T @ L @ rho0 + rho0 @ L.conj().T @ L)
        gamma_dav = float(-np.real(np.trace(SX @ D_dav)))

        # Exact analytical formula
        sech_val = 1.0 / math.cosh(0.5 * pi_b)
        gamma_ana = gamma_B * (N_R ** 2) * math.exp(-0.5 * (Delta ** 2) * (tau_B ** 2)) * (1.0 - sech_val)
        err = abs(gamma_ule - gamma_ana)
        max_ana_err = max(max_ana_err, err)

        rows.append(
            {
                "Pi_beta": pi_b,
                "Gamma_ULE": gamma_ule,
                "Gamma_analytic": gamma_ana,
                "abs_err": err,
                "Gamma_Secular_Davies": gamma_dav,
            }
        )
        print(
            f"  Pi_beta={pi_b:5.1f}: Gamma_ULE={gamma_ule:.6f} (ana={gamma_ana:.6f}, err={err:.1e}) | "
            f"Davies={gamma_dav:.6f}"
        )

    return {"max_analytic_err": max_ana_err, "rows": rows}


# ---------------------------------------------------------------------------
# Experiment 2: Theorem 19A — N_R=4 Double-Sided Thermodynamic Habitable Window
# ---------------------------------------------------------------------------
def run_exp2_NR4_thermal_habitable():
    print("\n[Exp 2] Theorem 19A & KC-19A(a): N_R=4 double-sided thermodynamic habitable window...")
    N_R = 4
    kappa = 0.35
    J_scr = 0.70
    gamma_B = 0.05
    tau_B = 0.15
    t_hold = 60.0

    M_R, H_scr, X_list, Z_list, P_Z2 = build_register_dense(N_R, seed=123)
    H_R = -kappa * (M_R @ M_R) + J_scr * H_scr
    evals, evecs = np.linalg.eigh(H_R)
    E0, E1 = float(evals[0]), float(evals[1])
    delta_tun = E1 - E0
    delta_flip = 4.0 * kappa * (N_R - 1)
    ket_E0 = evecs[:, 0]
    p_E0 = float(np.real(np.vdot(ket_E0, P_Z2 @ ket_E0)))
    p_E1 = float(np.real(np.vdot(evecs[:, 1], P_Z2 @ evecs[:, 1])))
    print(
        f"  N_R=4 spectrum: Delta_flip={delta_flip:.3f}, Delta_tun={delta_tun:.5f}, "
        f"ln(flip/tun)={math.log(delta_flip/delta_tun):.3f}, parities=({p_E0:+.0f}, {p_E1:+.0f})"
    )

    d_R = 2 ** N_R
    neel_p = np.zeros(d_R, dtype=complex)
    neel_p[0] = 1.0
    neel_m = np.zeros(d_R, dtype=complex)
    neel_m[-1] = 1.0
    rho00_0 = np.outer(neel_p, neel_p.conj())
    rho11_0 = np.outer(neel_m, neel_m.conj())
    rho01_0 = np.outer(neel_p, neel_m.conj())

    # Sweep beta_O spanning Pi_flip << 1 (high T) through habitable window to Pi_beta >> 1 (low T)
    beta_grid = np.geomspace(0.01, 600.0, 22)

    bath_modes = {
        "local_ZX": Z_list + X_list,
        "collective_M": [M_R],
        "local_X_only": X_list,
    }
    mode_results = {}

    for mode_name, ops in bath_modes.items():
        rows = []
        print(f"  --- Bath mode: {mode_name} ({len(ops)} jump ops) ---")
        for beta_O in beta_grid:
            jumps = [build_ule_jump_op(evals, evecs, op, beta_O, gamma_B, tau_B) for op in ops]
            L_sup = build_liouvillian(H_R, jumps)
            U_sup = expm(L_sup * t_hold)

            rho00_t = evolve_rho_with_superop(U_sup, rho00_0)
            rho11_t = evolve_rho_with_superop(U_sup, rho11_0)
            rho01_t = evolve_rho_with_superop(U_sup, rho01_0)
            qd = compute_sr_qd_metrics(rho00_t, rho11_t, rho01_t, N_R)

            mag_p = float(np.real(np.trace(M_R @ rho00_t)) / N_R)
            pop_E0 = float(np.real(np.vdot(ket_E0, rho00_t @ ket_E0)))
            rows.append(
                {
                    "beta_O": float(beta_O),
                    "Pi_flip": float(beta_O * delta_flip),
                    "Pi_beta": float(beta_O * delta_tun),
                    "mag_plus": mag_p,
                    "pop_E0": pop_E0,
                    **qd,
                }
            )
        mode_results[mode_name] = rows
        # Print key summary rows (high-T, peak, low-T)
        peak_r = max(rows, key=lambda r: r["I_3_mean"])
        print(
            f"    High-T (beta={rows[0]['beta_O']:.2f}, Pi_flip={rows[0]['Pi_flip']:.2f}): "
            f"I1={rows[0]['I_1_mean']:.3f}, I3={rows[0]['I_3_mean']:+.3f}, mag={rows[0]['mag_plus']:+.3f}, P(E0)={rows[0]['pop_E0']:.3f}"
        )
        print(
            f"    Mid-T  (beta={peak_r['beta_O']:.2f}, Pi_flip={peak_r['Pi_flip']:.1f}, Pi_b={peak_r['Pi_beta']:.3f}): "
            f"I1={peak_r['I_1_mean']:.3f}, I3={peak_r['I_3_mean']:+.3f}, mag={peak_r['mag_plus']:+.3f}, P(E0)={peak_r['pop_E0']:.3f}"
        )
        print(
            f"    Low-T  (beta={rows[-1]['beta_O']:.1f}, Pi_b={rows[-1]['Pi_beta']:.1f}): "
            f"I1={rows[-1]['I_1_mean']:.3f}, I3={rows[-1]['I_3_mean']:+.3f}, mag={rows[-1]['mag_plus']:+.3f}, P(E0)={rows[-1]['pop_E0']:.3f}"
        )

    # Also test Secular Davies artifact on full N_R=4 at mid-T peak beta_O!
    peak_zx = max(mode_results["local_ZX"], key=lambda r: r["I_3_mean"])
    beta_mid = peak_zx["beta_O"]
    # Build Secular Davies jumps for {Z_a, X_a} (each pair (i,j) split into independent jump!)
    dav_jumps = []
    for op in Z_list + X_list:
        X_eig = evecs.conj().T @ op @ evecs
        for i in range(d_R):
            for j in range(d_R):
                if abs(X_eig[i, j]) > 1e-12:
                    w = evals[j] - evals[i]
                    rate = float(kms_spectral_J(w, beta_mid, gamma_B, tau_B))
                    if rate > 1e-15:
                        J_ij = np.zeros((d_R, d_R), dtype=complex)
                        J_ij[i, j] = math.sqrt(rate) * X_eig[i, j]
                        dav_jumps.append(evecs @ J_ij @ evecs.conj().T)
    L_dav = build_liouvillian(H_R, dav_jumps)
    U_dav = expm(L_dav * t_hold)
    qd_dav = compute_sr_qd_metrics(
        evolve_rho_with_superop(U_dav, rho00_0),
        evolve_rho_with_superop(U_dav, rho11_0),
        evolve_rho_with_superop(U_dav, rho01_0),
        N_R,
    )
    print(
        f"  Secular Davies check at mid-T beta={beta_mid:.2f}: "
        f"ULE I3={peak_zx['I_3_mean']:+.3f} vs Secular Davies I3={qd_dav['I_3_mean']:+.3f} (artifact!)"
    )

    # Strict KC-19A(a) double-sided thermal window check on local_ZX
    r_hi = mode_results["local_ZX"][0]
    r_lo = mode_results["local_ZX"][-1]
    double_sided_thermal_pass = bool(
        peak_zx["I_3_mean"] > 0.30
        and peak_zx["mag_plus"] > 0.70
        and r_hi["I_3_mean"] < 0.05
        and r_lo["I_3_mean"] < 0.05
        and r_lo["pop_E0"] > 0.90
    )

    return {
        "N_R": N_R,
        "kappa": kappa,
        "J_scr": J_scr,
        "gamma_B": gamma_B,
        "tau_B": tau_B,
        "t_hold": t_hold,
        "Delta_flip": delta_flip,
        "Delta_tun": delta_tun,
        "parities_E0_E1": [p_E0, p_E1],
        "bath_modes": mode_results,
        "mid_T_secular_davies_contrast": {
            "beta_O": beta_mid,
            "ULE_I3": peak_zx["I_3_mean"],
            "Davies_I3": qd_dav["I_3_mean"],
        },
        "double_sided_thermal_window_pass": double_sided_thermal_pass,
    }


# ---------------------------------------------------------------------------
# Experiment 3: Theorem 19A — Exponential Opening across N_R = 2, 3, 4, 5, 6
#               (40-seed ensemble + canonical seed=123)
# ---------------------------------------------------------------------------
def run_exp3_NR_window_expansion():
    print("\n[Exp 3] Theorem 19A & KC-19A(b): 40-seed logarithmic window expansion across N_R = 2..6...")
    kappa = 0.35
    J_scr = 0.70
    seeds = list(range(100, 140))

    rows_seed123 = []
    rows_multi_seed = []
    for N_R in [2, 3, 4, 5, 6]:
        delta_flip = 4.0 * kappa * (N_R - 1)
        log_widths = []
        d_tuns = []
        for s in seeds:
            M_R, H_scr, _, _, P_Z2 = build_register_dense(N_R, seed=s)
            H_R = -kappa * (M_R @ M_R) + J_scr * H_scr
            evals, evecs = np.linalg.eigh(H_R)
            d_tun = float(evals[1] - evals[0])
            lw = math.log(delta_flip / max(d_tun, 1e-15))
            d_tuns.append(d_tun)
            log_widths.append(lw)
            if s == 123:
                p0 = float(np.real(np.vdot(evecs[:, 0], P_Z2 @ evecs[:, 0])))
                p1 = float(np.real(np.vdot(evecs[:, 1], P_Z2 @ evecs[:, 1])))
                rows_seed123.append(
                    {
                        "N_R": N_R,
                        "Delta_flip": delta_flip,
                        "Delta_tun": d_tun,
                        "ratio_flip_over_tun": delta_flip / max(d_tun, 1e-15),
                        "log_width": lw,
                        "parity_E0": p0,
                        "parity_E1": p1,
                    }
                )
        rows_multi_seed.append(
            {
                "N_R": N_R,
                "n_seeds": len(seeds),
                "Delta_flip": delta_flip,
                "Delta_tun_median": float(np.median(d_tuns)),
                "log_width_mean": float(np.mean(log_widths)),
                "log_width_median": float(np.median(log_widths)),
                "log_width_std": float(np.std(log_widths)),
            }
        )
        r123 = rows_seed123[-1]
        rm = rows_multi_seed[-1]
        print(
            f"  N_R={N_R}: Delta_flip={delta_flip:.2f}, s123={r123['log_width']:.3f} (E0={r123['parity_E0']:+.0f}) | "
            f"40-seed mean={rm['log_width_mean']:.3f}+/-{rm['log_width_std']:.3f}, median={rm['log_width_median']:.3f}"
        )

    lws_123 = [r["log_width"] for r in rows_seed123]
    lws_mean = [r["log_width_mean"] for r in rows_multi_seed]
    lws_med = [r["log_width_median"] for r in rows_multi_seed]
    monotonic_s123 = all(lws_123[i + 1] > lws_123[i] for i in range(len(lws_123) - 1))
    monotonic_mean = all(lws_mean[i + 1] > lws_mean[i] for i in range(len(lws_mean) - 1))
    monotonic_med = all(lws_med[i + 1] > lws_med[i] for i in range(len(lws_med) - 1))
    substantial = (
        (lws_123[-1] - lws_123[0]) > 4.0
        and (lws_mean[-1] - lws_mean[0]) > 4.0
        and (lws_med[-1] - lws_med[0]) > 4.0
    )
    expansion_pass = bool(monotonic_s123 and monotonic_mean and monotonic_med and substantial)

    return {
        "kappa": kappa,
        "J_scr": J_scr,
        "seed_range": [seeds[0], seeds[-1]],
        "seed123_rows": rows_seed123,
        "multi_seed_rows": rows_multi_seed,
        "monotonic_s123": monotonic_s123,
        "monotonic_40seed_mean": monotonic_mean,
        "monotonic_40seed_median": monotonic_med,
        "expansion_pass": expansion_pass,
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("Stage 19A Exact Verification: Thermodynamic Habitable Window & N_R Expansion")
    print("=" * 78)

    exp1 = run_exp1_ule_vs_davies()
    exp2 = run_exp2_NR4_thermal_habitable()
    exp3 = run_exp3_NR_window_expansion()

    kc_19a_pass = bool(
        exp1["max_analytic_err"] <= 1e-12
        and exp2["double_sided_thermal_window_pass"]
        and exp3["expansion_pass"]
    )

    summary = {
        "stage": "19A",
        "elapsed_sec": round(time.time() - t0, 3),
        "kill_criteria": {
            "KC_19A_PASS": kc_19a_pass,
            "lemma_19a1_max_err": exp1["max_analytic_err"],
            "double_sided_thermal_window_pass": exp2["double_sided_thermal_window_pass"],
            "NR_expansion_pass": exp3["expansion_pass"],
            "ALL_PASS": kc_19a_pass,
        },
        "exp1_ule_vs_davies": exp1,
        "exp2_NR4_thermal_habitable": exp2,
        "exp3_NR_window_expansion": exp3,
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_stage19")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "stage19a_thermal_habitable.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n" + "=" * 78)
    print(f"Saved raw results to: {out_path}")
    print(
        f"KC-19A: {'PASS' if kc_19a_pass else 'FAIL'} "
        f"(Lemma 19A.1 err={exp1['max_analytic_err']:.2e}, "
        f"double-sided window={exp2['double_sided_thermal_window_pass']}, "
        f"N_R=2..5 expansion={exp3['expansion_pass']})"
    )
    print(f"OVERALL STAGE 19A: {'ALL PASS' if kc_19a_pass else 'FAILED - STOP AND AUDIT'}")
    print("=" * 78)

    if not kc_19a_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
