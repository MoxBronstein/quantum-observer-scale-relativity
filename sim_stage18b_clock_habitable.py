"""
Stage 18B: Autonomous Tight-Binding Clock Backaction, Four-Phase Habitable Window,
           Post-Window Latching Trade-off, and Sub-Barrier Dispersive Decoherence
==================================================================================
Exact numerical verification (full sparse Krylov expm_multiply & exact transfer
matrices, zero truncation approximations) of Theorem 18B and Lemmas 18B.1 & 18B.2
from:
    papers/scale_relativity/stage18_observer_scale_relativity_theory_draft.md

Kill Criteria (strictly enforced, raw JSON preserved even on failure):
  - KC-B1: Single-frequency transmission vs exact Chebyshev closed form
           1 / [1 + Pi_br^2 * U_{W-1}(Pi_br)^2] must agree within <= 1e-10;
           dynamical wavepacket transmission vs spectral integral must agree
           within <= 3%.
  - KC-B2: Autonomous post-window latching H_stab = -kappa * M_R^2 otimes Pi_C^(post)
           must exhibit a genuine double-sided habitable window in kappa
           (bounded below by scrambling kappa_min and above by step-reflection
           kappa_max); AND sub-barrier dispersive decoherence on the CONDITIONAL
           TRANSMITTED wavepacket -ln|<psi_trans(0)|psi_trans(Pi_br)>| must fit
           power-law exponent 4.0 +/- 0.5 (explicitly contrasting full unprojected
           state exponent ~2.0).
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# ---------------------------------------------------------------------------
# Sparse & dense operator utilities
# ---------------------------------------------------------------------------
I2_sp = sparse.eye(2, format="csc", dtype=complex)
SX_sp = sparse.csc_matrix([[0, 1], [1, 0]], dtype=complex)
SY_sp = sparse.csc_matrix([[0, -1j], [1j, 0]], dtype=complex)
SZ_sp = sparse.csc_matrix([[1, 0], [0, -1]], dtype=complex)
P1_sp = sparse.csc_matrix([[0, 0], [0, 1]], dtype=complex)  # |1><1|


def sp_kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = sparse.kron(out, op, format="csc")
    return out


def kron_vec_list(vecs):
    out = vecs[0]
    for v in vecs[1:]:
        out = np.kron(out, v)
    return out


def von_neumann_entropy(rho):
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def partial_trace(state_or_rho, dims, keep):
    n = len(dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    if state_or_rho.ndim == 1:
        psi = state_or_rho.reshape(dims)
        perm = keep + trace_out
        psi_p = np.transpose(psi, perm)
        d_keep = int(np.prod([dims[i] for i in keep])) if keep else 1
        d_tr = int(np.prod([dims[i] for i in trace_out])) if trace_out else 1
        mat = psi_p.reshape((d_keep, d_tr))
        return mat @ mat.conj().T
    else:
        rho = state_or_rho.reshape(dims + dims)
        cur_dims = list(dims)
        for idx in sorted(trace_out, reverse=True):
            n_cur = len(cur_dims)
            rho = np.trace(rho, axis1=idx, axis2=idx + n_cur)
            cur_dims.pop(idx)
        d_keep = int(np.prod(cur_dims)) if cur_dims else 1
        return rho.reshape((d_keep, d_keep))


def build_tight_binding_clock(d_C, Omega_C):
    """H_C = -(Omega_C / 4) * sum_{m=0}^{d_C-2} (|m+1><m| + h.c.)."""
    J_C = 0.25 * Omega_C
    off = -J_C * np.ones(d_C - 1, dtype=complex)
    return sparse.diags([off, off], offsets=[-1, 1], shape=(d_C, d_C), format="csc")


def gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi):
    ms = np.arange(d_C, dtype=float)
    psi = np.exp(-0.25 * ((ms - m0) ** 2) / (sigma_C ** 2) + 1j * k0 * ms)
    psi /= np.linalg.norm(psi)
    return psi


def chebyshev_U(n, x):
    """Exact Chebyshev polynomial of the second kind U_n(x) for real x (any |x|)."""
    if n < 0:
        return 0.0
    if n == 0:
        return 1.0
    u_prev = 1.0
    u_curr = 2.0 * x
    for _ in range(2, n + 1):
        u_prev, u_curr = u_curr, 2.0 * x * u_curr - u_prev
    return u_curr


def exact_T_k_barrier(k, V, Omega_C, W):
    """
    Exact single-frequency tight-binding transmission probability T(k; V, W)
    for incident wavenumber k in (0, pi) onto a W-site rectangular barrier of height V.
    Uses exact 2x2 transfer matrix M(k, V)^W.
    """
    J_C = 0.25 * Omega_C
    E = -2.0 * J_C * math.cos(k)
    # Inside barrier: -J_C(psi_{m+1} + psi_{m-1}) + V*psi_m = E*psi_m
    # => psi_{m+1} = ((V - E)/J_C)*psi_m - psi_{m-1}
    alpha = (V - E) / J_C  # = 2*cos(k')
    M = np.array([[alpha, -1.0], [1.0, 0.0]], dtype=complex)
    MW = np.linalg.matrix_power(M, W)
    A, B_neg = MW[0, 0], MW[0, 1]
    B_pos, C_neg = MW[1, 0], MW[1, 1]
    # Note: MW = [[A, -B], [B, -C]]
    # Outside left (m <= 1): psi_m = e^{ikm} + r e^{-ikm}
    # Outside right (m >= W): psi_m = t e^{ikm}
    # Match [psi_{W+1}, psi_W]^T = MW * [psi_1, psi_0]^T:
    # Let t' = t * e^{ikW}:
    #   t' * e^{ik} = A*(e^{ik} + r e^{-ik}) + B_neg*(1 + r)
    #   t' * 1      = B_pos*(e^{ik} + r e^{-ik}) + C_neg*(1 + r)
    e_p = complex(math.cos(k), math.sin(k))
    e_m = complex(math.cos(k), -math.sin(k))
    # Linear system for [t', r]:
    # [ e_p, -(A*e_m + B_neg) ] [t'] = [ A*e_p + B_neg ]
    # [ 1,   -(B_pos*e_m + C_neg) ] [r] = [ B_pos*e_p + C_neg ]
    mat = np.array(
        [[e_p, -(A * e_m + B_neg)], [1.0, -(B_pos * e_m + C_neg)]], dtype=complex
    )
    rhs = np.array([A * e_p + B_neg, B_pos * e_p + C_neg], dtype=complex)
    sol = np.linalg.solve(mat, rhs)
    t_prime = sol[0]
    t_amp = t_prime * np.exp(-1j * k * W)
    return float(abs(t_amp) ** 2), t_amp


def build_register_ops_sparse(N_R, seed=123):
    """
    Logical DFS register (dim 2^N_R):
      G_R = 0.5 * sum_a X_a^L (writing generator)
      M_R = sum_a Z_a^L       (pointer order parameter)
      H_scr = Zero-uniform-bias, all-to-all disordered Z2-symmetric chaotic
              scrambler (fixed seed=123), normalized to eigenvalue RMS = 1.0:
              - h_{x,a} ~ U(-0.75, 0.75) with mean subtracted (zero G_R bias);
              - all-to-all random XX, YY, ZZ (std 0.8/sqrt(N_R)) and YZ, ZY
                (std 0.6/sqrt(N_R)); every term commutes with prod_a X_a^L.
    """
    d_R = 2 ** N_R
    G_R = sparse.csc_matrix((d_R, d_R), dtype=complex)
    M_R = sparse.csc_matrix((d_R, d_R), dtype=complex)
    H_scr = sparse.csc_matrix((d_R, d_R), dtype=complex)
    X_list, Y_list, Z_list = [], [], []
    for a in range(N_R):
        ops_x = [I2_sp] * N_R
        ops_x[a] = SX_sp
        X_a = sp_kron_list(ops_x)
        X_list.append(X_a)
        G_R += 0.5 * X_a

        ops_y = [I2_sp] * N_R
        ops_y[a] = SY_sp
        Y_list.append(sp_kron_list(ops_y))

        ops_z = [I2_sp] * N_R
        ops_z[a] = SZ_sp
        Z_a = sp_kron_list(ops_z)
        Z_list.append(Z_a)
        M_R += Z_a

    rng = np.random.default_rng(seed)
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

    # Verify exact Z2 parity symmetry [H_scr, prod_a X_a^L] = 0
    P_Z2 = sp_kron_list([SX_sp] * N_R)
    z2_comm = sparse.linalg.norm(H_scr @ P_Z2 - P_Z2 @ H_scr)
    assert z2_comm < 1e-12, f"Z2 symmetry broken: {z2_comm}"

    # Normalize H_scr by eigenvalue RMS = sqrt(Tr(H_scr^2) / d_R) = ||H_scr||_F / sqrt(d_R)
    rms = float(sparse.linalg.norm(H_scr, "fro") / math.sqrt(d_R))
    if rms > 1e-15:
        H_scr = H_scr / rms

    plus_y = np.array([1.0, 1j], dtype=complex) / math.sqrt(2.0)
    psi_R0_y = kron_vec_list([plus_y] * N_R)
    ket0 = np.array([1.0, 0.0], dtype=complex)
    psi_R0_z = kron_vec_list([ket0] * N_R)
    return G_R, M_R, H_scr, psi_R0_y, psi_R0_z


def compute_SR_objectivity_metrics(psi_SRC, N_S, N_R, d_C, post_start):
    """
    Given pure state |Psi> in H_S(2^N_S) x H_R(2^N_R) x H_C(d_C):
      - Clock transmission T = || Pi_C^(post) |Psi> ||^2
      - Full (unconditional) rho_SR = Tr_C(|Psi><Psi|)
      - Conditional transmitted rho_SR^(trans) = Tr_C(Pi_C^(post) |Psi><Psi| Pi_C^(post)) / T
      - Computes I(S:R_1), I(S:R_2), I_tot, I_3(S:R_1:R_2), and R_{0.1} on BOTH
        unconditional rho_SR and conditional transmitted rho_SR^(trans),
        plus raw-weighted objectivity T * R_{0.1}^(trans) and pointer magnetization.
    """
    d_S = 2 ** N_S
    d_R = 2 ** N_R
    psi_mat = psi_SRC.reshape((d_S * d_R, d_C))
    psi_post = psi_mat[:, post_start:]
    T_trans = float(np.sum(np.abs(psi_post) ** 2))
    rho_SR_all = psi_mat @ psi_mat.conj().T
    rho_SR_post = (psi_post @ psi_post.conj().T) / T_trans if T_trans > 1e-12 else None

    def qd_from_rho(rho_SR):
        if rho_SR is None:
            return {"H_S": 0.0, "I_1": 0.0, "I_2": 0.0, "I_tot": 0.0, "I_3": 0.0, "R_01": 0.0}
        dims_SR = [d_S] + [2] * N_R
        rho_S = partial_trace(rho_SR, dims_SR, [0])
        H_S = von_neumann_entropy(rho_S)
        # For N_S = 1: average I_1 across fragments (or take 1..N_R)
        I_k = {}
        for k in range(1, N_R + 1):
            # Take first k fragments (symmetric for N_S=1; for N_S=2 take balanced pairs)
            if N_S == 1:
                keep_r = list(range(1, 1 + k))
            else:
                # Interleave groups for N_S=2 so k=2 contains 1 qubit from each group
                half = N_R // 2
                order = []
                for idx in range(half):
                    order.append(1 + idx)
                    order.append(1 + half + idx)
                keep_r = sorted(order[:k])
            rho_SRk = partial_trace(rho_SR, dims_SR, [0] + keep_r)
            rho_Rk = partial_trace(rho_SRk, [d_S] + [2] * k, list(range(1, 1 + k)))
            I_k[k] = H_S + von_neumann_entropy(rho_Rk) - von_neumann_entropy(rho_SRk)

        I1 = I_k[1]
        if N_R >= 2:
            # Compute I(S:R_1) + I(S:R_2) - I(S:R_1 R_2) directly
            rho_SR_a = partial_trace(rho_SR, dims_SR, [0, 1])
            rho_R_a = partial_trace(rho_SR_a, [d_S, 2], [1])
            Ia = H_S + von_neumann_entropy(rho_R_a) - von_neumann_entropy(rho_SR_a)

            rho_SR_b = partial_trace(rho_SR, dims_SR, [0, 2])
            rho_R_b = partial_trace(rho_SR_b, [d_S, 2], [1])
            Ib = H_S + von_neumann_entropy(rho_R_b) - von_neumann_entropy(rho_SR_b)

            rho_SR_ab = partial_trace(rho_SR, dims_SR, [0, 1, 2])
            rho_R_ab = partial_trace(rho_SR_ab, [d_S, 2, 2], [1, 2])
            Iab = H_S + von_neumann_entropy(rho_R_ab) - von_neumann_entropy(rho_SR_ab)
            I3 = Ia + Ib - Iab
        else:
            I3 = 0.0

        delta = 0.1
        if H_S > 1e-6:
            target = (1.0 - delta) * H_S
            pts = [(0, 0.0)] + [(k, I_k[k]) for k in range(1, N_R + 1)]
            k_delta = None
            for idx in range(len(pts) - 1):
                k0, v0 = pts[idx]
                k1, v1 = pts[idx + 1]
                if v0 <= target <= v1 and v1 > v0 + 1e-12:
                    k_delta = k0 + (target - v0) / (v1 - v0)
                    break
            R_01 = (N_R / k_delta) if (k_delta is not None and k_delta > 0) else 0.0
        else:
            R_01 = 0.0
        return {
            "H_S": H_S,
            "I_1": I1,
            "I_2": I_k.get(2, I1),
            "I_tot": I_k[N_R],
            "I_3": I3,
            "R_01": R_01,
        }

    qd_all = qd_from_rho(rho_SR_all)
    qd_post = qd_from_rho(rho_SR_post)
    return {
        "T_trans": T_trans,
        "unconditional": qd_all,
        "conditional_trans": qd_post,
    }


# ---------------------------------------------------------------------------
# Experiment 1 (KC-B1): Exact Chebyshev Transmission + Wavepacket Spectral Check
# ---------------------------------------------------------------------------
def run_exp1_chebyshev_and_wavepacket():
    print("\n[Exp 1] Lemma 18B.1 & KC-B1: Exact Chebyshev transmission & 1D wavepacket...")
    Omega_C = 20.0
    # 1A: Exact single-frequency check across W in {1, 4, 8, 12} and Pi_br in [0.05, 2.0]
    pi_grid = np.concatenate([np.linspace(0.05, 0.95, 19), [1.0], np.linspace(1.05, 2.0, 20)])
    max_single_freq_err = 0.0
    max_amp_err = 0.0
    crit_checks = []
    for W in [1, 4, 8, 12]:
        for pi_br in pi_grid:
            V = 0.5 * Omega_C * pi_br
            T_num, t_num = exact_T_k_barrier(0.5 * math.pi, V, Omega_C, W)
            u_val = chebyshev_U(W - 1, pi_br)
            T_ana = 1.0 / (1.0 + (pi_br ** 2) * (u_val ** 2))
            max_single_freq_err = max(max_single_freq_err, abs(T_num - T_ana))

            # Verify complex amplitude formula for |pi_br| != 1
            if abs(pi_br - 1.0) > 1e-9:
                if pi_br < 1.0:
                    kp = math.acos(pi_br)
                    t_ana = np.exp(-0.5j * math.pi * W) / (
                        math.cos(W * kp) - 1j * math.sin(W * kp) / math.sin(kp)
                    )
                else:
                    kap = math.acosh(pi_br)
                    t_ana = np.exp(-0.5j * math.pi * W) / (
                        math.cosh(W * kap) - 1j * math.sinh(W * kap) / math.sinh(kap)
                    )
                max_amp_err = max(max_amp_err, abs(t_num - t_ana))
            else:
                crit_checks.append(
                    {"W": W, "T_num": T_num, "T_crit_ana": 1.0 / (1.0 + W ** 2), "err": abs(T_num - 1.0 / (1.0 + W ** 2))}
                )

    print(
        f"  Single-frequency exact match (W=1,4,8,12): max |T_num - T_ana| = {max_single_freq_err:.2e}, "
        f"max |t_num - t_ana| = {max_amp_err:.2e}"
    )

    # 1B: Dynamical Gaussian wavepacket transmission vs exact k-space spectral integral
    # Extended chain d_C=400, t_eval=150/v_g eliminates critical-point slow-light dwell trapping
    d_C = 400
    m0 = 160.0
    m1 = 190
    W = 12
    post_start = m1 + W  # 202
    sigma_C = 4.0
    H_C = build_tight_binding_clock(d_C, Omega_C)
    psi0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    v_g = 0.5 * Omega_C  # 10.0 sites/t
    t_eval = 150.0 / v_g

    # k-space weights of psi0 (on continuous k in (0, pi))
    k_grid = np.linspace(0.05, math.pi - 0.05, 800)
    dk = k_grid[1] - k_grid[0]
    ms = np.arange(d_C, dtype=float)
    psi_k = np.exp(-1j * np.outer(k_grid, ms)) @ psi0 / math.sqrt(2.0 * math.pi)
    weight_k = np.abs(psi_k) ** 2
    weight_k /= np.sum(weight_k) * dk

    Pi_win = sparse.diags(
        [1.0 if m1 <= m < m1 + W else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )

    pkt_rows = []
    max_pkt_vs_spec_err = 0.0
    max_p_trapped = 0.0
    for pi_br in [0.1, 0.3, 0.5, 0.7, 0.85, 1.0, 1.15, 1.4, 1.8]:
        V = 0.5 * Omega_C * pi_br
        H = H_C + V * Pi_win
        psi_t = expm_multiply(-1j * H * t_eval, psi0)
        T_dyn = float(np.sum(np.abs(psi_t[post_start:]) ** 2))
        R_dyn = float(np.sum(np.abs(psi_t[:m1]) ** 2))
        P_trapped = float(np.sum(np.abs(psi_t[m1:post_start]) ** 2))
        max_p_trapped = max(max_p_trapped, P_trapped)
        # Spectral integral
        T_k_vals = np.array([exact_T_k_barrier(k, V, Omega_C, W)[0] for k in k_grid])
        T_spec = float(np.sum(weight_k * T_k_vals) * dk)
        err_abs = abs(T_dyn - T_spec)
        max_pkt_vs_spec_err = max(max_pkt_vs_spec_err, err_abs)
        pkt_rows.append(
            {
                "Pi_br": pi_br,
                "T_dyn": T_dyn,
                "R_dyn": R_dyn,
                "P_trapped_in_win": P_trapped,
                "T_spectral": T_spec,
                "abs_err": err_abs,
                "T_single_k0": 1.0 / (1.0 + (pi_br ** 2) * (chebyshev_U(W - 1, pi_br) ** 2)),
            }
        )
        print(
            f"  Pi_br={pi_br:4.2f}: T_dyn={T_dyn:.5f}, T_spec={T_spec:.5f}, "
            f"|diff|={err_abs:.5f}, R_dyn={R_dyn:.5f}, P_trap={P_trapped:.5f}"
        )

    return {
        "max_single_freq_T_err": max_single_freq_err,
        "max_single_freq_amp_err": max_amp_err,
        "critical_point_checks": crit_checks,
        "wavepacket_vs_spectral": pkt_rows,
        "max_pkt_vs_spec_abs_err": max_pkt_vs_spec_err,
        "max_P_trapped_in_win": max_p_trapped,
    }


# ---------------------------------------------------------------------------
# Experiment 2 (KC-B2 Part A): Sub-Barrier Conditional Transmitted Pi_br^4
# ---------------------------------------------------------------------------
def run_exp2_subbarrier_dispersive_decoherence():
    print("\n[Exp 2] Lemma 18B.2 & KC-B2(A): Conditional transmitted Pi_br^4 dispersive scaling...")
    d_C = 160
    Omega_C = 20.0
    m0 = 45.0
    m1 = 70
    W = 12
    post_start = m1 + W
    sigma_C = 4.0
    v_g = 0.5 * Omega_C
    t_eval = 55.0 / v_g

    H_C = build_tight_binding_clock(d_C, Omega_C)
    psi0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    Pi_win = sparse.diags(
        [1.0 if m1 <= m < m1 + W else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )

    psi_free = expm_multiply(-1j * H_C * t_eval, psi0)
    psi_free_tr = psi_free[post_start:] / np.linalg.norm(psi_free[post_start:])
    ms_post = np.arange(post_start, d_C, dtype=float)
    m_free_mean = float(np.sum(ms_post * np.abs(psi_free_tr) ** 2))

    pi_vals = [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    rows = []
    for pi_br in pi_vals:
        V = 0.5 * Omega_C * pi_br
        psi_sc = expm_multiply(-1j * (H_C + V * Pi_win) * t_eval, psi0)
        T_dyn = float(np.sum(np.abs(psi_sc[post_start:]) ** 2))
        psi_tr = psi_sc[post_start:] / math.sqrt(T_dyn)

        ov_trans = abs(complex(np.vdot(psi_free_tr, psi_tr)))
        gamma_disp = float(-math.log(max(ov_trans, 1e-15)))

        ov_full = abs(complex(np.vdot(psi_free, psi_sc)))
        gamma_full = float(-math.log(max(ov_full, 1e-15)))

        m_sc_mean = float(np.sum(ms_post * np.abs(psi_tr) ** 2))
        lag_num = m_free_mean - m_sc_mean
        lag_ana = W * (1.0 / math.sqrt(1.0 - pi_br ** 2) - 1.0)
        gamma_ana = (lag_ana ** 2) / (8.0 * sigma_C ** 2)
        gamma_lead = (W ** 2) * (pi_br ** 4) / (32.0 * sigma_C ** 2)

        rows.append(
            {
                "Pi_br": pi_br,
                "T_dyn": T_dyn,
                "Gamma_disp_cond_trans": gamma_disp,
                "Gamma_ana_exact_lag": gamma_ana,
                "Gamma_ana_leading_pi4": gamma_lead,
                "Gamma_full_unprojected": gamma_full,
                "lag_num": lag_num,
                "lag_ana": lag_ana,
            }
        )
        print(
            f"  Pi_br={pi_br:.2f}: Gamma_trans={gamma_disp:.6f} (ana={gamma_ana:.6f}, lead={gamma_lead:.6f}), "
            f"Gamma_full={gamma_full:.6f}, lag={lag_num:.4f} (ana={lag_ana:.4f})"
        )

    # Fit log-log slopes on [0.15, 0.45] and [0.10, 0.50]
    def fit_slope(subset, key):
        xs = np.log([r["Pi_br"] for r in subset])
        ys = np.log([r[key] for r in subset])
        slope, intercept = np.polyfit(xs, ys, 1)
        return float(slope)

    sub_mid = [r for r in rows if 0.15 <= r["Pi_br"] <= 0.45]
    slope_trans_mid = fit_slope(sub_mid, "Gamma_disp_cond_trans")
    slope_trans_all = fit_slope(rows, "Gamma_disp_cond_trans")
    slope_full_mid = fit_slope(sub_mid, "Gamma_full_unprojected")
    print(
        f"  Power-law slope [0.15, 0.45]: cond_trans = {slope_trans_mid:.3f} "
        f"(all [0.10, 0.50]: {slope_trans_all:.3f}; theory: 4.0) vs full_unprojected = {slope_full_mid:.3f} (FP ~2.0)"
    )

    return {
        "rows": rows,
        "slope_cond_trans_015_045": slope_trans_mid,
        "slope_cond_trans_010_050": slope_trans_all,
        "slope_full_unprojected_015_045": slope_full_mid,
    }


# ---------------------------------------------------------------------------
# Experiment 3 (KC-B2 Part B & Theorem 18B): Autonomous Post-Window Latching
#               Step Transmission T_step, Double-Sided kappa Window, SQL vs Linear
# ---------------------------------------------------------------------------
def run_exp3_autonomous_latching_and_scaling():
    print("\n[Exp 3] Theorem 18B & KC-B2(B): Autonomous post-window latching H_stab & SQL vs linear...")

    # 3A: Exact 1D tight-binding downward step transmission T_step(Pi_latch)
    d_C_1d = 160
    Omega_C_1d = 20.0
    m0_1d, m_step = 45.0, 75
    sigma_C_1d = 4.0
    H_C_1d = build_tight_binding_clock(d_C_1d, Omega_C_1d)
    psi0_1d = gaussian_clock_packet(d_C_1d, m0_1d, sigma_C_1d, k0=0.5 * math.pi)
    Pi_post_1d = sparse.diags(
        [1.0 if m >= m_step else 0.0 for m in range(d_C_1d)], format="csc", dtype=complex
    )
    t_step_eval = 55.0 / (0.5 * Omega_C_1d)
    step_rows = []
    for pi_latch in [0.0, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.15, 1.3]:
        V_step = -0.5 * Omega_C_1d * pi_latch
        psi_t = expm_multiply(-1j * (H_C_1d + V_step * Pi_post_1d) * t_step_eval, psi0_1d)
        T_dyn = float(np.sum(np.abs(psi_t[m_step:]) ** 2))
        if pi_latch < 1.0:
            s = math.sqrt(1.0 - pi_latch ** 2)
            T_ana = 2.0 * s / (1.0 + s)
        else:
            T_ana = 0.0
        step_rows.append({"Pi_latch": pi_latch, "T_dyn": T_dyn, "T_step_ana": T_ana})
    print(
        "  1D step check T_step: "
        + ", ".join(f"Pi={r['Pi_latch']:.2f}:{r['T_dyn']:.3f}({r['T_step_ana']:.3f})" for r in step_rows[::2])
    )

    # 3B: Full many-body S(1) x R(N_R=4) x C(d_C=100) autonomous latching kappa-scan
    # with zero-uniform-bias all-to-all disordered Z2-symmetric scrambler (seed=123)
    N_S = 1
    N_R = 4
    d_C = 100
    Omega_C = 32.0
    v_g = 0.5 * Omega_C  # 16.0 sites/t
    m0 = 12.0
    sigma_C = 2.2
    m1 = 18
    W = 5
    post_start = m1 + W  # 23
    J_scr = 0.70
    theta_imp = 0.5 * math.pi
    g = theta_imp * Omega_C / (2.0 * W)  # 5.0265 (Pi_br_typ = g*2/32 = 0.314)

    kappa_min_th = J_scr / (4.0 * (N_R - 1))  # 0.0583
    kappa_max_th = Omega_C / (2.0 * (N_R ** 2))  # 1.0000

    G_R, M_R, H_scr, psi_R0_y, _ = build_register_ops_sparse(N_R, seed=123)
    M_R_sq = M_R @ M_R
    M_diag = M_R.diagonal().real
    mask_ptr = np.abs(M_diag) >= (N_R - 0.5)  # |M_R| = N_R classical pointer sector
    mask_err = ~mask_ptr                       # |M_R| < N_R error/garbage sectors

    H_C = build_tight_binding_clock(d_C, Omega_C)
    Pi_win = sparse.diags(
        [1.0 if m1 <= m < post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )
    Pi_post = sparse.diags(
        [1.0 if m >= post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )
    I_S = I2_sp
    I_R = sparse.eye(2 ** N_R, format="csc", dtype=complex)
    I_C = sparse.eye(d_C, format="csc", dtype=complex)

    H_base = (
        J_scr * sp_kron_list([I_S, H_scr, I_C])
        + sp_kron_list([I_S, I_R, H_C])
        + g * sp_kron_list([SZ_sp, G_R, Pi_win])
    )
    H_latch_unit = -sp_kron_list([I_S, M_R_sq, Pi_post])

    plus_x_S = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    ket0_S = np.array([1.0, 0.0], dtype=complex)
    psi_C0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    psi0_sup = kron_vec_list([plus_x_S, psi_R0_y, psi_C0])
    psi0_b0 = kron_vec_list([ket0_S, psi_R0_y, psi_C0])

    t_eval = 4.0
    M_R_full = sp_kron_list([I_S, M_R, Pi_post])
    M_R_all = sp_kron_list([I_S, M_R, I_C])

    kappa_grid = [0.0, 0.05, 0.15, 0.30, 0.50, 0.75, 1.00, 1.25, 1.60]
    kappa_rows = []
    for kappa in kappa_grid:
        H_tot = H_base + kappa * H_latch_unit
        psi_sup_t = expm_multiply(-1j * H_tot * t_eval, psi0_sup)
        psi_b0_t = expm_multiply(-1j * H_tot * t_eval, psi0_b0)
        obj = compute_SR_objectivity_metrics(psi_sup_t, N_S, N_R, d_C, post_start)
        T_tr = obj["T_trans"]

        # Sector-resolved transmission (Corollary 18B.3: backaction anti-selection filter)
        psi_3 = psi_sup_t.reshape((2, 2 ** N_R, d_C))
        T_ptr = float(np.sum(np.abs(psi_3[:, mask_ptr, post_start:]) ** 2))
        T_garb = float(np.sum(np.abs(psi_3[:, mask_err, post_start:]) ** 2))

        mag_post_raw = float(np.vdot(psi_b0_t, M_R_full @ psi_b0_t).real / N_R)
        mag_post_cond = mag_post_raw / T_tr if T_tr > 1e-6 else 0.0
        mag_all = float(np.vdot(psi_b0_t, M_R_all @ psi_b0_t).real / N_R)

        row = {
            "kappa": kappa,
            "Pi_latch": 2.0 * kappa * (N_R ** 2) / Omega_C,
            "T_trans": T_tr,
            "T_pointer_Mmax": T_ptr,
            "T_garbage_err": T_garb,
            "I_1_uncond": obj["unconditional"]["I_1"],
            "I_3_uncond": obj["unconditional"]["I_3"],
            "R_01_uncond": obj["unconditional"]["R_01"],
            "I_1_cond": obj["conditional_trans"]["I_1"],
            "I_3_cond": obj["conditional_trans"]["I_3"],
            "R_01_cond": obj["conditional_trans"]["R_01"],
            "persistent_score_T_times_I1": T_tr * obj["conditional_trans"]["I_1"],
            "persistent_score_T_times_R01": T_tr * obj["conditional_trans"]["R_01"],
            "mag_post_raw": mag_post_raw,
            "mag_post_cond": mag_post_cond,
            "mag_all": mag_all,
        }
        kappa_rows.append(row)
        print(
            f"  kappa={kappa:5.2f} (Pi_L={row['Pi_latch']:4.2f}): T={T_tr:.3f} "
            f"[ptr={T_ptr:.3f}, err={T_garb:.3f}], I1_c={row['I_1_cond']:.3f}, "
            f"I3_c={row['I_3_cond']:+.3f}, T*I1_c={row['persistent_score_T_times_I1']:.3f}, "
            f"mag_post={mag_post_raw:+.3f}"
        )

    # Strict 4-clause physical KC-B2(b) double-sided window check (Corollary 18B.3):
    low_row = kappa_rows[0]  # kappa = 0.0
    mid_rows = [r for r in kappa_rows if 0.10 <= r["kappa"] <= 0.75]
    peak_row = max(mid_rows, key=lambda r: r["persistent_score_T_times_I1"])
    high_row = kappa_rows[-1]  # kappa = 1.60 > kappa_max = 1.00

    cond1_peak = bool(peak_row["T_trans"] > 0.85 and peak_row["I_3_cond"] > 0.20)
    cond2_ends_neg_I3 = bool(low_row["I_3_cond"] < 0.0 and high_row["I_3_cond"] < 0.0)
    cond3_ptr_blocked = bool(high_row["T_pointer_Mmax"] < 0.05)
    cond4_peak_contrast = bool(
        peak_row["persistent_score_T_times_I1"] > low_row["persistent_score_T_times_I1"] + 0.15
        and peak_row["persistent_score_T_times_I1"] > high_row["persistent_score_T_times_I1"] + 0.40
    )
    double_sided_pass = bool(cond1_peak and cond2_ends_neg_I3 and cond3_ptr_blocked and cond4_peak_contrast)
    print(
        f"  Strict KC-B2(b) check (th [{kappa_min_th:.3f}, {kappa_max_th:.3f}]): "
        f"cond1_peak={cond1_peak} (T={peak_row['T_trans']:.3f}, I3_c={peak_row['I_3_cond']:+.3f}), "
        f"cond2_ends_I3<0={cond2_ends_neg_I3} (low={low_row['I_3_cond']:+.3f}, high={high_row['I_3_cond']:+.3f}), "
        f"cond3_ptr<0.05={cond3_ptr_blocked} (T_ptr={high_row['T_pointer_Mmax']:.4f}), "
        f"cond4_contrast={cond4_peak_contrast} (low={low_row['persistent_score_T_times_I1']:.3f} -> "
        f"peak({peak_row['kappa']:.2f})={peak_row['persistent_score_T_times_I1']:.3f} -> "
        f"high={high_row['persistent_score_T_times_I1']:.3f}) => {'PASS' if double_sided_pass else 'FAIL'}"
    )

    # 3C: Transient SQL (sqrt(N_R)) vs Persistent Linear (N_R) Scaling across N_R = 2, 4, 6
    # Measure critical clock bandwidth Omega_C*(N_R) where:
    #  - Transient (kappa=0, fixed g=1.0, W=6): T_trans crosses 0.5 (should scale as sqrt(N_R)!)
    #  - Persistent (kappa = 2*kappa_min = J_scr/(2*(N_R-1)), fixed J_scr=0.5): T_step crosses 0.5
    #    (analytic: Pi_latch* = sqrt(1 - (1/3)^2) = sqrt(8)/3 => Omega_C* = 2*kappa*N_R^2 / Pi_latch* ~ N_R!)
    scaling_rows = []
    d_C_sc = 64
    m0_sc, m1_sc, W_sc = 14.0, 26, 6
    post_sc = m1_sc + W_sc
    sigma_sc = 2.5
    psi_C0_sc = gaussian_clock_packet(d_C_sc, m0_sc, sigma_sc, k0=0.5 * math.pi)
    Pi_win_sc = sparse.diags(
        [1.0 if m1_sc <= m < post_sc else 0.0 for m in range(d_C_sc)], format="csc", dtype=complex
    )
    Pi_post_sc = sparse.diags(
        [1.0 if m >= post_sc else 0.0 for m in range(d_C_sc)], format="csc", dtype=complex
    )

    for nr in [2, 4, 6]:
        # Transient threshold: in eigenbasis of G_R = 0.5*sum X_a^L, eigenvalues are m_x in [-nr/2..nr/2]
        # with binomial weights C(nr, k)/2^nr! That lets us compute EXACT multi-qubit T_trans(Omega_C)
        # via independent 1D chain evolutions in milliseconds even for N_R = 6, 8, 12!
        g_fix = 2.0
        def trans_T_transient(Om):
            H_c = build_tight_binding_clock(d_C_sc, Om)
            t_ev = 28.0 / (0.5 * Om)
            T_tot = 0.0
            for k in range(nr + 1):
                w_k = math.comb(nr, k) / (2.0 ** nr)
                mu = k - 0.5 * nr
                V = g_fix * mu
                psi_t = expm_multiply(-1j * (H_c + V * Pi_win_sc) * t_ev, psi_C0_sc)
                T_tot += w_k * float(np.sum(np.abs(psi_t[post_sc:]) ** 2))
            return T_tot

        # Binary search for T_trans(Om) = 0.5
        lo, hi = 0.2, 20.0
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if trans_T_transient(mid) < 0.5:
                lo = mid
            else:
                hi = mid
        Om_trans_crit = 0.5 * (lo + hi)

        # Persistent threshold: kappa = 2 * kappa_min = J_scr / (2*(nr - 1)) with J_scr = 1.0
        # Clock hits step V_latch = -kappa * nr^2
        kap_nr = 1.0 / (2.0 * (nr - 1))
        V_latch = -kap_nr * (nr ** 2)
        def trans_T_persist(Om):
            H_c = build_tight_binding_clock(d_C_sc, Om)
            t_ev = 28.0 / (0.5 * Om)
            psi_t = expm_multiply(-1j * (H_c + V_latch * Pi_post_sc) * t_ev, psi_C0_sc)
            return float(np.sum(np.abs(psi_t[post_sc:]) ** 2))

        lo, hi = 0.2, 40.0
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if trans_T_persist(mid) < 0.5:
                lo = mid
            else:
                hi = mid
        Om_pers_crit = 0.5 * (lo + hi)
        scaling_rows.append(
            {
                "N_R": nr,
                "Omega_C_transient_T05": Om_trans_crit,
                "Omega_C_transient_over_sqrtNR": Om_trans_crit / math.sqrt(nr),
                "Omega_C_persistent_T05": Om_pers_crit,
                "Omega_C_persistent_over_NR": Om_pers_crit / nr,
                "Omega_C_persistent_analytic": 2.0 * abs(V_latch) / (math.sqrt(8.0) / 3.0),
            }
        )
        print(
            f"  Scaling N_R={nr}: Om_trans*={Om_trans_crit:.3f} (Om*/sqrt(N_R)={Om_trans_crit/math.sqrt(nr):.3f}) | "
            f"Om_pers*={Om_pers_crit:.3f} (Om*/N_R={Om_pers_crit/nr:.3f})"
        )

    # Also extend exact binomial SQL vs Linear check to N_R = 8, 12 for crystal-clear exponent fit!
    for nr in [8, 12]:
        g_fix = 2.0
        def trans_T_transient(Om):
            H_c = build_tight_binding_clock(d_C_sc, Om)
            t_ev = 28.0 / (0.5 * Om)
            T_tot = 0.0
            for k in range(nr + 1):
                w_k = math.comb(nr, k) / (2.0 ** nr)
                mu = k - 0.5 * nr
                psi_t = expm_multiply(-1j * (H_c + g_fix * mu * Pi_win_sc) * t_ev, psi_C0_sc)
                T_tot += w_k * float(np.sum(np.abs(psi_t[post_sc:]) ** 2))
            return T_tot
        lo, hi = 0.2, 30.0
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if trans_T_transient(mid) < 0.5:
                lo = mid
            else:
                hi = mid
        Om_tr = 0.5 * (lo + hi)
        kap_nr = 1.0 / (2.0 * (nr - 1))
        V_latch = -kap_nr * (nr ** 2)
        def trans_T_persist(Om):
            H_c = build_tight_binding_clock(d_C_sc, Om)
            t_ev = 28.0 / (0.5 * Om)
            psi_t = expm_multiply(-1j * (H_c + V_latch * Pi_post_sc) * t_ev, psi_C0_sc)
            return float(np.sum(np.abs(psi_t[post_sc:]) ** 2))
        lo, hi = 0.2, 60.0
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if trans_T_persist(mid) < 0.5:
                lo = mid
            else:
                hi = mid
        Om_pe = 0.5 * (lo + hi)
        scaling_rows.append(
            {
                "N_R": nr,
                "Omega_C_transient_T05": Om_tr,
                "Omega_C_transient_over_sqrtNR": Om_tr / math.sqrt(nr),
                "Omega_C_persistent_T05": Om_pe,
                "Omega_C_persistent_over_NR": Om_pe / nr,
                "Omega_C_persistent_analytic": 2.0 * abs(V_latch) / (math.sqrt(8.0) / 3.0),
            }
        )
        print(
            f"  Scaling N_R={nr:2d}: Om_trans*={Om_tr:.3f} (Om*/sqrt(N_R)={Om_tr/math.sqrt(nr):.3f}) | "
            f"Om_pers*={Om_pe:.3f} (Om*/N_R={Om_pe/nr:.3f})"
        )

    nrs_fit = np.array([r["N_R"] for r in scaling_rows if r["N_R"] >= 4], dtype=float)
    slope_sql = float(np.polyfit(np.log(nrs_fit), np.log([r["Omega_C_transient_T05"] for r in scaling_rows if r["N_R"] >= 4]), 1)[0])
    slope_lin = float(np.polyfit(np.log(nrs_fit), np.log([r["Omega_C_persistent_T05"] for r in scaling_rows if r["N_R"] >= 4]), 1)[0])
    print(f"  Bandwidth scaling exponents (N_R=4..12): transient SQL = {slope_sql:.3f} (th 0.50), persistent = {slope_lin:.3f} (th ~1.00)")

    return {
        "step_transmission_1d": step_rows,
        "kappa_min_theory": kappa_min_th,
        "kappa_max_theory": kappa_max_th,
        "kappa_scan_NR4": kappa_rows,
        "double_sided_kappa_window_pass": double_sided_pass,
        "double_sided_subclauses": {
            "cond1_peak": cond1_peak,
            "cond2_ends_neg_I3": cond2_ends_neg_I3,
            "cond3_ptr_blocked": cond3_ptr_blocked,
            "cond4_peak_contrast": cond4_peak_contrast,
        },
        "sql_vs_linear_scaling": scaling_rows,
        "slope_transient_sql": slope_sql,
        "slope_persistent_linear": slope_lin,
    }


# ---------------------------------------------------------------------------
# Experiment 4: Inverted-U Habitable Window in g & N_S in {1, 2} Block Scaling
# ---------------------------------------------------------------------------
def run_exp4_inverted_u_and_NS_scaling():
    print("\n[Exp 4] Theorem 18B: Inverted-U habitable window in g & N_S=1,2 block scaling...")
    N_S = 1
    N_R = 4
    d_C = 80
    Omega_C = 20.0
    v_g = 0.5 * Omega_C
    m0, sigma_C, m1 = 12.0, 2.2, 20
    J_scr = 0.45
    kappa = 0.20  # safely inside [0.0375, 0.625]
    G_R, M_R, H_scr, psi_R0_y, _ = build_register_ops_sparse(N_R)
    M_R_sq = M_R @ M_R
    H_C = build_tight_binding_clock(d_C, Omega_C)
    I_R = sparse.eye(2 ** N_R, format="csc", dtype=complex)
    I_C = sparse.eye(d_C, format="csc", dtype=complex)
    plus_x_S = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    psi_C0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    psi0_sup = kron_vec_list([plus_x_S, psi_R0_y, psi_C0])

    # Sweep W from wide/weak-g (scrambling Phase III) to narrow/strong-g (clock-stall Phase IV)
    # fixing theta_imp = 2*g*W/Omega_C = pi/2 => g = pi*Omega_C/(4*W)
    inv_u_rows = []
    for W in [28, 18, 12, 8, 5, 3, 2, 1]:
        g = (0.5 * math.pi) * Omega_C / (2.0 * W)
        Pi_br_typ = g * math.sqrt(N_R) / Omega_C
        Pi_scr = J_scr / g
        post_start = m1 + W
        Pi_win = sparse.diags(
            [1.0 if m1 <= m < post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
        )
        Pi_post = sparse.diags(
            [1.0 if m >= post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
        )
        H_tot = (
            J_scr * sp_kron_list([I2_sp, H_scr, I_C])
            - kappa * sp_kron_list([I2_sp, M_R_sq, Pi_post])
            + sp_kron_list([I2_sp, I_R, H_C])
            + g * sp_kron_list([SZ_sp, G_R, Pi_win])
        )
        t_eval = (post_start - m0 + 18.0) / v_g
        psi_t = expm_multiply(-1j * H_tot * t_eval, psi0_sup)
        obj = compute_SR_objectivity_metrics(psi_t, N_S, N_R, d_C, post_start)
        row = {
            "W": W,
            "g": g,
            "Pi_br_typ": Pi_br_typ,
            "Pi_scr": Pi_scr,
            "T_trans": obj["T_trans"],
            "I_1_uncond": obj["unconditional"]["I_1"],
            "I_3_uncond": obj["unconditional"]["I_3"],
            "R_01_uncond": obj["unconditional"]["R_01"],
            "T_times_I1_cond": obj["T_trans"] * obj["conditional_trans"]["I_1"],
        }
        inv_u_rows.append(row)
        print(
            f"  W={W:2d}, g={g:5.2f} (Pi_br={Pi_br_typ:4.2f}, Pi_scr={Pi_scr:4.2f}): "
            f"T={row['T_trans']:.3f}, I1_u={row['I_1_uncond']:.3f}, "
            f"I3_u={row['I_3_uncond']:+.3f}, T*I1_c={row['T_times_I1_cond']:.3f}"
        )

    # N_S in {1, 2} block-coded scaling test at fixed Pi_S = N_R / N_S = 2
    # with FIXED nonzero system self-evolution omega_S = 1.0 (breaks H_tot*t_ev invariance!)
    ns_rows = []
    omega_S_blk = 1.0
    d_C_ns = 72
    m0_ns, sigma_ns, m1_ns = 12.0, 2.5, 22
    psi_C0_ns = gaussian_clock_packet(d_C_ns, m0_ns, sigma_ns, k0=0.5 * math.pi)

    # Compare at fixed omega_S = 1.0 & fixed Pi_S = 2:
    #  (1) N_S=1, N_R=2, W=6, Om=16.0 (baseline: tau_win=0.75, Pi_br=0.185)
    #  (2) N_S=2, N_R=4, W=8, Om=16.0 (UNSCALED Om -> tau_win=1.00 worsens fidelity)
    #  (3) N_S=2, N_R=4, W=8, Om=21.33 (SQL-scaled Om=16*8/6 -> recovers tau_win=0.75 & Pi_br~0.196!)
    #  (4) N_S=2, N_R=4, W=8, Om=32.0 (Linear-scaled Om=32 -> shorter tau_win=0.50, even higher fidelity!)
    blk_configs = [
        ("NS1_baseline", 1, 2, 6, 16.0),
        ("NS2_unscaled_Om", 2, 4, 8, 16.0),
        ("NS2_SQL_scaled_Om", 2, 4, 8, 16.0 * (8.0 / 6.0)),
        ("NS2_linear_scaled_Om", 2, 4, 8, 32.0),
    ]
    for label, ns, nr, W_ns, Om in blk_configs:
        post_ns = m1_ns + W_ns
        Pi_win_ns = sparse.diags(
            [1.0 if m1_ns <= m < post_ns else 0.0 for m in range(d_C_ns)], format="csc", dtype=complex
        )
        d_S = 2 ** ns
        d_R = 2 ** nr
        g_ns = (0.5 * math.pi) * Om / (2.0 * W_ns)
        H_C_ns = build_tight_binding_clock(d_C_ns, Om)
        I_S_ns = sparse.eye(d_S, format="csc", dtype=complex)
        I_R_ns = sparse.eye(d_R, format="csc", dtype=complex)
        I_C_ns = sparse.eye(d_C_ns, format="csc", dtype=complex)

        # Fixed nonzero H_S = (omega_S/2) * sum_a sigma_a^x (does not commute with sigma_a^z!)
        H_S_ns = sparse.csc_matrix((d_S, d_S), dtype=complex)
        for a in range(ns):
            ops_sx = [I2_sp] * ns
            ops_sx[a] = SX_sp
            H_S_ns += 0.5 * omega_S_blk * sp_kron_list(ops_sx)

        H_int_ns = sparse.csc_matrix((d_S * d_R * d_C_ns, d_S * d_R * d_C_ns), dtype=complex)
        blk = nr // ns
        for a in range(ns):
            ops_s = [I2_sp] * ns
            ops_s[a] = SZ_sp
            Za_S = sp_kron_list(ops_s)
            G_blk = sparse.csc_matrix((d_R, d_R), dtype=complex)
            for b in range(a * blk, (a + 1) * blk):
                ops_r = [I2_sp] * nr
                ops_r[b] = SX_sp
                G_blk += 0.5 * sp_kron_list(ops_r)
            H_int_ns += g_ns * sp_kron_list([Za_S, G_blk, Pi_win_ns])

        H_tot_ns = (
            sp_kron_list([H_S_ns, I_R_ns, I_C_ns])
            + sp_kron_list([I_S_ns, I_R_ns, H_C_ns])
            + H_int_ns
        )
        # Initialize S in |+x>^{otimes ns} (eigenstate of H_S so pre-window flight is stationary!)
        # wait: |+x> is eigenstate of SX, so under H_S=(w/2)SX it has zero pre-window drift,
        # while inside window SZ flips |+x> <-> |-x> competing directly with H_S!
        plus_x_ns = kron_vec_list([np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)] * ns)
        plus_y_nr = kron_vec_list([np.array([1.0, 1j], dtype=complex) / math.sqrt(2.0)] * nr)
        psi0_ns = kron_vec_list([plus_x_ns, plus_y_nr, psi_C0_ns])
        t_ev = (post_ns - m0_ns + 18.0) / (0.5 * Om)
        psi_t_ns = expm_multiply(-1j * H_tot_ns * t_ev, psi0_ns)
        obj_ns = compute_SR_objectivity_metrics(psi_t_ns, ns, nr, d_C_ns, post_ns)
        Pi_br_ns = g_ns * math.sqrt(nr) / Om
        I_copy = obj_ns["conditional_trans"]["I_2"] if ns == 2 else obj_ns["conditional_trans"]["I_1"]
        H_S_val = obj_ns["conditional_trans"]["H_S"]
        I_copy_frac = I_copy / max(H_S_val, 1e-12)
        rec = {
            "label": label,
            "omega_S": omega_S_blk,
            "N_S": ns,
            "N_R": nr,
            "W": W_ns,
            "Pi_S": nr / ns,
            "Omega_C": Om,
            "omega_S_tau_win": omega_S_blk * (2.0 * W_ns / Om),
            "Pi_br_typ": Pi_br_ns,
            "T_trans": obj_ns["T_trans"],
            "H_S": H_S_val,
            "I_per_copy_cond": I_copy,
            "I_copy_over_HS": I_copy_frac,
            "R_01_cond_linear_interp": obj_ns["conditional_trans"]["R_01"],
        }
        ns_rows.append(rec)
        print(
            f"  Block scaling {label:20s} (N_S={ns}, N_R={nr}, W={W_ns}, Om={Om:5.2f}, "
            f"wS*tau={rec['omega_S_tau_win']:.2f}, Pi_br={Pi_br_ns:.3f}): "
            f"T={rec['T_trans']:.4f}, I_copy/H_S={I_copy_frac:.4f} ({I_copy:.4f}/{H_S_val:.3f})"
        )

    return {"inverted_u_g_scan": inv_u_rows, "NS_block_scaling": ns_rows}


# ---------------------------------------------------------------------------
# Experiment 5 (Lemma 18B.2): Asymmetric Bright/Dark Readout Bimodal Clock Delay
# ---------------------------------------------------------------------------
def run_exp5_asymmetric_bimodal_delay():
    print("\n[Exp 5] Lemma 18B.2: Asymmetric |1><1|_S bright/dark readout bimodal clock delay...")
    N_R = 4
    d_C = 100
    Omega_C = 20.0
    v_g = 0.5 * Omega_C
    m0, sigma_C, m1, W = 25.0, 3.0, 42, 10
    post_start = m1 + W  # 52
    t_eval = 42.0 / v_g  # free center reaches m = 67 (15 past post_start, 33 from right edge)

    G_R, _, _, _, psi_R0_z = build_register_ops_sparse(N_R)
    H_C = build_tight_binding_clock(d_C, Omega_C)
    Pi_win = sparse.diags(
        [1.0 if m1 <= m < post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )
    I_R = sparse.eye(2 ** N_R, format="csc", dtype=complex)
    psi_C0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    plus_x_S = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    psi0 = kron_vec_list([plus_x_S, psi_R0_z, psi_C0])
    ms_all = np.arange(d_C, dtype=float)
    ms_post = np.arange(post_start, d_C, dtype=float)

    rows = []
    for pi_br_typ in [0.20, 0.40, 0.60, 0.80, 1.10]:
        # Pi_br_typ = g * sqrt(N_R) / Omega_C => g = pi_br_typ * Omega_C / sqrt(N_R)
        g = pi_br_typ * Omega_C / math.sqrt(N_R)
        H_tot = (
            sp_kron_list([I2_sp, I_R, H_C])
            + g * sp_kron_list([P1_sp, G_R, Pi_win])
        )
        psi_t = expm_multiply(-1j * H_tot * t_eval, psi0)
        # Reshape as (2 [S], 2^N_R [R], d_C [C])
        psi_3 = psi_t.reshape((2, 2 ** N_R, d_C))
        P_m_0 = np.sum(np.abs(psi_3[0]) ** 2, axis=0) * 2.0  # conditional on |0>_S (prob 0.5)
        P_m_1 = np.sum(np.abs(psi_3[1]) ** 2, axis=0) * 2.0  # conditional on |1>_S (prob 0.5)

        T0 = float(np.sum(P_m_0[post_start:]))
        T1 = float(np.sum(P_m_1[post_start:]))
        m0_mean = float(np.sum(ms_post * P_m_0[post_start:]) / max(T0, 1e-12))
        m1_mean = float(np.sum(ms_post * P_m_1[post_start:]) / max(T1, 1e-12))
        delay_trans = m0_mean - m1_mean
        m0_all_mean = float(np.sum(ms_all * P_m_0))
        m1_all_mean = float(np.sum(ms_all * P_m_1))

        # Exact binomial average of sub-barrier analytic lag across G_R eigenvalues
        lag_ana = None
        if pi_br_typ < 0.9:
            lag_sum, w_sum = 0.0, 0.0
            for k in range(N_R + 1):
                mu = abs(k - 0.5 * N_R)
                pi_mu = 2.0 * g * mu / Omega_C
                if pi_mu < 0.99:
                    w_k = math.comb(N_R, k) / (2.0 ** N_R)
                    lag_sum += w_k * W * (1.0 / math.sqrt(1.0 - pi_mu ** 2) - 1.0)
                    w_sum += w_k
            lag_ana = lag_sum / max(w_sum, 1e-12)

        rows.append(
            {
                "Pi_br_typ": pi_br_typ,
                "T_branch0": T0,
                "T_branch1": T1,
                "m_mean_trans_branch0": m0_mean,
                "m_mean_trans_branch1": m1_mean,
                "bimodal_delay_trans_sites": delay_trans,
                "bimodal_delay_ana_approx": lag_ana,
                "m_mean_all_branch0": m0_all_mean,
                "m_mean_all_branch1": m1_all_mean,
            }
        )
        ana_str = f"{lag_ana:.3f}" if lag_ana is not None else "super-barrier"
        print(
            f"  Pi_br={pi_br_typ:.2f}: T0={T0:.4f}, T1={T1:.4f}, "
            f"trans_delay={delay_trans:.3f} sites (ana~{ana_str}), "
            f"all_mean_0={m0_all_mean:.2f} vs 1={m1_all_mean:.2f}"
        )

    return {"rows": rows}


# ---------------------------------------------------------------------------
# Main runner with strict Kill Criteria assertions
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 78)
    print("Stage 18B Exact Verification: Tight-Binding Clock Backaction & Habitable Window")
    print("=" * 78)

    exp1 = run_exp1_chebyshev_and_wavepacket()
    exp2 = run_exp2_subbarrier_dispersive_decoherence()
    exp3 = run_exp3_autonomous_latching_and_scaling()
    exp4 = run_exp4_inverted_u_and_NS_scaling()
    exp5 = run_exp5_asymmetric_bimodal_delay()

    # Evaluate Kill Criteria strictly as locked in §5.2 of theory draft (NO threshold relaxation!)
    kc_b1_single_pass = exp1["max_single_freq_T_err"] <= 1e-10
    kc_b1_pkt_pass = exp1["max_pkt_vs_spec_abs_err"] <= 0.03
    kc_b1_trap_pass = exp1["max_P_trapped_in_win"] < 0.04
    kc_b1_pass = bool(kc_b1_single_pass and kc_b1_pkt_pass and kc_b1_trap_pass)

    slope_disp = exp2["slope_cond_trans_015_045"]
    kc_b2_slope_pass = abs(slope_disp - 4.0) <= 0.5
    kc_b2_kappa_pass = exp3["double_sided_kappa_window_pass"]
    kc_b2_pass = bool(kc_b2_slope_pass and kc_b2_kappa_pass)

    all_pass = bool(kc_b1_pass and kc_b2_pass)

    summary = {
        "stage": "18B",
        "elapsed_sec": round(time.time() - t0, 3),
        "kill_criteria": {
            "KC_B1_PASS": kc_b1_pass,
            "KC_B1_max_single_freq_T_err": exp1["max_single_freq_T_err"],
            "KC_B1_single_freq_threshold": 1e-10,
            "KC_B1_max_pkt_vs_spec_err": exp1["max_pkt_vs_spec_abs_err"],
            "KC_B1_pkt_threshold": 0.03,
            "KC_B1_max_P_trapped_in_win": exp1["max_P_trapped_in_win"],
            "KC_B1_trap_threshold": 0.04,
            "KC_B2_PASS": kc_b2_pass,
            "KC_B2_double_sided_kappa_window_pass": kc_b2_kappa_pass,
            "KC_B2_double_sided_subclauses": exp3["double_sided_subclauses"],
            "KC_B2_cond_trans_disp_slope_015_045": slope_disp,
            "KC_B2_cond_trans_disp_slope_010_050": exp2["slope_cond_trans_010_050"],
            "KC_B2_full_unprojected_slope_contrast": exp2["slope_full_unprojected_015_045"],
            "KC_B2_slope_target": "4.0 +/- 0.5",
            "ALL_PASS": all_pass,
        },
        "exp1_chebyshev_and_wavepacket": exp1,
        "exp2_subbarrier_dispersive_decoherence": exp2,
        "exp3_autonomous_latching_and_scaling": exp3,
        "exp4_inverted_u_and_NS_scaling": exp4,
        "exp5_asymmetric_bimodal_delay": exp5,
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_stage18")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "stage18b_clock_habitable.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n" + "=" * 78)
    print(f"Saved raw results to: {out_path}")
    print(
        f"KC-B1: {'PASS' if kc_b1_pass else 'FAIL'} "
        f"(single-freq err = {exp1['max_single_freq_T_err']:.2e} <= 1e-10, "
        f"wavepacket vs spectral = {exp1['max_pkt_vs_spec_abs_err']*100:.3f}% <= 3%, "
        f"max P_trap = {exp1['max_P_trapped_in_win']:.4f} < 0.04)"
    )
    print(
        f"KC-B2: {'PASS' if kc_b2_pass else 'FAIL'} "
        f"(double-sided kappa window = {kc_b2_kappa_pass}, "
        f"cond-trans disp slope = {slope_disp:.3f} in [3.5, 4.5], "
        f"unprojected contrast = {exp2['slope_full_unprojected_015_045']:.3f})"
    )
    print(f"OVERALL STAGE 18B: {'ALL PASS' if all_pass else 'FAILED - STOP AND AUDIT'}")
    print("=" * 78)

    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
