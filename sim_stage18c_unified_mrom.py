"""
Stage 18C: Unified 3-Body Relational Observer Model (Clock C === Energy-QRF F)
==============================================================================
Exact numerical verification (full sparse Krylov expm_multiply, zero truncation
approximations) of Proposition 18C from:
    papers/scale_relativity/stage18_observer_scale_relativity_theory_draft.md

Total Hilbert space: H_S(2) otimes H_R(2^N_R) otimes H_C(d_C)
Total Hamiltonian (strictly Hermitian, time-independent):
    H_tot^{18C} = (omega_S/2) sigma_S^z + J_scr H_scr^{(R)}
                  - kappa M_R^2 otimes Pi_C^{(post)} + H_C(Omega_C)
                  + g (sigma_S^+ K_C^- + sigma_S^- K_C^+) otimes G_R
    K_C^{+-} = 0.5 * {E_C^{+-}, Pi_C^{(win)}}

Kill Criteria (strictly enforced, raw JSON preserved even on failure):
  - KC-C1: Hermiticity error ||H - H^dagger||_F <= 1e-14 (both general symmetrized
           and tight-binding momentum-kick forms) AND post-evolution total energy
           drift |Delta <H_tot>| <= 1e-12.
  - KC-C2: Scanning clock wavepacket width sigma_C must produce a genuine
           double-sided inverted-U objectivity window (peaking at optimal sigma_C*,
           collapsing at small sigma_C via band-edge/dispersive broadening and at
           large sigma_C via WAY recoil eta_QRF << 1); AND all four phases
           (Phase I WAY-Coherent, Phase II Objective Habitable, Phase III Ownerless
           Scrambled, Phase IV Clock-Stalled/Blocked) must be cleanly realized on
           the exact same 3-body Hamiltonian.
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
# Operators & helpers (consistent with Stage 18A / 18B)
# ---------------------------------------------------------------------------
I2_sp = sparse.eye(2, format="csc", dtype=complex)
SX_sp = sparse.csc_matrix([[0, 1], [1, 0]], dtype=complex)
SY_sp = sparse.csc_matrix([[0, -1j], [1j, 0]], dtype=complex)
SZ_sp = sparse.csc_matrix([[1, 0], [0, -1]], dtype=complex)
SP_sp = 0.5 * (SX_sp + 1j * SY_sp)
SM_sp = 0.5 * (SX_sp - 1j * SY_sp)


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
    J_C = 0.25 * Omega_C
    off = -J_C * np.ones(d_C - 1, dtype=complex)
    return sparse.diags([off, off], offsets=[-1, 1], shape=(d_C, d_C), format="csc")


def gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi):
    ms = np.arange(d_C, dtype=float)
    psi = np.exp(-0.25 * ((ms - m0) ** 2) / (sigma_C ** 2) + 1j * k0 * ms)
    psi /= np.linalg.norm(psi)
    return psi


def build_register_ops_sparse(N_R, seed=123):
    """Same zero-uniform-bias all-to-all disordered Z2-symmetric scrambler as Stage 18B."""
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

    rms = float(sparse.linalg.norm(H_scr, "fro") / math.sqrt(d_R))
    if rms > 1e-15:
        H_scr = H_scr / rms

    plus_y = np.array([1.0, 1j], dtype=complex) / math.sqrt(2.0)
    psi_R0_y = kron_vec_list([plus_y] * N_R)
    return G_R, M_R, H_scr, psi_R0_y


def build_18c_hamiltonian(
    N_R, d_C, Omega_C, omega_S, g, J_scr, kappa, m0, m1, W, delta_k=None, seed=123
):
    """
    Build H_tot^{18C} on H_S(2) x H_R(2^N_R) x H_C(d_C).
    Uses exact tight-binding momentum-kick operator E_C^{+-} = exp(+- i * dk * (m - m0))
    where sin(dk) = 2 * omega_S / Omega_C (exact dispersion matching for Pi_omega > 2).
    Also returns H_free and H_int separately for energy conservation audits.
    """
    post_start = m1 + W
    G_R, M_R, H_scr, psi_R0_y = build_register_ops_sparse(N_R, seed=seed)
    M_R_sq = M_R @ M_R
    H_C = build_tight_binding_clock(d_C, Omega_C)
    I_R = sparse.eye(2 ** N_R, format="csc", dtype=complex)
    I_C = sparse.eye(d_C, format="csc", dtype=complex)

    Pi_win = sparse.diags(
        [1.0 if m1 <= m < post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )
    Pi_post = sparse.diags(
        [1.0 if m >= post_start else 0.0 for m in range(d_C)], format="csc", dtype=complex
    )

    if delta_k is None:
        ratio = 2.0 * omega_S / Omega_C
        if abs(ratio) >= 1.0:
            raise ValueError(f"Pi_omega = {Omega_C/omega_S:.3f} <= 2: outside tight-binding band!")
        delta_k = math.asin(ratio)

    ms = np.arange(d_C, dtype=float)
    E_plus = sparse.diags(np.exp(1j * delta_k * (ms - m0)), format="csc", dtype=complex)
    E_minus = sparse.diags(np.exp(-1j * delta_k * (ms - m0)), format="csc", dtype=complex)

    # Explicitly construct symmetrized K_C^{+-} = 0.5 * {E_C^{+-}, Pi_win}
    K_plus = 0.5 * (E_plus @ Pi_win + Pi_win @ E_plus)
    K_minus = 0.5 * (E_minus @ Pi_win + Pi_win @ E_minus)

    H_free = (
        0.5 * omega_S * sp_kron_list([SZ_sp, I_R, I_C])
        + J_scr * sp_kron_list([I2_sp, H_scr, I_C])
        - kappa * sp_kron_list([I2_sp, M_R_sq, Pi_post])
        + sp_kron_list([I2_sp, I_R, H_C])
    )
    H_int = g * (
        sp_kron_list([SP_sp, G_R, K_minus]) + sp_kron_list([SM_sp, G_R, K_plus])
    )
    H_tot = H_free + H_int
    return H_tot, H_free, H_int, G_R, M_R, psi_R0_y, delta_k


def compute_18c_metrics(psi_SRC, N_R, d_C, post_start, M_R):
    """Compute transmission, sector-resolved T, and conditional/unconditional QD metrics."""
    d_R = 2 ** N_R
    psi_mat = psi_SRC.reshape((2 * d_R, d_C))
    psi_post = psi_mat[:, post_start:]
    T_trans = float(np.sum(np.abs(psi_post) ** 2))

    # Sector-resolved transmission
    M_diag = M_R.diagonal().real
    mask_ptr = np.abs(M_diag) >= (N_R - 0.5)
    psi_3 = psi_SRC.reshape((2, d_R, d_C))
    T_ptr = float(np.sum(np.abs(psi_3[:, mask_ptr, post_start:]) ** 2))
    T_err = float(np.sum(np.abs(psi_3[:, ~mask_ptr, post_start:]) ** 2))

    rho_SR_post = (psi_post @ psi_post.conj().T) / T_trans if T_trans > 1e-12 else None

    def qd_stats(rho_SR):
        if rho_SR is None:
            return {"H_S": 0.0, "I_1": 0.0, "I_2": 0.0, "I_tot": 0.0, "I_3": 0.0, "R_01": 0.0}
        dims_SR = [2] + [2] * N_R
        rho_S = partial_trace(rho_SR, dims_SR, [0])
        H_S = von_neumann_entropy(rho_S)
        I_k = {}
        for k in range(1, N_R + 1):
            rho_SRk = partial_trace(rho_SR, dims_SR, [0] + list(range(1, 1 + k)))
            rho_Rk = partial_trace(rho_SRk, [2] + [2] * k, list(range(1, 1 + k)))
            I_k[k] = H_S + von_neumann_entropy(rho_Rk) - von_neumann_entropy(rho_SRk)

        rho_SR1 = partial_trace(rho_SR, dims_SR, [0, 1])
        rho_R1 = partial_trace(rho_SR1, [2, 2], [1])
        I1a = H_S + von_neumann_entropy(rho_R1) - von_neumann_entropy(rho_SR1)

        rho_SR2 = partial_trace(rho_SR, dims_SR, [0, 2])
        rho_R2 = partial_trace(rho_SR2, [2, 2], [1])
        I1b = H_S + von_neumann_entropy(rho_R2) - von_neumann_entropy(rho_SR2)

        rho_SR12 = partial_trace(rho_SR, dims_SR, [0, 1, 2])
        rho_R12 = partial_trace(rho_SR12, [2, 2, 2], [1, 2])
        I12 = H_S + von_neumann_entropy(rho_R12) - von_neumann_entropy(rho_SR12)
        I3 = I1a + I1b - I12

        if H_S > 1e-6:
            target = 0.9 * H_S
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
            "I_1": I_k[1],
            "I_2": I_k[2],
            "I_tot": I_k[N_R],
            "I_3": I3,
            "R_01": R_01,
        }

    qd_post = qd_stats(rho_SR_post)
    return {
        "T_trans": T_trans,
        "T_pointer_Mmax": T_ptr,
        "T_garbage_err": T_err,
        **{f"{k}_cond": v for k, v in qd_post.items()},
        "T_times_I1_cond": T_trans * qd_post["I_1"],
    }


# ---------------------------------------------------------------------------
# Experiment 1 (KC-C1): Exact Hermiticity (General Symmetrized + Momentum-Kick),
#                       Exact Total Energy Conservation, & On-Shell Resonance Check
# ---------------------------------------------------------------------------
def run_exp1_hermiticity_energy_and_resonance():
    print("\n[Exp 1] Proposition 18C & KC-C1: Hermiticity, energy conservation & on-shell resonance...")
    # 1A: General non-commuting energy-ladder symmetrized form check (Peres linear clock)
    d_p = 16
    omega_S = 2.0
    # Peres clock: H_C = sum_n n * omega_S |E_n><E_n|, position basis via DFT
    H_C_peres = np.diag([n * omega_S for n in range(d_p)]).astype(complex)
    E_p_peres = np.zeros((d_p, d_p), dtype=complex)
    for n in range(d_p - 1):
        E_p_peres[n + 1, n] = 1.0
    E_m_peres = E_p_peres.conj().T
    # DFT to clock position basis
    F = np.fft.fft(np.eye(d_p)) / math.sqrt(d_p)
    Pi_win_pos = np.diag([1.0 if 6 <= m < 10 else 0.0 for m in range(d_p)]).astype(complex)
    Pi_win_E = F.conj().T @ Pi_win_pos @ F
    # Naive unsymmetrized (non-Hermitian!) vs Symmetrized K_C^{+-}
    A_naive = np.kron(SP_sp.toarray(), E_m_peres @ Pi_win_E) + np.kron(SM_sp.toarray(), E_p_peres @ Pi_win_E)
    err_herm_naive = float(np.linalg.norm(A_naive - A_naive.conj().T, "fro"))
    K_p_peres = 0.5 * (E_p_peres @ Pi_win_E + Pi_win_E @ E_p_peres)
    K_m_peres = 0.5 * (E_m_peres @ Pi_win_E + Pi_win_E @ E_m_peres)
    A_sym_peres = np.kron(SP_sp.toarray(), K_m_peres) + np.kron(SM_sp.toarray(), K_p_peres)
    err_herm_sym_peres = float(np.linalg.norm(A_sym_peres - A_sym_peres.conj().T, "fro"))

    # Verify exact anti-Hermitian boundary commutator formula on full 16-dim Peres ladder:
    # [H_S + H_C, A_sym] == 0.5 * S+ {E_-, [H_C, Pi_win]} - h.c. (exact in all dimensions!)
    H0_peres = np.kron(0.5 * omega_S * SZ_sp.toarray(), np.eye(d_p)) + np.kron(np.eye(2), H_C_peres)
    lhs_comm = H0_peres @ A_sym_peres - A_sym_peres @ H0_peres
    comm_HC_Pi = H_C_peres @ Pi_win_E - Pi_win_E @ H_C_peres
    rhs_term = 0.5 * np.kron(SP_sp.toarray(), E_m_peres @ comm_HC_Pi + comm_HC_Pi @ E_m_peres)
    rhs_boundary = rhs_term - rhs_term.conj().T
    comm_identity_err = float(np.linalg.norm(lhs_comm - rhs_boundary, "fro"))

    # 1B: Tight-binding momentum-kick 3-body H_tot^{18C} Hermiticity & Energy Conservation
    N_R = 4
    d_C = 100
    Omega_C = 32.0
    omega_S_tb = 3.2  # Pi_omega = 10
    m0, sigma_C, m1, W = 20.0, 2.5, 34, 6
    post_start = m1 + W
    g = (0.5 * math.pi) * Omega_C / (2.0 * W)
    H_tot, H_free, H_int, G_R, M_R, psi_R0_y, dk = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omega_S_tb, g, J_scr=0.30, kappa=0.25, m0=m0, m1=m1, W=W
    )
    err_herm_tb = float(sparse.linalg.norm(H_tot - H_tot.conj().T, "fro"))

    ket0_S = np.array([1.0, 0.0], dtype=complex)  # (|+x> + |-x>)/sqrt(2)
    psi_C0 = gaussian_clock_packet(d_C, m0, sigma_C, k0=0.5 * math.pi)
    psi0 = kron_vec_list([ket0_S, psi_R0_y, psi_C0])
    v_g = 0.5 * Omega_C
    t_eval = 44.0 / v_g  # center moves from 20 -> 64 (24 sites past post_start=40!)

    psi_t = expm_multiply(-1j * H_tot * t_eval, psi0)
    E_tot_0 = float(np.vdot(psi0, H_tot @ psi0).real)
    E_tot_t = float(np.vdot(psi_t, H_tot @ psi_t).real)
    dE_tot = abs(E_tot_t - E_tot_0)

    E_free_0 = float(np.vdot(psi0, H_free @ psi0).real)
    E_free_t = float(np.vdot(psi_t, H_free @ psi_t).real)
    E_int_0 = float(np.vdot(psi0, H_int @ psi0).real)
    E_int_t = float(np.vdot(psi_t, H_int @ psi_t).real)
    dE_free = abs(E_free_t - E_free_0)

    # 1C: Resonant on-shell enhancement check: matched dk = arcsin(2/Pi_omega) vs unmatched dk = 0
    # Use strong omega_S = 6.0 (Pi_omega = 5.33) and wider W = 10 so omega_S * tau_win = 3.75 >> 1
    W_res = 10
    g_res = (0.5 * math.pi) * Omega_C / (2.0 * W_res)
    omega_S_res = 6.0
    H_res_match, _, _, _, M_R_res, _, dk_res = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omega_S_res, g_res, J_scr=0.0, kappa=0.0, m0=m0, m1=m1, W=W_res
    )
    H_res_zero, _, _, _, _, _, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omega_S_res, g_res, J_scr=0.0, kappa=0.0, m0=m0, m1=m1, W=W_res, delta_k=0.0
    )
    t_res = 48.0 / v_g
    psi_match = expm_multiply(-1j * H_res_match * t_res, psi0)
    psi_zero = expm_multiply(-1j * H_res_zero * t_res, psi0)
    m_match = compute_18c_metrics(psi_match, N_R, d_C, m1 + W_res, M_R_res)
    m_zero = compute_18c_metrics(psi_zero, N_R, d_C, m1 + W_res, M_R_res)

    print(
        f"  Peres Hermiticity: naive ||A-A^dag||={err_herm_naive:.3f} -> symmetrized={err_herm_sym_peres:.2e}; "
        f"boundary commutator identity err={comm_identity_err:.2e}"
    )
    print(
        f"  Tight-binding 18C: ||H-H^dag||={err_herm_tb:.2e}, |d<H_tot>|={dE_tot:.2e}, "
        f"|d<H_free>|={dE_free:.2e} (<H_int(t)>={E_int_t:.2e})"
    )
    print(
        f"  On-shell resonance (omega_S*tau_win=3.75): matched dk={dk_res:.3f} gives I1_c={m_match['I_1_cond']:.4f}, "
        f"I3_c={m_match['I_3_cond']:+.4f} vs unmatched dk=0 gives I1_c={m_zero['I_1_cond']:.4f}, I3_c={m_zero['I_3_cond']:+.4f}"
    )

    return {
        "peres_naive_nonhermitian_norm": err_herm_naive,
        "peres_symmetrized_herm_err": err_herm_sym_peres,
        "peres_boundary_comm_identity_err": comm_identity_err,
        "tb_18c_herm_err": err_herm_tb,
        "abs_dE_tot": dE_tot,
        "abs_dE_free_post": dE_free,
        "E_int_init": E_int_0,
        "E_int_post": E_int_t,
        "resonance_matched": m_match,
        "resonance_unmatched_dk0": m_zero,
    }


# ---------------------------------------------------------------------------
# Experiment 2 (KC-C2 Part A): Optimal Clock Wavepacket Width sigma_C*
#                              Double-Sided Inverted-U Window
# ---------------------------------------------------------------------------
def _run_sigmaC_scan(Omega_C, omega_S, d_C, m0, m1, W, t_eval, sigma_grid, label):
    N_R = 4
    post_start = m1 + W
    g = (0.5 * math.pi) * Omega_C / (2.0 * W)
    H_tot, _, _, _, M_R, psi_R0_y, dk = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omega_S, g, J_scr=0.0, kappa=0.0, m0=m0, m1=m1, W=W
    )
    ket0_S = np.array([1.0, 0.0], dtype=complex)  # (|+x> + |-x>)/sqrt(2)
    plus_x_S = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)

    rows = []
    print(f"  --- {label}: Pi_omega={Omega_C/omega_S:.1f} (d_C={d_C}, dk={dk:.5f}) ---")
    for sig in sigma_grid:
        psi_C0 = gaussian_clock_packet(d_C, m0, sig, k0=0.5 * math.pi)
        psi0_sup = kron_vec_list([ket0_S, psi_R0_y, psi_C0])
        psi0_px = kron_vec_list([plus_x_S, psi_R0_y, psi_C0])

        psi_t_sup = expm_multiply(-1j * H_tot * t_eval, psi0_sup)
        psi_t_px = expm_multiply(-1j * H_tot * t_eval, psi0_px)

        met = compute_18c_metrics(psi_t_sup, N_R, d_C, post_start, M_R)
        psi_3_px = psi_t_px.reshape((2, 2 ** N_R, d_C))
        M_diag = M_R.diagonal().real
        prob_R_px = np.sum(np.abs(psi_3_px[:, :, post_start:]) ** 2, axis=(0, 2))
        T_px = float(np.sum(prob_R_px))
        mag_px_cond = float(np.sum(prob_R_px * M_diag) / (N_R * max(T_px, 1e-12)))

        eta_qrf = (Omega_C / omega_S) / (2.0 * sig)
        ov_exact = math.exp(-0.5 * (dk ** 2) * (sig ** 2))
        ov_linear = math.exp(-0.5 / (eta_qrf ** 2))

        row = {
            "sigma_C": sig,
            "eta_QRF_linear": eta_qrf,
            "exact_overlap_exp_dk2_sig2": ov_exact,
            "linear_overlap_exp_eta": ov_linear,
            "mag_plus_x_cond": mag_px_cond,
            **met,
        }
        rows.append(row)
        print(
            f"  sigma_C={sig:5.2f} (eta={eta_qrf:5.2f}, ov={ov_exact:.3f}): "
            f"T={met['T_trans']:.3f}, I1_c={met['I_1_cond']:.3f}, I3_c={met['I_3_cond']:+.3f}, "
            f"R01_c={met['R_01_cond']:.2f}, T*I1_c={met['T_times_I1_cond']:.3f}, mag_px={mag_px_cond:+.3f}"
        )
    return rows


def run_exp2_sigmaC_inverted_u():
    print("\n[Exp 2] Proposition 18C & KC-C2(A): Clock wavepacket width sigma_C* double-sided inverted-U...")
    Omega_C = 32.0
    v_g = 0.5 * Omega_C

    # Primary scan: Pi_omega = 20.0 (Omega_C=32.0, omega_S=1.6, d_C=180)
    sigma_grid_20 = [0.40, 0.80, 1.40, 2.20, 3.20, 4.50, 7.00, 11.00, 16.00]
    rows_20 = _run_sigmaC_scan(
        Omega_C=Omega_C,
        omega_S=1.6,
        d_C=180,
        m0=46.0,
        m1=80,
        W=6,
        t_eval=68.0 / v_g,
        sigma_grid=sigma_grid_20,
        label="Primary Pi_omega=20.0",
    )

    # Bandwidth-squeeze contrast: Pi_omega = 10.0 (Omega_C=32.0, omega_S=3.2, d_C=160)
    sigma_grid_10 = [0.40, 0.60, 0.90, 1.40, 2.20, 3.50, 5.50, 8.50, 12.00]
    rows_10 = _run_sigmaC_scan(
        Omega_C=Omega_C,
        omega_S=3.2,
        d_C=160,
        m0=46.0,
        m1=80,
        W=6,
        t_eval=68.0 / v_g,
        sigma_grid=sigma_grid_10,
        label="Squeeze contrast Pi_omega=10.0",
    )

    # Strict UNRELAXED KC-C2(A) thresholds on primary Pi_omega = 20.0 scan
    left_row = rows_20[0]     # sigma_C = 0.40
    right_row = rows_20[-1]   # sigma_C = 16.00
    mid_rows = [r for r in rows_20 if 1.4 <= r["sigma_C"] <= 5.0]
    peak_row = max(mid_rows, key=lambda r: r["T_times_I1_cond"])

    inverted_u_pass = bool(
        peak_row["T_times_I1_cond"] > 0.70
        and peak_row["I_3_cond"] > 0.60
        and peak_row["T_times_I1_cond"] > left_row["T_times_I1_cond"] + 0.30
        and peak_row["T_times_I1_cond"] > right_row["T_times_I1_cond"] + 0.50
    )
    print(
        f"  Strict KC-C2(A) check (Pi_omega=20): left(0.40)={left_row['T_times_I1_cond']:.3f} -> "
        f"peak({peak_row['sigma_C']:.2f})={peak_row['T_times_I1_cond']:.3f} (I3_c={peak_row['I_3_cond']:+.3f}) -> "
        f"right(16.0)={right_row['T_times_I1_cond']:.3f} => {'PASS' if inverted_u_pass else 'FAIL'}"
    )
    return {
        "primary_Pi_omega": 20.0,
        "rows": rows_20,
        "bandwidth_squeeze_Pi10": {
            "Pi_omega": 10.0,
            "rows": rows_10,
            "peak_sigma_C": max(rows_10, key=lambda r: r["T_times_I1_cond"])["sigma_C"],
            "peak_T_times_I1": max(rows_10, key=lambda r: r["T_times_I1_cond"])["T_times_I1_cond"],
        },
        "peak_sigma_C": peak_row["sigma_C"],
        "peak_T_times_I1": peak_row["T_times_I1_cond"],
        "peak_I3_cond": peak_row["I_3_cond"],
        "inverted_u_pass": inverted_u_pass,
    }


# ---------------------------------------------------------------------------
# Experiment 3 (KC-C2 Part B): All Four Phases Realized on Single 3-Body H_tot^{18C}
# ---------------------------------------------------------------------------
def run_exp3_four_phases_unified():
    print("\n[Exp 3] Proposition 18C & KC-C2(B): All four phases on the single unified 3-body model...")
    N_R = 4
    d_C = 120
    Omega_C = 32.0
    v_g = 0.5 * Omega_C
    ket0_S = np.array([1.0, 0.0], dtype=complex)
    phases = {}

    # Phase I: WAY-Wigner Coherent Phase (large sigma_C => eta_QRF = 0.40 << 1)
    # Clock transmits freely (T > 0.85), WAY forbids local register readout (I1_c < 0.25, R01_c < 1.5)
    m0_1, m1_1, W_1, sig_1, omS_1 = 36.0, 66, 6, 10.0, 4.0  # Pi_omega=8, eta=0.40
    g_1 = (0.5 * math.pi) * Omega_C / (2.0 * W_1)
    H1, _, _, _, M_R1, psi_R0, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omS_1, g_1, J_scr=0.0, kappa=0.0, m0=m0_1, m1=m1_1, W=W_1
    )
    psi1 = expm_multiply(-1j * H1 * (54.0 / v_g), kron_vec_list([ket0_S, psi_R0, gaussian_clock_packet(d_C, m0_1, sig_1)]))
    m1_res = compute_18c_metrics(psi1, N_R, d_C, m1_1 + W_1, M_R1)
    # Also compute branch coherence V_Wigner on (S, C) for |+x> vs |-x>
    p_x = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    m_x = np.array([1.0, -1.0], dtype=complex) / math.sqrt(2.0)
    psi1_p = expm_multiply(-1j * H1 * (54.0 / v_g), kron_vec_list([p_x, psi_R0, gaussian_clock_packet(d_C, m0_1, sig_1)]))
    psi1_m = expm_multiply(-1j * H1 * (54.0 / v_g), kron_vec_list([m_x, psi_R0, gaussian_clock_packet(d_C, m0_1, sig_1)]))
    # Trace norm of Tr_R(|psi1_p><psi1_m|) measures (S, C) Wigner coherence preserved against R
    mat_p = np.transpose(psi1_p.reshape((2, 2 ** N_R, d_C)), (0, 2, 1)).reshape((2 * d_C, 2 ** N_R))
    mat_m = np.transpose(psi1_m.reshape((2, 2 ** N_R, d_C)), (0, 2, 1)).reshape((2 * d_C, 2 ** N_R))
    V_wigner_1 = float(np.sum(np.linalg.svd(mat_p @ mat_m.conj().T, compute_uv=False)))
    S_LF_1 = 2.0 * math.sqrt(1.0 + V_wigner_1 ** 2)
    p1_pass = bool(m1_res["T_trans"] > 0.85 and m1_res["I_1_cond"] < 0.25 and S_LF_1 > 2.2)
    phases["Phase_I_WAY_Coherent"] = {
        "params": {"sigma_C": sig_1, "omega_S": omS_1, "eta_QRF": (Omega_C / omS_1) / (2.0 * sig_1), "J_scr": 0.0, "kappa": 0.0},
        "V_Wigner_SC": V_wigner_1,
        "S_LF_SC": S_LF_1,
        **m1_res,
        "PASS": p1_pass,
    }
    print(
        f"  Phase I  (WAY Coherent)     : T={m1_res['T_trans']:.3f}, I1_c={m1_res['I_1_cond']:.3f}, "
        f"I3_c={m1_res['I_3_cond']:+.3f}, S_LF={S_LF_1:.3f} => {'PASS' if p1_pass else 'FAIL'}"
    )

    # Phase II: Collective DFS Objective Habitable Window (optimal sigma_C, latching kappa=0.35 in [0.058, 1.0])
    m0_2, m1_2, W_2, sig_2, omS_2 = 12.0, 18, 5, 2.2, 2.0  # Pi_omega=16, eta=3.64
    g_2 = (0.5 * math.pi) * Omega_C / (2.0 * W_2)
    H2, _, _, _, M_R2, _, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omS_2, g_2, J_scr=0.70, kappa=0.35, m0=m0_2, m1=m1_2, W=W_2
    )
    psi2 = expm_multiply(-1j * H2 * 4.0, kron_vec_list([ket0_S, psi_R0, gaussian_clock_packet(d_C, m0_2, sig_2)]))
    m2_res = compute_18c_metrics(psi2, N_R, d_C, m1_2 + W_2, M_R2)
    p2_pass = bool(
        m2_res["T_trans"] > 0.85
        and m2_res["I_3_cond"] > 0.20
        and m2_res["T_times_I1_cond"] > 0.45
        and m2_res["T_pointer_Mmax"] > 0.50
    )
    phases["Phase_II_Objective_Habitable"] = {
        "params": {"sigma_C": sig_2, "omega_S": omS_2, "eta_QRF": (Omega_C / omS_2) / (2.0 * sig_2), "J_scr": 0.70, "kappa": 0.35},
        **m2_res,
        "PASS": p2_pass,
    }
    print(
        f"  Phase II (DFS Objective)    : T={m2_res['T_trans']:.3f} [ptr={m2_res['T_pointer_Mmax']:.3f}], "
        f"I1_c={m2_res['I_1_cond']:.3f}, I3_c={m2_res['I_3_cond']:+.3f}, T*I1_c={m2_res['T_times_I1_cond']:.3f} => {'PASS' if p2_pass else 'FAIL'}"
    )

    # Phase III: Ownerless Scrambled Black Hole (same clock & J_scr=0.70, kappa=0.0)
    H3, _, _, _, M_R3, _, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omS_2, g_2, J_scr=0.70, kappa=0.0, m0=m0_2, m1=m1_2, W=W_2
    )
    psi3 = expm_multiply(-1j * H3 * 4.0, kron_vec_list([ket0_S, psi_R0, gaussian_clock_packet(d_C, m0_2, sig_2)]))
    m3_res = compute_18c_metrics(psi3, N_R, d_C, m1_2 + W_2, M_R3)
    p3_pass = bool(
        m3_res["T_trans"] > 0.85
        and m3_res["I_3_cond"] < -0.15
        and m3_res["T_pointer_Mmax"] < 0.25
    )
    phases["Phase_III_Ownerless_Scrambled"] = {
        "params": {"sigma_C": sig_2, "omega_S": omS_2, "eta_QRF": (Omega_C / omS_2) / (2.0 * sig_2), "J_scr": 0.70, "kappa": 0.0},
        **m3_res,
        "PASS": p3_pass,
    }
    print(
        f"  Phase III (Ownerless Page)  : T={m3_res['T_trans']:.3f} [ptr={m3_res['T_pointer_Mmax']:.3f}], "
        f"I1_c={m3_res['I_1_cond']:.3f}, I3_c={m3_res['I_3_cond']:+.3f}, T*I1_c={m3_res['T_times_I1_cond']:.3f} => {'PASS' if p3_pass else 'FAIL'}"
    )

    # Phase IV-a: Clock-Stalled via high writing barrier (Pi_br_typ = 1.4 > 1)
    g_4a = 1.4 * Omega_C / math.sqrt(N_R)  # 22.4
    H4a, _, _, _, M_R4a, _, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omS_2, g_4a, J_scr=0.0, kappa=0.0, m0=25.0, m1=36, W=6
    )
    psi4a = expm_multiply(-1j * H4a * (40.0 / v_g), kron_vec_list([ket0_S, psi_R0, gaussian_clock_packet(d_C, 25.0, 2.5)]))
    m4a_res = compute_18c_metrics(psi4a, N_R, d_C, 42, M_R4a)
    # Note: in G_R = 0.5*sum X_a^L for N_R=4, m=0 sector has weight 6/16 = 0.375 (sees V=0 -> transmits!)
    # while |m|=1,2 sectors (weight 10/16 = 0.625) see |Pi_br| >= 1.4 -> reflect! So T_trans -> ~0.375!
    p4a_pass = bool(m4a_res["T_trans"] < 0.50 and m4a_res["I_1_cond"] < 0.15)
    phases["Phase_IVa_Clock_Stalled_Barrier"] = {
        "params": {"g": g_4a, "Pi_br_typ": 1.4, "W": 6},
        **m4a_res,
        "PASS": p4a_pass,
    }
    print(
        f"  Phase IVa (Barrier Stall)   : T={m4a_res['T_trans']:.3f}, I1_c={m4a_res['I_1_cond']:.3f}, "
        f"I3_c={m4a_res['I_3_cond']:+.3f} => {'PASS' if p4a_pass else 'FAIL'}"
    )

    # Phase IV-b: Clock-Stalled via post-window latching reverse filter (kappa=1.60 > kappa_max=1.00)
    H4b, _, _, _, M_R4b, _, _ = build_18c_hamiltonian(
        N_R, d_C, Omega_C, omS_2, g_2, J_scr=0.70, kappa=1.60, m0=m0_2, m1=m1_2, W=W_2
    )
    psi4b = expm_multiply(-1j * H4b * 4.0, kron_vec_list([ket0_S, psi_R0, gaussian_clock_packet(d_C, m0_2, sig_2)]))
    m4b_res = compute_18c_metrics(psi4b, N_R, d_C, m1_2 + W_2, M_R4b)
    p4b_pass = bool(
        m4b_res["T_pointer_Mmax"] < 0.05
        and m4b_res["I_3_cond"] < 0.0
        and m4b_res["T_times_I1_cond"] < 0.08
    )
    phases["Phase_IVb_Latching_Reverse_Filter"] = {
        "params": {"kappa": 1.60, "Pi_latch": 1.60, "J_scr": 0.70},
        **m4b_res,
        "PASS": p4b_pass,
    }
    print(
        f"  Phase IVb (Latching Filter) : T={m4b_res['T_trans']:.3f} [ptr={m4b_res['T_pointer_Mmax']:.4f}, "
        f"err={m4b_res['T_garbage_err']:.3f}], I3_c={m4b_res['I_3_cond']:+.3f}, T*I1_c={m4b_res['T_times_I1_cond']:.3f} => {'PASS' if p4b_pass else 'FAIL'}"
    )

    all_four_pass = bool(p1_pass and p2_pass and p3_pass and p4a_pass and p4b_pass)
    return {"phases": phases, "all_four_phases_pass": all_four_pass}


# ---------------------------------------------------------------------------
# Experiment 4: Band-Edge Precision Audit (Exact arcsin vs Linear 2/Pi_omega)
# ---------------------------------------------------------------------------
def run_exp4_band_edge_audit():
    print("\n[Exp 4] Proposition 18C item 2: Exact arcsin(2/Pi_omega) vs linear approximation...")
    sigma_C = 3.0
    rows = []
    for pi_w in [2.2, 3.0, 5.0, 10.0, 20.0]:
        dk_ex = math.asin(2.0 / pi_w)
        dk_lin = 2.0 / pi_w
        ov_ex = math.exp(-0.5 * (dk_ex ** 2) * (sigma_C ** 2))
        ov_lin = math.exp(-0.5 * (dk_lin ** 2) * (sigma_C ** 2))
        rel = abs(ov_ex - ov_lin) / max(ov_ex, 1e-15)
        rows.append(
            {
                "Pi_omega": pi_w,
                "dk_exact": dk_ex,
                "dk_linear": dk_lin,
                "overlap_exact": ov_ex,
                "overlap_linear": ov_lin,
                "rel_err": rel,
            }
        )
        print(
            f"  Pi_omega={pi_w:5.1f}: dk_ex={dk_ex:.4f} vs lin={dk_lin:.4f}, "
            f"ov_ex={ov_ex:.5f} vs lin={ov_lin:.5f} (rel diff={rel*100:.2f}%)"
        )
    return {"sigma_C": sigma_C, "rows": rows}


# ---------------------------------------------------------------------------
# Main runner with strict KC-C1 / KC-C2 assertions
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 78)
    print("Stage 18C Exact Verification: Unified 3-Body Clock-QRF MROM (C === F)")
    print("=" * 78)

    exp1 = run_exp1_hermiticity_energy_and_resonance()
    exp2 = run_exp2_sigmaC_inverted_u()
    exp3 = run_exp3_four_phases_unified()
    exp4 = run_exp4_band_edge_audit()

    kc_c1_herm_pass = (
        exp1["peres_symmetrized_herm_err"] <= 1e-14
        and exp1["tb_18c_herm_err"] <= 1e-14
        and exp1["peres_boundary_comm_identity_err"] <= 1e-14
    )
    kc_c1_energy_pass = exp1["abs_dE_tot"] <= 1e-12
    kc_c1_pass = bool(kc_c1_herm_pass and kc_c1_energy_pass)

    kc_c2_inv_u_pass = exp2["inverted_u_pass"]
    kc_c2_4phase_pass = exp3["all_four_phases_pass"]
    kc_c2_pass = bool(kc_c2_inv_u_pass and kc_c2_4phase_pass)

    all_pass = bool(kc_c1_pass and kc_c2_pass)

    summary = {
        "stage": "18C",
        "elapsed_sec": round(time.time() - t0, 3),
        "kill_criteria": {
            "KC_C1_PASS": kc_c1_pass,
            "KC_C1_peres_sym_herm_err": exp1["peres_symmetrized_herm_err"],
            "KC_C1_peres_boundary_comm_identity_err": exp1["peres_boundary_comm_identity_err"],
            "KC_C1_tb_herm_err": exp1["tb_18c_herm_err"],
            "KC_C1_herm_threshold": 1e-14,
            "KC_C1_abs_dE_tot": exp1["abs_dE_tot"],
            "KC_C1_energy_threshold": 1e-12,
            "KC_C2_PASS": kc_c2_pass,
            "KC_C2_sigmaC_inverted_u_pass": kc_c2_inv_u_pass,
            "KC_C2_peak_sigma_C": exp2["peak_sigma_C"],
            "KC_C2_peak_T_times_I1": exp2["peak_T_times_I1"],
            "KC_C2_peak_I3_cond": exp2["peak_I3_cond"],
            "KC_C2_all_four_phases_pass": kc_c2_4phase_pass,
            "ALL_PASS": all_pass,
        },
        "exp1_hermiticity_energy_and_resonance": exp1,
        "exp2_sigmaC_inverted_u": exp2,
        "exp3_four_phases_unified": exp3,
        "exp4_band_edge_audit": exp4,
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_stage18")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "stage18c_unified_mrom.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n" + "=" * 78)
    print(f"Saved raw results to: {out_path}")
    print(
        f"KC-C1: {'PASS' if kc_c1_pass else 'FAIL'} "
        f"(herm err: Peres={exp1['peres_symmetrized_herm_err']:.2e}, TB={exp1['tb_18c_herm_err']:.2e}, "
        f"boundary comm={exp1['peres_boundary_comm_identity_err']:.2e} <= 1e-14; "
        f"|d<H_tot>| = {exp1['abs_dE_tot']:.2e} <= 1e-12)"
    )
    print(
        f"KC-C2: {'PASS' if kc_c2_pass else 'FAIL'} "
        f"(sigma_C* inverted-U = {kc_c2_inv_u_pass} [peak sigma_C={exp2['peak_sigma_C']}], "
        f"all 4 phases = {kc_c2_4phase_pass})"
    )
    print(f"OVERALL STAGE 18C: {'ALL PASS' if all_pass else 'FAILED - STOP AND AUDIT'}")
    print("=" * 78)

    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
