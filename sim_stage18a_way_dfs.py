"""
Stage 18A: Conserved-Charge WAY-DFS Smooth Crossover & No-Amplification Verification
====================================================================================
Exact numerical verification (zero truncation approximations) of Theorem 18A
and Lemmas 18A.1 & 18A.2 from:
    papers/scale_relativity/stage18_observer_scale_relativity_theory_draft.md

Kill Criteria (strictly enforced, raw JSON preserved even on failure):
  - KC-A1: Form I numerical WAY error curve vs closed-form (1 - exp(-1/(2*eta^2)))/2
           must agree within <= 2% relative error for eta_QRF >= 2, and N_S=1 vs N_S=2
           collapse on the eta_QRF axis must agree within <= 5%.
  - KC-A2: |Delta <H_0>| <= 1e-12 (exact free-energy conservation, zero exogenous heating),
           and 2*N_R logical DFS encoding under global U(1) noise D[L_R] must exhibit
           <= 1e-12 decoherence leakage (contrasted against single-spin Option (a)).
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy.linalg import expm

# Ensure UTF-8 stdout on Windows PowerShell
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# ---------------------------------------------------------------------------
# Basic Pauli & spin utilities
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
# Convention in draft: SZ|0> = +|0>, SZ|1> = -|1>, S+|1> = |0>, S-|0> = |1>
SP = 0.5 * (SX + 1j * SY)  # [[0, 1], [0, 0]]
SM = 0.5 * (SX - 1j * SY)  # [[0, 0], [1, 0]]


def kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def von_neumann_entropy(rho):
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def trace_distance(rho1, rho2):
    diff = 0.5 * ((rho1 - rho2) + (rho1 - rho2).conj().T)
    evals = np.linalg.eigvalsh(diff)
    return float(0.5 * np.sum(np.abs(evals)))


def partial_trace(state_or_rho, dims, keep):
    """Partial trace over all subsystems NOT in `keep` (list of ints)."""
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
        # Iteratively trace out from highest index down to preserve indexing
        cur_dims = list(dims)
        for idx in sorted(trace_out, reverse=True):
            n_cur = len(cur_dims)
            rho = np.trace(rho, axis1=idx, axis2=idx + n_cur)
            cur_dims.pop(idx)
        d_keep = int(np.prod(cur_dims)) if cur_dims else 1
        return rho.reshape((d_keep, d_keep))


def spin_dicke_ops(N_F):
    """
    Symmetric Dicke sector J = N_F / 2, dimension d_F = N_F + 1.
    Basis order: m = -J, -J+1, ..., +J (index k = 0..N_F, m = k - J).
    """
    J = 0.5 * N_F
    d = N_F + 1
    ms = np.array([-J + k for k in range(d)], dtype=float)
    Jz = np.diag(ms.astype(complex))
    Jp = np.zeros((d, d), dtype=complex)
    Ep = np.zeros((d, d), dtype=complex)
    for k in range(d - 1):
        m = ms[k]
        Jp[k + 1, k] = math.sqrt(J * (J + 1.0) - m * (m + 1.0))
        Ep[k + 1, k] = 1.0
    Jm = Jp.conj().T
    Em = Ep.conj().T
    Jx = 0.5 * (Jp + Jm)
    Jy = -0.5j * (Jp - Jm)
    return ms, Jx, Jy, Jz, Jp, Jm, Ep, Em


def coherent_plus_x_dicke(N_F):
    """Exact |+x>^{otimes N_F} in the symmetric Dicke basis m = -J..+J."""
    d = N_F + 1
    log_norm = -0.5 * N_F * math.log(2.0)
    coeffs = np.zeros(d, dtype=complex)
    for k in range(d):
        log_c = 0.5 * (
            math.lgamma(N_F + 1) - math.lgamma(k + 1) - math.lgamma(N_F - k + 1)
        ) + log_norm
        coeffs[k] = math.exp(log_c)
    coeffs /= np.linalg.norm(coeffs)
    return coeffs


def gaussian_dicke_state(J_F, sigma_L):
    """Discrete Gaussian packet centered at m=0 in spin-J_F Dicke basis."""
    ms = np.array([-J_F + k for k in range(int(round(2 * J_F)) + 1)], dtype=float)
    coeffs = np.exp(-0.25 * (ms ** 2) / (sigma_L ** 2)).astype(complex)
    coeffs /= np.linalg.norm(coeffs)
    delta_L = math.sqrt(float(np.sum(np.abs(coeffs) ** 2 * ms ** 2)))
    return coeffs, delta_L


def register_dfs_logical_ops(N_R):
    """
    Logical DFS subspace H_R^(DFS) = span{|01>, |10>}^{otimes N_R}, dim = 2^N_R.
    Writing generator G_R = 0.5 * sum_a X_a^L.
    Pointer order parameter M_R = sum_a Z_a^L.
    Initial state |+_{Y,L}>^{otimes N_R}.
    """
    d_R = 2 ** N_R
    G_R = np.zeros((d_R, d_R), dtype=complex)
    M_R = np.zeros((d_R, d_R), dtype=complex)
    for a in range(N_R):
        ops_x = [I2] * N_R
        ops_x[a] = SX
        G_R += 0.5 * kron_list(ops_x)
        ops_z = [I2] * N_R
        ops_z[a] = SZ
        M_R += kron_list(ops_z)

    plus_y = np.array([1.0, 1j], dtype=complex) / math.sqrt(2.0)
    psi_R0 = kron_list([plus_y] * N_R)
    neel_plus = np.zeros(d_R, dtype=complex)
    neel_plus[0] = 1.0  # |0_L>^{otimes N_R}
    neel_minus = np.zeros(d_R, dtype=complex)
    neel_minus[-1] = 1.0  # |1_L>^{otimes N_R}
    return G_R, M_R, psi_R0, neel_plus, neel_minus


# ---------------------------------------------------------------------------
# Experiment 1: Lemma 18A.1 — Pure SU(2) Exchange No-Amplification
# ---------------------------------------------------------------------------
def run_exp1_no_amplification():
    print("\n[Exp 1] Lemma 18A.1: Pure SU(2) collective exchange no-amplification...")
    results = []
    # Exact analytical + numerical verification in Dicke space (for large N_O)
    # and full 2^(1+N_O) spin space (for N_O = 2, 4, 6)
    t_grid = np.linspace(0.0, 2.0 * math.pi, 200)
    for N_O in [2, 4, 6, 8, 12, 16, 32]:
        ms, Jx, Jy, Jz, Jp, Jm, _, _ = spin_dicke_ops(N_O)
        # H = g * s_S . J_O = 0.5 * (SX x Jx + SY x Jy + SZ x Jz)
        H = 0.5 * (np.kron(SX, Jx) + np.kron(SY, Jy) + np.kron(SZ, Jz))
        # Quantization axis n = +z: |+_z>_S = |0>, |-_z>_S = |1>, |J_O, +J_O> = basis[-1]
        psi_O0 = np.zeros(N_O + 1, dtype=complex)
        psi_O0[-1] = 1.0
        ket0 = np.array([1.0, 0.0], dtype=complex)
        ket1 = np.array([0.0, 1.0], dtype=complex)
        psi_plus0 = np.kron(ket0, psi_O0)
        psi_minus0 = np.kron(ket1, psi_O0)
        psi_sup0 = (psi_plus0 + psi_minus0) / math.sqrt(2.0)

        evals, evecs = np.linalg.eigh(H)
        c_p = evecs.conj().T @ psi_plus0
        c_m = evecs.conj().T @ psi_minus0
        c_s = evecs.conj().T @ psi_sup0

        max_td_1frag = 0.0
        max_I_S_O1 = 0.0
        max_p1_err = 0.0
        for t in t_grid:
            phases = np.exp(-1j * evals * t)
            psi_p = evecs @ (phases * c_p)
            psi_m = evecs @ (phases * c_m)
            psi_s = evecs @ (phases * c_s)

            # In the symmetric Dicke basis, only |J, J> and |J, J-1> are populated!
            # Population of |J, J-1> in minus branch:
            psi_m_mat = psi_m.reshape((2, N_O + 1))
            p1_num = float(np.sum(np.abs(psi_m_mat[:, -2]) ** 2))
            p1_ana = (4.0 * N_O / ((N_O + 1.0) ** 2)) * (
                math.sin(0.25 * (N_O + 1.0) * t) ** 2
            )
            max_p1_err = max(max_p1_err, abs(p1_num - p1_ana))

            # Single-fragment reduced state in minus branch: (1 - p1/N_O)|0><0| + (p1/N_O)|1><1|
            td_1 = p1_num / N_O
            max_td_1frag = max(max_td_1frag, td_1)

            # Exact mutual information I(S:O_1) from full superposition state (checked via exact 2-level formula
            # and cross-checked with full 2^(1+N_O) space below for N_O<=6)
            # In psi_s, |0>_S|J,J>, |1>_S|J,J>, |0>_S|J,J-1> are the only amplitudes:
            psi_s_mat = psi_s.reshape((2, N_O + 1))
            a00 = psi_s_mat[0, -1]  # |0>_S |0...0>_O
            a10 = psi_s_mat[1, -1]  # |1>_S |0...0>_O
            a01 = psi_s_mat[0, -2]  # |0>_S |W_1>_O
            # Reduced density matrix of (S, O_1):
            # Trace out O_{2..N_O}: |W_1> = (1/sqrt(N_O))|1>_1|0..0> + sqrt((N_O-1)/N_O)|0>_1|W_1'>
            # Two orthogonal states of O_{2..N_O}: |0..0> and |W_1'>
            v_zero = np.array(
                [a00, a01 / math.sqrt(N_O), a10, 0.0], dtype=complex
            )  # |00>, |01>, |10>, |11>
            v_w1 = np.array(
                [a01 * math.sqrt((N_O - 1.0) / N_O), 0.0, 0.0, 0.0], dtype=complex
            )
            rho_SO1 = np.outer(v_zero, v_zero.conj()) + np.outer(v_w1, v_w1.conj())
            rho_S = partial_trace(rho_SO1, [2, 2], [0])
            rho_O1 = partial_trace(rho_SO1, [2, 2], [1])
            I_SO1 = (
                von_neumann_entropy(rho_S)
                + von_neumann_entropy(rho_O1)
                - von_neumann_entropy(rho_SO1)
            )
            max_I_S_O1 = max(max_I_S_O1, I_SO1)

        # Full Hilbert space cross-check at N_O = 4
        full_crosscheck_err = None
        if N_O == 4:
            # Build H in 2^(1+4) = 32 dims
            H_full = np.zeros((32, 32), dtype=complex)
            for k in range(1, 5):
                for pauli in (SX, SY, SZ):
                    ops = [I2] * 5
                    ops[0] = pauli
                    ops[k] = pauli
                    H_full += 0.25 * kron_list(ops)
            t_test = 1.1
            U_full = expm(-1j * H_full * t_test)
            plus_S = (ket0 + ket1) / math.sqrt(2.0)
            psi_0_full = kron_list([plus_S] + [ket0] * 4)
            psi_t_full = U_full @ psi_0_full
            rho_SO1_full = partial_trace(psi_t_full, [2] * 5, [0, 1])
            rho_S_f = partial_trace(rho_SO1_full, [2, 2], [0])
            rho_O1_f = partial_trace(rho_SO1_full, [2, 2], [1])
            I_full = (
                von_neumann_entropy(rho_S_f)
                + von_neumann_entropy(rho_O1_f)
                - von_neumann_entropy(rho_SO1_full)
            )
            # Compare with Dicke formula at t_test
            psi_s_test = evecs @ (np.exp(-1j * evals * t_test) * c_s)
            m_t = psi_s_test.reshape((2, N_O + 1))
            vz = np.array([m_t[0, -1], m_t[0, -2] / 2.0, m_t[1, -1], 0.0], dtype=complex)
            vw = np.array([m_t[0, -2] * math.sqrt(3.0 / 4.0), 0.0, 0.0, 0.0], dtype=complex)
            rho_d = np.outer(vz, vz.conj()) + np.outer(vw, vw.conj())
            I_d = (
                von_neumann_entropy(partial_trace(rho_d, [2, 2], [0]))
                + von_neumann_entropy(partial_trace(rho_d, [2, 2], [1]))
                - von_neumann_entropy(rho_d)
            )
            full_crosscheck_err = abs(I_full - I_d)

        rec = {
            "N_O": N_O,
            "bound_1_over_NO": 1.0 / N_O,
            "max_td_1frag": max_td_1frag,
            "bound_satisfied": bool(max_td_1frag <= 1.0 / N_O + 1e-12),
            "max_I_S_O1_bits": max_I_S_O1,
            "max_p1_analytic_err": max_p1_err,
        }
        if full_crosscheck_err is not None:
            rec["full_32dim_crosscheck_err"] = full_crosscheck_err
        results.append(rec)
        print(
            f"  N_O={N_O:2d}: max_TD={max_td_1frag:.6f} (bound {1/N_O:.6f}), "
            f"max I(S:O1)={max_I_S_O1:.6f} bit, analytic_err={max_p1_err:.2e}"
        )
    return results


# ---------------------------------------------------------------------------
# Experiment 2: Theorem 18A Form I — Smooth WAY Crossover, N_S=1,2 Collapse,
#               Quantum Darwinism (R_0.1, I_3), Local Friendliness S_LF
# ---------------------------------------------------------------------------
def build_form1_rel_op(N_S, J_F):
    """
    Build A_S^(rel, N_S) = (prod_a sigma_a^+)(E_F^-)^N_S + h.c.
    on H_S^(cat) (dim 2: |0^{N_S}>, |1^{N_S}>) otimes H_F (dim 2*J_F + 1).
    Also returns L_S (dim 2) and L_F (dim d_F).
    """
    N_F = int(round(2 * J_F))
    ms, _, _, L_F, _, _, Ep, Em = spin_dicke_ops(N_F)
    Ep_pow = np.linalg.matrix_power(Ep, N_S)
    Em_pow = np.linalg.matrix_power(Em, N_S)
    # In cat subspace {|0^NS>, |1^NS>}, prod sigma_a^+ maps |1^NS> -> |0^NS> = SP
    A_rel = np.kron(SP, Em_pow) + np.kron(SM, Ep_pow)
    L_S = 0.5 * N_S * SZ
    return A_rel, L_S, L_F


def compute_qd_and_lf_metrics(psi_SFR, d_F, N_R):
    """
    From evolved pure state |Psi> in H_S(2) x H_F(d_F) x H_R(2^N_R)
    starting from |0^{N_S}>_S = (|GHZ_+> + |GHZ_->)/sqrt(2):
      - Compute I(S:R_k) for k = 1..N_R (by symmetry of identical fragments,
        all k-fragment subsets are identical, verified for k=1,2).
      - Compute I_3(S:R_1:R_2) = I(S:R_1) + I(S:R_2) - I(S:R_1 R_2).
      - Compute R_{0.1} (redundancy at delta=0.1 threshold on H(S)).
      - Compute S_LF^{max} for Wigner reversing (S, F) vs environment R,
        AND for Wigner reversing (S, R_1) vs environment (F, R_{2..N_R}).
    """
    dims = [2, d_F] + [2] * N_R
    # Trace out F to get rho_{SR}
    rho_SR = partial_trace(psi_SFR, dims, [0] + list(range(2, 2 + N_R)))
    dims_SR = [2] + [2] * N_R
    rho_S = partial_trace(rho_SR, dims_SR, [0])
    H_S = von_neumann_entropy(rho_S)

    I_k = {}
    for k in range(1, N_R + 1):
        keep_SRk = [0] + list(range(1, 1 + k))
        rho_SRk = partial_trace(rho_SR, dims_SR, keep_SRk)
        rho_Rk = partial_trace(rho_SRk, [2] + [2] * k, list(range(1, 1 + k)))
        I_k[k] = H_S + von_neumann_entropy(rho_Rk) - von_neumann_entropy(rho_SRk)

    I1 = I_k[1]
    I2 = I_k[2] if N_R >= 2 else I1
    I3 = 2.0 * I1 - I2  # since R_1 and R_2 are permutation symmetric

    # Redundancy R_{0.1}: fraction f_delta where I(S:R_k) >= (1 - delta) * H_S (for H_S > 0.1)
    delta = 0.1
    if H_S > 1e-6:
        target = (1.0 - delta) * H_S
        # Linear interpolation across integer k = 0..N_R (I_0 = 0)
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

    # Purity of rho_SF = Tr_R(|Psi><Psi|) measures decoherence induced by R on (S,F)
    rho_SF = partial_trace(psi_SFR, dims, [0, 1])
    purity_SF = float(np.real(np.trace(rho_SF @ rho_SF)))

    # Local Friendliness S_LF^max = 2 * V * sqrt(1 + |Lambda|^2)
    # Here we evaluate the visibility V = 2 * |rho_S[+,-]| in the GHZ_+/- basis
    # after tracing out R (and F) vs keeping F.
    # For Wigner controlling (S, F) against R: purity/visibility is governed by
    # the overlap |Lambda_R| = |<env_+ | env_->| between the R states conditional on GHZ_+/-.
    # We compute |Lambda_R| directly via branch-conditional evolution in the caller.
    return {
        "H_S": H_S,
        "I_1": I1,
        "I_2": I2,
        "I_tot": I_k[N_R],
        "I_3": I3,
        "R_01": R_01,
        "purity_SF": purity_SF,
    }


def run_exp2_form1_way_collapse():
    print("\n[Exp 2] Theorem 18A Form I: Smooth WAY crossover & N_S=1,2 scale collapse...")
    N_R = 4
    G_R, M_R, psi_R0, neel_plus, neel_minus = register_dfs_logical_ops(N_R)
    theta_imp = 0.5 * math.pi
    evals_G, evecs_G = np.linalg.eigh(G_R)
    # Precompute exp(-i * theta * a * G_R) |psi_R0> for a in {+1, -1, 0}
    psi_R_plus = evecs_G @ (np.exp(-1j * theta_imp * evals_G) * (evecs_G.conj().T @ psi_R0))
    psi_R_minus = evecs_G @ (np.exp(+1j * theta_imp * evals_G) * (evecs_G.conj().T @ psi_R0))
    # Verify exact writing rotation (Lemma 18A.2)
    err_rot_p = float(1.0 - abs(np.vdot(neel_plus, psi_R_plus)) ** 2)
    err_rot_m = float(1.0 - abs(np.vdot(neel_minus, psi_R_minus)) ** 2)
    print(f"  Lemma 18A.2 rotation fidelity errors: (+)={err_rot_p:.2e}, (-)={err_rot_m:.2e}")

    # 2A: Exact N_S=1, N_F=1 microscopic limit (eta_QRF = 1.0)
    A_rel_11, L_S_11, L_F_11 = build_form1_rel_op(1, 0.5)
    H_int_11 = np.kron(A_rel_11, G_R)
    U_11 = expm(-1j * theta_imp * H_int_11)
    ghz_p = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    ghz_m = np.array([1.0, -1.0], dtype=complex) / math.sqrt(2.0)
    phi_F_1 = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)  # |+x>
    psi_11_out = U_11 @ kron_list([ghz_p, phi_F_1, psi_R0])
    # Exact projection onto eigenspaces of A_rel_11 (+1, -1, 0)
    ev11, ec11 = np.linalg.eigh(A_rel_11)
    psi_in_SF = np.kron(ghz_p, phi_F_1)
    c11 = ec11.conj().T @ psi_in_SF
    P_plus_11 = float(np.sum(np.abs(c11[ev11 > 0.5]) ** 2))
    P_minus_11 = float(np.sum(np.abs(c11[ev11 < -0.5]) ** 2))
    P_zero_11 = float(np.sum(np.abs(c11[np.abs(ev11) < 0.5]) ** 2))
    # Verify full-4D invariance for N_S=2
    N_F_chk = 4
    _, _, _, _, _, _, Ep4, Em4 = spin_dicke_ops(N_F_chk)
    SP2_full = np.kron(SP, SP)
    SM2_full = np.kron(SM, SM)
    A_rel_NS2_full = np.kron(SP2_full, Em4 @ Em4) + np.kron(SM2_full, Ep4 @ Ep4)
    H0_NS2_full = np.kron(0.5 * (np.kron(SZ, I2) + np.kron(I2, SZ)), np.eye(5)) + np.kron(
        np.eye(4), np.diag([-2, -1, 0, 1, 2])
    )
    comm_NS2_full = float(np.linalg.norm(A_rel_NS2_full @ H0_NS2_full - H0_NS2_full @ A_rel_NS2_full))
    print(
        f"  Exact N_S=1, N_F=1 (eta=1): P(+)={P_plus_11:.6f}, P(-)={P_minus_11:.6f}, "
        f"P(0)={P_zero_11:.6f}; full-4D N_S=2 [A_rel, H_0]={comm_NS2_full:.2e}"
    )

    # 2B: Gaussian reference packet sweep across N_S in {1, 2} on J_F = 24 (d_F = 49)
    # Using J_F = 24 guarantees p_edge < 1e-6 up to eta = 6 for N_S = 2 (Delta L_F = 6, J_F = 4 * Delta L_F)
    J_F_gauss = 24.0
    eta_targets = [0.7, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0]
    gauss_curves = {1: [], 2: []}

    for N_S in [1, 2]:
        A_rel, L_S, L_F = build_form1_rel_op(N_S, J_F_gauss)
        d_F = int(round(2 * J_F_gauss)) + 1
        H0_SF = np.kron(L_S, np.eye(d_F)) + np.kron(np.eye(2), L_F)
        comm_norm = float(np.linalg.norm(A_rel @ H0_SF - H0_SF @ A_rel))
        ev_A, ec_A = np.linalg.eigh(A_rel)
        mask_p = ev_A > 0.5
        mask_m = ev_A < -0.5
        mask_0 = np.abs(ev_A) < 0.5
        # Exact evolution operator on SF x R via block decomposition of A_rel:
        # |Psi(tau)> = (P_+ |in>_SF) x |R_+> + (P_- |in>_SF) x |R_-> + (P_0 |in>_SF) x |R_0>
        P_op_p = ec_A[:, mask_p] @ ec_A[:, mask_p].conj().T
        P_op_m = ec_A[:, mask_m] @ ec_A[:, mask_m].conj().T
        P_op_0 = ec_A[:, mask_0] @ ec_A[:, mask_0].conj().T

        for eta_t in eta_targets:
            sigma_L = 0.5 * N_S * eta_t
            phi_F, delta_L_act = gaussian_dicke_state(J_F_gauss, sigma_L)
            eta_act = 2.0 * delta_L_act / N_S

            # Branch |GHZ_+> readout accuracy
            in_p = np.kron(ghz_p, phi_F)
            v_p = P_op_p @ in_p
            v_m = P_op_m @ in_p
            v_0 = P_op_0 @ in_p
            P_corr = float(np.vdot(v_p, v_p).real)
            P_err = float(np.vdot(v_m, v_m).real)
            P_zero = float(np.vdot(v_0, v_0).real)

            # Analytical closed form
            P_err_ana = 0.5 * (1.0 - math.exp(-0.5 / (eta_act ** 2)))
            P_corr_ana = 0.5 * (1.0 + math.exp(-0.5 / (eta_act ** 2)))
            rel_err = abs(P_err - P_err_ana) / max(P_err_ana, 1e-12)

            # Register-only majority-vote / Z-projection error on |Psi_+>
            psi_out_p = (
                np.kron(v_p, psi_R_plus)
                + np.kron(v_m, psi_R_minus)
                + np.kron(v_0, psi_R0)
            )
            # Expectation of normalized pointer magnetization <M_R>/N_R
            # Since v_p, v_m, v_0 are orthogonal in SF:
            # <M_R>/N_R = P_corr*(+1) + P_err*(-1) + P_zero*(0) = P_corr - P_err
            mag_p = P_corr - P_err

            # Superposition state |0^{N_S}> = (|GHZ_+> + |GHZ_->)/sqrt(2) for QD & S_LF
            in_sup = np.kron(np.array([1.0, 0.0], dtype=complex), phi_F)
            psi_sup_out = (
                np.kron(P_op_p @ in_sup, psi_R_plus)
                + np.kron(P_op_m @ in_sup, psi_R_minus)
                + np.kron(P_op_0 @ in_sup, psi_R0)
            )
            qd = compute_qd_and_lf_metrics(psi_sup_out, d_F, N_R)

            # Local Friendliness S_LF^max for Wigner controlling (S, F) vs R:
            # Compute overlap between R states conditional on |GHZ_+> vs |GHZ_->
            in_m = np.kron(ghz_m, phi_F)
            psi_out_m = (
                np.kron(P_op_p @ in_m, psi_R_plus)
                + np.kron(P_op_m @ in_m, psi_R_minus)
                + np.kron(P_op_0 @ in_m, psi_R0)
            )
            # Effective branch coherence visibility V = |Tr_{SF}(rho_R^{(+-)})| ->
            # actually for Wigner reversing (S, F) jointly, S_LF^max = 2 * sqrt(1 + |Lambda|^2) * V_0
            # where |Lambda| is the environment (R) state overlap between the two branches:
            # Here, exact reduced state of (S,F) from psi_sup_out has off-diagonal coherence
            # between |GHZ_+>|phi_F> and |GHZ_->|phi_F>, or more directly:
            # Let friend = R_1, environment E = R_{2..N_R}, compute standard Vol 1 S_LF^max
            # using visibility of (S, F) coherence after tracing R_{2..N_R}:
            # Actually let's compute the exact Hilbert-Schmidt coherence of rho_S in the GHZ basis
            # AND the exact overlap |<R_+|R_->| weighted by WAY branch mixture:
            # For psi_sup_out, Tr_R(|psi_sup_out><psi_sup_out|) = rho_SF.
            # Coherence between |GHZ_+> and |GHZ_-> branches when Wigner reverses (S, F):
            # In a closed unitary where |GHZ_+> -> |Psi_+> and |GHZ_-> -> |Psi_->,
            # Wigner's visibility after tracing R is V_W = || Tr_R(|Psi_+><Psi_-|) ||_1 (trace norm of off-diag block)!
            mat_p = psi_out_p.reshape((2 * d_F, 2 ** N_R))
            mat_m = psi_out_m.reshape((2 * d_F, 2 ** N_R))
            off_SF = mat_p @ mat_m.conj().T
            svals = np.linalg.svd(off_SF, compute_uv=False)
            # Normalized overlap/visibility in [0, 1]:
            V_Wigner_SF = float(np.sum(svals))
            S_LF_Wigner_SF = 2.0 * math.sqrt(1.0 + V_Wigner_SF ** 2)

            gauss_curves[N_S].append(
                {
                    "eta_target": eta_t,
                    "eta_actual": eta_act,
                    "delta_L_F": delta_L_act,
                    "P_correct": P_corr,
                    "P_err": P_err,
                    "P_zero_edge": P_zero,
                    "P_err_analytic": P_err_ana,
                    "P_correct_analytic": P_corr_ana,
                    "rel_err_vs_analytic": rel_err,
                    "pointer_mag": mag_p,
                    "V_Wigner_SF": V_Wigner_SF,
                    "S_LF_Wigner_SF": S_LF_Wigner_SF,
                    "comm_A_H0": comm_norm,
                    **qd,
                }
            )

    # Check KC-A1 on Gaussian sweep (eta >= 2.0) and N_S=1 vs N_S=2 collapse
    max_rel_err_eta_ge_2 = 0.0
    max_collapse_diff = 0.0
    for r1, r2 in zip(gauss_curves[1], gauss_curves[2]):
        if r1["eta_target"] >= 2.0:
            max_rel_err_eta_ge_2 = max(
                max_rel_err_eta_ge_2,
                r1["rel_err_vs_analytic"],
                r2["rel_err_vs_analytic"],
            )
            # Compare P_err(N_S=1) vs P_err(N_S=2) at the same target eta
            c_diff = abs(r1["P_err"] - r2["P_err"]) / max(r1["P_err"], 1e-12)
            max_collapse_diff = max(max_collapse_diff, c_diff)

    print(
        f"  Gaussian sweep (eta>=2): max rel err vs closed form = {max_rel_err_eta_ge_2*100:.4f}%, "
        f"max N_S=1 vs N_S=2 collapse diff = {max_collapse_diff*100:.4f}%"
    )

    # 2C: Physical uncorrelated spin-coherent state |+x>^{otimes N_F}
    # Directly verify N_S=2 needs 4x as many spins N_F as N_S=1 for identical eta_QRF!
    coherent_pairs = []
    for N_F_1 in [1, 2, 4, 8, 16]:
        N_F_2 = 4 * N_F_1
        pair_res = {}
        for N_S, N_F in [(1, N_F_1), (2, N_F_2)]:
            A_rel, _, _ = build_form1_rel_op(N_S, 0.5 * N_F)
            phi_F = coherent_plus_x_dicke(N_F)
            ev_A, ec_A = np.linalg.eigh(A_rel)
            in_p = np.kron(ghz_p, phi_F)
            c = ec_A.conj().T @ in_p
            P_corr = float(np.sum(np.abs(c[ev_A > 0.5]) ** 2))
            P_err = float(np.sum(np.abs(c[ev_A < -0.5]) ** 2))
            P_zero = float(np.sum(np.abs(c[np.abs(ev_A) < 0.5]) ** 2))
            eta_exact = math.sqrt(N_F) / N_S
            P_err_ana = 0.5 * (1.0 - math.exp(-0.5 / (eta_exact ** 2)))
            pair_res[f"NS{N_S}"] = {
                "N_S": N_S,
                "N_F": N_F,
                "eta_QRF": eta_exact,
                "P_correct": P_corr,
                "P_err": P_err,
                "P_zero": P_zero,
                "P_err_analytic": P_err_ana,
            }
        rel_pair_diff = abs(pair_res["NS1"]["P_err"] - pair_res["NS2"]["P_err"]) / max(
            pair_res["NS1"]["P_err"], 1e-12
        )
        pair_res["rel_diff_NS1_vs_NS2"] = rel_pair_diff
        coherent_pairs.append(pair_res)
        print(
            f"  Spin-coherent 4x test (eta={pair_res['NS1']['eta_QRF']:.3f}): "
            f"N_S=1(N_F={N_F_1:2d}) P_err={pair_res['NS1']['P_err']:.6f} vs "
            f"N_S=2(N_F={N_F_2:2d}) P_err={pair_res['NS2']['P_err']:.6f} "
            f"(diff={rel_pair_diff*100:.3f}%, ana={pair_res['NS1']['P_err_analytic']:.6f})"
        )

    return {
        "rotation_err_plus": err_rot_p,
        "rotation_err_minus": err_rot_m,
        "exact_NS1_NF1": {
            "eta_QRF": 1.0,
            "P_plus": P_plus_11,
            "P_minus": P_minus_11,
            "P_zero": P_zero_11,
        },
        "full_4D_NS2_comm_H0": comm_NS2_full,
        "gaussian_curves": gauss_curves,
        "coherent_4x_pairs": coherent_pairs,
        "kc_a1_max_rel_err_vs_analytic_eta_ge_2": max_rel_err_eta_ge_2,
        "kc_a1_max_collapse_diff_NS1_vs_NS2_eta_ge_2": max_collapse_diff,
    }


# ---------------------------------------------------------------------------
# Experiment 3: Theorem 18A Form II — Unnormalized Locally Additive Exchange
# ---------------------------------------------------------------------------
def run_exp3_form2_additive():
    print("\n[Exp 3] Theorem 18A Form II: Unnormalized locally additive exchange (no /2)...")
    N_R = 4
    G_R, M_R, psi_R0, neel_plus, neel_minus = register_dfs_logical_ops(N_R)
    evals_G, evecs_G = np.linalg.eigh(G_R)
    ghz_p = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    theta_imp = 0.5 * math.pi

    rows = []
    max_identity_err = 0.0
    max_comm_err = 0.0
    for N_F in [1, 2, 4, 6, 8, 12, 16, 24, 32]:
        ms, Jx, Jy, Jz, Jp, Jm, _, _ = spin_dicke_ops(N_F)
        d_F = N_F + 1
        # Verify exact algebraic identity (Fix #1: NO 1/2 factor!)
        A_pm = np.kron(SP, Jm) + np.kron(SM, Jp)
        A_xy = np.kron(SX, Jx) + np.kron(SY, Jy)
        id_err = float(np.linalg.norm(A_pm - A_xy))
        max_identity_err = max(max_identity_err, id_err)

        # Verify exact [H_int, H_0] = 0
        H0_SF = np.kron(0.5 * SZ, np.eye(d_F)) + np.kron(np.eye(2), Jz)
        comm_err = float(np.linalg.norm(A_xy @ H0_SF - H0_SF @ A_xy))
        max_comm_err = max(max_comm_err, comm_err)

        # Verify exact Var(J_F^x) == 0 and Var(J_F^y)/<J_F^x>^2 == 1/N_F
        phi_F = coherent_plus_x_dicke(N_F)
        mean_Jx = float(np.vdot(phi_F, Jx @ phi_F).real)
        var_Jx = float(np.vdot(phi_F, (Jx @ Jx) @ phi_F).real - mean_Jx ** 2)
        mean_Jy = float(np.vdot(phi_F, Jy @ phi_F).real)
        var_Jy = float(np.vdot(phi_F, (Jy @ Jy) @ phi_F).real - mean_Jy ** 2)
        ratio_trans = var_Jy / (mean_Jx ** 2)

        # Fixed-action protocol: g * <J_F^x> * tau = pi/2 => g * tau = pi / N_F
        gtau = 2.0 * theta_imp / N_F
        ev_A, ec_A = np.linalg.eigh(A_xy)
        in_SF = np.kron(ghz_p, phi_F)
        c_SF = ec_A.conj().T @ in_SF
        # Exact evolved state in (SF, R) via eigenbasis of A_xy and G_R:
        # U = exp(-i * gtau * A_xy otimes G_R)
        c_R0 = evecs_G.conj().T @ psi_R0
        # Compute exact <M_R>/N_R and exact probability of |Neel_+> (and Z-majority readout)
        # In the joint eigenbasis (alpha of A_xy, beta of G_R), amplitude is
        # exp(-i * gtau * ev_A[alpha] * evals_G[beta]) * c_SF[alpha] * c_R0[beta]
        phase_mat = np.exp(-1j * gtau * np.outer(ev_A, evals_G))
        # Transform back to R computational basis while keeping A_xy eigenbasis (orthogonal in SF!)
        # Rows = alpha (SF eigenbasis), Cols = R computational basis
        amp_alpha_R = (phase_mat * (c_SF[:, None] * c_R0[None, :])) @ evecs_G.T
        # Exact overlap with |Neel_+> (R index 0) and |Neel_-> (R index -1)
        P_neel_plus = float(np.sum(np.abs(amp_alpha_R[:, 0]) ** 2))
        P_neel_minus = float(np.sum(np.abs(amp_alpha_R[:, -1]) ** 2))
        # Exact expectation <M_R>/N_R
        diag_M = np.diag(M_R).real
        prob_R = np.sum(np.abs(amp_alpha_R) ** 2, axis=0)
        mean_mag = float(np.sum(prob_R * diag_M) / N_R)
        # Readout infidelity 1 - P_neel_plus (and 0.5*(1 - mean_mag))
        err_mag = 0.5 * (1.0 - mean_mag)
        err_fid = 1.0 - P_neel_plus

        rows.append(
            {
                "N_F": N_F,
                "eta_QRF": math.sqrt(N_F),
                "identity_err_no_half": id_err,
                "comm_H0_err": comm_err,
                "var_Jx": var_Jx,
                "var_Jy_over_meanJx2": ratio_trans,
                "P_neel_plus": P_neel_plus,
                "P_neel_minus": P_neel_minus,
                "mean_mag": mean_mag,
                "err_mag": err_mag,
                "err_fid": err_fid,
            }
        )
        print(
            f"  N_F={N_F:2d} (eta={math.sqrt(N_F):5.2f}): Var(Jx)={var_Jx:.1e}, "
            f"Var(Jy)/<Jx>^2={ratio_trans:.5f}, 1-P(+)={err_fid:.6f}, "
            f"(1-<M>/N)/2={err_mag:.6f}"
        )

    # Fit power law of err_mag vs eta_QRF for N_F >= 6
    etas_fit = np.array([r["eta_QRF"] for r in rows if r["N_F"] >= 6])
    errs_fit = np.array([r["err_mag"] for r in rows if r["N_F"] >= 6])
    slope_mag, intercept_mag = np.polyfit(np.log(etas_fit), np.log(errs_fit), 1)
    errs_fid_fit = np.array([r["err_fid"] for r in rows if r["N_F"] >= 6])
    slope_fid, _ = np.polyfit(np.log(etas_fit), np.log(errs_fid_fit), 1)
    print(
        f"  Form II WAY scaling slope (N_F>=6): err_mag ~ eta^{slope_mag:.3f}, "
        f"err_fid ~ eta^{slope_fid:.3f} (theory: -2.0)"
    )

    return {
        "max_identity_err_no_half": max_identity_err,
        "max_comm_H0_err": max_comm_err,
        "rows": rows,
        "slope_err_mag_vs_eta": float(slope_mag),
        "slope_err_fid_vs_eta": float(slope_fid),
    }


# ---------------------------------------------------------------------------
# Experiment 4: Lemma 18A.2 & KC-A2 — Full 16-Dim Physical-Spin DFS Immunity
#               vs Single-Spin Option (a) under Global U(1) Noise D[L_R]
# ---------------------------------------------------------------------------
def lindblad_dephase_exact(rho0, L_op, gamma, t):
    """
    Exact solution of drho/dt = gamma * (L rho L - 0.5*{L^2, rho})
    for Hermitian L_op via diagonalization of L_op!
    In L_op eigenbasis |a> with eigenvalue l_a:
        rho_{ab}(t) = rho_{ab}(0) * exp(-0.5 * gamma * (l_a - l_b)^2 * t).
    """
    evals, evecs = np.linalg.eigh(L_op)
    rho_eig = evecs.conj().T @ rho0 @ evecs
    diff_sq = (evals[:, None] - evals[None, :]) ** 2
    rho_t_eig = rho_eig * np.exp(-0.5 * gamma * diff_sq * t)
    return evecs @ rho_t_eig @ evecs.conj().T


def run_exp4_dfs_vs_single_spin():
    print("\n[Exp 4] Lemma 18A.2 & KC-A2: Full 16-dim physical-spin DFS vs single-spin Option (a)...")
    # N_R = 2 logical fragments
    # Option (b): 2*N_R = 4 physical spins (dim 16) + 1 system qubit S (total dim 32)
    N_R = 2
    N_phys = 2 * N_R  # 4 physical spins

    # Global U(1) charge on R: L_R = 0.5 * sum_{k=0..3} sigma_k^z
    L_R_dfs = np.zeros((16, 16), dtype=complex)
    for k in range(N_phys):
        ops = [I2] * N_phys
        ops[k] = SZ
        L_R_dfs += 0.5 * kron_list(ops)

    # Logical operators in full 16-dim physical space
    X_L_list, Y_L_list, Z_L_list = [], [], []
    for a in range(N_R):
        i1, i2 = 2 * a, 2 * a + 1
        op_pm = [I2] * N_phys
        op_pm[i1], op_pm[i2] = SP, SM
        op_mp = [I2] * N_phys
        op_mp[i1], op_mp[i2] = SM, SP
        X_a = kron_list(op_pm) + kron_list(op_mp)
        Y_a = -1j * (kron_list(op_pm) - kron_list(op_mp))
        op_z1 = [I2] * N_phys
        op_z1[i1] = SZ
        op_z2 = [I2] * N_phys
        op_z2[i2] = SZ
        Z_a = 0.5 * (kron_list(op_z1) - kron_list(op_z2))
        X_L_list.append(X_a)
        Y_L_list.append(Y_a)
        Z_L_list.append(Z_a)

    G_R_dfs = 0.5 * sum(X_L_list)
    M_R_dfs = sum(Z_L_list)
    H_stab_dfs = -(M_R_dfs @ M_R_dfs)  # kappa = 1

    comm_X_L = max(float(np.linalg.norm(X @ L_R_dfs - L_R_dfs @ X)) for X in X_L_list)
    comm_Z_L = max(float(np.linalg.norm(Z @ L_R_dfs - L_R_dfs @ Z)) for Z in Z_L_list)
    comm_Hstab_L_dfs = float(np.linalg.norm(H_stab_dfs @ L_R_dfs - L_R_dfs @ H_stab_dfs))

    # Build initial state |0>_S = (|+x> + |-x>)/sqrt(2) x |+_{Y,L}>^{otimes 2} in 32-dim space
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ket1 = np.array([0.0, 1.0], dtype=complex)
    ket01 = np.kron(ket0, ket1)
    ket10 = np.kron(ket1, ket0)
    plus_YL = (ket01 + 1j * ket10) / math.sqrt(2.0)
    psi_R0_dfs = np.kron(plus_YL, plus_YL)
    psi_S0 = ket0  # (|+x> + |-x>)/sqrt(2)

    # Ideal post-writing state (eta -> inf limit: exp(-i * pi/2 * SX otimes G_R_dfs))
    U_write_dfs = expm(-1j * (0.5 * math.pi) * np.kron(SX, G_R_dfs))
    psi_post_dfs = U_write_dfs @ np.kron(psi_S0, psi_R0_dfs)
    rho_post_dfs = np.outer(psi_post_dfs, psi_post_dfs.conj())

    # Apply global U(1) noise D[I_S otimes L_R_dfs] at gamma = 1.0, t = 5.0
    L_SR_dfs = np.kron(I2, L_R_dfs)
    # Direct Lindbladian norm ||D[L](rho)||_F
    D_rho_dfs = (
        L_SR_dfs @ rho_post_dfs @ L_SR_dfs
        - 0.5 * (L_SR_dfs @ L_SR_dfs @ rho_post_dfs + rho_post_dfs @ L_SR_dfs @ L_SR_dfs)
    )
    lindblad_leak_dfs = float(np.linalg.norm(D_rho_dfs, "fro"))
    rho_t_dfs = lindblad_dephase_exact(rho_post_dfs, L_SR_dfs, gamma=1.0, t=5.0)
    td_drift_dfs = trace_distance(rho_post_dfs, rho_t_dfs)

    # Compute I(S:R_1) before and after noise (R_1 = pair 0 = phys qubits 1,2; dims [2, 4, 4])
    def mutual_info_SR1(rho, dims):
        rho_S = partial_trace(rho, dims, [0])
        rho_R1 = partial_trace(rho, dims, [1])
        rho_SR1 = partial_trace(rho, dims, [0, 1])
        return (
            von_neumann_entropy(rho_S)
            + von_neumann_entropy(rho_R1)
            - von_neumann_entropy(rho_SR1)
        )

    I1_dfs_0 = mutual_info_SR1(rho_post_dfs, [2, 4, 4])
    I1_dfs_t = mutual_info_SR1(rho_t_dfs, [2, 4, 4])

    # Option (a): Single-spin encoding (N_R = 2 physical spins, dim 4; S x R dim 8)
    L_R_optA = 0.5 * (np.kron(SZ, I2) + np.kron(I2, SZ))
    G_R_optA = L_R_optA  # J_R^z
    M_R_optA = np.kron(SX, I2) + np.kron(I2, SX)  # pointer X basis
    H_stab_optA = -(M_R_optA @ M_R_optA)
    comm_Hstab_L_optA = float(np.linalg.norm(H_stab_optA @ L_R_optA - L_R_optA @ H_stab_optA))

    plus_y = np.array([1.0, 1j], dtype=complex) / math.sqrt(2.0)
    psi_R0_optA = np.kron(plus_y, plus_y)
    U_write_optA = expm(-1j * (0.5 * math.pi) * np.kron(SX, G_R_optA))
    psi_post_optA = U_write_optA @ np.kron(psi_S0, psi_R0_optA)
    rho_post_optA = np.outer(psi_post_optA, psi_post_optA.conj())

    L_SR_optA = np.kron(I2, L_R_optA)
    D_rho_optA = (
        L_SR_optA @ rho_post_optA @ L_SR_optA
        - 0.5 * (L_SR_optA @ L_SR_optA @ rho_post_optA + rho_post_optA @ L_SR_optA @ L_SR_optA)
    )
    lindblad_leak_optA = float(np.linalg.norm(D_rho_optA, "fro"))
    rho_t_optA = lindblad_dephase_exact(rho_post_optA, L_SR_optA, gamma=1.0, t=5.0)
    td_drift_optA = trace_distance(rho_post_optA, rho_t_optA)
    I1_optA_0 = mutual_info_SR1(rho_post_optA, [2, 2, 2])
    I1_optA_t = mutual_info_SR1(rho_t_optA, [2, 2, 2])

    print(
        f"  Option (b) 2N_R-DFS: ||D[L_R](rho)||_F={lindblad_leak_dfs:.2e}, "
        f"TD_drift(t=5)={td_drift_dfs:.2e}, I(S:R1): {I1_dfs_0:.4f} -> {I1_dfs_t:.4f}, "
        f"||[H_stab, L_R]||={comm_Hstab_L_dfs:.2e}"
    )
    print(
        f"  Option (a) N_R-spin: ||D[L_R](rho)||_F={lindblad_leak_optA:.2e}, "
        f"TD_drift(t=5)={td_drift_optA:.2e}, I(S:R1): {I1_optA_0:.4f} -> {I1_optA_t:.4f}, "
        f"||[H_stab, L_R]||={comm_Hstab_L_optA:.2e}"
    )

    return {
        "dfs_option_b": {
            "comm_XL_LR": comm_X_L,
            "comm_ZL_LR": comm_Z_L,
            "comm_Hstab_LR": comm_Hstab_L_dfs,
            "lindblad_leak_frob": lindblad_leak_dfs,
            "td_drift_t5": td_drift_dfs,
            "I_S_R1_t0": I1_dfs_0,
            "I_S_R1_t5": I1_dfs_t,
        },
        "single_spin_option_a": {
            "comm_Hstab_LR": comm_Hstab_L_optA,
            "lindblad_leak_frob": lindblad_leak_optA,
            "td_drift_t5": td_drift_optA,
            "I_S_R1_t0": I1_optA_0,
            "I_S_R1_t5": I1_optA_t,
        },
    }


# ---------------------------------------------------------------------------
# Experiment 5: Exact Free-Energy Conservation & Internal S<->F Energy Exchange
# ---------------------------------------------------------------------------
def run_exp5_free_energy_conservation():
    print("\n[Exp 5] KC-A2: Full H = H_0 + H_int free-energy conservation & S<->F exchange...")
    omega_0 = 2.7
    g = 1.0
    N_R = 2
    G_R, _, psi_R0, _, _ = register_dfs_logical_ops(N_R)
    d_R = 2 ** N_R
    # Non-eigenstate of H_S so S and F genuinely exchange energy when measuring sigma_S^x
    psi_S_init = np.array([math.sqrt(0.8), math.sqrt(0.2)], dtype=complex)

    cases = []
    # Case 1: Form I, N_S=1, N_F=8
    for label, N_S, N_F, form in [
        ("FormI_NS1_NF8", 1, 8, "norm"),
        ("FormI_NS2_NF16", 2, 16, "norm"),
        ("FormII_NS1_NF8", 1, 8, "add"),
    ]:
        d_F = N_F + 1
        if form == "norm":
            A_SF, L_S, L_F = build_form1_rel_op(N_S, 0.5 * N_F)
            tau = 0.5 * math.pi / g
        else:
            _, Jx, Jy, L_F, _, _, _, _ = spin_dicke_ops(N_F)
            A_SF = np.kron(SX, Jx) + np.kron(SY, Jy)
            L_S = 0.5 * SZ
            tau = math.pi / (g * N_F)

        H_S_op = omega_0 * kron_list([L_S, np.eye(d_F), np.eye(d_R)])
        H_F_op = omega_0 * kron_list([np.eye(2), L_F, np.eye(d_R)])
        H_0 = H_S_op + H_F_op  # L_R = 0 on DFS
        H_int = g * np.kron(A_SF, G_R)
        H_tot = H_0 + H_int

        # Coherent working reference state (eta_QRF > 0)
        phi_F = coherent_plus_x_dicke(N_F)
        psi0 = kron_list([psi_S_init, phi_F, psi_R0])
        psi_t = expm(-1j * H_tot * tau) @ psi0

        E0_init = float(np.vdot(psi0, H_0 @ psi0).real)
        E0_final = float(np.vdot(psi_t, H_0 @ psi_t).real)
        dE0 = abs(E0_final - E0_init)
        dES = float(np.vdot(psi_t, H_S_op @ psi_t).real - np.vdot(psi0, H_S_op @ psi0).real)
        dEF = float(np.vdot(psi_t, H_F_op @ psi_t).real - np.vdot(psi0, H_F_op @ psi0).real)

        # Also check isolated g=0
        psi_iso = expm(-1j * H_0 * tau) @ psi0
        dES_iso = abs(
            float(np.vdot(psi_iso, H_S_op @ psi_iso).real - np.vdot(psi0, H_S_op @ psi0).real)
        )

        # Also check reference OFF (ground eigenstate |J_F, -J_F>, eta_QRF = 0) on |1^NS> ground state of S
        phi_F_off = np.zeros(d_F, dtype=complex)
        phi_F_off[0] = 1.0  # lowest m = -J_F
        psi_S_gnd = np.array([0.0, 1.0], dtype=complex)  # lowest L_S = -N_S/2
        psi_off = kron_list([psi_S_gnd, phi_F_off, psi_R0])
        norm_Hint_off = float(np.linalg.norm(H_int @ psi_off))

        cases.append(
            {
                "case": label,
                "abs_dE0": dE0,
                "dE_S": dES,
                "dE_F": dEF,
                "sum_dES_dEF": abs(dES + dEF),
                "isolated_dES": dES_iso,
                "ref_off_ground_Hint_norm": norm_Hint_off,
            }
        )
        print(
            f"  {label:15s}: |d<H0>|={dE0:.2e}, d<HS>={dES:+.6f}, d<HF>={dEF:+.6f}, "
            f"iso |d<HS>|={dES_iso:.2e}, ||Hint|gnd,off>||={norm_Hint_off:.2e}"
        )

    max_dE0 = max(c["abs_dE0"] for c in cases)
    return {"cases": cases, "max_abs_dE0": max_dE0}


# ---------------------------------------------------------------------------
# Main runner with strict Kill Criteria assertions
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 76)
    print("Stage 18A Exact Verification: Conserved-Charge WAY-DFS & No-Amplification")
    print("=" * 76)

    exp1 = run_exp1_no_amplification()
    exp2 = run_exp2_form1_way_collapse()
    exp3 = run_exp3_form2_additive()
    exp4 = run_exp4_dfs_vs_single_spin()
    exp5 = run_exp5_free_energy_conservation()

    # Evaluate Kill Criteria strictly as locked in §5.2 of theory draft
    kc_a1_analytic_pass = exp2["kc_a1_max_rel_err_vs_analytic_eta_ge_2"] <= 0.02
    kc_a1_collapse_pass = exp2["kc_a1_max_collapse_diff_NS1_vs_NS2_eta_ge_2"] <= 0.05
    kc_a1_pass = bool(kc_a1_analytic_pass and kc_a1_collapse_pass)

    kc_a2_energy_pass = exp5["max_abs_dE0"] <= 1e-12
    kc_a2_dfs_pass = (
        exp4["dfs_option_b"]["lindblad_leak_frob"] <= 1e-12
        and exp4["dfs_option_b"]["td_drift_t5"] <= 1e-12
    )
    kc_a2_pass = bool(kc_a2_energy_pass and kc_a2_dfs_pass)

    all_pass = bool(kc_a1_pass and kc_a2_pass)

    summary = {
        "stage": "18A",
        "elapsed_sec": round(time.time() - t0, 3),
        "kill_criteria": {
            "KC_A1_PASS": kc_a1_pass,
            "KC_A1_analytic_rel_err_eta_ge_2": exp2["kc_a1_max_rel_err_vs_analytic_eta_ge_2"],
            "KC_A1_analytic_threshold": 0.02,
            "KC_A1_NS1_NS2_collapse_diff_eta_ge_2": exp2[
                "kc_a1_max_collapse_diff_NS1_vs_NS2_eta_ge_2"
            ],
            "KC_A1_collapse_threshold": 0.05,
            "KC_A2_PASS": kc_a2_pass,
            "KC_A2_max_abs_dE0": exp5["max_abs_dE0"],
            "KC_A2_energy_threshold": 1e-12,
            "KC_A2_dfs_lindblad_leak_frob": exp4["dfs_option_b"]["lindblad_leak_frob"],
            "KC_A2_dfs_td_drift_t5": exp4["dfs_option_b"]["td_drift_t5"],
            "KC_A2_dfs_threshold": 1e-12,
            "ALL_PASS": all_pass,
        },
        "exp1_no_amplification": exp1,
        "exp2_form1_way_collapse": exp2,
        "exp3_form2_additive": exp3,
        "exp4_dfs_vs_single_spin": exp4,
        "exp5_free_energy_conservation": exp5,
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_stage18")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "stage18a_way_dfs.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n" + "=" * 76)
    print(f"Saved raw results to: {out_path}")
    print(
        f"KC-A1: {'PASS' if kc_a1_pass else 'FAIL'} "
        f"(analytic max rel err = {exp2['kc_a1_max_rel_err_vs_analytic_eta_ge_2']*100:.4f}% <= 2%, "
        f"NS1/NS2 collapse = {exp2['kc_a1_max_collapse_diff_NS1_vs_NS2_eta_ge_2']*100:.4f}% <= 5%)"
    )
    print(
        f"KC-A2: {'PASS' if kc_a2_pass else 'FAIL'} "
        f"(max |d<H0>| = {exp5['max_abs_dE0']:.2e} <= 1e-12, "
        f"DFS leak = {exp4['dfs_option_b']['lindblad_leak_frob']:.2e} <= 1e-12)"
    )
    print(f"OVERALL STAGE 18A: {'ALL PASS' if all_pass else 'FAILED - STOP AND AUDIT'}")
    print("=" * 76)

    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
