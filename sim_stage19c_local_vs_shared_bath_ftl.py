"""
Stage 19C: Local KMS Baths (Exact Zero FTL) vs Shared Finite-Beta Bath (Lamb-Shift FTL)
=======================================================================================
Exact numerical verification of Theorem 19C and Kramers-Kronig positivity
Re chi_bath(0) > 0 (for all beta > 0) from:
    papers/scale_relativity/stage19_thermodynamic_observer_scale_relativity_draft.md

Kill Criteria (strictly enforced, raw JSON preserved on failure):
  - KC-19C: Local observer-carried KMS baths (beta_A, beta_B > 0) must satisfy
            D_FTL <= 1e-14 across all parameter sets and times; AND shared
            nonlocal finite-temperature bath (beta > 0) must exhibit Re chi(0) > 0
            and O(10^-1) Lamb-shift FTL (D_FTL >= 0.05) contrasted against exact
            zero FTL at beta = 0.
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


def trace_distance(rho1, rho2):
    diff = 0.5 * ((rho1 - rho2) + (rho1 - rho2).conj().T)
    evals = np.linalg.eigvalsh(diff)
    return float(0.5 * np.sum(np.abs(evals)))


def partial_trace_A_from_AB(rho_AB):
    """Given 4x4 rho_AB, return 2x2 rho_A = Tr_B(rho_AB)."""
    return np.trace(rho_AB.reshape((2, 2, 2, 2)), axis1=1, axis2=3)


def kms_spectral_J(omega, beta_O, gamma_B, tau_B):
    return 2.0 * gamma_B * expit(beta_O * omega) * np.exp(-0.5 * (omega ** 2) * (tau_B ** 2))


def build_ule_jump_op(evals, evecs, X_op, beta_O, gamma_B, tau_B):
    X_eig = evecs.conj().T @ X_op @ evecs
    omega_mat = evals[None, :] - evals[:, None]
    J_mat = kms_spectral_J(omega_mat, beta_O, gamma_B, tau_B)
    L_eig = np.sqrt(np.maximum(J_mat, 0.0)) * X_eig
    return evecs @ L_eig @ evecs.conj().T


def build_liouvillian(H, jump_ops):
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    L_sup = -1j * (np.kron(Id, H) - np.kron(H.T, Id))
    for L in jump_ops:
        LdL = L.conj().T @ L
        L_sup += np.kron(L.conj(), L) - 0.5 * np.kron(Id, LdL) - 0.5 * np.kron(LdL.T, Id)
    return L_sup


def evolve_rho_superop(U_sup, rho0):
    d = rho0.shape[0]
    return (U_sup @ rho0.reshape((d * d,), order="F")).reshape((d, d), order="F")


# ---------------------------------------------------------------------------
# Experiment 1 (KC-19C Part A): Local Observer-Carried KMS Baths -> Exact Zero FTL
# ---------------------------------------------------------------------------
def run_exp1_local_kms_zero_ftl():
    print("\n[Exp 1] Theorem 19C & KC-19C(a): Local observer-carried KMS baths (beta_A, beta_B > 0)...")
    psi_AB = np.array([math.sqrt(0.75), 0.0, 0.0, math.sqrt(0.25)], dtype=complex)
    rho_AB0 = np.outer(psi_AB, psi_AB.conj())
    t_grid = np.linspace(0.0, 10.0, 21)
    omega_A = 1.4
    omega_B = 1.8
    tau_B = 0.15

    H_A = 0.5 * omega_A * SZ
    ev_A, ec_A = np.linalg.eigh(H_A)

    combos = [
        (0.5, 0.5, 0.10, 0.10),
        (1.0, 3.0, 0.08, 0.20),
        (2.5, 5.0, 0.15, 0.30),
        (5.0, 0.2, 0.25, 0.12),
    ]
    rows = []
    max_d_ftl_all = 0.0
    for beta_A, beta_B, g_A, g_B in combos:
        # Alice's local ULE jumps (X_A = SX, SZ)
        L_A_ops = [
            np.kron(build_ule_jump_op(ev_A, ec_A, op, beta_A, g_A, tau_B), I2)
            for op in (SX, SZ)
        ]

        # Bob choice 1: H_B = 0.5*omega_B*SZ, bath coupled to {SX, SZ}
        # Bob choice 2: H_B = 0.5*omega_B*SX, bath coupled to {SZ, SY} (different Hamiltonian AND bath basis!)
        rhos_A_pair = []
        for H_B_loc, ops_B in [(0.5 * omega_B * SZ, (SX, SZ)), (0.5 * omega_B * SX, (SZ, SY))]:
            ev_B, ec_B = np.linalg.eigh(H_B_loc)
            L_B_ops = [
                np.kron(I2, build_ule_jump_op(ev_B, ec_B, op, beta_B, g_B, tau_B))
                for op in ops_B
            ]
            H_tot = np.kron(H_A, I2) + np.kron(I2, H_B_loc)
            L_sup = build_liouvillian(H_tot, L_A_ops + L_B_ops)
            rho_A_series = []
            for t in t_grid:
                rho_t = evolve_rho_superop(expm(L_sup * t), rho_AB0)
                rho_A_series.append(partial_trace_A_from_AB(rho_t))
            rhos_A_pair.append(rho_A_series)

        d_t = [trace_distance(r1, r2) for r1, r2 in zip(rhos_A_pair[0], rhos_A_pair[1])]
        max_d = max(d_t)
        max_d_ftl_all = max(max_d_ftl_all, max_d)
        rows.append(
            {
                "beta_A": beta_A,
                "beta_B": beta_B,
                "gamma_A": g_A,
                "gamma_B": g_B,
                "max_D_FTL": max_d,
            }
        )
        print(f"  Local baths (beta_A={beta_A:.1f}, beta_B={beta_B:.1f}): max D_FTL = {max_d:.3e}")

    return {"max_D_FTL_local": max_d_ftl_all, "rows": rows}


# ---------------------------------------------------------------------------
# Experiment 2 & 3 (KC-19C Part B): Shared Nonlocal Finite-Beta 6Q Spin Bath
#                                   + Exact Kramers-Kronig Re chi(0) > 0
# ---------------------------------------------------------------------------
def build_shared_spin_bath(N_bath=6, seed=42):
    """Non-integrable 6-qubit thermal bath (dim 64) with collective bath operator O_bath."""
    d_b = 2 ** N_bath
    rng = np.random.default_rng(seed)
    H_b = np.zeros((d_b, d_b), dtype=complex)
    O_b = np.zeros((d_b, d_b), dtype=complex)
    for k in range(N_bath):
        ox = [I2] * N_bath
        ox[k] = SX
        oz = [I2] * N_bath
        oz[k] = SZ
        H_b += rng.uniform(0.4, 1.1) * kron_list(ox) + rng.uniform(-0.6, 0.6) * kron_list(oz)
        O_b += kron_list(oz) / math.sqrt(N_bath)
    for k in range(N_bath - 1):
        for pauli, w in [(SX, 0.7), (SY, 0.5), (SZ, 0.9)]:
            op = [I2] * N_bath
            op[k] = pauli
            op[k + 1] = pauli
            H_b += w * kron_list(op)
    return H_b, O_b


def _run_shared_bath_sweep(H_b, O_b, ev_b, ec_b, O_eig, psi_AB, lam, beta_grid, t_grid):
    d_b = H_b.shape[0]
    I_AB = np.eye(4, dtype=complex)
    C1 = np.kron(SZ, I2) + np.kron(I2, SZ)
    C2 = np.kron(SZ, I2) + np.kron(I2, SX)
    H1 = np.kron(I_AB, H_b) + lam * np.kron(C1, O_b)
    H2 = np.kron(I_AB, H_b) + lam * np.kron(C2, O_b)
    ev1, ec1 = np.linalg.eigh(H1)
    ev2, ec2 = np.linalg.eigh(H2)

    V_init = np.kron(psi_AB[:, None], ec_b)  # (4*64, 64)
    C1_init = ec1.conj().T @ V_init
    C2_init = ec2.conj().T @ V_init

    rows = []
    for beta in beta_grid:
        e_sh = ev_b - np.min(ev_b)
        p_b = np.exp(-beta * e_sh)
        p_b /= np.sum(p_b)

        re_chi_0 = 0.0
        re_chi_0_tanh = 0.0
        for n in range(d_b):
            for m in range(d_b):
                dE = ev_b[m] - ev_b[n]
                if dE > 1e-10:
                    w_nm = abs(O_eig[n, m]) ** 2
                    re_chi_0 += 2.0 * (p_b[n] - p_b[m]) * w_nm / dE
                    re_chi_0_tanh += 2.0 * math.tanh(0.5 * beta * dE) * (p_b[n] + p_b[m]) * w_nm / dE
        kk_err = abs(re_chi_0 - re_chi_0_tanh)

        d_ftl_t = []
        for t in t_grid:
            U1_V = ec1 @ (np.exp(-1j * ev1 * t)[:, None] * C1_init)
            U2_V = ec2 @ (np.exp(-1j * ev2 * t)[:, None] * C2_init)
            a1 = U1_V.reshape((2, 2 * d_b, d_b))
            a2 = U2_V.reshape((2, 2 * d_b, d_b))
            rho_A1 = np.einsum("k,ijk,ljk->il", p_b, a1, a1.conj())
            rho_A2 = np.einsum("k,ijk,ljk->il", p_b, a2, a2.conj())
            d_ftl_t.append(trace_distance(rho_A1, rho_A2))

        max_d_ftl = float(max(d_ftl_t))
        t_peak = float(t_grid[int(np.argmax(d_ftl_t))])

        H_L1 = -(lam ** 2) * re_chi_0 * np.kron(SZ, SZ)
        H_L2 = -(lam ** 2) * re_chi_0 * np.kron(SZ, SX)
        d_lamb_max = 0.0
        for t in t_grid:
            p1 = expm(-1j * H_L1 * t) @ psi_AB
            p2 = expm(-1j * H_L2 * t) @ psi_AB
            rA1 = partial_trace_A_from_AB(np.outer(p1, p1.conj()))
            rA2 = partial_trace_A_from_AB(np.outer(p2, p2.conj()))
            d_lamb_max = max(d_lamb_max, trace_distance(rA1, rA2))

        rows.append(
            {
                "beta": beta,
                "Re_chi_0": re_chi_0,
                "KK_tanh_identity_err": kk_err,
                "max_D_FTL_exact_6Q_bath": max_d_ftl,
                "t_peak": t_peak,
                "max_D_FTL_2nd_order_Lamb": d_lamb_max,
            }
        )
        print(
            f"  [lam={lam:.2f}] beta={beta:4.2f}: Re chi(0)={re_chi_0:.5f} (KK err={kk_err:.1e}), "
            f"max D_FTL(6Q)={max_d_ftl:.5f} (t={t_peak:.2f}), Lamb-shift D_FTL={d_lamb_max:.5f}"
        )
    return rows


def run_exp2_shared_bath_and_kk():
    print("\n[Exp 2 & 3] Theorem 19C & KC-19C(b): Shared 6Q finite-beta bath & Kramers-Kronig Re chi(0)...")
    N_bath = 6
    H_b, O_b = build_shared_spin_bath(N_bath=N_bath, seed=42)
    ev_b, ec_b = np.linalg.eigh(H_b)
    O_eig = ec_b.conj().T @ O_b @ ec_b

    psi_AB = np.array([math.sqrt(0.75), 0.0, 0.0, math.sqrt(0.25)], dtype=complex)
    t_grid = np.linspace(0.0, 4.0, 41)
    beta_grid = [0.0, 0.15, 0.35, 0.70, 1.20, 2.00, 3.00]

    print("  -- Primary coupling (lambda = 0.65) --")
    rows_main = _run_shared_bath_sweep(H_b, O_b, ev_b, ec_b, O_eig, psi_AB, 0.65, beta_grid, t_grid)

    print("  -- Weak-coupling contrast (lambda = 0.25, separating O(lam^2) Lamb shift vs O(lam^4) residual) --")
    rows_weak = _run_shared_bath_sweep(H_b, O_b, ev_b, ec_b, O_eig, psi_AB, 0.25, beta_grid, t_grid)

    return {
        "N_bath": N_bath,
        "lambda": 0.65,
        "rows": rows_main,
        "weak_coupling_lam025": {
            "lambda": 0.25,
            "rows": rows_weak,
        },
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("Stage 19C Exact Verification: Local KMS Baths vs Shared Finite-Beta FTL")
    print("=" * 78)

    exp1 = run_exp1_local_kms_zero_ftl()
    exp2 = run_exp2_shared_bath_and_kk()

    r_beta0 = exp2["rows"][0]
    r_betahi = exp2["rows"][-1]
    rw_beta0 = exp2["weak_coupling_lam025"]["rows"][0]
    rw_betahi = exp2["weak_coupling_lam025"]["rows"][-1]

    kc_19c_local_pass = bool(exp1["max_D_FTL_local"] <= 1e-14)
    kc_19c_beta0_pass = bool(
        abs(r_beta0["Re_chi_0"]) <= 1e-14
        and r_beta0["max_D_FTL_2nd_order_Lamb"] <= 1e-14
    )
    kc_19c_shared_pass = bool(
        r_betahi["Re_chi_0"] > 0.10
        and r_betahi["max_D_FTL_exact_6Q_bath"] >= 0.05
        and r_betahi["max_D_FTL_exact_6Q_bath"] > r_beta0["max_D_FTL_exact_6Q_bath"] + 0.05
    )
    kc_19c_pass = bool(kc_19c_local_pass and kc_19c_beta0_pass and kc_19c_shared_pass)

    summary = {
        "stage": "19C",
        "elapsed_sec": round(time.time() - t0, 3),
        "kill_criteria": {
            "KC_19C_PASS": kc_19c_pass,
            "KC_19C_local_pass": kc_19c_local_pass,
            "KC_19C_beta0_2nd_order_zero_pass": kc_19c_beta0_pass,
            "KC_19C_shared_finite_beta_pass": kc_19c_shared_pass,
            "max_D_FTL_local_KMS": exp1["max_D_FTL_local"],
            "local_threshold": 1e-14,
            "shared_beta0_Re_chi0": r_beta0["Re_chi_0"],
            "shared_beta0_Lamb_D_FTL": r_beta0["max_D_FTL_2nd_order_Lamb"],
            "shared_beta0_6Q_residual_lam065": r_beta0["max_D_FTL_exact_6Q_bath"],
            "shared_beta3_6Q_D_FTL_lam065": r_betahi["max_D_FTL_exact_6Q_bath"],
            "shared_beta3_minus_beta0_lam065": r_betahi["max_D_FTL_exact_6Q_bath"] - r_beta0["max_D_FTL_exact_6Q_bath"],
            "shared_beta3_Re_chi0": r_betahi["Re_chi_0"],
            "weak_lam025_beta0_6Q_residual": rw_beta0["max_D_FTL_exact_6Q_bath"],
            "weak_lam025_beta3_6Q_D_FTL": rw_betahi["max_D_FTL_exact_6Q_bath"],
            "weak_lam025_beta3_over_beta0_ratio": rw_betahi["max_D_FTL_exact_6Q_bath"] / max(rw_beta0["max_D_FTL_exact_6Q_bath"], 1e-15),
            "ALL_PASS": kc_19c_pass,
        },
        "exp1_local_kms_zero_ftl": exp1,
        "exp2_shared_bath_and_kk": exp2,
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_stage19")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "stage19c_local_vs_shared_bath_ftl.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n" + "=" * 78)
    print(f"Saved raw results to: {out_path}")
    print(
        f"KC-19C: {'PASS' if kc_19c_pass else 'FAIL'} "
        f"(local beta>0 max D_FTL={exp1['max_D_FTL_local']:.2e} <= 1e-14; "
        f"beta=0 Lamb={r_beta0['max_D_FTL_2nd_order_Lamb']:.2e}; "
        f"lam=0.65: b0={r_beta0['max_D_FTL_exact_6Q_bath']:.4f} -> b3={r_betahi['max_D_FTL_exact_6Q_bath']:.4f}; "
        f"lam=0.25: b0={rw_beta0['max_D_FTL_exact_6Q_bath']:.5f} -> b3={rw_betahi['max_D_FTL_exact_6Q_bath']:.5f})"
    )
    print(f"OVERALL STAGE 19C: {'ALL PASS' if kc_19c_pass else 'FAILED - STOP AND AUDIT'}")
    print("=" * 78)

    if not kc_19c_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
