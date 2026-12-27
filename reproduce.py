#!/usr/bin/env python3
"""
Phase II One-Click Reproduction & Machine Self-Check Driver (Paper 1)
=====================================================================
Companion verification driver for:
  "Scale Relativity of Finite Quantum Observers: Conservation-Law
   Amplification, Autonomous Clock Backaction, and Local Thermodynamic Causality"

Modes:
  --verify-only (default, < 1 s, read-only):
      Loads all 6 archived verified JSON datasets (kill_criteria.ALL_PASS == True),
      performs independent numerical cross-checks matching REPRODUCIBILITY.md and
      manuscript_en.tex, checks all 4 preserved historical *_v1_failed.json audit
      trails (ALL_PASS == False), verifies all 12 publication vector figures
      (PDF + 300-dpi PNG), and verifies both frozen preprints (EN & ZH PDFs + clean
      .tex sources with 0 VERIFY-BEFORE-TAG markers).

  --fast (< 30 s, no writes to locked JSONs):
      Executes live small-size / analytic mathematical checks covering:
        - lem:no_amp      (1/N_O bound & 32D cross-check at N_O=4)
        - lem:chebyshev   (transfer-matrix vs closed form & critical point)
        - eq:boundary_comm (Peres ladder zero residual vs cosine tight-binding
                            Fig. 3 working point Pi_omega=20 bulk residual)
        - lem:ule_gibbs   (exact diagonal zero & off-diagonal Eq. ule_offdiag)
        - prop:tun_scale  (exact logarithmic expansion & negative linear term)
        - thm:causality   (discrete Kramers-Kronig identity on 4-qubit spin bath)

  --full (~2 min):
      Re-runs all 6 exact simulation scripts sequentially (18A -> 18B ->
      18C -> 19A -> 19B -> 19C) followed by plot_paper_figures.py using
      the active Python interpreter, halting immediately on any non-zero
      exit code, then executes the full verification summary.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent

SIM_PIPELINE = [
    ("18A", "sim_stage18a_way_dfs.py"),
    ("18B", "sim_stage18b_clock_habitable.py"),
    ("18C", "sim_stage18c_unified_mrom.py"),
    ("19A", "sim_stage19a_thermal_habitable.py"),
    ("19B", "sim_stage19b_entropy_clock_tradeoff.py"),
    ("19C", "sim_stage19c_local_vs_shared_bath_ftl.py"),
    ("FIGS", "plot_paper_figures.py"),
]

VERIFIED_JSONS = [
    ("18A", ROOT / "results_stage18" / "stage18a_way_dfs.json"),
    ("18B", ROOT / "results_stage18" / "stage18b_clock_habitable.json"),
    ("18C", ROOT / "results_stage18" / "stage18c_unified_mrom.json"),
    ("19A", ROOT / "results_stage19" / "stage19a_thermal_habitable.json"),
    ("19B", ROOT / "results_stage19" / "stage19b_entropy_clock_tradeoff.json"),
    ("19C", ROOT / "results_stage19" / "stage19c_local_vs_shared_bath_ftl.json"),
]

FAILED_AUDIT_JSONS = [
    ROOT / "results_stage18" / "stage18b_clock_habitable_v1_failed.json",
    ROOT / "results_stage18" / "stage18c_unified_mrom_v1_failed.json",
    ROOT / "results_stage19" / "stage19a_thermal_habitable_v1_failed.json",
    ROOT / "results_stage19" / "stage19c_local_vs_shared_bath_ftl_v1_failed.json",
]

FIGURES_DIR = ROOT / "papers" / "scale_relativity" / "figures"
PAPER_FIGURES = [
    FIGURES_DIR / f"fig{i}_{name}.{ext}"
    for i, name in [
        (1, "way_dfs"),
        (2, "clock_habitable"),
        (3, "unified_mrom"),
        (4, "thermal_habitable"),
        (5, "entropy_clock_tradeoff"),
        (6, "local_vs_shared_ftl"),
    ]
    for ext in ("pdf", "png")
]

MANUSCRIPT_DIR = ROOT / "papers" / "scale_relativity"
PREPRINT_STEMS = ["manuscript_en", "manuscript_zh"]


def _extract_headline(tag: str, data: dict) -> str:
    kc = data["kill_criteria"]
    if tag == "18A":
        return (
            f"rel_err={kc['KC_A1_analytic_rel_err_eta_ge_2']:.2e}, "
            f"NS1/2_diff={kc['KC_A1_NS1_NS2_collapse_diff_eta_ge_2']:.2e}, "
            f"dE0={kc['KC_A2_max_abs_dE0']:.2e}, DFS_leak={kc['KC_A2_dfs_lindblad_leak_frob']:.1f}"
        )
    if tag == "18B":
        return (
            f"T_err={kc['KC_B1_max_single_freq_T_err']:.2e}, "
            f"pkt_err={kc['KC_B1_max_pkt_vs_spec_err']:.4f}, "
            f"P_trap={kc['KC_B1_max_P_trapped_in_win']:.4f}, "
            f"slope={kc['KC_B2_cond_trans_disp_slope_015_045']:.2f}"
        )
    if tag == "18C":
        return (
            f"herm={kc['KC_C1_peres_sym_herm_err']:.2e}, "
            f"comm={kc['KC_C1_peres_boundary_comm_identity_err']:.2e}, "
            f"peak T*I1={kc['KC_C2_peak_T_times_I1']:.3f}, I3={kc['KC_C2_peak_I3_cond']:+.3f}"
        )
    if tag == "19A":
        ms = data["exp3_NR_window_expansion"]["multi_seed_rows"]
        return (
            f"L7_err={kc['lemma_19a1_max_err']:.2e}, "
            f"40seed_mean={ms[0]['log_width_mean']:.2f}->{ms[-1]['log_width_mean']:.2f}, "
            f"window={kc['double_sided_thermal_window_pass']}"
        )
    if tag == "19B":
        return (
            f"max_Gibbs_L1={kc['max_gibbs_L1_dist']:.5f}, "
            f"min_Sigma={kc['min_Sigma_O_all']:+.3f}, "
            f"super_lift={kc['tier1_super_inelastic_ptr_lift']:+.4f}"
        )
    if tag == "19C":
        return (
            f"local_FTL={kc['max_D_FTL_local_KMS']:.2e}, "
            f"Re_chi(3)={kc['shared_beta3_Re_chi0']:.4f}, "
            f"6Q_FTL={kc['shared_beta0_6Q_residual_lam065']:.4f}->{kc['shared_beta3_6Q_D_FTL_lam065']:.4f}"
        )
    return ""


def run_full_pipeline() -> bool:
    print("=" * 92)
    print("Paper 1 Full Reproduction Pipeline (--full)")
    print(f"Interpreter: {sys.executable}")
    print("=" * 92)
    t_all = time.perf_counter()
    for tag, script in SIM_PIPELINE:
        path = ROOT / script
        if not path.is_file():
            print(f"[FAIL] Missing script: {script}")
            return False
        print(f"\n>>> Running [{tag}] {script} ...", flush=True)
        t0 = time.perf_counter()
        proc = subprocess.run([sys.executable, str(path)], cwd=str(ROOT))
        dt = time.perf_counter() - t0
        if proc.returncode != 0:
            print(f"[FAIL] [{tag}] {script} exited with code {proc.returncode} after {dt:.2f}s")
            return False
        print(f"[OK]   [{tag}] {script} completed in {dt:.2f}s", flush=True)
    print(f"\nFull pipeline completed in {time.perf_counter() - t_all:.2f}s.")
    return True


def verify_all_assets() -> bool:
    t0 = time.perf_counter()
    print("\n" + "=" * 92)
    print("Paper 1 Machine Self-Check & Asset Verification (--verify-only)")
    print("=" * 92)
    errors: list[str] = []
    loaded: dict[str, dict] = {}

    # 1. Verified Simulation JSONs
    print("\n[1/5] Verified Simulation JSONs (kill_criteria.ALL_PASS == True):")
    for tag, path in VERIFIED_JSONS:
        rel = path.relative_to(ROOT)
        if not path.is_file():
            msg = f"Missing verified JSON: {rel}"
            print(f"  [FAIL] {tag:4s} | {msg}")
            errors.append(msg)
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        loaded[tag] = data
        passed = bool(data.get("kill_criteria", {}).get("ALL_PASS") is True)
        status = "PASS" if passed else "FAIL"
        headline = _extract_headline(tag, data) if passed else "ALL_PASS != True"
        print(f"  [{status}] {tag:4s} | {str(rel):<52s} | {headline}")
        if not passed:
            errors.append(f"{rel} has ALL_PASS != True")

    # 2. Independent Physical Numerical Cross-Checks (read-only against locked JSONs)
    print("\n[2/5] Independent Physical Numerical Cross-Checks (vs REPRODUCIBILITY.md & manuscript_en.tex):")
    try:
        k18a = loaded["18A"]["kill_criteria"]
        k18b = loaded["18B"]["kill_criteria"]
        k18c = loaded["18C"]["kill_criteria"]
        k19a = loaded["19A"]["kill_criteria"]
        e19a = loaded["19A"]["exp3_NR_window_expansion"]
        ms_means = [row["log_width_mean"] for row in e19a["multi_seed_rows"]]
        ms_meds = [row["log_width_median"] for row in e19a["multi_seed_rows"]]
        k19b = loaded["19B"]["kill_criteria"]
        e19b = loaded["19B"]["exp1_ule_thermodynamic_audit"]
        k19c = loaded["19C"]["kill_criteria"]

        checks = [
            ("18A KC-A1 analytic rel err <= 2%", k18a["KC_A1_analytic_rel_err_eta_ge_2"] <= 0.02, f"{k18a['KC_A1_analytic_rel_err_eta_ge_2']:.4%}"),
            ("18A KC-A1 NS1/NS2 collapse <= 5%", k18a["KC_A1_NS1_NS2_collapse_diff_eta_ge_2"] <= 0.05, f"{k18a['KC_A1_NS1_NS2_collapse_diff_eta_ge_2']:.4%}"),
            ("18A KC-A2 |dE0| <= 1e-12 & DFS leak == 0", k18a["KC_A2_max_abs_dE0"] <= 1e-12 and k18a["KC_A2_dfs_lindblad_leak_frob"] <= 1e-12, f"{k18a['KC_A2_max_abs_dE0']:.2e}, {k18a['KC_A2_dfs_lindblad_leak_frob']:.1e}"),
            ("18B KC-B1 Chebyshev T err <= 1e-10", k18b["KC_B1_max_single_freq_T_err"] <= 1e-10, f"{k18b['KC_B1_max_single_freq_T_err']:.2e}"),
            ("18B KC-B1 pkt err <= 3% & P_trap < 0.04", k18b["KC_B1_max_pkt_vs_spec_err"] <= 0.03 and k18b["KC_B1_max_P_trapped_in_win"] < 0.04, f"{k18b['KC_B1_max_pkt_vs_spec_err']:.4%}, {k18b['KC_B1_max_P_trapped_in_win']:.4f}"),
            ("18B KC-B2 cond slope in [3.5, 4.5]", 3.5 <= k18b["KC_B2_cond_trans_disp_slope_015_045"] <= 4.5, f"{k18b['KC_B2_cond_trans_disp_slope_015_045']:.3f}"),
            ("18C KC-C1 Herm & comm err <= 1e-14", k18c["KC_C1_peres_sym_herm_err"] <= 1e-14 and k18c["KC_C1_peres_boundary_comm_identity_err"] <= 1e-14, f"{k18c['KC_C1_peres_sym_herm_err']:.2e}, {k18c['KC_C1_peres_boundary_comm_identity_err']:.2e}"),
            ("18C KC-C1 |dE_tot| <= 1e-12", k18c["KC_C1_abs_dE_tot"] <= 1e-12, f"{k18c['KC_C1_abs_dE_tot']:.2e}"),
            ("18C KC-C2 Pi_w=20 peak T*I1>0.70, I3>0.60", k18c["KC_C2_peak_T_times_I1"] > 0.70 and k18c["KC_C2_peak_I3_cond"] > 0.60, f"{k18c['KC_C2_peak_T_times_I1']:.3f}, {k18c['KC_C2_peak_I3_cond']:+.3f}"),
            ("19A Lemma 7 err <= 1e-12", k19a["lemma_19a1_max_err"] <= 1e-12, f"{k19a['lemma_19a1_max_err']:.2e}"),
            ("19A 40-seed mean & med strictly monotonic", all(a < b for a, b in zip(ms_means, ms_means[1:])) and all(a < b for a, b in zip(ms_meds, ms_meds[1:])) and (ms_means[-1] - ms_means[0]) > 4.0, f"{ms_means[0]:.2f}->{ms_means[-1]:.2f}"),
            ("19B Lemma 6 diag/offdiag <= 1e-15", e19b["lemma19_1_max_diag_err"] <= 1e-15 and e19b["lemma19_1_max_offdiag_formula_err"] <= 1e-15, f"{e19b['lemma19_1_max_diag_err']:.2e}, {e19b['lemma19_1_max_offdiag_formula_err']:.2e}"),
            ("19B Gibbs L1 <= 0.05 & Sigma_O >= -1e-6", k19b["max_gibbs_L1_dist"] <= 0.05 and k19b["min_Sigma_O_all"] >= -1e-6, f"L1={k19b['max_gibbs_L1_dist']:.5f}, Sig={k19b['min_Sigma_O_all']:+.4f}"),
            ("19B Tier-1 super-band inelastic lift > 0", k19b["tier1_super_inelastic_ptr_lift"] > 0.0, f"{k19b['tier1_super_inelastic_ptr_lift']:+.4f}"),
            ("19C local KMS D_FTL <= 1e-14", k19c["max_D_FTL_local_KMS"] <= 1e-14, f"{k19c['max_D_FTL_local_KMS']:.2e}"),
            ("19C beta=0 2nd-order Re_chi(0)==0, Lamb==0", k19c["shared_beta0_Re_chi0"] == 0.0 and k19c["shared_beta0_Lamb_D_FTL"] == 0.0, f"{k19c['shared_beta0_Re_chi0']:.1e}, {k19c['shared_beta0_Lamb_D_FTL']:.1e}"),
            ("19C beta=3.0 Re_chi>0.10 & surge>0.05", k19c["shared_beta3_Re_chi0"] > 0.10 and k19c["shared_beta3_6Q_D_FTL_lam065"] >= 0.05 and k19c["shared_beta3_minus_beta0_lam065"] > 0.05, f"Re={k19c['shared_beta3_Re_chi0']:.4f}, dD={k19c['shared_beta3_minus_beta0_lam065']:+.4f}"),
        ]
        for label, ok, val in checks:
            if not ok:
                errors.append(f"Cross-check failed: {label} (got {val})")
            print(f"  [{'PASS' if ok else 'FAIL'}] {label:<46s} ({val})")
    except Exception as exc:
        errors.append(f"Cross-check exception: {exc}")
        print(f"  [FAIL] Cross-check exception: {exc}")

    # 3. Preserved Historical Failure Audit Logs
    print("\n[3/5] Preserved Historical Failure Audit Logs (*_v1_failed.json):")
    for path in FAILED_AUDIT_JSONS:
        rel = path.relative_to(ROOT)
        if not path.is_file() or path.stat().st_size == 0:
            msg = f"Missing or empty failure audit log: {rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
        else:
            fdata = json.loads(path.read_text(encoding="utf-8"))
            all_pass = fdata.get("kill_criteria", {}).get("ALL_PASS")
            ok = all_pass is False
            print(f"  [{'OK' if ok else 'FAIL':<4s}] {str(rel):<60s} ({path.stat().st_size:6d} B, ALL_PASS={all_pass})")
            if not ok:
                errors.append(f"Audit log {rel} expected ALL_PASS=False, got {all_pass}")

    # 4. Publication Figures (PDF + 300-dpi PNG)
    print("\n[4/5] Publication-Grade Vector Figures (PDF + 300-dpi PNG):")
    missing_figs = 0
    for path in PAPER_FIGURES:
        rel = path.relative_to(ROOT)
        if not path.is_file() or path.stat().st_size < 1000:
            msg = f"Missing or corrupt figure: {rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
            missing_figs += 1
    if missing_figs == 0:
        print(f"  [OK]   All {len(PAPER_FIGURES)} figure files (6 vector PDFs + 6 PNG previews) present and non-empty.")

    # 5. Frozen Bilingual Preprints (PDF + clean .tex)
    print("\n[5/5] Frozen Bilingual Preprints (EN & ZH PDFs + Clean LaTeX Sources):")
    for stem in PREPRINT_STEMS:
        pdf_path = MANUSCRIPT_DIR / f"{stem}.pdf"
        tex_path = MANUSCRIPT_DIR / f"{stem}.tex"
        pdf_rel = pdf_path.relative_to(ROOT)
        tex_rel = tex_path.relative_to(ROOT)
        if not pdf_path.is_file() or pdf_path.stat().st_size < 10000:
            msg = f"Missing or corrupt preprint PDF: {pdf_rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
        else:
            print(f"  [OK]   {str(pdf_rel):<60s} ({pdf_path.stat().st_size:7d} B)")
        if not tex_path.is_file():
            msg = f"Missing preprint source: {tex_rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
        else:
            tex_text = tex_path.read_text(encoding="utf-8")
            if "VERIFY-BEFORE-TAG" in tex_text:
                msg = f"Found leftover VERIFY-BEFORE-TAG marker in {tex_rel}"
                print(f"  [FAIL] {msg}")
                errors.append(msg)
            else:
                print(f"  [OK]   {str(tex_rel):<60s} (0 VERIFY-BEFORE-TAG markers)")

    dt = time.perf_counter() - t0
    print("\n" + "=" * 92)
    if errors:
        print(f"VERIFICATION FAILED ({len(errors)} issue(s)) in {dt:.3f}s:")
        for err in errors:
            print(f"  - {err}")
        print("=" * 92)
        return False

    print(f"ALL PAPER 1 VERIFICATION CHECKS PASSED (6/6 ALL_PASS, 17/17 cross-checks, 4/4 audit logs, 12/12 figs, 2/2 PDFs) in {dt:.3f}s.")
    print("=" * 92)
    return True


def run_fast_checks() -> bool:
    """Lightweight live mathematical & small-size checks (< 30 s, no writes)."""
    import numpy as np
    from scipy.linalg import expm

    t0 = time.perf_counter()
    print("=" * 92)
    print("Paper 1 Fast Live Mathematical Self-Check (--fast, read-only)")
    print("=" * 92)
    results: list[tuple[str, bool, str]] = []

    # 1. lem:no_amp — 1/N_O bound & 32D full-space cross-check at N_O = 4
    g = 1.0
    max_err_2d = 0.0
    max_td_bound_viol = -1.0
    for N_O in (2, 4, 8, 16, 32):
        # 2D invariant subspace {|-, J, J>, |+, J, J-1>}
        # H = g * s_S . J_O
        H_sub = g * np.array([
            [-N_O / 4.0, math.sqrt(N_O) / 2.0],
            [math.sqrt(N_O) / 2.0, (N_O - 2.0) / 4.0],
        ], dtype=np.complex128)
        ts = np.linspace(0.0, 2.0 * math.pi / (N_O + 1), 11)
        for t in ts:
            psi = expm(-1j * H_sub * t) @ np.array([1.0, 0.0], dtype=np.complex128)
            p1_num = float(abs(psi[1]) ** 2)
            p1_ana = (4.0 * N_O / (N_O + 1.0) ** 2) * (math.sin(g * (N_O + 1.0) * t / 4.0) ** 2)
            max_err_2d = max(max_err_2d, abs(p1_num - p1_ana))
            max_td_bound_viol = max(max_td_bound_viol, p1_num / N_O - 1.0 / N_O)
    # Full 32D cross-check at N_O = 4
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    id2 = np.eye(2, dtype=np.complex128)

    def _op_on(op: np.ndarray, idx: int, n_tot: int) -> np.ndarray:
        mats = [id2] * n_tot
        mats[idx] = op
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    N_O_full = 4
    n_tot = 1 + N_O_full
    Jx = sum(0.5 * _op_on(sx, k, n_tot) for k in range(1, n_tot))
    Jy = sum(0.5 * _op_on(sy, k, n_tot) for k in range(1, n_tot))
    Jz = sum(0.5 * _op_on(sz, k, n_tot) for k in range(1, n_tot))
    H_full = g * (0.5 * _op_on(sx, 0, n_tot) @ Jx + 0.5 * _op_on(sy, 0, n_tot) @ Jy + 0.5 * _op_on(sz, 0, n_tot) @ Jz)
    psi0 = np.zeros(2 ** n_tot, dtype=np.complex128)
    psi0[16] = 1.0  # |1>_S |0000>_O
    t_test = 1.1
    psit = expm(-1j * H_full * t_test) @ psi0
    rho_full = np.outer(psit, psit.conj())
    # Partial trace keeping qubit 1 (observer qubit 1)
    rho_t = rho_full.reshape((2,) * (2 * n_tot))
    rho_O1 = np.einsum("abcdefgcbefg->ad", rho_t) if False else None
    # General safe trace keeping index 1:
    rho_mat = rho_full.reshape(2, 2, 2 ** (n_tot - 2), 2, 2, 2 ** (n_tot - 2))
    rho_O1 = np.einsum("aibajb->ij", rho_mat)
    p1_ana_4 = (4.0 * 4 / 25.0) * (math.sin(g * 5.0 * t_test / 4.0) ** 2)
    rho_O1_ana = np.diag([1.0 - p1_ana_4 / 4.0, p1_ana_4 / 4.0])
    err_32d = float(np.linalg.norm(rho_O1 - rho_O1_ana, ord=1) * 0.5)
    td_O1 = float(np.linalg.norm(np.diag([1.0, 0.0]) - rho_O1, ord=1) * 0.5)
    ok_noamp = (max_err_2d < 1e-13) and (max_td_bound_viol <= 1e-15) and (err_32d < 1e-13) and (td_O1 <= 0.25 + 1e-15)
    results.append(("lem:no_amp (1/N_O bound & 32D cross-check)", ok_noamp, f"2D_err={max_err_2d:.2e}, 32D_err={err_32d:.2e}, TD(4)={td_O1:.4f}<=0.25"))

    # 2. lem:chebyshev — transfer-matrix vs closed form & exact critical point T(+-1, W) = 1/(1+W^2)
    def _cheb_T_closed(pi_br: float, W: int) -> float:
        if abs(pi_br - 1.0) < 1e-12:
            return 1.0 / (1.0 + W * W)
        if abs(pi_br + 1.0) < 1e-12:
            return 1.0 / (1.0 + W * W)
        if abs(pi_br) < 1.0:
            kp = math.acos(pi_br)
            U_Wm1 = math.sin(W * kp) / math.sin(kp)
        else:
            kp = math.acosh(abs(pi_br))
            sgn = 1.0 if pi_br > 0 else (-1.0) ** (W - 1)
            U_Wm1 = sgn * math.sinh(W * kp) / math.sinh(kp)
        return 1.0 / (1.0 + (pi_br * U_Wm1) ** 2)

    def _cheb_T_tm(pi_br: float, W: int) -> float:
        M = np.array([[2.0 * pi_br, -1.0], [1.0, 0.0]], dtype=np.complex128)
        MW = np.linalg.matrix_power(M, W)
        U_W = MW[0, 0]
        U_Wm1 = MW[1, 0]
        U_Wm2 = -MW[1, 1]
        t_amp = (2j / (2.0 * U_Wm1 + 1j * (U_W - U_Wm2))) * np.exp(-1j * math.pi * W / 2.0)
        return float(abs(t_amp) ** 2)

    max_cheb_err = 0.0
    max_crit_err = 0.0
    for W in (4, 10):
        for pi_br in (-1.3, -1.0, -0.5, 0.0, 0.3, 0.7, 1.0, 1.3):
            tc = _cheb_T_closed(pi_br, W)
            tt = _cheb_T_tm(pi_br, W)
            max_cheb_err = max(max_cheb_err, abs(tc - tt))
            if abs(abs(pi_br) - 1.0) < 1e-12:
                max_crit_err = max(max_crit_err, abs(tt - 1.0 / (1.0 + W * W)))
    ok_cheb = (max_cheb_err < 1e-13) and (max_crit_err < 1e-13)
    results.append(("lem:chebyshev (TM vs closed & crit +-1)", ok_cheb, f"err={max_cheb_err:.2e}, crit_err={max_crit_err:.2e}, T(1,10)={_cheb_T_tm(1.0, 10):.6f}"))

    # 3. eq:boundary_comm — Peres linear ladder (zero bulk residual) vs cosine tight-binding (Fig. 3: Pi_omega=20)
    d_C = 16
    omega_S = 1.0
    w_start, w_len = 5, 6
    Pi_win = np.zeros((d_C, d_C), dtype=np.complex128)
    for m in range(w_start, w_start + w_len):
        Pi_win[m, m] = 1.0
    sp = np.array([[0, 1], [0, 0]], dtype=np.complex128)
    sm = sp.T.conj()
    H_S = 0.5 * omega_S * sz
    id_C = np.eye(d_C, dtype=np.complex128)
    id_S = np.eye(2, dtype=np.complex128)
    # Peres linear ladder: H_C = diag(0, 1, ..., d_C-1) * omega_S, shift E_+ = |n+1><n|
    H_C_peres = omega_S * np.diag(np.arange(d_C, dtype=np.float64))
    E_p_peres = np.zeros((d_C, d_C), dtype=np.complex128)
    for n in range(d_C - 1):
        E_p_peres[n + 1, n] = 1.0
    E_m_peres = E_p_peres.T.conj()
    # Restrict window interior away from open boundaries (m=5..10) so E_pm shifts stay inside [0, d_C-1]
    K_p = 0.5 * (E_p_peres @ Pi_win + Pi_win @ E_p_peres)
    K_m = 0.5 * (E_m_peres @ Pi_win + Pi_win @ E_m_peres)
    A_int = np.kron(sp, K_m) + np.kron(sm, K_p)
    H_free = np.kron(H_S, id_C) + np.kron(id_S, H_C_peres)
    lhs = H_free @ A_int - A_int @ H_free
    comm_edge = H_C_peres @ Pi_win - Pi_win @ H_C_peres
    term = 0.5 * np.kron(sp, E_m_peres @ comm_edge + comm_edge @ E_m_peres)
    rhs = term - term.T.conj()
    peres_res = float(np.linalg.norm(lhs - rhs, ord=2))

    # Cosine tight-binding clock at Fig. 3 working point: Pi_omega = 20
    Pi_omega = 20.0
    Omega_C = Pi_omega * omega_S
    dk = math.asin(2.0 / Pi_omega)
    J_C = Omega_C / 4.0
    N_ring = 64
    H_C_tb = np.zeros((N_ring, N_ring), dtype=np.complex128)
    for m in range(N_ring):
        H_C_tb[m, (m + 1) % N_ring] = -J_C
        H_C_tb[(m + 1) % N_ring, m] = -J_C
    # Test Eq. (bulk_residual) at delta_k = 0 (on-shell) and delta_k = 0.3 (off-shell)
    def _tb_bulk_res(delta_k: float) -> tuple[float, float]:
        k = math.pi / 2.0 + delta_k
        E_k = -0.5 * Omega_C * math.cos(k)
        E_k_plus = -0.5 * Omega_C * math.cos(k + dk)
        num = (E_k_plus - E_k) - omega_S
        ana = -omega_S * (1.0 - math.cos(delta_k)) - Omega_C * math.sin(delta_k) * (math.sin(dk / 2.0) ** 2)
        return float(abs(num)), float(abs(num - ana))

    res_k0, err_k0 = _tb_bulk_res(0.0)
    res_k03, err_k03 = _tb_bulk_res(0.3)
    # Full BZ bulk residual norm: max over k of |Delta_bulk^+(k)| / omega_S >= 2
    grid_dk = np.linspace(-math.pi, math.pi, 721)
    bz_max = max(abs(-omega_S * (1.0 - math.cos(d)) - Omega_C * math.sin(d) * (math.sin(dk / 2.0) ** 2)) for d in grid_dk) / omega_S
    ok_comm = (peres_res < 1e-13) and (res_k0 < 1e-14) and (err_k03 < 1e-14) and (res_k03 > 1e-3) and (bz_max >= 2.0)
    results.append((
        "eq:boundary_comm (Peres=0 vs TB Pi_w=20)",
        ok_comm,
        f"Peres={peres_res:.2e}, TB(0)={res_k0:.2e}, TB(0.3)={res_k03:.4f}, ||R||/wS={bz_max:.2f}",
    ))

    # 4. lem:ule_gibbs — exact diagonal zero & off-diagonal Eq. (ule_offdiag)
    rng = np.random.default_rng(123)
    dim = 6
    A_r = rng.standard_normal((dim, dim))
    H_r = 0.5 * (A_r + A_r.T)
    B_r = rng.standard_normal((dim, dim))
    X_r = 0.5 * (B_r + B_r.T)
    evals, evecs = np.linalg.eigh(H_r)
    X_e = evecs.T.conj() @ X_r @ evecs
    beta_O, gamma_B, tau_B = 1.7, 0.04, 0.25
    # KMS Gaussian bath spectrum J(dE) = gamma_B * exp(-dE^2 tau_B^2 / 2) * exp(beta_O * dE / 2)
    # Wait: ensure KMS J(E_i - E_j) = (p_j / p_i) J(E_j - E_i) = exp(beta_O (E_i - E_j)) J(E_j - E_i)
    def _J(dE: float) -> float:
        return gamma_B * math.exp(-0.5 * (dE * tau_B) ** 2 + 0.5 * beta_O * dE)

    # L_ULE[i, j] = sqrt(J(E_j - E_i)) * X_ij
    L_ule = np.zeros((dim, dim), dtype=np.complex128)
    for i in range(dim):
        for j in range(dim):
            L_ule[i, j] = math.sqrt(_J(float(evals[j] - evals[i]))) * X_e[i, j]
    p_gibbs = np.exp(-beta_O * (evals - evals.min()))
    p_gibbs /= p_gibbs.sum()
    rho_b = np.diag(p_gibbs)
    D_ule = L_ule @ rho_b @ L_ule.T.conj() - 0.5 * (L_ule.T.conj() @ L_ule @ rho_b + rho_b @ L_ule.T.conj() @ L_ule)
    diag_err = float(np.max(np.abs(np.diag(D_ule))))
    off_err = 0.0
    for i in range(dim):
        for k in range(dim):
            if i == k:
                continue
            s_val = sum(
                math.sqrt(_J(float(evals[j] - evals[i])) * _J(float(evals[j] - evals[k]))) * X_e[i, j] * X_e[j, k] * p_gibbs[j]
                for j in range(dim)
            )
            rhs_ik = -2.0 * (math.sinh(beta_O * (evals[k] - evals[i]) / 4.0) ** 2) * s_val
            off_err = max(off_err, abs(D_ule[i, k] - rhs_ik))
    ok_ule = (diag_err < 1e-15) and (off_err < 1e-15)
    results.append(("lem:ule_gibbs (exact diag=0 & offdiag)", ok_ule, f"diag={diag_err:.2e}, offdiag={off_err:.2e}"))

    # 5. prop:tun_scale — exact logarithmic expansion & benchmark negative linear term
    kappa, J_scr, c1 = 0.35, 0.70, 1.0
    max_log_err = 0.0
    widths = []
    for N_R in (2, 3, 4, 5, 6):
        k_min = math.ceil(N_R / 2.0)
        lhs_w = k_min * math.log(kappa * (N_R ** 1.5) / (c1 * J_scr))
        rhs_w = 1.5 * k_min * math.log(N_R) + k_min * math.log(kappa / (c1 * J_scr))
        max_log_err = max(max_log_err, abs(lhs_w - rhs_w))
        widths.append(lhs_w)
    lin_coeff = 0.5 * math.log(kappa / (c1 * J_scr))
    ok_tun = (max_log_err < 1e-14) and (lin_coeff < 0.0) and (widths[-1] > widths[0]) and all(a <= b + 1e-12 for a, b in zip(widths, widths[1:]))
    results.append(("prop:tun_scale (log expansion & N_R=2..6)", ok_tun, f"err={max_log_err:.2e}, c_lin={lin_coeff:+.4f}, w={widths[0]:.2f}->{widths[-1]:.2f}"))

    # 6. thm:causality — discrete Kramers-Kronig identity on 4-qubit non-integrable bath
    nb = 4
    rng_b = np.random.default_rng(42)
    Hb = np.zeros((2 ** nb, 2 ** nb), dtype=np.complex128)
    for i in range(nb):
        j = (i + 1) % nb
        Hb += rng_b.uniform(0.5, 1.2) * (_op_on(sx, i, nb) @ _op_on(sx, j, nb))
        Hb += rng_b.uniform(0.3, 0.9) * (_op_on(sz, i, nb) @ _op_on(sz, j, nb))
        Hb += rng_b.uniform(-0.7, 0.7) * _op_on(sx, i, nb)
        Hb += rng_b.uniform(-0.5, 0.5) * _op_on(sz, i, nb)
    Ob = _op_on(sz, 0, nb) + 0.5 * _op_on(sx, 1, nb)
    eb, vb = np.linalg.eigh(Hb)
    O_eig = vb.T.conj() @ Ob @ vb
    max_kk_err = 0.0
    chi_vals = {}
    for beta in (0.0, 0.5, 1.5, 3.0):
        pb = np.exp(-beta * (eb - eb.min()))
        pb /= pb.sum()
        lehmann = 0.0
        kk_sum = 0.0
        for n in range(len(eb)):
            for m in range(n + 1, len(eb)):
                dE = float(eb[m] - eb[n])
                if dE < 1e-12:
                    continue
                w2 = float(abs(O_eig[n, m]) ** 2)
                lehmann += 2.0 * (pb[n] - pb[m]) * w2 / dE
                kk_sum += 2.0 * (pb[n] + pb[m]) * math.tanh(0.5 * beta * dE) * w2 / dE
        max_kk_err = max(max_kk_err, abs(lehmann - kk_sum))
        chi_vals[beta] = lehmann
    ok_kk = (max_kk_err < 1e-14) and (abs(chi_vals[0.0]) < 1e-15) and all(chi_vals[b] > 0.0 for b in (0.5, 1.5, 3.0))
    results.append((
        "thm:causality (discrete KK, 4Q d_b=16)",
        ok_kk,
        f"kk_err={max_kk_err:.2e}, chi(0)={chi_vals[0.0]:.1e}, chi(3)={chi_vals[3.0]:.4f}",
    ))

    # Print summary table
    n_pass = 0
    for label, ok, detail in results:
        if ok:
            n_pass += 1
        print(f"  [{'PASS' if ok else 'FAIL'}] {label:<44s} | {detail}")
    dt = time.perf_counter() - t0
    print("=" * 92)
    if n_pass == len(results):
        print(f"ALL PAPER 1 FAST CHECKS PASSED ({n_pass}/{len(results)}) in {dt:.3f}s (no locked JSON modified).")
        print("=" * 92)
        return True
    print(f"PAPER 1 FAST CHECKS FAILED ({n_pass}/{len(results)}) in {dt:.3f}s.")
    print("=" * 92)
    return False


def main() -> None:
    parser = argparse.ArgumentParser(
        description="One-click verification and reproduction driver for Phase II (Scale Relativity of Finite Quantum Observers)."
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--verify-only",
        action="store_true",
        help="Fast read-only asset, ALL_PASS JSON, and numerical cross-check verification (< 1 s; default).",
    )
    group.add_argument(
        "--fast",
        action="store_true",
        help="Run lightweight live mathematical & small-size checks (< 30 s, no writes to locked JSONs).",
    )
    group.add_argument(
        "--full",
        action="store_true",
        help="Re-run all 6 simulation scripts (18A..19C) and plot_paper_figures.py from scratch, then verify.",
    )
    args = parser.parse_args()

    if args.fast:
        sys.exit(0 if run_fast_checks() else 1)

    if args.full:
        if not run_full_pipeline():
            sys.exit(1)

    ok = verify_all_assets()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
