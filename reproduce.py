"""
Phase II One-Click Reproduction & Machine Self-Check Driver
===========================================================
Modes:
  --verify-only (default, < 1 s):
      Verifies presence of all 6 archived verified JSONs, all 4 historical
      *_v1_failed.json audit trails, all 6 publication vector figures
      (PDF + 300-dpi PNG), and both frozen preprints (EN & ZH PDFs), and
      asserts kill_criteria["ALL_PASS"] is True on every verified module.

  --full (~2 min):
      Re-runs all 6 exact simulation scripts sequentially (18A -> 18B ->
      18C -> 19A -> 19B -> 19C) followed by plot_paper_figures.py using
      the active Python interpreter, halting immediately on any non-zero
      exit code, then executes the full verification summary.
"""

import argparse
import json
import os
import subprocess
import sys
import time

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = os.path.dirname(os.path.abspath(__file__))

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
    ("18A", os.path.join("results_stage18", "stage18a_way_dfs.json")),
    ("18B", os.path.join("results_stage18", "stage18b_clock_habitable.json")),
    ("18C", os.path.join("results_stage18", "stage18c_unified_mrom.json")),
    ("19A", os.path.join("results_stage19", "stage19a_thermal_habitable.json")),
    ("19B", os.path.join("results_stage19", "stage19b_entropy_clock_tradeoff.json")),
    ("19C", os.path.join("results_stage19", "stage19c_local_vs_shared_bath_ftl.json")),
]

FAILED_AUDIT_JSONS = [
    os.path.join("results_stage18", "stage18b_clock_habitable_v1_failed.json"),
    os.path.join("results_stage18", "stage18c_unified_mrom_v1_failed.json"),
    os.path.join("results_stage19", "stage19a_thermal_habitable_v1_failed.json"),
    os.path.join("results_stage19", "stage19c_local_vs_shared_bath_ftl_v1_failed.json"),
]

PAPER_FIGURES = [
    os.path.join("papers", "scale_relativity", "figures", f"fig{i}_{name}.{ext}")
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

PREPRINT_PDFS = [
    os.path.join("papers", "scale_relativity", "manuscript_en.pdf"),
    os.path.join("papers", "scale_relativity", "manuscript_zh.pdf"),
]


def _extract_headline(tag, data):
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


def run_full_pipeline():
    print("=" * 84)
    print("Phase II Full Reproduction Pipeline (--full)")
    print(f"Interpreter: {sys.executable}")
    print("=" * 84)
    t_all = time.time()
    for tag, script in SIM_PIPELINE:
        path = os.path.join(ROOT, script)
        if not os.path.isfile(path):
            print(f"[FAIL] Missing script: {script}")
            return False
        print(f"\n>>> Running [{tag}] {script} ...", flush=True)
        t0 = time.time()
        proc = subprocess.run([sys.executable, path], cwd=ROOT)
        dt = time.time() - t0
        if proc.returncode != 0:
            print(f"[FAIL] [{tag}] {script} exited with code {proc.returncode} after {dt:.2f}s")
            return False
        print(f"[OK]   [{tag}] {script} completed in {dt:.2f}s", flush=True)
    print(f"\nFull pipeline completed in {time.time() - t_all:.2f}s.")
    return True


def verify_all_assets():
    t0 = time.time()
    print("\n" + "=" * 84)
    print("Phase II Machine Self-Check & Asset Verification (--verify-only)")
    print("=" * 84)
    errors = []

    print("\n[1/4] Verified Simulation JSONs (kill_criteria.ALL_PASS == True):")
    for tag, rel in VERIFIED_JSONS:
        full = os.path.join(ROOT, rel)
        if not os.path.isfile(full):
            msg = f"Missing verified JSON: {rel}"
            print(f"  [FAIL] {tag:4s} | {msg}")
            errors.append(msg)
            continue
        with open(full, "r", encoding="utf-8") as f:
            data = json.load(f)
        passed = bool(data.get("kill_criteria", {}).get("ALL_PASS") is True)
        status = "PASS" if passed else "FAIL"
        headline = _extract_headline(tag, data) if passed else "ALL_PASS != True"
        print(f"  [{status}] {tag:4s} | {rel:<48s} | {headline}")
        if not passed:
            errors.append(f"{rel} has ALL_PASS != True")

    print("\n[2/4] Preserved Historical Failure Audit Logs (*_v1_failed.json):")
    for rel in FAILED_AUDIT_JSONS:
        full = os.path.join(ROOT, rel)
        if not os.path.isfile(full) or os.path.getsize(full) == 0:
            msg = f"Missing or empty failure audit log: {rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
        else:
            with open(full, "r", encoding="utf-8") as f:
                fdata = json.load(f)
            was_failed = fdata.get("kill_criteria", {}).get("ALL_PASS") is False
            print(f"  [OK]   {rel:<58s} ({os.path.getsize(full):6d} B, ALL_PASS={not was_failed})")

    print("\n[3/4] Publication-Grade Vector Figures (PDF + 300-dpi PNG):")
    missing_figs = 0
    for rel in PAPER_FIGURES:
        full = os.path.join(ROOT, rel)
        if not os.path.isfile(full) or os.path.getsize(full) < 1000:
            msg = f"Missing or corrupt figure: {rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
            missing_figs += 1
    if missing_figs == 0:
        print(f"  [OK]   All {len(PAPER_FIGURES)} figure files (6 vector PDFs + 6 PNG previews) present and non-empty.")

    print("\n[4/4] Frozen Bilingual Preprints (EN & ZH PDFs):")
    for rel in PREPRINT_PDFS:
        full = os.path.join(ROOT, rel)
        if not os.path.isfile(full) or os.path.getsize(full) < 10000:
            msg = f"Missing or corrupt preprint PDF: {rel}"
            print(f"  [FAIL] {msg}")
            errors.append(msg)
        else:
            print(f"  [OK]   {rel:<58s} ({os.path.getsize(full):7d} B)")

    dt = time.time() - t0
    print("\n" + "=" * 84)
    if errors:
        print(f"VERIFICATION FAILED ({len(errors)} issue(s)) in {dt:.3f}s:")
        for err in errors:
            print(f"  - {err}")
        print("=" * 84)
        return False

    print(f"ALL PHASE II VERIFICATION CHECKS PASSED (6/6 ALL_PASS, 4/4 audit logs, 12/12 figs, 2/2 PDFs) in {dt:.3f}s.")
    print("=" * 84)
    return True


def main():
    parser = argparse.ArgumentParser(
        description="One-click verification and reproduction driver for Phase II (Scale Relativity of Finite Quantum Observers)."
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--verify-only",
        action="store_true",
        help="Fast asset & ALL_PASS JSON verification without rerunning simulations (default).",
    )
    group.add_argument(
        "--full",
        action="store_true",
        help="Re-run all 6 simulation scripts (18A..19C) and plot_paper_figures.py from scratch, then verify.",
    )
    args = parser.parse_args()

    if args.full:
        if not run_full_pipeline():
            sys.exit(1)

    ok = verify_all_assets()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
