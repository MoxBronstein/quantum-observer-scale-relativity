# Scale Relativity of Finite Quantum Observers
### 有限量子观察者的尺度相对性：守恒律放大、自主时钟反作用与局域热力学因果律

**Author:** Mox Bronstein

[![DOI](https://zenodo.org/badge/github/1510243812.svg)](https://doi.org/10.5281/zenodo.25604910)
[![Preprint EN](https://img.shields.io/badge/Preprint-English%20PDF-1b4f72.svg)](papers/scale_relativity/manuscript_en.pdf)
[![Preprint ZH](https://img.shields.io/badge/Preprint-中文版%20PDF-a93226.svg)](papers/scale_relativity/manuscript_zh.pdf)
[![Reproducibility](https://img.shields.io/badge/Audit-REPRODUCIBILITY.md-1e8449.svg)](REPRODUCIBILITY.md)
[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-b7950b.svg)](LICENSE)
[![Paper License: CC BY 4.0](https://img.shields.io/badge/Paper%20License-CC%20BY%204.0-5b2c6f.svg)](papers/LICENSE-CC-BY-4.0.txt)
[![Python](https://img.shields.io/badge/Python-3.10%2B-4d5656.svg)](requirements.txt)

---

## 30-Second Overview

Standard quantum measurement theory idealizes the apparatus as an infinite classical exterior, while relativistic physics idealizes clocks as zero-backaction probes of unbounded energy bandwidth. This repository develops and numerically verifies a **scale-free dynamical framework** in which measurement fidelity, redundant classical objectivity, temporal backaction, and thermodynamic irreversibility are governed exclusively by **dimensionless relative resource ratios** between an observed system $S$ and a localized finite quantum observer $O$—with **no absolute length, mass, or collapse-rate constants** and **no vacuum preferred frame**.

### Frozen Preprints (Ready to Read)
- **English Preprint (26 pp., LaTeX / PDF, 33 refs)**: [`papers/scale_relativity/manuscript_en.pdf`](papers/scale_relativity/manuscript_en.pdf) ([source `.tex`](papers/scale_relativity/manuscript_en.tex))
- **中文学术预印本 (24 pp., XeLaTeX / `ctexart`, 33 refs)**: [`papers/scale_relativity/manuscript_zh.pdf`](papers/scale_relativity/manuscript_zh.pdf) ([source `.tex`](papers/scale_relativity/manuscript_zh.tex))
- **Full Audit & Traceability Matrix**: [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md)
- **Trilogy Single-Source-of-Truth Ledgers**: [`docs/NOTATION.md`](docs/NOTATION.md) (unified symbols, measurement conventions & qubit budget) | [`docs/THEOREM_LEDGER.md`](docs/THEOREM_LEDGER.md) (Tier A/B/C formal results across Papers 1–3)

---

## Key Results at a Glance

| Physical Mechanism | Core Theoretical Result | Key Quantitative Verification | Figure |
| :--- | :--- | :--- | :---: |
| **Conservation-Law Amplification** | Pure $SU(2)$ exchange obeys a $1/N_O$ no-amplification bound (Lemma 2); charge-neutral $2N_R$ logical DFS encoding yields a smooth WAY--QRF crossover in $\eta_{\mathrm{QRF}} = 2\Delta L_F/N_S$ (Theorem 1). | $N_S \in \{1,2\}$ collapse error $\le 1.53\times 10^{-3}$; free-energy conservation $|\Delta\langle H_0\rangle| \le 1.11\times 10^{-15}$; DFS leakage $= 0.0$. | [`Fig. 1`](papers/scale_relativity/figures/fig1_way_dfs.png) |
| **Autonomous Clock Backaction** | Exact Chebyshev barrier reflection (Lemma 4), conditional $\Pi_{\mathrm{br}}^4$ dispersive decoherence (Lemma 5), transient $\sqrt{N_R}$ vs. persistent $N_R$ bandwidth scaling (Theorem 2), and sector-selective reverse filtering (Corollary 1). | Single-frequency $T$ error $\le 4.66\times 10^{-15}$; conditional slope $3.67$ vs. unprojected $2.34$; pointer blocked to $0.0078$ above $\kappa_{\max}$. | [`Fig. 2`](papers/scale_relativity/figures/fig2_clock_habitable.png) |
| **Unified Clock--Reference Frame ($C\equiv F$)** | Symmetrized edge-localized commutator and unified four-regime phase diagram with an optimal clock wavepacket width $\sigma_C^*$ (Theorem 3). | Commutator identity error $4.33\times 10^{-15}$; inverted-U peak $T I_1^{\mathrm{cond}}=0.782$, $I_3^{\mathrm{cond}}=+0.785$ bits at $\sigma_C^*=2.2$ ($\Pi_\omega=20$). | [`Fig. 3`](papers/scale_relativity/figures/fig3_unified_mrom.png) |
| **Double-Sided Thermodynamic Habitable Zone** | Universal Lindblad Equation (ULE) reveals high-$T$ melting and low-$T$ parity-odd cat pumping (Lemma 7, Theorem 4) with exponential opening $\ln(\Delta E_{\mathrm{flip}}/\Delta E_{\mathrm{tun}}) \propto N_R$ along a two-body $\lceil N_R/2\rceil$ staircase (Lemma 8). | ULE pumping error $2.22\times 10^{-16}$; $N_R=4$ peak $I_3=+0.729$ (Secular Davies $=0.000$); 40-seed mean opens $1.17 \to 10.47$ across $N_R=2\text{--}6$. | [`Fig. 4`](papers/scale_relativity/figures/fig4_thermal_habitable.png) |
| **Bandwidth $\leftrightarrow$ Entropy Conversion** | Local dissipation inelastically lifts super-band clock reflection and converts closed-clock bandwidth into entropy production $\Sigma_O$ (Theorem 5). | Worst weak-coupling Gibbs distance $3.79\times 10^{-3}$; 176D global-ULE super-band pointer lift $4.67\times$ ($0.0401 \to 0.1874$); $\Sigma_O^{(\mathrm{full})}=2.59\to 8.16\text{ nat}$. | [`Fig. 5`](papers/scale_relativity/figures/fig5_entropy_clock_tradeoff.png) |
| **Local Thermodynamic Causality** | Observer-carried KMS baths preserve exact no-signaling ($D_{\mathrm{FTL}}\equiv 0$), whereas any shared $\beta>0$ bath induces Kramers--Kronig positive Lamb-shift signaling (Theorem 6). | Local KMS baths: $\max D_{\mathrm{FTL}} = 6.18\times 10^{-16}$; shared 6Q bath ($\beta=3.0$): $\mathrm{Re}\,\tilde{\chi}(0)=0.2434$, $D_{\mathrm{FTL}}=0.1787$ (Lamb $0.3174$). | [`Fig. 6`](papers/scale_relativity/figures/fig6_local_vs_shared_ftl.png) |

### Preview Figures

<p align="center">
  <img src="papers/scale_relativity/figures/fig1_way_dfs.png" width="88%" alt="Figure 1: Conservation-law amplification and smooth WAY-QRF crossover" />
</p>
<p align="center">
  <img src="papers/scale_relativity/figures/fig3_unified_mrom.png" width="88%" alt="Figure 3: Unified clock-reference-frame four-regime phase diagram" />
</p>
<p align="center">
  <img src="papers/scale_relativity/figures/fig4_thermal_habitable.png" width="88%" alt="Figure 4: Double-sided thermodynamic habitable zone and exponential scale opening" />
</p>

---

## Quickstart & One-Click Reproduction

Install minimal dependencies (`numpy`, `scipy`, `matplotlib`):
```bash
pip install -r requirements.txt
```

**Tier 1 — Fast read-only verification (0.02 s)** — validates all 6 archived `ALL_PASS` JSON datasets, 17 numerical cross-checks against `REPRODUCIBILITY.md` and `manuscript_en.tex`, all 4 historical failure audit logs (`*_v1_failed.json`), all 12 figure files, and both compiled PDFs (plus 0 `VERIFY-BEFORE-TAG` markers):
```bash
python reproduce.py --verify-only
```

**Tier 2 — Live mathematical self-check (0.01 s, no writes to locked JSONs)** — runs lightweight live checks covering `lem:no_amp`, `lem:chebyshev`, Eq. `eq:boundary_comm` (Peres ladder vs. cosine tight-binding $\Pi_\omega=20$), `lem:ule_gibbs`, `prop:tun_scale`, and `thm:causality` (discrete Kramers--Kronig):
```bash
python reproduce.py --fast
```

**Tier 3 — Full end-to-end regeneration (~2 min)** — re-runs all six exact simulation modules (`18A -> 18B -> 18C -> 19A -> 19B -> 19C`) from scratch and regenerates all six publication figures:
```bash
python reproduce.py --full
```

---

## Two-Phase Decoupled Repository Architecture

This repository cleanly separates the **Phase II scale-relative theory** from the earlier **Phase I empirical audits and gravity/collapse post-mortem**:

```text
quantum-observer-scale-relativity/
├── README.md                                 # Repository frontpage (this file)
├── REPRODUCIBILITY.md                        # Theorem <-> Script <-> JSON <-> Figure traceability & failure audit log
├── reproduce.py                              # One-click --verify-only / --full reproduction driver
├── requirements.txt                          # Minimal Python dependencies (numpy, scipy, matplotlib)
├── CITATION.cff                              # CFF 1.2.0 citation metadata (concept + version DOIs)
├── LICENSE                                   # Standard MIT License (code)
├── LICENSE-SCOPE.md                          # Dual-license scope (code MIT / papers CC BY 4.0)
├── .gitignore                                # Excludes LaTeX/Python/Drive temporary artifacts
│
├── papers/
│   ├── LICENSE-CC-BY-4.0.txt                 # CC BY 4.0 License (preprints & figures)
│   ├── scale_relativity/                     # [PHASE II] Scale Relativity of Finite Quantum Observers
│   │   ├── manuscript_en.tex / .pdf          #   Frozen English preprint (26 pp., pdflatex)
│   │   ├── manuscript_zh.tex / .pdf          #   Frozen Chinese preprint (24 pp., xelatex)
│   │   ├── figures/                          #   Six PRA/PRX-style vector PDFs + 300-dpi PNGs (fig1..fig6)
│   │   ├── stage18_observer_scale_relativity_theory_draft.md
│   │   └── stage19_thermodynamic_observer_scale_relativity_draft.md
│   └── consolidated/                         # [PHASE I] Frozen empirical audits & falsification archive
│       ├── README_CONSOLIDATED.md            #   Conventions & archive index
│       ├── REVIEWER_GUIDE.md                 #   Formula anchors & data conventions
│       ├── REDTEAM_GRAVITY_POSTMORTEM.md     #   FDT no-go & 31.5-sigma Eot-Wash falsification of fixed r_Lambda
│       ├── vol1_empirical_audits_and_collapse_bounds.md
│       ├── vol2_clock_emergence_born_rule_and_signal_locality.md
│       └── vol3_effective_field_theory_gravity_and_experiments.md
│
├── sim_stage18a_way_dfs.py                   # Phase II exact simulation: Lemma 2-3, Theorem 1
├── sim_stage18b_clock_habitable.py           # Phase II exact simulation: Lemma 4-5, Theorem 2, Corollary 1
├── sim_stage18c_unified_mrom.py              # Phase II exact simulation: Theorem 3 (unified C = F)
├── sim_stage19a_thermal_habitable.py         # Phase II exact simulation: Lemma 7-8, Theorem 4 (40-seed ULE)
├── sim_stage19b_entropy_clock_tradeoff.py    # Phase II exact simulation: Lemma 6, Theorem 5 (176D global ULE + Tier 2)
├── sim_stage19c_local_vs_shared_bath_ftl.py  # Phase II exact simulation: Theorem 6 (local KMS vs shared 6Q bath)
├── plot_paper_figures.py                     # Generates papers/scale_relativity/figures/fig1..6.{pdf,png}
│
├── results_stage18/                          # Verified Stage 18 JSONs + 2 archived *_v1_failed.json audit logs
└── results_stage19/                          # Verified Stage 19 JSONs + 2 archived *_v1_failed.json audit logs
```

---

## Scientific Integrity & Open Failure Logging

All six simulation modules enforce pre-registered machine-checked **Kill Criteria** (`KC-A1/A2`, `KC-B1/B2`, `KC-C1/C2`, `KC-19A/B/C`) that immediately halt execution and preserve raw outputs whenever any test fails. Four historical failure events encountered during development are intentionally preserved untouched as `*_v1_failed.json` inside `results_stage18/` and `results_stage19/` and documented in full in [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md).

## Human–AI Collaboration Note / 人机协作声明

This repository documents an open human–AI collaborative exploration in quantum foundations. Mox Bronstein formulated the physical problem, established the core physical consistency requirements, set the non-relaxable Kill Criteria, and directed the multi-model cross-verification workflow, collaborating with AI assistants on analytical derivations, exact numerical implementations, and manuscript typesetting. All reproduction scripts, raw numerical datasets, and the four preserved historical failure logs (`*_v1_failed.json`) are released untouched for independent verification.

本项目是一次公开的人机协作物理基础研究探索。Mox Bronstein 提出了核心问题意识，设定了物理自洽要求、不可放宽的停机判据（Kill Criteria）以及多模型交叉验算流程，并借助 AI 协作完成了部分解析推演、数值实现与论文排版。全部一键复现脚本、原始数值数据以及 4 份历史失败停机记录（`*_v1_failed.json`）均原样公开，欢迎独立复核与检验。

---

## License & Citation

All simulation, plotting, and reproduction code in this repository is licensed under the [MIT License](LICENSE) (Copyright © 2026 Mox Bronstein). All English and Chinese preprints (`.tex` / `.pdf`), theoretical drafts, and figures under `papers/` are licensed under [CC BY 4.0](papers/LICENSE-CC-BY-4.0.txt) (see [LICENSE-SCOPE.md](LICENSE-SCOPE.md) for the exact scope split).

To cite the project as a whole (always resolving to the latest release), use the Zenodo concept DOI [`10.5281/zenodo.25604910`](https://doi.org/10.5281/zenodo.25604910); to cite an immutable snapshot, use the corresponding Zenodo version DOI (e.g., [`10.5281/zenodo.25604911`](https://doi.org/10.5281/zenodo.25604911) for `v1.0.0`; see [`CITATION.cff`](CITATION.cff) and Zenodo's **Versions** panel).
