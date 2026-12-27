# Unified Notation, Measurement Conventions & Experimental Resource Ledger

**Single Source of Truth** for the *Finite-Observer Scale Relativity* trilogy:
- **Paper 1** (`quantum-observer-scale-relativity`): *Scale Relativity of Finite Quantum Observers* ([`10.5281/zenodo.25604910`](https://doi.org/10.5281/zenodo.25604910))
- **Paper 2** (`multi-observer-scale-relativity`): *Multi-Observer Scale Relativity* ([`10.5281/zenodo.25628930`](https://doi.org/10.5281/zenodo.25628930))
- **Paper 3** (`shared-medium-scale-relativity`): *Shared-Medium Scale Relativity* ([`10.5281/zenodo.25636352`](https://doi.org/10.5281/zenodo.25636352))

All units set $\hbar = k_B = 1$. Thermodynamic entropies ($\Sigma_O, \Sigma_F, \Delta S$) use natural logarithms (**nats**); information measures ($I, I_3, H_Z$) use base-2 logarithms (**bits**). Pauli convention: $\sigma^z|0\rangle = +|0\rangle$, $\sigma^z|1\rangle = -|1\rangle$, $\sigma^+|1\rangle = |0\rangle$, $\sigma^-|0\rangle = |1\rangle$.

---

## 1. Dimensionless Relative Resource Ratios & Core Symbols

| Symbol | Definition | First Defined (Paper & Label) | Cross-Paper Inheritance & Notes |
| :--- | :--- | :--- | :--- |
| $\eta_{\mathrm{QRF}}$ (and $\eta_a$) | $2\Delta L_F / N_S$ (Form I); $\sqrt{N_F}/N_S$ (Form II); $\Pi_\omega / (2\sigma_C)$ (unified $C \equiv F$) | Paper 1, `thm:way_dfs` (`eq:eta_qrf`) & `thm:unified` (`eq:kick_overlap`) | Carried verbatim into Paper 2 (`thm:consensus`: $\eta_{\mathrm{eff}} = (\eta_1^{-2}+\eta_2^{-2})^{-1/2}$; `thm:qrf_lf`: thresholds $1.1425, 0.7532, 1.3048, 0.9003$). |
| $\Pi_\omega$ | $\Omega_C / \omega_S$ (resonant band matching requires $\Pi_\omega > 2$) | Paper 1, `thm:unified` (`eq:H_18C`–`eq:kick_overlap`) | Paper 1 Fig. 3 benchmark $\Pi_\omega = 20$ (bandwidth-squeeze contrast $\Pi_\omega = 10$); governs tight-binding bulk residual window (`eq:k_window`). |
| $\Pi_{\mathrm{br}}(\mu)$ | $2 V_\mu / \Omega_C$ (typical $\Pi_{\mathrm{br,typ}} = g\sqrt{N_R}/\Omega_C$) | Paper 1, `lem:chebyshev` (`eq:chebyshev`) & `lem:disp_decoh` | Sub-barrier ($|\Pi_{\mathrm{br}}|<1$), critical ($|\Pi_{\mathrm{br}}|=1$, $T=(1+W^2)^{-1}$), super-barrier ($|\Pi_{\mathrm{br}}|>1$); Paper 2 extends to Wigner clock unlocking ratio $\Pi_{\mathrm{unlatch}} \equiv 2\kappa_1 N_{R_1}^2 / \Omega_{C,W}$ (`thm:clock_wigner`, `eq:unlatch_T`). |
| $\Pi_{\mathrm{latch}}$ | $2\kappa N_R^2 / \Omega_C$ (post-window step barrier) | Paper 1, `lem:step_trans` (`eq:step_trans`) & `prop:clock_habitable` | Controls closed-clock autonomous latching; generalized to Wigner's upward unlocking barrier $\Pi_{\mathrm{unlatch}}$ in Paper 2 (`thm:clock_wigner`). |
| $\Pi_{\mathrm{scr}}$ | $2 J_{\mathrm{scr}} W / \Omega_C$ (in-window scrambling angle) | Paper 1, `lem:dim_lock` & `prop:clock_habitable` | Paper 2 denotes Wigner's in-window scrambling ratio $\Pi_{\mathrm{scr},W} = 2 W J_{\mathrm{scr}} / \Omega_{C,W}$ (`lem:z2_swap`). |
| $\Pi_{\mathrm{flip}}$ | $\beta_O \Delta E_{\mathrm{flip}} = 4\beta_O \kappa (N_R - 1)$ | Paper 1, `eq:thermo_ratios` | Governs high-$T$ Arrhenius melting ($\Pi_{\mathrm{flip}} \lesssim 1$) in Paper 1 (`prop:thermal_habitable`) and Paper 2 (`thm:thermo_wigner`, `thm:thermo_lf`). |
| $\Pi_\beta$ | $\beta_O \Delta E_{\mathrm{tun}}(N_R, \kappa, J_{\mathrm{scr}})$ | Paper 1, `eq:thermo_ratios` | Governs low-$T$ parity-odd cat pumping ($\Pi_\beta \gtrsim 1$, `lem:ule_pump`, `eq:gamma_pump`). Reused in Paper 2 with $\beta_1$. |
| $\Pi_{\mathrm{th}}$ | $\Sigma_O / [I(S:R)\ln 2]$ (nat/nat) | Paper 1, Sec. IV.A (below `eq:sigma_o`) | Thermodynamic irreversibility ratio; Paper 2 reports $\Sigma_F = \Delta S_{\mathrm{nats}}(R_1) + \beta_1 Q_{\mathrm{diss}}$ directly. |
| $\Gamma_W, \Gamma_{W,\mathrm{eff}}$ | Bare: $\Gamma_W^{(\mathrm{loc})} = 2\gamma_B N_{R_1}$, $\Gamma_W^{(\mathrm{coll})} = 2\gamma_B N_{R_1}^2$; dressed: $\Gamma_{W,\mathrm{eff}}^{(\mathrm{loc})} = 2\gamma_B\sum_\alpha |\langle E_0|\hat{Z}_\alpha^L|E_1\rangle|^2$, $\Gamma_{W,\mathrm{eff}}^{(\mathrm{coll})} = 2\gamma_B |\langle E_0|\hat{M}_{R_1}|E_1\rangle|^2$ | Paper 2, `thm:thermo_wigner` (`eq:zeno_wigner_comp`) | Governs overdamped Zeno–Wigner complementarity ($\Gamma_W \Gamma_{\mathrm{Zeno}}^{(F)} = \Delta E_{\mathrm{tun}}^2 [1 + \mathcal{O}(\Delta^2/\Gamma_W^2)]$) and the Zeno exceptional point $\Gamma_{W,\mathrm{eff}} = 2\Delta E_{\mathrm{tun}}$ (`cor:ep_peak`). |
| $D_{\mathrm{FTL}}$ | $\max_{B_1, B_2} D(\rho_A^{(B_1)}(t), \rho_A^{(B_2)}(t))$ | Paper 1, `eq:d_ftl` & `thm:causality` | Exact zero ($D_{\mathrm{FTL}} \equiv 0$) for observer-carried local KMS baths; reused in Paper 2 (`thm:thermo_lf`, Local Agency check: $\le 2.04\times 10^{-16}$). |
| $A_{\mathrm{caus}}(\Delta t)$ | $\frac{1}{2}\|\mathcal{J}_2(\Delta t) - \mathcal{J}_1\|_1$ | Paper 3, `eq:Acaus_def` | Shared-medium single-site marginal wake induced by $O_1$ on $O_2$; vanishes at $\beta=0$ (`thm:fdt_eth`) and decays as $\mathcal{K}(\beta)/L$ on chaotic chains. |
| $D_{\mathrm{nf}}(\Delta t)$ | $\frac{1}{2}\|\mathcal{J}_{12}(\Delta t) - \mathcal{J}_1 \otimes \mathcal{J}_2(\Delta t)\|_1$ | Paper 3, `eq:Dnf_def` | Non-factorizability of sequential probe channels in a shared local medium; bounds pre-existing correlation rebound under Zeno firewalls (`eq:Dnf_cov_lb`, `thm:zeno_firewall`). |
| $\Sigma_{1\to 2}(\Delta t)$ | $\frac{1}{2}\|\mathcal{J}_2^{(|0\rangle_1)}(\Delta t) - \mathcal{J}_2^{(|1\rangle_1)}(\Delta t)\|_1$ | Paper 3, `eq:Sigma_def` | Directional signaling from $O_1$ to $O_2$ (reverse $\Sigma_{2\to 1} \equiv 0$ by causality). |
| $\Xi$ | $v_{\mathrm{LR}}\Delta t / d$ (or $2J\Delta t/d$ light-cone ratio) | Paper 3, Sec. II & `cor:spacelike_harvest` | Strictly spacelike at $\Xi = 0$ ($\Delta t = 0$); causal transport amplifies spacelike harvesting floor once $\Xi > 1$. |
| $S_{\mathrm{LF}}^{(2)}, S_{\mathrm{LF}}^{(3)}$ | 2-setting CHSH-LF ($\le 2$) & 3-setting chained LF ($\le 4$) | Paper 2, `lem:bilab` (`eq:s2_exact`–`eq:s3_exact`) | Loophole-free bi-lab functionals under zero-assigned failures (quantum bounds $2\sqrt{2}$ and $3\sqrt{3}$). |

---

## 2. Measurement & Averaging Conventions (`cond` vs. `zero-assigned` vs. `post-selected` vs. `no-signaling averaging`)

To prevent cross-repository misreading, all quantities in Papers 1–3 belong strictly to one of four distinct operational conventions:

| Convention | Symbol / Tag | Mathematical Definition | Where Used | Detection-Loophole / Causal Status |
| :--- | :--- | :--- | :--- | :--- |
| **(a) Non-kernel conditional projection** | `cond` (`\Pi_F^{(\mathrm{bulk})}`) | Condition observables on the non-kernel subspace $\Pi_F^{(\mathrm{bulk})}$ of weight $1 - p_{\mathrm{edge}}$ (excluding boundary states $|{\pm J_F}\rangle$). | Paper 1 `thm:way_dfs` (`I_3^{(\mathrm{cond})}`); Paper 2 `thm:consensus` shared-QRF $P_{\mathrm{disagree}}^{(\mathrm{cond})} \equiv 0$ down to $N_F=1$ ($50\%$ yield). | Valid for relational consistency **only** when reported alongside the valid yield $1 - p_{\mathrm{edge}}$; **cannot** be used to test Bell/LF inequalities. |
| **(b) Loophole-free zero assignment** | `zero-assigned` | Keep the full spectrum including boundary kernels and failed clocks; deterministically assign outcome `0` to every kernel/failure event (so $\|\hat{O}\|_\infty \le 1$, effective visibility $V_j = \mathcal{O}_j$ without dividing by $1 - p_{\mathrm{edge}}$). | Paper 2 `lem:bilab`, `thm:qrf_lf` ($N_F=2$ split: $S_{\mathrm{LF}}^{(2)}=2.061>2$, $S_{\mathrm{LF}}^{(3)}=3.841/3.454<4$), `thm:clock_lf`, `thm:thermo_lf`. | **Loophole-free** for Bell/LF tests; avoids artificial post-selection inflation (e.g., $S_{\mathrm{LF}}^{(2,\mathrm{post})}=2.828$ at $N_F=1$). |
| **(c) Post-selected** | `post-selected` | Condition on a dynamical success projector such as clock transmission $\hat{\Pi}_C^{(\mathrm{post})}$ or pointer-sector survival $|M_R| = N_R$. | Paper 1 `lem:disp_decoh` ($|\psi_C^{(\mathrm{trans})}(\mu)\rangle$, $\Pi_{\mathrm{br}}^4$ slope); Paper 2 `thm:clock_lf` Zone III ($S_2^{(\mathrm{cond})}=1.339$ vs. unconditioned $0.705$). | Explicitly marked **post-selected**; used to diagnose dispersive lag or sector-selective reverse filtering (`cor:reverse_filter`), never claimed as loophole-free LF violation. |
| **(d) No-signaling marginal averaging** | `no-signaling averaging` | Average over all outcomes of another observer's local measurement or global medium readout: $\mathcal{J}_1 = \mathrm{Tr}_{R_2 S_2}\mathcal{J}_{12}$, $\sum_z P(z)\rho_{S_1 S_2|z} = \rho_{S_1 S_2}^{\mathrm{uncond}}$. | Paper 1 `thm:causality` ($D_{\mathrm{FTL}}^{(\mathrm{local})}\equiv 0$); Paper 3 `thm:fdt_eth` ($\Sigma_{2\to 1}\equiv 0$), `thm:remainder_translation` ($C_{\mathrm{uncond}}=0.0$, no-signaling err $1.78\times 10^{-15}$). | Exact consequence of CPTP trace preservation (Local Agency); guarantees zero unconditional signaling even when conditional post-measurement entanglement $\bar{C} > 0$. |

*Note on Paper 2 `thm:consensus` readout convention (c)*: In addition to (a) non-kernel conditional projection and (b) ideal zero assignment, **unheralded finite-register computational-basis readout** of the unrotated ready state $|{+_{Y,L}}\rangle^{\otimes N_R}$ on the kernel branch yields a nonzero unconditional disagreement tail $2 p_{\mathrm{edge}} \cdot 2^{-(N_{R_1}+N_{R_2})}$ ($0.0625$ at $N_F=1, N_{R_1}=N_{R_2}=2$).

---

## 3. Unified Experimental Resource Ledger (Qubit Budget)

All three papers express logical DFS registers in terms of **$2N_R$ physical spins** (each pair spanning $\mathrm{span}\{|01\rangle, |10\rangle\}$ with $L_R = 0$).

| Paper / Signature | System $S$ | Logical DFS Register $R$ ($2N_R$ physical) | Clock $C$ / Frame $F$ Carrier | Bath / Ancilla | Mid-Circuit / Trotter Assumptions | Total Physical Qubits |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: |
| **Paper 1** — Way / DFS / Clock (`18A–18C`) | $1$–$2$ | $2N_R$ ($N_R = 2\text{--}6$ in sims; $4\text{--}8$ minimal) | Frame $F$: $d_F = N_F + 1$; Clock $C$: tight-binding chain ($d_C = 160\text{--}400$ in sims; binary-encoded $2$–$3$ ancillas for $4$–$8$ sites) | None (closed unitary) | Analog all-to-all or $\mathcal{O}(N_R^2)$ Trotter/step for $\hat{H}_{\mathrm{scr}}^{(R)}$ & post-window $-\kappa\hat{M}_R^2\hat{\Pi}_C^{(\mathrm{post})}$ | ~7–14 (minimal) |
| **Paper 1** — Thermal Habitable (`19A–19C`) | $1$ | $2N_R$ ($N_R = 2\text{--}6$ in sims) | Optional clock (176D global ULE benchmark at $N_R=2$) | $1$–$2$ resettable ancillas (local KMS bath); shared 6Q bath benchmark ($d_b=64$) | Reservoir engineering / reset-rate-controlled ancillas bracketing $\Pi_{\mathrm{flip}}\sim 1$ and $\Pi_\beta\sim 1$ | ~7–12 (minimal) |
| **Paper 2** — 1. Consensus vs. shared QRF | $1$ | $4$ (two $N_R=1$ DFS; or $2$ w/ reset) | $4$–$8$ ($F_1, F_2$ spins) | None | Digital Trotterized Form I/II pulses | **9–13** (7–11 reset) |
| **Paper 2** — 2. Unlocking & $Z_2$ Bell–LF split | $1$ (LF via `lem:bilab`) | $4$–$6$ ($N_R=2\text{--}3$ DFS) | $2$–$3$ (binary-encoded $4$–$8$ site clock) | None | Trotterized clock-gated reversal | **7–10** |
| **Paper 2** — 3. Zeno EP peak & $N_R^2/N_R$ ratio | $1$ | $4$–$8$ ($N_R=2\text{--}4$ DFS) | None | $2$ (resettable bath) | Local vs. collective engineered dephasing | **7–11** |
| **Paper 2** — 4. Geometric-mean LF extension | $2$ (bi-lab) | $8$ (bi-lab $N_R=2$ DFS) | None | $2$ (local resettable baths) | Complete $\{Z,X\}$ vs. parity-even $\{X\}$ cooling | **12** (6 single-lab) |
| **Paper 3** — 1. Light-cone wake & $1/L$ drift | $2$ ($S_1, S_2$; $1$ w/ reset) | Medium chain $M$: $6$–$8$ ($L=6\text{--}8$ XXZ) | None | None | Trotterized $V(\Delta t)$ (next-nearest $\Delta_2$ adds 1 SWAP layer/step; ~100–300 2Q gates for $J\Delta t=4\text{--}10$) | **8–10** (7–9 reset) |
| **Paper 3** — 2. Zeno firewall & anti-Zeno peak | $2$ ($S_1, S_2$ tomography) | Medium chain $M$: $6$–$8$ | None | Midpoint $Z$ resets (or resettable ancillas) | 10–30 mid-circuit resets; 1–3% reset/crosstalk errors challenge weak $D_{\mathrm{nf}}(\infty)=0.00619$ | **8–10** |
| **Paper 3** — 3. $U(1)$ no-go & $Z\leftrightarrow X$ inversion | $2$ ($S_1, S_2$) + chain readout | Medium chain $M$: $6$–$8$ | None | Post-$O_2$ full-chain readout | At 2% readout error, joint fidelity $(0.98)^8\approx 0.85$ to $(0.98)^{10}\approx 0.82$; weak floors need $\gtrsim 10^7\text{--}10^8$ shots + REM | **8–10** |
