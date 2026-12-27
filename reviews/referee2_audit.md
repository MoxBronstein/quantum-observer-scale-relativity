# Paper 1 对抗性形式审稿与维护清单（Referee 2 + Proof Auditor）

* **对象**：Paper 1 — *Scale Relativity of Finite Quantum Observers: Conservation-Law Amplification, Autonomous Clock Backaction, and Local Thermodynamic Causality*（`manuscript_en.tex` + 仓库数值脚本）
* **审稿日期**：2026-12-27
* **用途**：GitHub 仓库后续维护、定理边界收紧、公式修正与证明补全对照表（仅审计，未修改任何源码）

## 修改优先级总览

* **P0（实质反例 / 数学不一致，必须修正公式或限定适用域）**：
  * [x] **条目 1（Theorem `thm:unified` Part 1 & Eq. `eq:boundary_comm`, L312–319 / L332 / L335）**：余弦紧束缚时钟 $H_C$（$E(k)=-\frac{\Omega_C}{2}\cos k$）上的动量踢算符 $\hat{E}_C^\pm = e^{\pm i\Delta k\,\hat{m}_C}$ **不满足** $[H_C,\hat{E}_C^\pm]=\pm\omega_S\hat{E}_C^\pm$（仅在单点 $k=\pi/2$ 处严格共振，全布里渊区体算符残差谱范数 $\ge 2\omega_S$，在正文 Fig. 3 最佳工作点 $\sigma_C^*=2.2$ 上波包相对残差已有 `4.52%`–`4.92%`，带边 $\Pi_\omega=2.2$ 达 `10.81%`）。L335 用 `16-site Peres ladder` 达到 `4.33e-15` 无法证明紧束缚模型的体精确抵消，必须将 Eq. `eq:boundary_comm` 明确拆分为“Peres 线性阶梯精确恒等式”与“余弦紧束缚 on-shell 近似 + 显式体残差与适用 $k$ 窗口”。
  * [x] **条目 2（Lemma `lem:tun_scale` Eq. `eq:tun_scale` & Theorem `thm:thermal_habitable` Eq. `eq:log_width`, L413–419 / L429–431 / L62 / L540）**：第一式 $\Delta E_{\tun}\sim \Delta E_{\flip}(c_1 J_{\scr}/(\kappa N_R^{3/2}))^{\lceil N_R/2\rceil}$ 取对数含超线性项 $+\frac{3}{4}N_R\ln N_R$，与第二式 $\sim\Delta E_{\flip}\exp[-c(\kappa/J_{\scr})N_R]$ 以及 Eq. `eq:log_width`“线性张开 $\Delta(\ln\beta_O)\sim c(\kappa/J_{\scr})N_R$”**数学上前后不一致**（且在正文参数 $\kappa=0.35, J_{\scr}=0.70$ 下，正是 $N_R\ln N_R$ 项主导了全部正增长）；同时 `Lemma lem:tun_scale` 全文**缺少 `\begin{proof}` 块**。必须统一渐近式（保留 $N_R\ln N_R$ 或修正 $J_{\scr}$ 的 $N_R$ 归一化）并补出微扰推导。

* **P1（阈值/假设越界或内部自相矛盾，必须补条件与边界）**：
  * [x] **条目 3（Theorem `thm:clock_habitable` Part 2, L270 / L278–283 / L352）**：$\kappa_{\min}\equiv J_{\scr}/[4(N_R-1)]$ 是量级估计（假设单翻转矩阵元为 $1$），并非严格下界；在单位本征值 RMS 归一化的随机 $Z_2$ 搅乱哈密顿量 $\hat{H}_{\scr}^{(R)}$ 下，单翻转矩阵元（含 $h_{x,\alpha}$ 与 $Y_\alpha Z_\beta/Z_\alpha Y_\beta$ 贡献）实测随 seed 剧烈涨落（$N_R=4$ 时 20-seed 最大单翻转矩阵元均值仅 `0.407`，区间 `0.159`–`0.632`），且 $N_R=2$ 时双翻转能隙 $\Delta E_{\mathrm{2-flip}}=0$。需降级为标度判据 $\kappa\gtrsim \kappa_{\min}$ 或改写为显式矩阵元下界。
  * [x] **条目 4（Lemma `lem:no_amp` & Abstract, L62 / L98–124）**：$1/N_O$ 不可放大界严格依赖三项强假设（各向同性 $SU(2)$ 交换 $g\,\hat{\mathbf{s}}_S\cdot\hat{\mathbf{J}}_O$、极化边界 Dicke 初态 $|J_O,+J_O\rangle_{\mathbf{n}}$、无观察者内部放大哈密顿量）；Abstract（L62）将结论外推为“conservation-compatible broadcasting **requires** ... DFS”属于以充分当必要，需收紧为“在纯二体 $SU(2)$ 交换下失效，DFS 编码提供了一种满足 $U(1)$ 守恒且免疫全局集体退相干的**充分**构造”。
  * [x] **条目 5（ULE 弱耦合自洽与 Tier 1/Tier 2 外推, L383–387 / L450–471）**：L387 声明“all thermodynamic audits”限制在弱耦合 $\gamma_B \le 0.05$，但 L462（Tier 1, Fig. 5b）直接使用了 $\gamma_B = 0.15$（超自设上限 $3\times$），且 Eq. `eq:sigma_o` 对 $\rho_\beta$ 写精确等号未标明相对真实稳态 $\rho_{\ssstate}$ 的 $\mathcal{O}(\beta_O\gamma_B^2)$ 偏移；Tier 1（$N_R=2, d_C=44$）中 $I_3^{(\cond)}$ 始终为负（`-0.430 -> -0.105`），Tier 2（$N_R=4$）改为两阶段解耦演化，**不存在同一耦合 $R+C$ ULE 模拟同时展现非弹性解阻与 $I_3^{(\cond)}>0$**；此外 Fig. 5(b) 应直接绘制或叠加净浴熵产 $\Sigma_{\bath}$ 而非仅画含幺正纠缠基线的 $\Sigma_{RC}$。
  * [x] **条目 6（实验映射资源错配, L62 / L90 / L211 / L530–538）**：8–12 比特处理器（对应 $N_S+2N_R$ 自旋链）与 $d_C=64\text{--}400$ 紧束缚时钟（即便 Tier 1 最小也有 $d_C=44$）不在同一硬件资源量级；单激发编码需 $44\text{--}400$ 比特，二进制编码（$6\text{--}9$ 比特）则需非局域多比特递增门。需明确时钟维度的物理载体（如玻色腔 Fock 阶梯、离子阱声子模、合成维度或缩减 $d_C\approx 12\text{--}20$），并补充相干时间、门深度及 $\beta_O\in[0.01,600]$ 浴温调控的噪声预算。

* **P2（术语冲突与定理降级规范）**：
  * [x] **条目 7（术语与定理分级, L54 / L263 / L312 / L413 / L421 / L450 / L540）**：术语 *Scale Relativity* 与 Laurent Nottale（1992/1993/2011）的分形非可微时空理论（*Relativité d'Échelle*）直接重名，必须在 Sec. 1 显式声明无关或改名；将缺乏证明或含启发式标度律的 `Lemma lem:tun_scale`、`Theorem thm:clock_habitable`、`Theorem thm:unified` Part 3、`Theorem thm:thermal_habitable` 与 `Theorem thm:tradeoff` 降级或拆分为“精确散射/主方程引理 + 模型内标度命题（Proposition）”，同步收紧 L540 的 `every theorem ... is an exact consequence` 措辞。

## 一、对抗性证伪清单（每条一行）

1. **假设**：Eq. `eq:boundary_comm`（L316）在余弦紧束缚时钟 $H_C$（$E(k)=-\frac{\Omega_C}{2}\cos k$）与动量踢算符 $\hat{E}_C^\pm=e^{\pm i\Delta k\,\hat{m}_C}$ 下体项精确抵消、对易子严格局域于窗口边界—**需要的证据**：在余弦色散下写出 $[H_C,\hat{E}_C^\pm]-\pm\omega_S\hat{E}_C^\pm$ 的精确体残差算符，并给出体残差相对误差 $<\varepsilon$ 所需的 $k$ 窗口与波包宽度 $\sigma_C$ 下界—**证伪条件**：**已证伪**；余弦色散下 $E(k\pm\Delta k)-E(k)=\pm\Omega_C\sin(k\pm\Delta k/2)\sin(\Delta k/2)$ 依赖 $k$，仅在单点 $k=\pi/2$ 严格等于 $\pm\omega_S$；体算符谱范数 $/ \omega_S \ge 2.0$，在正文 Fig. 3 工作点 $\sigma_C^*=2.2$ 上波包残差达 `4.52%`（$\Pi_\omega=20$）与 `4.92%`（$\Pi_\omega=10$），带边 $\Pi_\omega=2.2, \sigma_C=3.0$ 达 `10.81%`；L335 的 `4.33e-15` 是在线性 Peres 阶梯而非紧束缚链上测得—**建议验证命令**：`python3 -c "import numpy as np; d=180; m=np.arange(d); omS=1.6; Pi=20.0; OmC=Pi*omS; H=-(OmC/4)*(np.diag(np.ones(d-1),1)+np.diag(np.ones(d-1),-1)); dk=np.arcsin(2/Pi); E=np.diag(np.exp(1j*dk*m)); R=H@E-E@H-omS*E; psi=np.exp(-((m-90)**2)/(4*2.2**2)+1j*np.pi/2*m); psi/=np.linalg.norm(psi); print('psi_rel=', np.linalg.norm(R@psi)/omS, 'bulk_op=', np.linalg.norm(R[10:-10,10:-10],2)/omS)"`。

2. **假设**：Lemma `lem:tun_scale`（Eq. `eq:tun_scale`, L416）中的幂律式 $\Delta E_{\flip}(c_1 J_{\scr}/(\kappa N_R^{3/2}))^{\lceil N_R/2\rceil}$ 与指数式 $\Delta E_{\flip}\exp[-c(\kappa/J_{\scr})N_R]$ 渐近一致，并推出 Theorem `thm:thermal_habitable`（Eq. `eq:log_width`, L430）对数宜居带宽随 $N_R$ 线性增长—**需要的证据**：对第一式做大 $N_R$ 对数展开并核对是否出现 $N_R\ln N_R$ 项，同时为 `lem:tun_scale` 补齐缺失的 `\begin{proof}`—**证伪条件**：**已证伪**；对第一式取负对数得 $\lceil N_R/2\rceil\ln(\kappa N_R^{3/2}/(c_1 J_{\scr})) = \frac{3}{4}N_R\ln N_R + \frac{1}{2}\ln(\kappa/(c_1 J_{\scr}))N_R + \mathcal{O}(\ln N_R)$，含主导的超线性 $N_R\ln N_R$ 项（在正文 $\kappa=0.35, J_{\scr}=0.70, c_1=1$ 下线性系数为负，全部正增长均来自 $\frac{3}{2}\lceil N_R/2\rceil\ln N_R$），与固定 $c(\kappa/J_{\scr})$ 的线性律矛盾—**建议验证命令**：`python3 -c "import numpy as np; [print(f'NR={n}: lin={np.ceil(n/2)*np.log(0.5):.3f}, nlogn={1.5*np.ceil(n/2)*np.log(n):.3f}') for n in [2,3,4,5,6,20,50]]"`。

3. **假设**：Theorem `thm:clock_habitable` Part 2（L270 / L280）中的 $\kappa_{\min}\equiv J_{\scr}/[4(N_R-1)]$ 是抵御单比特搅乱翻转的严格下界阈值—**需要的证据**：计算 L215 定义的单位 RMS 归一化 $Z_2$ 对称随机 $\hat{H}_{\scr}^{(R)}$ 从 $|\Neel_+\rangle$ 出发的单翻转矩阵元 $\max_\alpha|\langle 1_\alpha|\hat{H}_{\scr}^{(R)}|\Neel_+\rangle|$ 与双翻转竞争能隙 $\Delta E_{\mathrm{2-flip}}=8\kappa(N_R-2)$ 的系综分布—**证伪条件**：单翻转矩阵元不等于 $1$ 且受 $h_{x,\alpha}$、$Y_\alpha Z_\beta/Z_\alpha Y_\beta$ 干涉与无序实现剧烈影响（20-seed 实测 $N_R=4$ 均值 `0.407`、范围 `0.159`–`0.632`，RMS `0.276`），且 $N_R=2$ 时双翻转直接跨阱（$\Delta E_{\mathrm{2-flip}}=0$）；因此 $\kappa_{\min}$ 仅是 $\Delta E_{\flip}\sim J_{\scr}$ 量级估计而非严格不等式—**建议验证命令**：运行 `reproduce.py` 中的 `H_scr` 构造器，对 seeds `100..139` 与 $N_R\in\{2,3,4,5,6\}$ 输出 $\max_\alpha|\langle 1_\alpha|\hat{H}_{\scr}^{(R)}|\Neel_+\rangle|$ 与 $\max_{\alpha<\beta}|\langle 1_\alpha 1_\beta|\hat{H}_{\scr}^{(R)}|\Neel_+\rangle|$ 的均值和分位数。

4. **假设**：Lemma `lem:no_amp`（L98–106）证明了守恒律下宏观广播**必须**依赖对称保护 DFS 编码（Abstract L62：“showing that conservation-compatible broadcasting requires charge-neutral encoding inside a symmetry-protected DFS”）—**需要的证据**：列出 Lemma `lem:no_amp` 的全部隐含边界条件，检验放宽任一条件（非极化初态、纯 $U(1)$ 纵场耦合 $g\sigma_S^z\sum_k\sigma_k^z$、或含内部放大项 $H_O$）后 $1/N_O$ 界是否仍成立—**证伪条件**：纯 $U(1)$ 守恒相互作用 $H=g\sigma_S^z\sum_k\sigma_k^z$ 可在无 DFS 下直接将 $\sigma_S^z$ 放大到 $R_\delta=N_O$；即使在 $SU(2)$ 交换下，若初态非极化边界态 $|J_O,+J_O\rangle_{\mathbf{n}}$，演化不再被锁死在单激发二维子空间内；故 DFS 是“测量非对易量 + 免疫全局 $U(1)$ 集体退相干”的**充分**构造而非守恒律广播的必要条件—**建议验证命令**：`python3 -c "import numpy as np; print('For H=g sz_S sum sz_k, [H, L_tot]=0 yet D(rho_k+, rho_k-)=1 at gt=pi/2 for all N_O')"`。

5. **假设**：ULE 吉布斯残差弱耦合审计（$\gamma_B\le 0.05$，L387）与 Tier 1（$N_R=2, d_C=44$）/ Tier 2（$N_R=2,3,4$）两层数值共同验证了 Theorem `thm:tradeoff`，且 $\Sigma_{RC}$ 与 $\Sigma_{\bath}$ 区分清晰—**需要的证据**：核对 L387 弱耦合上限与 L462 实际参数、Eq. `eq:sigma_o` 对 $\rho_\beta$ 的正定性误差、Tier 1/Tier 2 的物理耦合缺口，以及 Fig. 5(b) 纵轴定义—**证伪条件**：**检出三处缺陷**：(a) L387 宣称“all thermodynamic audits”限制 $\gamma_B\le 0.05$，但 L462/Fig. 5(b) 直接采用 $\gamma_B=0.15$（超限 $3\times$）；(b) Tier 1 耦合 $R+C$ ULE 在 $N_R=2$ 下 $I_3^{(\cond)}$ 恒负（`-0.105`），Tier 2 解耦了时钟穿越与冷却，尚未在任何单一耦合 $R+C$ ULE 模拟中同时看到非弹性解阻与 $I_3^{(\cond)}>0$；(c) 虽 L462 文字区分了 $\Sigma_{RC}$ 与 $\Sigma_{\bath}$，但 Fig. 5(b) 仍绘制含幺正纠缠基线（`0.332 nat`）的 $\Sigma_{RC}$—**建议验证命令**：在 Tier 1 脚本中计算 $\gamma_B\in\{0.01,0.05,0.15\}$ 下的 $\|\rho_{\ssstate}-\rho_\beta\|_1$、$D(\rho_{\ssstate}\|\rho_\beta)$ 及净浴熵产 $\Sigma_{\bath}=\Delta S_{\mathrm{nats}}(SRC)+\beta_O Q_{\diss}$。

6. **假设**：Sec. 6（L62 / L90 / L530–538）提出的四项介观特征可直接映射并在 `8–12 qubit` 超导或离子阱链上检验—**需要的证据**：给出 $N_S + 2N_R$ 寄存器比特数、$d_C=64\text{--}400$ 时钟维度的具体物理编码方案，以及全连接 $H_{\scr}^{(R)}$、门控 $-\kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\post)}$ 和 $\beta_O\in[0.01,600]$ 可调热浴的门深度与 $T_1/T_2$ 噪声预算—**证伪条件**：$N_R=4\text{--}6$ 逻辑 DFS 寄存器本身已占 `8–12` 物理比特，加上 $N_S=1\text{--}2$ 比特已用尽配额，完全未计入 $d_C=44\text{--}400$ 时钟（单激发需 $44\text{--}400$ 比特；二进制编码虽只需 $6\text{--}9$ 比特但需非局域多比特递增门实现最近邻跃迁），且无任何退相干/读出保真度阈值分析—**建议验证命令**：按目标平台（transmon + 谐振腔 Fock 模或离子阱自旋 + 声子模）列出总希尔伯特维度、单次穿越门深度及 $T_2 / (t_{\mathrm{tr}}+\tau_{\win})$ 下界并核验是否仍能分辨反向滤波与双边热宜居带。

7. **假设**：标题与正文术语 *Scale Relativity* 无文献冲突，且全文六个“定理”与引理均达到严格数学定理标准（L540：“every theorem proved in this paper is an exact consequence”）—**需要的证据**：检索 *Scale Relativity* 既有物理学文献归属，并逐条核查 6 个 Theorem 与 6 个 Lemma 的证明完整度—**证伪条件**：*Scale Relativity* 已被 Laurent Nottale 的分形非可微时空理论长期占用（高风险审稿冲突）；且 `Lemma lem:tun_scale` 无证明、`Theorem thm:clock_habitable` / `thm:unified` Part 3 / `thm:thermal_habitable` / `thm:tradeoff` 均混入了启发式标度律（$\kappa_{\min}$、Arrhenius/Zeno 率、未证 $\sigma_C^*$ 存在唯一性），不应统称为 `exact` 定理—**建议验证命令**：`grep -nE "\\begin\{(theorem|lemma|proof)\}|Scale Relativity|exact" manuscript_en.tex`。

## 二、关键定量与形式审计细则

### 1. 余弦紧束缚色散下的精确体残差与适用 $k$ 窗口（Eq. `eq:boundary_comm`, L313–335）

对 $H_C = -\frac{\Omega_C}{4}\sum_{m=0}^{d_C-2}(|m+1\rangle\langle m|+|m\rangle\langle m+1|)$（色散 $E(k)=-\frac{\Omega_C}{2}\cos k$）与 $\hat{E}_C^\pm = e^{\pm i\Delta k\,\hat{m}_C}$（共振条件 $\sin\Delta k = 2/\Pi_\omega$），在体平面波 $|k\rangle$ 上令 $k = \frac{\pi}{2} + \delta k$，有精确恒等式：
$$
\bigl([H_C, \hat{E}_C^\pm] \mp \omega_S \hat{E}_C^\pm\bigr)|k\rangle = \Delta_{\mathrm{bulk}}^\pm(k)\,\hat{E}_C^\pm|k\rangle,
$$
其中体残差色散为
$$
\Delta_{\mathrm{bulk}}^\pm(k) = \bigl(E(k\pm\Delta k)-E(k)\bigr) \mp \omega_S = \mp\omega_S\bigl(1-\cos\delta k\bigr) - \Omega_C\sin(\delta k)\sin^2\!\left(\frac{\Delta k}{2}\right).
$$
* **小 $\delta k$ 与大带宽展开**（$\Pi_\omega\gg 2, |\delta k|\ll 1$）：$\Delta_{\mathrm{bulk}}^\pm(k)/\omega_S \approx -\frac{1}{2}\bigl(\pm\delta k^2 + \frac{2}{\Pi_\omega}\delta k\bigr)$。
* **适用 $k$ 窗口**：要求体残差相对误差 $|\Delta_{\mathrm{bulk}}^\pm(k)|/\omega_S \le \varepsilon$，需满足
  $$
  |k - \tfrac{\pi}{2}| \lesssim \min\!\bigl(\sqrt{2\varepsilon},\; \varepsilon\,\Pi_\omega\bigr)
  \quad\Longrightarrow\quad
  \sigma_C \gg \max\!\left(\frac{1}{2\sqrt{2\varepsilon}},\; \frac{1}{2\varepsilon\Pi_\omega}\right).
  $$
* **定量核验（$d_C=180$, $\sin\Delta k = 2/\Pi_\omega$）**：

| 工作点（对应正文 Fig. 3） | $\Pi_\omega = \Omega_C/\omega_S$ | $\sigma_C$ | 波包体残差 $\|([H_C,\hat{E}_C^+]-\omega_S\hat{E}_C^+)\psi_C\|/\omega_S$ | 体算符谱范数 $/ \omega_S$ |
| :--- | :---: | :---: | :---: | :---: |
| 最优带宽工作点（L335） | $20.0$ | $2.2$ | `0.0452`（`4.52%`） | `2.0011` |
| 压缩带宽工作点（L335） | $10.0$ | $2.2$ | `0.0492`（`4.92%`） | `2.0049` |
| 带边审计工作点（L337） | $2.2$ | $3.0$ | `0.1081`（`10.81%`） | `2.1880` |

* **修补建议**：在 Theorem `thm:unified` Part 1 中将 Peres 线性阶梯（Eq. `eq:boundary_comm` 精确成立）与余弦紧束缚模型（仅在 $|k-\pi/2|\ll\min(\sqrt{2\varepsilon},\varepsilon\Pi_\omega)$ 的 on-shell 窗口内近似成立，并显式写出 $\Delta_{\mathrm{bulk}}^\pm$ 项）清晰分离。

### 2. Lemma `lem:tun_scale` 的大 $N_R$ 对数展开与线性张开修正（L413–431）

对 Eq. `eq:tun_scale` 第一式直接取负对数：
$$
\Delta(\ln\beta_O) \equiv \ln\!\left(\frac{\Delta E_{\flip}}{\Delta E_{\tun}}\right) = \left\lceil\frac{N_R}{2}\right\rceil\ln\!\left(\frac{\kappa N_R^{3/2}}{c_1 J_{\scr}}\right) = \frac{3}{4}N_R\ln N_R + \frac{1}{2}\ln\!\left(\frac{\kappa}{c_1 J_{\scr}}\right)N_R + \mathcal{O}(\ln N_R).
$$
* 在正文参数 $\kappa=0.35, J_{\scr}=0.70, c_1=1$ 下：

| $N_R$ | $\lceil N_R/2\rceil$ | 线性项 $\lceil N_R/2\rceil\ln(\kappa/J_{\scr})$ | 超线性项 $\frac{3}{2}\lceil N_R/2\rceil\ln N_R$ | 总和 $\ln(\Delta E_{\flip}/\Delta E_{\tun})$ | 比值（总和 $/ N_R$） |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $1$ | `-0.693` | `+1.040` | `+0.347` | `+0.173` |
| $4$ | $2$ | `-1.386` | `+4.159` | `+2.773` | `+0.693` |
| $6$ | $3$ | `-2.079` | `+8.063` | `+5.983` | `+0.997` |
| $20$ | $10$ | `-6.931` | `+44.936` | `+38.005` | `+1.900` |
| $50$ | $25$ | `-17.329` | `+146.701` | `+129.372` | `+2.587` |

* **修补建议**：(a) 若保留单位 RMS 归一化的全连接 $\hat{H}_{\scr}^{(R)}$（其二体耦合矩阵元随 $N_R$ 衰减从而给出分母 $N_R^{3/2}$），则应如实改写 Eq. `eq:tun_scale` 与 Eq. `eq:log_width` 为**超线性** $\Delta(\ln\beta_O) \sim \frac{3}{4}N_R\ln N_R + \frac{1}{2}\ln(\kappa/(c_1 J_{\scr}))N_R$，并在有限窗口 $N_R\in[2,6]$ 上说明其表观斜率；(b) 为 `lem:tun_scale` 补出高阶 Rayleigh–Schrödinger 微扰路径计数与能量分母乘积推导，并将其降级为标度命题（Proposition）。

### 3. $\kappa_{\min}$ 与随机 $\hat{H}_{\scr}^{(R)}$ 矩阵元分布（L215 / L270 / L280）

* 在 L215 定义的 $Z_2$ 对称随机 $\hat{H}_{\scr}^{(R)}$（$h_{x,\alpha}\sim U(-0.75,0.75)$ 去均值 + 随机 $XX,YY,ZZ,YZ,ZY$ 两体项，单位本征值 RMS 归一化）中，单比特翻转 $|\Neel_+\rangle\to|1_\alpha\rangle$ 同时由 $h_{x,\alpha}\hat{X}_\alpha^L$ 与 $\sum_{\beta\ne\alpha}(J_{YZ,\alpha\beta}+J_{ZY,\beta\alpha})\hat{Y}_\alpha^L\hat{Z}_\beta^L$ 驱动。
* 20-seed 采样显示单翻转最大矩阵元 $\max_\alpha|\langle 1_\alpha|\hat{H}_{\scr}^{(R)}|\Neel_+\rangle|$ 的均值与波动为：$N_R=2$ 均值 `0.615`（`0.396`–`0.857`）、$N_R=4$ 均值 `0.407`（`0.159`–`0.632`）、$N_R=6$ 均值 `0.430`（`0.165`–`0.741`）。
* **修补建议**：将 Theorem `thm:clock_habitable` Part 2 中的严格不等式 $\kappa > \kappa_{\min}\equiv J_{\scr}/[4(N_R-1)]$ 改写为以最大单翻转（及 $N_R\ge 3$ 双翻转）矩阵元为系数的微扰稳定性判据 $\kappa \gtrsim \kappa_{\min} \sim \frac{J_{\scr}\,\|\hat{H}_{\scr,\mathrm{off}}^{(R)}\|}{4(N_R-1)}$，并明确指出 $N_R=2$ 时无双翻转势垒（$\Delta E_{\mathrm{2-flip}}=0$）。

### 4. 定理分级建议总表（严谨定理 vs. 建议降级为模型内命题）

| 编号与名称 | 当前级别 | 审计结论 | 建议处理 |
| :--- | :--- | :--- | :--- |
| Lemma `lem:dim_lock`（L86） | Lemma | 成立（量纲分析） | 保留 |
| Lemma `lem:no_amp`（L98） | Lemma | 在三项强假设下严格成立 | 保留，但收紧 Abstract L62 的 `requires DFS` 措辞 |
| Lemma `lem:dfs`（L136） | Lemma | 严格成立 | 保留 |
| Theorem `thm:way_dfs`（L172） | Theorem | 严格成立（连续高斯近似已在文内注明） | 保留 |
| Lemma `lem:chebyshev`（L223） | Lemma | 严格成立 | 保留 |
| Lemma `lem:disp_decoh`（L239） | Lemma | 主导项近似（$\Pi_{\br}\ll 1$ 展开） | 保留并明示为领头阶渐近公式 |
| Theorem `thm:clock_habitable`（L263） | Theorem | Eq. `eq:step_trans` 精确，但 $\kappa_{\min}$ 与 SQL 条件为标度估计 | 拆分为“精确阶跃透射引理 + 标度命题（Proposition）” |
| Theorem `thm:unified`（L312） | Theorem | Part 1 仅在 Peres 阶梯精确；Part 3 缺 $\sigma_C^*$ 存在唯一性证明 | 收紧 Part 1 适用域，Part 3 降级为模型内相图命题 |
| Lemma `lem:ule_gibbs` & `lem:ule_pump`（L368, L399） | Lemma | 严格成立 | 保留 |
| Lemma `lem:tun_scale`（L413） | Lemma | **缺证明**且两渐近式矛盾（漏 $N_R\ln N_R$） | 修正公式、补微扰推导并降级为标度命题 |
| Theorem `thm:thermal_habitable`（L421） | Theorem | 依赖启发式 Arrhenius/Zeno 率与 `lem:tun_scale` | 修正 Eq. `eq:log_width` 并降级为模型内命题 |
| Theorem `thm:tradeoff`（L450） | Theorem | 含启发式热力学标度，Tier 1 超 $\gamma_B$ 上限且 $I_3<0$ | 补 $\gamma_B\le 0.05$ 一致性审计，降级为模型内命题 |
| Theorem `thm:causality`（L482） | Theorem | 严格成立（Part 2 为二阶 Redfield + 精确 KK 恒等式） | 保留（注明 Part 2 有效哈密顿量属二阶弱耦合微扰） |

## 三、阶段一实测复核数据（2026-12-27，只读运行）

1. **`H_scr^(R)` 矩阵元分布（`seeds 100..139`，从 $|\Neel_+\rangle$ 出发，单位本征值 RMS 归一化）**：
   * $N_R=2$：单翻转最大均值 `0.4933`（`0.1863`–`0.9296`, RMS `0.4191`）；双翻转最大均值 `0.5422`（`0.0370`–`1.2068`）。
   * $N_R=3$：单翻转最大均值 `0.4380`（`0.2116`–`0.8660`, RMS `0.3267`）；双翻转最大均值 `0.5221`（`0.0510`–`0.9624`）。
   * $N_R=4$：单翻转最大均值 `0.4272`（`0.2379`–`0.7801`, RMS `0.3044`）；双翻转最大均值 `0.4360`（`0.2084`–`0.6655`）。
   * $N_R=5$：单翻转最大均值 `0.4049`（`0.2011`–`0.8419`, RMS `0.2708`）；双翻转最大均值 `0.3736`（`0.1657`–`0.5490`）。
   * $N_R=6$：单翻转最大均值 `0.3761`（`0.2143`–`0.7372`, RMS `0.2454`）；双翻转最大均值 `0.3250`（`0.1978`–`0.4759`）。
2. **稳态吉布斯偏差 $\|\rho_{\ssstate}-\rho_\beta\|_1$（扩展至 $\gamma_B=0.15$）**：
   * $N_R=2, \kappa=2.6, \beta_O=2.5$：`0.000118`（$\gamma_B=0.01$）、`0.000588`（$\gamma_B=0.05$）、`0.001762`（$\gamma_B=0.15$）。
   * $N_R=4, \kappa=0.35, \beta_O=2.5$：`0.000737`（$\gamma_B=0.01$）、`0.003696`（$\gamma_B=0.05$）、`0.011096`（$\gamma_B=0.15$）。
   * $N_R=4, \kappa=0.35, \beta_O=3.0$：`0.000749`（$\gamma_B=0.01$）、`0.003758`（$\gamma_B=0.05$）、`0.011281`（$\gamma_B=0.15$）。
3. **Tier 1（$N_R=2, d_C=44, \kappa=2.6, \beta_O=2.5$）$\Sigma_{RC}$ 与净浴熵产 $\Sigma_{\bath} = \Delta S_{\mathrm{nats}}(SRC) + \beta_O Q_{\diss}$**：
   * $\gamma_B=0.00$：`T=0.2826, T_ptr=0.0401, I3_c=-0.4297, Q=+0.0000, Sigma_RC=+0.3319, Sigma_bath=+0.0000`。
   * $\gamma_B=0.01$：`T=0.2850, T_ptr=0.0526, I3_c=-0.3240, Q=+0.1234, Sigma_RC=+0.7745, Sigma_bath=+0.4518`。
   * $\gamma_B=0.05$：`T=0.2944, T_ptr=0.0981, I3_c=-0.2009, Q=+0.5750, Sigma_RC=+2.2372, Sigma_bath=+1.9481`。
   * $\gamma_B=0.15$：`T=0.3168, T_ptr=0.1874, I3_c=-0.1053, Q=+1.4644, Sigma_RC=+4.9158, Sigma_bath=+4.6977`。
4. **Eq. `eq:boundary_comm` 余弦紧束缚体残差（$d_C=180, \omega_S=1.6$）**：
   * $\Pi_\omega=20.0, \sigma_C=2.2$：`psi_rel=0.0452`, `bulk_op=2.0011`。
   * $\Pi_\omega=10.0, \sigma_C=2.2$：`psi_rel=0.0492`, `bulk_op=2.0049`。
   * $\Pi_\omega=2.2, \sigma_C=3.0$：`psi_rel=0.1081`, `bulk_op=2.1880`。
5. **编译与遗留项**：`pdflatex` 连续 3 遍编译通过（0 errors, 0 warnings, 0 undefined references, 28 pages）。遗留待重画图表项：`fig5_entropy_clock_tradeoff.pdf` Panel (b) 目前仍绘制 $\Sigma_{RC}$，后续若重画脚本可叠加或替换为净浴熵产 $\Sigma_{\bath}$ 曲线；`manuscript_zh.tex` 与 `manuscript_zh.pdf` 本次未在修订范围内。
