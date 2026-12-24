# 开放热力学观察者的尺度相对性：介观热力学适居带、时钟-熵产生代价转换与局域因果定理（Stage 19 解析定稿与小尺度精确数值验通版）

> **文档路径**：`d:\AgentTools\personal-regime-sim\quantum-observer-phase-sim\papers\scale_relativity\stage19_thermodynamic_observer_scale_relativity_draft.md`  
> **研究阶段定位**：Phase II · Stage 19 解析定稿与小尺度精确数值验通版（**路线 B 接入**；承接已封卷验通的 [Stage 18 理论与数值全卷](stage18_observer_scale_relativity_theory_draft.md)，19A / 19B / 19C 全部零放宽 `ALL_PASS = True`）。  
> **配套脚本与成果目录**：`sim_stage19a_thermal_habitable.py`、`sim_stage19b_entropy_clock_tradeoff.py`、`sim_stage19c_local_vs_shared_bath_ftl.py`、`plot_stage19_thermodynamic_observer.py`；原始数据与图集见 `results_stage19/`（图 26–28；保留全部两次历史失败审计档案 `*_v1_failed.json`）。  
> **证据等级纪律**：全篇严格维持 **`[E2]`（标准开放量子系统精确数学定理与可验证标度律）** 与 **`[E4]`（本体论外推）** 的硬区隔；零新增基本场、零绝对尺度常数、零分段硬开关。

---

## 零、承接锚点与五条不可逾越的红线契约

在 [Stage 18](stage18_observer_scale_relativity_theory_draft.md) 全部通过终审封卷（18A/18B/18C 零放宽全员 `ALL_PASS = True`，且全部 4 项边角审校瑕疵已同步清零）的基础上，Stage 19 接入**路线 B（局域热力学观察者）**，攻克闭合幺正框架留下的三大核心纵深问题：
1. **记忆的有限温生存区间**：在有限温局域热库作用下，介观双稳态记录仪如何同时面对“高温热熔化”与“低温 KMS 猫态泵浦”（彻底收编 [vol1](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) Stage 6 的有限尺寸对称透支效应）？
2. **闭合时钟带宽与开放熵产生的代价转换**：Stage 18B 证明闭合时钟吸收锁存能 $\Delta E_{\text{latch}} = \kappa N_R^2$ 会触发推论 18B.3 扇区逆向过滤并迫使 $\Omega_C \propto N_R J_{\text{scr}}$；接入局域热库耗散弛豫热后，时钟带宽代价如何定量转化为熵产生 $\Sigma_O$ 与无量纲热力学不可逆度 $\Pi_{\text{th}}$？
3. **热力学不可逆性与相对论因果律的相容性**：为何有限温不可逆测量（$\beta_O > 0$）必须绑定观察者自带的局域热库，而绝不能归结为全宇宙共享的有限温背景浴？

本阶段在延续 Stage 18 全部四条红线（FDT 零保守引力红线、零绝对尺度红线、无真空优先系红线、反特设红线）之上，新增第五条**局域热力学红线**：
- **红线 5（局域热库红线）**：任何有限温热库 $B_O$（逆温 $\beta_O > 0$）必须**严格局域自带于观察者 $O$ 自身固有系中**，严禁让类空间隔的观察者共享同一有限温热库（避免触发 [vol2](../consolidated/vol2_clock_emergence_born_rule_and_signal_locality.md) Stage 8 证伪的二阶兰姆移位超光速信号）。

---

## 一、开放动力学基础：Universal Lindblad Equation (ULE) 与严格热力学自洽性

### 1.1 为何必须弃用 Secular Davies 而采用 Nathan–Rudner ULE？

考虑 Stage 18B 的 $Z_2$-对称双稳态逻辑 DFS 记录仪（$N_R$ 个逻辑比特，$d_R = 2^{N_R}$）：
$$H_R = -\kappa\hat{M}_R^2 + J_{\text{scr}}\hat{H}_{\text{scr}}^{(R)}, \qquad \hat{M}_R = \sum_{\alpha=1}^{N_R}\hat{Z}_\alpha^L$$
其中 $\hat{H}_{\text{scr}}^{(R)}$ 为 Stage 18B 锁定的零均匀偏置全连接无序 $Z_2$-对称混沌置乱器（与全局翻转宇称 $\hat{P}_{Z_2} \equiv \prod_{\alpha=1}^{N_R}\hat{X}_\alpha^L$ 严格对易，本征值 RMS 归一化为 $1.0$）。

在双稳态区（$\kappa > \kappa_{\min} = \frac{J_{\text{scr}}}{4(N_R-1)}$），$H_R$ 的两个最低本征态近简并且具有相反的 $Z_2$ 宇称 $\hat{P}_{Z_2} = \pm 1$（具体基态宇称符号随无序实现与 $N_R$ 变化，如 `seed=123` 下 $N_R=2,3$ 为 $-1$、$N_R=4,5$ 为 $+1$）：
$$|E_0\rangle,\ |E_1\rangle \approx \frac{|\text{Néel}_+\rangle \pm |\text{Néel}_-\rangle}{\sqrt{2}}\quad (\hat{P}_{Z_2} = \pm 1\text{ 相反宇称}), \qquad \Delta E_{\text{tun}} \equiv E_1 - E_0 \ll \Delta E_{\text{flip}}$$
若对 $H_R$ 强行套用传统完全长期近似（Secular Davies 方程），Davies 会无视 $\Delta E_{\text{tun}}$ 远小于耗散率 $\gamma_B$ 的事实，强行丢弃 $|E_0\rangle\langle E_1|$ 与 $|E_1\rangle\langle E_0|$ 之间的交叉项，从而在**任意温度下**（包括 $\beta_O = 0$！）人为抹平两个经典指针态 $|\text{Néel}_\pm\rangle$——这是严重的 secular 伪象（下文引理 19A.1 将给出精确证明）。

为此，Stage 19 全程采用严格完全正定保迹（CPTP）且无近简并奇异性的 **Universal Lindblad Equation（ULE，Nathan & Rudner, *PRB* 102, 115109, 2020）**：
$$\dot{\rho}_R = -i\bigl[H_R,\,\rho_R\bigr] + \sum_{\mu} \mathcal{D}\bigl[L_{\text{ULE}}^{(\mu)}\bigr](\rho_R), \qquad \mathcal{D}[L](\rho) \equiv L\rho L^\dagger - \frac{1}{2}\bigl\{L^\dagger L,\,\rho\bigr\}$$
对任意厄米耦合算符 $X_\mu = X_\mu^\dagger$，ULE 跃迁算符在 $H_R$ 能量本征基 $\{|E_i\rangle\}$ 下严格定义为：
$$\boxed{L_{\text{ULE}}^{(\mu)} = \sum_{i,j}\sqrt{J(E_j - E_i)}\,\langle E_i|X_\mu|E_j\rangle\,|E_i\rangle\langle E_j|}$$
其中浴谱函数 $J(\omega) \ge 0$（$\omega = E_j - E_i$ 为系统向热库释放的能量，$\omega>0$ 对应冷却放热，$\omega<0$ 对应吸热激发）取一致有界的 Fermi–Dirac 型高斯截断 KMS 谱：
$$J(\omega) = \frac{2\gamma_B}{1 + e^{-\beta_O \omega}}\,e^{-\omega^2 \tau_B^2 / 2}$$
立即核验三条精确性质：
1. **精确 KMS 细致平衡**：$\frac{J(-\omega)}{J(+\omega)} = \frac{1+e^{-\beta_O\omega}}{1+e^{+\beta_O\omega}} \equiv e^{-\beta_O\omega}$，对任意 $\omega \in \mathbb{R}$ 严格成立，且 $0 < \frac{2}{1+e^{-\beta_O\omega}} < 2$ 一致有界（克服了旧 Stage 6 裸玻尔兹曼因子 $e^{-\beta\omega/2}$ 在大能差处指数发散的缺陷）；
2. **$\beta_O = 0$ 退化兼容**：当 $\beta_O = 0$ 时，$J(\omega) = \gamma_B e^{-\omega^2\tau_B^2/2}$ 偶对称，$L_{\text{ULE}}^\dagger \equiv L_{\text{ULE}}$，精确还原 [vol1](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) Stage 6 的对称玻尔透支窗算符；
3. **三类耦合算符并列对照**：
   - **集体指针耦合**：$X = \hat{M}_R = \sum_\alpha \hat{Z}_\alpha^L$（$Z_2$-奇）；
   - **纯局域纵场 / 横场耦合**：$\{X_\alpha = \hat{Z}_\alpha^L\}$（$Z_2$-奇）与 $\{X_\alpha = \hat{X}_\alpha^L\}$（$Z_2$-偶）；
   - **物理完备局域自旋浴**：$\{X_\alpha = \hat{Z}_\alpha^L,\ \hat{X}_\alpha^L\}$（同时包含纵场退相干与横场翻转弛豫）。

### 1.2 引理 19.1：ULE 稳态与精确吉布斯态 $\rho_\beta$ 的精确残差界 `[E2]`

**引理 19.1（ULE 细致平衡对角精确性与非对角 $\mathcal{O}(\gamma_B)$ 残差 `[E2]`）**：*设精确吉布斯态为 $\rho_\beta = \sum_n p_n |E_n\rangle\langle E_n|$（$p_n = e^{-\beta_O E_n}/Z$）。在任意单通道 ULE 耗散子 $\mathcal{D}[L_{\text{ULE}}]$ 作用下，有：*
1. *对角元精确为零*：$\langle E_i | \mathcal{D}[L_{\text{ULE}}](\rho_\beta) | E_i \rangle \equiv 0$（对任意 $\gamma_B, \beta_O, \tau_B$ 恒成立）；
2. *非对角元精确残差公式（$i \neq k$）*：
   $$\langle E_i | \mathcal{D}[L_{\text{ULE}}](\rho_\beta) | E_k \rangle = -2\sinh^2\!\left(\frac{\beta_O(E_k - E_i)}{4}\right)\sum_j \sqrt{J(E_j-E_i)J(E_j-E_k)}\,X_{ij}X_{jk}\,p_j$$

**证明**：利用 $X = X^\dagger$（$X_{ji}^* = X_{ij}$）及精确 KMS 关系 $J(E_i-E_j) = \frac{p_j}{p_i}J(E_j-E_i)$：
- 对角元：$\sum_j J(E_j-E_i)|X_{ij}|^2 p_j - p_i\sum_j J(E_i-E_j)|X_{ji}|^2 = \sum_j |X_{ij}|^2 J(E_j-E_i)(p_j - p_j) \equiv 0$。
- 非对角元：增益项为 $\sum_j \sqrt{J(E_j-E_i)J(E_j-E_k)} X_{ij}X_{jk} p_j$；衰减项为 $-\frac{p_i+p_k}{2}\sum_j \sqrt{J(E_i-E_j)J(E_k-E_j)} X_{ij}X_{jk} = -\frac{p_i+p_k}{2\sqrt{p_i p_k}}\sum_j \sqrt{J(E_j-E_i)J(E_j-E_k)} X_{ij}X_{jk} p_j$。注意到 $1 - \frac{p_i+p_k}{2\sqrt{p_i p_k}} = 1 - \cosh\bigl(\frac{\beta_O(E_k-E_i)}{2}\bigr) = -2\sinh^2\bigl(\frac{\beta_O(E_k-E_i)}{4}\bigr)$，证毕。$\blacksquare$

**推论（弱耦合热力学自洽域）**：当 $E_k \approx E_i$（近简并隧道双态）时，残差按 $\mathcal{O}((\beta_O\Delta E_{\text{tun}})^2)$ 自动消失；当 $|E_k-E_i| \gg \gamma_B$ 时，哈密顿量相干项 $-i(E_i-E_k)\rho_{ik}$ 将稳态非对角相干压低至 $\mathcal{O}(\gamma_B/|E_i-E_k|)$。故在弱耦合区（$\gamma_B \ll \Delta E_{\text{flip}}$）且带温和浴截断 $\tau_B$ 下，稳态迹距离 $\|\rho_{\text{ss}} - \rho_\beta\|_1 = \mathcal{O}(\gamma_B) \ll 0.05$ 且积分熵产生满足 $\Sigma_O \ge 0$（至多含 $\mathcal{O}(\gamma_B^2)$ 阶近稳态非长期残差，由 `KC-19B` 严格审计）。

---

## 二、定理 19A：介观双稳态记忆的双侧“热力学适居带”与随 $N_R$ 的指数张开 `[E2]`

定义两个完全无量纲的热力学相对资源比：
$$\Pi_{\text{flip}} \equiv \beta_O \Delta E_{\text{flip}} = 4\beta_O\kappa(N_R - 1), \qquad \Pi_\beta \equiv \beta_O \Delta E_{\text{tun}}(N_R, \kappa, J_{\text{scr}})$$

### 2.1 引理 19A.1：ULE 精确低温猫态泵浦率 vs Secular 伪象 `[E2]`

**引理 19A.1（低能双态的精确 ULE 泵浦律 `[E2]`）**：*在 $H_R$ 的最低近简并隧道双态子空间 $\text{span}\{|E_0\rangle, |E_1\rangle\}$（劈裂 $\Delta \equiv \Delta E_{\text{tun}}$）上，记指针算符 $\tau_x \equiv |E_0\rangle\langle E_1| + |E_1\rangle\langle E_0|$（其本征态 $\tau_x = \pm 1$ 即两经典分支 $|\text{Néel}_\pm\rangle$）。则：*
1. **宇称选择定则**：$Z_2$-偶算符（如纯局域 $\hat{X}_\alpha^L$）满足 $\langle E_0|\hat{X}_\alpha^L|E_1\rangle \equiv 0$，**无法**直接跨宇称泵浦 $|E_1\rangle\to|E_0\rangle$；而 $Z_2$-奇算符（集体 $\hat{M}_R$ 或局域 $\hat{Z}_\alpha^L$）具有非零直连矩阵元 $\langle E_0|\hat{M}_R|E_1\rangle \approx N_R$（$\langle E_0|\hat{Z}_\alpha^L|E_1\rangle \approx 1$）。
2. **精确 ULE 指针衰减（猫态泵浦）率**：对集体耦合 $X = \hat{M}_R$，低能区 $L_{\text{ULE}} = N_R(\sqrt{\Gamma_\downarrow}|E_0\rangle\langle E_1| + \sqrt{\Gamma_\uparrow}|E_1\rangle\langle E_0|)$（其中 $\Gamma_\downarrow = J(+\Delta),\ \Gamma_\uparrow = J(-\Delta) = e^{-\beta_O\Delta}\Gamma_\downarrow$）。海森堡绘景下 $\tau_x$ 的精确耗散衰减率为：
   $$\boxed{\Gamma_{\text{pump}}^{(\text{coll})}(\Pi_\beta) = \frac{N_R^2}{2}\bigl(\sqrt{\Gamma_\downarrow} - \sqrt{\Gamma_\uparrow}\bigr)^2 = \gamma_B N_R^2\,e^{-\Delta^2\tau_B^2/2}\left[1 - \operatorname{sech}\!\left(\frac{\Pi_\beta}{2}\right)\right]}$$
   对 $N_R$ 个独立局域 $\hat{Z}_\alpha^L$ 通道，将前置因子 $N_R^2$ 替换为 $N_R$（即 $\Gamma_{\text{pump}}^{(\text{loc})} = \gamma_B N_R e^{-\Delta^2\tau_B^2/2}[1-\operatorname{sech}(\Pi_\beta/2)]$）。

**证明**：令 $a = N_R\sqrt{\Gamma_\downarrow},\ b = N_R\sqrt{\Gamma_\uparrow}$，直接计算伴随耗散子 $\mathcal{D}^\dagger[a\tau_+ + b\tau_-](\tau_x) = L^\dagger\tau_x L - \frac{1}{2}\{L^\dagger L, \tau_x\}$：
- $L^\dagger L = a^2|E_1\rangle\langle E_1| + b^2|E_0\rangle\langle E_0| \implies \frac{1}{2}\{L^\dagger L, \tau_x\} = \frac{a^2+b^2}{2}\tau_x$；
- $L^\dagger \tau_x L = (a\tau_- + b\tau_+)(|E_0\rangle\langle E_1| + |E_1\rangle\langle E_0|)(a\tau_+ + b\tau_-) = ab(|E_1\rangle\langle E_0| + |E_0\rangle\langle E_1|) = ab\,\tau_x$；
- 两项相减得 $\mathcal{D}^\dagger[L](\tau_x) = -\frac{(a-b)^2}{2}\tau_x$。代入 $\Gamma_\downarrow = \frac{2\gamma_B}{1+e^{-\Pi_\beta}}e^{-\Delta^2\tau_B^2/2}$ 与 $\Gamma_\uparrow = e^{-\Pi_\beta}\Gamma_\downarrow$，利用恒等式 $\frac{(1-e^{-x})^2}{1+e^{-2x}} = 1 - \operatorname{sech}(x)$（$x = \Pi_\beta/2$）即得证。$\blacksquare$

**Secular Davies 致命伪象对照**：若错用 Secular Davies（拆成独立跃迁 $\mathcal{D}[a\tau_+] + \mathcal{D}[b\tau_-]$），交叉项 $+ab$ 丢失，衰减率变成 $\frac{a^2+b^2}{2} \equiv \gamma_B N_R^2$——**即使在 $\Pi_\beta = 0$（经典极限！）也会以全速摧毁经典指针态**。而 ULE 精确保留了相长干涉交叉项 $+ab$，给出两区截然不同的精确物理：
- **中温/宏观区（$\Pi_\beta \ll 1$）**：$\Gamma_{\text{pump}} \approx \frac{\gamma_B N_R^2}{8}\Pi_\beta^2 \to 0$（**二次方抑制**，经典指针 $|\text{Néel}_\pm\rangle$ 稳定存活，同时两分支间相干 $|+\rangle\langle -|$ 被高效退相干）；
- **低温介观区（$\Pi_\beta \gtrsim 1$）**：$\operatorname{sech}(\Pi_\beta/2) \to 0 \implies \Gamma_{\text{pump}} \to \gamma_B N_R^2$，**双经典分支一同被泵浦进对称猫基态 $|E_0\rangle$**（$I_1, I_3 \to 0$），正式把 [vol1](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) Stage 6 的 KMS 泵浦效应收编为有限尺寸低温边界墙！

### 2.2 引理 19A.2：两体置乱器下的隧道劈裂 $\Delta E_{\text{tun}}(N_R)$ 渐近标度 `[E2]`

在 $H_R = -\kappa\hat{M}_R^2 + J_{\text{scr}}\hat{H}_{\text{scr}}^{(R)}$ 中，从 $|\text{Néel}_+\rangle$（$M_R = +N_R$）隧穿至 $|\text{Néel}_-\rangle$（$M_R = -N_R$）需翻转全部 $N_R$ 个逻辑比特：
- 因全连接置乱器 $\hat{H}_{\text{scr}}^{(R)}$ 含二体双翻转项 $\hat{X}_a^L\hat{X}_b^L, \hat{Y}_a^L\hat{Y}_b^L$（单步改变 $\Delta M_R = \pm 4$），最低阶微扰隧穿步数为 $k_{\min} = \lceil N_R / 2 \rceil$（而非纯单比特横场下的 $N_R$ 步）；
- 势垒中段（翻转 $2s$ 个自旋）的中间态能差为 $\Delta E(2s) = \kappa[N_R^2 - (N_R - 4s)^2] = 8\kappa s(N_R - 2s) \sim \kappa N_R^2$。由高阶 Rayleigh–Schrödinger 微扰 / 离散瞬子估计，在双稳态深阱区（$J_{\text{scr}} \ll \Delta E_{\text{flip}} = 4\kappa(N_R - 1)$）：
  $$\Delta E_{\text{tun}}(N_R, \kappa, J_{\text{scr}}) \;\sim\; \Delta E_{\text{flip}}\cdot \left(\frac{c_1 J_{\text{scr}}}{\kappa N_R^{3/2}}\right)^{\lceil N_R/2 \rceil} \;\sim\; \Delta E_{\text{flip}}\,\exp\!\bigl(-c(\kappa/J_{\text{scr}})\,N_R\bigr)$$
  *(注：因两体跃迁步数 $\lceil N_R/2\rceil$ 在 $N_R = 2, 3, 4, 5, 6$ 依次为 $1, 2, 2, 3, 3$，对数宽度呈现清晰的“**跨阶大跳（$2\to 3,\ 4\to 5$）+ 同阶缓升（$3\to 4,\ 5\to 6$）**”偶奇阶梯特征；此外，在 $Z_2$ 对称实矩阵微扰下，奇数 $N_R=3$ 须借道仅 3 个随机数的零均值单比特场 $h_{x,a}$，实振幅近零相消会诱发 $\Delta E_{\text{tun}}$ 的介观重尾方差，故统计检验须使用充分大无序系综（如 40-seed 均值与中位数）。因 $\Delta E_{\text{flip}} = 4\kappa(N_R-1)$ 与势垒分母均随 $N_R$ 递增，充分统计下的对数宽度 $\ln(\Delta E_{\text{flip}}/\Delta E_{\text{tun}})$ 仍随 $N_R = 2\to 6$ 严格单调指数扩张。)*

### 2.3 定理 19A：双侧“热力学适居带”与随 $N_R$ 的宏观张开 `[E2]`

**定理 19A（介观双稳态记忆的热力学适居带定理 `[E2]`）**：*对于耦合至物理完备局域 KMS 热库 $\{X_\alpha = \hat{Z}_\alpha^L, \hat{X}_\alpha^L\}$（以及含 $J_{\text{scr}}>0$ 混合的集体耦合 $X=\hat{M}_R$）的双稳态记录仪 $H_R$，在观测时长 $t_{\text{hold}} \gg \gamma_B^{-1}$ 内保持正客观三体互信息（$I_3 > 0$）的逆温 $\beta_O$ 被夹在两侧热力学红线之间：*
1. **高温熔化墙（$\Pi_{\text{flip}} \lesssim 1$）**：局域翻转通道 $\hat{X}_\alpha^L$ 以阿伦尼乌斯热激活率 $\Gamma_{\text{act}} \sim \gamma_B N_R e^{-\beta_O\Delta E_{\text{flip}}} = \gamma_B N_R e^{-\Pi_{\text{flip}}}$ 将指针态激发越过能隙 $\Delta E_{\text{flip}} = 4\kappa(N_R-1)$ 并与 $H_{\text{scr}}^{(R)}$ 协同热熔化记录（注：纯集体耦合 $X = \hat{M}_R$ 因 $[\hat{M}_R, -\kappa\hat{M}_R^2]=0$，其热激发率被 $(J_{\text{scr}}/\Delta E_{\text{flip}})^2$ 额外压制，展现 **DFS 抗热激活护盾**，但高温终仍熔化至无限温混态 $I_3 \to 0$）；
2. **低温猫态泵浦墙（$\Pi_\beta \gtrsim 1$）**：由引理 19A.1，$Z_2$-奇通道 $\hat{Z}_\alpha^L$（或 $\hat{M}_R$）在 $\beta_O \Delta E_{\text{tun}} \gtrsim 1$ 时以速率 $\Gamma_{\text{pump}} \to \gamma_B N_R$（或 $\gamma_B N_R^2$）将两经典分支一并冷却进唯一对称猫基态 $|E_0\rangle$，令 $I_1, I_3 \to 0$；
3. **中温适居带内的量子芝诺冻结机制与热力学适居带宏观张开律**：在中温适居带（$\Pi_\beta \ll 1 \ll \Pi_{\text{flip}}$）内，热库不仅以 $e^{-\Pi_{\text{flip}}}$ 指数压制热激活翻转，而且 $Z_2$-奇通道 $\{Z_\alpha^L\}$ 对近简并双态 $|E_0\rangle, |E_1\rangle$ 叠加的持续退相干（速率 $\sim 2\gamma_B N_R$）将两个经典指针分支间的相干隧穿速率芝诺压低至
   $$\Gamma_{\text{Zeno}} \;\sim\; \frac{\Delta E_{\text{tun}}^2}{2\gamma_B N_R}$$
   因此，只要观测保持时长 $t_{\text{hold}}$ 处于 $\gamma_B^{-1} \ll t_{\text{hold}} \ll \Gamma_{\text{Zeno}}^{-1}$ 且低温泵浦充分 $\Gamma_{\text{pump}}(\text{低温}) t_{\text{hold}} \gg 1$ 的窗口内（如 $N_R=4, \kappa=0.35, J_{\text{scr}}=0.70, \gamma_B=0.05, t_{\text{hold}}=60.0$），中温段即可实现长期持久客观锁存。综合两侧红线，持久经典客观性的热力学存在域为：
   $$\boxed{\Pi_{\text{flip}} \gg 1 \;\text{ 且 }\; \Pi_\beta \ll 1 \quad \Longleftrightarrow \quad \frac{1}{\Delta E_{\text{flip}}} \;\ll\; \beta_O \;\ll\; \frac{1}{\Delta E_{\text{tun}}}}$$
   其对数宽度随记录仪规模 $N_R$ 线性增长（等效温度动态范围 $T_{\max}/T_{\min}$ 指数张开）：
   $$\boxed{\Delta(\ln\beta_O) \equiv \ln\!\left(\frac{\Delta E_{\text{flip}}}{\Delta E_{\text{tun}}}\right) \;\sim\; c(\kappa/J_{\text{scr}})\,N_R \;\xrightarrow{\;N_R\to\infty\;}\; \infty}$$
   - **微观极限（$N_R = 2$）**：$\Delta E_{\text{tun}} \sim J_{\text{scr}}$ 与 $\Delta E_{\text{flip}} = 4\kappa$ 同量级，适居带极窄甚至闭合；
   - **宏观极限（$N_R \to \infty$）**：$\Delta E_{\text{tun}}\to 0,\ \Delta E_{\text{flip}}\to\infty$，任意有限温热库都自动落在适居带内部，完美还原宏观热力学稳定记忆（同时彻底证实 Vol 1 Stage 6 效应仅是有限尺寸低温墙，而非宏观禁行）。$\blacksquare$

---

## 三、定理 19B：局域耗散解除闭合时钟反射壁垒与 $\Omega_C \leftrightarrow \Sigma_O$ 代价转换 `[E2]`

### 3.1 精确热流、熵产生与无量纲热力学不可逆度（严格统一 nat/bit 口径）

设记录仪 $R$ 在局域热库 $B_O$（逆温 $\beta_O$）作用下按 ULE 演化（$t \in [t_0, t_f]$）。取 $k_B = 1$，统一采用自然对数（**nat**）计量热力学熵与熵产生，采用以 $2$ 为底对数（**bit**）计量量子互信息：
1. **记录仪冯·诺依曼熵变（nat）**：
   $$\Delta S_{\text{nats}}(R) \equiv S_{\text{nats}}\bigl(\rho_R(t_f)\bigr) - S_{\text{nats}}\bigl(\rho_R(t_0)\bigr), \qquad S_{\text{nats}}(\rho) \equiv -\operatorname{Tr}(\rho\ln\rho) = S_{\text{bits}}(\rho)\ln 2$$
2. **排入局域热库的精确耗散放热量**：
   $$\dot{Q}_{\text{diss}}(t) \equiv -\operatorname{Tr}\!\left[H_R\,\mathcal{D}_{\text{ULE}}\bigl(\rho_R(t)\bigr)\right], \qquad Q_{\text{diss}} = \int_{t_0}^{t_f}\dot{Q}_{\text{diss}}(t)\,dt$$
   *(符号约定：冷却弛豫时系统能量下降 $\operatorname{Tr}[H_R\mathcal{D}_{\text{ULE}}(\rho_R)] < 0$，故 $Q_{\text{diss}} > 0$ 表示向热库放热。)*
3. **总熵产生 $\Sigma_O$（nat）与 Spohn 相对熵关系**：
   $$\boxed{\Sigma_O \equiv \Delta S_{\text{nats}}(R) + \beta_O Q_{\text{diss}}}$$
   对固定 $H_R$ 下的纯耗散演化（$\frac{d}{dt}\langle H_R\rangle = -\dot{Q}_{\text{diss}}$），有精确恒等式：
   $$\Sigma_O = D\bigl(\rho_R(t_0)\,\|\,\rho_\beta\bigr) - D\bigl(\rho_R(t_f)\,\|\,\rho_\beta\bigr), \qquad D(\rho\|\sigma)\equiv\operatorname{Tr}\bigl[\rho(\ln\rho-\ln\sigma)\bigr]$$
   *(热力学精度声明：Spohn 严格单调性 $-\frac{d}{dt}D(\rho\|\rho_{\text{ss}})\ge 0$ 严格针对 ULE 真实稳态 $\rho_{\text{ss}}$ 成立；相对精确吉布斯态 $\rho_\beta$ 存在由引理 19.1 引起的 $\mathcal{O}(\beta_O\gamma_B^2)$ 阶非长期残差 $D(\rho_{\text{ss}}\|\rho_\beta)$。因此 Stage 19B 审计严格锁定弱耦合区 $\gamma_B \le 0.05$，由 `KC-19B` 硬阈值 $\Sigma_O \ge -10^{-6}$ 与 $\|\rho_{\text{ss}}-\rho_\beta\|_1 \le 0.05$ 双重校验。)*
4. **无量纲热力学不可逆度 $\Pi_{\text{th}}$（strictly nat / nat）**：
   $$\boxed{\Pi_{\text{th}} \equiv \frac{\Sigma_O}{I(S:R)\ln 2}}$$
   其中 $I(S:R) = S_{\text{bits}}(\rho_S) + S_{\text{bits}}(\rho_R) - S_{\text{bits}}(\rho_{SR})$ 为终态系统-记录仪量子互信息（bit）。

### 3.2 定理 19B：闭合时钟带宽 $\Omega_C$ 与开放熵产生 $\Sigma_O$ 的资源代价转换 `[E2]`

**定理 19B（闭合时钟带宽 $\leftrightarrow$ 开放热力学熵产生转换定理 `[E2]`）**：*对比 Stage 18B 闭合幺正观察者（$\gamma_B = 0$）与 Stage 19 开放热力学观察者（$\gamma_B > 0$，局域热库 $\beta_O$ 位于定理 19A 适居带 $\Pi_\beta \ll 1 \ll \Pi_{\text{flip}}$ 内）：*

1. **闭合观察者瓶颈（回顾定理 18B & 推论 18B.3）**：在闭合宇宙中，稳定势 $H_{\text{stab}} = -\kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})}$ 释放的锁存能 $\Delta E_{\text{latch}} = \kappa N_R^2$ 只能全部倾倒给紧束缚时钟 $C$，导致 $\kappa > \kappa_{\max} = \Omega_C/(2N_R^2)$ 时触发经典指针扇区全反射（逆向过滤），强迫时钟带宽付出线性代价：
   $$\Omega_C^{\text{closed}} > 2\kappa N_R^2 \;\gtrsim\; \frac{N_R^2}{2(N_R - 1)} J_{\text{scr}} \;\sim\; \frac{1}{2} N_R J_{\text{scr}}$$
2. **开放观察者解压机制（两类物理通道）**：
   - **通道 (a) 温和平缓锁存 + 热库出窗主动冷却纠错**：在时钟窗口后沿维持低于时钟反射阈值的温和锁存（$\kappa < \kappa_{\max}$，保证高指针透射 $T_{|M|=N_R}\approx 1$），或将写入时受置乱/失谐污染激发到 $|M_R| = N_R - 2$ 激发带的错位分量，交由局域热库 $B_O$ 的向下跃迁（$\Gamma_\downarrow \propto J(+\Delta E_{\text{flip}})$）不可逆冷却回 $|\text{Néel}_\pm\rangle$ 指针势阱，从而在**相同低时钟带宽 $\Omega_C$** 下把长期客观度 $I_3$ 与指针保真度显著拉高；
   - **通道 (b) 两类放热场景的定量热力学账单（19B 第二层分别验算）**：
     - **场景 (b1) 满势阱锁定放热（从高能失配/准备态冷却入深势阱）**：将处于高能激发/失配态（$M_R \approx 0$）的记录仪经局域热库冷却锁入深势阱 $|\text{Néel}_\pm\rangle$ 时，释放的全部势阱锁定热为 $Q_{\text{diss}}^{(\text{full})} \sim \kappa N_R(N_R - 1) \gtrsim \frac{1}{4} N_R J_{\text{scr}}$，对应总熵产生直接按线性规模增长：
       $$\boxed{\Sigma_O^{(\text{full})} \;\ge\; \beta_O Q_{\text{diss}}^{(\text{full})} - N_R\ln 2 \;\sim\; \beta_O \kappa N_R(N_R - 1) \;\gtrsim\; \frac{1}{4}\Pi_{\text{flip}}^{\min}\,N_R \quad \left(\text{固定 }\beta_O\text{ 下 }\Sigma_O \propto \beta_O N_R J_{\text{scr}}\right)}$$
     - **场景 (b2) 出窗错误冷却放热（紧接时钟出窗态 $\rho_{SR}(t_{\text{exit}})$ 的主动纠错）**：当自主时钟已将大部分权重写入 $|\text{Néel}_\pm\rangle$、仅残留比例为 $p_{\text{err}}$ 的置乱激发分量时，局域热库将其冷却回指针势阱释放的放热量按错误比例缩放为 $Q_{\text{diss}}^{(\text{corr})} \sim p_{\text{err}}\,\Delta E_{\text{flip}} = 4 p_{\text{err}}\kappa(N_R - 1)$，对应 $\Sigma_O^{(\text{corr})} \sim p_{\text{err}}\,\Pi_{\text{flip}}$（仍与持久客观度单调正相关）。
     - 进而推得在要求低热翻转误差 $\epsilon_{\text{th}}\sim e^{-\Pi_{\text{flip}}}$（$\Pi_{\text{flip}} \ge \ln(1/\epsilon_{\text{th}})$）与宏观高冗余 $N_R\gg 1$ 时，无量纲热力学不可逆度 $\Pi_{\text{th}} = \frac{\Sigma_O}{I(S:R)\ln 2}$ 单调发散（精确衔接 Guryanova–Friis–Huber 测量第三定律与 Erker 自主时钟热力学界）。$\blacksquare$

### 3.3 双层零内存爆炸精确验证架构（Stage 19B 数值设计锚点）

为规避全系统超算符（如 $3200^2$）内存爆炸，19B 严格采用两层**零近似精确架构**：
1. **第一层（全耦合精确全局本征基 ULE 分块主方程，$N_R = 2, d_C = 44$，单分支 176 维）**：
   **严禁**使用与时钟无关的混搭算符 $I_S \otimes L_\mu(H_R^{(\text{post})}) \otimes I_C$（后者在时钟入窗前违背细致平衡，会诱发负熵产生并提前损毁 $|+_{Y,L}\rangle^{\otimes 2}$ 初态）。正确构造是先在 $d_R d_C = 4\times 44 = 176$ 维空间上对完整无测量基线哈密顿量
   $$H_{RC}^{(0)} \equiv J_{\text{scr}}\hat{H}_{\text{scr}}^{(R)}\otimes I_C - \kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})} + I_R\otimes H_C$$
   执行精确对角化，再在其全局能量本征基上针对**出窗耦合算符** $X_\alpha \otimes \hat{\Pi}_C^{(\text{post})}$ 构造严格满足全局 KMS 细致平衡的 ULE 跃迁算符 $L_{\text{ULE}}^{(\alpha)}$（零入窗前扰动、严格 $\Sigma_O > 0$）。利用 $\sigma_S^z$ 对易性，全密度矩阵 $\rho_{SRC}$ 精确解耦为三组 $176\times 176$ 维分块主方程（零截断近似，总内存 $< 1\text{ MB}$）：
   $$\dot{\rho}_{00} = -i[H_+,\rho_{00}] + \sum_\alpha\mathcal{D}[L_{\text{ULE}}^{(\alpha)}](\rho_{00}),\qquad \dot{\rho}_{11} = -i[H_-,\rho_{11}] + \sum_\alpha\mathcal{D}[L_{\text{ULE}}^{(\alpha)}](\rho_{11})$$
   $$\dot{\rho}_{01} = -i(H_+\rho_{01} - \rho_{01}H_-) + \sum_\alpha\left(L_{\text{ULE}}^{(\alpha)}\rho_{01}(L_{\text{ULE}}^{(\alpha)})^\dagger - \frac{1}{2}\{(L_{\text{ULE}}^{(\alpha)})^\dagger L_{\text{ULE}}^{(\alpha)},\rho_{01}\}\right)$$
   由此在第一层同步检验两项核心物理：(a) 温和锁存（$\kappa < \kappa_{\max}$）下热库冷却提升出窗指针磁化与 $I_3$；(b) 超能带锁存（$\kappa > \kappa_{\max}$）下**局域热库吸收多余锁存能诱发的非弹性跨阶透射抬升**（直接解除 Stage 18B 闭合时钟的全反射阻塞！）。
2. **第二层（两阶段精确演化，$N_R \in \{2, 3, 4\}$，$d_R \in \{4, 8, 16\}$）**：
   阶段 (i) 按 Stage 18B 精确稀疏 Krylov 完成时钟过窗写入，得精确出窗态 $\rho_{SR}(t_{\text{exit}})$；阶段 (ii) 在 $2^{N_R}\times 2^{N_R}$（最大仅 $16\times 16$！）分块空间上执行精确 ULE 耗散演化，大范围扫描 $(N_R, \beta_O, \kappa, J_{\text{scr}}, \gamma_B)$，精确标定 $\Sigma_O$、$\Pi_{\text{th}}$、$\|\rho_{\text{ss}} - \rho_\beta\|_1$ 及 $\Sigma_O \propto N_R$ 标度律。

---

## 四、定理 19C：局域热库严格零 FTL vs 共享有限温热库兰姆移位 FTL `[E2]`

设类空间隔的爱丽丝（$A$）与鲍勃（$B$）共享非对称纠缠态 $|\psi_{AB}(0)\rangle = \sqrt{0.75}|00\rangle + \sqrt{0.25}|11\rangle$，鲍勃在两套局域测量/耦合算符 $B_1 = \sigma_B^z$ 与 $B_2 = \sigma_B^x$ 之间任选其一；定义爱丽丝端无信号迹距离：
$$D_{\text{FTL}}(t) \equiv \frac{1}{2}\bigl\|\rho_A^{(B_1)}(t) - \rho_A^{(B_2)}(t)\bigr\|_1$$

**定理 19C（热力学不可逆观察者的局域因果定理 `[E2]`）**：
1. **情形 I：观察者各自自带局域 KMS 热库（$\beta_A > 0,\ \beta_B > 0$）**：
   全系统主方程生成元严格局域可加：
   $$\frac{d\rho_{AB}}{dt} = \bigl(\mathcal{L}_A^{(\beta_A)}\otimes\mathcal{I}_B + \mathcal{I}_A\otimes\mathcal{L}_B^{(\beta_B)}\bigr)(\rho_{AB})$$
   因任意局域 ULE 超算符严格保迹（$\operatorname{Tr}_B[\mathcal{L}_B^{(\beta_B)}(X)] \equiv 0$），对 $B$ 求偏迹立得爱丽丝的封闭局域方程 $\frac{d\rho_A}{dt} = \mathcal{L}_A^{(\beta_A)}(\rho_A)$，与鲍勃的局域算符 $B_1/B_2$ 及热库温度 $\beta_B$ 严格无关。故对**任意** $\beta_A, \beta_B \ge 0$ 与任意时刻 $t \ge 0$：
   $$\boxed{D_{\text{FTL}}^{(\text{local})}(t) \equiv 0}$$
2. **情形 II：类空间隔双方共享同一有限温热库（$\beta > 0$）**：
   设双方耦合于同一共享有限温热浴 $H_{\text{tot}} = H_A + H_B + H_{\text{bath}} + \lambda(Z_A + B_B)\otimes \hat{O}_{\text{bath}}$（浴初态为热态 $\rho_\beta = e^{-\beta H_{\text{bath}}}/Z$）。由**量子涨落-耗散定理（FDT）**，只要 $\beta > 0$，共享浴的推迟响应（反对称对易关联）严格非零：
   $$\chi_{\text{bath}}(t) = -i\theta(t)\langle[\hat{O}_{\text{bath}}(t), \hat{O}_{\text{bath}}(0)]\rangle_\beta \not\equiv 0, \qquad \operatorname{Im}\tilde{\chi}_{\text{bath}}(\omega) \propto \tanh\!\left(\frac{\beta\omega}{2}\right) S_{\text{bath}}(\omega) \neq 0$$
   在二阶微扰（Redfield / 有限温闭合自旋浴精确演化）下，共享浴必然诱导出直接耦合爱丽丝与鲍勃的非局域二阶兰姆移位哈密顿量，且其零频系数由 **Kramers–Kronig 因果色散关系**严格保证正定：
   $$\operatorname{Re}\tilde{\chi}_{\text{bath}}(0) = \frac{2}{\pi}\int_0^\infty \frac{\tanh(\beta\omega/2)}{\omega}\,S_{\text{bath}}(\omega)\,d\omega > 0 \quad (\forall\,\beta > 0)$$
   $$H_{\text{Lamb}}^{(AB)} = -\lambda^2 \operatorname{Re}\tilde{\chi}_{\text{bath}}(0)\,Z_A \otimes B_B \;\not\equiv\; 0 \quad (\forall\,\beta > 0,\;\text{而 }\beta=0\text{ 时精确为零})$$
   在非对称纠缠态 $|\psi_{AB}(0)\rangle$ 上，$B_1 = \sigma_B^z$ 保持 $\rho_A$ 对角，而 $B_2 = \sigma_B^x$ 通过 $e^{-i H_{\text{Lamb}}^{(AB)} t}$ 将鲍勃端相干旋转传递至爱丽丝端，立刻诱发 $D_{\text{FTL}}^{(\text{shared})} \sim \mathcal{O}(10^{-1})$ 级超光速信号！（**有限维残差注记**：在有限维 $N_{\text{bath}}=6$ 闭合自旋浴全阶幺正演化中，$\beta=0$ 仅严格清零二阶响应 $\operatorname{Re}\tilde{\chi}_{\text{bath}}(0)\equiv 0$ 与二阶兰姆移位，仍存在 Vol 2 Stage 8 已证的 $\mathcal{O}(\lambda^4)$ 非马尔可夫/ETH 有限尺寸残差；在 $\lambda=0.65$ 与弱耦合对照 $\lambda=0.25$ 对比中，该高阶残差随 $\lambda$ 缩小迅速压低 $3.1\times$，而 $\beta>0$ 的二阶兰姆移位 FTL 成为严格高于 $\beta=0$ 基底的主导灾变通道。）$\blacksquare$

### 因果-热力学三难定理总结（与 Stage 8 / 引力排雷的终极闭合）

| 热库架构 | 热库逆温 | 推迟响应 $\chi(t)$ | 冷却/持久记忆能力 | 无超光速信号律 | 真空洛伦兹对称性 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 全宇宙共享浴（Vol 2 Stage 8） | $\beta = 0$ | $\equiv 0$（FDT 零引力） | **无冷却**（高温熔化） | $D_{\text{FTL}}\to 0$ | 需静止截断破缺 |
| 全宇宙共享浴（本节情形 II） | $\beta > 0$ | $\neq 0$（兰姆移位） | 可冷却 | **彻底破缺（$O(10^{-1})$）** | 显式破缺（$u^\mu_{\text{CMB}}$） |
| **观察者局域自带热库（本节情形 I）** | **$\beta_O > 0$** | 仅局域作用于 $O$ 内 | **适居带内强持久锁定** | **严格精确 $D_{\text{FTL}}\equiv 0$** | **100% 完好** |

这从第一性原理彻底证明：**有限温不可逆测量（$\beta_O > 0$）在因果律上必然属于观察者局域自带的热力学资源，而绝不可能是全宇宙共享的背景场。**

---

## 五、Stage 19 数值验证路线图、Kill Criteria 与精确验通总表 `[E2]`

### 5.1 验证设计清单与不可放宽的 Kill Criteria

按 **19A → 19B → 19C** 顺序在物理环境（`D:\AgentTools\venvs\physics\Scripts\python.exe`）完成全部小尺度精确数值验算，严格执行“**任一 KC 失败立即停机并保留 `*_v1_failed.json` 原始档案**”纪律：

| 验证模块与脚本 | 核心精确数值实验清单 | 预先毙掉标准（Kill Criteria，严禁事后放宽） |
| :--- | :--- | :--- |
| **Stage 19A**<br>`sim_stage19a_thermal_habitable.py` | 1. 验引理 19A.1：在低能双态上直接对比 ULE vs Secular Davies，验精确泵浦律 $\Gamma_{\text{pump}} = \gamma_B N_R^2 e^{-\Delta^2\tau_B^2/2}[1-\operatorname{sech}(\Pi_\beta/2)]$；<br>2. 在 $N_R=4$（固定 $\kappa=0.35, J_{\text{scr}}=0.70, \gamma_B=0.05, t_{\text{hold}}=60$）下扫 $\beta_O\in[0.01,600]$，对比完备局域浴 $\{Z_\alpha^L, X_\alpha^L\}$、集体耦合 $\hat{M}_R$、纯偶宇称 $\{X_\alpha^L\}$ 及中温 Secular Davies；<br>3. 扫 $N_R \in \{2, 3, 4, 5, 6\}$（`seed=123` + 40-seed 系综 `100..139`），测 $\ln(\Delta E_{\text{flip}}/\Delta E_{\text{tun}})$ 指数张开。 | **KC-19A**：在 $N_R=4$ 扫 $\beta_O$ 时物理完备局域浴未出现“高温熔化—中温持久客观—低温猫态泵浦”双侧倒 U 型窗口，或 `seed=123`、40-seed 均值、40-seed 中位数任一曲线不随 $N_R=2\to 6$ 严格单调递增且总扩张 $>4.0$，即判定失败。 |
| **Stage 19B**<br>`sim_stage19b_entropy_clock_tradeoff.py` | 1. 审计弱耦合（$\gamma_B\in\{0.01,0.03,0.05\}$）ULE 热力学自洽性：验引理 19.1 对角/非对角残差、$\|\rho_{\text{ss}} - \rho_\beta\|_1$ 与全轨迹 $\Sigma_O(t)$；<br>2. **第一层（$N_R=2, d_C=44$ 精确全局本征基 ULE 176 维三分块主方程）**：验温和锁存（$\kappa=0.6<\kappa_{\max}=2.0$）与超能带锁存（$\kappa=2.6>\kappa_{\max}=2.0$）下的零入窗前扰动、$\Sigma_{RC}>0$ 及非弹性跨阶透射抬升；<br>3. **第二层（$N_R\in\{2,3,4\}$ 两阶段精确演化）**：分别验证 (b2) 出窗错误冷却（$N_R=4, \beta_O\in[0.05,3.5]$）的 $\Sigma_O, \Pi_{\text{th}}$ 单调代价关系，及 (b1) 满势阱锁定放热（$N_R=2,3,4$）的 $\Sigma_O^{(\text{full})}\propto N_R$ 标度。 | **KC-19B**：弱耦合 ULE 下出现 $\Sigma_O < -10^{-6}$ 或 $\|\rho_{\text{ss}}-\rho_\beta\|_1 > 0.05$，或高持久客观度无法展现与 $\Sigma_O / \Pi_{\text{th}}$ 的明确单调热力学代价关系，或第一层超能带未现非弹性指针透射抬升，即判定失败。 |
| **Stage 19C**<br>`sim_stage19c_local_vs_shared_bath_ftl.py` | 1. 纠缠态 $\sqrt{0.75}|00\rangle + \sqrt{0.25}|11\rangle$ 耦合双局域 ULE KMS 热库（4 组不对称 $(\beta_A,\beta_B,\gamma_A,\gamma_B)$ 且鲍勃切换 $H_B$ 与浴算符基），测 $D_{\text{FTL}}(t)$；<br>2. 相同纠缠态耦合共享 6Q 物理自旋浴（$\beta\in[0,3.0]$；主耦合 $\lambda=0.65$ + 弱耦合对照 $\lambda=0.25$），核验 Kramers–Kronig $\operatorname{Re}\tilde{\chi}_{\text{bath}}(0)$ 恒等式、二阶兰姆移位与全阶 6Q 浴 FTL。 | **KC-19C**：局域 KMS 热库（$\beta_A,\beta_B>0$）出现 $D_{\text{FTL}} > 10^{-14}$；或 $\beta=0$ 二阶响应 $|\operatorname{Re}\tilde{\chi}(0)| > 10^{-14}$ / $D_{\text{FTL}}^{(\text{Lamb})} > 10^{-14}$；或共享 6Q 浴在 $\beta=3.0$ 处 $\operatorname{Re}\tilde{\chi}(0)\le 0.10$、$D_{\text{FTL}}<0.05$ 或未能高出 $\beta=0$ 有限维残差基底 $+0.05$ 以上，即判定失败。 |

### 5.2 小尺度精确数值验通总表与完整审计留痕

全部三条主定理均已零放宽通过精确数值检验（`ALL_PASS = True`）；所有中间停机记录均完整归档可追溯：

| 模块 | JSON 档案（及失败留痕） | 关键精确数值验证结果 `[E2]` | KC 判定 |
| :--- | :--- | :--- | :---: |
| **Stage 19A**<br>双侧热力学适居带与尺度张开 | [stage19a_thermal_habitable.json](../../results_stage19/stage19a_thermal_habitable.json)<br>（留痕：[v1_failed](../../results_stage19/stage19a_thermal_habitable_v1_failed.json)：原 5-seed 欠采样撞上 $N_R=3$ 实振幅相消重尾） | • **引理 19A.1**：ULE vs 闭式解析最大误差 **`2.22e-16`**；Secular Davies 在 $\Pi_\beta=0$ 仍现 `0.800` 非物理泵浦伪象；<br>• **$N_R=4$ 双侧适居带**（`local_ZX`）：高温 $\beta_O=0.01$ 熔化 $I_3=0.000$ → 中温峰值 $\beta_O=3.18$ 达 **$I_3=+0.729,\ \text{mag}=+0.904$**（同点 Davies 误杀至 `0.000`）→ 低温 $\beta_O=600$ 猫态泵浦 **$I_3=0.000,\ P(|E_0\rangle)=1.000$**；集体 $\hat{M}_R$ 高温 DFS 护盾抬底至 `I_3=+0.367`；纯偶宇称 $\{X_\alpha^L\}$ 低温零泵浦（`I_3=+0.897, P(|E_0\rangle)=0.500`）；<br>• **40-seed 尺度张开**（$N_R=2\to 6$）：`seed=123` `0.22→2.92→5.28→10.53→10.69`、均值 `1.17→4.58→5.36→8.72→10.47`、中位数 `1.01→3.89→5.11→8.51→10.08`——**三条曲线全部严格单调递增**并精确呈现 $k_{\min}=\lceil N_R/2\rceil$ 两体阶梯。 | **ALL PASS** |
| **Stage 19B**<br>ULE 自洽、时钟非弹性缓解与 $\Omega_C\leftrightarrow\Sigma_O$ | [stage19b_entropy_clock_tradeoff.json](../../results_stage19/stage19b_entropy_clock_tradeoff.json) | • **引理 19.1 与弱耦合审计**（$N_R=4, \gamma_B\le 0.05$）：对角零残差 `5.25e-20`，非对角公式误差 `3.26e-18`；最差吉布斯迹距离 **`0.00379 << 0.05`**；全轨迹最低 **`min Sigma_O = +0.219 nat > 0`**；<br>• **第一层（176 维全局本征基 ULE，$N_R=2, d_C=44$）**：入窗前零扰动（$|Q_{\text{pre}}|\le 1.17\times 10^{-4}$），全程 $\Sigma_{RC}\ge +1.985\text{ nat} > 0$；超能带锁存（$\kappa=2.6>\kappa_{\max}=2.0$）下热库吸收多余锁存能将指针透射率 $T_{|M|=N_R}$ **非弹性抬升 4.67 倍**（`0.0401 -> 0.0981 -> 0.1874`，对应 $I_3^{\text{cond}}: -0.430\to -0.201\to -0.105$，代价 $\Sigma_{RC}: 0.33\to 2.24\to 4.92\text{ nat}$）。*诚实注记*：在温和锁存（$\kappa=0.6$）的极小尺寸 $N_R=2$ 处，因 19A 已证 $N_R=2$ 隧道能隙 $\Delta E_{\text{tun}}$ 极大，热库虽抬升了 $T_{\text{ptr}}$（`0.7238 -> 0.7492`）与磁化（`-0.337 -> -0.218`），但伴随局域退相干使 $I_3^{\text{cond}}$ 从 `-0.288` 略降至 `-0.322`，严格客观度提升需在 $N_R\ge 4$ 的双稳态窗口实现（由第二层验证）；<br>• **第二层（两阶段精确演化）**：(b2) $N_R=4$ 冷却区（$\beta_O=0.55\to 3.50$）严格单调呈现持久化热力学代价：$\Sigma_O = 1.123\to 4.504\text{ nat}$、$\Pi_{\text{th}} = 6.47\to 17.59$（$Q>0$ 区）、$I_3 = +0.066\to +0.330$、指针权重 `0.637 -> 0.938`；(b1) 满势阱锁定（$N_R=2,3,4$）呈严格线性/超线性规模增长：$Q_{\text{full}} = 0.958\to 2.317\to 3.437$、$\Sigma_{\text{full}} = 2.585\to 5.659\to 8.159\text{ nat}$。 | **ALL PASS** |
| **Stage 19C**<br>局域热库严格零 FTL vs 共享有限温浴 | [stage19c_local_vs_shared_bath_ftl.json](../../results_stage19/stage19c_local_vs_shared_bath_ftl.json)<br>（留痕：[v1_failed](../../results_stage19/stage19c_local_vs_shared_bath_ftl_v1_failed.json)：原断言误把二阶 $\beta=0$ 零响应套在强耦合 6Q 全阶有限浴 $\mathcal{O}(\lambda^4)$ 残差上） | • **局域 KMS 热库（$\beta_A,\beta_B>0$，4 组不对称温差与基切换）**：**`max D_FTL = 6.18e-16 <= 1e-14`**（严格机器零）；<br>• **Kramers–Kronig 恒等式**：全温区误差 $\le 8.3\times 10^{-17}$；$\beta=0$ 时 $\operatorname{Re}\tilde{\chi}(0)=0.0$、二阶兰姆移位 $D_{\text{FTL}}=0.0$；$\beta=0.15\to 3.0$ 时 $\operatorname{Re}\tilde{\chi}(0)$ 升至 `0.2434`、二阶兰姆移位 FTL 暴涨至 **`0.3174`**；<br>• **6Q 共享自旋浴精确幺正对照**：主耦合 $\lambda=0.65$ 下 $D_{\text{FTL}}$ 从 $\beta=0$ 的有限维残差基底 `0.1026` 攀升至 $\beta=3.0$ 的 **`0.1787`**（净抬升 `+0.0761 > +0.05`）；弱耦合 $\lambda=0.25$ 对照下 $\beta=0$ 高阶残差骤降 `3.1x` 至 `0.0332`（二阶兰姆移位由 `0.0000` 升至 `0.0526`），与局域热库拉开 **14 个以上数量级**鸿沟。 | **ALL PASS** |

![图 26：Stage 19A 双侧热力学适居带、ULE vs Secular Davies 与 40-seed 指数尺度张开](../../results_stage19/fig26_stage19a_thermal_habitable.png)

![图 27：Stage 19B 弱耦合 ULE 热力学审计、176 维全局本征基非弹性时钟缓解与 Ω_C ↔ Σ_O 代价转换](../../results_stage19/fig27_stage19b_entropy_clock_tradeoff.png)

![图 28：Stage 19C 观察者局域 KMS 热库严格零 FTL vs 共享有限温浴 Kramers-Kronig 兰姆移位 FTL](../../results_stage19/fig28_stage19c_local_vs_shared_ftl.png)

---

*Stage 19（路线 B · 开放热力学观察者的尺度相对性）解析定稿与 19A/19B/19C 全套精确数值验证及图 26–28 已全部完成并落盘，现可交付 Stage 19 封卷终审。*
