# 观察者的尺度相对性：守恒荷 WAY–DFS 客观性与有限带宽自主时钟反作用理论草稿（Stage 18 理论骨架）

> **文档路径**：`d:\AgentTools\personal-regime-sim\quantum-observer-phase-sim\papers\scale_relativity\stage18_observer_scale_relativity_theory_draft.md`  
> **研究阶段定位**：新阶段基础理论（Phase II · Stage 18 解析定稿与小尺度精确数值验通版），完全独立于前期 Stage 1–17 归档卷册 [`../consolidated/README_CONSOLIDATED.md`](../consolidated/README_CONSOLIDATED.md)。  
> **证据等级纪律**：本稿严格遵循 **`[E2]`（精确数学定理与可解析检验推论）** 与 **`[E4]`（物理公设/本体论外推）** 的硬区隔；文中所有核心定理均为不引入任何新增基本场的标准量子力学与开放系统精确推论（`[E2]`），仅在单次测量本体论（And-to-Or）处显式隔离 `[E4]` 分叉。

---

## 零、前置冷底座与四条不可逾越的红线契约

本理论骨架建立在前期 R1–R2 审计后的坚固底座之上（参见 [`vol1`](../consolidated/vol1_empirical_audits_and_collapse_bounds.md)、[`vol2`](../consolidated/vol2_clock_emergence_born_rule_and_signal_locality.md)、[`vol3`](../consolidated/vol3_effective_field_theory_gravity_and_experiments.md) 与 [`REDTEAM_GRAVITY_POSTMORTEM.md`](../consolidated/REDTEAM_GRAVITY_POSTMORTEM.md)），并硬性锁定以下四条不可逾越的红线：

1. **FDT 禁行红线**：$\beta=0$ 无限温对称退相干浴的推迟响应函数 $\chi_C(t) \equiv 0$，从第一性原理上不可能介导保守牛顿引力势；本文**彻底剥离引力统一宣称**，文中所有时钟减速/延迟均为局域相互作用与能量守恒诱发的动力学反作用，不涉及引力势诱导。
2. **绝对尺度红线**：彻底放弃任何写死的绝对背景长度/质量/坍缩率（如已被 Eöt-Wash 2007+2020 `[E1]` 以 `31.5σ` 排除单尺度绑定的 $r_\Lambda = 85.56\,\mu\text{m}$、以及被 XENONnT 与 Vinante 2020 `[E1]` 强力夹击的 CSL/DP 绝对速率）；全理论所有相变边界均由观察者 $O$ 与系统 $S$ 之间的**无量纲相对资源比**决定。
3. **相对论截断红线**：绝不在时空真空中引入静止系正定紫外截断 $e^{-\omega^2\tau^2-\mathbf{k}^2 r^2}$ 或宇宙优先参考系 $u^\mu_{\text{CMB}}$；一切有限能带宽度 $\Omega_C$ 与守恒荷展宽 $\Delta L_F$ 均属于具体物理观察者 $O$ 自身固有系中的局域内部资源，真空洛伦兹不变性保持 100% 完好。
4. **反特设红线**：彻底删除旧版分段硬开关（如 $\eta = N_E/N_S \le 1 \Rightarrow \gamma=0$）与任何未经推导的硬编码量级；“微观测微观保相干、宏观测微观出经典、孤立态零自发加热、测量过程零外源加热”全部作为同一平滑、线性、无信号律动力学方程的自然定理出现。

---

## 一、问题意识、现有框架缺口与量纲锁定引理

### 1.1 现有五大主流框架的精确边界与真正未解的数学缺口

现代物理在“观察者”上存在对称的双重理想化：量子力学将测量仪器理想化为自由度无穷大的经典外挂，广义相对论将时钟理想化为带宽无穷高、反作用趋零的极限探针。现有基础理论已分别攻克了部分侧面，但沿三条互不相交的轴线彼此割裂：

| 主流框架 | 已严格证明到的位置 | 尚未打通的结构性缺口 |
| :--- | :--- | :--- |
| **量子参考系 (QRF)** | 群平均/规范约束下消除外部参考系；证明叠加/纠缠具有参考系相对性；有限维 QRF 下相对可观测量退化为近似 POVM 并给出保真度界。 | 高度运动学化与纯可逆；未将**多副本客观广播（QD）与内部混沌置乱（无主事实）的动力学相变**以及**测量反作用摧毁参考系自身**纳入同一模型。 |
| **Page–Wootters (PW) 关系时间** | 从约束 $\hat{H}_{\text{tot}}|\Psi\rangle=0$ 导出条件演化；证明 PW、去参数化与关系海森堡绘景等价；给出相互作用时钟间的微扰修正。 | 多停留在少自由度系统 $S$ 的相干微扰误差（$\propto \Delta E_S/\Omega_C$），未刻画同一观察者兼任“有限时钟 + 多体记录仪”时的双边崩溃相变。 |
| **Salecker–Wigner (SW) 时钟与 WAY 定理** | SW 给出波包不扩散的最小质量界；WAY/Ozawa 定理证明加性守恒量下的测量误差下界由相对方差比决定；Woods 等构造有限维自主时钟并界定幺正门保真度。 | WAY 仅约束单次测量误差与反作用，未对接**多观察者客观冗余度 $R_\delta$ 与守恒律下的宏观放大禁行**；自主时钟未耦合含内部置乱与稳定势的多体记录仪。 |
| **量子达尔文主义 (QD) 与谱广播结构 (SBS)** | 建立经典客观性的信息论判据（$R_\delta\ge 2, I_3>0$）与态结构判据（SBS），并在无内部耦合环境下证明泛在性。 | 默认外部理想时间 $t$ 与 $S\|E$ 切口先验给定；且 [`vol1`](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) Model B 已证，有限尺寸内部混沌会使客观相急剧萎缩并涌现大片“无主事实”置乱黑洞。 |
| **热力学时钟界 (TUR / QSL) 与测量第三定律** | 证明自主时钟精度受单滴答熵产生限制（Erker 2017）；证明理想投影测量需要发散的热力学/维度资源（Guryanova–Friis–Huber 2020）。 | 多为单点界限定理，缺乏在闭/开放耦合多体动力学中连接“可逆维格纳相—客观适居带—置乱黑洞—时钟停摆相”的统一相图。 |

**真正未解的核心数学空白**：尚无一套不含任何绝对尺度常数的统一最小动力学模型，能够将前期工作中彼此分离的两大硬核发现——[`vol1`](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) 的**有限多体客观相撕裂、集体 DFS 护盾与无主事实置乱黑洞**，以及 [`vol2`](../consolidated/vol2_clock_emergence_born_rule_and_signal_locality.md) Stage 7 的**有限带宽时钟反作用饱和**——从同一组无量纲相对资源比中联立导出。

### 1.2 量纲锁定引理与三条候选路线的收敛裁决

**引理 1.1（量纲锁定引理 `[E2]`）**：*设系统 $S$ 与物理观察者 $O$ 的闭合动力学不包含任何绝对长度、质量、时间或坍缩率常数，全部维度参数仅由 $S$ 与 $O$ 自身相互作用的能标集 $\{\omega_S, g, J_{\text{scr}}, \kappa, \Omega_C\}$（取 $\hbar=1$）与有限希尔伯特维度 $\{d_S, d_F, d_R, d_C\}$ 给出。由 Buckingham $\Pi$ 定理，任何无量纲信息论与力学序参量（$V, S_{\text{LF}}^{\max}, R_\delta, I_3, T, \varepsilon^2$）必然仅是无量纲相对资源比向量 $\boldsymbol{\Pi} = (\eta_{\text{QRF}}, \Pi_\omega, \Pi_{\text{br}}, \Pi_{\text{scr}}, \Pi_\kappa, \Pi_S, W, \sigma_C)$ 的函数；任何涌现有效速率 $\Gamma$ 必然锁死为 $\Gamma = \omega_{\text{dyn}}\cdot\mathcal{F}(\boldsymbol{\Pi})$。*

据此比较三条公理化候选路线：
- **路线 A（双角色有限观察者的纯幺正相对资源路线，本文选定主干 `[E2]`）**：零新增基本场，将观察者显式拆解为“参考系/自主时钟 + 多体记录仪”，严格满足三极限（资源比 $\to\infty$ 还原理想投影统计与无反作用时钟；资源比 $\sim 1$ 自然产出对称纠缠、无主事实置乱与时钟停摆；局域幺正演化严格满足 $D_{\text{FTL}}\equiv 0$ 且无优先系）。
- **路线 B（自主热力学观察者路线，预留 Stage 19 扩展接口）**：通过局域自带热库（逆温 $\beta_O$，严禁类空间隔共享浴以规避兰姆移位 FTL）引入熵产生比 $\Pi_{\text{th}} = \Sigma_O/(k_B I(S:O))$ 与介观隧道比 $\Pi_\beta = \beta_O\Delta E_{\text{tun}}$，用于研究出窗稳定势能量向局域热库的不可逆耗散。
- **路线 C（无绝对尺度的基本客观缩并假说，严格隔离为 `[E4]`）**：受三重定理夹击——(i) 态依赖相对比 $\mathcal{F}(\rho)$ 必触发 Gisin 非线性超光速（[`vol2`](../consolidated/vol2_clock_emergence_born_rule_and_signal_locality.md) Stage 8 已压死 $\epsilon_{\text{NL}}\le 10^{-2}$）；(ii) 能量基线性 $\mathcal{D}[H]$ 无法打破简并指针态（[`vol1`](../consolidated/vol1_empirical_audits_and_collapse_bounds.md) Stage 5 C1 失败）且被光晶格原子钟 $Q\sim 10^{18}$ 压死；(iii) 唯一不违背无信号律与实验红线的形式，退化为在路线 A/B 线性有效主方程之上额外附加本体论单轨迹厄米 Ito QSD（路径 A `[E4]`）与纯幺正关系分支（路径 B `[E4]`）的解释分叉。

为确保代数严密、彻底杜绝不对易算符混写，下文将 Stage 18 拆分为两条可独立解析求解的姊妹定理（**定理 18A** 与 **定理 18B**），再在 **命题 18C** 完成三体全耦合统一。

---

## 二、定理 18A：守恒荷 WAY–DFS 平滑过渡与单量子无放大定理 `[E2]`

### 2.1 引理 18A.1：纯二体守恒交换的单量子无放大禁行

在构造守恒律下的测量动力学之前，先证明为何最直观的纯二体 $SU(2)$ 集体交换哈密顿量**不足以**涌现经典客观性。

**引理 18A.1（单量子无放大禁行 `[E2]`）**：*设单比特系统 $S$（自旋算符 $\hat{\mathbf{s}}_S = \frac{1}{2}\boldsymbol{\sigma}_S$）与 $N_O$ 比特观察者 $O$（总集体自旋 $\hat{\mathbf{J}}_O = \frac{1}{2}\sum_{k=1}^{N_O}\boldsymbol{\sigma}_k$）按严格 $SU(2)$ 守恒的纯集体交换哈密顿量 $H = g\,\hat{\mathbf{s}}_S \cdot \hat{\mathbf{J}}_O$ 演化，且 $O$ 初始化于沿方向 $\mathbf{n}$ 的自旋相干态 $|\phi_O(0)\rangle = |\mathbf{n}\rangle^{\otimes N_O} \equiv |J_O, +J_O\rangle_{\mathbf{n}}$（$J_O = N_O/2$）。则对任意演化时刻 $t$，分支 $|+_{\mathbf{n}}\rangle_S$ 与 $|-_{\mathbf{n}}\rangle_S$ 在任意单碎片比特 $k\in O$ 上诱导的约化密度矩阵迹距离严格满足*
$$D\bigl(\rho_{O_k}^{(+)}(t),\,\rho_{O_k}^{(-)}(t)\bigr) \le \frac{1}{N_O}, \qquad I(S:O_1) = \mathcal{O}\!\left(\frac{\ln N_O}{N_O}\right) \xrightarrow{\;N_O\to\infty\;} 0$$
*因此，纯二体守恒交换永远无法形成宏观量子达尔文客观平台（$R_\delta = 0$）。*

**证明**：利用 $\hat{\mathbf{s}}_S\cdot\hat{\mathbf{J}}_O = \frac{1}{2}\bigl(\hat{\mathbf{J}}_{\text{tot}}^2 - \frac{3}{4} - \hat{\mathbf{J}}_O^2\bigr)$。沿 $\mathbf{n}$ 轴量化：
1. 分支 $|+_{\mathbf{n}}\rangle_S |J_O, +J_O\rangle_{\mathbf{n}}$ 是总自旋 $J_{\text{tot}} = J_O + \frac{1}{2}$ 的精确本征态（本征值 $+\frac{g N_O}{4}$），演化仅附全局相位，任意时刻 $\rho_{O_k}^{(+)}(t) \equiv |+_{\mathbf{n}}\rangle\langle +_{\mathbf{n}}|$。
2. 分支 $|-_{\mathbf{n}}\rangle_S |J_O, +J_O\rangle_{\mathbf{n}}$ 的总磁量子数为 $M_{\text{tot}} = J_O - \frac{1}{2}$，仅由两个总自旋本征态张成：
   $$\bigl|J_O+\tfrac{1}{2},\,J_O-\tfrac{1}{2}\bigr\rangle = \frac{1}{\sqrt{N_O+1}}|-_{\mathbf{n}}\rangle|J_O,J_O\rangle + \sqrt{\frac{N_O}{N_O+1}}|+_{\mathbf{n}}\rangle|J_O,J_O-1\rangle \quad \left(E_+ = +\frac{g N_O}{4}\right)$$
   $$\bigl|J_O-\tfrac{1}{2},\,J_O-\tfrac{1}{2}\bigr\rangle = \sqrt{\frac{N_O}{N_O+1}}|-_{\mathbf{n}}\rangle|J_O,J_O\rangle - \frac{1}{\sqrt{N_O+1}}|+_{\mathbf{n}}\rangle|J_O,J_O-1\rangle \quad \left(E_- = -\frac{g(N_O+2)}{4}\right)$$
   故任意时刻 $t$，观察者 $O$ 的状态完全被困在二维子空间 $\text{span}\{|J_O, J_O\rangle,\ |J_O, J_O-1\rangle\}$ 内，其中单激发迪克态 $|J_O, J_O-1\rangle = \frac{1}{\sqrt{N_O}}\sum_{k=1}^{N_O}|-_{\mathbf{n}}\rangle_k\bigotimes_{j\neq k}|+_{\mathbf{n}}\rangle_j$。
3. 对除第 $k$ 颗自旋外的所有自由度求迹，得 $\rho_{O_k}^{(-)}(t) = \bigl(1 - \frac{p_1(t)}{N_O}\bigr)|+_{\mathbf{n}}\rangle\langle +_{\mathbf{n}}| + \frac{p_1(t)}{N_O}|-_{\mathbf{n}}\rangle\langle -_{\mathbf{n}}|$，其中 $0 \le p_1(t) = \frac{4N_O}{(N_O+1)^2}\sin^2\bigl(\frac{g(N_O+1)t}{4}\bigr) \le 1$。由此立得 $D(\rho_{O_k}^{(+)}, \rho_{O_k}^{(-)}) = \frac{p_1(t)}{N_O} \le \frac{1}{N_O}$，由 Fannes–Audenaert 连续性界即得 $I(S:O_1) = \mathcal{O}(\frac{\ln N_O}{N_O}) \to 0$。$\blacksquare$

**物理启示**：若要同时满足 **(i) 全局加性守恒律下的 WAY 非对易测量** 与 **(ii) 宏观多副本广播（$R_\delta \ge 2$）**，记录仪 $R$ 的宏观放大过程必须在**守恒荷中性扇区（零净荷代价）**内进行——而这正是集体退相干免除子空间（DFS）的精确物理起源。

---

### 2.2 引理 18A.2：$2N_R$ 逻辑 DFS 编码与三算符精确剥离

考虑总系统 $\mathcal{H}_S \otimes \mathcal{H}_F \otimes \mathcal{H}_R$，共享全局加性 $U(1)$ 守恒荷（亦即共振自由哈密顿量）：
$$H_0 = \omega_0 \hat{L}_{\text{tot}}, \qquad \hat{L}_{\text{tot}} = \hat{L}_S + \hat{L}_F + \hat{L}_R$$
其中：
- **被测系统 $S$（$N_S \in \{1,2\}$ 比特）**：$\hat{L}_S = \frac{1}{2}\sum_{a=1}^{N_S}\sigma_a^z$（约定 $\sigma^z|0\rangle = +|0\rangle,\ \sigma^z|1\rangle = -|1\rangle,\ \sigma^+|1\rangle=|0\rangle,\ \sigma^-|0\rangle=|1\rangle$）；
- **观察者参考系 $F$（$N_F$ 比特对称迪克扇区 $J_F = N_F/2$，维数 $d_F = N_F + 1$）**：$\hat{L}_F = \hat{J}_F^z = \sum_{m=-J_F}^{J_F} m\,|J_F,m\rangle\langle J_F,m|$；
- **观察者记录仪 $R$（选定 $2N_R$ 物理自旋 $\to N_R$ 个 $L_\alpha=0$ 逻辑 DFS 比特对）**：
  每对物理自旋 $(2\alpha-1, 2\alpha)$（$\alpha = 1,\dots,N_R$）张成 $L_\alpha = 0$ 的二维逻辑 DFS 子空间 $\mathcal{H}_\alpha^{(\text{DFS})} = \text{span}\{|0_\alpha\rangle_L \equiv |01\rangle,\ |1_\alpha\rangle_L \equiv |10\rangle\}$（$N_R$ 对的逻辑子空间总维数仍仅为 $2^{N_R}$）。定义逻辑泡利算符：
  $$\hat{Z}_\alpha^L \equiv \frac{1}{2}\bigl(\sigma_{2\alpha-1}^z - \sigma_{2\alpha}^z\bigr), \qquad \hat{X}_\alpha^L \equiv \sigma_{2\alpha-1}^+\sigma_{2\alpha}^- + \sigma_{2\alpha-1}^-\sigma_{2\alpha}^+, \qquad \hat{Y}_\alpha^L \equiv -i\bigl(\sigma_{2\alpha-1}^+\sigma_{2\alpha}^- - \sigma_{2\alpha-1}^-\sigma_{2\alpha}^+\bigr)$$

**引理 18A.2（逻辑 DFS 精确代数与写入/保护分离 `[E2]`）**：
1. **标准泡利代数与严格 $U(1)$ 守恒**：在 $\mathcal{H}_\alpha^{(\text{DFS})}$ 上，$\hat{Z}_\alpha^L|0_L\rangle = +|0_L\rangle,\ \hat{Z}_\alpha^L|1_L\rangle = -|1_L\rangle$，$\hat{X}_\alpha^L|0_L\rangle = |1_L\rangle,\ \hat{X}_\alpha^L|1_L\rangle = |0_L\rangle$，$\hat{Y}_\alpha^L|0_L\rangle = i|1_L\rangle,\ \hat{Y}_\alpha^L|1_L\rangle = -i|0_L\rangle$，满足 $[\hat{X}_\alpha^L,\hat{Y}_\alpha^L]=2i\hat{Z}_\alpha^L$；且全套逻辑算符与全局荷 $\hat{L}_R = \frac{1}{2}\sum_{k=1}^{2N_R}\sigma_k^z$ 严格对易：
   $$\bigl[\hat{X}_\alpha^L,\,\hat{L}_R\bigr] = \bigl[\hat{Y}_\alpha^L,\,\hat{L}_R\bigr] = \bigl[\hat{Z}_\alpha^L,\,\hat{L}_R\bigr] \equiv 0$$
2. **三类算符功能严格剥离**：
   - **写入生成元**：$\hat{G}_R \equiv \frac{1}{2}\sum_{\alpha=1}^{N_R} \hat{X}_\alpha^L$。当记录仪初始化于逻辑 $Y$-本征态 $|+_{Y,L}\rangle^{\otimes N_R}$（$|+_{Y,L}\rangle = \frac{|0_L\rangle+i|1_L\rangle}{\sqrt{2}}$），在精确作用量 $\theta = \pm\frac{\pi}{2}$ 下：
     $$e^{-i(\pm\frac{\pi}{2})\hat{G}_R}|+_{Y,L}\rangle^{\otimes N_R} = \bigotimes_{\alpha=1}^{N_R}\frac{1}{2}\bigl(\mathbb{I}\mp i\hat{X}_\alpha^L\bigr)\bigl(|0_L\rangle + i|1_L\rangle\bigr) = \begin{cases}|0_L\rangle^{\otimes N_R} = |\text{Néel}_+\rangle, & (+),\\[4pt] i^{N_R}|1_L\rangle^{\otimes N_R} = i^{N_R}|\text{Néel}_-\rangle, & (-).\end{cases}$$
     两宏观经典指针分支 $|\text{Néel}_\pm\rangle$ 逐碎片严格正交（$R_\delta = N_R$）且同处 $L_R = 0$ 简并扇区。
   - **指针序参量与出窗稳定势**：$\hat{M}_R \equiv \sum_{\alpha=1}^{N_R}\hat{Z}_\alpha^L$，稳定势 $H_{\text{stab}} = -\kappa\hat{M}_R^2$ 严格满足 $[H_{\text{stab}}, \hat{L}_R] \equiv 0$，将 $|\text{Néel}_\pm\rangle$ 锁定在能量极小值 $-\kappa N_R^2$。
   - **精确 DFS 噪声免疫 vs 写入转角扩散**：对任意全局 $U(1)$ 集体退相干 $\mathcal{D}[\hat{L}_R]$，因 $\hat{L}_R|_{\mathcal{H}_R^{(\text{DFS})}}\equiv 0$，故 $\mathcal{D}[\hat{L}_R](\rho_{\text{DFS}}) \equiv 0$ 精确免疫（对照：若改用 $N_R$ 单自旋方案 $\hat{G}_R=\hat{J}_R^z$ 写入 $|\pm_x\rangle^{\otimes N_R}$，则指针态会被 $\mathcal{D}[\hat{L}_R]$ 迅速退相干且无法引入 $U(1)$ 守恒的 $-\kappa(\hat{J}_R^x)^2$）。同时必须明确：有限 $\eta_{\text{QRF}}$ 的涨落沿**写入生成元 $\hat{G}_R$** 方向导致**写入转角扩散**，而非对写入态的保护；抗置乱保护来自 $L_R=0$ 扇区对称性与集体稳定势 $-\kappa\hat{M}_R^2$。$\blacksquare$

---

### 2.3 定理 18A：平滑 WAY–QRF 过渡、$N_S \in \{1,2\}$ 精确塌缩与零外源加热

构造两套严格厄米、严格守恒自由能 $H_0$ 的 18A 测量相互作用：
- **形式 I（归一化 Pegg–Barnett 相对算符，支持 $N_S \in \{1,2\}$ 多体猫基测量）**：
  $$H_{\text{int}}^{\text{18A,norm}} = g\,\hat{A}_S^{(\text{rel}, N_S)} \otimes \hat{G}_R, \qquad \hat{A}_S^{(\text{rel}, N_S)} \equiv \Bigl(\prod_{a=1}^{N_S}\sigma_a^+\Bigr)(\hat{E}_F^-)^{N_S} + \Bigl(\prod_{a=1}^{N_S}\sigma_a^-\Bigr)(\hat{E}_F^+)^{N_S}$$
  其中 $\hat{E}_F^+ \equiv \sum_{m=-J_F}^{J_F-1}|J_F,m+1\rangle\langle J_F,m|$，$\hat{E}_F^- \equiv (\hat{E}_F^+)^\dagger$。待测系统处于 $N_S$ 比特猫基子空间 $\mathcal{H}_S^{(\text{cat})} = \text{span}\{|0^{\otimes N_S}\rangle, |1^{\otimes N_S}\rangle\}$，有效荷展宽 $\Delta L_S = N_S/2$，相干本征态为 $|\text{GHZ}_\pm\rangle_S = \frac{|0^{\otimes N_S}\rangle \pm |1^{\otimes N_S}\rangle}{\sqrt{2}}$。
- **形式 II（未归一化局域可加集体交换，$N_S=1$ 无切分依赖检验）**：按 $\sigma^\pm = \frac{1}{2}(\sigma^x \pm i\sigma^y)$ 与 $\hat{J}_F^\pm = \hat{J}_F^x \pm i\hat{J}_F^y = \sum_{j=1}^{N_F}\sigma_j^\pm$，精确恒等式为
  $$H_{\text{int}}^{\text{18A,add}} = g\bigl(\sigma_S^+\hat{J}_F^- + \sigma_S^-\hat{J}_F^+\bigr)\otimes \hat{G}_R = g\bigl(\sigma_S^x\hat{J}_F^x + \sigma_S^y\hat{J}_F^y\bigr)\otimes \hat{G}_R$$
  方程中完全不出现 $N_F$ 计数或归一化因子。

**定理 18A（WAY–QRF 平滑过渡与尺度不变性定理 `[E2]`）**：*定义无量纲 WAY–QRF 相对资源比为*
$$\eta_{\text{QRF}} \equiv \frac{\Delta L_F}{\Delta L_S} = \frac{2\Delta L_F}{N_S}$$
*其中 $\Delta L_F$ 为参考系初态 $|\phi_F\rangle = \sum_{m=-J_F}^{J_F} c_m |J_F,m\rangle$ 在 $\hat{L}_F$ 基下的标准差。在无内部置乱基准（$J_{\text{scr}}=\kappa=0$）与恒定写入作用量 $\theta_{\text{imp}} = \frac{\pi}{2}$ 下，有如下四项精确结论：*

1. **严格自由能守恒与零外源加热**：对形式 I 与形式 II，均有 $[H_{\text{int}}^{\text{18A}}, H_0] \equiv 0$。故孤立系统（$g=0$）严格零自发加热；开启测量（$g>0,\ \eta_{\text{QRF}}>0$）时 $S$ 与 $F$ 之间为测量非对易量而内部交换能量，但总自由能 $H_0 = H_S + H_F + H_R^{(0)}$ 严格守恒，严格无外源加热（仅当参考系关闭至荷本征态 $|J_F,-J_F\rangle$ 即 $\eta_{\text{QRF}}=0$ 时，基态耦合才恒为零）。
2. **形式 I 的闭式精确解与 $N_S\in\{1,2\}$ 精确塌缩**：$\hat{A}_S^{(\text{rel}, N_S)}$ 在 $\mathcal{H}_S^{(\text{cat})}\otimes\mathcal{H}_F$ 上完全分解为 $(2J_F + 1 - N_S)$ 个 $2\times 2$ 块（本征态 $|\Phi_m^\pm\rangle = \frac{1}{\sqrt{2}}(|0^{\otimes N_S}\rangle|J_F,m\rangle \pm |1^{\otimes N_S}\rangle|J_F,m+N_S\rangle)$，本征值 $\pm 1$）以及 $2N_S$ 个边界零本征值核态 $\mathcal{K}_{\text{ker}}$。对初态 $|\text{GHZ}_+\rangle_S|\phi_F\rangle|+_{Y,L}\rangle^{\otimes N_R}$，经 $\theta_{\text{imp}} = g\tau = \frac{\pi}{2}$ 演化后，写入正确经典分支 $|\text{Néel}_+\rangle$、错误分支 $|\text{Néel}_-\rangle$ 与未翻转零核 $|+_{Y,L}\rangle^{\otimes N_R}$ 的精确概率为：
   $$P(+ \mid \text{GHZ}_+) = \frac{1 - p_{\text{edge}} + \mathcal{O}_{N_S}}{2}, \qquad P(- \mid \text{GHZ}_+) = \frac{1 - p_{\text{edge}} - \mathcal{O}_{N_S}}{2}, \qquad P(0 \mid \text{GHZ}_+) = p_{\text{edge}}$$
   其中 $\mathcal{O}_{N_S} \equiv \sum_{m=-J_F}^{J_F-N_S} c_m^* c_{m+N_S}$，$p_{\text{edge}} \equiv \frac{1}{2}\sum_{m>J_F-N_S}|c_m|^2 + \frac{1}{2}\sum_{m<-J_F+N_S}|c_m|^2$。对远离边界（$J_F \gtrsim 3\Delta L_F \Rightarrow p_{\text{edge}} \ll 1$）的高斯相干参考包 $c_m \propto e^{-m^2/(4(\Delta L_F)^2)}$，有
   $$\mathcal{O}_{N_S} = \exp\!\left(-\frac{N_S^2}{8(\Delta L_F)^2}\right) = \exp\!\left(-\frac{1}{2\,\eta_{\text{QRF}}^2}\right)$$
   从而得到**无任何分段硬开关的闭式平滑过渡律**：
   $$P_{\text{correct}}(\eta_{\text{QRF}}) = \frac{1 + e^{-1/(2\eta_{\text{QRF}}^2)}}{2}, \qquad P_{\text{err}}^{\text{WAY}}(\eta_{\text{QRF}}) = \frac{1 - e^{-1/(2\eta_{\text{QRF}}^2)}}{2} \;\xrightarrow{\;\eta_{\text{QRF}}\gg 1\;}\; \frac{1}{4\,\eta_{\text{QRF}}^2}$$
   由于右端**仅依赖于相对比 $\eta_{\text{QRF}} = 2\Delta L_F / N_S$**，$N_S=2$ 与 $N_S=1$ 在 $\eta_{\text{QRF}}$ 坐标上必然精确塌缩至同一曲线（即 $N_S=2$ 达到相同经典客观度需将 $\Delta L_F$ 放大 $2\times$、无关联参考比特数 $N_F$ 放大 $4\times$）。*(有限尺寸边界注记：对物理二项自旋相干态 $|+_x\rangle^{\otimes N_F}$，当 $N_F\le 4$ 时边界核权 $p_{\text{edge}}=2^{-N_F}$ 尚未衰减完，故 $\eta_{\text{QRF}}=2.0$ 处 $N_S=1\ (N_F=4)$ 与 $N_S=2\ (N_F=16)$ 存在有限尺寸边际差；进入 $N_F\ge 8$ 体区后迅速收敛至闭式塌缩曲线——实测 $\eta=2.83$ 降至 `3.6%`，$\eta=4.0$ 降至 `0.32%`。)*
3. **$\eta_{\text{QRF}} = 1$ 微观极限（精确保相干）**：当 $N_S = N_F = 1$、$|\phi_F\rangle = |+_x\rangle_F$（$\Delta L_F = \Delta L_S = 1/2 \Rightarrow \eta_{\text{QRF}} = 1$）时，精确离散求和给出 $p_{\text{edge}} = \frac{1}{2},\ \mathcal{O}_1 = \frac{1}{2}$，故 $P(0) = \frac{1}{2},\ P(+) = \frac{1}{2},\ P(-) = 0$——50% 权重滞留于完全不触发指针翻转的零核 $\{|00\rangle, |11\rangle\}$，另 50% 锁定为最大纠缠贝尔态 $|\Psi^\pm\rangle$，守恒律自动禁止微观对微观的经典投影，保留可逆相干性（$S_{\text{LF}}^{\max} > 2$）。
4. **形式 II（未归一化局域可加耦合）的横向 WAY 反作用标度**：在 $|\phi_F\rangle = |+_x\rangle^{\otimes N_F}$ 上，$\hat{J}_F^x$ 精确本征（$\langle\hat{J}_F^x\rangle = N_F/2,\ \text{Var}(\hat{J}_F^x)\equiv 0$），相对 WAY 反作用来自**横向项 $\hat{J}_F^y$**：
   $$\frac{\text{Var}(\hat{J}_F^y)}{\langle\hat{J}_F^x\rangle^2} = \frac{N_F/4}{(N_F/2)^2} = \frac{1}{N_F} = \frac{1}{\eta_{\text{QRF}}^2}$$
   在恒定写入作用量协议 $\theta_{\text{imp}} \equiv g\langle\hat{J}_F^x\rangle\tau = \frac{g N_F\tau}{2} = \frac{\pi}{2}$（物理交互时长 $\tau(N_F) = \frac{\pi}{g N_F}$）下，横向扰动振幅精确为 $g\tau\sqrt{\text{Var}(\hat{J}_F^y)} = \frac{\theta_{\text{imp}}}{\eta_{\text{QRF}}}$，单次测量 WAY 翻错率同样按 $\eta_{\text{QRF}}^{-2}$ 平滑归零，消除固定时长下的快速 $g N_F t$ 振荡伪影。$\blacksquare$

---

## 三、定理 18B：紧束缚自主时钟散射、四相适居带与持久记忆权衡 `[E2]`

现在去掉外部时间开关，将“观察者内部有限带宽物理时钟 $C$”与“含内部置乱及稳定势的多体记录仪 $R$”联立。

### 3.1 模型定义（时间平移不变、零外部脉冲门控）

在三体空间 $\mathcal{H}_S \otimes \mathcal{H}_R \otimes \mathcal{H}_C$（$N_S\in\{1,2\},\ N_R\in\{2,4,6\},\ d_C\in[64, 400]$）上定义不含时总哈密顿量：
$$H_{\text{tot}}^{\text{18B}} = \underbrace{\frac{\omega_S}{2}\sum_{a=1}^{N_S}\sigma_a^x}_{H_S} + \underbrace{J_{\text{scr}}\hat{H}_{\text{scr}}^{(R)}}_{H_R^{(\text{scr})}} + \underbrace{\bigl(-\kappa\hat{M}_R^2 \otimes \hat{\Pi}_C^{(\text{post})}\bigr)}_{H_{\text{stab}}\text{（自主出窗锁存）}} + \underbrace{\left(-\frac{\Omega_C}{4}\sum_{m=0}^{d_C-2}\bigl(|m+1\rangle\langle m| + |m\rangle\langle m+1|\bigr)\right)}_{H_C} + H_{\text{int}}^{\text{18B}}$$
其中：
- **为什么稳定势必须写成自主出窗锁存项 $H_{\text{stab}} = -\kappa\hat{M}_R^2 \otimes \hat{\Pi}_C^{(\text{post})}$（$\hat{\Pi}_C^{(\text{post})} \equiv \sum_{m\ge m_1+W}|m\rangle\langle m|_C$）**：记录仪初态 $|+_{Y,L}\rangle^{\otimes N_R}$ 并非 $\hat{M}_R$ 的本征态；若将 $-\kappa\hat{M}_R^2$ 设为始终常开项，它会在时钟波包入窗前的自由飞行时间 $t_{\text{tr}} = 2(m_1-m_0)/\Omega_C$ 内触发标准单轴扭曲（One-Axis Twisting, OAT），提前将初态扭曲置乱导致写入失败。改写为由时钟进入出窗区 $\hat{\Pi}_C^{(\text{post})}$ 自主触发的锁存项后，总哈密顿量依然 100% 不含时、零外部开关，既彻底消除入窗前 OAT 假象，又在窗口后沿 $m_1+W$ 处自然形成精确的能量释放台阶势垒（供直接检验 $\kappa_{\max}$ 上界）。
- **一维紧束缚局域时钟 $C$**：跃迁振幅 $J_C = \Omega_C/4$，色散关系 $E(k) = -\frac{\Omega_C}{2}\cos k$，总带宽严格为 $\Omega_C$，中心波矢 $k_0 = \pi/2$ 处能量为零、最大群速度 $v_g = \Omega_C/2$。初态取高斯时钟波包 $\psi_C(m) \propto \exp\bigl(-\frac{(m-m_0)^2}{4\sigma_C^2} + i k_0 m\bigr)$（位于窗口左侧，$d_C > W + 4\sigma_C$）。
- **时钟自主门控测量耦合**（窗口投影 $\hat{\Pi}_C^{(\text{win})} = \sum_{m=m_1}^{m_1+W-1}|m\rangle\langle m|_C$）：
  - **对称基线模式（四相图主扫，$N_S\in\{1,2\}$ 分块编码）**：将 $N_R$ 个逻辑 DFS 比特平分为 $N_S$ 组（每组 $n_R = N_R/N_S = \Pi_S$ 比特），$\hat{G}_R^{(a)} = \frac{1}{2}\sum_{\alpha\in\text{组 }a}\hat{X}_\alpha^L$，
    $$H_{\text{int}}^{\text{18B,sym}} = g\sum_{a=1}^{N_S}\sigma_a^z \otimes \hat{G}_R^{(a)} \otimes \hat{\Pi}_C^{(\text{win})}, \qquad R\text{ 初态 }|+_{Y,L}\rangle^{\otimes N_R},\qquad \theta_{\text{imp}} = \frac{2gW}{\Omega_C} = \frac{\pi}{2}$$
  - **非对称亮/暗读出探针（$N_S=1$，检验分支双峰时钟延迟）**：
    $$H_{\text{int}}^{\text{18B,asym}} = g\,|1\rangle\langle 1|_S \otimes \hat{G}_R \otimes \hat{\Pi}_C^{(\text{win})}, \qquad R\text{ 初态 }|0_L\rangle^{\otimes N_R},\qquad \theta_{\text{imp}} = \frac{2gW}{\Omega_C} = \pi$$

---

### 3.2 引理 18B.1：紧束缚时钟矩形势垒精确传输矩阵定理

**引理 18B.1（时钟量子反射壁垒精确解 `[E2]`）**：*在 $\omega_S = J_{\text{scr}} = \kappa = 0$ 基准下，将总态按 $\sum_a \hat{A}_S^{(a)}\otimes \hat{G}_R^{(a)}$ 的本征态 $|\mu\rangle$（本征势垒高度 $V_\mu$）展开，定义无量纲反作用比 $\Pi_{\text{br}}(\mu) \equiv \frac{2 V_\mu}{\Omega_C}$。对以中心波矢 $k_0 = \pi/2$（$E=0$）入射到宽度为 $W$ 格点矩形窗口的时钟平面波分量，其精确复透射幅与精确透射概率为*
$$\boxed{t(\Pi_{\text{br}}, W) = \frac{e^{-i\frac{\pi}{2}W}}{\cos(W k') - i\,\dfrac{\sin(W k')}{\sin k'}}, \qquad T(\Pi_{\text{br}}, W) = |t|^2 = \frac{1}{1 + \Pi_{\text{br}}^2\, U_{W-1}(\Pi_{\text{br}})^2}}$$
*其中 $\cos k' \equiv \Pi_{\text{br}}$，$U_n(x) = \frac{\sin[(n+1)\arccos x]}{\sin(\arccos x)}$ 为第二类切比雪夫多项式。*

**证明**：离散紧束缚定态方程 $-J_C(\psi_{m+1}+\psi_{m-1}) + V_m\psi_m = 0$（$J_C = \Omega_C/4$）在窗口格点 $m=1,\dots,W$（$V_m=V_\mu$）上等价于单位行列式转移矩阵递推 $\begin{pmatrix}\psi_{m+1}\\ \psi_m\end{pmatrix} = M\begin{pmatrix}\psi_m\\ \psi_{m-1}\end{pmatrix}$，其中
$$M = \begin{pmatrix}\frac{V_\mu}{J_C} & -1 \\ 1 & 0\end{pmatrix} = \begin{pmatrix}2\Pi_{\text{br}} & -1 \\ 1 & 0\end{pmatrix} \implies M^W = \begin{pmatrix}U_W(\Pi_{\text{br}}) & -U_{W-1}(\Pi_{\text{br}}) \\ U_{W-1}(\Pi_{\text{br}}) & -U_{W-2}(\Pi_{\text{br}})\end{pmatrix}$$
左侧波函数 $\psi_m = e^{i\frac{\pi}{2}m} + r e^{-i\frac{\pi}{2}m}$（对 $m\le 1$ 满足 $V_0=0$ 方程）给出 $\begin{pmatrix}\psi_1\\ \psi_0\end{pmatrix} = \begin{pmatrix}i(1-r)\\ 1+r\end{pmatrix}$；右侧透射波 $\psi_m = t e^{i\frac{\pi}{2}m}$（对 $m\ge W$ 满足 $V_{W+1}=0$ 方程）给出 $\begin{pmatrix}\psi_{W+1}\\ \psi_W\end{pmatrix} = t'\begin{pmatrix}i\\ 1\end{pmatrix}$（$t'\equiv t e^{i\frac{\pi}{2}W}$）。记 $A=U_W, B=U_{W-1}, C=U_{W-2}$（满足 $B^2 - AC = \det M^W = 1$），联立解得
$$r = \frac{i(A+C)}{2B + i(A-C)}, \qquad t' = \frac{2i}{2B + i(A-C)}$$
利用精确切比雪夫恒等式 $A+C = 2\Pi_{\text{br}} B$ 与 $A - C = 2\cos(W k')$，立得
$$t = \frac{2i e^{-i\frac{\pi}{2}W}}{2\frac{\sin(W k')}{\sin k'} + 2i\cos(W k')} = \frac{e^{-i\frac{\pi}{2}W}}{\cos(W k') - i\frac{\sin(W k')}{\sin k'}}, \qquad T = |t|^2 = \frac{4}{4 + (A+C)^2} = \frac{1}{1 + \Pi_{\text{br}}^2 U_{W-1}(\Pi_{\text{br}})^2} \quad \blacksquare$$

由该闭式解立得**三区精确物理行为**：
1. **亚壁垒透射区（$|\Pi_{\text{br}}| < 1$）**：$T = \bigl[1 + \frac{\Pi_{\text{br}}^2}{1-\Pi_{\text{br}}^2}\sin^2(W\arccos\Pi_{\text{br}})\bigr]^{-1}$，透射包络下界为 $1 - \Pi_{\text{br}}^2$；
2. **精确临界点（$|\Pi_{\text{br}}| = 1$）**：因 $U_{W-1}(\pm 1) = (\pm 1)^{W-1}W$，透射率代数衰减为 $T(1, W) = \frac{1}{1+W^2}$；
3. **超壁垒时钟停摆区（$|\Pi_{\text{br}}| > 1$）**：波矢变为倏逝虚数 $\kappa_{\text{ev}} = \operatorname{arccosh}|\Pi_{\text{br}}|$，透射率按 $T \sim 4(1-\Pi_{\text{br}}^{-2})e^{-2W\kappa_{\text{ev}}}$ 指数坍缩，时钟波包被测量反作用几乎完全弹回，**时间参量与测量分支死锁**。

---

### 3.3 引理 18B.2：亚壁垒色散退相干与非对称双峰时钟延迟

**引理 18B.2（亚壁垒时钟诱导退相干 `[E2]`）**：*在亚壁垒区 $|\Pi_{\text{br}}(\mu)| < 1$ 内，窗内群速度降为 $v_g'(\mu) = \frac{\Omega_C}{2}\sin k' = \frac{\Omega_C}{2}\sqrt{1-\Pi_{\text{br}}(\mu)^2}$。波包出窗后相对自由波包的精确空间滞后为*
$$\Delta m_{\text{exit}}(\mu) = v_g\bigl[\tau(\mu) - \tau_0\bigr] = W\left(\frac{1}{\sqrt{1 - \Pi_{\text{br}}(\mu)^2}} - 1\right) \approx \frac{W}{2}\,\Pi_{\text{br}}(\mu)^2 \qquad (|\Pi_{\text{br}}|\ll 1)$$
1. **条件透射波包的亚壁垒色散退相干指数**：记出窗后投影并归一化的**条件透射波包**为 $|\psi_C^{\text{trans}}(\mu)\rangle \equiv \hat{\Pi}_C^{(\text{post})}|\psi_C^{\text{sc}}(\mu)\rangle / \|\hat{\Pi}_C^{(\text{post})}|\psi_C^{\text{sc}}(\mu)\rangle\|$。对空间宽度 $\sigma_C$ 的高斯时钟波包，两本征扇区 $\mu,\mu'$ 之间的条件透射时钟态交叠为 $|\langle\psi_C^{\text{trans}}(\mu')|\psi_C^{\text{trans}}(\mu)\rangle| = \exp\bigl(-\frac{[\Delta m_{\text{exit}}(\mu)-\Delta m_{\text{exit}}(\mu')]^2}{8\sigma_C^2}\bigr)$。对无关联初态 $|+_{Y,L}\rangle^{\otimes N_R}$，写入生成元 $\hat{G}_R = \frac{1}{2}\sum_\alpha\hat{X}_\alpha^L$ 的典型涨落为 $\mu_{\text{typ}} = \frac{\sqrt{N_R}}{2}$，定义典型反作用比 $\Pi_{\text{br,typ}} \equiv \frac{g\sqrt{N_R}}{\Omega_C} = \frac{\theta_{\text{imp}}\sqrt{N_R}}{2W}$，代入即得条件透射分支上的亚壁垒色散退相干指数：
   $$\boxed{\Gamma_{\text{disp}} \equiv -\ln\bigl|\langle\psi_C^{\text{trans}}(\text{free})|\psi_C^{\text{trans}}(\mu_{\text{typ}})\rangle\bigr| \approx \frac{\bigl[\Delta m_{\text{exit}}(\mu_{\text{typ}})\bigr]^2}{8\sigma_C^2} \approx \frac{W^2\,\Pi_{\text{br,typ}}^4}{32\,\sigma_C^2} = \frac{\theta_{\text{imp}}^4 N_R^2}{512\,W^2\sigma_C^2}}$$
   *(注：上述 $\Pi_{\text{br}}^4$ 标度严格限定于**条件透射分量**；若对未剔除反射分支的全散射波包直接计算 $-\ln|\langle\psi_C^{\text{free}}|\psi_C^{\text{sc}}\rangle|$，该量会被法布里-珀罗反射概率 $1 - T \propto \Pi_{\text{br}}^2$ 主导，表现指数为 $\sim 2.0$ 而非 $4.0$。)* 由此预言一条位于反射壁垒之前的**亚壁垒色散交叉线** $\Pi_{\text{br}}^{(\text{disp})} \sim (\sigma_C/W)^{1/2}$：窄时钟波包（$\sigma_C \ll W$）在抵达 $\Pi_{\text{br}}=1$ 之前就会先在透射分支中触发四次方 $\Pi_{\text{br}}^4$ 色散退相干。
2. **非对称亮/暗读出双峰延迟**：在非对称模式 $H_{\text{int}}^{\text{18B,asym}} = g|1\rangle\langle 1|_S\otimes\hat{G}_R\otimes\hat{\Pi}_C^{(\text{win})}$ 下，$|0\rangle_S$ 分支势垒 $V_0\equiv 0$（零滞后直飞），$|1\rangle_S$ 分支势垒 $V_1(\mu)=g\mu$（群速度减慢），使条件化时钟到达位置分布 $P(m_C \mid a_S)$ 精确分裂为间距 $\Delta m_{\text{exit}} \approx \frac{W}{2}\Pi_{\text{br,typ}}^2$ 的双峰（并在 $\Pi_{\text{br,typ}}\gtrsim 1$ 时分裂为透射峰 vs 反射峰）。$\blacksquare$

---

### 3.4 定理 18B：瞬态 SQL 标度 vs 出窗持久记忆的线性标度适居带定理

**定理 18B（观察者适居带与持久化权衡定理 `[E2]`）**：*要求一个有限物理观察者 $(R, C)$ 在自主时钟单次过窗后，对 $N_S$ 比特系统 $S$ 成功写入冗余度 $R_\delta \approx \Pi_S = N_R/N_S$ 的经典客观副本，其无量纲资源参数必须满足如下双侧夹击门槛：*

1. **瞬态写入适居带（$\kappa = 0$，仅要求窗内完成写入且不被系统演化与置乱淹没）**：
   - 忠实写入锁定 $g = \frac{\Omega_C\theta_{\text{imp}}}{2W}$（$\theta_{\text{imp}} = \pi/2$）；
   - 典型非反射条件 $\Pi_{\text{br,typ}} = \frac{g\sqrt{N_R}}{\Omega_C} = \frac{\theta_{\text{imp}}\sqrt{N_R}}{2W} < 1 \implies W > \frac{\theta_{\text{imp}}}{2}\sqrt{N_R}$；
   - 抗自演化与窗内抗置乱条件 $\max(\omega_S, J_{\text{scr}})\cdot \tau_{\text{win}} = \max(\omega_S, J_{\text{scr}})\cdot \frac{2W}{\Omega_C} \ll 1 \implies W \ll \frac{\Omega_C}{2\max(\omega_S, J_{\text{scr}})}$。
   联立消去人工耦合 $g$ 与窗口宽度 $W$，得**标准量子极限（SQL）瞬态适居带不等式**：
   $$\boxed{\frac{\Omega_C}{\sqrt{N_R}\,\max(\omega_S, J_{\text{scr}})} = \frac{\Omega_C}{\sqrt{\Pi_S N_S}\,\max(\omega_S, J_{\text{scr}})} \;\gg\; \theta_{\text{imp}} = \frac{\pi}{2}}$$
   *(注：若 $N_R$ 比特沿时钟链串行依次写入，总时长 $\tau_{\text{tot}}\propto N_R$，门槛直接收紧为线性 $N_R$。)*

2. **出窗持久记忆适居带（$\kappa > 0$，由 $H_{\text{stab}} = -\kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})}$ 自主锁存并在 $t > t_{\text{exit}}$ 抵抗 $J_{\text{scr}}$）**：
   - **抗出窗置乱下界**：进入锁存区后，$-\kappa\hat{M}_R^2$ 对已写入的 $|\text{Néel}_\pm\rangle$（$M_R=\pm N_R$）给出单逻辑比特翻转能隙 $\Delta E_{\text{flip}} = \kappa[N_R^2 - (N_R-2)^2] = 4\kappa(N_R - 1)$，抗局域置乱要求：
     $$\kappa > \kappa_{\min} \equiv \frac{J_{\text{scr}}}{4(N_R - 1)}$$
   - **窗口后沿锁存台阶的闭合时钟吸能上界**：写入在 $m_1+W$ 前已完成，记录仪进入 $|\text{Néel}_\pm\rangle$；跨入锁存区 $\hat{\Pi}_C^{(\text{post})}$ 时，时钟波包在 $m_1+W$ 处遭遇精确深度为 $V_{\text{latch}} = -\kappa N_R^2$ 的向下能量台阶，需由紧束缚能带吸收动能增量 $+\kappa N_R^2$（满足 $E(k'') - \kappa N_R^2 = 0 \implies \cos k'' = -\frac{2\kappa N_R^2}{\Omega_C} \equiv -\Pi_{\text{latch}}$）。一维紧束缚台阶精确流透射率为
     $$T_{\text{step}}(\Pi_{\text{latch}}) = \begin{cases}\dfrac{2\sqrt{1-\Pi_{\text{latch}}^2}}{1+\sqrt{1-\Pi_{\text{latch}}^2}}, & 0 \le \Pi_{\text{latch}} \equiv \dfrac{2\kappa N_R^2}{\Omega_C} \le 1,\\[8pt] 0\text{（能带顶全反射停摆）}, & \Pi_{\text{latch}} > 1.\end{cases}$$
     故避免在锁存区边缘发生全反射的严格上界为：
     $$\kappa < \kappa_{\max} \equiv \frac{\Omega_C}{2 N_R^2}$$
   - **联立得持久记忆的线性标度门槛**：持久锁存窗口 $[\kappa_{\min}, \kappa_{\max}]$ 非空的充要条件精确收紧为**线性标度门槛**：
     $$\boxed{\frac{J_{\text{scr}}}{4(N_R - 1)} < \kappa < \frac{\Omega_C}{2 N_R^2} \quad \Longleftrightarrow \quad \frac{\Omega_C}{N_R J_{\text{scr}}} = \frac{\Omega_C}{\Pi_S N_S J_{\text{scr}}} > \frac{N_R}{2(N_R - 1)} \;\xrightarrow{\;N_R\gg 1\;}\; \frac{1}{2}}$$

**推论 18B.3（高 $\kappa$ 区的扇区选择性逆向过滤 `[E2]`）**：*当锁存强度越过能带顶反射阈值 $\kappa > \kappa_{\max} = \Omega_C/(2N_R^2)$ 时，多体锁存台阶 $H_{\text{stab}} = -\kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})}$ 仅对**经典指针扇区** $|M_R|=N_R$（台阶深度 $\kappa N_R^2 > \Omega_C/2$）实施近 100% 全反射（$T_{|M|=N_R} \to 0$）；而被弹回窗区或经 $H_{\text{scr}}$ 置乱进入低 $|M_R|$ 错误扇区（尤其是 $M_R=0$ 扇区，台阶深度为零）的波包分量仍可畅通透射。由此，超阈值锁存台阶在多体动力学中表现为一台“**阻挡经典指针信号、放行置乱噪声垃圾**”的扇区选择性逆向滤波器：尽管总透射率 $T_{\text{trans}} = T_{|M|=N_R} + T_{|M|<N_R}$ 可保持有限非零值，但透射态的经典客观性彻底崩溃（条件三体互信息 $I_3^{(\text{cond})} < 0$，有效信息通量 $T\cdot I_1^{(\text{cond})} \to 0$）。*

**物理意义与有限尺寸标度注记**：在没有外部热沉的闭合量子宇宙中，**瞬态客观写入只需 SQL 时钟带宽 $\Omega_C \propto \sqrt{N_R}$，但要求客观事实在出窗后持久抵抗内部混沌置乱，必然付出线性时钟带宽代价 $\Omega_C \propto N_R$**（若在 Stage 19 接入路线 B 局域热库，则该稳定能 $\Delta E_{\text{stab}} \sim N_R J_{\text{scr}}$ 转化为局域热力学熵产生 $\Sigma_O \ge \beta_O N_R J_{\text{scr}}$，与自主时钟热力学界自然无缝对接）。*（有限尺寸数值标度说明：在 $N_R\in[4, 12]$ 区间上，(i) 持久曲线实测局域对数斜率 `0.818` 精确符合精确公式 $\Omega_C^*\propto \frac{N_R^2}{N_R-1}$ 的有限 $N_R$ 局域斜率，其随 $N_R\to\infty$ 渐近趋于 `1.00` 且 $\Omega_C^*/N_R$ 单调逼近解析渐近值 `1.061`；(ii) 瞬态曲线实测局域斜率 `0.347` 略低于渐近 `0.50`，源于偶数 $N_R$ 下写入生成元 $\hat{G}_R$ 二项分布中心 $\mu=0$ 模式势垒恒为零、永不反射，归一化比 $\Omega_C^*/\sqrt{N_R}$ 在 $N_R=2\text{–}12$ 全区间稳守 `1.81–2.18`。）* $\blacksquare$

---

## 四、命题 18C：三体统一时钟-参考系全耦合检验（$C \equiv F$）`[E2]`

将 18A 的守恒荷参考系 $F$ 与 18B 的有限带宽紧束缚时钟 $C$ 合二为一（时间平移群的生成元即能量 $H$），总空间仅含三个模块 $\mathcal{H}_S \otimes \mathcal{H}_R \otimes \mathcal{H}_C$（$N_S=1,\ H_S = \frac{\omega_S}{2}\sigma_S^z$，锁存稳定势同 18B 取自主出窗项 $-\kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})}$）：
$$H_{\text{tot}}^{\text{18C}} = \frac{\omega_S}{2}\sigma_S^z + J_{\text{scr}}\hat{H}_{\text{scr}}^{(R)} - \kappa\hat{M}_R^2\otimes\hat{\Pi}_C^{(\text{post})} + H_C(\Omega_C) + g\,\bigl(\sigma_S^+ \hat{K}_C^- + \sigma_S^- \hat{K}_C^+\bigr)\otimes \hat{G}_R, \qquad \hat{K}_C^\pm \equiv \frac{1}{2}\bigl\{\hat{E}_C^\pm,\, \hat{\Pi}_C^{(\text{win})}\bigr\}$$

**命题 18C（对称化厄米耦合、双侧波包宽度窗口与四相统一 `[E2]`）**：
1. **严格厄米性、共振在壳条件与渐近自由能守恒**：$(\hat{K}_C^+)^\dagger = \hat{K}_C^- \implies H_{\text{tot}}^{\text{18C}}$ 严格厄米且总能严格守恒（只要波包出窗后 $\langle H_{\text{int}}^{\text{18C}}\rangle \to 0$，渐近自由能 $\langle H_S+H_C+H_R^{(\text{scr})}+H_{\text{stab}}\rangle$ 守恒即由总哈密顿量不含时自动保证）。对一般能量阶梯算符（$[H_C, \hat{E}_C^\pm] = \pm\omega_S\hat{E}_C^\pm$），因两厄米算符之对易子为反厄米算符（$([H_C,\hat{\Pi}_C])^\dagger = -[H_C,\hat{\Pi}_C]$），自由能对易子在全有限维阶梯上精确恒等为
   $$\bigl[H_S + H_C,\; \sigma_S^+\hat{K}_C^- + \sigma_S^-\hat{K}_C^+\bigr] = \frac{1}{2}\sigma_S^+\bigl\{\hat{E}_C^-,\,[H_C,\hat{\Pi}_C^{(\text{win})}]\bigr\} - \text{h.c.}$$
   严格局域于窗口两边缘。这一共振匹配条件（在紧束缚动量踢下于中心波矢 $k_0=\pi/2$ 精确成立，有限波包宽仅引入二阶色散失谐 $\mathcal{O}\bigl(\frac{\omega_S^2}{\Omega_C\sigma_C}\bigr)$）的真正物理作用在于**保证窗内共振在壳跃迁**，避免测量耦合被系统自演化产生的快速 $e^{\pm i\omega_S t}$ 旋转平均（RWA）压制。
2. **紧束缚动量踢表象的精确化简与线性带区近似精度**：取 $\hat{E}_C^\pm = e^{\pm i\Delta k\,\hat{m}_C}$（精确能隙匹配 $\sin\Delta k = 2\omega_S/\Omega_C = 2/\Pi_\omega$，存在域 $\Pi_\omega > 2$），因 $[\hat{E}_C^\pm, \hat{\Pi}_C^{(\text{win})}] \equiv 0$，对称化算符化简为位置对角形式 $\hat{K}_C^\pm = \sum_{m=m_1}^{m_1+W-1} e^{\pm i\Delta k\,m}|m\rangle\langle m|_C$。对宽度 $\sigma_C$ 的高斯波包（线性区能量展宽 $\Delta E_C = v_g\Delta k_C = \frac{\Omega_C}{4\sigma_C}$），交叠的精确表达式与线性带区近似分别为
   $$\bigl|\langle\psi_C|\hat{E}_C^\pm|\psi_C\rangle\bigr| = \exp\!\left(-\frac{(\Delta k)^2\sigma_C^2}{2}\right) \;\approx\; \exp\!\left(-\frac{1}{2\,\eta_{\text{QRF}}^2}\right), \qquad \eta_{\text{QRF}} \equiv \frac{2\Delta E_C}{\omega_S} = \frac{\Omega_C}{2\omega_S\sigma_C} = \frac{\Pi_\omega}{2\sigma_C}$$
   *(精确度注记：第一个等号对任意 $\Pi_\omega > 2$ 精确成立；第二个约等号依赖线性色散近似 $\Delta k = \arcsin(2/\Pi_\omega) \approx 2/\Pi_\omega$，在线性带区 $\Pi_\omega \gg 2$ 高度精确——例如 $\Pi_\omega = 10$ 时误差仅 $0.2\%$——但在逼近能带边缘如 $\Pi_\omega \to 2^+$ 时需直接采用精确值 $\Delta k = \arcsin(2/\Pi_\omega)$。)*
3. **统一四相相图与最优时钟波包宽度 $\sigma_C^*$**：在单一时钟 $C$ 上同时扫过 $(\sigma_C, g, J_{\text{scr}})$，必然完整复现四相结构——
   - **相 I（WAY–维格纳相干相）**：$\sigma_C$ 过大 $\Rightarrow \eta_{\text{QRF}} = \frac{\Pi_\omega}{2\sigma_C} \lesssim 1$，波包时间过糊、WAY 守恒律禁止经典投影（$S_{\text{LF}}^{\max} > 2$）；
   - **相 II（集体 DFS 客观适居带）**：$\sigma_C$ 适中且满足适居带双侧界（宏观极限 $R_{0.1}\ge 2$，小尺寸 $N_R=4$ 主判据为 $I_3^{(\text{cond})}>0,\ T\cdot I_1^{(\text{cond})}$ 居峰、$T_{|M|=N_R}$ 高透射，详见 §5.2 佩奇爬坡注记）；
   - **相 III（无主事实置乱黑洞）**：$J_{\text{scr}}$ 过大（$\Pi_{\text{scr}}\gtrsim 1$ 或 $\kappa < \kappa_{\min}$），$S_{\text{LF}}\le 2,\ I_3^{(\text{cond})}<0$（宏观极限 $R_{0.1}<2$，小尺寸 $N_R=4$ 详见 §5.2 佩奇爬坡注记）；
   - **相 IV（时钟反作用停摆相）**：$\Pi_{\text{br}}\gtrsim 1$、$\kappa > \kappa_{\max}$ 或 $\Pi_\omega \le 2$，时钟波包反射/能带阻塞（$T\to 0$）。
   特别地，由于 $\sigma_C$ 过大撞上 **WAY 相干墙**（$\eta_{\text{QRF}}\propto \sigma_C^{-1}$）、$\sigma_C$ 过小撞上 **亚壁垒色散退相干墙**（$\Gamma_{\text{disp}}\propto W^2\Pi_{\text{br}}^4/(32\sigma_C^2)$）及色散展宽，系统存在一个严格非平凡的**最优波包宽度窗 $\sigma_C^*$**。$\blacksquare$

---

## 五、可区分预言、数据塌缩口径与 Stage 18 数值验证预先毙掉标准

### 5.1 两类尖锐可区分预言

1. **区别于“教科书理想测量 / 外挂时间开关近似”**：
   - 教科书外加经典脉冲 $g(t)$ 预言：增大耦合 $g$、缩短脉宽总能压制内部置乱 $J_{\text{scr}}$ 使客观冗余度 $R_\delta$ 单调饱和于 $N_R$。
   - 本理论（定理 18B + 命题 18C）预言：在 $8\text{–}12$ 比特自主门控超导/离子阱量子线路中，扫过耦合强度 $g$、稳定势 $\kappa$ 或时钟波包宽度 $\sigma_C$ 时，经典客观度 $R_{0.1}$ 与 $I_3$ 呈现**双侧塌陷的倒 U 型适居带**；在非对称亮/暗读出下可观测到**与系统测量结果关联的双峰时钟到达延迟**。
2. **区别于“旧绝对尺度客观坍缩模型（CSL / DP / $r_\Lambda$）”**：
   - 旧绝对尺度模型在微观量子芯片上与标准 QM 差 $16\text{–}18$ 个数量级完全不可测，而在地下液氙（XENONnT）与超低温悬臂梁（Vinante 2020）上必然产生无源加热；
   - 本理论预言**不存在任何绝对质量/长度跳变阈值**：只要主动压低局域观察者资源比（$\eta_{\text{QRF}}\sim 1$ 或 $\Pi_{\text{br}}\sim 1$），哪怕在 8 比特微观电路上也会立即触发完整的四相相变；反之，孤立冷宏观物体（$g=0$）严格零自发加热，无需任何微调或 $u^\mu_{\text{CMB}}$ 优先系即可 100% 满足 [`vol3`](../consolidated/vol3_effective_field_theory_gravity_and_experiments.md) 全部 `[E1]` 实验红线。
3. **数据塌缩严谨口径**：
   - **同色散家族内精确塌缩**：在具有相同色散形式（如同一紧束缚链 $E(k)=-\frac{\Omega_C}{2}\cos k$）的不同绝对能量标度 $\Omega_C$ 与不同系统尺寸 $N_S\in\{1,2\}$ 下，映射至无量纲坐标 $(\eta_{\text{QRF}}, \Pi_{\text{scr}}, \Pi_{\text{br}}, \Pi_S)$ 后相变曲线精确重合；
   - **跨硬件平台渐近标度普适性**：在不同色散与噪声谱的物理平台（离子阱、超导电路、光机械腔）之间，前置系数随具体色散形状弱依赖，但四大渐近标度指数——WAY 误差 $\propto \eta_{\text{QRF}}^{-2}$、瞬态 SQL 标度 $\Omega_C/\sqrt{N_R}$、持久线性标度 $\Omega_C/N_R$、以及亚壁垒色散退相干 $\propto \Pi_{\text{br}}^4$——保持跨平台普适。

### 5.2 Stage 18 数值验证预先毙掉标准（Kill Criteria）

小尺度精确数值验证（主力选用基础物理环境 `atool run phypy` 即 `D:\AgentTools\venvs\physics\Scripts\python.exe`，含 `qutip`/`quimb`/`scipy`/`numpy`/`sympy`；符号核验与大尺度张量网络可随时调用 `atool run wolframscript` 与 `atool run julia`，全精确对角化与 Krylov `expm_multiply`，零截断近似）全程采用以下预先锁定且零放宽的毙掉判据：

| 验证模块 | 核心数值测试清单 | 预先毙掉标准（Kill Criteria，不通过即退回修订理论） |
| :--- | :--- | :--- |
| **18A 脚本**<br>(`sim_stage18a_way_dfs.py`) | 1. 扫 $N_F \in \{1,\dots,32\}$ 与 $N_S\in\{1,2\}$ 验闭式 $P_{\text{err}}^{\text{WAY}}(\eta_{\text{QRF}})$ 塌缩；<br>2. 验形式 II 横向 WAY 标度 $\propto 1/N_F$；<br>3. 验 $N_R=2$ 全 $16$ 维施放 $\mathcal{D}[\hat{L}_R]$：DFS 编码 vs 单自旋方案 (a)；<br>4. 验 $|\Delta\langle H_0\rangle|$ 守恒精度。 | **KC-A1**：形式 I 数值误差曲线与闭式 $\frac{1-e^{-1/(2\eta^2)}}{2}$ 在 $\eta_{\text{QRF}}\ge 2$ 处偏差 $>2\%$，或 $N_S=1,2$ 塌缩偏差 $>5\%$；<br>**KC-A2**：$|\Delta\langle H_0\rangle| > 10^{-12}$ 或 DFS 编码在 $\mathcal{D}[\hat{L}_R]$ 下出现 $>10^{-12}$ 退相干泄漏。 |
| **18B 脚本**<br>(`sim_stage18b_clock_habitable.py`) | 1. 扫 $\Pi_{\text{br}}\in[0.05, 2.0]$ 验引理 18B.1 精确透射公式 $T(\Pi_{\text{br}}, W)$（长链 $d_C=400$ 保证窗口滞留 $P_{\text{trap}}<0.04$）；<br>2. 以零均匀偏置全连接无序 $Z_2$-对称混沌置乱器扫 $(g, J_{\text{scr}}, \kappa)$，验 SQL ($\sqrt{N_R}$) vs 持久线性 ($N_R$) 标度、自主锁存窗口 $[\frac{J_{\text{scr}}}{4(N_R-1)}, \frac{\Omega_C}{2N_R^2}]$ 与推论 18B.3 扇区选择性逆向过滤（拆分 $T_{|M|=N_R}$ 与 $T_{|M|<N_R}$）；<br>3. 在**条件透射分量**（$\hat{\Pi}_C^{(\text{post})}$ 投影后归一化）上验亚壁垒色散退相干幂律 $\Gamma_{\text{disp}}\propto \Pi_{\text{br}}^4$，并验非对称亮/暗双峰时钟延迟；<br>4. 验 $N_S\in\{1,2\}$ 分块编码标度。 | **KC-B1**：单频透射率与 $1/[1+\Pi_{\text{br}}^2 U_{W-1}(\Pi_{\text{br}})^2]$ 偏差 $>10^{-10}$，或波包平均与谱积分偏差 $>3\%$（须满足 $P_{\text{trap}}<0.04$）；<br>**KC-B2**：自主锁存 $\kappa$ 扫描须同时满足：(i) 中段峰值 $T_{\text{trans}}>0.85$ 且 $I_3^{(\text{cond})}>+0.20$；(ii) $\kappa=0$ 低端与 $\kappa>\kappa_{\max}$ 高端均有 $I_3^{(\text{cond})}<0$；(iii) 高端经典指针扇区锁死 $T_{|M|=N_R}<0.05$；(iv) 峰值 $T\cdot I_1^{(\text{cond})}$ 高于低端 $>+0.15$ 且高于高端 $>+0.40$；且**条件透射分量** $-\ln|\langle\psi_C^{\text{trans}}(\text{free})|\psi_C^{\text{trans}}(\Pi_{\text{br}})\rangle|$ 拟合指数偏离 $4.0 \pm 0.5$ 即失败。 |
| **18C 脚本**<br>(`sim_stage18c_unified_mrom.py`) | 1. 校验 $\|H_{\text{tot}}^{\text{18C}} - (H_{\text{tot}}^{\text{18C}})^\dagger\| = 0$、反厄米边界对易恒等式误差 $\le 10^{-14}$ 与出窗总能守恒；<br>2. 在 $\Pi_\omega = 20$ 主扫描（并保留 $\Pi_\omega = 10$ 作带宽挤压对照）上扫时钟波包宽度 $\sigma_C$ 验最优窗口 $\sigma_C^*$（大 $\sigma_C$ 撞 WAY 墙，小 $\sigma_C$ 撞色散墙，近带边用精确 $\Delta k=\arcsin(2/\Pi_\omega)$）；<br>3. 在单一三体时钟模型上同步标出全部四相。 | **KC-C1**：厄米性误差或边界对易恒等式误差 $>10^{-14}$，或出窗后总能漂移 $>10^{-12}$；<br>**KC-C2**：$\Pi_\omega=20$ 主扫描 $\sigma_C$ 倒 U 型窗须满足峰值 $T\cdot I_1^{(\text{cond})}>0.70$、$I_3^{(\text{cond})}>0.60$、左降 $>0.30$、右降 $>0.50$，且四相（含势垒停摆与锁存逆向过滤）在单一三体模型内全部实现。 |

> **小尺寸 $N_R=4$ 的 $R_{0.1}$ 佩奇爬坡边界效应与单副本归一化口径注记**：(1) 在 $N_R=4$ 的近纯三体演化中，当单碎片互信息 $I_1 < 0.9 H_S$ 时，深度置乱态的量子互信息会在半尺寸 $k = N_R/2 = 2$ 处按佩奇曲线陡峭攀升，从而令线性插值定义的 $R_{0.1} = N_R/k_{0.1}$ 趋近于 $2$（易与弱客观态混淆）；因此小尺寸 $N_R=4$ 数值检验中**严格区分相 II（客观）与相 III（无主置乱）必须以 $I_3^{(\text{cond})}$ 符号（正 vs 负）、$T_{|M|=N_R}$ 与 $T\cdot I_1^{(\text{cond})}$ 为主判据**。(2) 同理，在 $N_S\in\{1,2\}$ 分块编码（$\Pi_S = 2$）中，若单副本信息 $I_{\text{copy}} > 0.9 H_S$，连续线性插值 $R_{0.1} = N_R/k_{0.1}$ 会因 $k_{0.1}<1$ 而略大于离散上限 $\Pi_S=2$；故分块标度检验统一采用无歧义的**归一化单副本信息 $I_{\text{copy}}/H_S$**（在固定非零系统自演化 $\omega_S = 1.0$ 下，随 $\Omega_C: 16\to 21.33\to 32$，$I_{\text{copy}}/H_S$ 单调提升 `0.858 -> 0.901 -> 0.939`，彻底消除 $\omega_S=0$ 的标度恒等式空转）。

---

### 5.3 Stage 18A / 18B / 18C 精确数值验通总表与配套图集（全员 `ALL_PASS = True`）

全部三套小尺度精确数值验证脚本已在基础物理环境（`D:\AgentTools\venvs\physics\Scripts\python.exe`）下零放宽门槛一次闭环通过（早期曾触发的 18B/18C 失败记录均以 `*_v1_failed.json` 完整留档审计）：

| 验证模块与脚本 | 原始数据归档 | Kill Criteria 实测闭环 | 配套汇总图 |
| :--- | :--- | :--- | :--- |
| **Stage 18A**<br>`sim_stage18a_way_dfs.py` | `results_stage18/stage18a_way_dfs.json` | **KC-A1 PASS**（闭式误差 `0.23%` $\le 2\%$，$N_S=1,2$ 塌缩差 `0.15%` $\le 5\%$）；**KC-A2 PASS**（$|\Delta\langle H_0\rangle|=1.11\times 10^{-15}$，全 16 维 DFS 泄漏 `0.00`） | 图 23 |
| **Stage 18B**<br>`sim_stage18b_clock_habitable.py` | `results_stage18/stage18b_clock_habitable.json`<br>*(原失败留档 `*_v1_failed.json`)* | **KC-B1 PASS**（单频误差 `4.66e-15`，波包 vs 谱积分 `1.43%` $\le 3\%$，$P_{\text{trap}}=0.0315<0.04$）；**KC-B2 PASS**（条件透射斜率 `3.674` $\in[3.5,4.5]$，4 条自主锁存与逆向过滤子判据全过：$T_{\text{ptr}}=0.0078<0.05$） | 图 24 |
| **Stage 18C**<br>`sim_stage18c_unified_mrom.py` | `results_stage18/stage18c_unified_mrom.json`<br>*(原失败留档 `*_v1_failed.json`)* | **KC-C1 PASS**（厄米误差 `0.00`/`1.25e-16`，反厄米边界对易恒等式 `4.33e-15`，总能漂移 `2.00e-15`）；**KC-C2 PASS**（$\Pi_\omega=20$ 最优 $\sigma_C^*=2.20$ 峰值 $T\cdot I_1=0.782, I_3=+0.785$，单一三体模型 5/5 实现全部四相） | 图 25 |

![图 23：Stage 18A 守恒荷 WAY–DFS 平滑相变、单量子无放大与全局 U(1) 噪声免疫（注：物理二项相干态有限边界核 $p_{\text{edge}}=2^{-N_F}$ 在 $N_F\ge 8$ 后迅速收敛至闭式塌缩曲线）](../../results_stage18/fig23_stage18a_way_dfs_and_collapse.png)
![图 24：Stage 18B 紧束缚自主时钟散射、条件透射四次方色散、锁存逆向过滤与 SQL/线性标度（含固定 $\omega_S=1.0$ 下的 $N_S=1,2$ 分块 $I_{\text{copy}}/H_S$ 标度）](../../results_stage18/fig24_stage18b_clock_habitable_and_filter.png)
![图 25：Stage 18C 三体统一时钟-参考系最优波包宽度、四相指纹与能带边缘精确度审计](../../results_stage18/fig25_stage18c_unified_four_phases.png)

---

### 预留接口（Stage 19 展望）
在 Stage 18A–18C 的全部 `[E2]` 解析定理通过上述精确数值检验后，Stage 19 将按路线 B 接入**局域自带热库（逆温 $\beta_O$）**，定量计算持久稳定能 $\Delta E_{\text{stab}} \sim N_R J_{\text{scr}}$ 经由局域热耗散排出时的熵产生界 $\Pi_{\text{th}} = \Sigma_O/(k_B I)$，以及有限尺寸介观隧道比 $\Pi_\beta = \beta_O\Delta E_{\text{tun}}$ 对“观察者适居带”边界的移动效应。
