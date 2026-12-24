# 一审意见逐条回复信（Point-by-Point Response to Reviewer · R1）

- **回应对象**：《分层审校意见书（`level_1_3.md`，2026-12-24）》全部 **Level 1（#1–#9）**、**Level 2（#1–#3）** 与 **Level 3（3.1–3.2）** 意见
- **修订日期**：2026-12-24
- **核心修订原则（方案 A · 零新增假设）**：**本轮修订严格不引入任何新的特设物理假设或外部理论补丁**。我们对审稿人指出的全部 9 项 Level 1 问题逐一在源代码与原始数据中完成了独立复核，确认 **9/9 全部属实**，并全部通过“物理/数值/数据代码硬修复 + 诚实降格与撤回 + 统计口径升级 + 奥卡姆剃刀剪枝与拆卷隔离”完成彻底销项。

---

## 一、总览销项矩阵

| 审稿条款 | 性质分类 | 处置方式（零新增假设） | 已修订代码 / 数据 / 图表 / 文档 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **L1 #1** | $\beta=0$ FDT 与时钟介导引力冲突 | **正式撤回**时钟-引力动力学绑定，写入 $\chi_C(t)\equiv 0$ 禁行推论并隔离引力 EFT | `vol2` §三、`vol3` 摘要、`REDTEAM_GRAVITY_POSTMORTEM.md` §一、`fig19` | **已销项** |
| **L1 #2** | 相对论坍缩禁行定理 & QED 迹反常 & `stage12` 缺陷 | **撤回**“严格洛伦兹协变 / 光子严格零色散”；重写 `sim_stage12` 补齐质子静系通量因子 $\gamma_L$、加入单圈 QED 迹反常、删除 `* 1e6` | `sim_stage12_uhecr_liv_redteam.py`、`stage12_uhecr_liv_redteam.json`、`fig17`、`vol3` §2.1、`REVIEWER_GUIDE.md` | **已销项** |
| **L1 #3** | 公式 2–4 缺 $\hbar$、公式 8 缺质量归一化、`stage15` 旧注释 | 补齐 SI $\hbar$ 与 $\int\rho\,d^3x = m_{\text{eff}}$ 声明；修正 `stage15` 第 56 行注释为 `15.088340` | `REVIEWER_GUIDE.md` §4.1、`stage15_slot3a_xenon_audit.py`、`vol1` §3.2、`vol3` §1.1–1.2 | **已销项** |
| **L1 #4** | $\beta\ge 0.3$ 猫基态泵浦为小尺寸隧道伪影 | **降格**为 $N_E=6$ 有限尺寸介观隧道效应，显式说明 $N\to\infty$ 下 $\Delta E\sim e^{-cN}\to 0$；统一代码注释 | `test_bistable_and_plot_stage6.py`、`vol1` 摘要 & §3.2 | **已销项** |
| **L1 #5** | `stage13` 球形状因子奈奎斯特混叠 + Stage 4 相干胞 + 有色 NMQSD 权重塌缩 | 改用精确小位移闭式 + 分块 `scipy.integrate.quad` 重算；补齐 Stage 4 相干胞区间；Part B 升级为精确离散平移 Girsanov 采样并报告 $N_{\text{eff}}$ 与 `TD` | `sim_stage13_detectors_and_born_nmqsd.py`、`stage13_detectors_and_born.json`、`fig18`、`vol2` §二、`vol3` §2.2 | **已销项** |
| **L1 #6** | `vinante2020_extracted_raw_data.json` 数组错位 | 修复 `extract_slot3b_vinante_data.py` 块索引为 `[0, 3, 6]` 并按中翼中位数排序 + 加运行时点数与中位数断言，重新导出 JSON | `extract_slot3b_vinante_data.py`、`vinante2020_extracted_raw_data.json` | **已销项** |
| **L1 #7** | Vinante 2020 10 点线性 LOO 失效 + PSD 残差自相关 | **弃用** `1.18 aN^2/Hz`，升格全 14 点 Kapitza $n=4$ `2.25 aN^2/Hz`（`2.05–2.47`）为主界限；补齐 lag-1 ACF 与移动块自助误差 `1.91%–7.31%` | `stage17_slot3b_vinante_audit.py`、`stage17_slot3b_vinante_audit.json`、`fig22`、`vol3` §1.2、`REVIEWER_GUIDE.md` D8 | **已销项** |
| **L1 #8** | Eöt-Wash 2007 `~16%` 标定差 & XENON `5%` 先验/高能占比 | 在表注与导引文档中显式披露 Eöt-Wash 2007 的 `15.9%–17.9%` 几何标定偏紧、XENON `1–30 keV` GRW 排除对 $\sigma_b=5\%$ 先验的依赖及 `bare` 7–30 keV 占 `~49%` 积分 | `vol3` §1.1 & §三、`REVIEWER_GUIDE.md` D4–D6 | **已销项** |
| **L1 #9** | `sim_stage14` Exp 4 硬编码循环论证 | **彻底删除** `eps_seesaw` 与 `1e-10` 硬编码表及“6/6 全胜”宣称；同步更新 `AUDIT_ASSUMPTION_CREEP.md` #8/#9 | `sim_stage14_ghosts_ppn_cc_and_cmb.py`、`stage14_deep_frontiers.json`、`fig19`、`REDTEAM_GRAVITY_POSTMORTEM.md`、`AUDIT_ASSUMPTION_CREEP.md` | **已销项** |
| **L2 #1–#3** | 全息点不可区分性 / 5Q 模拟边界 / $N_C\le 7$ 外推边界 | 全部在卷二、卷三显眼位置添加清晰适用边界声明 | `vol2` 摘要 & §三、`vol3` 摘要 & §四、`REVIEWER_GUIDE.md` | **已销项** |
| **L3.1–3.2** | 7 层组件剪枝与拆卷隔离 | **删除**冗余 $\eta\le 1$ 硬开关（`A3`）与 Exp 4 硬编码（`A7`）；将引力 EFT 整体隔离至 `REDTEAM_GRAVITY_POSTMORTEM.md` 并给出四分拆卷蓝图 | `REDTEAM_GRAVITY_POSTMORTEM.md`、`vol1`–`vol3`、`README_CONSOLIDATED.md` | **已销项** |

---

## 二、Level 1 硬伤逐条详答（#1–#9）

### L1 #1：$\beta=0$ 无信号律与“时钟介导引力”的涨落-耗散定理（FDT）冲突
- **审稿意见复核**：完全正确。在 $\beta=0$ 无限温对称态下，$\chi_C(t) = -i\theta(t)\langle[\hat{O}_C(t),\hat{O}_C(0)]\rangle_{\beta=0} \equiv 0$，时钟浴的线性响应推迟极化率严格恒为零，从第一性原理上不可能介导两质量体间的保守静态吸引势 $V(r)=-GMm/r$。
- **零新增假设处置**：
  1. 在 `vol2_clock_emergence_born_rule_and_signal_locality.md`（摘要与 §三）中正式写入该 FDT 禁行推论，明示 $\beta=0$ 浴仅产生无力的纯高斯退相干；
  2. 彻底切断全系列中“退相干时钟浴直接诱导牛顿引力”的统一表述，并将原第三卷引力 EFT 内容剥离至独立复盘附记 `REDTEAM_GRAVITY_POSTMORTEM.md`（§一直接将 FDT 禁行定理与阶段 16 Eöt-Wash $31.5\sigma$ 证伪并列为双重否定判决）。

### L1 #2：相对论坍缩禁行定理、QED 单圈迹反常与 `sim_stage12` 修正
- **审稿意见复核**：完全正确。闵可夫斯基度规下的正定紫外截断 $e^{-\omega^2\tau_\Lambda^2 - \mathbf{k}^2 r_\Lambda^2}$ 必然通过优先参考系 $u^\mu_{\text{CMB}}$ 显式破缺洛伦兹不变性；麦克斯韦电磁场在量子单圈存在共形迹反常 $T^\mu{}_\mu = \frac{\alpha_{\text{EM}}}{6\pi}F_{\mu\nu}F^{\mu\nu}\neq 0$；原 `sim_stage12` 在 `Hyp C` 漏乘了质子静系热浴通量的洛伦兹增强因子 $\gamma_L$，且 `Test 6` 含有无物理出处的硬编码 `* 1e6`。
- **代码与文本修复**：
  1. 在 `sim_stage12_uhecr_liv_redteam.py` 中为 `Hyp C` 补齐静系热浴通量因子 $\gamma_L$（与实验室时间膨胀 $1/\gamma_L$ 精确抵消）、为光子检验加入 1-loop QED 迹反常平方因子 $(\alpha_{\text{EM}}/6\pi)^2 = 1.50\times 10^{-7}$、并删除 `Test 6` 的 `* 1e6`；
  2. 重跑结果（`results_stage12/stage12_uhecr_liv_redteam.json` 与重绘 `fig17`）：
     - Pierre Auger $10^{20}\,\text{eV}$ 质子（50 Mpc）：`Hyp C` 光深由错误值 `2.4e-14` 修正为 **`2.589e-3`**，安全余量由 `+13.6` 诚实下修为 **`+2.59`**；
     - 蟹状星云 1 PeV 电子：`Hyp C` 修正为 **`+16.26`**；IceCube 1 PeV 中微子：修正为 **`+21.71`**；
     - Fermi GRB 090510 与 LHAASO 1.4 PeV 光子：由“严格零色散 (`+30.0`)”修正为有限余量 **`+7.64`** 与 **`+13.85`**；
     - 地球光钟 CMB 各向异性：删除 `* 1e6` 后 `Hyp A/B/C` 一致为 **`+22.19`**；
  3. 在 `vol3` §2.1 与 `REVIEWER_GUIDE.md` §二 #9 中正式撤回“严格洛伦兹协变”与“光子严格零色散”表述，明示 $u^\mu_{\text{CMB}}$ 破缺与 QED 迹反常。

### L1 #3：量纲与质量归一化声明补齐、`stage15` 陈旧注释修正
- **审稿意见复核**：完全正确。
- **修复内容**：
  1. 在 `REVIEWER_GUIDE.md` §4.1 为公式 2、3、4 显式补齐 SI 单位制下的 $\hbar$ 因子（$(E_j-E_i)^2\tau_{\text{mem}}^2/(4\hbar^2)$、$\gamma_{\text{der}} = (\lambda_{\text{clk}}^2/\hbar^2)\int dt\langle\hat{O}_C(t)\hat{O}_C(0)\rangle_C$、$-\frac{i}{\hbar}H_{\text{det}}\,dt$），并说明玩具仿真取 $\hbar=1$；
  2. 为公式 8 显式补齐质量密度归一化条件 $\int \rho(\mathbf{x})\,d^3x = m_{\text{eff}}$（$\tilde{\rho}(\mathbf{q})$ 量纲 $\text{kg}$，保证右端严格为 $\text{N}^2\cdot\text{Hz}^{-1}$）；
  3. 核验 `stage15_slot3a_xenon_audit.py` 运行时精确值为 `PREF_UNIT_CSL_TYR = 15.088340`，并将第 56 行陈旧注释 `# ~14.871` 修正为 `# 15.088340`。

### L1 #4：“对称透支截断定律（$\beta=0$）”降格为有限尺寸（$N_E=6$）介观隧道效应
- **审稿意见复核**：完全正确。在宏观极限 $N\to\infty$ 下，双稳态势阱隧道劈裂 $\Delta E = E_1 - E_0 \sim e^{-cN} \to 0 \implies \beta\Delta E \to 0$，有限温热浴将系统锁定在各自经典势阱内而非泵浦进对称猫态；$N_E=6$ 处看到的现象确系 $\Delta E = O(1)$ 的有限尺寸隧道效应，且原 `test_bistable_and_plot_stage6.py` 头部注释与正文矛盾。
- **修复内容**：
  1. 全面更新 `vol1_empirical_audits_and_collapse_bounds.md`（摘要与 §3.2），将其正式降格为**“有限尺寸（$N_E=6$）介观双稳态系统的对称透支效应”**，并清晰写出 $N\to\infty$ 宏观经典极限的精确退化机制；
  2. 同步修正 `test_bistable_and_plot_stage6.py` 顶部 docstring，彻底消除代码注释与正文矛盾。

### L1 #5：`sim_stage13` 球形状因子奈奎斯特混叠、Stage 4 相干胞区间与有色 NMQSD Girsanov 校验
- **审稿意见复核**：完全正确！独立检查证实，原 1200 点等距网格在 Stage 5（$R=31\,\mu\text{m}, r_c=100\text{ nm}$）处步长相位增量 $\Delta(kR)=3.10\text{ rad}$，导致严重的混叠失真；同时原未平移有色 Adler–Bassi NMQSD 存在严重对数正态权重塌缩（$N_{\text{eff}}/4000 \approx 1.1\text{–}1.7\%$，系综迹距离高达 `0.84`）。
- **零新增假设修复（`sim_stage13_detectors_and_born_nmqsd.py`、`stage13_detectors_and_born.json`、`fig18`）**：
  1. **Part A 无混叠积分**：对 $\Delta x/r_c < 10^{-3}$ 使用精确解析小位移极限公式，对一般 $\Delta x$ 采用按振荡周期分块的自适应 `scipy.integrate.quad`（零混叠）。**关键数值修正**：Stage 5（1 nJ 硅片焦耳热膨胀）坍缩耗时由旧版混叠值 `59.4 s` / `1.2e3 s` 修正为精确值 **`3.63 s`（$85.6\,\mu\text{m}$）** / **`4.74e+03 s`（$100\,\text{nm}$）**；其余 6 级全部复核精确。
  2. **Part A Stage 4 相关胞相干区间**：对 $1\,\text{mm}^3$ 皮层中 $10^7$ 突触囊泡（约 1,596 个 $(85.6\,\mu\text{m})^3$ 相关胞，每胞约 6,263 个囊泡）新增精确相干/无规双界：**`t ∈ [0.216 s (胞内同向相干), 1,355.4 s (随机无规)]`**。
  3. **Part B 有色 NMQSD 精确离散平移 Girsanov 采样**：在不引入任何新物理假设的前提下，对离散高斯 OU 增量施加严格 $\mathcal{F}_k$-适应的 Girsanov 漂移平移 $z_{\text{raw}}=z_{\text{sim}}+s_k$（配合精确离散 Radon–Nikodym 导数 $\ln(dP_{\text{raw}}/dP_{\text{sim}})=\sum_k(-s_k z_{\text{sim},k}-\frac{1}{2}s_k^2)$、精确离散中点 OU 方差增量与 $L_E$ 本征基精确矩阵指数，$g_{\text{col}}=0.35, 6,000$ 轨迹）：
     - $p_0=0.25$：`0.2384 ± 0.0225`（$z=-0.51\sigma$），鞅均值 **`1.009`**，**$N_{\text{eff}}=371/6000$（`6.2%`）**，$\langle|Z_S|\rangle=0.9811$，**`TD = 0.0640`**；
     - $p_0=0.50$：`0.5167 ± 0.0232`（$z=+0.72\sigma$），鞅均值 **`1.010`**，**$N_{\text{eff}}=465/6000$（`7.7%`）**，$\langle|Z_S|\rangle=0.9800$，**`TD = 0.0628`**；
     - $p_0=0.75$：`0.7493 ± 0.0308`（$z=-0.02\sigma$），鞅均值 **`1.197`**，**$N_{\text{eff}}=198/6000$（`3.3%`）**，$\langle|Z_S|\rangle=0.9851$，**`TD = 0.0867`**。
     迹距离 `TD` 较旧版未平移采样改善一个数量级（`0.84 → 0.063–0.087`），且所有诊断指标完整入表入图。

### L1 #6：`vinante2020_extracted_raw_data.json` 数组错位 bug
- **审稿意见复核**：完全正确。旧版 `extract_slot3b_vinante_data.py` 对 9 个矢量块按 `max(S)` 降序排序，误把 1000 mK 面板的 3 个笔画块全部选出（其中 2 个是误差帽）。
- **修复内容**：重写 `extract_slot3b_vinante_data.py` 的块选择逻辑，严格取数据主块 `[0, 3, 6]` 并按中翼区间 `3530.5–3532.0 Hz` 的中位数升序映射至 `30mK / 200mK / 1000mK`，加入运行时点数与中位数断言（`30mK`: 568 点, `1.387e-12`；`200mK`: 658 点, `2.308e-12`；`1000mK`: 658 点, `8.656e-12`），已重新生成干净的 `results_stage17/vinante2020_extracted_raw_data.json`。

### L1 #7：Vinante 2020 线性外推 LOO 失效与原始 PSD 残差自相关
- **审稿意见复核**：完全正确。10 点高温线性拟合的留一法验证失效（$\chi^2_{\text{LOO}}=24.53/10$），且 `fig2.pdf` 频域 PSD 拟合的对数残差存在强 lag-1 自相关（`0.57–0.58`），i.i.d. 误差棒偏乐观。
- **修复内容（`stage17_slot3b_vinante_audit.py`、`stage17_slot3b_vinante_audit.json`、`fig22`、`vol3` §1.2）**：
  1. **弃用 `1.18 aN^2/Hz` 作为主界限**，正式将保留全部 14 温区点的两热浴 Kapitza $n=4$ 上限 **`2.25 aN^2/Hz`**（$n=3\text{–}6$ 稳健带 **`2.05–2.47 aN^2/Hz`**）升格为主 `[E1]` 界限：
     - `100 nm`：$\lambda < \mathbf{2.05\times 10^{-10}\,\text{s}^{-1}}$（较 2017 收紧 `77.1×`，以 `62.7×` 否决 2017 伪超额，Adler 中心 `-1.69`、下界 `-0.33`）；
     - `140 nm` 布拉格极小 `1.46e-10`、`300 nm` 隆起 `3.64e-10`、`10 μm` 整体极小 `1.17e-12`；
     - `$r_\Lambda = 85.56\,\mu\text{m}$`：$\lambda < \mathbf{7.60\times 10^{-12}\,\text{s}^{-1}}$ $\implies$ 精确 `[E1]` 余量 **`+7.06`**（$n=3\text{–}6$ 范围 `+7.02` 至 `+7.10`）；
  2. 在脚本与正文中显式标注 $\sigma_{B,\text{iid}}$ 为 i.i.d. 下界，并计算报告精确 lag-1 残差自相关（**`+0.574, +0.569, +0.582`**）及移动块自助重采样（块长 $L=10$, 150 次）误差：`30 mK` `±7.31%`（`5.15e-21`）、`200 mK` `±2.37%`（`1.55e-20`）、`1000 mK` `±1.91%`（`8.77e-20`）。（注：关于二审拦截的 3 项深度未闭环项与 5 项同步清扫，详见 [**`RESPONSE_TO_REVIEWER_R2.md`**](RESPONSE_TO_REVIEWER_R2.md)。）

### L1 #8：Eöt-Wash 2007 `~16%` 几何标定误差与 XENON 1–30 keV 先验/高能区披露
- **审稿意见复核**：完全正确。
- **修复内容**：
  1. 在 `vol3` §三表注与 `REVIEWER_GUIDE.md` D6 中显式标注 Eöt-Wash 2007 单谐波 $21\omega$ 平行板近似的 $\alpha_{95}(r_\Lambda)=0.153$ 较官方 `0.186` 偏紧约 **`15.9%–17.9%`**，并说明联合精界限由标定误差 `0.02%–0.30%`（汤川交叉验证偏差 `1.5%`）的新版 2020 主导；
  2. 在 `vol3` 表 1 脚注、§1.1 及 `REVIEWER_GUIDE.md` D4/D5 中显式声明：1–30 keV `atom_cancel` 模式排除 GRW（`2.78e-17 s^-1`）明确依赖 $\sigma_b = 5\%$ 本底高斯先验（完全放开 `free_b` 退化至 `8.96e-17`），且 `bare` 模板在 7–30 keV 仍含约 `49%` 信号积分（高能区非严格无信号边带）。

### L1 #9：彻底删除 `sim_stage14` Exp 4 硬编码循环论证并更新 `AUDIT_ASSUMPTION_CREEP.md`
- **审稿意见复核**：完全正确。
- **修复内容**：
  1. 在 `sim_stage14_ghosts_ppn_cc_and_cmb.py` 中彻底删除 Exp 4 硬编码的 `eps_seesaw` 与 `1e-10` PPN 预言及“6/6 全胜”表格，仅保留 6 项外部实验红线参考值并显式标记 `"status": "REMOVED_CIRCULAR_HARDCODING"`；重跑生成 `results_stage14/stage14_deep_frontiers.json`；
  2. 重绘 `fig19` Panel (d)，将原循环条形图替换为明确的 R1 红队复盘与 Exp 4 清零声明框；
  3. 同步将 `AUDIT_ASSUMPTION_CREEP.md` #1、#6–#9 全部更新至阶段 17 + R1 最新口径（5 大 `[E1]` 数据集、Eöt-Wash 精确 $l_s \le 35.8\,\mu\text{m}$ / `31.5σ` 排除、删除 $\eta\le 1$ 与 Exp 4）。

---

## 三、Level 2 适用边界声明逐条回应（#1–#3）

1. **L2 #1（零参全息坍缩点的可证伪性边界）**：已在 `vol3` 摘要顶部设立加粗声明框——明确声明在全部已完成坍缩/退相干实验与未来 MAQRO 上，该参考点与标准幺正量子力学**观测不可区分**，庞大的正余量仅代表“未被排除”而非正面证据；唯一触及该尺度的短程引力通道已遭 `[E1]` Eöt-Wash 以 `31.5σ` 证伪。
2. **L2 #2（5Q/4Q 超导芯片协议的物理对象边界）**：已在 `vol3` 摘要声明框与 §四开篇明确界定该协议属于**在量子处理器上人工编译并模拟有限比特玩具哈密顿量的量子模拟实验（`[E2]` 硬件复现）**，与探测宇宙背景时钟场无关。
3. **L2 #3（有限尺寸标度外推的有效域边界）**：已在 `vol2` 摘要与 §三显式声明 $D_{\text{FTL}} = 0.217\,d_C^{-0.368}$ 仅在 **$N_C\in[2,7]$ 且严格 $\beta=0$** 上数值验证有效，向 $N_C\sim 10^{122}$ 的外推仅为启发式量级估计，未涵盖任意微弱非零逆温 $\beta_{\text{eff}}>0$ 的宇宙学容忍界限。

---

## 四、Level 3 奥卡姆剃刀剪枝与拆卷隔离（3.1–3.2）

1. **直接删除两项最典型冗余/循环组件**：彻底删除 `A3`（冗余 $\eta\le 1$ 硬开关）与 `A7` 中 `stage14` Exp 4 硬编码 PPN/CMB 宣称。
2. **整块拆卷隔离**：将原第三卷中全部推测性/已证伪的引力 EFT 内容（`A4`–`A7`）整体剥离至独立复盘附记 [**`REDTEAM_GRAVITY_POSTMORTEM.md`**](REDTEAM_GRAVITY_POSTMORTEM.md)，使第三卷回归三大 `[E1]` 跨代原始数据重算与诚实探测器/LIV 边界；同时在 [**`README_CONSOLIDATED.md`**](README_CONSOLIDATED.md) §二 固化了面向后续公开的**四份零交叉污染独立发表拆卷蓝图**（论文 1 优先独立发表三大 `[E1]` 跨代数据重算，完全剥离 RSE-Clock 假说）。

---

## 五、审稿人一键独立复核命令清单（Windows PowerShell 5.1）

```powershell
$py  = 'D:\AgentTools\venvs\modeling\Scripts\python.exe'
$dir = 'd:\AgentTools\personal-regime-sim\quantum-observer-phase-sim'

# 1. 验证 L1 #2 (Stage 12 修正通量与 1-loop QED 迹反常)
& $py "$dir\sim_stage12_uhecr_liv_redteam.py"

# 2. 验证 L1 #5 (Stage 13 无混叠球形状因子 + 离散平移 Girsanov NMQSD)
& $py "$dir\sim_stage13_detectors_and_born_nmqsd.py"

# 3. 验证 L1 #9 (Stage 14 Exp 4 循环硬编码已清除)
& $py "$dir\sim_stage14_ghosts_ppn_cc_and_cmb.py"

# 4. 验证 L1 #6 & #7 (Stage 17 JSON 断言修复 + Kapitza n=4 主界限 + 块自助 PSD 误差)
& $py "$dir\extract_slot3b_vinante_data.py"
& $py "$dir\stage17_slot3b_vinante_audit.py"
```
