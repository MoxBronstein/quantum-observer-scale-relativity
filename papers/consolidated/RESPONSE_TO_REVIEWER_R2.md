# 二审拦截项逐条闭环回复信（Point-by-Point Response to Reviewer · R2 Final Closure）

- **回应对象**：二审拦截清单——**3 项实质未闭环项（`R2-L1-A`, `R2-L1-B`, `R2-L1-C` + Stage 4 几何注记）**与 **5 项代码/图表/文档同步清扫（#1–#5）**
- **修订日期**：2026-12-24
- **核心原则**：延续方案 A **零新增物理假设**，逐行对齐源码、JSON 产物、全部受影响图表（重绘并视觉核验 `fig10`, `fig17`, `fig18`, `fig19`, `fig22`）及正文/导引文档。

---

## 一、三项实质未闭环项（R2-L1-A / B / C）逐条闭环

### 1. `R2-L1-A`：`sim_stage12` 光子迹反常能量标度、在壳 $F^2\equiv 0$ 与判据混用修正
- **全面接受并完成物理口径降格与重算**：
  1. 在 `sim_stage12_uhecr_liv_redteam.py` 与 `vol3` §2.1 中明确区分：**Fermi GRB 090510 实验红线为到达时间色散限制 $|dv/c|<3.5\times 10^{-18}$（作用于 `Hyp A`），而 `Hyp C` 检验的是吸收光深量级示意（不同物理判据）**；
  2. 明确指出对单个在壳平面波光子 $F_{\mu\nu}F^{\mu\nu}\propto \mathbf{E}^2-c^2\mathbf{B}^2\equiv 0$，单圈 QED 迹反常主要耦合于虚光子/双光子/外场背景，**不可直接当作单在壳光子的严格吸收光学厚度**；
  3. 同步报告未缩放参考值与**按 $(E_\gamma / m_N c^2)^2$ 保守缩放后的量级吸收示意**（JSON 与 `fig17` 均改用保守缩放值）：
     - Fermi GRB 090510（31 GeV）：未缩放 `2.28e-8` (`+7.64`) $\to$ 保守缩放 **`2.49e-5`（`+4.60`，示意，非色散）**；
     - LHAASO 1.4 PeV：未缩放 `1.42e-14` (`+13.85`) $\to$ 保守缩放 **`3.17e-2`（`+1.50`，示意，单光子 $F^2=0$）**；
  4. 明确注明 `Hyp B` 与 `Hyp C` 在 Auger $10^{20}\,\text{eV}$ 质子上完全重合（`op = 2.589e-3`, `+2.59`），`Test 6`（地球光钟）三假说同为 `+22.2` 无区分度，且 IceCube 1 PeV 中微子（$\sqrt{2 E_\nu E_\Lambda}=2.15\,\text{MeV}>2m_e c^2$）仅按**树图 $m_\nu^2$ 估算（未计电弱圈效应）**；`Hyp B` 光子项从 `30.0`（`PASS 精确为零!`）改为 JSON `null` 与热图标签 **`树图无耦合 (单圈未计)`**。

### 2. `R2-L1-B`：`sim_stage13` 准对易有色 Girsanov 近似定性与慢轨迹 #4 诚实标注
- **全面接受并同步修订代码、JSON、`fig18` 与 `vol2` §二**：
  1. 彻底撤回“精确 Adler–Bassi NMQSD”表述，在代码 docstring、JSON `method_note`、`fig18` Panel (c–d) 与 `vol2` §二中统一更名为**“忽略 $[H_E,L_E]\neq 0$ 非局域记忆泛函导数项 $\int_0^t C(t-s)L\frac{\delta|\psi_t\rangle}{\delta\eta_s}ds$ 的准对易有色 Girsanov 近似”**，并明示 `td_vs_matched_cptp` 是相对**等效速率马尔可夫 CPTP 参考主方程**而非精确非马尔可夫主方程；
  2. 在 `stage13_detectors_and_born.json` 中补齐 $\text{SE}(\bar{W})=\bar{W}\sqrt{1/N_{\text{eff}}-1/N}$ 与 $z(\bar{W}-1)$：`p0=0.25` 为 `1.0088 ± 0.0507 (+0.17σ)`，`p0=0.50` 为 `1.0099 ± 0.0450 (+0.22σ)`，`p0=0.75` 为 **`1.1969 ± 0.0837 (+2.35σ 偏离 1.0)`**；
  3. 修正 `fig18` Panel (b) 绿色注释框（彻底消除与居中游荡的第 4 条抽样轨 `+0.0331` 的正面矛盾），改写为：**“绝大多数轨迹锁定经典分支（$p_0=0.75$ 均值 $\langle|Z_S|\rangle=0.994$，五点 `0.988–0.994`，磁化 `0.81–0.85`；个别慢轨迹在 $t=2.0$ 仍处过渡区，如轨 #4: `+0.033`）”**；
  4. **Stage 4 几何边界补充注记**：在 `sim_stage13` JSON、`fig18` Panel (a, d)、`vol3` §2.2 与 `REVIEWER_GUIDE.md` §二 #11 中明确标注 `0.216 s` 为**立方相关胞 $r_\Lambda^3 = 6.26\times 10^{-13}\,\text{m}^3$（~6,263 囊泡/胞）**下的极端同向全相干下界，若改用球体 $\frac{4}{3}\pi r_\Lambda^3$ 或高斯核体积 $(4\pi r_\Lambda^2)^{3/2}$，该极端下界按比例分别再缩减 `4.19×` 或 `44.5×`。

### 3. `R2-L1-C`：`stage17` 块自助误差通胀传播进 Kapitza 主拟合 + Vinante 2017 拟合离散度披露
- **全面接受并在 `stage17_slot3b_vinante_audit.py`、`stage17_slot3b_vinante_audit.json`、`fig22` 与 `vol3` §1.2 完整入表**：
  1. 新增 `kapitza_n4_error_inflation_sensitivity` 完整敏感性表，定量证实：
     - 原 `Blin.pdf` (`0.85×`)：`chi2/10 = 16.37`，`S_F0 = -3.70 ± 2.63`，FC 95% $\le 2.25\,\text{aN}^2/\text{Hz}$ $\to$ Adler 中心 `-1.69` [淘汰]，下界 `-0.33` [淘汰]；
     - 块自助下界（$T<100\text{ mK}$ `7.31%` / 高温 `2.37%`）：`chi2/10 = 10.48`，`-3.22 ± 2.71`，FC 95% $\le 2.65$ $\to$ Adler 中心 `-1.62` [淘汰]，下界 `-0.26` [淘汰]；
     - 全点均匀 `1.5×` 通胀（对应块自助/i.i.d. 比值 `1.4–1.6×`）：`chi2/10 = 7.28`，`-3.70 ± 3.94`，FC 95% $\le 4.52$ $\to$ Adler 中心 `-1.39` [淘汰]，下界 `-0.03` [擦线]；
     - 块自助下界（$T<200\text{ mK}$ `7.31%` / 高温 `2.37%`）：`chi2/10 = 5.56`，`-1.04 ± 4.98`，FC 95% $\le 8.76$ $\to$ Adler 中心 `-1.10` [淘汰]，下界 **`+0.26` [未排除]**。
     **正文明确区隔**：Adler 中心（$10^{-8}\,\text{s}^{-1}$）在全部口径下稳健淘汰，但 Adler 下界（$4.4\times 10^{-10}\,\text{s}^{-1}$）对误差通胀高度敏感；
  2. 在 `stage17` JSON、`vol3` §1.2 与 `REVIEWER_GUIDE.md` D8 中补报 Vinante 2017 提取 `8/10` 个可分离点及其精确拟合离散度：**$\chi^2/\text{ndf}=15.34/6$（$p=0.018$），留一法 LOO $\chi^2=42.06/8$**。

---

## 二、五项“假闭环”同步清扫确认表（#1–#5）

| # | 文件位置 | 残余冲突 | R2 清扫验证结果 |
| :---: | :--- | :--- | :--- |
| **1** | `test_bistable_and_plot_stage6.py`、`replot_fig10.py`、`fig10_stage6_rse_master.png` | `test_bistable` 旧 `make_fig10()` 与真实 JSON 矛盾；磁盘 `fig10` 残留 `孤立=0`、`相对尺度`、`孤立重物不坍缩`、`对称透支定理` | 删除 `test_bistable` 内冗余绘图代码并统一委托 `replot_fig10.main()`；重绘 `fig10` 彻底清除 `孤立=0` / `相对尺度` / `孤立重物不坍缩`，改标 **`有限尺寸 (N_E=6) 介观隧道效应`** 与 `已删冗余 η≤1 开关`（视觉复核通过） |
| **2** | `sim_stage14_ghosts_ppn_cc_and_cmb.py`、`plot_stage14_deep_frontiers.py` (`fig19`) | docstring 残余 `0.16 eV`；JSON 残余 `"ls_upper_bound_um": 20.0`；`fig19` Panel (b) 宣称“唯一导出指数流逝率” | docstring 改为 `0.0317 eV`；JSON 更新为 `"ls_upper_bound_um_stage16_E1_exact": 35.82`（引用阶段 16）；重绘 `fig19` Panel (a) 标明阶段 16 上限 `35.8 μm`，Panel (b) 改为“外设指数度规对照（Yilmaz 1958 型 `[E4]`，强场无视界处与 GR 分叉，非第一性导出）”（视觉复核通过） |
| **3** | `sim_stage12_uhecr_liv_redteam.py`、`plot_stage12_uhecr_liv.py` (`fig17`) | docstring/打印残余 `proper-time covariant` / `6/6 PASSED`；热图渲染 `PASS (精确为零!)` | 全面清理文案并重绘 `fig17`：显式标注 $u^\mu_{\text{CMB}}$ 截断、`树图无耦合 (单圈未计)` 与 `+4.6 / +1.5 (示意) [保守缩放, 非色散]`（视觉复核通过） |
| **4** | `RESPONSE_TO_REVIEWER_R1.md`、`vol3` §1.2、`stage17_slot3b_vinante_audit.py` | lag-1 ACF 误写为 `+0.574/+0.574/+0.581`；`2.47` 换算值误写 `2.24e-10 / 8.34e-12`；注释误写 `200 resamples` / `10 pts` | 全部逐位对齐 JSON 精确值：**`+0.574, +0.569, +0.582`**、**`2.25e-10 / 8.35e-12`**、**`150 resamples`** 与 **`8 separable pts`** |
| **5** | `REVIEWER_GUIDE.md` §4.2、`plot_stage13_detectors_and_born.py` (`fig18`) | 索引表阶段 10–11、14 仍指 `vol3 §三`；`fig18` Panel (a) 未绘 Stage 4 `[0.216, 1,355] s` 区间 | 索引表已精确更正指向 `REDTEAM_GRAVITY_POSTMORTEM.md` §二；`fig18` Panel (a) 已绘制 Stage 4 立方胞 $r_\Lambda^3$ 同向相干区间 `[0.22, 1.4e3] s` 与图例（视觉复核通过） |

---

## 三、一键复核命令（PowerShell 5.1）

```powershell
$py  = 'D:\AgentTools\venvs\modeling\Scripts\python.exe'
$dir = 'd:\AgentTools\personal-regime-sim\quantum-observer-phase-sim'

& $py "$dir\sim_stage12_uhecr_liv_redteam.py"
& $py "$dir\sim_stage13_detectors_and_born_nmqsd.py"
& $py "$dir\sim_stage14_ghosts_ppn_cc_and_cmb.py"
& $py "$dir\stage17_slot3b_vinante_audit.py"
& $py "$dir\replot_fig10.py"
& $py "$dir\plot_stage12_uhecr_liv.py"
& $py "$dir\plot_stage13_detectors_and_born.py"
& $py "$dir\plot_stage14_deep_frontiers.py"
& $py "$dir\plot_stage17_slot3b_vinante.py"
```
