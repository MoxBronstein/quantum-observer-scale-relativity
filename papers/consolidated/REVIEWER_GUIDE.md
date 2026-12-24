# 审稿人客观锚点导引文档（Reviewer Guide）

> **文档路径**：`d:\AgentTools\personal-regime-sim\quantum-observer-phase-sim\papers\consolidated\REVIEWER_GUIDE.md`  
> **覆盖范围**：统合版核心三卷（`vol1`–`vol3`）及对应阶段 1–17 全部代码、数据与图表。  
> **编写约束**：仅列出客观锚点（符号与单位制、显性假设清单、数据与统计口径、核心公式与代码/文件索引），不含结论辩护或合理性论证。

---

## 一、核心符号与单位制表

本项目在微观量子多体玩具仿真（阶段 1、4–8、10 实验 1–2、13B）中采用**无量纲自然单位制（$\hbar = 1$）**，在真实实验重算、跨尺度界限、引力与天体物理计算（阶段 2、3、9–12、13A、14–17）中采用 **国际单位制 SI（CODATA 2018/2022）**，能谱与部分天体物理输出辅助使用 $\text{eV}/\text{keV}/\text{meV}$ 与 $\text{fN}\cdot\text{m}$、$\text{aN}^2/\text{Hz}$、$\text{tonne}\cdot\text{yr}$。

### 1.1 基础物理常量（SI 口径）

| 符号 | 定义 | 数值 | 单位 |
| :--- | :--- | :--- | :--- |
| $\hbar$ | 约化普朗克常数 | $1.054571817\times 10^{-34}$ | $\text{J}\cdot\text{s}$ |
| $c$ | 真空光速 | $2.99792458\times 10^{8}$ | $\text{m}\cdot\text{s}^{-1}$ |
| $G$ | 牛顿引力常数 | $6.67430\times 10^{-11}$ | $\text{m}^3\cdot\text{kg}^{-1}\cdot\text{s}^{-2}$ |
| $k_B$ | 玻尔兹曼常数 | $1.380649\times 10^{-23}$ | $\text{J}\cdot\text{K}^{-1}$ |
| $\alpha_{\text{EM}}$ | 精细结构常数 $e^2/(4\pi\varepsilon_0\hbar c)$ | $1/137.035999084$ | 无量纲 |
| $m_0$（或 $m_N$） | 参考核子质量（$1\,\text{u}$） | $1.6605390666\times 10^{-27}$ | $\text{kg}$ |
| $N_A$ | 阿伏伽德罗常数 | $6.02214076\times 10^{23}$ | $\text{mol}^{-1}$ |
| $\Phi_0$ | 磁通量子 $h/(2e)$ | $2.067833848\times 10^{-15}$ | $\text{Wb}$ |
| $\tau_P, E_P, l_P$ | 普朗克时间 / 能量 / 长度 | $5.391\times 10^{-44}\,\text{s}$；$1.221\times 10^{19}\,\text{GeV}$；$1.616\times 10^{-35}\,\text{m}$ | $\text{s},\ \text{GeV},\ \text{m}$ |
| $\rho_\Lambda$ | 观测暗能量密度（Planck 2018 口径） | $\approx (2.3064\,\text{meV})^4/(\hbar c)^3$ | $\text{J}\cdot\text{m}^{-3}$ |

### 1.2 量子测量、信息论与多体玩具模型符号（无量纲 $\hbar=1$）

| 符号 | 定义 | 量纲 / 单位 | 出现卷册与阶段 |
| :--- | :--- | :--- | :--- |
| $N_E, N_C, N_M$ | 环境（探测器）比特数 / 物理时钟比特数 / 物质源比特数 | 无量纲（整数） | 卷一、二、三（阶段 1, 4–8, 10） |
| $d_C = 2^{N_C}$ | 物理时钟希尔伯特空间维度 | 无量纲 | 卷二（阶段 7, 8） |
| $S_{\text{LF}}$ | 局域友好性（Local Friendliness）CHSH 型关联量 | 无量纲（经典界 $\le 2$） | 卷一（阶段 1） |
| $V, \|\Lambda\|$ | 系统-朋友态可见度 / 环境态交叠模长 $\|\langle\mathcal{E}_1\|\mathcal{E}_0\rangle\|$ | 无量纲 $[0, 1]$ | 卷一（阶段 1） |
| $I(S:E_k), I_{\text{tot}}, I_1$ | 系统与 $k$ 个环境片段的量子互信息 / 总互信息 / 单比特互信息 | $\text{bit}$（$\log_2$） | 卷一、二（阶段 1, 4–7） |
| $R_\delta$ | 量子达尔文冗余度（以信息亏缺阈值 $\delta=0.1$ 定义） | 无量纲 | 卷一（阶段 1, 4–6） |
| $I_3(A:B:C)$ | 三体互信息 $I(A:B)+I(A:C)-I(A:BC)$ | $\text{bit}$（$\log_2$） | 卷一、二（阶段 1–7, 9） |
| $\gamma_c$ | 玩具主方程中的有效坍缩/退相干速率参数 | 无量纲（$1/t$） | 卷一、二（阶段 4–7, 13B） |
| $\tau_{\text{mem}}$ 或 $\tau_C$ | 玻尔频域滤波记忆时间 / 时钟关联时间 | 无量纲（玩具）或 $\text{s}$（SI） | 卷一、二、三（阶段 6–8, 13–15） |
| $\beta$ | 玻尔频域滤波非对称逆温参数（$\beta=0$ 为对称窗） | 无量纲（$1/E$） | 卷一、二（阶段 6–8, 13B） |
| $\lambda_{\text{clk}}, \omega_c$ | 闭宇宙系统-时钟耦合强度 / 时钟能带宽度 | 无量纲（$E$） | 卷二（阶段 7, 8） |
| $D_{\text{FTL}}$ | 爱丽丝单边约化密度矩阵在鲍勃局域操作前后的迹距离 $\frac{1}{2}\|\rho_A^{(1)}-\rho_A^{(2)}\|_1$ | 无量纲 $[0, 1]$ | 卷一、二（阶段 5, 6, 8, 9） |
| $\epsilon_{\text{NL}}$ | 状态依赖非线性坍缩速率的扰动系数 | 无量纲 | 卷二（阶段 8） |
| $t_{\text{Heis}} = d_C/\omega_c$ | 有限时钟海森堡时间 | 无量纲（$t$） | 卷二（阶段 8） |
| $dW_t$ | 实维纳过程增量（$\mathbb{E}[dW_t]=0,\ \mathbb{E}[dW_t^2]=dt$） | $t^{1/2}$ | 卷二（阶段 13B） |

### 1.3 坍缩模型、时钟场论、引力与实测统计符号（SI 与实验口径）

| 符号 | 定义 | 量纲 / 单位 | 出现卷册与阶段 |
| :--- | :--- | :--- | :--- |
| $\lambda_{\text{CSL}}$（或 $\lambda$）, $r_C$ | 连续自发定域化（CSL）单核子坍缩率 / 空间关联长度 | $\text{s}^{-1}$, $\text{m}$ | 卷三（阶段 9–17） |
| $\gamma_1, r_c, \tau_C$ | RSE-Clock 单核子基准坍缩率 / 空间关联长度 / 时间截断 | $\text{s}^{-1}$, $\text{m}$, $\text{s}$ | 卷三（阶段 9–17） |
| $E_\Lambda, \tau_\Lambda, r_\Lambda, \gamma_{\text{holo}}$ | 暗能量时钟基准能量 $2.3064\,\text{meV}$ / 时间 $0.2854\,\text{ps}$ / 长度 $85.56\,\mu\text{m}$ / 速率 $6.619\times 10^{-19}\,\text{s}^{-1}$ | $\text{meV}$, $\text{ps}$, $\mu\text{m}$, $\text{s}^{-1}$ | 卷三（阶段 10–17） |
| $R_0$ | Diósi–Penrose（DP）核子质量密度高斯涂抹半径（区分高斯惯例 $(2\pi R_0^2)^{-3/2}e^{-r^2/(2R_0^2)}$ 与 Donadi 惯例 $(\pi R_0^2)^{-3/2}e^{-r^2/R_0^2}$，$R_{0,\text{Donadi}}=\sqrt{2}R_{0,\text{Gauss}}$） | $\text{m}$ | 卷三（阶段 9, 15） |
| $T^\mu{}_\mu$ | 物质能动张量之迹（$\eta_{\mu\nu}T^{\mu\nu}$） | $\text{J}\cdot\text{m}^{-3}$ | 卷三（阶段 12, 13A） |
| $N(\mathbf{x}), \Phi(\mathbf{x})$ | 局域时钟节拍因子（lapse）/ 牛顿引力势 | 无量纲 / $\text{m}^2\cdot\text{s}^{-2}$ | 卷三（阶段 10, 11, 14） |
| $\gamma_{\text{PPN}}, \beta_{\text{PPN}}$ | 一阶 / 二阶参数化后牛顿（PPN）参数 | 无量纲 | 卷三（阶段 10, 14） |
| $l_s$（或 $M_s = \hbar c/l_s$） | 无鬼无穷导数引力（IDG）传播子 $e^{-k^2 l_s^2}/k^2$ 的非局域长度（能量）尺度 | $\text{m}$（$\text{meV}$） | 卷三（阶段 14, 16） |
| $\alpha, \lambda$（引力） | 短程牛顿反平方律偏离的汤川耦合强度 / 力程 | 无量纲, $\text{m}$ | 卷三（阶段 11, 14, 16） |
| $\alpha_{\text{clock}}$ | 固定在 $\lambda = r_\Lambda = 85.56\,\mu\text{m}$ 处的附加汤川强度 | 无量纲 | 卷三（阶段 16） |
| $f_{\text{Xe}}(s)$ | 中性氙原子（$Z=54$）Cromer–Mann Hartree–Fock 原子形状因子，$s=E/(2hc)$ | 无量纲（$s$ 单位 $\text{\AA}^{-1}$） | 卷三（阶段 15） |
| $S_\Phi(f), S_{F0}$ | SQUID 磁通噪声单边功率谱密度 / 残余非热力噪声单边 PSD | $\Phi_0^2\cdot\text{Hz}^{-1}$, $\text{N}^2\cdot\text{Hz}^{-1}$（或 $\text{aN}^2/\text{Hz}$） | 卷三（阶段 17） |
| $B, B_0, B_1, Q, Q'$ | 悬臂梁洛伦兹峰幅值 / $T/Q\to 0$ 截距 / 热斜率 / 本征品质因数 / 表观品质因数 | $\Phi_0^2/\text{Hz}$, $\Phi_0^2/\text{Hz}$, $\Phi_0^2/(\text{K}\cdot\text{Hz})$, 无量纲 | 卷三（阶段 17） |
| $q_0, q_\mu, \Delta\chi^2$ | 扩展无分箱泊松剖面似然比统计量 / 剖面卡方增量 | 无量纲 | 卷三（阶段 15–17） |

---

## 二、显性假设清单

以下仅以陈述句列出全系列推导、数值仿真与实验重算中使用的物理假设、数值近似与外部引入框架（按模块编号）：

1. **局域友好性推导前提（阶段 1）**：假设观测事件绝对性（Absoluteness of Observed Events）与局域无信号性（No-Signaling），不假设贝尔局域因子化；Model B 环境采用有限 $N_E\in\{6,8,10\}$ 比特混沌自旋哈密顿量，并限制外部维格纳仅能对 $(S, F)$ 联合施加逆转操作。
2. **量子电路对照噪声假设（阶段 2, 3, 9A）**：假设 Google Willow 真机比特流的基准对比模型为官方发布的 `circuit_noisy_si1000.stim` 独立同分布马尔可夫门/测量噪声模型，且通过单一全局标量缩放因子调节噪声参数使整体检出率与真机均值一致。
3. **坍缩死亡谷与擂台赛模型近似（阶段 4–6）**：假设混沌三维浴由 $N_E=6$ 比特组成且 $h_z=0$（零能壳偏置）；白噪声客观坍缩以局域 Lindblad 跃迁算符 $\mathcal{D}[Z_k]$ 建模；RSE-Collapse 有效主方程假设跃迁算符在系统能量本征基下按高斯玻尔频率因子 $e^{-\frac{1}{4}(E_j-E_i)^2\tau_{\text{mem}}^2 - \frac{\beta}{2}(E_j-E_i)}$ 滤波，并附加宏观双稳态铁磁/势阱哈密顿量。
4. **相对尺度硬开关设定（已于 R1 删除）**：早期版本中可选唯象分支曾假设 $\eta\le 1$ 时坍缩速率为零；按一审 Level 3.1（`A3`）该冗余假设已自 R1 起正式删除，主干不再采用。
5. **11 比特纯幺正时钟玩具模型设定（阶段 7–8）**：假设封闭宇宙由 $N_E\le 5$ 比特物质/环境与 $N_C\le 6$ 比特离散自旋时钟组成，总哈密顿量为 $H_E + H_C + \lambda_{\text{clk}}\hat{B}_E\otimes\hat{O}_C$；时钟初态取 Haar 随机典型纯态（等效 $\beta=0$），或用于热化实验的直积态 $|0\dots 0\rangle_C$；绝热原子激发计算采用平滑开关窗函数 $g(t)$ 消除瞬态切换效应。
6. **单轨迹随机演化本体论分支（阶段 13B，归类 `[E4]`）**：路径 A 假设存在客观实值白噪声（Ito QSD）或有色指数关联高斯噪声（对非对易 $[H_E,L_E]\neq 0$ 采用忽略非局域记忆泛函导数项的准对易离散平移 Girsanov 近似，并以等效速率马尔可夫 CPTP 为参考）；路径 B 假设底层动力学保持纯幺正，不引入单次随机项。
7. **涌现无信号律与相对论边界（阶段 8）**：7 比特共享时钟仿真仅在 $N_C \le 7, \beta = 0$ 区间数值验证类空间隔双方的无超光速信号性（向 $N_C \sim 10^{122}$ 的外推仅为启发式量级估计，未涵盖 $\beta_{\text{eff}}>0$ 容忍界）；连续场论中的完整洛伦兹群 $SO(3,1)$ 不变性及局域光速不变作为外部场论假设输入。
8. **全息时钟跷跷板数值假定（阶段 11，归类 `[E4]`）**：假设时钟关联尺度由观测暗能量密度给定为 $E_\Lambda = (\rho_\Lambda \hbar^3 c^3)^{1/4}$、$\tau_\Lambda=\hbar/E_\Lambda$、$r_\Lambda=c\tau_\Lambda$，并假设单核子坍缩率无量纲前置因子为 $1$（即 $\gamma_{\text{holo}} = \tau_P\omega_\Lambda^2$）；（注：原阶段 14 Exp 4 中硬编码 $\epsilon_{\text{seesaw}}=E_\Lambda/E_P$ 与 PPN `1e-10` 断言已于 R1 Level 1 #9 彻底删除）。
9. **物质-时钟迹耦合与优先参考系截断（阶段 12, 13A，R2 修订）**：假设时钟场耦合于物质能动张量迹 $\mathcal{L}_{\text{int}}=\lambda_{\text{clk}} T^\mu{}_\mu \hat{O}_C$（静止非相对论物质取 $T^\mu{}_\mu \approx \rho_m c^2$；对在壳单光子 $F_{\mu\nu}F^{\mu\nu}\equiv 0$，单圈 QED 迹反常仅作虚光子/背景场量级吸收示意并给出 $(E_\gamma/m_N c^2)^2$ 保守缩放；中微子项为树图 $m_\nu^2$ 估算，未计电弱圈）；正定紫外截断 $e^{-\omega^2\tau_\Lambda^2 - \mathbf{k}^2 r_\Lambda^2}$ 显式依赖 CMB 静止系四维速度 $u^\mu_{\text{CMB}}$ 并破缺严格洛伦兹不变性；假设宏观测量仪器通过局域哈密顿量 $H_{\text{int}}(\theta)$ 将任意测量角 $\theta$ 的自旋本征态映射到可分辨的空间质量密度分布 $\rho_\pm(\mathbf{x})$。
10. **已隔离的引力有效场论红队探索假设（阶段 10, 11, 14，现隔离至 `REDTEAM_GRAVITY_POSTMORTEM.md`，归类 `[E4]`）**：
    - 在涨落-耗散定理下，$\beta=0$ 退相干时钟浴的推迟响应 $\chi_C(t)\equiv 0$，**不介导保守牛顿引力**（R1 Level 1 #1 正式切断绑定）；
    - 以下外部机制仅保留于独立红队复盘附记中记录其正负面检验结果：Yilmaz 指数度规 $ds^2 = -e^{2\Phi/c^2}c^2dt^2 + e^{-2\Phi/c^2}d\mathbf{x}^2$（1PN/2PN）、无质量自旋-2 张量场 $\Omega_{\mu\nu}$、外部无鬼无穷导数引力（IDG）整函数传播子 $G(k) = e^{-k^2 l_s^2}/k^2$（$l_s$ 独立于 $r_\Lambda$）、以及外部单模引力无迹场方程（$\det g = -1$）。
11. **七级真实探测器审计模型近似（阶段 13A，R2 修订）**：假设代表性位移质量块为均匀球体（半径 $R_{\text{obj}}$、位移 $\Delta x$），采用三维高斯关联核 $e^{-k^2 r_c^2}$ 下的精确小位移闭式（$\Delta x/r_c < 10^{-3}$）与无混叠分块 `scipy.integrate.quad` 数值积分；对 Stage 4（$10^7$ 皮层突触囊泡）在 $r_\Lambda=85.56\,\mu\text{m}$ 下采用立方体相关胞 $r_\Lambda^3 = 6.26\times 10^{-13}\,\text{m}^3$ 给出同向极端下界 `0.216 s` 与无规上界 `1,355 s`（球体/高斯核体积分别再缩减 `4.19×` / `44.5×`）。
12. **槽位 3A 液氙自发辐射模型近似（阶段 15）**：假设自发 X 射线速率遵循非相对论偶极拉莫尔辐射公式；在“裸核模式”中假设有效电荷平方因子为常数 $F_{\text{Xe}}=Z^2=54^2$；在“原子相消模式”中假设噪声在原子尺度均匀（$r_C \gg a_{\text{atom}}$），采用 Cromer–Mann 4 高斯 Hartree–Fock 形状因子 $F_{\text{Xe}}(E)=(Z-f_{\text{Xe}}(E/(2hc)))^2$ 并省略非相干电离项 $+S_{\text{inc}}(k_\gamma)$；有色时钟截断分别取指数尾 $e^{-E\tau_C/\hbar}$ 与高斯核 $e^{-\frac{1}{2}(E\tau_C/\hbar)^2}$；能量分辨率采用 $\sigma_E(E)=0.31\sqrt{E}+0.0037 E$（keV）高斯卷积。
13. **槽位 3C 亚毫米扭秤几何近似（阶段 16）**：假设 Eöt-Wash 2020 铂片（$d_1=54\,\mu\text{m}, d_2=99\,\mu\text{m}$）各谐波引力力矩可由双模傅里叶-贝塞尔平行板格林函数展开描述，且 Eöt-Wash 2007 钼盘（$d_1=d_2=997\,\mu\text{m}$）在 $\lambda, l_s \ll 1\,\text{mm}$ 区间下层抵消盘对短程偏差的贡献可忽略。
14. **槽位 3B 悬臂梁几何与热模型近似（阶段 17）**：假设 47 层 $\text{WO}_3/\text{SiO}_2$ 质量块为理想长方体（$113\times 82\,\mu\text{m}^2$，24 层 $\rho_1=7170\,\text{kg/m}^3$ 与 23 层 $\rho_2=2200\,\text{kg/m}^3$，等厚 $d=370\,\text{nm}$），硅悬臂梁基频弯曲模态有效质量权重取 $0.25$，铁磁微球为均匀球体（$R=15.5\,\mu\text{m}, \rho_S=7430\,\text{kg/m}^3$）；略去多层质量块与微球之间的空间交叉干涉项；低温热饱和以两热浴 Kapitza 幂律模型 $B = B_0 + B_a[(T/Q)^n + (T_{\text{co}}/Q)^n]^{1/n} + B_b(T/Q)$ 描述。

---

## 三、数据与口径说明

### 3.1 `[E1]` 原始公开实测数据集清单（全部本地下载/提取并独立重算）

| 编号与槽位 | 数据集名称与官方出处 | 原始样本量 | 误差棒 / 显著性计算口径 | 异常点剔除、截断、平滑与归一化说明 |
| :--- | :--- | :--- | :--- | :--- |
| **D1（卷一）** | **Tantalum Heavy Fluxonium 1Q 读出**，CERN Zenodo `13954501`（2024） | 单发 IQ 散点：`10,000` 发/初态（$|g\rangle, |e\rangle$，Paramp ON/OFF 各一组）；反作用驱动扫描：21 个幅度档（$A\in[0,1.0]$） | 高斯混合模型（GMM）BIC 差值、马氏距离 $>4\sigma, >5\sigma$ 尾占比、经典峰度与发间自相关 | **未剔除异常点**；未做时间平滑；IQ 平面仅做线性主轴投影用于二值判别与连续互信息估计 |
| **D2（卷一）** | **Google Willow 105Q 表面码（`d=3, 5, 7`, `r=10`）**，CERN Zenodo `13273331`（*Nature* 2024） | 4 个独立斑块：`d3_at_q10_7/X/r10`（17Q）、`d3_at_q6_11/X/r10`（17Q）、`d5_at_q4_7/X/r10`（49Q）、`d7_at_q6_7/X/r10`（97Q），各 `50,000` 发原始 `.b8` 检出事件比特流 | 成对互信息与同类三角 $I_3$ 的均值标准误 $\sqrt{\text{Var}_{\text{real}}/n + \text{Var}_{\text{si}}/n}$ 计算 $z$ 值；整发总错方差比 $\text{Var}(E_{\text{real}})/\text{Var}(E_{\text{si1000}})$ | **未剔除任何单发**；未平滑；仅对对照仿真 `circuit_noisy_si1000.stim` 做单一全局错误率缩放以匹配真机平均检出率（偏差 $<0.05\%$） |
| **D3（卷一）** | **Google Willow `d=7, r=250` 长时比特流**，CERN Zenodo `13273331` | `50,000` 发 $\times$ `249` 内部轮 $\times$ `48` 稳定子 $\approx 5.976\times 10^8$ 真机检出比特 | 两样本 Welch $z$ 检验（次发因果预测、远程关联）；时间延迟自相关函数 ACF（滞后 1–2500 发） | **剔除第 0 轮与末轮边界检出器**（仅保留 249 个体部轮，避免初始化/末轮测量边缘效应）；未剔除 361 发极端高错事件（专门用于定位 `(8,5)` TLS 缺陷）；未平滑；`si1000` 对照对齐至 `7.8083%` vs `7.8087%` |
| **D4（槽位 3A 旧）** | **XENON1T SR1 地下液氙电子反冲**，*PRD* 102, 072004 (2020)，CERN Zenodo `4088778` | `[1, 30] keV` 无分箱真实事例 `N = 1,261` 条；分箱谱 29 窗；曝光量由官方分箱 `rate / err^2` 反推为 `0.64731 t·yr`（文中报 `0.65 t·yr`） | 扩展无分箱泊松剖面似然比 $q_0$（$Z_0=\sqrt{q_0}$）与单侧 90% C.L.（$q_\mu=1.6424$）/ 95% C.L.（$q_\mu=2.7055$）；绘图分箱误差棒为泊松 $\sqrt{\max(N_k,1)}/\mathcal{E}$ | **未剔除任何事例**；因官方 `B0_1to30keV.txt` 起点为 `1.16 keV`，对 `[1.00, 1.16] keV` 段按 `B0(1.16)/eff(1.16)*eff(E)` 做效率外推补全；本底归一化 $b$ 默认施以 $\sigma_b=5\%$ 高斯先验（**注**：`atom_cancel` 在 1–30 keV 排除 GRW 依赖该先验，`free_b` 退化至 `8.96e-17`；`bare` 模板在 7–30 keV 仍含 `~49%` 信号积分） |
| **D5（槽位 3A 新）** | **XENONnT SR0 地下液氙电子反冲**，*PRL* 129, 161805 (2022)，CERN Zenodo `7311940` | `[1, 30] keV` 无分箱真实事例 `N = 433` 条；官方本底模型 300 点、效率曲线 787 点；曝光量 `1.16 t·yr` | 与 D4 完全相同的扩展无分箱泊松剖面似然比（CCGV 2011 口径；前缀实算值 `PREF_UNIT_CSL_TYR = 15.088340`） | **未剔除任何事例**；未平滑；信号模板先经高斯能量分辨率卷积再乘以官方重建能量总效率 $\varepsilon(E)$；`b` 归一化与先验敏感性口径同 D4 |
| **D6（槽位 3C 旧）** | **Eöt-Wash 2007 亚毫米扭秤**，Kapner et al. *PRL* 98, 021101 (`hep-ph/0611184` 矢量 EPS：`d_both`, `t1_both`, `t2_both`, `m6alln`) | 实验 I `23` 点 + 实验 II `34` 点 + 实验 III `35` 点 = 共 **`92` 条** $21\omega$ 力矩残差（$s\in[56.6\,\mu\text{m}, 8.47\,\text{mm}]$）；官方 95% 排除线 `147` 点 | 由 EPS 矢量误差棒上下帽直接提取对称误差 $\sigma_i$；剖面 $\chi^2$（$\Delta\chi^2=3.8415$ 为双侧 95% C.L.，$\Delta\chi^2=2.7055$ 为单侧 95% C.L.） | 直接读取矢量坐标（非像素数字化）；Exp I (`d_both`) 与 Exp II (`t1_both`) 下图每小刻度为 `0.025 fN·m`，Exp III (`t2_both`) 为 `0.05 fN·m`；加权拟合含残余零点漂移扰动参数（先验 $\sigma_c = 0.0025\,\text{fN}\cdot\text{m}$）；未剔除点、未平滑；**系统标定披露**：单谐波 $21\omega$ 平行板近似在 $r_\Lambda$ 处给出 $\alpha_{95}=0.153$（vs 官方 `0.186`），存在约 **`16%–18%`** 几何标定偏紧 |
| **D7（槽位 3C 新）** | **Eöt-Wash 2020 亚毫米扭秤**，Lee et al. *PRL* 124, 101101 (`2002.11761` 矢量 PDF：`fig5a.pdf`, `fig5b1.pdf`) | $18\omega, 54\omega, 120\omega$ 各 `41` 点 = 共 **`123` 条**磁修正实测引力力矩（$s\in[50.7\,\mu\text{m}, 3.04\,\text{mm}]$）+ 各 41 点官方牛顿曲线；官方 95% 排除线 `176` 点 | PDF 矢量误差棒 $\delta N_m$ 施加最小显示底噪下界 `0.008 fN·m`（防止小误差棒被符号遮挡），并与间距误差项 $(\delta s_j \partial\tilde{N}_m/\partial s)^2$（$\delta s_j=0.8\,\mu\text{m}$）平方和；误差缩放因子校验为 `err_floor_scale = 1.000`（未人为膨胀） | 直接读取 PDF 矢量坐标；牛顿残差定义为提取点减去官方牛顿曲线；剖面化 2 个系统扰动参数：标度 $\gamma=1\pm 0.005$ 与零点间距偏移 $s_0=0\pm 1.5\,\mu\text{m}$；未剔除点、未平滑（牛顿标定 `0.02%–0.30%`，汤川交叉验证偏差 `1.5%`） |
| **D8（槽位 3B 旧/新，R2 更新）** | **Vinante 2017**（*PRL* 119, 110401, `1611.09776` `fig3.png` & Table 1）vs **Vinante 2020**（*PRL* 125, 100404, `2002.09782` 矢量 `fig2.pdf` & 位图 `Blin.pdf`） | 2017：表 1 含 3 组独立运行 + `fig3.png` 主图提取 `8/10` 个非遮挡可分离点（$\chi^2/\text{ndf}=15.34/6$, $p=0.018$, LOO $\chi^2=42.06/8$）；2020：`fig2.pdf` 矢量流提取 `30 mK` (`568` 点)、`200 mK` (`658` 点)、`1000 mK` (`658` 点) 共 **`1,884` 个频域 PSD 点**；`Blin.pdf` 提取全部 **`14` 个** $(T/Q, B)$ 温区点 | 频域 PSD 对数残差 lag-1 自相关为 **`+0.574, +0.569, +0.582`**，故 $\sigma_{B,\text{iid}}$ 仅为下界，移动块自助（$L=10$, 150 次）误差为 `1.91%–7.31%`；$S_{F0}\ge 0$ 采用精确 Feldman–Cousins (1998) 区间 | (1) 剔除共振峰中心 $|f-f_0|<0.14\,\text{Hz}$ 谱泄漏点；(2) `Blin.pdf` 误差棒乘以 `0.85` 去除 1 像素帽宽；(3) 弃用 LOO 失效的 10 点线性 `1.18`，以全 14 点 Kapitza $n=4$ `2.25 aN^2/Hz`（`2.05–2.47`）为基线，并显式报告 1.5× 与块自助误差通胀传播结果（`4.52` / `8.76 aN^2/Hz`：Adler 中心稳健淘汰，Adler 下界对通胀敏感） |

### 3.2 `[E3]` 文献实验界限引用口径（未做原始数据重算）

卷三表 1 及阶段 9B、12、14 中以下数据系直接引用已发表论文的最终限值或中心值：
- 斯坦福 54 cm $^{87}\text{Rb}$ 冷原子（Kovachy *Nature* 2015）；维也纳 LUMI 25 kDa 分子（Fein *Nat. Phys.* 2019）；ETH 16.2 $\mu$g 蓝宝石声学猫（Bild *Science* 2023）；LISA Pathfinder 1.93 kg 自由落体（Armano *PRL* 2016/2018；Helou *PRD* 2017；Carlesso *Nat. Phys.* 2022）；未来靶标 MAQRO 100 nm 1 s 干涉（Kaltenbaek 2016）；
- 天体物理 LIV 与 CMB 优先参考系（阶段 12, 14）：Pierre Auger $10^{20}\,\text{eV}$ 质子、Fermi GRB 090510、LHAASO PeV 光子、蟹状星云 PeV 电子、IceCube PeV 中微子、GW170817/GRB 170817A、脉冲星双星与 PSR B1937+21、Cassini $\gamma_{\text{PPN}}$、MESSENGER 水星近日点进动（Park et al. *AJ* 2017：$42.9799\pm 0.0009''/\text{世纪}$）。

---

## 四、核心公式与代码 / 文件索引

**计算运行环境**：`D:\AgentTools\venvs\modeling\Scripts\python.exe`（NumPy, SciPy, Matplotlib, scikit-learn, `stim==1.16.0`, `pymupdf`, Pillow）。  
**项目根目录**：`d:\AgentTools\personal-regime-sim\quantum-observer-phase-sim\`（下表均用相对该根目录的路径）。

### 4.1 核心公式总表（R1 Level 1 #3 补齐 SI 单位制 $\hbar$ 与质量归一化声明）

1. **局域友好性最优违背度（卷一，阶段 1，无量纲）**：
   $$S_{\text{LF}}^{\max} = 2 V \sqrt{1 + |\Lambda|^2} \le 2 \quad (\text{经典界})$$
2. **RSE-Collapse 玻尔滤波跃迁算符与有效主方程（卷一，阶段 6；玩具仿真取 $\hbar=1$，SI 单位制显式含 $\hbar$）**：
   $$(L_{\text{RSE}})_{ij} = \exp\!\left[-\frac{(E_j - E_i)^2 \tau_{\text{mem}}^2}{4\hbar^2} - \frac{\beta}{2}(E_j - E_i)\right]\,(L_{\text{coll}})_{ij}, \qquad \dot{\rho} = -\frac{i}{\hbar}[H_{\text{det}}, \rho] + \gamma_c\,\mathcal{D}[L_{\text{RSE}}](\rho)$$
3. **纯幺正闭宇宙时钟哈密顿量与 Born–Markov 有效速率（卷二，阶段 7–8；玩具仿真取 $\hbar=1$，SI 单位制显式含 $\hbar$）**：
   $$H_{\text{univ}} = H_E \otimes \mathbb{I}_C + \mathbb{I}_E \otimes H_C + \lambda_{\text{clk}}\hat{B}_E \otimes \hat{O}_C, \qquad \gamma_{\text{der}} = \frac{\lambda_{\text{clk}}^2}{\hbar^2} \int_{-\infty}^{\infty} dt\,\langle \hat{O}_C(t)\hat{O}_C(0)\rangle_C$$
4. **厄米实噪声 Ito QSD 单轨迹方程（卷二，阶段 13B，$\beta=0 \Rightarrow L_{\text{RSE}}^\dagger = L_{\text{RSE}}$；玩具仿真取 $\hbar=1$，SI 单位制显式含 $\hbar$）**：
   $$d|\psi\rangle = \left[-\frac{i}{\hbar} H_{\text{det}}\,dt - \frac{\gamma}{2}(L_{\text{RSE}} - \langle L_{\text{RSE}}\rangle_\psi)^2\,dt + \sqrt{\gamma}(L_{\text{RSE}} - \langle L_{\text{RSE}}\rangle_\psi)\,dW_t\right]|\psi\rangle$$
5. **零参全息时钟跷跷板设定（卷三，阶段 11，SI 单位制）**：
   $$E_\Lambda = (\rho_\Lambda \hbar^3 c^3)^{1/4},\quad \tau_\Lambda = \frac{\hbar}{E_\Lambda},\quad r_\Lambda = c\tau_\Lambda,\quad \gamma_{\text{holo}} = \tau_P \omega_\Lambda^2 = \sqrt{\frac{3}{8\pi}}\,H_\Lambda$$
6. **无鬼非局域引力传播子、二维汉克尔板积分核与指数度规（卷三 §三 & `REDTEAM_GRAVITY_POSTMORTEM.md`，阶段 14, 16，SI 单位制）**：
   $$G_{\text{IDG}}(k) = \frac{e^{-k^2 l_s^2}}{k^2} \iff V_{\text{IDG}}(r) = -\frac{G M}{r}\operatorname{erf}\!\left(\frac{r}{2 l_s}\right),\qquad ds^2 = -e^{2\Phi/c^2}c^2dt^2 + e^{-2\Phi/c^2}d\mathbf{x}^2$$
   $$G_{\text{IDG}}(z; k_\perp, l_s) = \frac{1}{2 k_\perp}\left[e^{-k_\perp z}\operatorname{erfc}\!\left(k_\perp l_s - \frac{z}{2 l_s}\right) + e^{+k_\perp z}\operatorname{erfc}\!\left(k_\perp l_s + \frac{z}{2 l_s}\right)\right]$$
7. **地下液氙自发 X 射线微分速率（卷三 §1.1，阶段 15，SI 单位制）**：
   $$\frac{d\Gamma_{\text{CSL}}}{dE} = \frac{\alpha_{\text{EM}}\hbar^2}{\pi m_0^2 c^2}\cdot\frac{\lambda_{\text{CSL}}}{r_C^2}\cdot\frac{F_{\text{Xe}}(E)}{E}\cdot S_{\text{cut}}(E,\tau_C), \qquad \left(\frac{\lambda_{\text{CSL}}}{r_C^2}\right)_{\text{eff}}^{\text{DP}} = \frac{G m_0^2}{3\sqrt{\pi}\hbar R_0^3}$$
8. **介观力学单边坍缩力噪声功率谱（卷三 §1.2，阶段 17，SI 单位制；质量密度归一化满足 $\int \rho(\mathbf{x})\,d^3x = m_{\text{eff}}$，即 $\tilde{\rho}(\mathbf{q}) = \int \rho(\mathbf{x})e^{-i\mathbf{q}\cdot\mathbf{x}}\,d^3x$ 量纲为 $\text{kg}$，右端量纲为 $\text{N}^2\cdot\text{Hz}^{-1}$）**：
   $$S_F^{\text{one-sided}}(r_C, \lambda) = \frac{2\hbar^2 \lambda r_C^3}{\pi^{3/2} m_0^2}\int d^3\mathbf{q}\,q_z^2\,e^{-q^2 r_C^2}\,|\tilde{\rho}(\mathbf{q})|^2$$

### 4.2 全项目文档、数据、脚本与图表索引

| 模块 / 阶段 | 主推导与叙述文档 | 原始数据 / 仿真输出位置 | 核心计算与拟合脚本 | 绘图脚本与对应图号 |
| :--- | :--- | :--- | :--- | :--- |
| **总目录、滑坡审计与 R1/R2 逐条回应** | `papers/consolidated/README_CONSOLIDATED.md`<br>`papers/consolidated/AUDIT_ASSUMPTION_CREEP.md`<br>`papers/consolidated/RESPONSE_TO_REVIEWER_R1.md`<br>`papers/consolidated/RESPONSE_TO_REVIEWER_R2.md` | — | — | — |
| **引力 EFT 红队隔离附记** | `papers/consolidated/REDTEAM_GRAVITY_POSTMORTEM.md` | `results_stage10/`, `results_stage11/`, `results_stage14/` | `sim_stage10_emergent_gravity.py`, `sim_stage11_action_gw_and_seesaw.py`, `sim_stage14_ghosts_ppn_cc_and_cmb.py` | 图 15, 16, 19（R2） |
| **阶段 1（观察者相图）** | `papers/consolidated/vol1_empirical_audits_and_collapse_bounds.md` §一 | `results/summary.json`, `phase_data*.npz` | `sim_observer_phase.py` | `plot_phase_diagrams.py`（图 1–3） |
| **阶段 2–3（Fluxonium & Willow 真机）** | `vol1_empirical_audits_and_collapse_bounds.md` §二 | `real_data/`；`results_stage2/*.json`；`results_stage3/willow_r250_deep.json` | `download_real_data.py`, `extract_willow_d5_d7.py`, `extract_willow_r250.py`, `audit_fluxonium.py`, `audit_willow.py`, `audit_willow_r250_deep.py` | `plot_stage2_real_data.py`（图 4–5）<br>`plot_stage3_r250.py`（图 6） |
| **阶段 4–6（死亡谷、擂台赛、RSE 主方程）** | `vol1_empirical_audits_and_collapse_bounds.md` §三 | `results_stage4/`, `results_stage5/`, `results_stage6/` | `sim_collapse_phase.py`, `sim_new_collapse_arena.py`, `sim_stage6_rse_collapse.py`, `test_bistable_and_plot_stage6.py` | `plot_stage4_collapse.py`（图 7–8）<br>`plot_stage5_arena.py`（图 9）<br>`replot_fig10.py`（图 10, R2） |
| **阶段 7（11Q 纯幺正时钟涌现）** | `papers/consolidated/vol2_clock_emergence_born_rule_and_signal_locality.md` §一 | `results_stage7/stage7_unitary_clock_summary.json`, `stage7_extended_summary.json` | `sim_stage7_unitary_clock_derivation.py`, `sim_stage7_extended_and_scaling.py` | `plot_stage7_clock_emergence.py`（图 11） |
| **阶段 8（涌现无信号律）** | `vol2_clock_emergence_born_rule_and_signal_locality.md` §三 | `results_stage8/stage8_emergent_relativity_summary.json`, `stage8_3component_theorem.json` | `sim_stage8_emergent_relativity.py`, `sim_stage8_verify_3components.py`, `test_stage8_eth_diagnosis.py` | `plot_stage8_emergent_relativity.py`（图 12） |
| **阶段 9（Willow `d=3/5/7`、25 量级、5Q 协议）** | `vol1` §二、`papers/consolidated/vol3_effective_field_theory_gravity_and_experiments.md` §一、§四 | `results_stage9/stage9_multiscale_audit.json`, `stage9_circuit_protocols.json` | `extract_willow_d3_and_check_scales.py`, `stage9_multiscale_real_audit.py`, `stage9_quantum_circuit_protocols.py` | `plot_stage9_multiscale_and_protocols.py`（图 13–14） |
| **阶段 10–11（弱场引力、泊松、自旋-2 红队）** | `papers/consolidated/REDTEAM_GRAVITY_POSTMORTEM.md` §二 | `results_stage10/stage10_emergent_gravity.json`, `results_stage11/stage11_action_gw_seesaw.json` | `sim_stage10_emergent_gravity.py`, `sim_stage11_action_gw_and_seesaw.py` | `plot_stage10_emergent_gravity.py`（图 15）<br>`plot_stage11_action_gw_seesaw.py`（图 16） |
| **阶段 12（UHECR LIV 审计）** | `vol3_effective_field_theory_gravity_and_experiments.md` §2.1 | `results_stage12/stage12_uhecr_liv_redteam.json` | `sim_stage12_uhecr_liv_redteam.py` | `plot_stage12_uhecr_liv.py`（图 17, R2） |
| **阶段 13（七级探测器 & 单轨玻恩定则）** | `vol2` §二、`vol3` §2.2 | `results_stage13/stage13_detectors_and_born.json` | `sim_stage13_detectors_and_born_nmqsd.py` | `plot_stage13_detectors_and_born.py`（图 18, R2） |
| **阶段 14（鬼态、水星 2PN、单模、Exp 4 清零）** | `papers/consolidated/REDTEAM_GRAVITY_POSTMORTEM.md` §二 | `results_stage14/stage14_deep_frontiers.json` | `sim_stage14_ghosts_ppn_cc_and_cmb.py` | `plot_stage14_deep_frontiers.py`（图 19, R2） |
| **阶段 15（槽位 3A：XENON1T vs XENONnT）** | `vol3_effective_field_theory_gravity_and_experiments.md` §1.1 | `real_data/slot3a_xenon/`；`results_stage15/stage15_slot3a_xenon_audit.json` | `download_slot3a_xenon_datasets.py`, `check_slot3a_exposures.py`, `stage15_slot3a_xenon_audit.py` | `plot_stage15_slot3a_xenon.py`（图 20） |
| **阶段 16（槽位 3C：Eöt-Wash 2007 vs 2020）** | `vol3_effective_field_theory_gravity_and_experiments.md` §3.1 | `real_data/slot3c_gravity/`；`results_stage16/eotwash_extracted_raw_vectors.json`, `stage16_slot3c_eotwash_audit.json` | `download_slot3c_eotwash.py`, `extract_slot3c_eotwash_vectors.py`, `stage16_slot3c_eotwash_audit.py` | `plot_stage16_slot3c_eotwash.py`（图 21） |
| **阶段 17（槽位 3B：Vinante 2017 vs 2020）** | `vol3_effective_field_theory_gravity_and_experiments.md` §1.2 | `real_data/slot3b_mesoscopic/`；`results_stage17/vinante2020_extracted_raw_data.json`, `stage17_slot3b_vinante_audit.json` | `download_slot3b_datasets.py`, `extract_slot3b_vinante_data.py`, `stage17_slot3b_vinante_audit.py` | `plot_stage17_slot3b_vinante.py`（图 22） |
