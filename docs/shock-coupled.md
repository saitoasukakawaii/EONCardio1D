# 光滑区收敛、运动激波、三维分叉标定与全隐式闭环

这六个算例均为可选功能。省略 `solver.scheme` 时继续使用原求解器。此前的局部熵限制、驻波定位、几何与流量分叉损失、显式 1D 配合隐式 0D 的路径均保留。使用纯 C++ 文本构建，关闭 ADIOS2 和标量输运。以下命令从仓库根目录运行，按本机位置调整可执行文件路径。

```powershell
$exe = ".\build\bin\HREATS-TFBLAB.exe"
& $exe -i input/shock/smooth-ader.yaml
& $exe -i input/shock/traveling.yaml
& $exe -i input/shock/calibrated.yaml
& $exe -i input/shock/implicit-tree.yaml
& $exe -i input/shock/implicit-cycle.yaml
& $exe -i input/shock/multi-switch.yaml
python -B tests/shock_coupled.py $exe
```

[专项结果](../validation/shock/coupled-checks.txt) · [独立核算脚本](../tests/shock_coupled.py) · [三维原始截面数据](../validation/shock/cfd/sections.csv) · [标定逐例误差](../validation/shock/cfd/fit.csv)

![四项验证](../validation/shock/coupled.png)

## 1　光滑区的逐单元熵限制

[均匀管算例](../input/shock/smooth-ader.yaml)选用 `scheme: cell_entropy_smooth`、`shockTime: ader3` 和默认的 `hybrid_weno5`。原 `cell_entropy_patch` 直接对单元均值的机械能施加局部约束。光滑时，均值的机械能与机械能的单元平均值有二阶差异，容易提前触发限制。

新路径先按[共享界面通量](../include/eoncardio1d/CellEntropy.hpp)形成残差。记机械能密度为 η、数值功率为 G、单元宽度为 Δx。忽略分步处理的摩擦时，

```text
r_i = Δx (η_i^{n+1} − η_i^n) + Δt (G_{i+1/2} − G_{i−1/2})
S = Σ r_i
δG_{j+1/2} = Σ_{i≤j} ( S |r_i| / Σ |r_k| − r_i ) / Δt
```

- 光滑管段先选满足面积下界和整段机械能预算的高、低阶通量混合系数。总预算超限时对系数二分。残差全零时无需校正。
- 对同一血管内部的共享功率加入上式的有界修正，两端修正为零。修正上限由面积、速度相邻差分的平方控制。该修正沿整根血管计算，具有非局部性，不改变边界功率。质量和动量只由混合后的守恒通量更新。
- 再逐单元检查机械能不等式与面积下界，必要时继续降低相邻面修正。`cell_entropy.csv` 记录实际采用的 G 和 `correctionL_W`、`correctionR_W`。含摩擦时用 `Δx(eta1−eta0)+dt(Gright−Gleft)+drag_J` 复核。允许浮点舍入，拒绝无可行低阶参考的试步。
- 相邻速度差超过平均波速的 5%、相对面积差超过 6%、刚度或参考面积相对差超过 3%、外压偏置或壁律类型改变时，禁用该血管的功率重分配。全网材料在各自管内均匀且光滑时才采用 ADER3 时间预测和双点高斯积分。遇到间断或渐变材料，全网统一回到两阶段更新，避免节点时间不一致。动态闭环及 WK3 仍需各自支持的时间格式。

精确右行简单波取 `u=4(c−1)`、`c_t+(5c−4)c_x=0`，在破裂前的 0.12 s 比较四点积分的单元平均值。50、100、200、400 单元下，新模式归一化面积 L1 误差分别为 1.2671×10⁻⁴、7.9264×10⁻⁶、4.2829×10⁻⁷、2.8463×10⁻⁸。末级实测阶由 2.001 提高到 3.911。渐缩管采用相邻网格的守恒限制比较，末级自收敛阶为 2.003。该结果仅适用于相应测试，不能据此推断所有非均质网络均为四阶。J3 与异质分叉继续检查每个单元的熵收支。

## 2　瞬态运动激波

[运动激波算例](../input/shock/traveling.yaml)在受监视血管上设置 `trackShock: {x0: 0.06, halfWidth: 16, minJump: 0.05}`。`x0` 以近端为原点，单位 m，每根血管可设一个种子。`halfWidth` 为最大半窗单元数，至少 5，初始化时两侧都须容纳半窗。`solver.trackInterval` 可另给定均匀采样间隔，单位 s。

[追踪器](../include/eoncardio1d/ShockTracker.hpp)只读取已接受的单元均值。它以上一位置和 Rankine–Hugoniot 速度预测搜索中心，找到压缩前沿，在多个嵌套窗口内取左右平台各三个单元的平均值。候选须通过材料一致性、面积跳幅、Lax 压缩条件、动量跳跃残差和位移检查。择取动量残差最小的候选。令 `s=[Q]/[A]`，取压缩侧另一特征族的特征值 λ，用 `Q−λA` 的分段常数积分匹配确定亚单元位置，削弱尾随波的干扰。

- `shock_tracks.csv` 包含初态及每个接受步的位置、跳跃速度、差分速度、两侧状态和动量残差。`active=0` 表示没有可信前沿，此时位置与速度占位值无效。`continuous=1` 时才有相邻接受步的差分速度。
- `shock_path.csv` 在相邻可信位置间线性插值。缺测区间不插值。时间采样加密不会提高水动力学求解精度。
- 单个孤立激波可正向或反向传播。跨材料跳跃、多波合并或离开窗口时不保证保持身份。该诊断不改变底层通量或网格，原有稳态临界截面及驻波搜索仍独立可用。

无摩擦解析轨迹为 `x=0.06+(4/3)√3.5 t`，反向算例做镜像。30 ms 内每 50 μs 采样，120、240、480 单元下的最大误差约为 59.19、29.60、14.80 μm，均小于 0.030 个单元。含摩擦时用三档网格做自收敛检验，轨迹最大差由 126.46 降到 62.30 μm。

## 3　文献约束和三维 CFD 标定

[标定算例](../input/shock/calibrated.yaml)使用 `shockJunction: calibrated_split`。供血管至子管的夹角可由 `axis` 或 `branchAngleDeg` 给出。几何与速度失配项参考 [Chnafa 等，2017，第 2.1–2.2 节](https://doi.org/10.1016/j.jbiomech.2016.12.004)。按几何和流量将三维结果映射到降阶压降模型的思路参考 [Rubio 等](https://arxiv.org/abs/2402.15651)。以下计算统一使用求解器的总压和子管速度归一化。文献用于确定模型结构，所有数值拟合样本均由本仓库独立生成。未使用患者影像或论文作者的原始计算场。

### 取压和长度约定

[独立 D3Q19 程序](../validation/shock/cfd/y_branch.cpp)求解刚性圆截面、对称 Y 管内的稳态流动，使用 BGK 碰撞、半格反弹壁面和开口压力反反弹边界。每支长 9 个母管半径 R。在距交汇点 3R 至 8R 范围内，用五个厚度为 R 的截面层分别记录平均静压、轴向速度和质量流率。按各支直段静压的线性拟合外推至距交汇点 2R 处，去掉测点至核心区边界的直段压降。用截面层平均速度构造总压差，以 `ρ u_d²/2` 归一化得到 K。

**应从每支一维直管长度中扣除已计入核心区的 2R。** 核心区包含这段长度的黏性损失。若把直段静压一直外推到交汇点，低雷诺数下重叠管段可能使剩余压降为负，因此采用明确的有限核心区。不要同时为该段叠加另一个局部损失或直管阻力。

### 模型与适用范围

记子母参考半径比为 r，母、子管有向速度为 u_p、u_d，夹角为 α，子管名义直径为 D_d。速度正则量 ε 由 `lossVelocity` 给定，示例取 10⁻⁴ m/s。`K_design` 采用原几何分流模型。程序在同一阶段迭代更新分流、局部速度和 K。

```text
Re_eff = ρ D_d √(u_d² + ε²) / μ
K_vel = (u_d² + u_p² − 2 u_p u_d cos α + ε² K_design) / (u_d² + ε²)
K = K_vel + (b0 + b1 cos α + b2 (r − 0.75)) / Re_eff
ΔH = ρ K u_d |u_d| / 2
```

保留速度失配项的系数，用三维数据按 K 相对误差最小二乘拟合附加黏性项。`lossFit` 依次填写 `[133.954280178, 74.493363950, 14.079791938]`。新路径检查非负参数、正黏度、母子夹角 35°–90° 和半径比 0.8–0.9。`shock_nodes.csv` 的 `Re_eff` 和 `in_Re_range` 供子管核对，母管对应列填零。

| 数据划分 | 工况数 | K 平均绝对百分比误差 | 最大绝对百分比误差 |
|---|---:|---:|---:|
| 拟合，35°、60°、80°、90° | 24 | 5.93% | 21.77% |
| 整组留出，45°、70° | 12 | 5.33% | 13.13% |
| 70° 追加加密网格 | 4 | 15.49% | 18.80% |

主网格 R=5 格，追加 R=7.5 和 10 格。两种半径比各取三档驱动压差，左右子管互为镜像，仅计一次。子管 Re 约 2.93–14.59。峰值马赫数 0.1155 以下，稳态末段 K 相对变化低于 4.52×10⁻⁶，截面层质量流率估计的最大相对不平衡为 1.16%。细网格误差提示几何离散偏差仍然明显。该拟合只在低 Re 的对称、稳态、刚性 Y 管中检验过。脉动、反流、明显不对称、高 Re 和超临界激波均属外推，不能按上述误差承诺精度。

从已有截面数据重做拟合只需 Python 标准库。重新运行三维计算时将输出写入新文件，便于与提交数据对比。

```powershell
python -B validation/shock/cfd/calibrate.py --output fit-replay.csv
g++ -std=c++17 -O3 validation/shock/cfd/y_branch.cpp -o y_branch.exe
python -B validation/shock/cfd/calibrate.py --generate .\y_branch.exe --sections sections-replay.csv --output fit-new.csv
```

## 4　全隐式 0D–1D 和单步内多次切换

[三端口算例](../input/shock/implicit-tree.yaml)指定 `scheme: godunov_piecewise` 与 `shockTime: implicit_midpoint`，使用分片常数空间离散。所有外部端口连接 `circulation`。时间二阶仅指光滑阶段的时间积分。此路径不与前述显式高阶熵限制组合。

[中点残差](../include/eoncardio1d/ShockImplicit.hpp)以所有一维单元的面积和流量中点为未知量。每次 Newton–Krylov 残差计算从同一接受态出发，在该中点重算分叉、心腔、阻性及惯性连接、瓣膜、端口特征响应、Godunov 通量与摩擦。0D 子系统通过内层隐式求解消元。外层残差为 `X−(Uⁿ+Uⁿ⁺¹)/2`，按参考面积与参考流量缩放。只有收敛、面积和容积为正且通过事件检查才写入接受态。可用 `nsteps` 指定超过显式 CFL 上限的步长，过大步长仍可能导致非线性求解失败或精度不足。

- `shock_implicit.csv` 给出宏步号、实际子步、迭代数、残差和 Courant 数。启用 `implicitLedger: true` 后，`shock_implicit_cells.csv` 提供逐单元起点、中点、终点、左右通量及摩擦源项。`shock_loop.csv` 每个接受子步记录一次，中点压力和流量配合步末容积。
- [单步多事件算例](../input/shock/multi-switch.yaml)设置 `nsteps: 1`、`circulation.eventSamples: 16` 和 `eventTolerance: 1e-7`。程序在试步内部检查压差，补查心腔激活开始、峰值和结束时刻。筛查时插值容积以及端点 A、Q，并按真实时刻计算弹性。发现变号就缩短试步并重新求解，直至确认事件，再处理本宏步余段。拒绝的试步不会发布。省略 `eventSamples` 时沿用原来的端点检查。
- `shock_events.csv` 区分 0D 连接与血管端口，记录开闭方向、变号区间及割线估计。有限采样可能漏掉两个探测点之间极短的开闭或无变号接触。`eventTolerance` 约束变号区间宽度，实际时间误差还受积分误差影响。

8 至 128 步的光滑闭环与 1024 步参考解比较，末级 A、Q、心腔容积的时间收敛阶分别约为 2.017、2.017、2.017。三端口 12 步算例最大 Courant 数 2.469，最大缩放残差 1.75×10⁻¹²。[完整 0.8 s 周期](../input/shock/implicit-cycle.yaml)保留全部 400 个输出时刻，检测到四瓣共 8 次开闭。12 ms 短脉冲在一个宏步内接受 39 个子步，检出 6 次切换。主动脉瓣约在 2.976 ms 打开、6.648 ms 关闭。与 512 步参考比较，六个时刻最大偏差 12.27 μs。所有心腔和血管参数仅用于数值验证。
