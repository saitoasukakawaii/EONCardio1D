# 逐单元熵限制、临界点定位、几何损失与闭环耦合

[构建与基础配置](shock-schemes.md) · [已有网络算法](shock-network.md) · [验证程序](../tests/shock_local.py) · [验证数据与图](../validation/shock/README.md)

省略 `solver.scheme` 时沿用原求解器。下列选项适用于纯 C++ 文本输出构建，示例使用 SI 单位。前两种空间离散各自独立。分叉损失与循环模型可与 `cell_entropy` 联用。

| 需求 | 入口 | 可运行算例 |
| --- | --- | --- |
| 逐个单元检查机械熵与正面积 | `solver.scheme: cell_entropy` | [异质网络](../input/shock/cell-network.yaml)、[静脉 J3](../input/shock/J3-cell.yaml) |
| 有摩擦流的临界控制与驻定激波 | `friction_transcritical` 配合 `sonicFace: auto` 或 `jumpAt: auto` | [临界截面](../input/shock/auto-sonic.yaml)、[驻定激波](../input/shock/auto-jump.yaml) |
| 用局部几何估算损失系数 | `solver.shockJunction: geometry_split` | [超临界分叉](../input/shock/geometry.yaml) |
| 四心腔、四瓣膜与大小循环 | 顶层 `circulation` 与同名端口类型 | [两个端口](../input/shock/closed-heart.yaml)、[三个端口及几何分叉](../input/shock/closed-tree.yaml) |

```powershell
$exe = "./build-shock/HREATS-TFBLAB.exe"
foreach ($case in "cell-network","J3-cell","auto-sonic","auto-jump","geometry","closed-heart","closed-tree") {
    & $exe -i "input/shock/$case.yaml"
    if ($LASTEXITCODE) { throw "Failed $case" }
}
python -B tests/shock_local.py $exe
```

## 逐单元限制

[离散实现](../include/eoncardio1d/CellEntropy.hpp)采用 SSPRK2。默认 `hybrid_weno5` 用特征重构处理光滑区，压缩区启用限幅。以当地管壁参数线性映射流量与总压，保持材料平衡。首尾各两个单元、临界附近或相邻刚度或参考面积变化超过 10% 的单元采用常量迹。非均质内部接触使用亚临界、等流量、等总压连接。均质面使用精确 Godunov 采样，熵通量和守恒通量取自同一状态。

用 $P(A)$ 表示含参考压力和外压的静压力。每个单元的机械能密度、功率和验收条件为

$$
\eta = \frac{\rho Q^2}{2A} + \int_{A_0}^{A} P(s)\,ds,\qquad
G = Q\left(P+\frac{\rho Q^2}{2A^2}\right),
$$

$$
\Delta x_i(\eta_i^{n+1}-\eta_i^n)+
\Delta t(\bar G_{i+1/2}-\bar G_{i-1/2})+D_i \le \epsilon_i,
\qquad A_i^{n+1}\ge 10^{-3}A_i^n.
$$

$D_i$ 是两次半步摩擦损失，$\epsilon_i$ 随单元能量尺度和浮点精度变化。先构造低阶 Godunov 参考轨迹，与高阶轨迹共享端点通量。欧拉预测中面积不足时，按流出修正的来源单元限幅。整步用同一个面系数混合两侧通量和功率。逐单元二分可接受的修正幅度，再复查受影响的邻居。六轮仍有超额时，将左右两项分别放大两倍并限制，利用凸性取均值，最后逐格复核。自适应步在参考解不可行时重试，固定步长直接报告失败。这里检查接受步的全离散不等式，未给出任意网络及任意边界下的解析稳定性证明。

`cell_summary.csv` 统计检查次数、最大正超额、受限内面次数和最小系数。设置 `solver.cellLedger: true` 会将所有接受步的单元面积、流量、两端功率、系数、机械能和摩擦写入 `cell_entropy.csv`。文件大小随网格数和步数的乘积增长。两项示例共核验 230380 个单元步。测试程序还会积分各自的管壁压力、检查时间衔接、相邻面功率和节点耗散。

J3 在前 0.2 m 取 200 格，全长 0.3 m。相对跃幅的左激波过冲由 `network_entropy` 的 1.5807% 降为 0.001144%。面积相对 L1 误差依次为 0.07239% 和 0.05950%。同一网格的 `hybrid3` 为 0.05003%，若侧重这一误差仍可选原方法。限制引入数值耗散，不能保证每项误差同步降低。变截面光滑波的两次自收敛阶为 1.45、1.91。

## 含摩擦稳态的自动搜索

[参考态构造](../include/eoncardio1d/ShockEquilibrium.hpp)沿用原 `frictionEquilibrium` 中整数面编号的用法，另外接受 `auto`。指定非零有符号流量 $Q$，沿轴向定义 $H=P/\rho+u^2/2$ 和 $H'=C_fQ/A^2$，其中 $C_f$ 是代码内的带符号摩擦系数。

- 临界截面逐格解 $A_c c(A_c)=|Q|$，取 $H_c=H(A_c,Q)$。在单元面构造 $H_c'-C_fQ/A_c^2$，搜索从正到负的孤立零点。支持参考面积、壁参数和外压的空间变化。`pressurePolynomial: [p0,p1,p2]` 可为该分支指定 $P_{ext}(x)=p_0+p_1x+p_2x^2$，覆盖原外压。插值临界总压，补偿根至网格面的摩擦，再沿两支积分。
- 驻定激波由沿流向的入口总压 `headPa` 和出口总压 `downstreamHeadPa` 约束，均以 Pa 计。超临界支从上游前推，亚临界支从下游反推。在同一管壁定律的候选面上按动量通量相等求共轭状态，要求总压下降。以共轭总压与下游反推总压的差选根。需要非零摩擦。激波处须有相邻同材料单元，不能把材料跃变视为激波。
- 搜索只在初始化时进行。每段选择一个临界控制或一个驻波。无解、多解或无法辨识时报告错误。`shock_locations.csv` 分别给出插值根 `root_m` 和维持离散平衡的最近网格面 `face_m`。`face_residual` 是选中面上的残量，临界点用 Pa/m，驻波用 Pa。非对齐根会引入最多约半格的位置量化。时间推进仍可响应扰动。

独立验证用均匀示例的解析摩擦积分 $Z(r)=r^{5/2}/(5/2)-\log r$，其中 $r=A/A_0$。先给物理位置，由积分和动量跳跃反求出口总压，再仅把边界数据传给求解器。测试包含反向流、几何喉部、非对齐根和多个候选点。

## 几何损失

[分叉几何与诊断](../include/eoncardio1d/JunctionDriver.hpp)支持一入二出及一入三出的定向分叉。以管段 `sn` 指向 `tn` 为轴向。子支可直接给 `branchAngleDeg`（0 至 180 度），或在母管及子支给非零三维 `axis` 向量计算夹角。子支显式角优先。子支 `loss_proximal` 与自动系数冲突，原有手工系数仍可用 `lossy_split` 指定。

参考面积 $A_p,A_j$ 取自连接端。默认 `splitExponent` 为 3，允许 $0<m\le6$，取 2 时按面积分配。设计分流比 $s_j$ 与速度比 $r_j$ 给出子支速度基准下的无量纲系数

$$
s_j=\frac{A_j^{m/2}}{\sum_k A_k^{m/2}},\quad
r_j=\frac{A_j}{A_p s_j},\quad
K_j=(1-r_j)^2+4r_j\sin^2(\theta_j/2).
$$

这是用设计流速矢量差估算损失的静态模型。灵感来自[血管分叉能量损失研究](https://doi.org/10.1002/cnm.2717)。该简化未拟合个体数据，也未复现全文中的经验校正。沿节点向外取正流量 $q_j$，实际压降为 $R_j q_j+\rho K_jq_j|q_j|/(2A_{ref,j}^2)$。随时间更新实际流量及压降。仅在允许超临界分流时使用设计分流比约束，常规节点按黎曼问题求实际流量。`shock_nodes.csv` 末三列为 `K,angle_deg,design_fraction`，便于复算。`Aref` 是压降公式实际采用的面积。

## 闭环模型与二阶时间推进

[原生循环图](../include/eoncardio1d/ShockCirculation.hpp)在 CLI 运行。每个末端都接入循环图，要求至少两个端口。`closed-tree.yaml` 将左室经主动脉瓣接入母管，两条子支回到同一个体动脉储腔。其余路径依次为体静脉、右房、右室、肺动脉、肺静脉、左房和左室。示例为合成数值试验，未进行临床标定。原外部 EONCardio0D 桥接器的后向欧拉接口保持不变。

| 配置 | 物理意义 |
| --- | --- |
| `circulation.period` | 0D 激励周期（s），可与求解输出时间段分开设置 |
| `chambers` | 每个腔室含唯一 `name`、初始 `volume` 和无应力体积 `V0`（m³）、`E` 和可选 `Emax`（Pa/m³）。`phase`、`duration` 以周期为单位。活动段用正弦平方从最低弹性升至峰值再回落，其余时间取最低弹性 |
| `links` | `from`、`to` 给定正向。`R` 为正阻力（Pa·s/m³），可选 `L` 为惯性（Pa·s²/m³），仅惯性支路可给 `Q0`（m³/s）。`valve: true` 为理想单向阻性瓣膜，需 L=0 |
| `inlet: circulation` | `proximalChamber`、`R_proximal`、`proximalValve` 分别给出腔室、端口阻力和可选单向瓣膜 |
| `outletType: circulation` | 对应 `distalChamber`、`R_distal`、`distalValve`。端口单向瓣膜仅允许轴向正流 |

每个腔室 $P_i=E_i(t)(V_i-V_{0i})$，容积变化率等于有向净流入量。每条惯性支路满足 $L\dot Q=P_i-P_j-RQ$。两级 IMEX SSP2 使用 $\gamma=1-1/\sqrt2$，隐式表对角为 $\gamma$，下三角项为 $1-2\gamma$，两权重均为 1/2。0D 级时间取 $t+\gamma\Delta t$ 与 $t+(1-\gamma)\Delta t$。每级消去支路流量，利用端口特征阻抗切线和腔室顺应性构造压力雅可比，带回溯的 Newton 同时求各腔室及所有端口。闭瓣时流量为零。1D 内部采用显式 Heun 推进，仍受 CFL 约束。该路径要求亚临界耦合端口及 `shockTime: ssprk2`。

仅在两个阶段和 1D 整步均通过后提交 0D 体积和惯性状态。`shock_loop.csv` 每步两行，`stage_time` 对应阶段压力、支路流量及壁压，`time` 对应步末容积与总量误差。`port_i` 离开 1D 为正，按 YAML 管段顺序、同段先近端后远端编号。`link_i` 按输入顺序编号，二者从 0 开始。独立测试按每个阶段重算瓣膜状态、惯性、体积平衡和弹性压力。光滑时间窗内的收敛阶约为 2。瓣膜切换、激波及限幅激活时的局部阶数可能降低。
