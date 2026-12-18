# 熵限制、含摩擦平衡、跨临界分流与隐式 WK3

后续可选扩展见[非均质全网熵限制、跨临界摩擦平衡、有损分流和二阶隐式 WK3](shock-network.md)。本文仍描述原有四个选项。

四个入口均需显式启用。原有 `legacy`、Godunov、GHR-HLL、DOT、两种 LLF、WENO5、混合 WENO5、ADER3、JRS 和显式 WK3 都保留。[编译与输入基础](shock-schemes.md) · [验证记录](../validation/shock/README.md)

| 目标 | 配置位置 | 算例 |
| --- | --- | --- |
| 均质管内的高阶熵限制与保正 | `solver.scheme: entropy_fct` | [entropy.yaml](../input/shock/entropy.yaml) |
| 无需分裂摩擦的稳态保持 | `solver.scheme: friction_ghr` | [friction.yaml](../input/shock/friction.yaml) |
| 激波通过跨临界分叉 | `solver.shockJunction: causal_split` | [crossing.yaml](../input/shock/crossing.yaml) |
| 刚性三元 Windkessel | 出口所在血管的 `outletType: wk3_implicit` | [stiff-wk.yaml](../input/shock/stiff-wk.yaml) |

从仓库根目录执行，预编译包可直接使用包内程序路径。

```powershell
$exe = "./build-shock/HREATS-TFBLAB.exe"
foreach ($case in "entropy","friction","crossing","stiff-wk") {
    & $exe -i "input/shock/$case.yaml"
    if ($LASTEXITCODE) { throw "Failed $case" }
    Import-Csv "results-$case/shock_advanced.csv"
}
```

各方法共用原有激波选项的阶段 CFL、拒步重试与提交规则。以下以 SI 单位表示。A 为截面积，Q 为沿轴向流量，u = Q/A，c 为波速。H = p/ρ + u²/2，输入总压 `headPa` 为 ρH。

## 1. 高阶候选与机械熵约束

默认采用特征 WENO-Z 五点重构和 SSPRK2。也支持 `characteristic` 或 `hybrid_weno5`。单支管内的材料参数必须相同。不同管段可以有不同材料。该算法在激波附近允许降低精度，光滑解的全离散目标是二阶。

令 η = Q²/(2A) + ∫[p(a) − p基准] da/ρ，积分下限为 A₀。通量 G = Q(H − p基准/ρ)。每步构造高阶解与分片常数 LLF 参考解，后者满足中间态熵条件。两条轨迹在两个 SSP 阶段分别使用同一对实际管端通量，保持管段的总面积和总动量更新一致。内部通量的差分对全管求和时相消。

1. 每个阶段限制候选解与参考解的凸组合，使面积至少为参考解的 1%。采用各管独立的公共系数，不逐格截断负值。
2. 对低阶边界单元，取 B左 = U左 + (F入口 − F(U左))/a，B右 = U右 + (F(U右) − F出口)/a。a 覆盖所有界面波速，并按需要增大以保持边界中间态面积为正，要求 a Δt/Δx ≤ 0.5。每个前向 Euler 阶段的全管数值熵供给率为 G左 − G右 + a [η(B左) − η(U左) + η(B右) − η(U右)]。该式直接来自边界中间态的凸组合，边界与内部一致时退化为物理熵流之差。
3. 对两阶段供给取时间加权和。若最终高阶候选超出步初机械熵加供给，则二分找出可接受的最大混合系数 θ。低阶参考自身超出浮点容差则拒步。对称摩擦子步只衰减动量。

`min_theta` 为最小 θ，1 表示完整高阶解。`limited` 是触发限制的管段阶段数。`entropy_supply` 和 `max_entropy_defect` 按单位密度记录累计边界供给和最大单管单步正超额。约束范围是单管积分机械熵，边界供给包括数值修正，不能据此推断任意网络与外部装置的总物理能量单调下降。实现采用固定时间步内的保守候选混合，相关背景见[全离散凸熵约束研究](https://arxiv.org/abs/1905.09129)。

## 2. 分片材料上的含摩擦全平衡

采用分片常数空间表示与 SSPRK2。每单元内的稳态以 Q 恒定和 dH/dx = Cf Q/A² 定义，Cf = −2π(γ + 2)μ/ρ。材料跃变处取相同 Q 和 H。将每个中心状态沿局部稳态向两侧延拓半格，在亚临界支求解

```text
Z(A端) − Z(A中心) = Cf Q Δx有向
dZ/d(log A) = A² c(A)² − Q²
```

在面上求原 GHR-HLL 通量，更新时两侧各减去本单元对应的稳态面通量，压降积分已在通量差内。该路径不再执行指数摩擦分裂。若稳态延拓到达声速点则拒绝该状态。此方法针对分片材料离散平衡，暂未处理跨临界摩擦稳态、重力或随时间变化的外压。方法背景见 [Ghitti 等的含摩擦稳态保持研究](https://doi.org/10.1016/j.jcp.2020.109750)。

可选的 `frictionEquilibrium: {headPa: 11000, Q: 0.00001}` 按入口面总压及流量沿管建立初值。`shockRegions` 此时只允许材料信息。匹配算例使用两端 `transmissive`。外加强迫仍会打破平衡。精度检查独立使用 RK4 积分面积方程，再在材料界面求总压匹配根。

## 3. 跨临界分流及回压判别

沿各管从节点向外取正。当三支或四支节点恰有一支超临界入流、密度相同、无附加损失时，保留入流的两个因果已知量。出流按参考面积份额分配流量，各支由共同总压反求超临界面积。此分配是可选的物理闭合假设，包含分支几何对流量份额的约束。

每个出流候选都与下游管内状态求一次齐次黎曼解。仅在全部最左波速严格向外时使用该分流。回压引起逆行波、无可行根或有损节点时，恢复原有[节点黎曼算法](junction-riemann.md)。原 JRS 仍可能拒绝超出模型范围的真空或无可行解状态。节点物理背景见 [Murillo 与 García-Navarro 的跨临界节点问题](https://www.mdpi.com/2073-8994/13/9/1658)。

`causal_splits` 统计接受的节点阶段次数，`first_split` 为首次触发的阶段时刻，未触发时为 −1。它与实际波前到达时间可有网格尺度的偏差。算例给定面积比 4、参考波速 1 m/s，Rankine–Hugoniot 激波速度为 4√3.5/3 m/s。两支同壁律、总参考面积匹配，因此有可验证的同速下游波前。

## 4. 刚性 WK3 的隐式 0D–1D 边界

CLI 文本路径，使用 SSPRK2 的两个端口通量权重，每个权重对应一次 h = Δt/2 的后向 Euler 电容更新。固定正参数为 R1、R2、Cc，远端压力为 Pout。消去电容压力后直接在非线性管端黎曼波曲线上解压力与流量，压缩支使用跳跃条件，伸展支使用特征积分。

```text
b = h / (Cc + h/R2)
Pc新 = Pc旧 + b [(Pout − Pc旧)/R2 + Q]
p端 = Pc新 + R1 Q
```

Q 从管流出为正。若载荷无法在可行外传波支上与管端连续匹配，则该步拒绝。后向 Euler 允许跨越很小的 R2 Cc 时间常数，1D 波动仍受 CFL 限制。电容更新为一阶时间精度。原 `wk3` 的显式积分保持原行为。库的通用外部端口仍由调用方管理 0D 历史。

`shock_wk.csv` 只写已接受的子步。terminal 为从零起算的外部端点序号，time 是电容子步的结束时刻。q 为近端流量，outflow 为远端流量。以 Pout 为压力基准，逐子步核验

```text
h (p端 − Pout) Q = Δ[Cc (Pc − Pout)²/2]
                 + h [R1 Q² + (Pc新 − Pout)²/R2] + Cc (Pc新 − Pc旧)²/2
```

最后一项为隐式积分的非负数值耗散。`max_wk_energy_residual` 以 J 记录该等式的最大绝对误差。该检查验证出口子系统的收支，未覆盖任意复杂 0D 心脏模型的稳定性。
