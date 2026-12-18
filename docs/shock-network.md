# 非均质网络、跨临界平衡、有损分叉与二阶隐式负载

[基础配置](shock-schemes.md) · [已有进阶方法](shock-advanced.md) · [可复现验证](../validation/shock/README.md)

保留原有算法和默认路径。新方法按下表逐项启用，单位均为 SI。两种 `scheme` 分开选择，节点与出口可以另选。下面的算例分别指定输出目录，不会相互覆盖。

| 任务 | 配置 | 算例 |
| --- | --- | --- |
| 单管内部和管段之间均可有材料变化 | `solver.scheme: network_entropy` | [闭合非均质网络](../input/shock/network-entropy.yaml) |
| 有摩擦流平滑穿过声速点 | `solver.scheme: friction_transcritical`，指定 `sonicFace` | [临界截面](../input/shock/sonic.yaml) |
| 超临界流经驻定激波进入亚临界支 | 同一格式，指定 `jumpAt` | [驻定激波](../input/shock/jump.yaml) |
| 有局部损失的分叉 | `solver.shockJunction: lossy_split` | [60∶40 分叉](../input/shock/lossy.yaml) |
| 二阶隐式三元 Windkessel | 出口 `outletType: wk3_sdirk2` | [激波与刚性负载](../input/shock/sdirk.yaml)、[时间加密](../input/shock/sdirk-order.yaml) |
| 联合验证 | 非均质熵限制、损失系数、两个二阶出口 | [非均质分叉与双 WK3](../input/shock/network-sdirk.yaml) |

```powershell
$exe = "./build-shock/HREATS-TFBLAB.exe"
foreach ($name in "network-entropy","sonic","jump","lossy","sdirk","sdirk-order","network-sdirk") {
    & $exe -i "input/shock/$name.yaml"
    if ($LASTEXITCODE) { throw "Failed $name" }
    Import-Csv "results-$name/shock_advanced.csv"
}
```

## 1. 非均质全网机械熵与面积正性

设 U = (A,Q)、u = Q/A、H = p/ρ + u²/2。每个单元分别使用自身的参考面积、刚度、外压与壁律。计算全网机械能时保留压力基准项。以每个单元 A₀ 为积分下限，定义

```text
η(U,m) = ρQ²/(2A) + ∫[A₀,A] p(a,m) da
G(U,m) = ρ Q H
E = Σ管段 Σ单元 Δx η
```

- **重构**。同一材料沿用守恒量特征 WENO-Z。跨材料的邻居按本地壁律把 Q、H 的差映射到面积增量，δA = (A δH − u δQ)/(c² − u²)。可替换为空间选项 `characteristic` 或 `hybrid_weno5`。近临界、模板不足或映射面积非正时降阶。界面通过原 Godunov 或材料黎曼解取得公共质量通量和两侧动量通量。
- **守恒混合**。SSPRK2 的高阶轨迹和分片常数参考轨迹使用相同的端口通量。所有管段共用一个 θ，将候选解与参考解做凸组合。两个阶段都要求混合面积不低于正参考面积的 1%。参考更新违反正性时拒步。每支管的两条轨迹有相同的体积收支。
- **全网判据**。两阶段按 Δt/2 累计所有管段的 G入口 − G出口。无损内部节点互相抵消，有损节点的净输入为负。对高阶终态检查 E新 − E旧 ≤ 累计输入，按能量量级留舍入余量。超限时二分混合系数。若低阶参考也超限则拒步。可变步长允许缩短重试，固定步长会报错。前后摩擦半步的机械能衰减单独记账。
- **适用范围**。约束的是每个已接受时间步的全网积分机械熵。局部单元熵、无过冲和任意输入总能找到可行解均无保证。一个局部异常可能使全网一起降低高阶权重。光滑锥管测得约二阶自收敛，不能将该阶数外推到激波处。实际输入若允许能量流入，E 可以增加。

输出 `network_supply_J` 为全网管端净输入，`max_network_defect_J` 为单步最大正超额，`friction_loss_J` 为摩擦半步耗散。旧版 `entropy_supply` 和 `max_entropy_defect` 只描述 `entropy_fct`。相关研究见[可变几何与材料的熵稳定平衡格式](https://www.sciencedirect.com/science/article/pii/S009630032500445X)。代码使用上述离散判据。

## 2. 含摩擦的跨临界参考平衡

本路径采用指定离散平衡的残差扣除法。每支管都需提供 `frictionEquilibrium`。按流动方向，正反向均可。下标从 0 起，内部面 f 位于单元 f−1 与 f 之间。几何和材料分区仍可通过 `shockRegions` 指定。

```yaml
frictionEquilibrium: {Q: 0.0001, sonicFace: 50, throatPext: 1200, curvature: 25000}
```

也可改用 `frictionEquilibrium: {Q: 0.0001, headPa: 1000, jumpAt: 50}`。两种控制面互斥，Q 必须非零。每个单元内采用中点摩擦积分。记有向步长为 ds，Cf 为项目原有负摩擦系数。解中心状态时使用

```text
H中心 = H起始面 + ds Cf Q/(2 A中心²)
Q有效² = Q² − ds Cf Q
H结束面 = H起始面 + ds Cf Q/A中心²
```

Q有效只用于反解面积，实际质量通量保持 Q。若网格太粗或对应分支无实根会报错。

- `sonicFace` 处解 A c(A) = |Q|，用该面 `throatPext` 定出临界总压。向上游走亚临界支，向下游走超临界支，面两侧的参考面积和刚度须一致。提供 `curvature` 时，要求均匀管壁，并按 x 相对控制面的有向距离生成静态外压 Pe = Pe* + ρ Cf Q x/A*² − curvature x²，覆盖单元外压。此项令声速点的摩擦与外压梯度相容。省略该参数时使用用户的外压分布，需自行满足控制点相容条件。
- `jumpAt` 模式从上游给定总压 `headPa` 进入超临界支，在指定面按质量通量和动量通量相等求共轭亚临界根，要求下游总压下降。该面两侧须有相同壁律及外压。
- 建立静态参考 E₀ 后，每阶段更新空间残差 R(U) − R(E₀)。同材料用齐次 Godunov，不同材料用带几何源项的局部 Lax–Friedrichs 通量。摩擦源使用 Cf (u − u₀)。质量通量扣除的是各面同一个参考流量。该方法对所构造的参考解保持离散平衡，允许边界扰动使解离开参考态。

此模式使用分片常数空间重构和 SSPRK2。控制位置是输入条件，未知临界点搜索、任意多个控制面、自动判定稳态分支均不在本实现范围。背景见[含摩擦的一维血流全平衡研究](https://www.sciencedirect.com/science/article/abs/pii/S0021999120305246)。

## 3. 有局部损失的跨临界分叉

沿节点向外规定 q 为正。各端沿用 `R_proximal`、`R_distal` 和无量纲 `loss_proximal`、`loss_distal`。取当前阶段内侧面面积 Aref，冻结在本次节点求解中。

```text
Δp = R q + ρ K q |q|/(2 Aref²)
p + ρ u²/2 + Δp = Hnode
Ploss = Σ q Δp ≥ 0
```

单支超临界入流先扣除入口侧损失，再由参考面积比例分流并逐支扣除出口侧损失，反求各支超临界状态。仅当所有最左波速向外时接受。回压足以引起逆向传播时转回有损 JRS 求解。若节点产生净机械能超过容差，停止该试算。参考面积比是闭合假设，K 和 R 由用户给定。本实现没有用几何夹角拟合系数。

`shock_nodes.csv` 逐阶段、逐管端记录已接受的节点通量。H 为管侧总压，单位 Pa，Hnode 为节点总压，dp 是带符号的损失压差。weight 为积分权重，split 为超临界分流标志。声速约束或固定入流引起的额外功率单列为 constraint。核验时使用 Σ(H q + loss_power + constraint) ≈ 0。累计量见 `node_loss_J` 与 `constraint_J`。参考[跨临界节点黎曼问题](https://www.mdpi.com/2073-8994/13/9/1658)。

## 4. 二阶隐式 0D–1D 耦合

CLI 三元 Windkessel 使用 [IMEX-SSP2(2,2,2) 系数](https://iopscience.iop.org/article/10.3847/1538-4365/ac6cec/pdf#page=4)。1D 波动仍用显式 Heun，负载用两阶段对角隐式 Runge–Kutta，两个子系统共享阶段通量，末端流出为正。令 γ = 1 − 1/√2，kᵢ = [Qᵢ − (Pcᵢ − Pout)/R2]/Cc。

```text
Pc₁ = Pcⁿ + γ Δt k₁
Pc₂ = Pcⁿ + (1 − 2γ) Δt k₁ + γ Δt k₂
Pcⁿ⁺¹ = Pcⁿ + Δt (k₁ + k₂)/2
pᵢ = Pcᵢ + R1 Qᵢ
```

逐阶段消去电容压力，使用非线性黎曼曲线求压力与流量。只在整步通过后提交历史。`shock_sdirk.csv` 的 pc0、pc1、pc2、pc 依次为步初、两个隐式阶段和步末值。p1、p2、q1、q2 为对应的管端压力和流量。每步功 work 等于相对 Pout 的电容储能变化 dE 加上 loss。后者包括两电阻的物理耗散及非负项 Cc Δt²(γ−1/4)(k₁−k₂)²/2。

本方法需要固定正 R1、R2、Cc 和 SSPRK2，不支持 ADER3。二阶指固定 1D 空间网格下的光滑时间加密，激波处和任意刚性极限不作统一阶数保证。入口和管内波动仍受 CFL 约束。负载账本采用压力功，全网机械熵另含动能流，两项检验不能直接相加。通用外部 0D 模型的积分器仍由调用方管理。
