# 真腔与假腔接入多分支血管网络

[十条血管示例](../input/dissection/branched.yaml)在一段夹层的三个截面发出四条侧支。其中一条继续分叉，中间截面同时有真腔和假腔分支。每个截面的两腔共享膜片，具有各自的血流收支和节点总压。[单段模型](dissection.md)给出了管壁、膜片、守恒通量、非守恒项及材料源项的推导。这里沿用同一套体内方程。

## 运行和读取结果

从 EONCardio1D 根目录运行，依赖 C++20、CMake 及 yaml-cpp。回归测试只用 Python 标准库。可选的加密和已有网络改造脚本另需 PyYAML。

~~~sh
cmake -S . -B build/pair -DCMAKE_BUILD_TYPE=Release -DHREATS_BUILD_TESTS=ON \
  -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DUSE_OpenMP=OFF \
  -DEON_LEGACY_SST=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF
cmake --build build/pair --target HREATS-TFBLAB dissection-check dissection-network-check -j4
ctest --test-dir build/pair -R '^dissection-' --output-on-failure
build/pair/HREATS-TFBLAB -i input/dissection/branched.yaml
~~~

结果位于运行目录下的 `results-paired-tree`。程序拒绝覆盖已有的同名结果文件。重跑时请指定新的 `outputDir` 或在不同目录运行。先打开 `branches.csv`，按 `end=sn` 和支路名筛选。`net_from_node_m3` 乘 $10^6$ 即该支路在一个周期从分叉点净得到的血量，单位 mL。若血管按反方向建模，分叉端为 `tn`，该列仍然以从节点进入血管为正。

~~~text
                T_upper ──┬── T_upper_A
                   │      └── T_upper_B
                   │             T_middle
                   │                │
inlet ───── TL ───101──────────────102─────────────○───── TL ─── descending
              ↕ entry                                      ↕ reentry
  wall ──── FL ────○───────────────202────────────203──── FL ─── wall
                                    │              │
                                 F_middle       F_lower
                   6               14             23        face
~~~

图中 ○ 为另一腔的自动贯通节点。entry 与 reentry 在第 2、27 个单元内，均从零编号。图中的竖向交换只发生在声明的破口处。

## 如何接线

1. 按普通动脉的 `label`、`sn`、`tn` 定义血管。`sn` 是局部坐标起点，`tn` 是终点。节点号使用正整数，可以跳号。多条端口使用同一个号即构成水力连接，流向由解确定。支持多级分叉、任意度数、汇合、平行通道与环路。单根血管的两个端点必须不同。
2. 在 `dissection.pairs` 中按唯一标签配对。每个标签至多出现一次。每一对的两个 `M+1` 数组必须逐点相同，方向相同。可用 `L,M`、`L,dx`，也可直接指定 `xLists`。半径、壁厚、弹性、基准压力和初始值可各自不同。其余普通动脉拥有独立的网格。
3. 分支在已有端点时，令分支的 `sn` 或 `tn` 等于所供血腔的节点号。若夹层继续向下游延伸，将下一对的真腔接真腔节点，假腔接假腔节点。两个水力节点不能共用编号。可以让一腔继续分叉，同时给另一腔设置盲端、负载或单独的分叉。
4. 分支在夹层内部时，用 `taps` 指定 `0 < face < M`。程序在同一轴向面同时切开两腔。省略的一侧自动建立不与其他血管重号的二通节点。若两侧都有分支，请在同一项中同时填写 `trueNode` 和 `falseNode`。每个显式侧支节点需连接其他血管端口、节点破口或节点边界。切分后保留原始的面编号、单元编号、坐标和破口位置。相邻分叉之间允许只有一对单元。
5. 只有一条血管、没有节点破口和节点边界的端点需要设置一个血管边界条件。`wall` 表示轴向流量为零，膜片仍可变形。

~~~yaml
solver: {scheme: dissection, Period: 0.8, cycles: 1, Ccfl: 0.4, order: 2}
dissection:
  pairs:
    - trueLumen: TL
      falseLumen: FL
      kappa: [0.6, 0.6]
      taps:
        - {face: 6, trueNode: 101}
        - {face: 14, trueNode: 102, falseNode: 202}
        - {face: 23, falseNode: 203}
      tears:
        - {id: entry, cell: 2, R: 8.0e6, area: 2.5e-5, Cd: 0.76}
  # Optional. Omit when the flap is intact at this bifurcation.
  nodeTears:
    - {id: fenestration, trueNode: 102, falseNode: 202, R: 1.3e7, area: 1.5e-5, Cd: 0.78}
~~~

该片段对应示例的接线方式，额外演示了位于 14 号面的节点破口。发布的示例默认关闭这个额外破口。上游和下游各有多组夹层时，`nodeTears` 中的两个节点必须属于同一个双腔端面。程序会拒绝将一个截面的真腔直接短接到另一个截面的假腔。若破口仅位于单元中心，放在 `pairs[].tears` 中。同一物理破口只应声明一次。

## 与破口共用截面的入口或出口

[4 mm 近端和 10 mm 远端破口样例](../input/dissection/rudenick.yaml)使用 [Rudenick 等的模型参数](https://doi.org/10.1371/journal.pone.0124011)。近端供液在真腔流量和破口流量之间分配，远端汇合后流过外部阻力。两腔之外无需增加引流管。简化为恒定流量时可以这样写。

```yaml
dissection:
  pairs: [{trueLumen: TL, falseLumen: FL, wall: linear, flapCompliance: 0}]
  nodeTears:
    - {id: proximal, trueNode: 1, falseNode: 3, R: 295975657.8947369}
    - {id: distal, trueNode: 2, falseNode: 4, R: 19118427.63157895}
  nodeBoundaries:
    - {node: 1, type: flow, value: 1.0e-5}
    - {node: 2, type: resistance, R: 133322368.42105263, value: 8000}
```

每个 `nodeBoundaries` 条目引用一个端点或显式 `tap`。同一节点最多一个外部条件，不再给该节点上的血管设置 `inlet` 或 `outlet`。`value` 支持常数和覆盖一拍的连续分段线性波形。与单个血管的坐标方向无关，节点供液量 $I_n$ **流入节点为正**。未声明外部条件的内部节点取 $I_n=0$。

| `type` | 外部条件 |
|---|---|
| `flow` | $I_n=\mathrm{value}$。零值仅封闭外部通路，仍允许节点间交换 |
| `pressure` | $h_n=\mathrm{value}$，约束节点总压 |
| `resistance` | $h_n+R I_n=\mathrm{value}$，$R>0$。流出时 $I_n<0$ |

节点外部条件和血管端点的静压条件使用不同的压力。对压源和低阻外部负载，把整个节点流量方程代入压力关系，包括邻接破口和对侧腔的导数。阻力超过 $10^8$ Pa·s/m³ 时，改用 $I_n=(\mathrm{value}-h_n)/R$ 组装流量残差。两种写法都核对原压力关系。详见[三频验证与顺应性差异](../validation/dissection/rudenick.md)。

## 分叉处的特征线相容性

记 $s=+1$ 表示 `sn`，$s=-1$ 表示 `tn`，$w=sQ$ 以离开节点、流入血管为正。血管入口波形及输出 $Q$ 均以血管自身的 $+x$ 方向为正。每个 SSPRK2 阶段从该阶段的两腔面积、流量反算内侧压力。默认采用端部单元常值内侧迹。`solver.reconstruction: total_head` 会对每个端部单元加上局部稳态的半格压降修正，见[双腔稳态与台阶传递检验](../validation/dissection/total-head.md)。

设 $A$ 为两腔实际面积，$D=\partial A/\partial p$，$K=D^{-1}$。自由壁顺应性记为 $b_i$，膜片顺应性为 $C_s$。

$$
D=\begin{pmatrix} b_T+C_s&-C_s\\-C_s&b_F+C_s\end{pmatrix},
\qquad U=\operatorname{diag}(Q_i/A_i),\qquad
H=\frac{\sqrt{\operatorname{diag}(A)}K\sqrt{\operatorname{diag}(A)}}{\rho}.
$$

冻结材料，四个特征速度满足 $\det((\lambda I-U)^2-H)=0$。程序检查 $B=H-U^2$ 正定，使每端恰有两支传入血管、两支来自血管内部的特征。用 $Y_s=\mathrm dQ/\mathrm dp$ 表示允许的边界增量。令 $X=Y_s K$，必须满足

$$
X^2-2UX=\frac{\operatorname{diag}(A)}{\rho}K-U^2,\qquad
s\lambda_j(X)>0.
$$

此条件保留从内侧到达端面的信息。相应的两个正速率 $v_j$ 由 $\det(v^2I-2svU-B)=0$ 求出。令 $S=\sqrt{\operatorname{diag}(A)}$，应用二阶矩阵的 Cayley–Hamilton 恒等式得到

$$
[(v_1+v_2)I-2sU]R=B+v_1v_2I,\qquad
Y_s=sSRS^{-1}D .
$$

该表达式避免了在重根附近选取两个几乎平行的特征向量。膜片可动时，$Y_s$ 的非对角项使另一腔的压力变化同时影响本腔流量。

端面压力从内侧 $p_i$ 沿直线 $p(\tau)=p_i+\tau(p_b-p_i)$ 到达试探值 $p_b$。在这条路径上按

$$
\frac{\mathrm dQ}{\mathrm d\tau}=Y_s(p,Q)(p_b-p_i)
$$

用四阶 Runge–Kutta 积分，每个子阶段更新两腔面积、速度和特征子空间。分段依据为相对压力增量、面积比对数的最大绝对值，每个子步对应的尺度上限为 0.01。普通动脉与膜片锁定的双腔使用标量相容关系 $u_b=u_i+s[I(p_b)-I(p_i)]$，平方根管壁 $I=4c$，线性管壁 $I=2c$。这是有限振幅光滑波的路径近似。对强激波、超临界流、完全塌陷及变化的入射特征数，当前网络模型不提供通用黎曼解。

## 两腔和全部支路如何联立

每个水力节点 $n$ 有一个独立的总压 $h_n$。每个端口有一个静压未知量 $p_b$。在截面 $b$，设 $a_b$ 为求得的实际面积，$a_i$ 为该阶段端部单元的实际面积。端部损失系数 $R_b,\xi_b$ 分别对应 `R_proximal`、`loss_proximal` 或 `R_distal`、`loss_distal`，均为非负，默认零。

$$
p_b+\tfrac12\rho(Q_b/a_b)^2+R_b w_b+
\tfrac12\rho\xi_b w_b|w_b|/a_i^2=h_n,
\qquad
\sum_{b\in n}w_b+\sum_{e\in n}\sigma_{ne}q_e=I_n .
$$

节点无储血。没有节点破口时两腔分别满足流量守恒，压力和流量通过 $D$、$Y_s$ 联动。即使只有真腔分支，贯通的假腔也有自己的压力和流量方程。两腔总压没有被强制设为同一个值。流量发生反向时，损失项随 $w_b$ 改变符号，耗散功率仍非负。

默认 `nodeTears` 对两端的节点总压使用被动开口关系。$q_e>0$ 表示真腔流向假腔，真腔节点 $\sigma_{ne}=+1$，假腔节点 $\sigma_{ne}=-1$。

$$
h_T-h_F=R_e q_e+K_e q_e|q_e|,\qquad
K_e=\frac{\rho}{2(C_d A_e)^2},\qquad
\frac{\partial q_e}{\partial(h_T-h_F)}=\frac1{R_e+2K_e|q_e|}.
$$

必须给定 $R_e>0$，省略开口面积时 $K_e=0$。节点破口以端面通量进入两腔，节点间耗散功率为 $(h_T-h_F)q_e$。位于单元中心的 `tears` 使用当地静压差，沿用单段模型的双向质量和供血腔轴向动量源。两种位置对应不同的离散处理。

求解时每个普通端口消去一个静压未知量，每个配对端面同时消去两个。双腔 $2\times 2$ 局部块的非对角项保留到节点总压的稀疏 Schur 补。每个破口增加一个独立的流量未知量。以 $10^{-8}$ m³/(s·Pa) 为流量尺度，使未知量与总压量级接近。两侧守恒行中同一流量符号相反，另加 $R_e q_e+K_e q_e|q_e|-(h_T-h_F)=0$，流量导数为 $R_e+2K_e|q_e|$。这避免了在低阻大破口反流时每轮对两个接近的绝对压力作差后反算流量。求出节点总压和破口流量修正后回代所有端面，用回溯线搜索重新计算整条特征路径。非线性路径采用端面切线作拟牛顿近似。绝对收敛阈值为流量 $2\times10^{-17}$ m³/s 和压力 $2\times10^{-9}$ Pa。结果写回有限体积边界通量，不再逐腔重新施加一遍端口条件。

### 可选的节点破口惯性

为 `dissection.nodeTears` 中的一项设置 `inertance`（Pa·s²/m³）可以让流量相对压差有相位滞后。默认值为零。正惯性时可用 `Qinit` 指定破口的初始真腔到假腔流量（m³/s），默认零。以下片段取自[双破口算例](../input/dissection/rudenick.yaml)的近端配置，额外给定一个假设惯性。保留算例中的远端破口与外部供液。

```yaml
- {id: proximal, trueNode: 1, falseNode: 3, R: 295975657.8947369, inertance: 4.19468e5, Qinit: 0.0}
```

设 $H=h_T-h_F$，$F(q)=Rq+Kq|q|$，惯性为 $L$。此时关系为 $L\dot q=H-F(q)$，破口没有容积储存。步初固定已接受的 $q_0$，重新求所有节点总压。预测流场得到后，第二次联立求节点与破口流量

$
2L(q_1-q_0)/\Delta t+F(q_1)-H_1=H_0-F(q_0).
$

求解时以 $\min(10^{-8},\Delta t/(2L))$ 为增量尺度，直接在残差中使用缩放后的增量，避免大惯性或短步长下相减损失精度。阶段流量 $q_0,q_1$ 各占半个步长，更新时只提交一次 $q_1$。拒绝试算不会改变 $q_0$。C++ 的 `OpeningStep` 需要按破口顺序提供状态，`dt=0` 只求瞬时迹，正步长使用步初流量与总压差。梯形法对很快的衰减模态可能产生交替振荡。应通过减小 `dt` 验证最短松弛时间尺度已充分解析。

用上横线表示两个阶段的算术平均，动能增量与压力做功满足

$
\Delta (Lq^2/2)=\Delta t\,\bar q\,\bar H-\Delta t\,\bar q\,\overline{F(q)} .
$

第二项的耗散非负，即使两阶段流量异号也成立。瞬时 $qH$ 可为负，`loss_W` 仅计算阻力耗散。能量表按上式取平均量的乘积，和逐阶段计算功率再平均有区别。破口局部收支没有覆盖整张网络的动能、壁应变能或数值耗散。参数估计和独立频域对照见[破口传递验证](../validation/dissection/rudenick.md)。

## 端点、材料和时间推进

| 端点写法 | 方程与方向 |
|---|---|
| `inlet: wall` 或 `outlet: wall` | $Q_b=0$ |
| `{type: flow, value: ...}` | 给定沿血管坐标的 $Q_b$ |
| `{type: pressure, value: ...}` | 给定静压 $p_b$ |
| `{type: resistance, R: ..., value: ...}` | $p_b+Rw_b=p_\mathrm{out}$ |
| `{type: wk3, R1: ..., R2: ..., Cc: ..., Pout: ..., PcInit: ...}` | $p_b+R_1w_b=p_c$，$C_c\dot p_c=-w_b-(p_c-P_\mathrm{out})/R_2$ |

高阻端口接近封闭时，直接计算 $p_b+Rw_b-p_\mathrm{out}$ 会放大特征流量的舍入误差。令 $R$ 为端点阻力或 WK3 的 $R_1$，$p_*$ 为下游压力或该阶段的电容压力。当 $R$ 大于压力容差与流量容差之比 $10^8$ Pa·s/m³ 时，程序改用等价的流量方程 $Q_b(p)-s(p_*-p_b)/R=0$ 及相应的导数。端面通量取 $s(p_*-p_b)/R$，同时检查它与特征流量的偏差、原压力方程残差及亚临界条件。较小阻力和 $R_1=0$ 的端口继续直接求解压力方程。

- `value` 可以是常数或覆盖一个完整周期的 `[[t0, v0], ...]` 时间序列，首尾连续。支持普通仓库算例的 `inlet: Q`、`inlet: P` 配合 `inlet file` 双列波形，文件相对于 YAML 定位。`outletType: resistance` 使用 `R_TOT` 或 `R1`，`outletType: wk3` 使用显式 `R1,R2,Cc`。`PcInit` 默认取本端初始静压，`Pout` 默认零。
- 配对段及普通动脉均支持 `A0`、`R0`、`Rp/Rd`、`RLists` 和 `beta` 或 `E`。直接给 `E` 时可用 `h0`、`hR`、`hLists`，未提供厚度时网络模式沿用动脉默认壁厚公式。给定半径而未指定 `E`、`beta` 时采用原有 Olufsen 刚度。普通动脉采用平方根管壁、原生双材料 Godunov 通量。双腔段可用 `wall: sqrt` 或 `wall: linear`。可将 `kappa` 换成 `flapCompliance`，单位 m²/Pa，允许逐单元指定，用零模拟锁定膜片。
- `gamma_profile` 支持各管独立的正标量或原网格上的 M 个正值，自动切分保留每个单元的值。默认值 9。[非圆截面试验](../validation/dissection/sections.md)演示了怎样从实测形状估计等效准稳态阻力。
- `solver.wall_friction: zielke` 在真腔、假腔和所有普通支管启用[非定常层流摩擦](../validation/dissection/zielke.md)，要求正黏度，默认 `quasi_steady` 保持原有行为。各单元维护独立速度历史，步长回退时历史、流场及电容状态一起回退。
- `wall_kernel` 在 `zielke` 模式下接受[截面响应参数](../validation/dissection/section-kernel.md)。每管可给一个对象，也可按切分前的网格给 M 个对象。省略时使用圆管参数。同一管的 `wall_kernel` 与 `gamma_profile` 互斥。
- `order: 1` 为单元常值，`order: 2` 使用受限的 MUSCL 重构。各段、两腔和 Windkessel 电容共用一个 SSPRK2 时钟。两阶段均重新计算端口、材料作用、摩擦、破口流量及 CFL。只在两个阶段全部通过后提交。预测状态越界时回退整个网络并缩短步长。
- `Ccfl` 取值在 $(0,0.5]$，默认 0.4。`dt` 和 `nsteps` 只能选一个，作为每步时间上限或每周期最少步数。步长还受两腔最快波、普通血管、破口、摩擦、电容和所有波形采样时刻约束。网络默认运行一拍，`Period` 默认 1 s。`outputCycles` 为开始写详细快照的周期序号，从零起算，默认只保留最后一拍的详细快照。
- `solver.outputSamples: N` 与 `OUTPUTNSTEP` 互斥。每拍在 $T/N,2T/N,\ldots,T$ 落步，在 `outputCycles` 指定的拍及其后按这些时刻输出已接受的场。初态仍单独保留。周期末只保存一次。该选项可能进一步缩短步长，所有拍均采用相同的采样约束。`ports.csv` 和 `nodes.csv` 仍是通往该快照的最后一个积分步的两个阶段，`stage=1` 为预测状态。对照实测波形请读取 `fields.csv`。
- 两条血管且沿用旧式单组 `dissection.trueLumen/falseLumen`、没有 `taps` 时，仍使用原来的单段求解和输出。要强制使用网络求解，包括两条血管的情况，请显式写 `dissection.pairs`。

## 输出与 C++ 调用

所有原始数值使用 SI。`stage=0` 是步初状态，`stage=1` 是欧拉预测状态，二者均对该接受步贡献 $\Delta t/2$。要逐步复算所有端面，请用 `OUTPUTNSTEP: 1` 和 `outputCycles: 0`。

| 文件 | 含义 |
|---|---|
| `fields.csv` | 初始场与已接受的单元中心场，包括原始标签、配对血管、全局编号、面积、流量、压力、膜片面积增益和速度。`zielke` 另有 `WSS_Pa`，对应 C++ 的 `NetworkSample::wallShear` |
| `ports.csv` | 发布步两个阶段的所有端面，`from_node_m3_s` 为 $w$，`volume_from_node_m3` 为该阶段的积分贡献 |
| `nodes.csv` | 发布步的节点总压、血管端口数、含节点破口的流量残差、最大总压残差、功率、损失和流向破口的净流量 |
| `branches.csv` | 每拍所有端面汇总，正反向量按轴向分别积分，净量按从节点指向血管计算，另给平均和极值流量及平均静压 |
| `tears.csv` | 每个接受步的单元内破口压差、流量、单步净量与累计正反向量 |
| `node_tears.csv` | 每个接受步两个阶段的节点破口、总压差、流量、耗散及积分量 |
| `node_tear_energy.csv` | 仅设置正惯性时生成。逐步列出每个惯性破口的起止流量、末动能、动能变化、压力做功、阻力耗散及收支偏差，能量单位 J |
| `node_boundaries.csv` | 仅设置节点边界时生成。所有接受步、两个阶段的节点总压、外部注入量 $I_n$、积分体积与输入功率 $h_n I_n$ |
| `loads.csv` | 每步电容压力、来自血管的血量、流往远端的血量及电容收支偏差 |
| `energy.csv` | `solver.energy_audit: true` 时记录所有接受步的[输入功、储能变化、耗散和余差](../validation/dissection/energy.md)。边界取在管端，末端电容在能量控制体外 |
| `balance.csv` | 每步血管储血量、端口净流入、累计电容储血变化、全系统净输入及分段、节点、功率与系统残差 |

`branches.csv` 的周期从 1 起算。每拍汇总使用每个接受步的两个阶段，即使快照稀疏也可直接读取正反向量。`nodes.csv` 中 $P_\mathrm{vessel}+P_\mathrm{loss}+h_n(q_\mathrm{to\ tears}-I_n)$ 应接近零。$I_n$ 按 `step,stage,node` 关联。`balance.csv` 的 `port_in_m3` 包括外部节点和血管边界的净输入，破口属于系统内部交换。逐段体积核算包括段内破口。全系统体积核算还包括所有电容 $C_c[p_c(t)-p_c(0)]$，外部输入扣除电容的远端排出量。

[网络接口](../include/eoncardio1d/DissectionNetwork.hpp)由 `EON::Cardio1D` 提供。`samples()` 读取已接受的单元中心值。`junctions()` 在当前状态重新求端面，返回端口、内部节点（含 `injection`）与节点破口，不推进时钟。`solveJunctions` 可独立接收任意次序的普通与配对端面，用于其他一维时间推进器。完整输出用全新网络的 `run(directory)`。

~~~cpp
#include "eoncardio1d/DissectionNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <iostream>

namespace d = eon::cardio1d::dissection;
int main() {
    const auto file = std::filesystem::path("input/dissection/branched.yaml");
    d::Network graph(YAML::LoadFile(file.string()), file.parent_path());
    while (graph.time() < 0.8) {
        const auto step = graph.advance(0.8 - graph.time());
        const auto ends = graph.junctions();
        for (const auto& p : ends.ports)
            if (p.label == "F_middle" && p.left)
                std::cout << ends.time << ',' << p.fromNode() << ',' << step.maxImbalance << '\n';
    }
}
~~~

这是同步一维动脉网络入口。原有 `CoupledNetwork` 的独立血管端口驱动器不接受双腔配置。当前网络模式不包含外部 0D/3D 求解器、静脉瓣、袖带、结构树、局部子步或速度剖面的动量通量修正。下文算例均为合成改造。另见 [TBADFlow 体外实验对照](../validation/dissection/tbadflow.md)，其中区分测量输入、留出结果和降维假设。

## 可重复的数值检查

下列结果来自 macOS arm64 的 Release 严格浮点构建。基线为 `fcc798a`。使用 [C++ 测试](../tests/dissection_network.cpp)和[独立 CSV 核对](../tests/dissection_network_cli.py)检查下列性质。

- 在两种管壁律、流速不等甚至反向、重根和近重根下检查特征子空间的矩阵恒等式。对比压力路径的有限差分导数、同相波的标量精确不变量及左右端方向。
- 对称双腔在静息状态下的两个特征导纳为 $y_+=\sqrt{A_0 b/\rho}$ 和 $y_-=\sqrt{A_0(b+2C_s)/\rho}$。记 $Y$ 的对角元为 $(y_++y_-)/2$，非对角元为 $(y_+-y_-)/2$，$D_b$ 为各腔支路导纳和组成的对角阵。真腔入射单位压扰动的解析节点响应为 $(2Y+D_b)^{-1}2Y(1,0)^T$。单个面积为主腔四分之一的真腔分支给出真腔透射系数 0.905274，假腔响应系数 −0.018434。十条同侧加四条对侧分支时为 0.491477 和 −0.070549。两项与小扰动数值解的绝对差均小于 $6\times10^{-7}$。锁定膜片后对侧响应消失。
- 对比自动切分与手工拆成四组配对段、打乱血管顺序、反转假腔侧支、并联后重新汇合。逐单元比较面积、压力与带符号流量。另测一侧盲端、静息时两腔压力不相等、分叉处破口双向输运与无破口时封闭假腔的储血守恒。
- 在普通动脉和双腔段的起点、终点分别设置 $10^{12}$ Pa·s/m³ 的阻力，检查正反向流动和特征相容性。另将两处 WK3 的 $R_1$ 同时设为零或 $10^{12}$ Pa·s/m³，复核两个阶段的端面压力、电容收支及全系统守恒。
- 从两个阶段的 CSV 独立重建每条血管的体积、节点总压、功率收支、出口电容更新和分流量。检查非法端点、错位网格、错接破口、重复边界及超临界状态会被拒绝。第二阶段失败后核对已接受时刻、面积、流量和端口压力不变。

### 十条血管的首拍

示例运行 0.8 s 共 4,273 步，最大节点流量残差 $1.88\times10^{-17}$ m³/s，最大总压残差 $1.73\times10^{-11}$ Pa，计入五个电容后最大累计系统体积偏差 $1.46\times10^{-18}$ m³ 以内。只切换示例中注释的节点破口可以得到下面的对照，原有两个单元内破口在两次计算中均保留。

| 侧支 | 供血腔 | 轴向坐标 mm | 14 号面完整时净量 mL | 14 号面有破口时净量 mL |
|---|---|---:|---:|---:|
| T_upper | 真腔 | 48 | 1.589227 | 1.584798 |
| T_middle | 真腔 | 112 | 0.786107 | 0.783862 |
| F_middle | 假腔 | 112 | 0.638694 | 0.650374 |
| F_lower | 假腔 | 184 | 0.731254 | 0.744394 |

开启节点破口后，其首拍真腔向假腔输送 0.948942 mL，假腔向真腔输送 0.322680 mL。两者之差为净交换量。侧支取血量还取决于其他端口流量和两腔储血变化。

### 网格和时间步敏感性

~~~sh
python3 -B validation/dissection/refine_network.py build/pair/HREATS-TFBLAB
~~~

[加密脚本](../validation/dissection/refine_network.py)对所有血管同时加密，固定三处分叉面和两个单元内破口的中心位置。额外节点破口保持关闭。四条支路列为首拍轴向净流入量，单位 mL。峰值取两个单元内破口全部接受步的最大绝对静压差。

| 单元对数 | CFL | T_upper | T_middle | F_middle | F_lower | 峰值压差 Pa |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0.4 | 1.589227 | 0.786107 | 0.638694 | 0.731254 | 305.506 |
| 30 | 0.2 | 1.589227 | 0.786107 | 0.638693 | 0.731254 | 305.500 |
| 30 | 0.1 | 1.589227 | 0.786107 | 0.638693 | 0.731254 | 305.500 |
| 90 | 0.4 | 1.589255 | 0.786120 | 0.638653 | 0.731215 | 312.401 |
| 150 | 0.4 | 1.589232 | 0.786108 | 0.638691 | 0.731261 | 315.087 |
| 270 | 0.4 | 1.589209 | 0.786096 | 0.638742 | 0.731323 | 318.037 |

150 到 270 对单元之间，四条支路净量变化均小于 0.01%，破口峰值压差变化约 0.93%。30 到 270 对单元的峰值压差相差约 4%。空间加密时步长也随之改变，分流量变化未呈现统一的渐近阶次。关注破口峰值时应另做局部加密检查。

### 将已有动脉树改为双腔主动脉弓

[生成脚本](../validation/dissection/arch_network.py)在新目录内复制供血波形，将两段相邻主动脉弓改成真、假腔面积占比 65% 和 35% 的合成模型。假腔起止端封闭，两个破口分处第一和第二段。左颈总动脉默认连假腔，用 `--from-true` 可保留真腔供血。脚本使用原始网格、材料输入、波形和显式出口参数，未指定末梢压力的 WK3 取该血管的外压。选择一个尚不存在的目标目录。

~~~sh
exe="$PWD/build/pair/HREATS-TFBLAB"
python3 -B validation/dissection/arch_network.py jcjWK9 build/arch-fl
python3 -B validation/dissection/arch_network.py jcjWK9 build/arch-tl --from-true
python3 -B validation/dissection/arch_network.py adan56 build/arch-adan
python3 -B validation/dissection/arch_network.py matthys2007 build/arch-matthys
for directory in build/arch-fl build/arch-tl build/arch-adan build/arch-matthys
do
    (cd "$directory" && "$exe" -i case.yaml)
done
~~~

| 改造来源 | 含两条新增假腔的血管总数 | 左颈总动脉起源 | 步数 | 首拍支路净流入 mL | 最大系统体积偏差 m³ |
|---|---:|---|---:|---:|---:|
| jcjWK9 | 11 | 真腔 | 63,251 | 1.529483 | 7.78e−18 |
| jcjWK9 | 11 | 假腔 | 56,616 | 1.516105 | 5.69e−18 |
| ADAN56 | 79 | 假腔 | 19,362 | 5.148587 | 6.91e−19 |
| Matthys2007 | 39 | 假腔 | 37,292 | 2.068654 | 1.23e−18 |

前两行只更改了同一支路的供血节点。后两行使用不同的树、材料、脉冲和末端负载，不能用来单独估计改变供血腔的影响。这些首拍数据只验证数值接线和守恒，未证明周期稳态或生理准确性。
