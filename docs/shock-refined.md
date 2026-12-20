# 激波局部限幅、单元内稳态、动态分叉与瓣膜事件

沿用[上一版构建和 SI 单位](shock-local.md)。原始默认求解器、`cell_entropy`、`geometry_split`、整数面和 `auto` 搜索及原有闭环接口都可以继续使用。下列 7 个算例分别启用新选项。

| 输入 | 主要选项 | 可检查的量 |
| --- | --- | --- |
| [J3-patch](../input/shock/J3-patch.yaml) | `scheme: cell_entropy_patch` | `cell_entropy.csv` 给出逐单元能量和共享面通量 |
| [J2-reservoir](../input/shock/J2-reservoir.yaml) | `inlet: reservoir` 与 `outletType: reservoir` | `shock_summary.csv` 给出重试和整步降阶次数 |
| [sonic-subcell](../input/shock/sonic-subcell.yaml) | `sonicFace: subcell` | 103 mm 处的连续临界控制 |
| [jump-subcell](../input/shock/jump-subcell.yaml) | `jumpAt: subcell` | 143 mm 处的驻波、两侧共轭面积及体积 |
| [flow-split](../input/shock/flow-split.yaml) | `shockJunction: flow_split` | 每一级的分支流量、局部损失系数及功率 |
| [valve-events](../input/shock/valve-events.yaml) | `circulation.eventTolerance: 0.000002` | 双端口闭环的开闭顺序和时刻 |
| [flow-tree](../input/shock/flow-tree.yaml) | 局部限幅、动态分叉、四心腔闭环与瓣膜事件 | 三端口闭环中的反流、节点损失和总量守恒 |

```powershell
$exe = "./build-shock/HREATS-TFBLAB.exe"
& $exe -i input/shock/flow-tree.yaml
python -B tests/shock_refined.py $exe
```

## 局部面积约束和通量恢复

在原有逐单元熵检查上增加两道局部条件，保留 SSPRK2、对称摩擦和共享面系数。见 [CellEntropy.hpp](../include/eoncardio1d/CellEntropy.hpp)。

1. 同材料相邻单元的压缩速度差超过平均波速的 5% 时，标记面两侧各五格。在直接相邻的三格材料相同处，将更新后面积限制在三格旧面积和当前低阶预测面积的最小值与最大值之间。面积比较允许 128 倍机器精度乘以局部面积上界，避免在常值区因舍入改变分支。
2. 若六轮修正仍有超额，将未通过单元的两面退回低阶通量，仅重查通量变化的邻居。每次真正回退至少消去一个非零系数，故队列不会无限循环。随后在未标记区域按奇偶面分组尝试恢复高阶通量。只接受左右两格同时满足面积和熵条件的系数。

对任意固定的邻面系数，更新状态是当前面系数的仿射函数。正面积分支上机械熵 Hessian 的流量对角元为 $\rho/A$，行列式为 $\rho^2c^2/A^2>0$。加入仿射熵通量后次水平集仍凸，面积上下界也是线性约束，可用区间二分。这个论证以低阶可行参考和给定边界功率为条件。不能据此推出任意材料、节点和输入下均有可行解。传入边界可能引发拒步。光滑波、间断误差和步数应同时评估。

`reservoir` 将初始端部状态放在域外，与管内重构状态求齐次黎曼问题。零特征速度处的采样状态同时提供质量通量、动量通量和边界功率。原 `fixed` 将端部迹直接固定。两者给出不同的反射条件，J2 边界对照单列，标准单管基准继续使用 `fixed`。

## 含摩擦的单元内参考态

[ShockSubcell.hpp](../include/eoncardio1d/ShockSubcell.hpp) 为 `scheme: friction_transcritical` 增加 `subcell`。设 $H=P/\rho+Q^2/(2A^2)$，带符号摩擦系数 $C_f$ 满足 $H'=C_f Q/A^2$。

**驻定激波**。给定 `Q`、沿流向的 `headPa` 和 `downstreamHeadPa`，分别从入口和出口向管内推进超临界支和亚临界支。在一段常材料内令 $z=\log A$，按下式积分

$$
\frac{dZ}{dz}=A^2 c^2-Q^2,\qquad
\frac{dW}{dz}=A(A^2 c^2-Q^2),\qquad
\Delta Z=C_f Q\Delta x,\qquad \bar A=\Delta W/\Delta Z .
$$

代码用幂函数和 `expm1` 直接计算差值。候选单元必须能从两端延拓，且共轭状态总压与下游反推总压之差有孤立零点。二分求根，检查动量通量相等、总压下降和波支方向。若快支占单元的比例为 $f$，则参考面积取 $f\bar A_f+(1-f)\bar A_s$。不增加空间单元，也不会出现由极短子段带来的额外 CFL 限制。要求非零摩擦，拒绝材料突变面上的重合根、欠定与多根。

**连续临界截面**。均匀管壁下给出 `pressurePolynomial: [p0,p1,p2]`，要求 $p_2<0$。由 $A_c c(A_c)=|Q|$ 和 $p_1+2p_2 x_c=\rho C_f Q/A_c^2$ 确定控制点。用 $z=\log(A/A_c)$，$B=C_f Q/A_c^2$，$D=\partial_z(c^2-u^2)|_{z=0}$。对稳态方程在临界点求导，得到正则起始斜率 $w$ 满足

$$
D w^2+2B w +2p_2/\rho=0 .
$$

选与 $Q$ 异号的斜率，从 $x_c$ 向两侧用 RK4 积分面积及体积，每个单元或子段取四个积分步。变截面或离散外压可继续用 `sonicFace: auto`。两类 `subcell` 都用于构造初始参考态。时间推进沿用参考态残差扣除，允许扰动传播，未实时追踪运动激波。

`shock_locations.csv` 的 `face_m` 标记最近的面。`shock_subcell.csv` 的 `x_m`、零基索引 `j`、`fast_fraction` 和 `A_mean` 给出实际控制位置、所在单元、快支长度占比及参考平均面积。`is_jump=1` 时 `A_fast,A_slow` 是跳跃两侧的极限面积，`head_residual_Pa` 是共轭总压匹配误差。连续控制两侧都取临界面积，跳跃残量列记零。

## 随界面流量变化的损失

[节点实现](../include/eoncardio1d/JunctionDriver.hpp)仍由 `axis` 或 `branchAngleDeg`、端部参考面积和 `splitExponent` 得到设计值 $K_0$。对每个时间级，以解出的母管入流速度 $u_p$ 和子支外流速度 $u_j$ 计算

$$
K_j=\frac{(u_j-u_p\cos\theta_j)^2+(u_p\sin\theta_j)^2+v_*^2 K_0}{u_j^2+v_*^2}.
$$

`solver.lossVelocity` 为正的正则化速度 $v_*$，示例与默认值均为 0.1 m/s。该模型用实际速度矢量差描述转向和大小变化，限制接近零流量时的奇异性，所得系数非负。实现将 $K_j$ 乘以内层参考面积与界面面积之比的平方，送回原有节点黎曼求解器，重复至 $|K_{new}-K_{old}|/(1+K_{new})<10^{-11}$。常规分流使用 0.75 松弛系数。超临界透射仍需满足波速方向和几何分流约束，若不满足则转入耦合波曲线求解。迭代不收敛会明确报错。

`flow_split` 节点在 `shock_nodes.csv` 中输出配对的界面面积 `Aref` 与 `K`。由 $\Delta p=Rq+\rho Kq|q|/(2A_{ref}^2)$ 可重算压降及非负耗散功率。设计系数、角度与正则化参数仍需实测或三维 CFD 校准。该闭合关系是可检验的工程模型。

## 瓣膜切换与时间收敛

在 [Circulation](../include/eoncardio1d/ShockCirculation.hpp) 中，启用 `eventTolerance` 后，阻性单向支路按两腔压差判断开闭。端口瓣膜由零流量特征解得到阻断压，再与腔压按轴向比较。若试步前后的开闭状态不同，且步长超过给定的秒数，则利用压差预测缩短步长，重新求解 0D 两个隐式级和 1D 预测与校正。所有检查通过后一次提交。固定步数模式允许内部子步，并返回每个原定时间点。`shock_summary.csv` 的步数计入子步，重试次数包含事件细分。

`shock_events.csv` 的 `is_port,index` 对应 `shock_loop.csv` 的端口或支路编号。`opens` 标记打开或关闭。`t_left,t_right` 是一次已接受子步的时间端点，`t_root` 是端点压差的线性插值零点。容差控制的是离散变号区间宽度。时间离散和空间离散误差仍然存在。仅检测步端变号，同一步内连续两次切换或切触可能漏检。

[独立检查](../tests/shock_refined.py)在固定 8 格、104 ms 时窗内捕获二尖瓣关闭、肺动脉瓣打开和主动脉瓣打开。以 4096 个标称步作参考，在 128、256、512、1024 步上比较三个切换时刻和终时场量。四心腔与体、肺循环示例均使用合成参数。外部 EONCardio0D 桥接接口和显式 1D 的稳定步长限制保持不变。
