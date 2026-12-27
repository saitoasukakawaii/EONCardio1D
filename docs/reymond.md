# Reymond 动脉网络求解器

在项目根目录用已编译的命令行程序运行[六段示例](../input/reymond/bridge.yaml)，无需下载文献或安装 Python 包。

```bash
build/HREATS-TFBLAB -i input/reymond/bridge.yaml
```

`solver.scheme: reymond` 启用这一独立求解路径。示例在第 10 圈达到阈值。两条支路由一段收窄的桥接管相连，两个出口的顺应性和阻力随心室弹性变化。末圈桥接管内流量约为 −4.13 至 14.49 mL/s。波形与参数均为合成值。示例在连接处使用总压连续，该选择对这个狭窄回路很重要。直接换成静压连续时，反向流动放大，求解器在第 2 圈因动量切线系数失去正性而终止。不要把这个算例用作生理基准。

主要物理关系来自 [Reymond 等 2009，式 1–21](https://doi.org/10.1152/ajpheart.00037.2009)。实现采用因果时域卷积、守恒的面积方程和隐式压力网络。可查阅[文献数据、103 段重建、数值验证和仍未解释的偏差](../validation/literature/reymond.md)。

## 输入约定

长度单位 m，压力 Pa，流量 m³/s，容积 m³，时间 s。换算采用 1 mmHg = 133.322368 Pa。`outputDir` 相对于执行目录，默认 `results-reymond`。输入只接受已声明的字段。

| 字段 | 定义 |
|---|---|
| `blood.rho`、`blood.mu` | 密度 kg/m³、动力黏度 Pa·s，均为正 |
| `solver.Period`、`steps_per_cycle` | 周期及每周期固定步数，默认 800 步，至少 2 步 |
| `solver.max_cycles`、`min_cycles`、`cycle_tolerance` | 默认 20、1、0。容差为 0 时运行固定圈数。正容差要求上限至少 3 圈 |
| `solver.field_tolerance` | 默认 0。正值同时记录每站的总面积、剪应力和动量通量变化，启用周期停止时要求这三项也连续两圈低于该值 |
| `solver.spatial` | `element`（默认）使用两点单元，`nodal` 使用中心差分和端点单边差分 |
| `solver.junction` | `pressure`（默认）为静压连续，`total_head` 为总压连续。均要求有向流量守恒 |
| `solver.creep` | 默认 `true`，关闭时所有血管仅使用非线性弹性面积 |
| `solver.shear`、`convection` | 可独立选 `womersley`（默认）或 `parabolic`，对应剪应力和动量通量 |
| `solver.flow_history` | `quadratic`（默认）对新步和前两次流量作二次插值，`linear` 使用线性斜坡 |
| `solver.parabolic_area` | 仅作用于抛物线分量。`reference`（默认）用局部参考截面，`instantaneous` 用当步实际截面 |
| `solver.friction_rule` | `trapezoid`（默认）按原离散计算。`conical` 仅可与 `element`、`shear: parabolic`、`parabolic_area: instantaneous` 合用 |
| `solver.observe`、`write_interior` | 默认观察所有血管，可给出无重复的标签列表。默认输出两端和中点，奇数区间输出中点两侧。开启后输出所选管内所有站点 |
| `reymond.inlet_node`、`initial_pressure` | 网络入口编号及初始腔内压力。`initial_flow` 和 `venous_pressure` 分别为全管初始流量和末梢下游压力，默认均为 0 |

`network` 的每个条目包含以下字段。

* `label` 为唯一标签，`sn`、`tn` 为不同的非负节点编号。正流量从 `sn` 流向 `tn`。允许环路、分流和汇流。除入口外的每个度为 1 的节点必须是带 `wk3` 的 `tn`。至少需要一个出口。
* `L` 是长度，`Rp`、`Rd` 为两端参考**半径**，沿程线性插值。`M` 为等长区间数，产生 `M+1` 个站点。单元法要求 `M ≥ 1`，节点法要求 `M ≥ 4`。整个网络最多 10 万个区间，保存的每圈站点样本数（含初值）最多 1200 万。
* `D` 是扩张性系数（Pa⁻¹），`creep` 是非负的壁蠕变系数。`external_pressure` 为常量管外压，默认 0。
* `wk3` 指定正的近端阻力 `Z`、远端阻力 `R`（Pa·s/m³）和顺应性 `C`（m³/Pa）。表中给出总阻力时先扣除 `Z` 再填写 `R`。
* `compression` 仅可与心室入口一起使用，须给出 `epsilon`、`alpha`、`beta`、`follow_Z`。前两项在 [0,1) 内，`beta` 非负。无 WK3 的血管只可调节 `epsilon`，另两项必须为 0 且 `follow_Z` 必须为 `false`。

入口有两种互斥形式。`reymond.inflow` 接受周期流量，`reymond.heart.elastance` 接受周期等容弹性 $E^*$（Pa/m³）。二者均为按相位严格递增的 `[相位, 值]` 序列，覆盖 0 至 1，首末值相同，步间线性插值。可用如下片段替换示例的 `heart`，同时移除依赖心室的 `compression`。

```yaml
  inflow: [[0, 0], [0.12, 0.0004], [0.34, 0.00015], [0.45, 0], [1, 0]]
```

心室参数可在 `heart` 内覆盖。下表为便于核对列出常用生理单位的默认值，YAML 中**仍需换算为 SI**。

| 参数 | 默认值 |
|---|---|
| `dead_volume`、`initial_volume` | 15、190 mL |
| `filling_pressure`、`filling_resistance` | 14 mmHg、0.003 mmHg·s/mL |
| `kappa`、`maximum_elastance` | 0.0005 s/mL、2.6 mmHg/mL |

## 方程和离散

### 壁面与流动记忆

令 $p$ 为跨壁压，$A_0=\pi R_0^2$ 为 100 mmHg 参考面积。下式使用相同压强单位，$p_r=100$、$p_c=20$、$w=30$ 的数值为 mmHg。程序内部均用 Pa。

$$
A_e-A_0=A_0 D \left[0.4(p-p_r)+5w
\left(\arctan\frac{p-p_c}{w}-\arctan\frac{p_r-p_c}{w}\right)\right].
$$

按印刷系数，参考点的弹性斜率为 $1.016438\ldots A_0 D$。设 $a$ 为各段壁蠕变系数。总面积包含以参考状态为零点的记忆项

$$
A(t)=A_e(t)+a\int_0^\infty
\frac{e^{-s/0.41}-e^{-s/0.00081}}{s}\left[A_e(t-s)-A_0\right]\,ds .
$$

初始压力前假设处于长期平衡，静态偏移乘数是 $1+a\ln(0.41/0.00081)$。两段对数松弛时间上的 24 点 Gauss–Legendre 求积把核展开成指数之和，每步精确积分线性面积斜坡。若总面积、弹性面积或切线顺应性失去正性，整步失败。低跨壁压下的血管塌陷需要另行建模。

在固定参考半径 $R_0$ 上令 $F=\int u^2\,dA$。Womersley 历史由 34 个加权流量模式 $h_j$ 表示，$\dot h_j=(\nu\lambda_j/R_0^2)(Q-h_j)$。$\lambda_j$ 为 $J_2$ 零点的平方或其尾部求积节点。取权重 $w_j$ 及 $b_j$，则

$$
F=\frac{Q^2+\sum_j w_j h_j^2}{A_0},\qquad
\tau=-\frac{\mu}{A_0R_0}
\left(4Q+\sum_j b_j(Q-h_j)\right).
$$

$\tau$ 为壁面对血液的轴向剪应力，正向稳态流对应负号。在反向过零时 $F$ 仍可非零。具体模式见 [WomersleyMomentum.hpp](../include/eoncardio1d/WomersleyMomentum.hpp) 和 [ReymondFlow.hpp](../include/eoncardio1d/ReymondFlow.hpp)。文献中上一周期的谐波处理与这里的因果记忆在启动阶段有差别。

抛物线对照使用 $F=4Q^2/(3A_b)$、$\tau=-4\mu Q/(A_b R_b)$、$R_b=\sqrt{A_b/\pi}$，其中 $A_b$ 由 `parabolic_area` 选择。[Formaggia、Lamponi 和 Quarteroni 2003，第 254 页](https://dumas.perso.math.cnrs.fr/BIBLIO-Quarteroni_JEM03.pdf#page=4)给出相应的动量与摩阻系数。选用瞬时截面时，求解器同时线性化 $F$ 和周向合力 $2\pi R_b\tau$ 对压力的依赖。两个分量可独立切换，Womersley 分量始终在参考截面上评估。

### 动量、连续性与连接

所有存储项使用同一时间算子 $D_t f=(3f^n-4f^{n-1}+f^{n-2})/(2\Delta t)$。启动时复制初态作为前一层。这一点对单次脉冲的起始步精度有影响。基本方程为

$$
D_t A+\partial_x Q=0,\qquad
\partial_x P+\frac{\rho}{A}\left(D_t Q+\partial_x F-\frac{2\pi R\tau}{\rho}\right)=0.
$$

* `element` 在每个区间上用梯形规则积分面积增量、惯性和摩擦项。对流项为两端 $\rho/A$ 的均值乘通量差。先消去两端流量修正，再装配全网压力矩阵。
* `nodal` 在内部站点使用两式的二阶中心差分。端点保留连续性，入口使用 $(-3Q_0+4Q_1-Q_2)/(2\Delta x)$，出口镜像。端口两压力与带状局部方程联立，消元后每段只向全局系统提交两端关系。该布局参考 [Campos Arias 2021 第 2 章式 2.31–36](https://www.ugent.be/ea/ibme/en/staff/biommeda/phd/phd_daime_camposarias-2021.pdf#page=92)，在此配合非线性面积守恒和隐式记忆项使用。每段体积的权重为 $\Delta x\,(1/4,5/4,1,\ldots,1,5/4,1/4)$。用它们对离散连续性加权求和，内部流量恰好消去，留下 $Q_M-Q_0$。
* 连接点可选择同一静压或同一 $H=P+\rho(Q/A)^2/2$，后者只在内部连接端将总压作为未知量，要求 $1-\rho(Q/A)^2(\partial A/\partial P)/A>0$。参见 [Sherwin 等 2003](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Sherwin%20J%20Eng%20Math%202003.pdf#page=14)。没有额外局部损失系数。

### 变径管内的黏性压降

在小动脉末端，管径和跨壁压同时减小可使摩擦压降高度集中。`friction_rule: conical` 只改变摩擦项的空间积分。将实际半径和流量分别在单元两端间线性插值，设 $x=1/\sqrt{A_L}$，$y=1/\sqrt{A_R}$，直接积分

$$
8\pi\mu\int_0^{\Delta x}\frac{Q}{A^2}\,ds
=\frac{8\pi\mu\Delta x}{6}xy
\left[(xy+2x^2)Q_L+(xy+2y^2)Q_R\right].
$$

参考 [Sochi，式 5–9](https://arxiv.org/pdf/1006.1515#page=7) 的稳态局部阻力积分。这里额外允许两端流量不同，并对两端压力和流量求导。两端半径相同时无需另作除零处理。该项不引入额外损失，不限制压力下界，也不代表具有负跨壁压时的真实管腔形状。粗网格即使通过迭代，仍应加密检查最小面积和跨壁压。

### 心室与末端

心室容积和等容压力满足

$$
D_t V=Q_m-Q_a,\qquad P^*=E^*(V-V_0),\qquad Q_m=\max(P_f-P^*,0)/R_f .
$$

主动脉瓣为理想单向瓣。开启时求解 $P_\mathrm{root}=P^*(1-\kappa Q_a)$ 的较小非负根，关闭时 $Q_a=0$ 且 $P_\mathrm{root}\ge P^*$。联立求解四种瓣膜状态，压力导数用于入口导纳。没有为瓣叶质量、关闭延迟或反流添加拟合系数。填充由给定压力源提供，当前网络没有回流至心房的静脉模型。

冠脉激活量 $b=E^*(1-\kappa Q_a)/E_\mathrm{max}$ 使 $D$、$C$、$Z$ 分别乘以 $1-\epsilon b$、$1-\alpha b$ 和 $1+\beta b$。若 `follow_Z: true`，远端阻力与近端同比例变化，否则远端阻力恒定。每次迭代重新计算激活量，构造稀疏切线时冻结该标量，收敛时按完全耦合的残差检查。蓄血量是 $S=C(t)(P_c-P_v)$，入口流量经 $Z$ 后等于 $D_t S+(P_c-P_v)/R$，保留了顺应性变化对储血的影响。

## 守恒、停止条件与输出

每步最多 16 次修正。局部质量、连接、末端和心室残差各不超过 $2\times10^{-16}$ m³/s，动量和总压残差各不超过 $2\times10^{-8}$ Pa，全网体积收支残差不超过 $5\times10^{-15}$ m³/s。这些是数值求解阈值。面积和流量记忆只在接受该步后更新。C++ 接口见 [Reymond.hpp](../include/eoncardio1d/Reymond.hpp)。可构造 `Network`，按入口类型逐步调用 `advanceInflow` 或 `advanceHeart`，读取 `samples()`、`stations()`、`capacitors()` 和 `chamber()`。

正容差下每个站点对压力和流量分别计算 $\max_t |x_n-x_{n-1}|/\max_t|x_{n-1}|$，取全网最大值。分母为零时按差值是否为零取 0 或无穷大。至少满足 `min_cycles`，并连续两圈低于容差才能成功。这个判据在瓣膜关闭和血流换向附近比逐点相对误差稳定。逐点值仍单独报告，可能为 `inf`。与论文逐点 1% 的表述需分开解释。

成功时发布以下文件，失败时保留上次成功输出。除站点布局和逐圈记录外，其余文件反映最后一圈。

| 文件 | 内容 |
|---|---|
| `stations.csv` | 零起站点编号、血管标签、从起点算起的距离。相接血管有自己的端点记录 |
| `waveforms.csv` | 第 0 至第 N 步的腔内压、流量、总面积、弹性面积、壁面剪应力和截面积分动量通量。周期均值用前 N 个样本 |
| `capacitors.csv` | 所有 WK3 的电容压力、储血量和远端流量 |
| `ledger.csv` | 含血管、WK3 和可选心室的总容积及上一时层，入口与远端流量、体积收支残差，心室模式另含弹性、容积、等容压力和两瓣流量。使用心室时，系统外部输入为二尖瓣流量 |
| `segments.csv` | 各段两个端口的累计流量积分和期初、期末 BDF 有效容积，另列期末实际容积 |
| `cycles.csv` | 各圈相对 L2、峰值归一变化、逐点变化、最坏站点、各项残差峰值、累计收支、最小面积比和迭代次数 |

启用 `field_tolerance` 时，`cycles.csv` 追加 `area_peak_change`、`stress_peak_change` 和 `flux_peak_change`，按与压力相同的峰值归一规则检查所有站点。`cycle_tolerance: 0` 时仍按固定圈数运行，仅作记录。计算历史敏感量时建议同时查看这三项和独立频域残差，入口压力与流量稳定后，粗大血管中的慢衰减模态可能仍在变化。

对分段或全网做一圈收支检查时，BDF2 有效容积是 $\widehat V^n=(3V^n-V^{n-1})/2$。用 $\Delta t\sum_{n=1}^N(Q_\mathrm{in}^n-Q_\mathrm{out}^n)$ 核对 $\widehat V^N-\widehat V^0$。直接使用实际容积的首末差还会含有一项端点时间差。
