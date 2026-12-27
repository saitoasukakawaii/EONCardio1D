# Kroon 压力与流量求解器

在配置中显式选择 `solver.scheme: kroon`。这个求解器适用于给定单个周期性入口流量、末端为三元件 Windkessel（WK3）的弹性血管网络。分流、汇流和动脉环都可以直接表示。共享节点采用静压连续和有向流量守恒。

[六段回路示例](../input/kroon/bridge.yaml)不需要文献文件。从项目根目录运行

```bash
build/HREATS-TFBLAB -i input/kroon/bridge.yaml
```

算例有两条不对称支路、一条桥接血管和两个 WK3。桥接血管也能反向流动。该例在严格浮点构建下用 12 个心动周期达到阈值。要切换至文献离散，设置 `mass: pressure` 和 `momentum: lagged`。另见[60 段文献网络实验和局限](../validation/literature/kroon.md)。

## 参数与单位

使用 SI 单位。血管外压固定为零，输入压力相对这个基准。所有参数在运行期间恒定。用 `outputDir` 指定目录，默认 `results-kroon`，相对路径从进程工作目录解析。

| 位置 | 含义 |
|---|---|
| `blood.rho`、`mu`、`sigma` | 密度 kg/m³、动力黏度 Pa·s、壁泊松比。`sigma` 取值在 [0,1) 内 |
| `solver.Period`、`steps_per_cycle` | 周期 T（s）和每周期的固定步数 N，步数默认 1000 |
| `solver.max_cycles`、`min_cycles`、`cycle_tolerance` | 默认 40、1 和 0.001。相邻周期至少从第 2 圈起比较。容差为零时运行恰好 `max_cycles` 圈 |
| `solver.pressure_rms_floor`、`flow_rms_floor` | 可选的归一化均方根下限，单位 Pa 和 m³/s。均默认为零 |
| `solver.mass`、`momentum` | 默认 `pressure`、`lagged`。可选组合见下表 |
| `solver.write_interior` | 默认 false，保存每条血管两端。设为 true 时保存每个计算测点 |
| `kroon.inlet_node`、`inflow` | 入口节点编号和一组 `[t/T, Q]`。流量单位 m³/s，流入为正。相位严格递增，首尾相位为 0 和 1，流量必须相等 |
| `kroon.initial_pressure` | 必填。前两个时间层的所有血管与电容均从该压力（Pa）开始，流量均为零 |
| `kroon.venous_pressure` | 末端静脉压 Pa，默认零 |
| `kroon.p0`、`p1`、`p2`、`beta1`、`beta2` | 参考压力 13300 Pa，顺应性参数 2700 Pa、4000 Pa、0.4、5。`p2`、`beta1` 为正，`beta2` 非负 |
| `network[].label`、`sn`、`tn` | 唯一短名称、起止节点非负整数编号。允许稀疏编号和并联边。正流沿起点指向终点 |
| `network[].L`、`Rp`、`Rd`、`h0`、`E`、`M` | 长度、近端和远端参考半径、壁厚（均为 m）、杨氏模量（Pa）、正整数单元数。参考半径在轴向线性插值 |
| `network[].wk3` | 只在非入口叶节点的上游血管上提供 `{Z, R, C}`。近端和远端电阻均为 Pa·s/m³，电容为 m³/Pa。三者均为正 |

入口在每个时间步终点按相位分段线性取值。初始层仍为规定的零流。若入口信号在第一个采样点有跳变，启动会有瞬态。求解器拒绝未知配置、断开的网络、未配负载的末端、非正面积和不可解的元件。这里没有心脏耦合、输运、黏弹性、外压波或局部损失模型。它与原有有限体积法分别配置。

## 局部方程

采用 [Kroon 等，2012，式（1）至（5）、附录 A 至 C](https://pmc.ncbi.nlm.nih.gov/articles/PMC3361674/)。令 $r_0$ 为某处参考半径，$A_0=\pi r_0^2$，$C_a=2\pi(1-\sigma^2)r_0^3/(hE)$。由 $A(p_0)=A_0$ 得到

$$
u(p)=(p-p_1)/p_2,\qquad C(p)=C_a\left[\beta_1+\frac{\beta_2}{1+u(p)^2}\right],
$$

$$
A(p)=A_0+C_a\left[\beta_1(p-p_0)+\beta_2p_2\{\arctan u(p)-\arctan u(p_0)\}\right].
$$

每个测点用参考面积计算 $\alpha=\sqrt{2 A_0\rho/(T\mu)}$，$\zeta=\max(0,1-\sqrt{2}/\alpha)^2$，$x=1-\zeta$。动量修正系数 $\delta=2(x+\zeta\log\zeta)/x^2$ 在 $\zeta=0$ 处取极限 2，在 $x<0.01$ 时用幂级数减少相消。壁面项为

$$
\frac{2\tau_w}{r}=-\frac{4\pi\mu q}{x A^2}+\frac{x}{2}\partial_z p.
$$

令 $D f=(3f^{n+1}-4f^n+f^{n-1})/(2\Delta t)$，单元长 $\ell$，$F=\delta q^2/A$。单元的端流量 $q_L,q_R$ 均以顺轴为正。沿单元积分采用梯形公式。压力梯度和动量通量梯度均取单元内端值差除以长度，未跨分叉做平均。完全隐式形式为

$$
0=q_R-q_L+\frac{\ell}{2}(DA_L+DA_R),
$$

$$
0=\left[1-\frac{x_L+x_R}{4}\right](p_R-p_L)
+\frac{\ell}{2}\sum_{j=L,R}\left(\frac{\rho}{A_j}Dq_j+\frac{4\pi\mu q_j}{x_j A_j^2}\right)
+\frac{\rho}{2}\left(\frac1{A_L}+\frac1{A_R}\right)(F_R-F_L).
$$

| `mass` | `momentum` | 每步处理 |
|---|---|---|
| `pressure` | `lagged` | 按论文式（12）使用 $C^n Dp$，惯性系数、剪切和对流取上一步。压力梯度本身隐式，剪切中的压力梯度滞后。每步组装一次 |
| `area` | `lagged` | 质量方程改用 $DA$，通过牛顿迭代求解。保留上述滞后动量项，便于单独比较容积误差 |
| `area` | `implicit` | 同时求解上面两个非线性方程。剪切项和对流项使用新时间层。该扩展保留了原模型的参考速度剖面 |

后两项属于项目扩展。空间积分和 BDF2 时间差分相同。滞后右端会影响整体时间精度。重复启动历史也会影响最初几个时间步的误差。没有针对冲击波或激波的熵条件。

每次组装消去两个局部流量。WK3 电容压力 $p_c$ 满足

$$
q_{\rm out}=(p-p_c)/Z=C_{\rm wk}Dp_c+(p_c-p_v)/R.
$$

先消去 $p_c$，在共享压力节点求解非对称稀疏方程，再回代端流量和 $p_c$。符号消元顺序按节点度数生成一次。内部编号与输入节点编号相互独立。压力以相对于上一时刻的增量求解，减少静压偏置带来的舍入误差。全隐式动量切线见 [KroonMomentum.hpp](../include/eoncardio1d/KroonMomentum.hpp)。超出 12 次迭代、出现无效主元或超出正面积分支时，求解器停止，保留上一步状态。当前实现没有自动缩步。

## 收敛和收支

每条血管的 $M+1$ 个测点都参与收敛判断，包括共享节点上的各支路流量。对相邻两圈的 $0,\ldots,N$ 样本逐点计算相对二范数，再分别取压力和流量的最大值。两者都低于阈值才收敛。参考和差值均为零时定义为零，只有参考为零时原始相对误差为无穷大。

若有严格对称的零流测点，可用 `flow_rms_floor` 指定一个**有单位**的尺度。比如 `1.e-11` 配合 `cycle_tolerance: 1.e-4`，该点相邻周期流量变化的 RMS 须小于 $10^{-15}$ m³/s。分母使用上圈 RMS 与下限的较大者。该选项不改变任何方程，也不截断流量。

- `cycles.csv` 给出每圈的原始 `p_rel_l2`、`q_rel_l2`，实际判停量 `p_stop`、`q_stop` 和各自最差测点。第一圈尚无对照，相关单元留空。`mass_max_m3_s` 对应所选离散质量方程，`momentum_max_Pa` 对应动量残差，`junction_max_m3_s` 和 `wk3_max_m3_s` 检查节点及出口。
- `stations.csv` 记录从零开始的测点编号、血管名和轴向距离。即使只写端点，也能定位最差测点。
- `waveforms.csv` 和 `capacitors.csv` 给出最后一圈含首尾相位的血管压力、流量、面积及 WK3 电容压力。压力单位 Pa，流量 m³/s，面积 m²。
- 单独核对 $V=\sum_e \ell_e(A_L+A_R)/2+\sum C_{\rm wk}p_c$。`inventory_max_m3_s` 为 $DV+\sum(p_c-p_v)/R-Q_{\rm in}$ 的最大绝对值。`inventory_integral_m3` 为该量乘步长后的有符号累加。BDF2 的端点历史项使其与简单的逐圈容积差有区别。压力线性化可以让离散残差很小，同时产生可测的实际容积误差。

CLI 先在输出目录暂存结果。运行失败或达到周期上限仍未收敛时，之前的 CSV 不会被失败结果覆盖。每个网络至多 20 万个单元，单周期缓存至多 2000 万条测点样本。

库接口在 [Kroon.hpp](../include/eoncardio1d/Kroon.hpp)。创建 `Network` 后传给 `advance` 的是本步终点的入口流量。`samples()` 和 `capacitors()` 返回内部数据的只读视图，若需历史记录请在下次成功步进前复制。
