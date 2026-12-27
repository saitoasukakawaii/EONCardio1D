# 三元 Windkessel 标定与独立复验

标定使用 SI 单位，`Pd`、`Ps` 是所选端面的目标舒张压和收缩压。程序实际比较舒张压与脉压 $P_s-P_d$。例如，单独检查收缩压的相对误差不能代替脉压检查。

[使用现有三组输入和 Xiao20 的验证](../validation/literature/windkessel.md)涵盖提前收敛的反例、长程复跑、参数与分流误差。[Xiao20 的波形比较](../validation/literature/xiao.md)单独检查了表格负载和重新标定负载。

## 运行

保留原有配置时，程序继续使用 [Xiao 等（2014）第 2.5 节](https://bloodflow.engin.umich.edu/wp-content/uploads/sites/165/2014/08/cnm_2598_Rev.pdf#page=6)的参数更新和相邻周期检查。仅加 `reportLoads: true` 可记录出口负载，不改变停止条件。

下面是 ADAN17 的可选设置，保留原文件的其余参数和网络。`flowPercent` 为小数，八个末端分量合计为 1。

```yaml
tuneWindKessel:
  Pd: 10922.4084845886
  Ps: 16020.1032714251
  Pm: 13869.7751282215
  deltaT: 0.286625
  warmStart: inlet_shift
  update: broyden
  splitTol: 0.001
  maxCycles: 60
```

单入口、单出口的主动脉或颈动脉示例省略 `splitTol`。多个入口、非流量入口、不同的下游压力、非 WK3 末端以及输运、动态加压、特殊 `testCase` 等配置不适用。主动脉示例在 `input/uta_compare/uta.yaml`，测点是远端。多出口标定应先确定目标压力的测点和压力参考。

| `tuneWindKessel` 下的选项 | 含义 |
|---|---|
| `warmStart` | `carry` 为默认，首轮从配置的物理初态开始，后续沿用热状态。`inlet_periodic` 只在首轮用入口流量估算各末端初压。`inlet_shift` 还在参数变化时叠加新旧估计的差值。 |
| `update` | 默认 `xiao` 保留式（22）、（23）。`broyden` 采用带步幅限制的二维拟牛顿更新。 |
| `reportLoads` | 默认关闭。启用后在工作目录发布 `tuneWK_loads.csv`。开启新的热启动、Broyden、负载判据或分流校正时自动记录。 |
| `loadTol` | 可选正值。每组参数都要求各出口的周期残差低于此阈值。 |
| `finalLoadTol` | 可选正值。只在首次进入目标窗口后和独立冷启动时检查。使用上面任一新算法、`loadTol` 或 `splitTol` 时，默认取 `0.1 × periodicTol` 和 `0.01 × tolerance` 的较小值。有分流目标时还取与 `0.1 × splitTol` 的最小值。同时配置两个负载阈值时，最终需同时通过。 |
| `coldMinCycles` | 冷启动下限，默认取 `solver.cycles` 和 `minCycles` 的较大值。允许增加到 `maxCycles`。 |
| `splitTol` | 多出口可选，取值在 0 和 1 之间。所有出口实际分流相对目标的误差都须更小。`0.001` 表示相对误差 0.1%。 |
| `splitRelaxation` | 分流校正指数，默认 1。允许 $(0,1]$，需同时给出 `splitTol`。 |

`minCycles`、`maxCycles` 约束每次完整压力评估，`maxIter` 限制评估次数，调整分流后的重新评估也计入。若最大周期数不足、达不到目标或冷启动未通过，程序返回失败并保留原文件。`tuneWK.log` 与 `tuneWK_validation.log` 保留原来的制表符列。旧的可选输出不会被未启用该选项的运行清理，请在不同工作目录比较多组实验。

## 为什么还要看电容压力

按 [Pfaller 等式（22）、（23）](https://arxiv.org/pdf/2102.00107#page=6)，单个 RCR 在给定周期流量下，未消退的周期平均压力偏差与相邻周期变化之比为 $1/(\exp(T/\tau)-1)$，其中 $\tau=R_2 C$。时间常数较长时，单看两次压力的差可能过早停止。

取 $z=P_c-P_\mathrm{out}$，在每次**实际接受**的步长 $h$ 上，记录末端通量 $q$。显式欧拉的 $g=h/\tau$，指数积分的 $g=1-\exp(-h/\tau)$。两者都有

$$
z_{k+1}=(1-g_k)z_k+g_kR_2 q_k,\qquad
z_\mathrm{end}=a z_\mathrm{start}+b.
$$

程序累计 $1-a$ 和 $b$，保留最后一个缩短的 CFL 步。如果重复这段已接受的流量，电容周期定点是 $P_c^*=P_\mathrm{out}+b/(1-a)$。平均端面压力的两种表示由容积收支给出

$$
\bar P^*=P_\mathrm{out}+(R_1+R_2)\bar Q,\qquad
\bar P=\bar P^*-(\tau/T)(P_{c,\mathrm{end}}-P_{c,\mathrm{start}}).
$$

显式欧拉使用步初电容压力，指数积分使用步平均压力。每个出口的残差取 $|\Delta P_c|$、$|P_c^*-P_{c,\mathrm{end}}|$ 和 $|\bar P^*-\bar P|$ 的最大值，除以目标舒张压。网络反馈可改变下一周期的流量，这个残差只度量已记录流量的影响。程序还检查相邻周期压力极值，并从序列化参数重建独立网络。候选进入目标窗口后，即使下一周期又离开，也完成已触发的严格检查，再决定是否继续更新。

入口初压估算用 $q_j=f_j q_\mathrm{in}$。每段入口数据按线性函数解析积分，缺少周期终点时按最后一点到首点的线性段闭合。这个近似只改变热启动时的电容压力，不重置血管面积、流量或入口相位。启用该选项会在首次热评估覆盖 `PcInit`，冷启动仍读取原配置，导出的 YAML 也保留原始初值。

## 参数更新和分流

式（13）至（21）确定初始总阻力 $R_T$、总顺应性 $C_T$ 和末端参数。对变径段，程序在物理长度上梯形积分 $A_d/(\rho c_d^2)$ 得管道顺应性 $C_\mathrm{vessels}$。定义 $C_p=C_T-C_\mathrm{vessels}$，当前并联电导占比为 $w_j$，初值是归一化后的目标分流 $f_j$。每次更新保持

$$
R_{1j}=\rho c_{dj}/A_{dj},\quad
R_{2j}=R_T/w_j-R_{1j},\quad C_j=C_p R_T/R_{2j}.
$$

`broyden` 将两个未知量取为 $R_T-\max_j(w_j R_{1j})$ 和 $C_p$ 的对数相对变化，残差为有符号的相对舒张压和脉压误差。初始对角灵敏度由 Xiao 式（22）、（23）线性化得到。设 $s$ 为对数增量，$y$ 为残差变化，按 [Broyden（1965）式（4.3）](https://doi.org/10.1090/S0025-5718-1965-0198670-6) 更新

$$
B_{k+1}=B_k+\frac{(y-B_k s)s^\mathsf{T}}{s^\mathsf{T}s}.
$$

两个正值每次最多增为 1.5 倍或减至 2/3。增量过小、残差范数增长超过 50%、矩阵接近奇异或分流权重改变时，重建初始灵敏度。步幅和重置条件是项目中的数值保护。不同方法都以实算压力验收，提前通过阈值有时会留下更大的目标误差。

[Li 与 Mao 第 2 节](https://arxiv.org/pdf/2207.05867#page=5)讨论了几何压降对末端分流的影响。这里利用本网络已经求出的各出口流量作反馈。按每步接受的入口和末端通量积分，得到 $\hat f_j=\bar Q_j/\bar Q_\mathrm{in}$。回流带负号。若所有压力条件已满足，而 $\max_j|\hat f_j/f_j-1|$ 尚未低于 `splitTol`，保持 $R_T,C_T$ 不变，执行本项目的归一化校正

$$
w'_j=\frac{w_j(f_j/\hat f_j)^\omega}{\sum_i w_i(f_i/\hat f_i)^\omega}.
$$

校正要求各周期平均流量为正。若某支更新会令 $R_2$ 非正，先将 $\omega$ 减半再试。更新后重新求解压力，并在独立的冷启动中检查实际分流。输入分流、有效电导权重和实算分流是三个不同量，单纯改善分流也不能保证局部压力或波形更接近文献。

## 读出和复跑

`tuneWK_loads.csv` 中 `stage` 为 `warm` 或 `cold`，`iter` 与 `vessel` 从 0 开始，`cycle` 从 1 开始。`fraction` 是有效电导权重。`Pc_periodic`、`Pmean_periodic` 假设重复本周期流量。`replay_error` 是由周期映射计算的终压减去实算终压，单位 Pa。启用分流校正还会写出 `requested_fraction`、`Qmean_in`、`measured_fraction` 和 `split_error`。

正算时设置 `solver.cycle_diagnostics: true`，每个完整周期、每条血管在 `outputDir/cycle_diagnostics.csv` 中记录一行。`Pmin_in`、`Pmax_in`、`Pmean_in`、`Qmean_in` 和对应的 `out` 列取自端面。平均值按时间步加权，所有步均计入，与普通采样间隔、`outputCycles` 和 `write_results` 无关。`V_start` 和 `V_end` 为单元面积乘长度的总和。`volume_residual` 为终末容积减去初始容积，再减去净流入体积，单位 m³。非 WK3 段的 `Pc_start`、`Pc_end` 留空。调参进程内的正算从热状态开始，需另起进程读取 `*_new.yaml` 才是独立复跑。

普通文本输出支持 `write_results: [Pface, Qface, Aface]`。每次采样保留左右两个端面，使用已有的时间、轴向坐标、数值三列，不受 `outputIndex` 影响。时戳仍为步末。端面是当前步所用的边界状态，采用 `inlet_sampling: mean` 时流量是这一步的均值。`Pface` 和周期统计沿用标定的弹性管律压力定义，包含邻近单元的外压，不含单元黏性应力。若要研究相位或小流量，建议用 `solver.output_precision: roundtrip`。

适用范围为常规 `legacy` 求解路径的默认 `testCase`。所有数值对照用于软件验证，不能据此推断真实患者的末端参数。
