# 用 eon-budget 逐步核算动量和机械能

`eon-budget` 直接调用原生 `VesselPlan`，在每个成功的时间步后读取端面通量状态和单元平均值。它每个周期写一次结果，不必把每个时间步的场写到磁盘。适合回答支路的平均压差能否由加速和黏性阻力解释、狭窄的做功如何分配、加密网格后残差是否减小。

## 运行现有的颈动脉狭窄算例

在 EONCardio1D 根目录执行以下命令。沿用项目已配置的构建目录时，将 `build` 换为该目录。

```sh
cmake -S . -B build -DUSE_TRANSPORT=OFF -DUSE_ADIOS2=OFF
cmake --build build --target eon-budget
exe="$PWD/build/eon-budget"
out="$PWD/build/cca-budget"
(cd input/validation/stenosis && OMP_NUM_THREADS=1 "$exe" stenosis.yaml "$out")
```

使用一个尚不存在的输出目录。入口文件按**当前工作目录**解析。工具忽略 `outputDir` 和波形写出频率，始终核算所有步。中途失败时不发布 CSV。目标目录可能已经建好但仍为空。

| 文件 | 每周期的内容 |
| --- | --- |
| `cycle_diagnostics.csv` | 与主程序 `solver.cycle_diagnostics: true` 共用的原始记录。用相同构建、线程数、输入和步长重跑时，先比较此文件。 |
| `vessels.csv` | 每条血管的总压差、惯性、阻力、两种动量残差、边界功、起止机械能和耗散。`vessel` 是从 0 开始的 YAML 顺序。 |
| `stenoses.csv` | 每个狭窄的压损、做功和分项。`node` 是 YAML 中从 1 开始的节点号。没有狭窄时只有表头。 |
| `network.csv` | 全部外边界的功、普通节点和狭窄处的能流差、储能及耗散。另有最大流量跳跃和无损节点总压极差。 |

支持普通 `legacy` 动脉求解、固定或自适应步长、文件给定的 `Q`、`P`、`A` 或 `u` 入口、`wk3`、`resistance` 和 `reflection` 出口。入口时间从 0 开始并严格递增，单点文件表示常值。暂限弹性管壁、静态外压、单位动量修正系数、准稳态壁面摩擦、特征线节点和可选狭窄。心脏、外部耦合、JRS、时变袖带、参数标定和黏弹性等机制需另列做功或储能项，程序会拒绝这些配置。核算区域止于 1D 端面，末端电容能量在区域之外。

## 两个独立的积分

令 $u=Q/A$、$H=p+\rho u^2/2$、$K=-\rho C_f=2\pi(\gamma+2)\mu$。`head` 以 Pa 表示。所有流量带方向，父管末端和子管起点使用相同的轴向约定。连续方程给出

$$
\partial_t A+\partial_x Q=0,\qquad
\rho\partial_t u+\partial_x H=-K Q/A^2 .
$$

在步长 $\Delta t_n$ 内，取端面求解器已接受的 $H_\mathrm{in},H_\mathrm{out}$。沿轴向用单元中心做中点积分。记 $I=\rho\int u\,dx$、$D=K\int Q/A^2\,dx$，则

$$
r_n=\Delta t_n(H_\mathrm{in}-H_\mathrm{out})
 - (I_n-I_{n-1}) - \frac{\Delta t_n}{2}(D_n+D_{n-1}).
$$

`momentum_residual_Pa` 为 $\sum r_n/T$，`momentum_L1_Pa` 为 $\sum |r_n|/T$，其中 $T=\sum\Delta t_n$。第一项可因脉动而相互抵消，第二项检查这种抵消有多大。逆流时 $D$ 可为负值。两项都不需要除以可能接近零的平均流量。

机械能取 [Formaggia、Lamponi 和 Quarteroni，式 29–32](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Formaggia%20et%20al%20%282002%29%201d%20model.pdf#page=10) 的能流形式，乘以密度并对本项目的管壁定律积分。令 $s=\sqrt{A/A_0}$，则

$$
E=\int\left[\frac{\rho Q^2}{2A}+
(P_d+P_\mathrm{ext})(A-A_0)+
\frac{\beta A_0}{3}(s-1)^2(2s+1)\right]dx .
$$

管壁项对面积的导数恰为 $p$。参考面积和刚度可随位置变化，在时间上保持不变。线性压力项与通量的压力基准一致，$E$ 的零点随参考压力而变。`friction_J` 采用非负功率 $K\int u^2dx$ 的时间梯形积分。`energy_residual_J` 为端面净输入功 $\sum \Delta t_n(Q_\mathrm{in}H_\mathrm{in}-Q_\mathrm{out}H_\mathrm{out})$ 减去 $\Delta E$ 和摩擦耗散。它和速度方程的残差都是连续方程的收支检查。有限体积通量、限制器和求积误差均会影响它们，应用网格与时间加密检查收敛。

## 狭窄与普通节点

[Liang 等的狭窄压降模型](https://doi.org/10.1186/1475-925X-10-84)和 [Fossan 等式 2.4](https://doi.org/10.1098/rsif.2018.0546) 对应的几何系数见 [StenosisGeometry.hpp](../include/eoncardio1d/StenosisGeometry.hpp)。`stenosis rate` 是面积缩小比例。直径减半填 `0.75`。保留 `Ls` 并设置 `stenosis_inertia: false` 可关闭惯性项，同时维持黏性损失中的长度。默认保留惯性。

$$
\Delta H=k_1 Q_n+k_2 Q_n|Q_n|+k_3(Q_n-Q_{n-1})/\Delta t_n .
$$

取父管末端流量 $Q_n$。乘以 $\Delta t_n Q_n$ 后，前两项分别是非负的黏性功和分离损失。惯性功精确分成两部分

$$
\frac{k_3}{2}(Q_n^2-Q_{n-1}^2)+
\frac{k_3}{2}(Q_n-Q_{n-1})^2 .
$$

前者跨周期保留历史，可正可负。后者是后向欧拉带来的耗散，仅在 `backward_euler_J` 中计入。`max_drop_Pa` 是压降绝对值的峰值，`max_error_Pa` 检查实际总压差与模型压降之差。普通节点将所有父管的 $QH$ 减去所有子管的 $QH$，其中零损失节点的剩余量列入 `junctions_J`。全网残差由外部净输入功扣除全部储能变化、摩擦、分离和后向欧拉项得到，能发现节点通量未能抵消的情况。

## 已核对的行为

- 上述颈动脉例第 4 周期共 22,000 步。狭窄做功约 0.0656344 J，其中黏性功 0.0117090 J、分离损失 0.0539254 J、惯性储能变化 $2.46\times10^{-9}$ J、后向欧拉耗散 $4.66\times10^{-9}$ J。狭窄代数残差绝对值约 $1.75\times10^{-14}$ J，全网连续能量残差约 $1.49\times10^{-7}$ J。
- `RT=0` 使用零跨壁压的特征量参考。若要在非零跨壁压下检查静止状态，可用 `RT=1` 封闭出口，或用 `Pout=Pinit` 的电阻出口并给零流量入口。将其误设为零入射波会使初始储能释放。
- [独立测试](../tests/arterial_budget.py)以逐步输出重算所有积分，覆盖反向流、分叉和合流、三种时间网格、四种入口、封闭末端和加密趋势。在启用了测试的构建目录中执行 `ctest --test-dir build -R '^arterial-budget$' --output-on-failure`。
