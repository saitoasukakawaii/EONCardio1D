# 末梢血管网调节

调节默认关闭。打开后，一维血流、Windkessel 储能元件和树的卷积仍按每个时间步求解。每个末梢按心动周期汇总流量和压力，只有到达更新时刻、且半径变化超过阈值时才改变末梢负载。

## 先运行一个分叉算例

1. Windows 便携包中直接运行 `EONCardio1D-Regulation.exe`。源码版先编译两个程序并安装带 Tk 的 Python 3 和 PyYAML，再双击仓库根目录的 `EONCardio1D-Regulation.cmd`。也可以执行 `python scripts/regulation_panel.py`。通过「求解器目录」选择包含两个程序的构建目录。
2. 选择「分叉网络 · WK 与小血管树」。右上角按钮显示总开关状态。首次空参启动时总开关关闭，选择文件或预设时读取其中的 `enabled`。示例为便于查看变化，使用了较短的 24 s 时间常数。
3. 点击「运行算例」。10 拍内，节点 3 的三元件 Windkessel 在第 3、6、9 拍末更新，节点 4 的树在第 4、8 拍末更新。点选表中的节点查看实际采用的直流阻力。
4. 通过「节点设置」或双击表格行，单独停用某个末梢或覆盖参数。留空继承全局设置，间隔填 0 使用本节点时间常数重新计算。点击「恢复全局设置」后再点「应用」即可清除局部覆盖。
5. 再关掉总开关运行，可得到同一输入的固定负载对照。「打开结果」进入上次运行目录。每次运行均在 `runs/regulation/` 下建立独立子目录，保存 `case.yaml`、入口文件副本、`run.log` 和计算输出。点击「另存配置」可保存一个新文件，原始 YAML 保持不变。

![分叉算例的调节面板与小血管树阻力曲线](../validation/peripheral-regulation/panel.png)

## 选择时间尺度

`solver.Period` 给定心动周期 $T$，单位 s。`regulation.tau` 是有效半径的弛豫时间常数 $\tau$，单位也是 s。它独立于 Windkessel 的 $R_d C$。当目标值保持不变，经过一个 $\tau$ 后，慢变量完成约 63.2% 的变化。

自动模式采用

$$
N=\max\left(1,\left\lfloor \frac{\tau}{10T}\right\rfloor\right),
\qquad \Delta t_{\rm check}=NT.
$$

这是一条工程选取规则，意在一个时间常数内安排约 10 次阻抗检查。固定的正整数 `updateCycles` 可覆盖它。改变心率后，自动模式按新算例的 $T$ 重新计算。当前每次仿真取固定的 `solver.Period`，不会在线识别不规则心搏。

| 心动周期 | 时间常数 | 模式 | 检查间隔 | 首次检查 |
|---:|---:|:---|---:|---:|
| 0.8 s | 300 s | 自动 | 37 拍 | 29.6 s |
| 1.1 s | 300 s | 自动 | 27 拍 | 29.7 s |
| 0.8 s | 24 s | 自动 | 3 拍 | 2.4 s |
| 0.8 s | 24 s | 手动指定 4 | 4 拍 | 3.2 s |
| 0.8 s | 2 s | 自动 | 1 拍 | 0.8 s |

仿真至少需要覆盖首次检查后的一个时间步，才可能在血流波形中看到新阻抗的影响。例如默认参数下，心动周期 1.1 s 的 9 拍算例只会积累慢变量。要观察调节趋于稳定的过程，可先取数个 $\tau$ 的总时长并检查曲线。若关注快速过渡，减小 `updateCycles`，并与 `updateCycles: 1` 比较。[实算对照](../validation/peripheral-regulation/README.md)列出了一个 2250 拍的例子。

## 参数和单位

以下是启用调节并显式写出其余默认值的例子。缺少整个 `regulation` 块或省略总开关时保持关闭。

```yaml
regulation:
  enabled: true
  tau: 300.0
  updateCycles: 0
  gain: 0.2
  referenceFlow: 0.0
  pulsatility: true
  radiusTolerance: 1.0e-6
```

| 键 | 用途 |
|---|---|
| `enabled` | 总开关默认 `false`。总开关关闭时，任何局部开关都不能启动调节。 |
| `tau` | 正数，单位 s。较大的值使半径变化更慢。 |
| `updateCycles` | 0 自动，正整数指定相隔的完整心动周期数。超过 $\tau$ 的更新间隔会产生提示。 |
| `gain` | 半径相对变化的上限，范围 0 至 0.5。YAML 中的 0.2 对应面板上的 20%。 |
| `referenceFlow` | 非负，YAML 使用 m³/s，面板使用 mL/s。0 表示优先采用各床初始稳态流量的绝对值。没有有效稳态流量时，取首个有流量的完整周期的绝对流量均值，此前保持基线。 |
| `pulsatility` | 是否在剪切刺激中计入压力脉动。关闭此项仍保留平均流量反馈。 |
| `radiusTolerance` | 半径比的绝对变化阈值，范围 $[0,1)$。比较慢变量与上一次实际采用值，微小变化可以累积。取 0 时仍跳过完全不变的负载。 |

全局参数放在 YAML 顶层。普通一维算例的局部参数放在 `network` 对应出口血管上，与 `outletType` 同级。微循环驱动器的局部参数放在 `microcirculation.beds` 对应条目上，与 `type` 同级。例如 `regulation: {enabled: false}` 单独关闭一个出口，`regulation: {tau: 600, updateCycles: 0}` 令该出口自动采用更长的周期。

## 如何选择负载

普通一维主程序 `HREATS-TFBLAB` 保留既有 `outletType: wk3`、`resistance` 和可选 `st`。原有 `wk3` 只更新 `R2`，固定 `R1` 和 `Cc`。若算例包含原有 Windkessel 调参流程，反馈以调参后的值为基准。反射边界不参加调节。激波求解器在现有 `wk3`、`wk3_implicit`、`wk3_sdirk2` 接受时间步后更新，继续遵循原求解器对时间推进格式的限制。

普通一维出口还可以设置 `outletType: micro`，并把下面的单端负载写在独立的 `load` 中。血管自身的 `Rp` 和 `Rd` 仍然是几何半径，不会与负载电阻混淆。完整示例见 [mixed.yaml](../input/regulation/mixed.yaml)。

```yaml
outletType: micro
load: {type: RCR, Pa0: 10000, Pout: 8600, Rp: 1.4e8, Rd: 1.26e9, C: 1.6e-10}
regulation: {referenceFlow: 1.0e-6}
```

`eon-micro` 使用 `microcirculation.beds`，每个条目写明 `artery` 节点号。双端负载还要给出 `vein` 节点号及静脉端初压 `Pv0`，单端负载给定下游压力 `Pout`。两者都使用动脉端初压 `Pa0`。压力用 Pa，阻力用 Pa·s/m³，顺应性用 m³/Pa，惯性系数用 Pa·s²/m³，几何尺寸用 m。

| 负载类型 | 拓扑和调节范围 | 示例 |
|---|---|---|
| `R` | 单电阻 `R` 随半径变化 | [五种单端负载](../examples/regulatedOrders.yaml) |
| `RC` | `Rd` 与 `C` 并联，只调节 `Rd` | [五种单端负载](../examples/regulatedOrders.yaml) |
| `RCR` | `Rp` 串联并联支路 `C ∥ Rd`，只调节 `Rd` | [分叉网络](../input/regulation/mixed.yaml) |
| `RCRL` | `Rp` 串联 `C ∥ (Rd + I)`，只调节 `Rd`。此处四元件采用远端串联惯性这一拓扑 | [四元件](../examples/regulatedWK.yaml) |
| 单端 `multiWK` | 固定 `Rp`，多段 `C ∥ (R + I)` 串联，`I` 可省略。各段电阻按各自初值缩放 | [多支路](../examples/regulatedOrders.yaml) |
| 双端 `multiWK` | 固定两端近端电阻、总顺应性和纯交流支路。调节有直流压降的支路，至少需要一个有效远端直流模式 | [双端回路](../examples/regulatedPaired.yaml) |
| `singleTree` | 单端结构树。固定分叉拓扑、各段长度和叶端阻力，改变动脉半径并重新计算频率相关导纳 | [单端树](../examples/regulatedTree.yaml) |
| `pairedTree` | 动静脉双端树。只缩放动脉侧半径，重新计算完整双端导纳矩阵 | [双端回路](../examples/regulatedPaired.yaml) |

原生 C++ 树使用固定时间步。普通一维算例建议指定每拍 `solver.nsteps`，微循环驱动器指定 `microcirculation.dt` 和 `steps`。时间步仍须满足一维流动的 CFL 和各个负载的稳定性要求。兼容性边界 `outletType: st` 需要打开 `EON_LEGACY_SST` 并链接 Fortran 与 FFTW，它对原周期导纳作统一幅值缩放并保留 `pL`。要让调节改变频率响应的形状，请用原生 `singleTree` 或 `pairedTree`。

用 `scripts/fit_multiwk.py` 从树生成多支路负载时，顶层和节点的 `regulation` 设置会保留。拟合使用基线几何。调节后的多支路模型按远端电阻缩放，调节后的树会重建频率相关导纳，两者在基线以外的吻合程度需另行验证。

## 命令行和输出

源码版构建示例在仓库根目录运行。需要 C++20、CMake 和 yaml-cpp，可按[原生微循环构建说明](microcirculation.md)指定本地依赖。Windows 多配置构建的程序可能位于 `build/Release/`，便携包的命令行程序位于 `bin/`。

```sh
cmake -S . -B build -DEON_LEGACY_SST=OFF -DHREATS_BUILD_TESTS=ON
cmake --build build --config Release --target HREATS-TFBLAB eon-micro coupling-regulation-check
build/eon-micro examples/regulatedWK.yaml wk.csv --regulation on
build/eon-micro examples/regulatedWK.yaml fixed.csv --regulation off
build/eon-micro examples/regulatedLong.yaml long.csv --benchmark
cd input/regulation
../../build/HREATS-TFBLAB -i mixed.yaml --regulation on
```

普通一维程序从当前工作目录读取相对路径的入口文件。两个程序都接受 `--regulation on` 或 `--regulation off` 临时覆盖总开关，不会改写输入文件。手工对照时请为两次计算使用不同的输出路径，以免读到前次的记录。

* 普通一维程序将调节记录写入 `outputDir/regulation.csv`。`eon-micro` 输出 `wk.csv` 时对应的记录为 `wk.regulation.csv`。没有启用的末梢时不生成新记录。
* 每个启用的末梢每完整一拍写一行。`mean_abs_flow_m3_s`、`reference_flow_m3_s`、`rpsi_per_s`、`shear_ratio` 描述该拍输入。`target_radius_ratio`、`radius_ratio` 和 `applied_radius_ratio` 依次是目标、慢状态和准备给下一步采用的半径比。
* `updated` 和 `updates` 分别表示本拍实际更新标志和累计次数。`initial_resistance_Pa_s_m3` 与 `resistance_Pa_s_m3` 是初始和当前总直流阻力。树的完整动态特性还取决于频率，面板曲线只展示直流分量。
* `microcirculation.outputEvery` 是普通压力流量轨迹的输出步距，默认 1，始终写最后一步。减小写盘频率不影响求解、反馈或逐拍记录。长程示例每拍只保存一个普通采样点，查看拍内波形时应减小步距。
* 链接库调用方通过 `micro::Network::regulationStates()` 和 `resistance(state)` 读取刚提交的结果。`trial()` 只计算候选状态，`rollback()` 不改变控制器、储能状态和历史，`commit()` 确认后才发布变化。

## 反馈模型与近似

每个末梢有独立的慢状态 $a$ 和已用于流动求解的半径比 $a_h$，初始均为 1。以动脉端的流量和压力作输入。时间步跨越拍界时，按两侧时间长度分摊流量和压力积分。取 $Q_b=T^{-1}\int |Q(t)|\,dt$ 并近似计算 $x=\max(0,\dot P_{\max})/\overline P$。只使用同一拍内的压力差分，平均压力非正时取 $x=0$。压力脉动指标依赖压力零点和时间分辨率。

$$
z(x)=\frac{0.102}{1+237\exp(-1.179x)},\qquad
S=\frac{Q_b}{Q_{\rm ref}\,a_h^3}\frac{1+z(x)}{1+z(0)}.
$$

关闭压力脉动项时，将最后一个分式置为 1。每拍假设本拍的目标半径比保持常值，使用一阶弛豫方程的解析步进。

$$
a_* = 1+g\frac{S-1}{S+1},\qquad
a_{k+1}=a_k+(1-\exp(-T/\tau))(a_*-a_k).
$$

仅当周期数为 $N$ 的整数倍且 $|a_{k+1}-a_h|$ 大于阈值时，令 $a_h=a_{k+1}$，从下一个接受的时间步起应用。未到检查时间时保留已用负载。远端可调电阻用初始值乘 $a_h^{-4}$，不会逐次累乘。Windkessel 的电容压力、惯性流量和双端公共压力连续保留。

原生树采用分段固定几何的近似。更新时用新的树重新生成后向欧拉卷积权重，把已接受的压力偏差历史应用到新权重上。旧历史不清零。`compactHistory` 是树的可选布尔设置，默认在启用调节时打开。长于 4096 步时尝试逐级增大 FFT 网格，检查首项、尾部绝对和及直流导纳，不满足条件则退回全长权重。仅截短每步实际参与求和的滞后项，仍为全部压力历史预留内存。可显式设为 `false` 做全长对照，或在开关对照的两组中均设为 `true`。

## 文献依据和使用边界

* 王若帆，《微循环网络血管调控数学模型研究》，浙江大学博士学位论文，2019，第 5 章第 5.1 节，第 71 页。该章给出的约 30 分钟是特定模型趋于稳态所需的时间。这里将时间常数独立设为可调参数。
* Wang 等，[Modeling of pulsatile flow-dependent nitric oxide regulation in a realistic microvascular network](https://doi.org/10.1016/j.mvr.2017.05.001)，2017，式 (5)、(8)、(18)。采用固定长度下的半径四次方阻力关系、流量与半径三次方的剪切比例及压力脉动因子。
* Lanzarone 等，[Integrated Model of Endothelial NO Regulation and Systemic Circulation for the Comparison Between Pulsatile and Continuous Perfusion](https://doi.org/10.1109/TBME.2009.2014738)，2009，第 II-C 节及式 (19)。参考其对末梢阻力施加反馈的处理。

本实现是受上述工作启发的有界等效反馈。刺激的归一化方式、目标函数、默认 300 s 时间常数、20% 幅度和调度规则是可修改的建模选择。模型不计算绝对 NO 浓度、完整生化反应、长期结构重塑或各分支的局部独立调节。应用于具体器官或个体前需要校准参考流量、增益和时间常数。
