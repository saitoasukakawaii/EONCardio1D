# 一维血流的激波捕捉与稳态保持

[含摩擦网络、波前校时、网格收敛与全隐式端口](shock-verified.md)给出四阶段摩擦源积分、分叉测站、两种重标定方案和三端口全网加密算例。

[非均质高阶网络、多激波追踪、非对称三维标定与高阶全隐式耦合](shock-extended.md)给出 8 个算例、配置组合、收敛结果和适用范围。

[光滑区收敛、运动激波、三维分叉标定与全隐式耦合](shock-coupled.md)给出六个新增算例的配置、验证结果和适用范围。

## 快速运行

省略 `solver.scheme` 或设为 `legacy` 即保留原计算流程。下列算例从仓库根目录运行，彼此使用不同的输出目录。现有算例启用新方法时请先检查边界类型并把 `Ccfl` 调到 0.4。

```powershell
cmake -S . -B build-shock -DCMAKE_BUILD_TYPE=Release -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DEON_LEGACY_SST=OFF -DHREATS_BUILD_TESTS=ON -DUSE_ADIOS2=OFF -DUSE_TRANSPORT=OFF
cmake --build build-shock --config Release --parallel 4
ctest --test-dir build-shock -C Release -R shock --output-on-failure
$exe = "./build-shock/HREATS-TFBLAB.exe"
if (Test-Path ./build-shock/Release/HREATS-TFBLAB.exe) { $exe = "./build-shock/Release/HREATS-TFBLAB.exe" }
& $exe -i input/shock/A2.yaml
Import-Csv results-A2/shock_summary.csv
```

使用预编译 Windows 包时，解压并进入可执行文件所在目录，运行 `./HREATS-TFBLAB.exe -i input/shock/A2.yaml`。源码编译沿用主项目的 yaml-cpp 依赖，可用 `-DEONCARDIO1D_YAML_SOURCE_DIR=...` 指向本地源码。建议使用严格浮点构建，特别是排查非有限值时。

| 文件 | 试验目的 | 关注量 |
| --- | --- | --- |
| [A2](../input/shock/A2.yaml) | 均质动脉，初始面积比 10∶1 | 左侧膨胀扇穿过声速点，右行激波约 5.426 m/s，40 ms |
| [A2-muscl](../input/shock/A2-muscl.yaml) | 同一初值使用 MUSCL-LLF | 与分片常数 LLF 比较激波厚度和耗散 |
| [J2](../input/shock/J2.yaml) | 动脉，材料阶跃与双激波 | 7 ms 时两道波的位置，界面两侧的流量和总压 |
| [J3](../input/shock/J3.yaml) | 静脉，外压和刚度同时突变 | 25 ms 时左行激波，比较前 0.20 m，右侧延长 0.10 m 避免边界干扰 |
| [J3-hybrid](../input/shock/J3-hybrid.yaml) | 该静脉算例使用 Godunov、混合 WENO5 与 ADER3 | 将 `shockSpace` 改为 `weno5` 可单独比较限幅效果 |
| [T1](../input/shock/T1.yaml) | 沿用项目 test1 的四位小数面积比 | 两侧初压略有差异，4 ms 时有微弱流量 |
| [WB](../input/shock/WB.yaml) | 与 T1 相同材料，两侧均精确初始化为 10665.76 Pa | 0.1 s 时静止，单独检验伪波 |
| [moving](../input/shock/moving.yaml) | 无摩擦锥管，外压及刚度跳变 | 保持 Q = 2×10⁻⁵ m³/s、总压 11000 Pa |
| [bifurcation](../input/shock/bifurcation.yaml) | 一进两出，对称分叉配两个 WK3 | 两支流量对称，检查节点和电容体积平衡 |

## 选择算法

涉及含摩擦稳态、跨临界分流、全离散熵限制或刚性 WK3 时，参见[进阶方法和四个独立算例](shock-advanced.md)。

- **P0**　`godunov_piecewise`。在均匀材料上解非线性黎曼问题。压缩支用 Rankine–Hugoniot 条件，膨胀支积分特征关系，在 x/t = 0 处取通量。遇到声速点落在扇内的算例，采样扇内状态。在亚临界材料间断上联立两侧波曲线，匹配流量及总压，通过两个动量通量计入材料源项。可设 `materialInterface: lossless_subcritical` 严格限定这个分支。缺省时，超临界来流的材料界面可使用双支路节点黎曼解。
- **P1**　`ghr_hll` 用广义静水平衡重构。将两侧状态按相同的流量和总压延拓到公共材料，求 HLL 通量，再分别补回两侧稳态通量差。适用于无摩擦静止和非零恒流平衡。`dot` 在相同的两段稳态路径之间，以三点 Gauss 求积计算公共材料上的 Osher 耗散。两种算法均显式区分亚临界和超临界分支。若两侧临界类型不同则调用节点解。分叉和汇合复用仓库已有的 JRS，每个时间步计算两次，再累计边界交换量。
- **P2**　`shockSpace: weno5` 在局部特征空间上做五点 WENO-Z 重构，搭配 `shockTime: ader3` 时使用通量 Jacobian 与 Hessian 构造三阶局部时间预测，两点 Gauss 积分时间通量。材料跳变处、端点和模板不足处局部降阶。摩擦以固定面积的指数解做对称分裂，含摩擦时受分裂阶数限制。五阶指空间重构，整网及间断处没有五阶精度保证。
- **P2 保正选项**　`entropy_llf` 使用分片常数和 SSPRK2，仅支持单支管内材料恒定。逐面增大局部 LF 波速，直到中间态面积为正且满足两状态机械能不等式。在相邻波速之和乘以 Δt/Δx 不超过 1 时，内部前向 Euler 步是这些状态的凸组合。边界受外加能量和节点条件影响，未证明任意管网的全局离散熵不等式。保正耗散会展开波前。

### 两个可选扩展

1. **减小静脉激波过冲**。设 `shockSpace: hybrid_weno5`。在同材料的五点模板上，若任一对相邻单元满足 u左 − u右 > 0.05 (c左 + c右)/2，则该单元两侧改用特征 minmod 斜率，二阶空间导数置零。其余完整模板沿用 WENO-Z，时间推进仍由 `shockTime` 选择。5% 是可复现实验的经验阈值，强压缩的光滑波也可能触发。该切换无需改变时间步或相邻单元的通量守恒方式。首末端和材料跳变处的原有降阶规则仍适用。
2. **减小均质管 LLF 的黏性耗散**。设 `scheme: muscl_llf`，默认使用特征限幅和 SSPRK2。保留 LLF 在左右重构状态上的中间态检查、界面 CFL 及阶段面积检查。高阶重构后，分片常数 LLF 的单元平均凸组合证明不再直接适用。若需要该离散熵保证，保留 `entropy_llf`。

### 输入约定

```yaml
solver:
  scheme: godunov_piecewise
  shockSpace: characteristic
  shockTime: ssprk2
  Ccfl: 0.4
  Period: 0.007
  cycles: 1
```

- 空间可选 `constant`、`characteristic`、`weno5`、`hybrid_weno5`。默认用特征斜率限制和 SSPRK2。ADER3 需要任一种 WENO5 且 M ≥ 5。每个阶段重新检查界面波速和面积。自适应步受 `0 < Ccfl ≤ 0.5` 限制，默认 0.45。试算失败时丢弃该步，缩短步长重试。CLI 持续遇到不可接受状态时允许整步退至分片常数与 SSPRK2。固定 `dt` 或 `nsteps` 违反稳定限制时直接报错。
- 每支管按原有几何和材料键初始化。任选 `shockInitial` 一组状态或 `shockRegions` 多组分区。后者的 `from` 从 0 开始，按单元号严格递增，分区持续到下一个索引。每段可单独覆盖 `A0`、`beta`、`Pext`。静脉的分区 `beta` 表示 K。压力基准含 `Pd`，复现绝对压算例宜设 `Pd: 0`。
- 面积初值从 `A`、`ratio`（A/A0）、`Pinit`、`headPa` 中选一个。流动初值用 `u` 或 `Q`，总压 `headPa = P + ρu²/2` 搭配 `Q`，可用 `supercritical: true` 选超临界根。均使用 SI 单位。原 `testCase: test1` 要求单管 L = 0.2、偶数网格，两端取初始状态。J2、J3 通过显式分区实现。
- 两端可用 `fixed`、`transmissive`（默认）、`wall`、`P`、`Q`。入口给 `inlet file` 或 `inletValue`，出口给 `outletValue`。流量按管轴正向。出口另支持 `reflection` 与 `RT`、`wk3` 与固定正值 `R1, R2, Cc`。WK3 的 `Pout` 缺省为零，电容初压 `PcInit` 缺省为初始管压减 R1 Q。动态 WK3 使用 SSPRK2。特征端口需要亚临界状态。
- CLI 的 DOT + SSPRK2 可加 `solver.shockTracer: true`。设置分区浓度 `phi`、入口 `inletPhi` 和出口回流 `backflowPhi`。标量按水动力质量通量一阶迎风输运 Aφ，在节点完全混合。未包含扩散与反应。
- `CoupledNetwork` 的外部端口可调用同步试算、回滚、提交、检查点与克隆。固定波形子步沿用中点命令。此路径不支持局部异步步长、单元残差/JVP 或示踪剂。新算法要求文本输出和 `USE_TRANSPORT=OFF`，暂不支持袖带、活动外压、黏弹壁、瓣膜、专用狭窄元件或 WK 自动调参。真空扇、不可行稳态延拓以及无可接受根的共振状态会报错。

## 输出与核验

[可复现的算例、误差表和波前对照图](../validation/shock/README.md)记录了验证方法与适用范围。

`shock_cells.csv` 存最后时刻的高精度单元值，列为管号、单元号、中心坐标、A、Q、P、c，选用示踪剂时另含 φ。常规时序仍用项目的文本输出。`shock_summary.csv` 给出步数、拒步数、整步降阶数、最小面积、初末体积、净外流体积和逐步最大绝对收支残差。体积残差为 |V(t) − V(0) + ∫Qout dt|，单位 m³。WK3 电容体积单独核算。节点流量不平衡量单位 m³/s。

```powershell
# 上面的 $exe 指向已编译的程序。完整基准需要 NumPy、SciPy、pandas、PyYAML
python tests/shock_cli.py $exe
python tests/shock_benchmark.py $exe bench --full
# 加入混合 WENO5 两种时间推进及 MUSCL-LLF，合计 219 组
python tests/shock_benchmark.py $exe extended --full --extended
```

完整基准比较 9 种初值和 100、200、400 三种网格。五种组合全测，一阶熵稳定组合只测五个均匀材料算例，共 150 次。参考脚本单独用 SciPy 求解波曲线和跳跃条件，按自相似解计算单元平均值。面积相对 L1 误差为 Σ|A数值 − A参考| / Σ|A参考|。以下数值来自 Windows x64、严格浮点、CFL 0.4、比较区间 200 格的运行，单位为百分比。

| 算例 | Godunov 特征限幅 | GHR-HLL | DOT | Godunov WENO5 + SSPRK2 | Godunov WENO5 + ADER3 | 熵稳定 LLF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A2 | 0.31816 | 0.32771 | 0.28663 | 0.26251 | 0.23025 | 2.69821 |
| J2 | 0.04805 | 0.05020 | 0.05013 | 0.02858 | 0.02519 | 不适用 |
| J3 | 0.05389 | 0.06927 | 0.06627 | 0.07329 | 0.06068 | 不适用 |
| V6 | 0.09917 | 0.10597 | 0.09932 | 0.08836 | 0.07765 | 1.28383 |
| EXT，面积比 100∶1 | 0.27913 | 0.35776 | 0.27415 | 0.28195 | 0.26115 | 2.19533 |

- A2 的 WENO5 + ADER3 右激波半高位置误差约 0.0803 格。J3 在这组网格上用 Godunov 特征限幅更准确，WENO5 + ADER3 的左激波局部过冲约为跳幅的 1.15%。建议同时查看 `*_overshoot`、`*_position_err_cells` 和面积误差。
- 150 次运行最小面积 10⁻⁵ m²，最大相对体积残差 8.64×10⁻¹⁵ 以内，无整步降阶。自适应重试次数可查 `*_runs.csv`。无摩擦变截面恒流测试中，GHR-HLL 的最大流量偏差为 2.62×10⁻¹⁶ m³/s 以内，总压偏差低于 5×10⁻⁹ Pa。
- 原项目的小振幅静脉波试验，200 格下原算法峰值到达时间较线性估计提前 2.295 ms，超出 2 ms 阈值。三种特征限幅算法在 CFL 0.4 时滞后 1.086 ms。一阶 LLF 将 0.030 Pa 峰值耗散至 0.02808 Pa，超出峰值容差。小振幅波形分析建议用特征限幅或 WENO5。
- 独立 C++ 检查覆盖 6000 对随机动静脉状态的 LLF 中间态面积和能量、声速点采样、材料界面、拒步回滚、提交及克隆。CLI 检查含 2V8 和 3V3 短时间节点分支、双 WK3、示踪剂及破波前光滑解。另有[跨临界激波穿过分叉](../input/shock/crossing.yaml)的三档网格验证。

## 方法依据

1. Spilimbergo 等，[材料间断的波曲线、输运和算例](https://doi.org/10.4208/cicp.OA-2020-0132)，以及[动静脉模型测试](https://doi.org/10.1016/j.compfluid.2023.106165)。A1、A2 和 V6 比较水动力子系统。
2. Pimentel-García 等，[广义静水平衡重构](https://doi.org/10.1016/j.jcp.2022.111869)，尤其是[论文第 3.2 节](https://iris.unitn.it/bitstream/11572/378177/1/1-s2.0-S0021999122009329-main.pdf#page=11)。这里的 DOT 选用公共材料段加两条稳态延拓路径。
3. [跨临界节点黎曼问题](https://doi.org/10.3390/sym13091658)，[本仓库的 JRS 说明](junction-riemann.md)。
4. [一维血流 ADER](https://doi.org/10.1016/j.compfluid.2022.105685)与[能量稳定及保正方法](https://doi.org/10.1016/j.jcp.2026.114974)作为方法选型参考。本实现采用局部 Taylor 预测和 LLF 中间态检验，未逐式复现这两篇论文。
