# EONCardio1D（原 HEART-TFBLAB 1D 血流动力学求解程序）

[CUDA 双精度计算](docs/cuda.md)支持在 NVIDIA GPU 上推进 `legacy` 有限体积求解器。构建时开启 `-DEONCARDIO1D_ENABLE_CUDA=ON`，运行时用 `--backend cuda` 或 `solver.backend: cuda` 选择。默认仍用 CPU。

[55 支血管与 0D 心脏算例](input/jcjWK55heart/jcjWK55.yaml)可在 GPU 上连续完成心脏积分、分叉、WK3 出口、血管推进和时间步选择。日志中的 `CUDA heart path: resident` 表示已启用这条路径。在项目根目录运行下列命令可对比原始十周期输入和 8 线程 CPU。程序会分别启动两种后端，核对输出并记录完整耗时。

```sh
python scripts/benchmark_cuda.py build/gpu/HREATS-TFBLAB.exe --cases heart55 --threads 8 --repeat 3 --heart-protocol original --require-resident --output build/heart55.json
```

[CUDA 说明](docs/cuda.md)中还包括构建命令、逐步精度检查、[65,536 单元脉冲算例](examples/cuda/pulse.yaml)和其他网络的适用范围。

[局部自适应熵检查、变速激波、匹配 Re 的三维网格验证与四阶闭环](docs/shock-adaptive.md)新增 8 个可选算例。可从[含摩擦混合波](input/shock/adaptive-tree.yaml)、[分叉反射](input/shock/reflect-tree.yaml)、[高 Re 局部损失](input/shock/high-re-fit.yaml)或[含瓣膜切换的八腔树](input/shock/gauss-tree.yaml)开始。[实测图](validation/shock/adaptive.png)区分相容初值和四瓣膜压力波的收敛结果。

[含摩擦高阶熵检查、波前校时、分叉网格验证与全隐式高阶端口](docs/shock-verified.md)提供 8 个可选算例。可从[三端口八腔网络](input/shock/port-tree.yaml)、[合并与透射](input/shock/fitted-front.yaml)开始。[实测图](validation/shock/verified.png)及[网格逐支判定表](validation/shock/cfd/grid_gci.csv)列出收敛范围与尚未通过的工况。

[非均质网络高阶熵限制、多激波合并与跨分叉传播、非对称三维标定和高阶空间全隐式闭环](docs/shock-extended.md)新增 8 个可选算例。可直接运行[双激波追及与透射](input/shock/merge-split.yaml)或[高阶闭环](input/shock/fv4-cycle.yaml)，查看[验证图](validation/shock/extended.png)和[三维数据及重算程序](validation/shock/cfd)。

[光滑区高阶熵限制、运动激波、三维分叉标定和全隐式闭环](docs/shock-coupled.md)新增 6 个可选算例。可直接运行[完整心动周期](input/shock/implicit-cycle.yaml)或[单步多次瓣膜切换](input/shock/multi-switch.yaml)，查看[验证图与逐项结果](validation/shock/README.md)和[三维 CFD 数据及重算程序](validation/shock/cfd)。

[激波局部限幅、单元内临界点与驻波、动态分叉损失、瓣膜事件定位](docs/shock-refined.md)提供 7 个可选算例。可从[四心腔三端口联合算例](input/shock/flow-tree.yaml)开始，查看[验证图和复现步骤](validation/shock/README.md)。

[逐单元熵限制与保正、临界截面和驻波自动定位、分叉几何损失、四心腔闭环耦合](docs/shock-local.md)提供 7 个可选算例。可直接运行[三端口闭环](input/shock/closed-tree.yaml)，查看 [J3 过冲、驻波位置、局部耗散和心腔压力](validation/shock/README.md)。

[非均质网络、含摩擦跨临界稳态、有损分叉和二阶隐式 WK3](docs/shock-network.md)包含 7 个新增算例。可直接运行[非均质网络与双出口](input/shock/network-sdirk.yaml)，并查看[验证数据与收敛图](validation/shock/README.md)。

[激波捕捉与材料间断](docs/shock-schemes.md)提供可选的 Godunov、GHR-HLL、DOT 和熵稳定局部 Lax–Friedrichs 通量，配有动静脉算例、分叉与 WK3 验证。省略 `solver.scheme` 继续使用原算法。

[高阶熵限制、摩擦平衡、跨临界分流和隐式 WK3](docs/shock-advanced.md)给出四种可选扩展的输入、守恒条件与适用范围。[验证记录](validation/shock/README.md)包括波前位置、网格收敛和刚性负载能量收支。

[上臂与腕部袖带加压](docs/cuff.md)支持局部外压、连续充放气、共享气囊及受压段血量守恒检查。可用[分叉对照算例](docs/cuff.md#追踪袖带扰动到下游分叉)追踪上下游响应。参见[节点黎曼求解与 0D–1D 闭环](docs/junction-riemann.md)。

新增独立 C++ 链接库 `EON::Cardio1D` 和外部压力/流量端口；原命令行 `HREATS-TFBLAB` 及原算例继续保留。详见 [耦合接口](docs/coupling.md) 与 [本次验证状态](docs/coupling-validation.md)。耦合 v2 已增加全网络响应、宏步事务、历史变量和可选 0D 适配器。详见 [COUPLE1D-06～15 开发与验收状态](docs/coupling-v2.md)。独立测试已通过，完整网络与联合计算待依赖齐备后验证。v4 已通过真实 EONCardio0D 后向欧拉双端口解析桥接测试及新版事务驱动 GitHub CI，详见 [v4 验收记录](docs/coupling-v4.md)。
## 微循环与动静脉闭合

**[末梢血管网调节与开关](docs/peripheral-regulation.md)** 支持电阻、二至四元件及多支路 Windkessel、单端和动静脉双端小血管树。调节默认关闭。启动 [Windows 面板](EONCardio1D-Regulation.cmd) 或在 YAML 中设置 `regulation.enabled`。开启后按物理时间推进慢变量，按若干完整心动周期更新负载。[30 分钟算例对照](validation/peripheral-regulation/README.md) 给出相对逐拍更新的阻力和压力差。

[4、8、12、16 支路对比与选阶建议](validation/multiwk-orders/README.md) 包含双端和单端频域误差、1D 压力流量误差、重复计时及可运行参数。

[结构树自动转换为单端或双端 multiWK](docs/fit-multiwk.md)，包含转换脚本、误差说明和双端 16 支路闭环示例。

[eon-micro 使用与验证](docs/microcirculation.md) 包含任意支路 multiWK、单端 Olufsen 和双端 Qureshi 小血管树，支持原生 1D 端口试算、回滚与提交。独立 C++ 路径可用 `-DEON_LEGACY_SST=OFF` 关闭旧 Fortran/FFTW 依赖。

## 依赖
1. yaml-cpp，用于输入配置文件读取
2. FFTW3（含 Fortran 接口），用于旧 Fortran 结构树阻抗
3. OpenMP（可选），用于并行计算
4. adios2（可选），用于数据输出，未配置时直接输出文本文件

血管节点的 4/6/8 元非线性方程使用原生固定容量小矩阵和解析 Jacobian 求解，无需 Eigen。详见 [原生节点求解器](validation/native-junction-no-eigen.md)。
## 编译
使用 CMake 3.12 或以上版本、支持 C++20 `std::span` 和浮点 `std::to_chars` 的编译器及标准库和 Fortran 编译器。下面的命令将程序编译到 `build` 目录。
```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```
Release 默认使用本机 CPU 指令和快速浮点优化。跨机器分发时可设 `-DHREATS_NATIVE=OFF`。建立独立的串行数值对照版本可用以下命令。

```bash
cmake -S . -B build-reference -DCMAKE_BUILD_TYPE=Release \
  -DUSE_OpenMP=OFF -DHREATS_NATIVE=OFF -DHREATS_STRICT_FP=ON
cmake --build build-reference --parallel 4
```

### 性能与校验选项

| CMake 选项 | 默认值 | 作用 |
|---|---|---|
| `HREATS_HLL_SIMD` | ON | 使用 OpenMP SIMD 处理相互独立的内部界面，保留两端的边界通量。 |
| `HREATS_HLL_ALGEBRA` | OFF | 复用波速平方与动量通量中间量，并对激波速度中的势函数差商进行因式分解。 |
| `HREATS_NODE_PLAN` | ON | 根据节点类型估算计算量并分组。设为 OFF 可恢复按节点编号轮转。 |
| `HREATS_BUILD_TESTS` | OFF | 编译本构、通量和节点分组的 CTest 测试。 |

两项 HLL 优化均可能影响浮点舍入。若需与改造前的 Release 结果对照，在相同编译器和编译选项下同时设置 `-DHREATS_HLL_SIMD=OFF -DHREATS_HLL_ALGEBRA=OFF`。`HREATS_STRICT_FP=ON` 会自动禁用两项 HLL 优化。`USE_TRANSPORT=ON` 保留原有通量和节点调度路径。关闭 OpenMP 时不启用显式 SIMD 和加权节点分组。

可在独立目录运行代数改写版和专项测试。

```bash
cmake -S . -B build-hll -DCMAKE_BUILD_TYPE=Release \
  -DHREATS_HLL_ALGEBRA=ON -DHREATS_BUILD_TESTS=ON
cmake --build build-hll --parallel 4
(cd build-hll && ctest --output-on-failure)
python3 tests/regression.py build-hll/HREATS-TFBLAB -v
```

## 运行

以下命令在临时目录运行基准主动脉算例，保留原算例的结果和日志。入口波形的相对路径以运行目录为准。

```bash
root="$PWD"
run_dir=$(mktemp -d)
cp input/uta_compare/{uta.yaml,uta_inlet.dat} "$run_dir/"
(cd "$run_dir" && "$root/build/HREATS-TFBLAB" -i uta.yaml)
echo "$run_dir"
```

普通 Release 版可执行 `python3 tests/regression.py build/HREATS-TFBLAB -v` 运行回归检查。测试需要 PyYAML 和项目中的算例波形，每次都使用独立临时目录。

## 配置文件

### 静脉压力与面积

在 `network` 的每个血管段设置 `vesselType`。省略时沿用 `artery`，设置为 `vein` 可模拟静脉。两类血管可在同一网络中连接。参考 [Spilimbergo、Toro 和 Müller（2021）](https://doi.org/10.4208/cicp.OA-2020-0132) 式（2.2）至（2.4）及（2.10），令 $r=A/A_0$，$A_0=\pi R_0^2$。静脉的弹性内压和波速满足

$$
p=p_e+K(r^{10}-r^{-3/2}),\qquad
K=\frac{E}{12(1-\nu^2)}\left(\frac{h_0}{R_0}\right)^3,\qquad
c^2=\frac{K}{\rho}(10r^{10}+\tfrac{3}{2}r^{-3/2}).
$$

当 $p=p_e$ 时 $A=A_0$。负跨壁压可使 $A<A_0$，正跨壁压使 $A>A_0$。面积始终需要大于零。

| 血管段字段 | 静脉配置 |
|---|---|
| `R0` 或 `Rp`、`Rd` | 零跨壁压下的参考半径，单位 m。也可使用已有的 `xLists` 和 `RLists`。 |
| `E` 和 `h0` 或 `hR` | `E` 为杨氏模量，单位 Pa。`h0` 为壁厚，单位 m。`hR` 为无量纲壁厚半径比。二者选一。泊松比读取 `blood.sigma`，默认 0.5。 |
| `K` | 已知刚度时直接指定正值，单位 Pa，并省略 `E`。此时整段 K 恒定。静脉不使用 Olufsen 参数或 `k_tissue`。 |
| `Pext`、`Pinit` | 外压和初始管内压，单位 Pa。`Pext` 默认 0，`Pinit` 默认等于 `Pext`。初始流量为零，程序逐单元反算初始面积。血管级 `Pd` 省略或设为 0。 |
| `gamma_profile` | 设置为 2 可得到论文式（2.1）的黏性阻力系数 $8\pi\mu/\rho$。省略时沿用项目默认值 9。 |

[静脉示例](input/vein/vein.yaml) 的 $E=300000$ Pa、$h_0/R_0=0.1$，对应 $K\approx33.3333$ Pa。入口文件给出时间和管内压，压力脉冲跨过外压 66.661 Pa。以下命令在独立目录运行，结果写入该目录下的 `results`。

```bash
root="$PWD"
run_dir=$(mktemp -d)
cp input/vein/{vein.yaml,inlet_pressure.dat} "$run_dir/"
(cd "$run_dir" && "$root/build/HREATS-TFBLAB" -i vein.yaml)
echo "$run_dir"
```

静脉沿用 MUSCL–Hancock 有限体积推进。重构跨壁压后，按各界面的 $A_0$ 和 $K$ 反算面积。动量通量的压力势为 $\Phi=KA(10r^{10}/11-3r^{-3/2})/\rho$，满足 $\partial_A\Phi=c^2$。变径项用同一局部压力下的左右界面势差离散，以保持静止恒压状态。内部 HLL 波速取左右状态中 $u-c$ 的最小值和 $u+c$ 的最大值。`HREATS_HLL_ALGEBRA` 仅作用于动脉。本次实现覆盖静脉本构及其在现有求解器中的耦合，未引入论文的 DOT 黎曼求解器。

边界和连接节点使用式（3.5）、（3.6）中的特征积分 $I(A)=\int_{A_0}^A c(s)/s\,ds$。静脉波速随面积非单调，速度入口和反射出口通过反解 $I$ 求面积。反射出口以 $A_0$ 为参考。静脉 WK3 电容压力初值等于初始末端内压，恒压静止工况需使 `Pout` 与 `Pinit` 一致。启用黏弹性时，输出内压还含项目已有的黏性项。狭窄节点只支持两侧均为动脉的情况。旧的 `testCase: test1/test2/test3` 有单独的初值或边界覆盖逻辑，静脉请使用默认运行模式。

启用 `HREATS_BUILD_TESTS` 后可用 `ctest --test-dir build -R vein-law --output-on-failure` 检查本构、导数、反解及论文 Test 3 的左右初态。用 `python3 tests/regression.py build/HREATS-TFBLAB -k vein -v` 检查静脉算例、波传播、变径静止平衡和混合网络。

### OpenMP 线程数

在已有的 `solver` 中添加 `OMP_NUM_THREADS`，取值为正整数。下面的配置请求 4 个线程。

```yaml
solver:
  OMP_NUM_THREADS: 4
  Ccfl: 0.9
  cycles: 4
```

程序依次查找 `solver.OMP_NUM_THREADS`、YAML 顶层的 `OMP_NUM_THREADS`、OpenMP 运行时设置（环境变量或默认值）。显式指定 YAML 线程数时关闭 OpenMP 动态缩减。正算和调参共用这一设置，线程上限同时受血管数和 `OMP_THREAD_LIMIT` 限制。启动日志中 `requested` 为请求值，`max` 为限制后的上限，`source` 为配置来源。未启用 OpenMP 的构建以单线程运行。

### 网格存储与执行分组

`VesselPlan(config)` 先解析所有血管的实际网格数，按单元数从大到小分给当前负载最小的组。每次仿真独立持有 `NetworkStorage`。每个字段按组和组内遍历顺序连续存储，血管编号、节点连接和输出顺序保持 YAML 中的顺序。单元字段每段占 `M` 项，界面字段每段占 `M+1` 项。无需新增 YAML 配置。

`Artery` 通过 `std::span` 访问 18 个单元字段和 6 个界面字段。初始化共用一份按最长血管分配的 `GeometryWorkspace`，构造结束即释放。常驻几何数据在初始化后只读。网格大小和分组在构造后固定，改变网格或重新分组时需要重建整个计划。`tuneWK` 冷启动验证会创建另一个计划，保留正算的状态。

同一组依次处理多根血管，按组内最大网格数复用 `Workspace`。重构和 Euler 阶段共用的 `deltaA`、`deltaQ` 和四个 `cell*_hat` 字段必须保留独立切片。只有在本次血管计算内写入并用完的临时量才可放进工作区。黏弹性历史、结构树和输运数组仍由各血管独立持有。

黏弹性血管在 Euler 更新结束后复用源项和右端项的四个缓冲区求解三对角系统。黏弹性历史和结构树状态只在启用相应模型时分配。`NodePlan` 使用估计权重划分节点，负载相同时优先选择相邻血管所在的组，各组内按原节点编号执行。结构树历史卷积开始后重新估计负载。分组只改变执行顺序，保留节点 ID 和两阶段之间的同步。

### 网格、时间与入口

- 等距网格可指定单元数 `M`，此时 `dx=L/M`。未指定 M 时，`dx` 表示目标最大格宽，默认 0.001 m。程序向上取整计算单元数，再以完整长度 L 重新计算实际格宽。旧算例的步长上限可能随之变化。
- `xLists` 和 `RLists` 共同定义单元界面。坐标须严格递增、等距，半径须为正。同时给出的 L、M、dx 应与坐标一致。当前不支持非均匀网格。
- 自适应步长在每个周期末截断，固定步长按整数步计数。多点入口波形从 0 s 开始，时间范围不超过 `solver.Period`，建议严格递增。相邻重复时间会报错。对已有时间回退的普通算例保留首个匹配区间并给出警告，调参仍要求严格递增。
- `solver.trackC0D` 默认关闭，开启后记录每周期的管段顺应性最小值。调参使用独立计算的舒张期参考顺应性。

### 文本输出

文本输出用 `std::to_chars` 保留十位小数，每个采样时刻只格式化一次时间，各通道按 16 KiB 阈值写出整块数据。每个文件仅首行时间列带有最小宽度 15 的填充。

在 YAML 顶层设置 `write_results`。省略该字段时输出原有六项，空列表关闭普通血管结果。可选 `P`、`Q`、`A`、`U`、`C`、`WSS`。速度接受 `u`，文件名统一用 `U`。现有输入中写明的字段列表现在会生效，依赖全部文件的脚本应省略此字段或明确列出六项。结构树、心脏和输运专用输出保持独立。

```yaml
outputDir: results
write_results: [P, Q, A]
solver:
  cycles: 10
  outputCycles: 9
  OUTPUTNSTEP: 10
  OMP_NUM_THREADS: 4
```

`outputCycles` 是开始输出前完成的周期数，默认只输出末周期。上例每 10 步采样一次。在血管条目中可用 `outputIndex: [0, 0.5, 1]` 选择按比例定位的单元中心。P 和 WSS 在采样时计算。C++ 调用方如需完整的 P 和 WSS 数组，应在 Euler 更新完成后、下一步 `dataToOld()` 前调用 `sampleDerived(dt)`。

文本结果、日志和调参 YAML 暂存在各自目标目录的 `.artery-run-*` 子目录，正算成功并完成写入后按文件发布。失败不会预先清空已有结果。未选择或未采样的文件保留旧内容。多进程批量任务请使用不同工作目录及输出目录。进程被强制终止可能留下暂存目录，发布过程不提供跨文件的断电原子性。ADIOS2 使用独立输出路径。

### 三元 Windkessel 参数标定

`input/uta_compare/uta.yaml` 对应 [Xiao 等（2014）](https://doi.org/10.1002/cnm.2598) 第 2.5 和 3.2 节。使用一个给定流量入口，出口均为 `wk3`，下游压力 `Pout` 相同。多出口时为每个末端血管填写正的 `flowPercent`，总和为 1。调参时关闭输运、动态加压和特殊 testCase。

| 配置项 | 含义 |
|---|---|
| `tuneWindKessel.Pd`、`Ps`、`Pm` | 目标舒张压、收缩压和可选平均压，单位 Pa。未指定 Pm 时按式（13）估算。 |
| `targetVessel`、`targetSide` | 在 `tuneWindKessel` 下用血管的 `label` 和 `inlet` 或 `outlet` 选测点，默认取入口血管的近端。基准主动脉取远端。 |
| `tau`、`deltaT` | 单位 s。有 tau 时用式（16）初始化，否则用式（17）。式（23）仍需要流量峰谷的时间差 deltaT。极值唯一时可自动计算，并列时需显式填写。 |
| `tolerance`、`maxIter` | 舒张压和脉压的相对误差都要小于 tolerance，默认 0.01。maxIter 限制实际评估次数，默认 20。 |
| `periodicTol`、`minCycles`、`maxCycles` | 每组参数先检查相邻周期两个压力指标的变化，分别以目标舒张压和脉压归一化。默认阈值为 `min(0.001, tolerance / 10)`，周期上下限默认为 `max(2, solver.cycles)` 和 `max(40, minCycles)`。 |
| 血管级 `Pd`、`Pext`、`wkPd` | 动脉的参考面积对应 `Pext + Pd`，静脉对应 `Pext`。标定时按目标舒张压反算各血管舒张面积，也可用 `wkPd` 单独指定局部舒张压。 |

`tuneWK.log` 每组参数记录一行。管道总顺应性 `C0ALL` 固定，出口字段 `Cc` 对应各自的末端电容。目标压力取选定血管端面面积对应的弹性管律压力，黏弹性模型输出的单元中心压力还包含黏性项。

调参收敛后，程序重新读取序列化的 R1、R2、Cc，构建不共享血管和出口状态的冷启动网络。逐周期结果记录在 `tuneWK_validation.log`。冷启动至少计算原 `solver.cycles` 和 `minCycles` 中较大的周期数，直到舒张压、脉压相对误差均低于 `tolerance`，且周期漂移低于 `periodicTol`。若达到 `maxCycles` 仍未通过，程序报错且不发布本次结果。冷启动复验会增加调参时间。

生成的 `<project_name>_new.yaml` 自动填写复验通过时的 `cycles`，并调整 `outputCycles` 保留原输出周期数。原进程仍从已收敛的热状态按原周期数继续正算。独立复跑请将导出文件与入口波形放在同一工作目录。

Latest coupling qualification: [COUPLE1D v3](docs/coupling-v3.md).

### v5 native coupling qualification

The FFTW 3.3.11 and yaml-cpp 0.8.0 source build is now qualified by the pinned dependency workflow. See [the native v5 receipt](validation/native-v5.md) and [independent audit metrics](validation/native-v5-audit.json). The original network has been built locally with both serial and OpenMP support and tested against the actual EONCardio0D numerical sources. The synthetic two-cycle closed-loop benchmark is not a literature reproduction or a proof of physiological convergence. The local source bundle remains the complete import; the GitHub preview branch contains the coupling changes and validation evidence only.

For the pinned native source artifact from [dependency CI](https://github.com/saitoasukakawaii/EONCardio1D/actions/runs/49111835870), extract the artifact to a directory containing `SHA256SUMS` and the `.tar.gz` files. Run `bash scripts/build-native-deps.sh /path/to/sources /path/to/prefix 4`; use `tar -xzf /path/to/sources/cardio0d-numeric.tar.gz -C /path/to/unpacked` to recover the upstream numerical source. With the staged yaml-cpp and FFTW dependencies, configure:

```sh
export PKG_CONFIG_PATH=/path/to/prefix/lib/pkgconfig:/path/to/prefix/lib64/pkgconfig
cmake -S . -B build-native -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/prefix \
  -DHREATS_BUILD_TESTS=ON -DHREATS_NATIVE=OFF -DHREATS_STRICT_FP=ON \
  -DUSE_OpenMP=ON -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF \
  -DEONCARDIO0D_SOURCE_DIR=/path/to/unpacked/cardio0d \
  -DEONCARDIO0D_NUMERIC_ONLY=ON
cmake --build build-native --parallel 4
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE build-native/coupling-closed-loop-check --parallel --csv closed-omp.csv
python3 tests/audit_closed_loop.py closed-omp.csv
```

The numerical-only option links the upstream production numerical source files without their YAML/JSON configuration parsers, for validation; regular integration can instead link the full EONCardio0D target.

### v6 RK4 pressure coupling and phase convergence

`include/eoncardio1d/RK4Coupling.hpp` provides a separate pressure-controlled RK4 bridge using actual integrated branch fluxes, including the upstream dynamic heart and valve models. It complements, rather than replaces, the BE flow-controlled adapter. `CycleMonitor.hpp` provides phase-matched waveform convergence and consecutive-cycle acceptance. See [native v6 qualification](validation/native-v6.md), [independent refinement audit](validation/native-v6-rk4-audit.json), and [20-cycle log](validation/native-v6-periodic.txt). The synthetic distributed benchmark is not a literature reproduction.

### Experimental affine waveform and matrix-free coupling (v7)

`WaveformCoupling.hpp` provides an opt-in shared-midpoint pressure waveform and conservative two-moment exchange; `NewtonKrylov.hpp` provides optional scaled, matrix-free Newton–GMRES with a local characteristic-impedance preconditioner. The default dense and piecewise-constant drivers remain available. See [v7 qualification and limitations](validation/native-v7.md) for independent refinement and native multiport benchmark evidence. Smooth analytic references demonstrate improved time integration; second-order convergence of the full 1D/0D network is not yet established.

### Venous valves, absorbing ports and native restart (v8)

For `CoupledNetwork`, `venousValves: [{node: 2, resistance: 2e8, crackingPressure: 0.25}]` defines a massless check valve at an otherwise plain one-parent/one-daughter elastic venous junction (SI units). It is not a leaflet dynamics model. `Control::absorbing` accepts the resting static pressure, and imposes a zero reflected incoming characteristic, not a fixed outlet pressure. The per-vessel `reconstruction: mc` setting selects a symmetric monotonized-central slope; `legacy` remains the default. `cloneCommitted()`, `checkpointCommitted()` and `restoreCommitted()` expose owned accepted state for EONCardioCoupling, with strict same-configuration restart. See [v8 validation](validation/native-v8.md) and [Boileau single-pulse evidence](validation/native-v8-boileau.json).

### 原生 R/RCR 末端与文献基准 2–4（v9）

`include/eoncardio1d/TerminalLoad.hpp` 提供恒定入流时的 R/RCR 解析步内压力、
容积交换及压力–流量导数；`LoadedNetwork.hpp` 提供单入口、多个末端的原生
显式单步特征线 + 隐式 R/RCR 耦合。末端按 `ports()` 中的出口顺序绑定，
仅接受单个 CFL 合法步，不把局部切线当作跨多个子步的全局 Jacobian。
动脉可显式指定 `Pinit`（Pa，管内表压）；省略时仍保留历史舒张面积初态。

在启用 `HREATS_BUILD_TESTS` 的构建目录执行：

```sh
build/boileau-loaded-network input/cca/cca.yaml 0.002 10 cca-002.csv
build/boileau-loaded-network input/uta_xiao2014/uta.yaml 0.002 16 uta-002.csv
build/boileau-loaded-network input/ibif/ibif.yaml 0.002 16 ibif-002.csv
```

原始配置及入流文件不改写；驱动在内存中启用 MC、零表压初值、外部耦合端口。
见 [v9 独立验收](validation/native-v9.md)。这是论文参数和原始工程数据的
对照，不等同于全部作者补充数据复现。

### Direct terminal impedance and long large-network tests (v11)

`Control::impedance` accepts a static pressure intercept (Pa) and a nonnegative
impedance (Pa s/m³) in `PortCommand::impedance`. The affine boundary is solved on
the reconstructed outgoing characteristic in a single CFL step; it is not a
multi-substep RCR history. `advanceLoadedNetworkDirect()` derives these coefficients
from the exact held-flow terminal response and advances the full network once.
The existing outer-Newton driver remains the default/reference. Select
`--direct-terminal --balanced --strict-junction` for the long benchmark driver.
See [v11 methods and qualification](validation/native-v11.md) and
[raw-data audit metrics](validation/native-v11-large-audit.json). Long strict
mass and sampled periodic gates passed; the 1% grid flow gate remains open.

### Experimental native LTS (v13)

`trialLocalWindow()` and `advanceLoadedNetworkLocal()` provide synchronized
macro-windows with dyadic per-vessel steps and conservative shared microtick
boundary flux registers. The opt-in benchmark option `--local-time 2` uses
native R/RCR updates on the same microticks; use with
`--strict-junction --balanced --direct-terminal`. `--cfl-profile FILE` exports
phase-sampled local CFL limits for the offline `tests/plan_cfl_budget.py` tool.
The established synchronous default is unchanged. See
[algorithm, limits and independent evidence](validation/native-v13.md).
Elastic LTS is experimental; long-cycle, general waveform/0D coupling and
higher-order time qualification remain open.
