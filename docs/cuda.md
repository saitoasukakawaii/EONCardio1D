# CUDA 双精度有限体积求解器

原有算例默认使用 CPU。需要 NVIDIA GPU 时，在构建中启用 CUDA，再在求解时选择后端。[55 支血管与 0D 心脏](#55-支血管与-0d-心脏)支持全程在显存内推进，其他网络可使用[通用 CUDA 混合路径](#通用-cuda-混合路径)。网格很短或频繁交换端口状态时，建议先做一次端到端对比。

## 构建与第一次运行

下面的命令在项目根目录执行。需要 CMake 3.18 或更新版本、Ninja、支持 C++20 的主机编译器，以及与主机编译器匹配的 CUDA Toolkit。Windows 使用 Visual Studio 的 x64 开发者终端。这里按 RTX 4060 Ti 设置了架构 `89`，其他显卡按目标计算能力修改。默认查找 yaml-cpp 0.8，缺少时会尝试下载。离线构建可加 `-DEONCARDIO1D_YAML_SOURCE_DIR=/path/to/yaml-cpp`。

```sh
cmake -S . -B build/gpu -G Ninja -DCMAKE_BUILD_TYPE=Release -DEON_LEGACY_SST=OFF -DUSE_OpenMP=ON -DEONCARDIO1D_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=89 -DHREATS_STRICT_FP=ON -DHREATS_BUILD_TESTS=ON
cmake --build build/gpu --parallel --target HREATS-TFBLAB cuda-fv-check cuda-heart-check
ctest --test-dir build/gpu -L cuda --output-on-failure
```

在 Windows PowerShell 中运行[脉冲传播算例](../examples/cuda/pulse.yaml)时，保持工作目录与 `pulse.txt` 一致。

```powershell
Set-Location examples/cuda
../../build/gpu/HREATS-TFBLAB.exe -i pulse.yaml
```

在 Linux 上对应的路径为 `../../build/gpu/HREATS-TFBLAB`。成功时日志会打印 `Backend: cuda`、设备名称、FP64、血管数和单元数。这个合成算例共 65,536 个单元，以 1 µs 的固定步长推进 512 步，采样 32 次，结果在 `results/tube_*.dat`。它用于检查波传播和计算吞吐量，时长为 0.512 ms。

已有配置只需在原来的 `solver` 下添加 `backend: cuda`，也可以在启动命令中追加 `--backend cuda`。命令行优先级更高，`--backend cpu` 可在同一个可执行文件里强制选择 CPU。若要保留两组文件，请分目录运行或使用下方基准脚本，直接重跑会更新同名输出。

* `EONCARDIO1D_ENABLE_CUDA` 缺省为 `OFF`。只构建 CPU 时无需 CUDA Toolkit，CUDA 构建选择 CPU 时也不会初始化设备。
* 显式选择 CUDA 后，如果程序未编入 CUDA、没有可见设备或运行时出错，程序会报错并以非零状态退出。可用 `CUDA_VISIBLE_DEVICES` 选择可见设备，单个求解器实例使用一张卡。
* CUDA 仅支持 `solver.scheme: legacy`。特征重构 `characteristic_csl`、Womersley 和 Kelvin–Voigt 模型需要 `solver.backend: cpu`。显式选择不兼容的后端时程序会报错。
* 本例关闭需要 Fortran 和 FFTW 的旧周期结构树。此次验证未覆盖该模块及 ADIOS2。文本输出沿用原有的暂存和发布流程。

## 55 支血管与 0D 心脏

原始 [jcjWK55.yaml](../input/jcjWK55heart/jcjWK55.yaml) 自带心脏入口。运行求解器时，默认后端仍为 CPU。选择 CUDA 后会自动检查能否让心脏和整棵动脉树在显存内连续推进。无需修改这份 YAML。

在项目根目录的 PowerShell 中运行下列命令。直接运行会更新当前目录的同名结果，建议用独立目录保存每次试算。

```powershell
$env:OMP_NUM_THREADS = '8'
$env:OMP_DYNAMIC = 'FALSE'
./build/gpu/HREATS-TFBLAB.exe -i input/jcjWK55heart/jcjWK55.yaml --backend cuda
```

本例应在运行日志中看到以下三行。核对其他心脏算例时，血管数、网格数和步数可以不同。

```text
Backend: cuda (NVIDIA GeForce RTX 4060 Ti, FP64, 55 vessels, 7415 cells)
CUDA heart path: resident, 27 bifurcations, 28 WK3, 64 steps per graph
Completed 152950 steps at t=10
```

`results/heart0D.dat` 每步记录时间、二尖瓣开度与流量、左室容积、主动脉瓣开度与流量、左室压力，沿用心脏模型的 CGS 单位。血管文件各列为秒、米和该位置的物理量，使用 SI 单位。原始设置运行十周期，血管场只保留末周期每 1000 步的 P、Q、A、U。每个文件含 15 个时刻，每个时刻 5 个位置。心脏记录覆盖全部 152,950 步。

### 哪些输入可以连续推进

* 适用于 `legacy` 普通弹性动脉、一个 LIANG2009 或 LIANG2014 心脏入口、普通二分叉和全部 WK3 出口，支持固定与自适应步长、Superbee 与 MC 限制器。拓扑由节点及管端映射确定，计算核不依赖特定的血管标签和编号。
* 需要主机逐步处理的工况沿用下方混合路径，例如黏弹性、压力平衡、静脉、袖带、`trackC0D`、特殊节点、调参、预加压及其他边界。实际可用的组合还受原模型输入检查约束。ADIOS2 构建不启用心脏常驻路径。若单个采样暂存区超过 32 MiB，也在起步前选择混合路径。
* 当 WK3 使用 `wk3_integration: exponential_mean`，或请求端面场 `Pface`、`Qface`、`Aface`、周期末采样 `output_cycle_end` 或逐周期诊断 `cycle_diagnostics` 时，程序自动采用混合路径。周期诊断在每个周期末同步全场以核算体积。
* 在 YAML 的 `solver` 中设置 `cudaHeartTree: false` 可强制使用原混合路径。文本输出构建会显示 `CUDA heart path: hybrid`。已经开始的 GPU 计算出现 CFL、非有限值、边界迭代或设备错误时会终止并报告错误，暂存结果不会替换上一次成功输出。

### 计算与传输

1. [设备求解器](../cuda/Stepper.cpp)在起步前检查每个管端只由一个节点写入，上传几何、状态和节点参数。每张 CUDA Graph 最多推进 64 步，在最后一个周期结束后屏蔽同一张图中余下的计算。
2. [界面与节点](../cuda/HeartNodes.cuh)将 MUSCL–Hancock 重构和 HLL 通量放在同一计算核中。每个 warp 用 1 个线程提供左侧邻居，其余 31 个线程处理相邻单元。内部通量使用[因式分解的双精度 HLL](../include/HllFlux.h)，界面材料系数只预计算一次。独立的线程组并行求解心脏、分叉和 WK3，分叉对原 Newton 方程消元。心脏保持五阶段低存储四阶 Runge–Kutta 和瓣膜流量清零的先后次序。
3. [有限体积更新](../cuda/FiniteVolume.cu)计算新状态、局部最大特征速度和异常位置。[设备时钟](../cuda/HeartClock.cuh)执行全局归约，沿用原有的前十步起步规则、CFL 检查、周期终点裁剪和采样判定。64 是提交批量，时间步长仍逐步计算。
4. 双缓冲页锁定内存让 CPU 可以在下一批推进时写出上一批的心脏记录和血管采样值。完整状态在结束时取回，包含各管端和 WK3 电容压力。CPU 与 GPU 共用相同的文本格式、缓冲和发布逻辑。

### 可复现的端到端计时

在项目根目录运行。仅需要 Python 3 和 PyYAML。Linux 去掉文件名的 `.exe`。有其他求解任务占用同一设备时，宜分开计时。

```sh
python scripts/benchmark_cuda.py build/gpu/HREATS-TFBLAB.exe --cases heart55 --threads 8 --repeat 5 --heart-protocol original --require-resident --min-speedup 2 --output build/heart55-original.json
python scripts/benchmark_cuda.py build/gpu/HREATS-TFBLAB.exe --cases heart55 --threads 8 --repeat 5 --heart-protocol single --require-resident --min-speedup 2 --output build/heart55-single.json
python scripts/benchmark_cuda.py build/gpu/HREATS-TFBLAB.exe --cases heart55 --threads 8 --repeat 3 --heart-protocol dense --require-resident --min-speedup 2 --output build/heart55-dense.json --keep-last build/verify-dense
```

| 选项 | 周期 | 血管输出 | 心脏记录 |
| --- | ---: | --- | ---: |
| `original` | 10 | 逐字节复制原始输入，末周期 4 个量，每 1000 步 | 152,950 步 |
| `single` | 1 | 6 个量，每 51 步，与前版基准一致 | 15,299 步 |
| `dense` | 10 | 全程 6 个量，每 51 步，每个探针 2,999 个时刻 | 152,950 步 |

[基准脚本](../scripts/benchmark_cuda.py)的每对试算共用同一可执行文件和相同输入，轮换两种后端的启动顺序。墙钟时间从启动新进程到退出，包含 CUDA 初始化、求解及文本输出，排除生成输入、结果比对和复制。加速比为两组耗时中位数之比。GPU 进程允许相同数量的 CPU 线程用于输出。

`--require-resident` 核对设备、网格、分叉数、出口数和 OpenMP 线程上限。脚本还核对步数、终点、全部心脏记录、各血管的采样时间、位置和所选物理量，对同一后端每次运行的所有结果文件计算 SHA-256 并要求一致。不同后端按数值差异判断。可选的 `--min-speedup` 在保存数据后检查中位加速比。保留最后一对结果时需为 `--keep-last` 指定新目录，密集输出约占 433 MB。

### 本机实测

Windows x64，Intel Core i9-12900K、NVIDIA GeForce RTX 4060 Ti 8 GB，驱动 576.02，MSVC 19.35，CUDA 12.9.41，Release，OpenMP。原始十周期、单周期和密集输出采用上述严格参考构建。CUDA 核函数使用 FP64 并关闭自动乘加融合。没有调整网格、步长规则、模型参数或求解容差。

| 算例 | 重复次数 | 8 线程 CPU（s） | CUDA（s） | 加速比 | 采样最大压力差（Pa） |
| --- | ---: | ---: | ---: | ---: | ---: |
| [原始十周期](../validation/cuda/heart55/heart55-original-8t.json) | 5 | 53.720 | 5.905 | 9.10× | 1.30e-9 |
| [原始十周期，启用 CPU HLL 因式分解](../validation/cuda/heart55/heart55-hll-8t.json) | 3 | 28.836 | 5.809 | 4.96× | 1.60e-9 |
| [同上，绑定 8 个物理性能核](../validation/cuda/heart55/heart55-pcores-8t.json) | 3 | 39.409 | 5.926 | 6.65× | 1.60e-9 |
| [十周期，六字段密集输出](../validation/cuda/heart55/heart55-dense-8t.json) | 3 | 54.064 | 7.091 | 7.62× | 9.80e-9 |
| [单周期，六字段](../validation/cuda/heart55/heart55-single-8t.json) | 5 | 6.137 | 1.460 | 4.20× | 4.30e-9 |
| [前版单周期，六字段](../validation/cuda/heart55/v1-baseline.json) | 3 | 7.208 | 7.492 | 0.96× | 1.40e-9 |

HLL 对照在另一构建目录中将 `HREATS_STRICT_FP` 设为 `OFF`，将 `HREATS_HLL_ALGEBRA` 设为 `ON`。这样将 CPU 也切换到因式分解通量，MSVC 仍使用默认的浮点模式。两种构建的十周期 GPU 结果逐字节相同。该开关对 GCC 或 Clang 的编译选项还有其他影响，建议按实际平台复测。固定核心的对照仅对基准进程及其子进程设置亲和性，选择 i9-12900K 的 8 个物理性能核各一个逻辑处理器。其他各行使用系统默认调度。

同一单周期基准下，前版 GPU 使用 CPU 节点边界，新版 GPU 的完整耗时缩短至前版的 19.5%。各行链接包含每次计时。硬件、驱动、系统负载和输出设置都会影响绝对耗时与加速比。

另用 Nsight Systems 2025.1.3 对同一单周期输入做了独立[跟踪](../validation/cuda/heart55/nsys-heart55.json)。流同步调用由 15,612 次降为 245 次，主机与设备间的双向复制由 30,915 次降为 508 次，传输总量由 78.00 MB 降为 7.87 MB。该次跟踪不参与上表计时。

### 逐步数值核对

```powershell
$env:OMP_NUM_THREADS = '8'
$env:OMP_DYNAMIC = 'FALSE'
./build/gpu/cuda-heart-check.exe input/jcjWK55heart/jcjWK55.yaml 10 1
```

[检查程序](../tests/cuda_heart_tree.cpp)的两个可选整数依次为周期数与检查间隔，默认值为 1 和 51。传入 `10 1` 时，独立的 CPU 求解器在回放时逐步推进，直接比较十周期内每一步、每个单元的双精度状态。本次[逐步核对记录](../validation/cuda/heart55/every-step.txt)共覆盖 **1,134,124,250** 个单元时刻，每个时刻比较六个量。该测试含逐步全场传输，单独执行，耗时不计入上表。

| 量 | 最大绝对差 | 量 | 最大绝对差 |
| --- | ---: | --- | ---: |
| 压力 P（Pa） | 4.479e-7 | 流量 Q（m³/s） | 5.073e-15 |
| 面积 A（m²） | 6.845e-16 | 速度 U（m/s） | 6.467e-11 |
| 波速 C（m/s） | 1.349e-11 | 壁面剪切应力 WSS（Pa） | 9.248e-10 |
| 时钟与步长（s） | 1.776e-15 | 末步 WK3 电容压力（Pa） | 6.366e-11 |

心脏状态按 `|GPU − CPU| / max(1, |CPU|)` 比较，最大差为 1.047e-11。末步 27 个分叉的最大流量守恒残差为 3.389e-21 m³/s，最大总水头差为 3.376e-14 m²/s²。测试还核对重构量、管端及心脏工作数组。55 支血管场量的压力和流量分别要求绝对差不超过 1e-5 Pa 和 1e-13 m³/s，另检查 `(ρc/A)|ΔQ| ≤ 1e-5 Pa`。文本文件只保留十位小数，输出时刻也较少，因此文件比较与逐步内存检查分开报告。

### 主机与设备的瓣膜阻力

两侧都按浮点数计算 `Q × |Q|`。[主机代码](../heartModel.cpp)明确使用 `std::abs`。在已验证的 MinGW GCC 12.2 环境中，原先的无命名空间调用会选择整数重载，使绝对值小于 1 的流量产生零二次阻力。MSVC 19.35 修正前后生成的心脏模型机器码相同。[独立测试](../tests/heart_valves.cpp)构造正反向的等量流动，抵消心室压差，单独核对两种瓣膜的阻力项。没有 CUDA 设备也可执行该测试。

```sh
cmake --build build/gpu --target heart-valve-check
ctest --test-dir build/gpu -R heart-valve-flow --output-on-failure
```

## 通用 CUDA 混合路径

| 环节 | 执行位置和实现 |
| --- | --- |
| 血管内部 | GPU 批量推进非等长血管，使用双精度 MUSCL–Hancock 重构、Superbee 或 MC 限制器、HLL 通量、摩擦与几何源项、有限体积更新。每个内部面只计算一次通量。 |
| 管壁 | GPU 支持普通动脉、压力平衡动脉、静脉及袖带管壁。黏弹性扩散使用 Crank–Nicolson 离散和并行循环约简，可处理非二次幂长度。 |
| 稳定性 | GPU 对每支血管归约最大特征速度和首个异常单元。CPU 保留起步、CFL、固定步长检查和周期终点裁剪。 |
| 端点与耦合 | CPU 计算分叉、心脏、Windkessel 和外部端口。同步 `CoupledNetwork` 试算开始时上传已提交状态，结束时取回完整场，失败与回滚后重新从主机状态开始。 |
| 采样 | 面积、流量、流速和波速平时留在显存。文本输出点少于全部单元的一半时，GPU 按 `outputIndex` 打包这四个量和黏弹性所需的上一步面积，一次传回。密集采样保留全场回传。原输出模块计算压力和壁面剪切应力。袖带与 `trackC0D` 需要的场会另外同步。 |

主程序和 Windkessel 调参共享同一条计算路径。无袖带和黏弹性的周期推进会预先计算下一步重构，只有预估步长与主机最终选定的步长完全相同时才复用。在常规步中，CPU 每步只需等待一次 GPU 结果。实现入口见 [VesselPlan](../include/VesselPlan.h)、[设备状态与传输](../cuda/Stepper.cpp)及[计算核](../cuda/FiniteVolume.cu)。

CUDA 支持 `solver.scheme: legacy`（默认）。其他激波格式、`USE_TRANSPORT=ON`、局部时间步及单元残差接口请继续使用 CPU。传输方程需要单独的 CPU 构建。库调用方可查询 `supportsLocalTime()` 和 `supportsCellResidual()`。

## 其他算例与回归检查

[设备测试](../tests/cuda_finite_volume.cpp)直接对照内存中的双精度场和重构值，覆盖 1、2、37、63、129、257、4097 个单元的混合网络、固定及自适应步长、异常状态、端口体积平衡、回滚、重放和检查点续算。[命令行测试](../tests/backend_cli.py)另检查选择优先级、隐藏显卡、无效设置、动态袖带监测和失败后的输出目录。无设备时 GPU 专项测试可能显示跳过，请核实实际执行的测试数。

脉冲示例还检查与 CPU 实现无关的两个条件。上游四个采样点的峰值时刻应接近入口峰值时刻加上位置除以静息波速（约 6.64 m/s），误差允许两个采样间隔。出口阻力下游压力和初始管内压力均为 10,933 Pa，脉冲到达之前出口应保持静止。每次文本采样只需传回 8 个点的 320 字节数据，原先四个全场共 2 MiB。该数字只计算采样数据，不包括端点与诊断通信。

在项目根目录运行以下命令。回归和基准脚本需要 Python 3 和 PyYAML，Linux 下去掉可执行文件名的 `.exe` 后缀。完整 CTest 要先构建全部测试目标。扩展回归中的调参需要多次求解，`--timeout` 只设定单个进程的等待上限，单位为秒。按上述构建选项，`--no-legacy-sst` 会跳过依赖 Fortran 的结构树时钟测试。

```sh
cmake --build build/gpu --parallel
ctest --test-dir build/gpu --output-on-failure
python tests/regression.py build/gpu/HREATS-TFBLAB.exe --backend cpu --no-legacy-sst --timeout 900 -v
python tests/regression.py build/gpu/HREATS-TFBLAB.exe --backend cuda --no-legacy-sst --timeout 900 -v
python scripts/benchmark_cuda.py build/gpu/HREATS-TFBLAB.exe --threads 8 --repeat 3 --cases cca adan17 fine --output build/other.json
```

本次纯 CPU 构建通过全部 75 项 CTest，CUDA 加 OpenMP 构建通过全部 78 项，包含 3 项在 GPU 实际执行的测试。对通用有限体积测试和 55 支血管短算例（132 步）分别用 NVIDIA Compute Sanitizer 执行 memcheck、initcheck、synccheck、racecheck。未报告错误、数据竞争或显存泄漏。该检查和完整十周期的数值检查分别进行。

旧版的[4 线程及单管结果](../validation/cuda/rtx4060ti-4t.json)、[8 线程结果](../validation/cuda/rtx4060ti-8t.json)、[额外负载下的 4 线程](../validation/cuda/rtx4060ti-busy-4t.json)和[8 线程计时](../validation/cuda/rtx4060ti-busy-8t.json)保留用于追溯，这些旧记录的心脏边界由 CPU 处理。CCA、ADAN17 等小网格仍可能受每步通信和设备初始化影响。CPU 按血管并行，单支血管最多使用一个求解线程。

### 已知的静脉粗网格偏差

另用 `tests/regression.py` 对同一程序分别强制选择 CPU 和 CUDA。每组 26 项中 24 项通过，未启用 Fortran SST 时跳过 1 项，另有 1 项静脉检查失败。主动脉、颈动脉、17 支血管网络的调参与冷启动复算均通过。

失败的 `test_vein_wave_speed` 在 200 单元下要求与线性理论的峰值时间差不超过 2 ms。未改动的基线 `fcc798a`、当前 CPU 及 CUDA 都得到 0.1308698847 s，理论值约为 0.1331653506 s，三者均超限。该项保留了原判据。[加密网格对照](../validation/cuda/vein-grid.json)沿用相同入口、长度和采样比例，各网格使用自己的实际单元中心坐标计算理论值。

| 单元数 | CPU 与 CUDA 峰值时刻（ms） | 峰值时间偏差（ms） | 原 2 ms 判据 |
| ---: | ---: | ---: | --- |
| 200 | 130.870 | −2.295 | 未通过 |
| 400 | 131.407 | −1.551 | 通过 |
| 800 | 131.904 | −0.951 | 通过 |

对上述三张网格，两个后端的压力和时间文本逐点相同。这里能确认后端间的一致性，离散误差仍需按具体工况和网格评估。
