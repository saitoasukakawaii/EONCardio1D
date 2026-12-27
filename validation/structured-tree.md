# 周期结构树出口的核对与复现

本页适用于常规求解器的 `outletType: st`，要求 `EON_LEGACY_SST=ON` 和固定周期网格。独立的 [C++ 微循环端口](../docs/microcirculation.md) 有自己的时间离散和状态接口。以下验证针对数值实现，未使用个体临床测量。

## 卷积和初始历史

[Olufsen 等（2000）式 38、附录 B 式 B5 和图 B3](https://www.gla.ac.uk/media/Media_601599_smxx.pdf) 描述了周期阻抗卷积，逐步使用本周期已知值和上周期剩余历史。这里由压力求流量，采用单端导纳 $Y=1/Z$。导纳的多端口推广见 [Qureshi 等（2014）](https://pmc.ncbi.nlm.nih.gov/articles/PMC4183203/)。周期稳态下的频域关系可以直接取逆。启动态另需约定历史，这里在第一步之前将超额压力置零，第二步起即使用已接受的结果。前一版本在首周期内丢弃了全部非零时滞。

令 $N$ 为每周期步数，$p_j=P_j-P_\mathrm{ext}-P_d-P_\mathrm{out}$，将单位换算和 $\Delta t$ 吸收到 SI 权重 $w_m$ 中。第 $j$ 步从 1 开始计算

$$
 Q_j=w_0 p_j+\sum_{m=1}^{\min(j-1,N-1)} w_m p_{j-m}.
$$

[出口求解器](../boundaryConditions.cpp) 将已知项合并为历史流量 $H_j$，用 $P_j=P_\mathrm{ext}+P_d+P_\mathrm{out}+(Q_j-H_j)/w_0$ 与出射特征线联立。要求 $w_0>0$、亚临界正面积解和流量闭合。只有求解成功才写入历史。时间步必须连续。该周期核假定已经选定周期，不能据此推断任意非周期刺激下的瞬态响应。

## 几何和频谱

- `rmin` 默认 0.0003 m，必须小于出口半径。当前段半径不大于阈值时停止分叉。每段长为本段半径的 50 倍。默认 `asym` 为 0.4048，`expo` 为 2.7。可成对覆盖，或提供 `alpha` 和 `beta` 两个严格介于 0 和 1 之间的子代半径比。限制为 512 代。
- $Eh/r=f_1\exp(f_2r)+f_3$，`fa1`、`fa2`、`fa3` 分别默认为 1.89×10⁶ Pa、−1834 m⁻¹、3.53×10⁵ Pa。`Pout` 单位为 Pa。为兼容既有输入，叶端 `trmrst` 沿用 dyn·s/cm⁵，每单位相当于 10⁵ Pa·s/m³。两项默认均为零。
- [频谱实现](../SmallTree/root_imp.f90) 计算 $x=\sqrt{i}\,\mathrm{Wo}$ 处的 $I_2(x)/I_0(x)$，避免低频相消和高频指数溢出。等价变换见 NIST [10.27.6](https://dlmf.nist.gov/10.27.E6) 和 [10.29.1](https://dlmf.nist.gov/10.29.E1)。当 $\mathrm{Wo}<24$ 使用 [10.25.2](https://dlmf.nist.gov/10.25.E2) 级数，较大时用 [10.40.1](https://dlmf.nist.gov/10.40.E1) 和 [10.17.1](https://dlmf.nist.gov/10.17.E1) 消去公共因子。零频单独递推 Poiseuille 阻力。
- 频率格点从 $-\lfloor N/2\rfloor$ 到 $\lceil N/2\rceil-1$。奇数长度保留左右两个最高频率。偶数长度只保存负 Nyquist 频点，实时间核使用该处**导纳的实部**。同一网络内相同血液、几何、末端负载和时间网格复用建谱结果。各出口独立保留压力偏置和动态历史。

### 时间推进

血管级 `tree_convolution` 默认为 `auto`。每周期少于 4096 步时直接累加，达到 4096 步时使用分块 FFT。`direct` 和 `partitioned` 可分别指定两种路径。两者使用同一离散权重。

[分块实现](../TreeHistory.cpp) 采用 [Gardner（1995）](https://aes.org/publications/elibrary/elibrary-page/?id=7957) 的无延迟分块思路。滞后 0 至 127 直接处理。对 $L=128,256,512,\ldots$，每收到 $L$ 个压力值，以长度 $2L$ 的 FFT 与滞后 $[L,2L)$ 的系数做线性卷积，末块按实际长度截断，结果从下一步开始叠加。这样可在 $O(N\log^2 N)$ 的每周期运算量和 $O(N)$ 的额外空间内保留全部历史。小于等于 128 步时两种路径相同。各出口使用独立计划和工作区，[FFTW 计划的创建与销毁串行化](https://www.fftw.org/doc/Thread-safety.html)。

### 输出文件

`<label>_pL.dat` 保留时间（s）和无量纲超额压力两列。乘以 $\rho\,981/10^4$ 可将第二列还原成 Pa，其中 $\rho$ 以 kg/m³ 计。每个压力步都输出，独立于 `OUTPUTNSTEP`。

原先工作目录中按截断半径命名的 `Zhat*`、`Y_*` 会在等半径出口间互相覆盖。现在文件随其他结果发布到 `outputDir`，分别命名为 `<label>_Zhat.dat`（角频率 rad/s、原始阻抗实部与虚部，后两列为 dyn·s/cm⁵）和 `<label>_Y.dat`（按时滞排列的无量纲导纳核）。普通文本运行失败时不会提前覆盖既有结果。读取旧文件名的后处理程序需要相应调整。

## 验证记录

[独立检查](../tests/structured_tree_boundary.cpp) 用未环绕的已知压力序列在 SI 单位下直接卷积，再仅给定出射不变量反求端面。涵盖倒流、初次填充、环绕、失败重试和不满整块的尾部。15 组长度从 1 到 4097，最大流量误差小于 $2.5\times10^{-17}$ m³/s。直流用逐支递推核对，非零频率用 [C++ 连分式与二端口消元](../include/eoncardio1d/StructuredTree.hpp) 对照。常规测试的最大复导纳相对差小于 $2\times10^{-14}$。另外用极短和极长的合成周期覆盖高频溢出和极低频相消。

[可复跑脚本](../tests/audit_tree_history.py) 对 [颈动脉](../input/cca_ST/cca.yaml) 和 [55 段网络](../input/jcjST55/jcjST55.yaml) 逐频核对输出并比较时间历程。以下为本机严格浮点、4 线程的[计算结果](structured-tree-results.json)。

| 检查 | 实测 |
|---|---:|
| 颈动脉前两周期超额压力 RMS 差，旧版与修复后 | 2168.00 → 338.62 Pa |
| 第 9 周期与修复前的 RMS 差 | 8.70×10⁻⁶ Pa |
| 16383 与 16384 步末周期 RMS 差，按同相位线性插值 | 3.97×10⁻⁴ Pa |
| 颈动脉直接与分块路径，9 周期最大绝对差 | 1.04×10⁻⁸ Pa |
| 55 段网络 28 个出口，分块路径末两周期最大 RMS 差 | 0.00172 Pa 以内 |
| 整网两条路径的最大采样压力、流量差 | 0.00368 Pa 以内，约 10⁻¹⁰ m³/s |
| 整网两条路径每步的出口超额压力最大差 | 0.000254 Pa 以内 |

整网常规结果每 128 步采样，流量以原有十位小数写出。差异包含非线性传播与输出舍入。分块路径在 1 和 4 线程下的 194 个输出文件逐字节相同。单出口三周期回放不含建谱、网格推进或文件 I/O，本机每周期 16384 步时耗时 102.4 → 12.9 ms，65536 步时 1557.5 → 60.4 ms。整网用时也受单元更新、线程分配和机器负载影响，不设耗时验收门槛。

在项目根目录使用启用 `HREATS_BUILD_TESTS` 的普通严格浮点构建。审查脚本需要 NumPy、PyYAML 和两组项目算例。只有复核旧起算差异时才需要另传 `--baseline` 指向修复前可执行文件。

```sh
ctest --test-dir build -R 'structured-tree-boundary|optimization' --output-on-failure
OMP_NUM_THREADS=1 build/structured-tree-boundary-check --benchmark
python3 tests/regression.py build/HREATS-TFBLAB -k test_tree_
python3 tests/audit_tree_history.py build/HREATS-TFBLAB --network --threads 4
```
