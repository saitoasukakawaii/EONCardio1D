# 1D 末梢负载与动静脉闭合小血管树

需要随灌注变化调节末梢时，请参阅[末梢血管网调节](peripheral-regulation.md)。文中列出开关、心动周期与调节时间常数的换算、可用负载和普通 1D 分叉网络示例。

本次基线为 GitHub main 的 5fe902f86646933efe977e8805a8963318662023。新增的 eon-micro 使用原生 EON::Cardio1D 的 CoupledNetwork、血管壁模型、有限体积更新和特征边界。旧 HREATS-TFBLAB 仍负责原算例。新 YAML 请用 eon-micro 运行。

## 编译与运行

需要 C++20、CMake、yaml-cpp 0.8。以下命令在仓库根目录执行。可用 EONCARDIO1D_YAML_SOURCE_DIR 指定本地 yaml-cpp 源码。Windows 可加 -G Ninja 并选用 GCC 12 以上版本。

```sh
cmake -S . -B build -DEON_LEGACY_SST=OFF -DHREATS_BUILD_TESTS=ON -DHREATS_STRICT_FP=ON -DUSE_OpenMP=OFF -DHREATS_NATIVE=OFF
cmake --build build --target eon-micro coupling-micro-check -j 4
ctest --test-dir build -R "^coupling-micro$" --output-on-failure
build/eon-micro examples/multiWK.yaml multiWK.csv
build/eon-micro examples/singleTree.yaml singleTree.csv
build/eon-micro examples/pairedTree.yaml pairedTree.csv
python tests/audit_paired_tree.py pairedTree.csv
```

最后一行仅用于原始 pairedTree 示例，需 NumPy、SciPy。随附 Windows 静态程序解压后可直接在包根目录执行 `.\eon-micro.exe examples\pairedTree.yaml run.csv`。输出路径请选新文件，已有文件会被覆盖。

## 三种模型如何选择

新增[从树生成 multiWK](fit-multiwk.md)。下表 multiWK 行描述单端配置，提供 vein 时启用双端扩展。

|配置|物理意义|状态和参数|
|---|---|---|
|[multiWK](../examples/multiWK.yaml)|一个近端电阻串联任意个储能单元，单元内 C 与串联 R 和 I 并联|每单元保存压降与惯性流量。示例采用已拟合的 8 单元，适用频段 0–50 Hz|
|[singleTree](../examples/singleTree.yaml)|Olufsen 动脉树，给定恒定远端压力|长度为 lengthRatio × r，Eh/r = fa1 exp(fa2 r) + fa3，每个叶端可加 leafR|
|[pairedTree](../examples/pairedTree.yaml)|动脉逐级分叉，叶端直接与对应小静脉相接，再逐级汇合进入 1D 静脉|一个双端口，静脉压力由静脉特征线求解。叶端无独立毛细血管阻力或交换模型|

所有配置均用 SI。R 与 Rp 单位 Pa·s/m³，C 为 m³/Pa，I 为 Pa·s²/m³，压力为 Pa，流量为 m³/s。root 和 cutoff 是半径，单位 m。血液参数与 1D 共用 blood.rho 和 blood.mu。各压力需采用同一基准。Pa0 和 Pv0 是稳态前史，Pout 是固定远端压力。

每个床的 artery 对应 1D 动脉末端 tn，vein 对应 1D 静脉起点 sn，用节点号，不能重复。外部端口应设 outletType: external 或 inlet: external。多个床可混用，每个剩余端口须提供一个 driver。驱动量等于 mean 加 amplitude 乘以周期为 solver.Period 的正弦，取步中点。control 可选 pressure 或 outflow。流量正方向始终朝 1D 域外。

闭合示例中，1 → 动脉 → 2 → 微血管床 → 3 → 静脉 → 4 → 理想容积泵 → 1。节点 1 和 4 等量抽送，泵没有自身储血。输出的静脉回流为 −Q3，瞬时床储血率为 Q2 + Q3。volume1D_m3 只包含显式 1D 血管。压力脉动可使两个端口的流量绝对值不同。示例是合成测试，未加入心腔、瓣膜或患者标定。

## 数值方法

- Guala 等（2015）式（24）为固定静脉压 RCR。令 sections 仅一项且 I=0 即可得到该模型，Rp 为 R1，R 为 R2。若使用论文参数化，可取 Rp=ρc/A，R=RT−Rp。论文取 Pven=5 mmHg，输入前须换算为 Pa。8 单元示例使用之前拟合的近端阻力与独立的测试压力。
- 多支路满足 C dp/dt=Q−q，I dq/dt=p−Rq。后向 Euler 令 D=I+hR，得到 p⁺=[hD Q⁺+CDp−hIq]/[CD+h²]。累加后使用原生 Control::impedance 特征方程。静态初值为 q=(Pa0−Pout)/(Rp+ΣR)，p=Rq。各单元压降相加，不能把每个电容当成独立向静脉回流的容腔。
- Qureshi 等（2014）式（5）、（8–9）、（16–23）、（26–27）用于双端树。α=(1+asym^(expo/2))^(−1/expo)，β=α√asym。按 α、β 的幂次缓存相同子树。每个父段先接两个子床的并联，再串联镜像静脉段。串联通过消去公共节点压力实现，平行端口流量相加。两端流量均以进入床为正，稳态 Y=G[[1,−1],[−1,1]]。
- 默认 strictMinimum 为 false，保留首次 r≤cutoff 的叶段，实际末段可小于阈值。若设为 true，则较小子支半径将低于下限时停止分叉，保留父段为叶段。两者改变总阻力。示例按实际半径用式（5）的分段幂律，先换成 cm 再换回 m。静脉长度取 14.54r，根半径大于 2 mm 时将外推原文关系。两个 Eh/r 默认各 26000 Pa，可独立修改。镜像树共享根半径和分叉率，匹配大血管的几何由用户配置。
- [频域内核](../include/eoncardio1d/StructuredTree.hpp) 中 Tree::impedance 和 Tree::paired 传入 s=i2πf，f 为 Hz。单位长度串联阻抗为 sρ I₀(x)/(A I₂(x))，x²=sρr²/μ。以修正贝塞尔函数连分式计算，零频为 Poiseuille 阻力。旧 Fortran SST 也修正了无量纲频率换回物理频率、零频除零及血液参数硬编码。EON_LEGACY_SST 默认 ON，需 Fortran 与 FFTW，关掉时仅禁用旧周期性 SST。周期网格、分块卷积、结果单位和交叉验证见[常规结构树出口](../validation/structured-tree.md)。
- 时域将论文的频域导纳用后向 Euler 卷积求积离散，权重为 Y((1−z)/dt) 的幂级数系数。前史按稳态解，计算压力相对前史的变化量。适用于非周期驱动，无周期回绕。每个双端床求解两个流量残差，雅可比为 Id−Y₀ diag(dP/dQ)，每轮重新试算完整网络。改变 dt 需重建卷积核。steps 给出预计算步数，超过即拒绝。直接历史求和每床总耗时 O(steps²)，历史空间 O(steps)，初始化另需频域递推与 FFT。当前实现适合基准验证，长程大规模计算需评估成本。

## 连接其他心脏或 0D 求解器

[Network](../include/eoncardio1d/Microcirculation.hpp) 持有 1D 和床状态。外层每次只给尚未占用的端口发送命令，以下展示一次接受步。外部 0D 可反复 trial，利用返回的 ports、outwardVolume 匹配压力与转移量，收敛后再提交。若放弃候选，请调用 rollback()。单独保存底层 1D checkpoint 不包含微循环历史。

```cpp
using namespace eon::cardio1d;
micro::Network model(cfg);
std::vector<PortCommand> c{{1,Control::outflow,-3.7e-7},
                           {4,Control::outflow, 3.7e-7}};
auto candidate = model.trial(c);
model.commit();
```

## 验证记录

Windows x64，GCC 12.2，严格浮点，关闭 OpenMP 与旧 FFTW 路径。通过 coupling-micro、coupling-network、coupling-impedance、coupling-vein。新增测试覆盖 1、2、8、37 支路，退化 RCR、复阻抗、双端直流守恒和交流导纳、混合床、拒绝重复端口、回滚与历史上限。另单独编译修正后 Fortran 频域部分，0–50 Hz 共 51 点相对 SciPy 最大误差 1.94×10⁻¹²，未联测旧 FFTW 逆变换路径。

- 单端示例直流阻抗 1.40103527452×10⁹ Pa·s/m³。8 单元与单端树在相同 1 秒示例中，出口压力 RMS 差 3.213 Pa，流量 RMS 差 0.00660 mL/s。该差值包含启动瞬态。
- 双端示例直流阻力 1.06746380250×10⁹ Pa·s/m³。2000 步共 0.8 s。独立 SciPy 用缩放贝塞尔函数、节点矩阵消元和不同积分圆重算卷积，最大端口流量差 1.46×10⁻¹⁹ m³/s，最大容积漂移 3.68×10⁻²¹ m³。该复核使用同一时间离散。
- 同一 1D 空间网格下，步长从 0.4 降至 0.2 再到 0.1 ms，相邻结果在共同步末的动脉端压力 RMS 差从 0.248 降至 0.136 Pa，静脉端从 0.0884 降至 0.0452 Pa。以上是数值自洽性检查，未复现论文整套肺循环或患者数据。
