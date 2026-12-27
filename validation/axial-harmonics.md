# 入口体积与沿程波传播

[入口测试](../tests/inlet_sampling.cpp)检查已注入的体积。[双频传播测试](../tests/axial_harmonics.py)从磁盘写入流量，运行常规求解程序，再读取三个截面的压力、平均流速和壁面剪切应力。参考解只用材料、几何、入口和 WK3 负载计算。所有波形都是合成信号。

## 文件入口采样

常规求解器的入口血管段支持 `inlet_sampling`。求解时的时钟统一指向步末 $t_n$，步长记为 $\tau$。

|选项|取值|适用范围|
|---|---|---|
|`automatic` 或省略|Womersley 及 MC 静脉取中点，其他情况取步末|保留原有默认行为|
|`end`|$t_n$|文件入口 Q、P、u、A|
|`midpoint`|$t_n-\tau/2$|文件入口 Q、P、u、A|
|`mean`|$\int_{t_n-\tau}^{t_n} Q(t)\,dt/\tau$|时间严格递增的文件流量入口 Q|

选择 `mean` 时，按每个文件时间点分段积分。末点早于周期末时，线性接回初值。文件同时提供周期起点和终点且数值不同时，保留两侧极限。常数文件可以只写一行。该设置只控制普通文件边界，不能给心脏、外部耦合端口、内部节点或独立的激波求解器使用。示例见[变径脉冲输入](../input/kelvin-voigt/taper.yaml)。

在一支封闭末端的管内，每毫秒给定两个底宽 20 µs、峰值分别为 $4\times10^{-5}$ 和 $-10^{-5}$ m³/s 的三角脉冲。125 µs 固定步长的步末和中点都落在脉冲以外，两种点采样均得到零。按步积分后，固定步长 32 步和自适应 11 步均得到四周期净注入量 $1.2\times10^{-9}$ m³。管内容积变化与实际输入量之差小于 $10^{-21}$ m³。按步积分不能恢复时间步以内的峰值或传播细节。

## 频域独立解

采用[频域血流动力学模型的式（4）至（9）](https://onlinelibrary.wiley.com/doi/full/10.1002/cnm.70104)。半径 $R=3$ mm，壁厚 0.3 mm，长度 $L=0.24$ m，杨氏模量 600 kPa，泊松比 0.5，密度 1060 kg/m³，动力黏度 0.004 Pa·s。令 $A_0=\pi R^2$，$\nu=\mu/\rho$。入口流量为

$$
Q_\mathrm{in}=0.003 A_0 (\sin(4\pi t)+0.5\sin(16\pi t)).
$$

取 $\exp(i\omega t)$ 约定，$c_0=\sqrt{Eh/[2(1-\sigma^2)\rho R]}$，$\lambda=i^{3/2}R\sqrt{\omega/\nu}$，$F=2J_1(\lambda)/[\lambda J_0(\lambda)]$。Womersley 壁摩擦取 $D=i\omega F/(1-F)$，准稳态对照取 $D=8\nu/R^2$。这里 $D$ 是线性阻尼率，区别于数值程序的速度方差。相应地

$$
g=\sqrt{1+D/(i\omega)},\quad \kappa=\omega g/c_0,\quad Z_0=\rho c_0 g/A_0,\quad Z_L=R_1+R_2/(1+i\omega C R_2).
$$

取 $R_1=1.4\times10^8$、$R_2=3.5\times10^8$ Pa·s/m³，$C=4\times10^{-10}$ m³/Pa。数值出口采用 `wk3_integration: exponential_mean`。对于 $d=L-x$，向下游为正流向，令 $a_d=\cos(\kappa d)$、$b_d=i\sin(\kappa d)$。各量复振幅为

$$
\hat Q_L=\frac{\hat Q_\mathrm{in}}{a_L+b_LZ_L/Z_0},\qquad
\hat P=(a_d Z_L+b_d Z_0)\hat Q_L,\qquad
\hat U=(a_d+b_d Z_L/Z_0)\hat Q_L/A_0,\qquad
\hat\tau_w=\rho R D\hat U/2.
$$

参考解通过贝塞尔级数求 $F$，用独立的 SciPy 数值固定两个频率的参考点。数值解从静止开始计算 8 个周期，每周期均匀输出 128 个相位，以第 8 周期对 2、8 Hz 直接作离散傅里叶投影。在实际单元中心计算解析值，不平移波形。每次比较包含 3 个截面、3 个物理量、2 个频率。下表前三列为 $|\hat y_\mathrm{num}/\hat y_\mathrm{ref}-1|$ 的最大值，最后一列为最细网格最大绝对相位误差。

|模型和入口采样|20 格 / 640 步每周期|40 格 / 1280 步|80 格 / 2560 步|80 格相位误差|
|---|---:|---:|---:|---:|
|准稳态、步末|2.3336%|1.0608%|0.5085%|0.29031°|
|准稳态、中点|0.8057%|0.2002%|0.0502%|0.00906°|
|准稳态、步内平均|0.8150%|0.2025%|0.0507%|0.00906°|
|Womersley、自动中点|0.8198%|0.2033%|0.0501%|0.01646°|

在准稳态模型中，步末与中点之间的相位差符合 $180 f\tau$ 度，最大偏差 0.000533°。最后三个周期的相邻波形相对 L² 差均小于 $2.32\times10^{-6}$。另有两个配置检查默认行为与显式采样选项的输出逐字节一致。此对照只验证小振幅、均匀弹性管和两种频率。网格、步长和入口文件同时加密。

## 复算

从项目根目录执行。只需要 Python 标准库。`--keep` 目录中的算例子目录应为新路径。JSON 中保存复振幅的实部、虚部和各通道误差。

```sh
cmake --build build --target HREATS-TFBLAB inlet-sampling-check
ctest --test-dir build -R '^(inlet-sampling|axial-harmonics)$' --output-on-failure
python3 tests/axial_harmonics.py build/HREATS-TFBLAB --keep build/axial --out build/axial.json
```
