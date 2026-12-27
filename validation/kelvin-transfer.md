# Kelvin–Voigt 直管的压力、流速、面积和壁面剪切

[管壁离散与端面边界](../docs/kelvin-voigt.md)基于 [Alastruey 等（2011）式 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)。[回归脚本](../tests/kelvin_harmonics.py)核对线性化壁律和完整的边值问题。该算例是合成小信号测试，不能代替实验网络对照。

### 独立参考解

在静止圆管附近，写 $a=(A-A_0)/A_0$，用 $\exp(i\omega t)$ 表示谐波。令 $c_0^2=2Eh/(3\rho R)$，$C_v=2\phi h/(3\rho R)$，流体阻尼 $f=8\mu/(\rho R^2)$。可直接从连续性、动量方程与线性化薄壁关系得到

$$
 i\omega a+\partial_x U=0,\quad
 (i\omega+f)U=-\frac{1}{\rho}\partial_x P,\quad
 P=\rho\underbrace{(c_0^2+i\omega C_v)}_{c_*^2}a .
$$

在[弹性直管解析解](axial-harmonics.md)中代入复波速 $c_*$，即得 $k=\omega\sqrt{1+f/(i\omega)}/c_*$ 和 $Z_0=\rho c_*\sqrt{1+f/(i\omega)}/A_0$。末端阻抗 $Z_L=R_1+R_2/(1+i\omega C R_2)$ 作用于总压。由给定入口谐波流量计算

$$
 \widehat Q_L=\frac{\widehat Q_\mathrm{in}}{\cos(kL)+i(Z_L/Z_0)\sin(kL)},\quad
 \begin{pmatrix}\widehat P(x)\\\widehat Q(x)\end{pmatrix}
 =\begin{pmatrix}\cos\theta&iZ_0\sin\theta\\i\sin\theta/Z_0&\cos\theta\end{pmatrix}
 \begin{pmatrix}Z_L\\1\end{pmatrix}\widehat Q_L,\qquad \theta=k(L-x).
$$

$\widehat U=\widehat Q/A_0$，$\widehat{\mathrm{WSS}}=\rho R f\widehat U/2$。比较面积时先去掉 $A_0$。另将同点压力与面积的幅值比对照离散复模量 $\rho[c_0^2+C_v(1-\exp(-i\omega\Delta t))/\Delta t]$。这里使用求解器所有输出步。仅保留每周期 128 次采样时，截断和混叠会使这个局部检查出现超过 $10^{-4}$ 的相对差。

### 配置和结果

取 $L=0.24$ m、$R=3$ mm、$h=0.3$ mm、$E=600000$ Pa、$\rho=1060$ kg/m³ 和 $\mu=0.004$ Pa·s。末端 $R_1=1.4\times10^8$、$R_2=3.5\times10^8$ Pa·s/m³、$C=4\times10^{-10}$ m³/Pa。入口叠加 2 和 8 Hz 正弦，流速幅值分别为 0.0003 和 0.00015 m/s，按分段线性流量的步平均驱动。采用 `exponential_mean` 三元 Windkessel、MC 重构、每周期 $32M$ 步，运行 8 周期。末三周期使用 `roundtrip` 和 `output_cycle_end` 记录，每个网格使用实际采样坐标。相位没有拟合。

各行列出末周期三个测点、四种观测量、两个谐波合计 24 个复幅值中最大的 $100|\widehat y_\mathrm{num}/\widehat y_\mathrm{ref}-1|$。两种壁黏度中 3000 Pa·s 来自硅胶试验的测量均值，6000 Pa·s 用于数值敏感性检查。

|单元数|3000 零梯度 %|3000 内部梯度 %|6000 零梯度 %|6000 内部梯度 %|
|---:|---:|---:|---:|---:|
|20|4.413|1.230|11.354|3.344|
|40|2.807|0.730|6.547|1.696|
|80|1.784|0.389|4.068|0.848|
|160|1.158|0.198|2.637|0.420|
|320|0.782|0.099|1.782|0.207|

320 格下，3000 Pa·s 的最大绝对相位差由 0.1501° 变为 0.00614°，6000 Pa·s 由 0.5091° 变为 0.0220°。20 组计算中相邻两周期的最大相对 L² 差低于 $3.4\times10^{-6}$，复模量局部相对差低于 $6\times10^{-9}$。

[单元与网络测试](../tests/kelvin_voigt.cpp)另行检查端面动量和功、分叉总压、反流、已提交状态及两个不等长子步的历史。三段不等径分叉使用非零节点阻力，以中心差分检查固定场和时间窗方向导数。固定场状态导数误差以 $\max(10^{-9},|d_\mathrm{FD}|)$ 归一化，本机严格浮点最大值 $3.28\times10^{-8}$。

### 复算

默认 CTest 执行 3000 Pa·s 下前四档网格，完整复算同时保留每个复幅值的实部、虚部、振幅误差和相位误差。Python 脚本只需标准库。

```sh
ctest --test-dir build -R 'kelvin|axial-harmonics|coupling-network|coupling-cell-residual' --output-on-failure
python3 tests/kelvin_harmonics.py build/HREATS-TFBLAB --full --out build/kelvin-transfer.json
```
