# 弹性动静脉的特征重构

窄脉冲传播、亚临界弹性静脉或变径静止平衡可试用 `network[].reconstruction: characteristic_csl`。B1 单脉冲在 1000 格时的无黏压力相对 L² 误差从 MC 的 17.60% 降至 1.11%。37 段体外网络的最差实验流量误差仍为 25.66%。[Boileau 原始 MC 结果](boileau-results.md)和默认算法均保留。

```yaml
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, scheme: legacy}
network:
  - {label: aorta, sn: 1, tn: 2, L: 0.2, M: 80, R0: 0.012,
     E: 700000, h0: 0.0012, Pd: 10665.7909932, inlet: external, outletType: external,
     reconstruction: characteristic_csl, wellBalancedArtery: true}
```

此段配置供 `CoupledNetwork` 的外部端口使用。对静脉指定 `vesselType: vein`，设置 `Pd: 0`、`Pinit` 和 `K` 或弹性参数，省略 `wellBalancedArtery`。非输运构建中动脉默认 `legacy`，静脉默认 `mc`。新选项限静态外压、弹性管壁和亚临界 Hancock 路径，不支持输运、袖带、动态加压、黏弹性管壁、Womersley 及激波专用格式。命令行自动采样入口时使用步中值。

## 数值方法与适用范围

[实现](../../include/eoncardio1d/CharacteristicReconstruction.hpp)将 [Tanaka 等的 CSL5 标量积分式（29）至（34）](https://arxiv.org/pdf/1702.08521) 用于已有的 MUSCL–Hancock 预测器。设 $l_l,l,r,r_r$ 为连续五个单元均值之差，$l,r$ 位于目标单元两侧。对一个局部特征速度 $\lambda$，令 $\nu=\lambda\Delta t/\Delta x$、$z=\operatorname{sgn}(\lambda)/2-\nu$，无限制增量为

$$
s=\frac{l+r}{2}+\frac{z(r-l)}{3}
 +(z^2-\tfrac94)\left[
  \frac{l_l+r_r-l-r}{24}+\frac{z(r_r-l_l-3(r-l))}{60}\right].
$$

线性匀速时，出流面时间平均对应 $\bar f_i+\operatorname{sgn}(\lambda)(1-|\nu|)s/2$。该形式在 $|\nu|=1$ 时无需除以零。对血流方程，在本单元固定特征方向，分别投影 $\Delta Q-\lambda_\mp\Delta A$，取 $\lambda_\pm=u\pm c$，再合回面积与流量。压力重构时以 $A\,\Delta p/(\rho c^2)$ 代入面积增量。静脉使用自身的非单调波速函数，两类血管均保留原有非线性半步预测、HLL 通量、壁律和源项。标量插值精确到四次多项式，不能据此推断整个非线性格式为五阶。

- 内部先限制在 MC 允许的区间。仅在三组二阶差分方向、大小一致时，参考 [Suresh 与 Huynh 的 M4 判据](https://doi.org/10.1006/jcph.1997.5745)和 [Sekora 与 Colella 式（49）](https://arxiv.org/pdf/0903.4200)放宽极值处的范围。首尾单元从管内取两个差分做单边限制，次首、次尾用特征 MC，少于三格时增量为零。模板不跨分叉。
- [方向导数](../../include/eoncardio1d/CharacteristicTangent.hpp)与原始重构使用同一限幅表达式。正常方向求导和冻结分支的 Krylov 线性化分别检验，端口和分叉的局部列覆盖第三格。全局雅可比在切换点未必存在。
- 标量方波走完一个周期，六种 Courant 数下最大越界 $3.72\times10^{-6}$，总变差最大增量 $7.44\times10^{-6}$。这里没有严格 TVD 或正性保持保证。动静脉变径管静止 200 步，最大相对面积漂移分别为 $1.96\times10^{-15}$ 和 $1.08\times10^{-15}$ 以下。[测试源码](../../tests/characteristic_reconstruction.cpp)另含静脉波速分支、回滚及局部时间步检查。

## 独立的动脉与静脉简单波

### Boileau B1 无黏动脉

依据 [Sherwin 等（2003）的非线性特征变量](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Sherwin%20J%20Eng%20Math%202003.pdf)，右行简单波满足 $u=4(c-c_0)$ 和 $A=A_0(1+u/(4c_0))^4$。在激波形成前求 $\tau=t-x/(c_0+5u/4)$ 与 $u=Q_\mathrm{in}(\tau)/A$ 的不动点。这里 $Q_\mathrm{in}=10^{-6}\exp[-10^4(\tau-0.05)^2]$ m³/s。波前之外取静息值，入口在 0 s 的极小尾项约 $1.4\times10^{-17}$ m³/s，0.13 s 之后按零处理。

[标准库参考程序](simple_wave.py)在每个单元内分别用六点、两段六点 Gauss–Legendre 积分求 $A,Q$ 的均值，两种积分所得相对 L² 差须小于 $10^{-10}$。与原生输出一致，从平均面积计算压力。下表为 0.1、0.3、…、1.5 s 八个空间剖面中的最大相对 L² 误差，单位为 %，Courant 数上限 0.64。末列是 1.5 s 压力峰相对偏差。

|单元|MC 压力|特征压力|MC 流量|特征流量|特征峰值偏差|
|---:|---:|---:|---:|---:|---:|
|1000|17.603|1.105|17.608|1.105|−1.091|
|2000|4.988|0.0537|4.990|0.0537|−0.0374|
|4000|1.271|0.00647|1.272|0.00647|+0.00182|

[21 次计算](simple-wave.json)还覆盖反向传播、0.2 至 0.98 的 Courant 数以及精确入口时间平均。1000 格的特征压力误差在步中采样下最大为 2.175%，在 0.64 改用精确入口平均为 1.147%。1.8 s 另查脉冲离开后的残压。工程回归限制见 `suite()`，与下文作者离散解的误差分开。

### 可塌陷静脉

按 [Spilimbergo、Toro 与 Müller（2021）](https://doi.org/10.4208/cicp.OA-2020-0132) 的静脉公式，$r=A/A_0$，$p-p_\mathrm{ext}=K(r^{10}-r^{-3/2})$。取 $K=40$ Pa、$p_\mathrm{ext}=200$ Pa、$\rho=1060$ kg/m³、管长 0.1 m、参考半径 0.01 m。静息面积为 $A_*=r_*A_0$，令 $z=\log(A/A_*)$。用于[静脉测试](../../tests/venous_simple_wave.cpp)的脉冲和初始状态为本项目设计。

$$
c(z)=\sqrt{K(10r^{10}+1.5r^{-3/2})/\rho},
\qquad u(z)=\int_0^z c(s)\,\mathrm ds,\quad r=r_*\exp(z).
$$

时间以 $L/c(0)$ 为单位。入口在 $[0.04,0.50]$ 施加 $z=a\sin^4(\pi(t-0.04)/0.46)$，其他时刻为静息状态。用 $d(u+c)/dz$ 的界检查特征不相交，二分求发射时刻，以独立八点积分求速度和单元平均。对照 0.3、0.6、0.9 三个时刻的面积扰动与流量，不调用生产壁律。40、80、160 格依次加密并在 160 格交换两端，四组共 32 次。下表为 160 格正向传播的最大相对 L² 误差，单位为 %。

|静息面积比|幅值 $a$|MC 面积扰动|特征面积扰动|MC 流量|特征流量|
|---:|---:|---:|---:|---:|---:|
|0.50|+0.080|0.4814|0.0638|0.4864|0.0634|
|0.50|−0.080|0.5194|0.0524|0.5132|0.0512|
|1.32|+0.012|0.4768|0.0348|0.4909|0.0348|
|1.32|−0.012|0.5514|0.0487|0.5316|0.0470|

## 公开数据交叉核对

使用 [Boileau 等（2015）](https://doi.org/10.1002/cnm.2732) 的[作者数据 v1](https://doi.org/10.6084/m9.figshare.1586944.v1)及[原有输入和检查](boileau-results.md)。只改变重构选项。[逐个测点结果](boileau-csl.json)含原始输出哈希。B1 对作者 FVM、DCG 的 16 组压力对照，最大相对 L² 误差如下。两种参考均为离散解，不能据此判断解析精度极限。

|单元|MC 无黏|特征无黏|MC 有黏|特征有黏|
|---:|---:|---:|---:|---:|
|1000|17.885%|1.812%|17.623%|2.081%|
|2000|5.237%|0.950%|5.020%|0.953%|
|4000|1.755%|0.917%|1.648%|0.900%|

B1 中细网格最大的相对差从 4.1705% 降至 0.2243%。原 MC 粗网格两项超过 15% 的记录仍在。B2–B6 下列误差均用最细网格，压力与流量列为各测点最大 RMS，网格差取中细网格最大相对 L²。单位均为 %。网格加密时 CFL 控制的步长也在变。

|算例与参考|特征压力|MC 流量|特征流量|MC 网格差|特征网格差|
|---|---:|---:|---:|---:|---:|
|B2 颈总动脉三维|0.313|0.349|0.349|0.285|0.00186|
|B3 胸主动脉三维|1.306|1.748|1.748|0.151|0.00440|
|B4 分叉三维|0.486|1.176|1.182|0.042|0.00037|
|B5 37 段体外实验|3.774|25.660|25.664|0.128|0.00515|
|B5 作者 FVM|0.101|0.305|0.317|0.128|0.00515|
|B6 ADAN56 作者 FVM|0.118|0.220|0.241|0.257|0.06400|

B2、B3 的入口至出口压差 RMS 分别从 4.219%、6.482% 降至 4.166%、6.451%。B4 分叉的最大流量 RMS 略升，B5、B6 与作者 FVM 的最大流量误差也有所增加。B5 胸主动脉 II 与实验的差异远大于重构影响，管壁黏性另见[独立试验](../../docs/kelvin-voigt.md)。以上测试用于数值验证，不代表人体生理或医疗用途的验证。

## 复算

在项目根目录执行。`build-literature/derived.zip` 的获取、固定内容摘要和 CMake 配置见[基准复算步骤](boileau-results.md#复算)。`build` 为启用 `HREATS_BUILD_TESTS` 的项目构建目录。

```sh
s=validation/literature
b=build-literature
cmake --build "$b" --target literature-published-network literature-single-pulse
python3 "$s/simple_wave.py" "$b/literature-single-pulse" --full > "$b/simple-wave.json"
python3 "$s/boileau_suite.py" "$b/derived.zip" "$b/csl" --build "$b" \
  --reconstruction characteristic_csl > "$b/boileau-csl.json"
python3 "$s/boileau_suite.py" "$b/derived.zip" "$b/csl" \
  --reconstruction characteristic_csl > "$b/boileau-csl-audit.json"
cmp "$b/boileau-csl.json" "$b/boileau-csl-audit.json"
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure -R 'simple-wave|characteristic-reconstruction|native-(reconstruction-tangent|junction-correction|frozen-coupling)'
```
