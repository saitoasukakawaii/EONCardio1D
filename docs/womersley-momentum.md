# 时变速度剖面、动量通量与壁面剪切应力

本文描述常规弹性动脉算法。夹层路径保留单位动量修正系数，仅可单独使用[速度历史驱动的壁面源项](../validation/dissection/zielke.md)。

把以下字段合并到常规弹性动脉算例。保留原有的周期、边界和其他设置。

```yaml
write_results: [A, Q, U, C, UVar, M2, FQ, WSS, Friction]
solver:
  momentum_profile: womersley
  wall_friction: womersley
  Ccfl: 0.5
```

| `momentum_profile` | `wall_friction` | 行为 |
|---|---|---|
| `plug` 或省略 | `quasi_steady` 或省略 | 保留原有通量和摩擦 |
| `womersley` | `womersley` 或省略 | 用同一份速度历史计算动量通量、非定常摩擦和 WSS |
| `womersley` | `quasi_steady` | 复现仅修正动量通量的版本，摩擦和 WSS 由 `gamma_profile` 决定 |

已设 `momentum_profile: womersley` 的旧文件现在默认启用非定常壁面项。该模式包含稳态阻力，忽略 `gamma_profile`，禁止在 `plug` 下单独启用。初始历史对应初始平均速度下的充分发展稳态。慢模态可能跨越多个周期，分析周期解前应比较相邻周期的波形。

[沿程双频验证](../validation/axial-harmonics.md)从入口流量和 WK3 阻抗独立计算三个截面的压力、速度与壁面剪切应力，列出 2 Hz、8 Hz 的幅值及相位误差。

## 运行与输出

使用文末构建的可执行文件，在独立目录运行[双谐波直管](../input/womersley/tube.yaml)。

```sh
root="$PWD"
run_dir=$(mktemp -d)
cp input/womersley/tube.yaml input/womersley/velocity.txt "$run_dir/"
(cd "$run_dir" && "$root/build-wom/HREATS-TFBLAB" -i tube.yaml)
echo "$run_dir/results"
```

顶层 `write_results` 控制普通文本输出。每行依次为时间（s）、轴向坐标（m）和单元中心的瞬时值。省略此列表时，以下字段中只有 `WSS` 随原有六项输出。HLL 界面通量另用半步左右状态计算，含数值耗散。

| 字段 | 物理意义 | 单位 |
|---|---|---|
| `WSS` | 流体作用于管壁的有符号轴向剪切应力 $\tau_w=-\mu\,\partial_r u\vert_R$ | Pa |
| `Friction` | 壁面作用于流体的瞬时流量源项 $S_Q=-2\pi R\tau_w/\rho$ | m³/s² |
| `UVar` | 截面速度方差 $D=\langle(u-U)^2\rangle$ | m²/s² |
| `M2` | 对流动量通量 $\int_A u^2\,dA=Q^2/A+AD$ | m⁴/s² |
| `FQ` | 面积与流量守恒方程中的动量通量 $M_2+\Phi(A)$ | m⁴/s² |

正 WSS 沿血管起点到终点方向，对应负的 `Friction`。流量推进使用步内平均源项，不能用末时刻的 `Friction` 直接代替。`M2` 乘以密度 $\rho$ 是轴向对流动量流率（N）。

41 单元算例输出第 9 周期管中截面的时间序列。在 $t=2.7334526275$ s，平均速度仍为 $+2.13\times10^{-4}$ m/s，WSS 已为 $-0.843$ Pa，瞬时源项为 $+2.00\times10^{-5}$ m³/s²，`M2` 为 $6.66\times10^{-8}$ m⁴/s²。查看 `tube_U.dat` 与 `tube_WSS.dat` 即可比较流速和剪切应力过零的时刻。

## 同一剖面的动量与剪切

每个单元以 $U=Q/A$ 驱动局部圆管的逆 Womersley 解。令 $R_0=\sqrt{A_0/\pi}$，$R=\sqrt{A/\pi}$，$\nu=\mu/\rho$，$x=r/R$。参考半径决定黏性扩散时间，当前半径决定壁面梯度的空间尺度。该近似忽略局部半径变化对径向扩散算子的影响。

对简谐流，令 $z^2=i\omega R_0^2/\nu$。[归一化速度剖面](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705803/)与[壁面导数](https://leifh.folk.ntnu.no/teaching/tkt4150/._main023.html)对应的传递函数为

$$
H(x)=\frac{I_0(z)-I_0(zx)}{I_2(z)},\qquad
G=-H'(1)=\frac{zI_1(z)}{I_2(z)}
=4+2\sum_j\frac{z^2}{p_j+z^2}.
$$

取 $\lambda_j$ 为 $J_2$ 的正零点，$p_j=\lambda_j^2$。在面积测度 $2x\,dx$ 下，$f_j=J_0(\lambda_j x)/J_0(\lambda_j)-1$ 零均值、两两正交，平方范数为 $p_j/4$。对 $H-1$ 投影得到系数 $-4/(z^2+p_j)$。对每个精确极点取权重 $a_j=4/p_j$，记 $b_j=p_j a_j/2$。用局部历史变量 $w_j$ 将频域关系改写为

$$
\dot w_j=\frac{\nu p_j}{R_0^2}(U-w_j),\qquad
D=\sum_j a_j w_j^2,\qquad
F_Q=\frac{Q^2}{A}+AD+\Phi(A),
$$

$$
g=4U+\sum_j b_j(U-w_j),\qquad
\tau_w=\frac{\mu}{R}g,\qquad S_Q=-2\pi\nu g.
$$

因此无需重放前一周期，也无需除以流量。稳态下 $D=U^2/3$，$\tau_w=4\mu U/R$，$S_Q=-8\pi\nu U$。回流过零时 $D$ 和 $\tau_w$ 都可以非零。

壁面梯度对快速模态更敏感。非定常方案保留前 10 个精确极点，对序号 11–27、28–75、76–235、236 至无穷的四组离散测度 $\sum_j (4/p_j)\delta_{1/p_j}$ 各作六点高斯求积。每组用求积节点的倒数作为有效极点，正权重作为 $a_j$，继续用 $b_j=p_j a_j/2$。动量和壁面共用这 34 个模态。兼容选项 `quasi_steady` 保留原有 32 个精确极点和两个尾部节点。

## 非定常壁面源项的推进

设一个预测步或整步时长为 $\Delta t$，$s_j=\nu p_j\Delta t/R_0^2$，$\eta_j=1-e^{-s_j}$，$\ell_j=\eta_j/s_j$，$r_j=1-\ell_j$。对步内线性变化的平均速度做指数积分，小 $s_j$ 处使用级数。令 $\Delta U=U_1-U_0$，有

$$
w_{j1}=w_{j0}+\eta_j(U_0-w_{j0})+r_j\Delta U,\qquad
\bar g=B+C\Delta U,
$$

$$
B=4U_0+\sum_j b_j\ell_j(U_0-w_{j0}),\qquad
C=2+\sum_j b_j r_j/s_j .
$$

令 $A_1=A_{\rm old}+\Delta A$，$k=2\pi\nu$，$\Delta Q_{\rm free}$ 为对流、压力和几何项给出的流量增量。联立壁面源项与 $Q_1=A_1 U_1$，在每个单元内直接求解

$$
\Delta U=\frac{\Delta Q_{\rm free}-U_0\Delta A-k\Delta t B}
{A_1+k\Delta t C},\qquad
\Delta Q=\Delta Q_{\rm free}-k\Delta t\,\bar g .
$$

这样快速模态隐式参与流量更新，稳态黏阻只计算一次。半步预测与整步更新都从同一份旧历史出发，半步只提供临时剖面。整步状态通过检查后才提交对应的历史。界面两侧分别限制重构 $D$，相邻单元共用守恒通量。

## 特征速度与适用范围

齐次通量对面积、流量求导时固定局部历史。令 $c^2=\Phi'(A)$，流体子块和传播特征值为

$$
J=\begin{pmatrix}0&1\\ c^2+D-U^2&2U\end{pmatrix},\qquad
\lambda_\pm=U\pm\sqrt{c^2+D}.
$$

壁面项是局部源项，历史变量没有空间通量，增广系统其余特征值为零。边界在固定半步 $D$ 下使用 $U\pm I$，其中 $dI/dA=\sqrt{c^2+D}/A$，积分常数沿用原边界参考波速。输出通道 `C` 继续表示管壁本构波速 $c$。

自适应步长受 $\max_i(|U_i|+\sqrt{c_i^2+D_i})$ 和稳态阻力时间尺度限制。在非定常模式下，步初和试算后的单元面积均须满足 $\Delta t\le A/(8\pi\nu)$，半步预测按自身时长检查。启动时取 `Ccfl` 与 0.2 的较小者。固定步长仍须通过稳定性检查。若预测面、边界星状态或更新状态违反亚临界条件、面积正性或局部 Courant 数上限 1，会报错停止。可减小 `Ccfl` 或增大固定步数。没有自动回退重试。急剧变化的流动可能需要比稳定性上限小得多的步长才能准确解析 WSS。

适用于正黏度、静态外压的亚临界弹性动脉常规同步求解。全网采用压力平衡重构、双侧 HLL 波速界和半步入口波形，推荐在每根血管上设置 `reconstruction: mc`。常规 WK3 出口可用。分叉采用原节点的质量和总压条件。外部耦合端口、心脏模型、狭窄节点、JRS、静脉、袖带、黏弹性、输运、Windkessel 标定和其他 `solver.scheme` 不支持此模式。局部圆管剖面不能解析分叉处的三维二次流或周向 WSS 分布。

## 可复现检查

在 EONCardio1D 目录运行。Python 回归需要 PyYAML，独立频域测试还需要 NumPy 和 SciPy，缺少时该项会标为跳过。

```sh
cmake -S . -B build-wom -DCMAKE_BUILD_TYPE=Release -DHREATS_BUILD_TESTS=ON \
  -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DUSE_OpenMP=OFF \
  -DUSE_TRANSPORT=OFF -DUSE_ADIOS2=OFF
cmake --build build-wom --target HREATS-TFBLAB womersley-momentum-check womersley-wall-check
ctest --test-dir build-wom -R '^womersley-' -V
python3 -B tests/regression.py build-wom/HREATS-TFBLAB -k womersley -v
```

以下是 macOS 严格浮点构建的实测结果。局部收缩性和有限算例的稳定性检查不能推出一般网络的全局稳定性。

### 壁面响应与耗散

- 在 Womersley 数 $\alpha=1,5,15.66,40,100,300,1000$ 上，壁面复增益与贝塞尔解的最大相对误差为 $1.03\times10^{-4}$，相位误差不超过 $0.0058^\circ$。另用解析压差驱动单元，分别以每周期 128、512、2048 步联立求解速度和剪切。各频率误差均随加密减小，最细步长下 WSS 的最大绝对误差约为对应解析振幅的 0.011%。
- 固定 $A/A_0=0.5,0.8,1,1.2,2$，每种面积取 41 个步长，覆盖阻尼上限及向下九个数量级。对无外力的 35 维局部更新矩阵，在 $U^2+(A_0/A)\sum_j a_j w_j^2$ 对应的范数下，205 组收缩性检验均通过。
- 在半径 0.1 mm 的等截面管中突然撤去维持抛物线流动的压差，以 $J_0$ 零点级数作为独立参考。在一个扩散时间内从 8 步加密到 512 步，离散能量逐步下降，无虚假回流。四个采样时刻的 $U/U_0$ 最大误差从 0.0271 降至 $5.94\times10^{-6}$，$R\tau_w/(\mu U_0)$ 最大误差从 0.339 降至 $3.46\times10^{-4}$。

### 动量平衡与回流波形

单频单位幅值参考在 $\alpha=1,5,15.66,40$ 和相位 $0,\pi/4,\pi/2$ 上检查速度方差，最大绝对误差为 $1.64\times10^{-8}$。用实际边界通量中心差分检查正流、零流与回流时的特征速度，最大误差为 $3.93\times10^{-11}$ m/s 以内。五单元算例独立检查半步重构、HLL 界面、两端通量及壁面源项，单步积分动量残差绝对值约为 $2.12\times10^{-22}$ m⁴/s。

Python 测试把上述 41 单元算例的末周期平均速度重采样为 4096 个等距时刻，用频域剖面和 128 点 Gauss–Legendre 求积对 $u^2$ 积分，用壁面导数求 WSS。`M2`、`UVar` 和 `WSS` 的相对 $L^2$ 误差分别约为 $1.15\times10^{-6}$、$8.57\times10^{-6}$ 和 $1.72\times10^{-4}$。这一检查使用求解器给出的平均速度和面积，只检验剖面闭合。

### 网格、时间步与网络

C++ 双谐波直管测试采用解析入口，持续 9 个周期，管中流量过零 17 次。每周期在相同的 32 个时刻比较管中速度和 WSS。

| 单元数 | 目标 CFL | 峰值单元 Courant 数 | 最小 $A/A_0$ | 最大累计体积误差 / 初始体积 |
|---:|---:|---:|---:|---:|
| 10 | 0.50 | 0.5024 | 0.9426 | 1.10e-15 |
| 20 | 0.50 | 0.5022 | 0.9424 | 1.02e-15 |
| 40 | 0.50 | 0.5021 | 0.9423 | 1.66e-15 |
| 40 | 0.85 | 0.8563 | 0.9423 | 1.11e-15 |

在 CFL 0.5 下，相邻网格的最大速度差从 8.79e-4 降至 2.49e-4 m/s，最大 WSS 差从 0.01066 降至 0.00293 Pa。40 单元时改变 CFL 的最大速度差为 4.66e-5 m/s，最大 WSS 差为 0.00333 Pa。

额外的长时检查沿用 `input/cca`、`input/ibif_taper` 和 `input/ibif` 的原始网格和周期数，设置 `momentum_profile: womersley`，每 25 步采样。三个算例在 CFL 0.9 下分别完成 9、10 和 27 个周期。另以 CFL 0.5 重跑 `ibif`。在最后一个周期的共同时间区间内，以三次样条插值到 2000 个等距时刻，比较两次的血管中点 WSS。以 CFL 0.5 为参考，母支和两根子支的相对 $L^2$ 差分别为 0.00616% 和 0.01665%。
