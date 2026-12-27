# 双腔与分支的非定常层流摩擦

在[单段](../../input/dissection/paired.yaml)或[分支](../../input/dissection/branched.yaml)算例的 `solver` 中增加 `wall_friction: zielke`。给定正的动力黏度 `blood.mu`。默认 `quasi_steady` 仍按各管的 `gamma_profile` 计算阻力。`zielke` 包含稳态阻力，省略 `gamma_profile` 即可。显式给出的剖面参数仍要通过输入校验，在默认圆管模式下对结果没有影响。可选的[非圆截面响应](section-kernel.md)用 `wall_kernel` 覆盖该血管的参数，此时省略 `gamma_profile`。

单段 `paired.csv` 附加 `WSS_T_Pa`、`WSS_F_Pa`，网络 `fields.csv` 附加 `WSS_Pa`。C++ 网络采样用 `NetworkSample::wallShear`，未启用时为空。正值表示流体沿血管正向作用于壁面。流量过零时剪切应力可能非零。单段 C++ 调用时给 `Segment::drag` 置零，在初始化时构造一份 [ZielkeFriction](../../include/eoncardio1d/DissectionFriction.hpp)，每次 `advance` 传入同一实例。

## 方程与积分

[Zielke (1968)](https://doi.org/10.1115/1.3605049) 用平均流速的变化历史表示瞬变层流剪切应力。这里采用[圆管谐波剖面](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705803/)的等价极点形式，复用[常规动脉算法的 34 个模态与步内解析积分](../../docs/womersley-momentum.md)。设 $R_0=\sqrt{A_0/\pi}$，$R=\sqrt{A/\pi}$，$U=Q/A$，$\nu=\mu/\rho$。对每个单元、每一腔分别计算

$$
\dot w_j=\nu p_j(U-w_j)/R_0^2,\quad
g=4U+\sum_j b_j(U-w_j),\quad
\tau_w=\mu g/R,\quad
S_Q=-2\pi\nu g.
$$

初值取 $w_j=U(0)$，对应初始流量已经充分发展的假设。稳态极限 $S_Q=-8\pi\nu U$ 与 `gamma_profile: 2` 一致。默认准稳态的 `gamma_profile: 9` 则给出 $-22\pi\nu U$。比较这两项可以分辨稳态阻力改变和速度记忆的影响。

默认压力重构下，两个 SSPRK2 阶段均先算不含壁面阻力的通量与源项。配合[总压重构](total-head.md)时，平衡迹包含稳态半格压降，并在积分前补回点阻力。预测用第一阶段，校正用两阶段的平均。各自从同一份步初历史出发，在步内线性速度假设下联立求 $U_1$ 与 $\bar g$，用 $-2\pi\nu\Delta t\bar g$ 修正流量。预测的剪切历史不再叠加到校正上。限制 $\Delta t\le A/(8\pi\nu)$，另有波速、负载和破口的限制。所有部分都通过检查才提交历史与血流状态。`WSS` 列是已接受时刻的瞬时值。

保留夹层轴向动量通量 $Q^2/A$，未加入速度方差。这里的圆管验证按局部等面积圆管计算，参考面积决定扩散时标。这一闭合忽略非圆截面、径向大变形、弯曲与破口射流产生的三维结构。结果仅表示截面模型的轴向壁面剪切应力，无法推断膜片两侧的局部峰值。

## 独立检验

在项目根目录使用开启 `HREATS_BUILD_TESTS` 的严格浮点构建。振荡管脚本只需标准库。

```sh
cmake --build build/pair --target HREATS-TFBLAB dissection-check dissection-network-check -j4
ctest --test-dir build/pair -R '^dissection-' --output-on-failure
python3 -B tests/dissection_zielke.py build/pair/HREATS-TFBLAB --full
```

### 突然撤去稳态压降

[C++ 测试](../../tests/dissection.cpp)采用一对轴向周期单元。初始抛物线剖面，两腔半径 2、3 mm，初始均速 +0.12、−0.08 m/s，$\nu=4\times10^{-6}$ m²/s。在 $t=0$ 撤去压降，径向速度扩散问题的无滑移本征函数为 $J_0(j_k r/R)$，$j_k$ 是 $J_0$ 的正零点。对初始剖面展开，再取截面积分与壁面导数，得到独立参考

$$
\frac{Q(t)}{Q(0)}=32\sum_k \frac{e^{-j_k^2\nu t/R^2}}{j_k^4},\qquad
\frac{\tau_w(t)R}{\mu U(0)}=16\sum_k\frac{e^{-j_k^2\nu t/R^2}}{j_k^2}.
$$

在 0.12 s 取前九项。表中为上述两个无量纲量的绝对误差，取两腔最大值。计算时没有使用摩擦记忆的 $J_2$ 极点构造参考解。

| 步数 | 流量 | 壁面剪切 |
|---:|---:|---:|
| 16 | 8.76e-5 | 2.83e-3 |
| 32 | 2.21e-5 | 9.71e-4 |
| 64 | 5.55e-6 | 3.36e-4 |
| 128 | 1.39e-6 | 1.17e-4 |
| 256 | 3.50e-7 | 4.10e-5 |
| 512 | 8.76e-8 | 1.44e-5 |

### 两个频率的波传播

[命令行测试](../../tests/dissection_zielke.py)给两个无破口、膜片固定的等截面管施加微幅流量信号，频率为 2 和 8 Hz，末端定静压。长度 16 cm，半径 2 和 3 mm，无黏波速 5 和 4 m/s。令 $s=i\omega$，$z^2=sR^2/\nu$，用连分式独立求解

$$
G=\frac{z I_1(z)}{I_2(z)}=4+\frac{z^2}{6+\frac{z^2}{8+\cdots}},\qquad
W=s+2\nu G/R^2,\qquad k=\sqrt{sW}/c.
$$

以 $F=\widehat U(0)/\cosh(kL)$ 表示归一化入口，解为
$\widehat U=F\cosh(k(L-x))$，
$\widehat p=\rho WF\sinh(k(L-x))/k$ 和
$\widehat\tau_w=\mu G\widehat U/R$。
在第 8 拍 512 个等距时刻做离散傅里叶投影。下表为单段和网络两种求解路径、两腔、三个单元中心和两个频率中最大的相对复数误差，含幅值与相位。

| 每腔单元 | 压力 | 流量 | 壁面剪切 |
|---:|---:|---:|---:|
| 8 | 16.849% | 39.882% | 39.984% |
| 16 | 4.586% | 9.834% | 9.882% |
| 32 | 1.165% | 2.170% | 2.193% |
| 64 | 0.298% | 0.480% | 0.494% |
| 128 | 0.083% | 0.101% | 0.105% |

[分支测试](../../tests/dissection_network_cli.py)另在有膜片、破口、Windkessel 和回流的非均匀网络中比较自动切分与显式切分。反转支管方向时，流量和壁面剪切应力同时换号。上述解析解验证积分和局部闭合。体外测量的分流与压差对照见 [TBADFlow](tbadflow.md)。
