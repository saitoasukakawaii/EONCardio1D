# 双腔和分支的机械能收支

在 `solver.scheme: dissection` 的算例中加 `solver.energy_audit: true`，单段与网络都在输出目录生成 `energy.csv`。每个已接受步写一行，独立于场快照间隔。默认关闭。C++ 调用时，单段设置 `Segment::energyAudit`，读取 `Step::energy`。网络读取 `NetworkStep::energy`。两者为可选的 [EnergyBudget](../../include/eoncardio1d/Dissection.hpp)。

检查覆盖一维管内血流、被动弹性外壁与膜片、速度历史模态及网络内破口。**阻力末端、WK3 和规定边界都在控制体外**。改变外压的外部做功、黏弹性管壁、非单位动量系数及三维射流细节不在这一收支内。体积文件 `balance.csv` 另有包含末端电容的系统收支。

## 读表

`step`、`time_s`、`dt_s` 分别是接受步序号、步末时间和实际积分时长。其余列均为**这一步**内的能量，单位 J。每拍净量直接相加，平均功率需再除以实际时长。

| 字段 | 定义 |
|---|---|
| `work_in_J` | 控制体外向内输入的总压功，保留流向符号 |
| `kinetic_delta_J` | 轴向平均流动动能的变化 |
| `free_wall_delta_J`、`flap_delta_J` | 独立外壁及两腔共用膜片的储能变化 |
| `memory_delta_J` | 非定常阻力模型内部速度模态的储能变化 |
| `opening_delta_J` | 节点破口的惯性储能变化 |
| `friction_loss_J` | 轴向壁面耗散，含历史模态的非负耗散 |
| `cell_hydraulic_loss_J`、`mixing_loss_J` | 单元内破口的静压损失及流动混合损失 |
| `branch_loss_J` | 内部节点上各血管端部显式给定的线性、二次损失 |
| `node_hydraulic_loss_J` | 节点破口阻力的耗散 |
| `opening_quadrature_J` | 惯性破口的端点梯形功与中点功之差，有符号 |
| `remainder_J` | 输入功减去五项储能变化、五项耗散和破口积分差 |

正余差表示其余各项未解释的净损失，负余差表示未解释的净增能。余差包括通量和非守恒路径离散、时间积分、边界与节点残差和浮点误差。程序不强制它为零或保持某一符号。检查时应同时比较网格加密后的有符号和、绝对值之和与各项物理耗散，不能把余差全部当作真实湍流耗散。

## 能量恒等式

[Formaggia、Lamponi 与 Quarteroni 第 3 节](https://kparker.bg-research.cc.ic.ac.uk/wave_intensity_web/pubs/Formaggia%20et%20al%20%282002%29%201d%20model.pdf#page=10)给出了一维血流的能量及界面条件。以下表达式从项目的具体方程、单位动量系数及被动壁律推得。[实现](../../DissectionEnergy.cpp)在保存预测场时计算两个阶段的耗散，在校正通过后计算状态函数之差。

对每腔记 $u=Q/A$、$H=p+\rho u^2/2$。动量方程乘 $\rho u$，连续方程乘 $p-\rho u^2/2$，相加后的边界功率为 $HQ$。静压来自实际求出的端面迹。外部节点按总压乘注入量计功，内部节点间的转移在全域只计一次。入口、出口与显式损失按两个 SSPRK2 阶段各 $\Delta t/2$ 积分，端面反流时功率随流向改变。

设 $A_T=B_T+C(p_T-p_F)$、$A_F=B_F-C(p_T-p_F)$，则 $p_T\,dA_T+p_F\,dA_F=\sum_i p_i\,dB_i+d[C(p_T-p_F)^2/2]$。单元内独立外壁的变化量为

$$
\Delta E_b/\Delta x =
\tfrac12(p_0+p_1)\Delta B+
\begin{cases}
A_0(\Delta p)^3/(6\beta^2), & B=A_0(1+(p-p_{\rm ref})/\beta)^2,\\
0,&B=A_0(1+2(p-p_{\rm ref})/\beta).
\end{cases}
$$

动能采用差分形式 $\Delta E_k/\Delta x=\rho[(u_1+u_0)\Delta Q-u_1u_0\Delta A]/2$。单元内的有符号破口流量 $q$ 指向假腔为正。转移携带供血腔的轴向速度，故静压耗散与混合耗散分别为 $(p_T-p_F)q$ 和 $\rho|q|(u_T-u_F)^2/2$。后一项即使两腔的轴向流向相反也为非负。

### 速度历史

准稳态耗散功率密度为 $\rho f u^2$。对[非定常摩擦](zielke.md)或[非圆截面](section-kernel.md)，记 $g=g_0u+\sum b_j(u-w_j)$，$\dot w_j=\lambda_j(u-w_j)$。于是

$$
2\pi\mu gu =
\frac{d}{dt}\left(\pi\mu\sum_j\frac{b_j}{\lambda_j}w_j^2\right)
+2\pi\mu\left(g_0u^2+\sum_j b_j(u-w_j)^2\right).
$$

括号第一项对应模型内可恢复的储能，第二项对应非负耗散。每个模态按步内线性均速精确积分。令 $x=\lambda_j\Delta t$、$L=u_0-w_{j,0}$、$d=u_1-u_0$、$J(x)=(1-e^{-x})/x$，则

$$
\langle (u-w_j)^2\rangle_{\rm step} =
J(2x)L^2+J(x)^2 Ld+\frac{1-2J(x)+J(2x)}{x^2}d^2 .
$$

$x<0.025$ 时末项的系数用六阶展开，避免小量相消。该式无需除以流量。

### 节点破口

无惯性时在两个阶段分别累计 $q\,\ell(q)$，其中 $\ell(q)=Rq+Kq|q|$。有惯性 $I$ 时按[破口梯形动量式](../../docs/dissection-network.md)计算。令 $h=H_T-H_F$，横线为端点均值。

$$
\Delta E_o=\tfrac12I\Delta(q^2),\quad
D_o=\Delta t\,\bar q\,\overline{\ell(q)},\quad
\Delta t\,\overline{hq}=\Delta t\,\bar h\,\bar q+
\tfrac14\Delta t\,\Delta h\,\Delta q.
$$

离散动量式给出 $\Delta E_o+D_o=\Delta t\,\bar h\,\bar q$，误差由联立求解容差决定。最后的乘积差单独列出，避免把时间求积误差归入破口阻力。`node_tear_energy.csv` 仍保留各破口的明细。

## 核对与网格收敛

- [单段 C++ 测试](../../tests/dissection.cpp)检查两种方向的单元内破口和静压差为零的情形。反向均速斜坡的模态耗散用独立 Simpson 积分复核。撤去驱动的圆管扩散算例从 16 步到 512 步，累计绝对余差与耗散之比依次为 1.79e−4、4.54e−5、1.15e−5、2.89e−6、7.27e−7、1.82e−7。
- [单段命令行测试](../../tests/dissection_cli.py)从每个快照独立重算动能、外壁积分与膜片能的变化，包含不同参考压力、线性和平方根壁律。[网络命令行测试](../../tests/dissection_network_cli.py)从端面与破口文件复算节点流入功、支管损失、惯性破口储能及时间积分差，检查开启诊断不会改变原有输出，并比较自动和手动切分。
- [两频传播测试](../../tests/dissection_zielke.py)以微幅解析解的单拍入口功 $\tfrac{T}{2}\sum_{i,h}\mathrm{Re}(\hat p_{ih}\hat Q_{ih}^*)$ 为参考。固定出口静压，无交流压力功。取第八拍，128 个轴向单元时，单段和分支两条路径的最坏结果如下。

| 截面和重构 | 摩擦耗散相对误差 | 单拍绝对净余差 / 解析入口功 |
|---|---:|---:|
| 圆管，压力 | 0.0356% | 0.0548% |
| 矩形，压力 | 0.0251% | 0.0308% |
| 矩形，总压 | 0.0213% | 0.0280% |

### TBADFlow 仿真

[九组运行记录](tbadflow-energy.json)使用[实验的降主动脉约化](tbadflow.md)、原默认 `gamma_profile: 9`、20 帧入口、远端导管静压、两处无惯性节点破口和固定膜片。每组推进六拍，共 607,004 步。以下均取末拍。第一张表为整个一维网络在 72 对单元时的收支，单位 mJ。表内有舍入，存储变化包括管内动能和弹性壁能。

| 模型 | 输入 | 储能变化 | 壁面耗散 | 两处破口耗散 | 余差 | 余差 / 耗散 |
|---|---:|---:|---:|---:|---:|---:|
| OR | 5.96513 | 0.00001 | 1.51837 | 4.44125 | 0.00549 | 0.0922% |
| EN | 21.15843 | 0.00006 | 8.71812 | 12.43647 | 0.00378 | 0.0179% |
| EX | 23.39184 | <0.00001 | 9.65148 | 13.73753 | 0.00283 | 0.0121% |

| 模型 | 18 对单元净余差 | 36 对单元净余差 | 72 对单元净余差 | 72 对单元逐步绝对余差之和 |
|---|---:|---:|---:|---:|
| OR | 0.07806 | 0.02131 | 0.00549 | 0.00549 |
| EN | 0.04418 | 0.01444 | 0.00378 | 0.00380 |
| EX | 0.03717 | 0.01084 | 0.00283 | 0.00283 |

### 在仿真上复核稀疏测点算法

另取 TL5、FL5 和远端单管最后一个单元中心，复用[测量相容性检查](consistency.md)的周期净流量投影和压流功率计算。此处只看**第 5 站到远端**的平均功率差，单位 mW，不能与全域余差直接相减。72 对单元时最后一个中心距出口 1.25 mm。所有压力保持 400 点，改变流量采样数。前三列用周期均值面积，右列在原始 400 点时钟上使用逐相位面积直接求均值。

| 模型 | 20 帧 | 40 帧 | 400 帧 | 400 帧瞬时面积 |
|---|---:|---:|---:|---:|
| OR | 3.010 | 2.676 | 2.608 | 2.616 |
| EN | 4.856 | 4.790 | 4.804 | 4.705 |
| EX | 16.888 | 16.889 | 17.127 | 17.026 |

OR 的模拟信号在这些抽样条件下都为正。单纯减少这组模拟流量的采样数，没有得到测量估计中的负值。此对照不含 MRI 采集窗、各测点独立时间偏移、速度场后处理或导管误差，无法定量解释实验偏差。

## 复算

数据文件版本、使用许可、输入目录与依赖见[体外数据说明](tbadflow.md)。测试除矩形算例外可用 Python 标准库，后者另需 NumPy 与 SciPy。实验脚本还需 pypdf。

```sh
exe=build/pair/HREATS-TFBLAB
ctest --test-dir build/pair -R '^dissection-' --output-on-failure
python3 -B tests/dissection_zielke.py "$exe" --full
python3 -B tests/dissection_zielke.py "$exe" --full --sections
python3 -B tests/dissection_zielke.py "$exe" --full --sections --total-head
python3 -B validation/dissection/tbadflow_energy.py "$exe" \
  "$data/cathPressure.zip" "$data/PMC10728172.1.pdf" --out tbadflow-energy.json
```
