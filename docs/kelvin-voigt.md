# 变径动脉的 Kelvin–Voigt 管壁

[单管脉冲算例](../input/kelvin-voigt/taper.yaml)使用 41 个单元、线性变径、固定壁厚和无反射出口。入口给定合成流量，输出位于 25%、50%、75% 附近的网格中心。运行命令以 EONCardio1D 根目录为起点。

```sh
(cd input/kelvin-voigt && ../../build/HREATS-TFBLAB -i taper.yaml)
```

## 启用范围

在所需的动脉段加入以下参数，黏度以 Pa·s 为单位。

```yaml
E: 1200000
h0: 0.0005
viscoelastic_model: kelvin_voigt
phi_visco: 3000
reconstruction: mc
```

材料取不可压薄壁假设，血液配置中的泊松比 $σ=0.5$。需要正的杨氏模量、正的有限管壁黏度及一种厚度输入（`h0`、`hR` 或配合几何列表的 `hLists`）。每段至少 2 格。此模型自动启用平衡重构，可以显式写 `wellBalancedArtery: true`。流体黏度仍由 `blood.mu` 控制。现阶段支持常规动脉、静态外压、标准流体摩擦和全局步进，未联用静脉壁律、袖带、组织项、狭窄、Womersley 历史变量、标量输运或激波求解器。

只写 `viscoelastic: true` 或 `phi_visco` 的历史输入保留原有小变形扩散和 Crank–Nicolson 求解。旧输入的有限零黏度仍可用。显式给出的负值、无穷和无效数值会触发输入错误。旧求解器遇到无效三对角主元会报告异常。

## 从壁律到离散方程

[Alastruey 等（2011）的式（5）和黏性速度通量](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)给出薄壁硅胶管模型。用 $A_0=\pi R_0^2$、壁厚 $h$ 和本程序的压力参考值表示，令

$$
\beta=\frac{4Eh}{3R_0},\qquad
\Gamma=\frac{2\sqrt{\pi}}{3}\phi h,\qquad
C_v=\frac{\Gamma}{\rho\sqrt{A_0}}.
$$

总壁压为

$$
P=P_\mathrm{ext}+P_d+\beta(\sqrt{A/A_0}-1)
  +\frac{\rho C_v}{\sqrt{A_0 A}}\,\partial_t A .
$$

输出的 $\partial_t A$ 由末个实际子步的两端面积向后差分，初始时为零。对 `CoupledNetwork`，使用默认零梯度端面时需要显式指定 `solver.couplingElasticViscoPorts: true`。显式选择 `viscoelastic_boundary: interior_gradient` 时采用下述端面应力近似。`committedFields()` 和 `trialFields()` 的 `viscoelasticPressurePa` 存放黏弹性总壁压。此时 `staticPressurePa` 和 `waveSpeedMPerS` 维持空向量。回滚、检查点和重启使用同一份面积历史与步长。两种选择都使用弹性特征线，节点总压只在启用端面应力时额外计入该项。

由连续性方程 $\partial_t A=-\partial_x Q$，在双曲步之后固定面积，只扩散流量。取 $w_i=1/A_i$，$k_i=C_{v,i}/\sqrt{A_{0,i} A_i}$，界面系数为相邻 $k_i$ 的调和平均。令 $Q^*$ 为双曲步结束时的流量，$Q^+$ 为扩散后流量，$\tau$ 为时间步长。离散式为

$$
w_i(Q_i^+-Q_i^*)=\frac{\tau}{\Delta x^2}
  \big[k_{i+1/2}(Q^+_{i+1}-Q_i^+)-k_{i-1/2}(Q_i^+-Q^+_{i-1})\big].
$$

[Wang、Fullana 和 Lagrée（2015）§3.1、§3.6](https://arxiv.org/pdf/1302.5505)讨论了算子分裂与扩散子步的齐次 Neumann 边界。默认两端令 $\partial_x Q=0$，内部使用[共享界面的后向欧拉离散](../include/KelvinVoigt.h)。这是对文献壁律的有限体积实现。原文的间断 Galerkin 界面处理、分裂算法中的 Crank–Nicolson 时间离散与此处有区别。这里采用一次顺序分裂，时间误差一般为一阶。

将每行乘 $\rho\Delta x\,Q_i^+$ 并求和，得到固定面积下的离散动能平衡。定义 $K(Q)=\rho\Delta x\,\sum_i w_iQ_i^2/2$，则

$$
K(Q^*)-K(Q^+)=K(Q^+-Q^*)+
  \frac{\rho\tau}{\Delta x}\sum_i k_{i+1/2}(Q_{i+1}^+-Q_i^+)^2 .
$$

右端第一项为时间离散耗散，第二项来自壁黏性。两项都非负。该子步保持面积与 $\sum_i Q_i/A_i$。消元中采用正权重递推以保留强扩散极限下的常流解。全步还包含入口、负载、流体摩擦及几何源项，以上等式只适用于壁扩散子步。

## 可选端面黏性应力

默认 `viscoelastic_boundary: zero_gradient` 保持上述齐次端面条件。只在采用 Kelvin–Voigt 壁律的血管段，才可以设置 `viscoelastic_boundary: interior_gradient`。这是本项目检验的数值近似，使用同一时步开始时的流量和面积，在每个端面取最近的内部界面值

$
 p_v^e=-\rho\,k^n_{i+1/2}\frac{Q^n_{i+1}-Q^n_i}{\Delta x}.
$

两端都沿血管轴正方向求差。静压边界、阻抗出口和分叉的压力项加入 $p_v^e$，特征速度保持弹性值。该步内将这个值固定，扩散右端在首、末单元分别加上 $+\tau A_1 p_v^L/(\rho\Delta x)$ 与 $-\tau A_M p_v^R/(\rho\Delta x)$。使用双曲步结束时的面积，内部仍取隐式扩散。给定总压时这两处必须配套，否则进入血管的动量与边界压力不一致。

非零端面应力下的动量和功平衡为

$
\rho\Delta x\sum_i w_i(Q_i^+-Q_i^*)=\tau(p_v^L-p_v^R),
$

$
 K(Q^+)-K(Q^*)+K(Q^+-Q^*)+
 \frac{\rho\tau}{\Delta x}\sum_i k_{i+1/2}(Q_{i+1}^+-Q_i^+)^2
 = \tau(p_v^L Q_1^+-p_v^R Q_M^+).
$

端面可向管内做功，零梯度子步的最大值原理不直接适用于此配置。此近似需要流量梯度在端面附近足够光滑。对强反射、陡峭波前或突变材料，应对照两种端面处理并做网格和步长加密。现有试验不能证明任意步长下的稳定性。

固定场和时间窗导数均包含端面梯度对前一步面积和流量的依赖。对于多段网络，`committedCellState()` 逐段返回面积块和流量块，`fixedFieldStep()` 使用全网面积后接全网流量。用 `cellResidualLayout().toFixedFields(x)` 和 `fromFixedFields(y)` 在两者之间转换，方向向量也使用同一排列。

见[直管解析传输与网格收敛](../validation/kelvin-transfer.md)。默认端面选择保持不变。下列体外对照首先报告原来的零梯度端面。

## 37 段硅胶管网的体外对照

在 [Boileau B5 算例](../validation/literature/boileau-results.md)上，仅改变管壁本构及相应的压力输出。几何、杨氏模量、流体参数、端阻、入口流量、实验时移和 24 周期时长均保持一致。黏度采用 [Alastruey 等（2011）§2.3 的硅胶单轴试验](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/)测得的均值 3000 Pa·s 及其上下各一个标准差。没有用波形误差优化材料参数。

![8 个测点的压力和流量误差及两个测点的流量波形](../validation/literature/matthys-wall.png)

下表为目标网格 1 mm、5249 单元的结果。每项先对一个测点计算百分比误差，再对 8 个测点等权平均。末列单独给出 2 mm 与 1 mm 两次计算之间最大的相对 L² 差。网格与守恒检查独立于实验拟合度。

|管壁|压力 RMS %|流量 RMS %|压力平均绝对误差 %|流量平均绝对误差 %|流量频谱 1–5 %|流量频谱 5–20 %|加密差 %|
|---|---:|---:|---:|---:|---:|---:|---:|
|弹性|2.764|15.132|2.234|12.446|23.790|8.613|0.128|
|2700 Pa·s|2.515|13.688|2.066|11.402|22.005|4.566|0.179|
|3000 Pa·s|2.511|13.626|2.066|11.357|21.844|4.531|0.201|
|3300 Pa·s|2.508|13.571|2.066|11.316|21.690|4.504|0.222|

**误差仍集中在胸主动脉 II 和右髂股动脉 II。** 采用实测均值后，8 个测点的压力和流量 RMS 均下降，胸主动脉 II 的流量 RMS 仍有 24.24%。频域并非各处都改善。例如左锁骨下动脉 I 的第 5–20 个流量频谱分量平均幅值误差由 3.38% 升至 3.71%。三档网格、三种黏度和弹性基线的 12 次计算中，最大累积体积失配小于 3.04×10⁻¹⁵ m³，末三周期相邻两次的波形相对 L² 差小于 2.36×10⁻⁵。

RMS 按 Boileau §3.8 计算，平均绝对误差和频谱幅值误差采用 Alastruey 式（10）、（11）的归一化方式。两个频段按其表 3 在第 5 项重叠。作者公开的 [B5 数据](https://doi.org/10.6084/m9.figshare.1586944.v1)只提供其中 8 个测点的实验波形，每段记录约 1 kHz、797 至 830 个样本。数值解插值到相同记录时刻，按各自记录长度做离散傅里叶变换，不补齐或截短到 827 ms。频谱指标比较的是记录窗口的离散频率分量，不能直接等同于严格周期的谐波。测点范围和数值离散也不同于原研究的 70 个测点。

[逐点结果](../validation/literature/matthys-wall.json)包括 4、2、1 mm 各档网格及输入、波形摘要。[复算程序](../validation/literature/matthys_wall.py)先以固定的 B5 原始数据重建输入，再逐字节验证求解器保存的输入副本。先按 [Boileau 复算说明](../validation/literature/boileau-results.md)构建驱动、准备数据，并至少完成 `--cases 5`，然后运行以下命令。

```sh
s=validation/literature
b=build-literature
python3 "$s/matthys_wall.py" "$b/derived.zip" "$b/evidence/b5" "$b/wall" \
  --build "$b" > "$b/matthys-wall.json"
python3 "$s/plot_matthys_wall.py" "$b/derived.zip" "$b/evidence/b5" "$b/wall" \
  "$b/matthys-wall.json" "$b/matthys-wall.png"
```

去掉 `--build` 后可离线复查同一批结果。可选绘图步骤需要 Pillow 和中文字体，非 macOS 环境可用 `--font` 指定字体文件。

### 端点离散的独立对照

固定输入、初态、三种黏度与三档网格，另跑 9 次 `interior_gradient`。[逐点结果](../validation/literature/matthys-gradient.json)包括输入和输出摘要。下表给出 1 mm 的八点均值及最细两档间的最大波形差。

| 黏度 Pa·s | 压力 RMS % | 流量 RMS % | 流量频谱 5–20 % | 加密差 % |
|---:|---:|---:|---:|---:|
| 2700 | 2.513 | 13.659 | 4.548 | 0.0286 |
| 3000 | 2.509 | 13.597 | 4.518 | 0.0268 |
| 3300 | 2.507 | 13.541 | 4.492 | 0.0253 |

在 3000 Pa·s 时，加密差由 0.201% 降至 0.0268%。8 个点的流量 RMS 均有下降，平均降幅仅 0.029 个百分点。右髂股 II、右胫前和右尺动脉三个测点的压力 RMS 分别升高 0.0004、0.0122 和 0.0068 个百分点。第 5–20 项压力频谱平均误差也由 0.6324% 升至 0.6337%。[单管解析测试](../validation/kelvin-transfer.md)中的精度收益并不能外推为管网中同样大小的实验改善。程序仍默认 `zero_gradient`。

```sh
python3 "$s/matthys_wall.py" "$b/derived.zip" "$b/evidence/b5" "$b/gradient" \
  --ends interior_gradient --build "$b" > "$b/matthys-gradient.json"
```

## 可复核的测试

[内核与网络测试](../tests/kelvin_voigt.cpp)在非均匀材料和反向流下逐格核对通量、加权和、最大值原理及上述动能等式。另一组测试以非零静压、外压和变径几何运行 80 步后引入脉冲，核对总压力、两个不等长子步、事务回滚及重启。[耦合测试](../tests/coupling_network.cpp)以中心差分核对变径段的状态和边界方向导数。[命令行回归](../tests/regression.py)从波速独立重建面积变化率并检查稀疏输出。

直管余弦模态取 $L=0.1$ m、$C_v=0.08$ m²/s、$k=3\pi/L$、初值 $Q=\cos(kx)$，解析解为 $Q(x,t)=\exp(-C_vk^2t)\cos(kx)$。在 1 ms 时得到以下无量纲最大绝对误差。这里有意取 $\tau\propto\Delta x^2$，两种误差随加密同时下降。

|单元数|时间步数|最大绝对误差|
|---:|---:|---:|
|10|10|0.036181|
|20|40|0.00942858|
|40|160|0.00238221|
|80|640|0.000597138|
|160|2560|0.000149384|

```sh
cmake --build build --target kelvin-voigt-check coupling-network-check HREATS-TFBLAB
ctest --test-dir build -R '^(kelvin-voigt|coupling-network)$' --output-on-failure
python3 tests/regression.py build/HREATS-TFBLAB -k kelvin
```
