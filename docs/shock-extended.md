# 非均质网络、多激波、非对称分叉和全隐式闭环

这四项功能均需显式启用。省略 `solver.scheme` 继续使用原流程。已有的 [P0–P2](shock-schemes.md)、[局部熵限制与驻波定位](shock-local.md)、[流量相关损失和闭环](shock-refined.md)、[单波追踪与隐式中点法](shock-coupled.md)仍可单独使用。

| 要验证的情形 | 从这些输入开始 | 主要输出 |
|---|---|---|
| 渐缩、不同刚度的三管分叉 | [smooth-tree](../input/shock/smooth-tree.yaml) | `cell_entropy.csv`、`shock_nodes.csv` |
| 追及、分叉、追及后再分叉 | [merge](../input/shock/merge.yaml)、[front-split](../input/shock/front-split.yaml)、[merge-split](../input/shock/merge-split.yaml) | `shock_fronts.csv`、`shock_segments.csv`、`shock_lineage.csv` |
| 非对称几何和局部总压损失 | [asymmetric](../input/shock/asymmetric.yaml) | `shock_nodes.csv` |
| 高阶空间全隐式网络、完整心动周期、一步多次切换 | [fv4-tree](../input/shock/fv4-tree.yaml)、[fv4-cycle](../input/shock/fv4-cycle.yaml)、[precision-switch](../input/shock/precision-switch.yaml) | `shock_implicit_cells.csv`（开启明细时）、`shock_events.csv`（开启事件时） |

在仓库根目录把 `EXE` 换成编译好的命令行程序路径。专项测试只需 Python 标准库。图 2 使用实际程序重算的双激波轨迹，其他面板读取仓库中的验证记录，绘图需要 Matplotlib 和中文字体。

```sh
EXE -i input/shock/merge-split.yaml
EXE -i input/shock/fv4-cycle.yaml
python -B tests/shock_extended.py EXE
python -B validation/shock/plot_extended.py EXE extended.png
```

[专项测试源码](../tests/shock_extended.py) · [完整实测数值](../validation/shock/extended-checks.txt) · [回归记录](../validation/shock/README.md)

![收敛、传播、分叉损失和事件定位](../validation/shock/extended.png)

## 1　光滑非均质网络的逐单元熵检查和保正

`solver.scheme: cell_entropy_rk4` 使用原生空间重构和同步四阶段 RK4。请省略 `shockSpace`，使用静态端部，建议从 `Ccfl: 0.35` 开始。动态 WK3 和闭环另有时间推进方法。启用 `cellLedger: true` 可检查每个接受步的每个单元。

[空间重构](../include/eoncardio1d/SmoothFV.hpp)将面积扰动 $A-A_0$ 和流量 $Q$ 视为单元平均，将 $A_0$、刚度和外压视为中心点数据。五单元四次多项式通过 $I-D^2/24+7D^4/5760$ 反演平均算子，$D$ 以网格为单位。端部采用单边模板。相邻单元共享质量通量，在左右端与中心对 $A$ 和 $p$ 作二次插值，动量通量的材料修正是 $\phi_R-\phi_L-\int A\,dp/\rho$。分叉求解前后保持 $Q,H$ 不变地转换管壁参数。所有血管在同一 RK 阶段提供边界状态。

[网络推进](../ShockNetwork.cpp)以 Simpson 求积计算每个单元的机械熵均值，计入单元内部波动。若一条血管的总熵残差超过容差，按熵变量跳跃在相邻单元间加入守恒耗散，系数上限为 0.25。再沿该管累加剩余偏差，形成有界的内部数值熵通量修正。两端修正为零，内部面左右共享。逐格复核

$$
\Delta x\,(\bar\eta^{n+1}-\bar\eta^n)+\Delta t\,(G_R-G_L)+D_{\rm drag}
\leq \mathrm{tol}_i .
$$

这里 $G$ 是含修正的数值功率。`correctionL_W`、`correctionR_W` 和 `viscosity` 记录修正与耗散。重构点要求正面积、亚临界，接受的光滑更新还要求 $A^{n+1}\ge 10^{-3}A^n$。专项测试独立重构末步熵，并复核全部共享功率、节点流量和节点功率。

**降阶条件。** 每条管至少 5 个单元且 $|u|<0.9c$。相邻速度差超过平均波速的 5%、面积差超过 6%、刚度或基准面积差超过 3%、外压变化或管壁模型切换时，整网这一步沿用 `cell_entropy_smooth` 的两阶段路径。高阶试步未通过面积或熵检查时也可退回该路径。`integrated=1` 指求积熵，`integrated=0` 指旧格式的单元均值状态熵。检查只针对当步采用的定义，跨路径切换时不能把两种熵直接累加为全程稳定性证明。显式摩擦仍用二阶分裂。

**验证。** 三管均渐缩，子支的刚度与母支不同。无摩擦小扰动在 0.85 s 前进入两条子支。每管使用 50、100、200、400 个单元，以两两平均限制细网格解，再对全网计算相对 L1 自收敛误差。测试使用 Gauss 积分初始化扰动。

| 格式 | 面积扰动末段阶 | 流量末段阶 | 面积扰动相对误差，200 对 400 |
|---|---:|---:|---:|
| `cell_entropy_smooth` | 1.908 | 1.915 | 1.083×10⁻² |
| `cell_entropy_rk4` | 4.785 | 4.776 | 4.341×10⁻⁵ |

明细算例的 21,600 次逐单元检查中，最大正熵残差为 5.56×10⁻²⁰ J，最小面积为 5.05×10⁻⁵ m²。J3 跳变触发旧路径，上平台归一化过冲 9.94×10⁻⁶。上述阶数限于光滑无摩擦算例。

## 2　从两道激波到两条子支

在 `solver` 中加入 `frontTracking: {halfWidth: 10, minJump: 0.2}`。半窗以单元计，范围 5–128。面积跳跃以两侧较大面积归一化。默认半窗为 10，默认相对阈值为 0.08。省略整个配置即可关闭。原单激波选项仍可用。

[追踪器](../include/eoncardio1d/FrontNetwork.hpp)在初始化和每次接受更新后搜索压缩峰。局部同一管壁定律下，用 $s=[Q]/[A]$ 估算速度，验证对应波族的 Lax 压缩条件及归一化动量残差小于 0.24。对 $Q-\lambda A$ 积分恢复波前位置，$\lambda$ 取压缩侧另一族特征速度。按外推位置、血管和波族匹配，短暂漏检最多保留 12 步。

两条同族轨迹相向靠近、匹配至同一更强跳跃时，生成新的合并编号。靠近管端且不再可见的轨迹由末次速度推至节点。只有在另一条相连血管实际检测到向外传播的压缩波、到达时间及回推时间相容时才建立透射关系。追踪器只读取解，波的传播由原有数值通量和分叉 Riemann 求解决定。

- `shock_fronts.csv` 记录观测时刻、波前 ID、管序号、局部坐标、速度、残差与波族。ID 从 1 开始，管序号从 0 开始，节点采用输入编号。
- `shock_segments.csv` 给出可直接绘制的线段。`observed` 连接连续观测，`gap` 补短缺口，`merge` 连接合并点，`node_in` 和 `node_out` 连接管端。跨节点后使用新管的局部坐标。
- `shock_lineage.csv` 记录 `birth`、`merge`、`arrival`、`transmit`、`lost`。`time` 为事件估计时刻，`observed_at` 为建立记录的时刻。合并行的 `parent` 和 `other` 指向原两波，`child` 指向新波。

面积比 4∶2∶1 的双激波初始位置为 0.04 和 0.08 m。根据两道激波的 RH 速度，解析相遇时刻为 37.1708 ms。240、480、960 单元上检测误差分别为 3.051、1.557、0.774 ms。有限宽波峰会提前并为一个，实测近一阶。480 单元反向镜像算例还检查了合并时间及反射坐标。单波分叉到达时间为 20.0579 ms，解析值为 20.0446 ms。

串联算例中 1、2 合并为 3，3 于 54.5881 ms 到达节点 2，两条子支上实际观测到 4 和 5。末时刻位置分别为 51.62 和 51.58 mm。关闭追踪后，最终单元数据逐项相同。多波重叠、连续变壁参数、同步多路入射、弱于阈值的反射波均可能漏检或误配。`arrival` 为外推结果，应结合 `transmit` 和观测记录判断。

## 3　较高雷诺数非对称 Y 管的三维标定

局部总压降模型沿用[速度失配与几何项](shock-coupled.md)的定义，分叉损失的建模背景见 [Chnafa 等](https://pubmed.ncbi.nlm.nih.gov/27986327/)。[独立 CUDA 程序](../validation/shock/cfd/asymmetric.cu)使用 D3Q19 格子 Boltzmann 法，非平衡应力正则化参考 [Latt 和 Chopard](https://arxiv.org/abs/physics/0506157)。数据均由本次三维计算产生。1D 程序只读取系数，运行无需 GPU。

### 三维工况和数据质量

几何为三根长 $10R$ 的刚性圆管取并集形成的 Y 管，$R$ 表示母管半径。两子管具有独立的角度和半径。壁面采用半格反弹，三个储液端采用压力反反弹边界。分布函数以相对平衡权重的偏差作单精度存储。入口压差在前 10% 步内逐渐加到目标值。母管半径取 12、14、18 个格距，迭代 90,000 至 135,000 步，后半程取 50 帧，分为两个各 25 帧的时间窗。每支在离节点 $3R$ 到 $8R$ 范围内取 5 个等厚截面区间。

[工况表和拟合源码](../validation/shock/cfd/asymmetric.py)中的 `GEOM` 给出 14 种几何，`jobs()` 给出 50 次试算的压差、格距和黏度参数。[原始截面快照](../validation/shock/cfd/asymmetric_snapshots.zip)含 31,875 行，不含三维全场。每个文件按格子单位依次存储两角度、两半径比、母管半径、密度差、运动黏度、步号、支路、取样区间、轴向距离、相对静压、轴向均速、质量流量、全场峰值马赫数。未取得第一帧的工况保留空文件。

12 组试算触发失稳退出，记录不完整。剩余 38 组产生 [1,140 行两窗均值](../validation/shock/cfd/asymmetric_sections.csv)。要求 $500<Re_p<1300$、峰值马赫数小于 0.14、两窗中最大质量相对不平衡小于 1%、两窗母管 Re 和两支 K 的最大相对漂移小于 5%，且两支损失系数均为正、分流比介于 0 与 1。另有一组漂移 8.56% 被剔除。参见[排除清单](../validation/shock/cfd/asymmetric_excluded.csv)。

最终 37 组母管 Re 为 608.16–1018.66，最大质量相对不平衡 0.294%，峰值马赫数 0.099，最大时间窗漂移 4.91%。训练、留出和加密网格分开处理。几何编号 4、5、12、13 的所有样本均不用于拟合，半径 18 格的样本只作网格敏感性检查。

### 取压和 1D 模型

用每管最后一窗的 5 个静压做轴向线性拟合，外推到离节点 $2R$ 的截面，再用轴向均速求总压差。母管与子管分别取下标 $p,d$。三维参考值为

$$
K_{\rm CFD}=\frac{2(p_p-p_d)}{\rho u_d^2}+\frac{u_p^2}{u_d^2}-1 .
$$

局部损失包含每支靠近节点的 $2R$ 管段。构造 1D 几何时应从各支单独计算直管摩擦的长度中扣除这段，避免重复计入损失。示例给出的是扣除后的长度。

```yaml
solver:
  scheme: godunov_piecewise
  shockJunction: asymmetric_split
  lossVelocity: 0.0001
  lossFit: [0.1305439205, 0.34011906, 0.8524642573, 0.9830705386, 0.0]
```

[节点实现](../include/eoncardio1d/JunctionDriver.hpp)在同一阶段迭代求取流量、速度和损失。令 $r=R_d/R$、$\epsilon=$ `lossVelocity`，$u_p$ 朝向节点为正，$u_d$ 离开节点为正。$K_{\rm design}$ 使用原有几何分流值。求解时使用

$$
K_v=\frac{u_d^2+u_p^2-2u_du_p\cos\theta+\epsilon^2 K_{\rm design}}
{u_d^2+\epsilon^2},\qquad
K=b_0+b_1 K_v+b_2\frac{u_p^2}{u_d^2+\epsilon^2}
+b_3(1/r-1)^2+b_4\frac{800}{Re_{\rm eff}} .
$$

其中 $Re_{\rm eff}=2\rho R\sqrt{u_p^2+\epsilon^2}/\mu$，子支有符号压降为 $\rho K u_d|u_d|/2$。三维拟合使用测得的正向速度和未正则化的 Re，按相对误差做非负最小二乘。$b_4$ 落在零约束上，现有样本未支持独立的反 Re 项。输入接受 25°–75°、半径比 0.66–0.89，`shock_nodes.csv` 的 `in_Re_range` 标记母管 Re 是否在实测范围内。

| 数据组 | 工况数 | 仅速度失配的 MAPE | 拟合后 MAPE | 拟合后最大相对误差 |
|---|---:|---:|---:|---:|
| 训练 | 23 | 53.01% | 9.06% | 26.12% |
| 留出几何 | 10 | 51.81% | 7.38% | 21.12% |
| 加密网格 | 4 | 38.23% | 23.32% | 42.80% |

[逐支误差表](../validation/shock/cfd/asymmetric_fit.csv)共 74 行。MAPE 按子支平均。加密组仍有明显偏差，当前标定仅供这一 Re 范围内刚性、稳压、正向分流的数值研究。没有完成网格无关性验证，也没有验证湍流、更高 Re、柔性管、脉动反流或跨临界激波。`merge-split` 采用既有 `flow_split`，避免把稳态标定外推到该激波算例。

### 复算数据

第一条命令直接从两窗均值拟合，第二条从压缩包重新计算全部表格，两者均只需 Python 标准库。

```sh
python -B validation/shock/cfd/asymmetric.py --output tables
python -B validation/shock/cfd/asymmetric.py --raw validation/shock/cfd/asymmetric_snapshots.zip --output replay
```

如需重新计算三维流场，在具备 CUDA 编译环境的机器上运行以下命令。实测使用 RTX 4060 Ti，可按设备修改架构参数和可执行文件名。不同设备上的浮点误差可能影响失稳时刻和入选样本。

```sh
nvcc -std=c++17 -O3 -arch=sm_89 validation/shock/cfd/asymmetric.cu -o asym.exe
python -B validation/shock/cfd/asymmetric.py --binary ./asym.exe --raw gpu-snapshots --output gpu-tables
```

## 4　高阶空间全隐式 0D–1D 与瓣膜切换

[全隐式残差](../include/eoncardio1d/ShockImplicit.hpp)使用 `scheme: godunov_piecewise`、`shockTime: implicit_midpoint`、`shockSpace: fv4` 和 `circulation`。原有 `constant` 保留。每次 Newton–Krylov 残差求值都重新构造中点的面积、流量和材料场，联立更新端口、分叉、0D 闭环和 1D 通量。摩擦项用单元内三个点的 $Q/A$ 做 Simpson 求积。端口所在的首末单元使用二阶线性闭合以控制单边外推振荡，其余单元使用五单元重构。每支至少 5 个单元，适合光滑、缓变的亚临界状态。这一路径独立于第 1 节的显式熵修正。

- **空间精度。** 闭环内的无摩擦简单波与解析单元平均对照，末时刻为 0.08 s，波尚未抵达端口。每管 32、64、128、256 个单元，时间步按 $\Delta x^2$ 缩小。旧常值格式面积和流量末段阶约为 0.927，新格式为 4.819 和 4.818。隐式中点法时间二阶，端部和事件均会影响整个闭环的精度。
- **耦合验证。** 三端口树上独立复核中点、两面通量与端口流量，最大 Courant 数 2.644，最大缩放残差 7.83×10⁻¹³。四心腔闭环的 0.8 s 周期用 400 个宏步，实际接受 432 个子步，有 8 次瓣膜切换，最大总容积漂移 4.77×10⁻¹⁷ m³。

在 [事件控制](../include/eoncardio1d/ShockCirculation.hpp)中可设置以下三个参数。

```yaml
circulation:
  eventSamples: 16
  eventSubdivisions: 192
  eventTolerance: 1.0e-9
```

`eventSubdivisions` 可选，范围为 4–4096，要求同时设置采样数和容差。按心腔激活曲线的起止时刻切步，并限制激活期的最大子步。稠密采样寻找压差变号，二分定位候选区间，再重新求解耦合系统。端口检测使用与空间离散一致的重构端值。`shock_events.csv` 给出事件类型、方向、区间和根估计。

在合成短脉冲内，单个 12 ms 宏步跨越 6 次切换，含 0D 内部和 1D 端口瓣膜。下表使用相同空间网格和 4096 个宏步、关闭激活细分的参考解。

| 激活细分 | 接受子步 | 6 次事件的最大时刻偏差 |
|---|---:|---:|
| 关闭 | 53 | 13.536 μs |
| 96 | 118 | 38.55 ns |
| 192 | 208 | 9.25 ns |

1 ns 是数值根的包围区间宽度容差。高分辨率参考解仍有离散误差，极短的同号往返或相切事件可能漏检。上述闭环与脉冲为合成算例，尚未进行临床验证。
