# 一维夹层的真腔与假腔耦合

这一求解路径适用于两条同向、逐截面对齐的血管腔。共享膜片改变两腔的容积分配。只有显式声明的破口才能交换血液。程序采用 SI 单位，T 表示真腔，F 表示假腔。轴向流量均以 $+x$ 为正，跨腔流量和压差分别以真腔流向假腔、真腔减假腔为正。

## 运行合成双破口算例

从 EONCardio1D 仓库根目录运行。需要 C++20、CMake 和 yaml-cpp，命令行测试与加密脚本使用 Python 标准库。

~~~sh
cmake -S . -B build/pair -DCMAKE_BUILD_TYPE=Release -DHREATS_BUILD_TESTS=ON \
  -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DUSE_OpenMP=OFF \
  -DEON_LEGACY_SST=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF
cmake --build build/pair --target HREATS-TFBLAB dissection-check dissection-network-check -j4
ctest --test-dir build/pair -R '^dissection-' --output-on-failure
build/pair/HREATS-TFBLAB -i input/dissection/paired.yaml
python3 -B validation/dissection/refine.py build/pair/HREATS-TFBLAB
~~~

[算例](../input/dissection/paired.yaml)包含 0.24 m 长的夹层、60 对单元和两个破口。真腔给定入口流量及末端阻力，假腔两端封闭。默认运行一拍，样例参数仅用于测试。再次运行需要新的 outputDir，避免覆盖已有结果。

## 共享隔膜与压力关系

[Mynard 与 Smolich 2015，图 1、表 1 的 T6–T8](https://doi.org/10.1007/s10439-015-1313-8)中，对侧腔室经隔膜相互作用，房室平面运动另有独立项。本实现把对侧腔室的被动相互作用推广到单位轴长，容积改为面积，弹性系数单位变为 Pa/m²。没有引入心肌激活、房室平面主动运动或心腔源阻力。下述一维方程与数值分解是本模型的推导。

令 $s_T=1,s_F=-1$，$p_{0i}=P_{d,i}+P_{ext,i}$，$B_i$ 为仅考虑自由壁时的面积。$A_i$ 为流体实际占据的面积。膜片顺应性 $C_s$ 和面积转移 $d$ 满足

$$
\Delta p=p_T-p_F,\qquad d=C_s\Delta p,\qquad A_i=B_i(p_i,x)+s_i d.
$$

因此 $A_T+A_F=B_T+B_F$。正压差使真腔面积增大。$d$ 是截面面积差，单位 m²，不能直接作为膜片位移或跨腔流量使用。参考压差为零，非零初始压差会产生初始偏移。

- 平方根自由壁与原动脉管壁律相同。令 $z_i=1+(p_i-p_{0i})/\beta_i$，则 $B_i=A_{0i}z_i^2$，要求 $z_i>0$。
- 线性自由壁取 $B_i=A_{0i}+2A_{0i}(p_i-p_{0i})/\beta_i$。定义 $E_i=\beta_i/(2A_{0i})$，两腔同时满足
  $p_i-p_{0i}=E_{nat,i}(A_i-A_{0i}+C_s(p_j-p_{0i}))$，$E_{nat,i}=E_i/(1+C_s E_i)$，其中 $j$ 是对侧。等参考压力时可直接与被动隔膜模型对照。
- 使用 kappa 时，按参考面积处的切线刚度计算 $1/C_s=\kappa_T E_T+\kappa_F E_F$。也可直接指定 flapCompliance。$C_s=0$ 锁定膜片，保留自由壁顺应性。两种设置互斥。

在每个 Runge–Kutta 阶段，根据同一位置两腔更新后的实际面积，求解 $d-C_s[p_T(B_T=A_T-d)-p_F(B_F=A_F+d)]=0$。开区间 $(-A_F,A_T)$ 中残差严格递增，采用带括区间的 Newton 法。不存在正面积解时重试或报错，禁止裁剪单独一腔。

记 $b_i=\partial B_i/\partial p_i$，有

$$
D=\frac{\partial(A_T,A_F)}{\partial(p_T,p_F)}
=\begin{pmatrix} b_T+C_s&-C_s\\-C_s&b_F+C_s\end{pmatrix},\qquad K=D^{-1}.
$$

两腔通过 $K_{TF}=K_{FT}>0$ 传压。锁定膜片时该项为零。由此也可看出，使另一腔的面积沿程变化会产生动量响应，即使本腔的面积梯度为零。

## 守恒通量、非守恒项和源项

基本方程为

$$
\partial_t A_i+\partial_x Q_i=S_{A,i},\qquad
\partial_t Q_i+\partial_x(Q_i^2/A_i)+\frac{A_i}{\rho}\partial_x p_i
=-f_i u_i+S_{Q,i},\qquad u_i=Q_i/A_i .
$$

轴向惯性采用原 1D 基本模型的单位动量修正系数。默认准稳态摩擦系数为 $f_i=2\pi(\gamma_i+2)\mu/\rho$。可选的 [Zielke 壁面源项](../validation/dissection/zielke.md)用速度历史和当前管径代替这一阻力。共享膜片对动量的影响通过压力势和交叉梯度进入。若直接对两个独立管道分别使用旧压力势，会遗漏对侧面积和空间变材料产生的项。

取 $\partial_{p_i}\Psi_i=B_i$。平方根律的 $\Psi_i=\beta_i A_{0i} z_i^3/3$，线性律的 $\Psi_i=A_{0i}\pi_i(1+\pi_i/\beta_i)$，$\pi_i=p_i-p_{0i}$。把膜片压力势的一半放入每腔，即 $\Phi_i=\Psi_i+C_s(\Delta p)^2/4$。令 $m=(A_{0T},A_{0F},\beta_T,\beta_F,p_{0T},p_{0F},C_s)$，有精确微分关系

$$
A_i\,dp_i=d\Phi_i+\frac{s_i d}{2}(dp_T+dp_F)
-\left.\partial_m\Phi_i\right|_p dm .
$$

相应的动量方程可写成

$$
\partial_tQ_i+
\partial_x\left(\frac{Q_i^2}{A_i}+\frac{\Phi_i}{\rho}\right)
+\frac{s_i d}{2\rho}\partial_x(p_T+p_F)
=\frac{\left.\partial_m\Phi_i\right|_p m_x}{\rho}-f_i u_i+S_{Q,i}.
$$

两腔非守恒项等大反向。材料均匀时总压力势是 $\Psi_T+\Psi_F+C_s(\Delta p)^2/2$。在变截面、变刚度、变参考压力或变顺应性时，必须保留材料源项。写成面积梯度形式时，令 $p'_m=-K(\partial_m A|_p)m_x$，则非守恒系数、通量雅可比和几何源为

$$
N_{ij}=\frac{s_i d}{2\rho}(K_{Tj}+K_{Fj}),\qquad
F_{Q_i,A_j}=\frac{A_i}{\rho}K_{ij}-N_{ij}-u_i^2\delta_{ij},\qquad
F_{Q_i,Q_j}=2u_i\delta_{ij},
$$

$$
S_{m,i}=\frac{1}{\rho}\left(
\left.\partial_m\Phi_i\right|_p m_x-\frac{s_i d}{2}(p'_{m,T}+p'_{m,F})\right).
$$

[解析接口](../include/eoncardio1d/Dissection.hpp) linearize 分别返回上述项和固定 $A,Q$ 时通量的显式空间导数。几何源不包含摩擦或破口。有限体积计算直接在压力变量上积分同一微分关系，避免重复计入几何源。

### 破口

位于单元 $k$ 的破口满足 $R q+K_o |q|q=\Delta p$。$R>0$，给定有效孔口参数时 $K_o=\rho/(2(C_d A_o)^2)$。允许逆向交换，也允许在同一单元放多个有独立标识的破口。每个破口贡献

$$
S_{A,i}=-s_i q/\Delta x_k,\qquad S_{Q,i}=S_{A,i}u_{\mathrm{donor}} .
$$

$q>0$ 时取真腔供体速度，$q<0$ 时取假腔供体速度。该闭合假设交换血液携带供体轴向动量，忽略局部射流方向及破口惯性。对腔求和，交换的质量与轴向动量贡献分别抵消。封堵的实现是移除对应破口，保留膜片及其余破口。

## 配对网格与推进

1. 整个配对段只保留一套网格。两个 label 按 trueLumen 和 falseLumen 查找，YAML 列表次序无关。每个轴向面 $x_0,\ldots,x_M$ 必须逐个相等且严格递增。不同长度、内部错位或反向排序均拒绝。截面 $j$ 的两腔中心和宽度由同一对面计算。sn 和 tn 表示水力端口，四个编号互异，防止误把配对位置接成连通节点。
2. 以 $A_T,Q_T,A_F,Q_F$ 的单元平均量同步推进。默认在二阶时限制重构 $p,Q$，单元两侧及内部都积分压力路径。任一腔的重构不满足正面积和亚临界条件时，两腔一起退回常数重构。
3. 默认跨面使用局部 Lax–Friedrichs 波动分裂。路径在 $p_i,A_{0i},1/\beta_i,p_{0i},C_s$ 中线性插值，三点 Gauss 积分恰好覆盖两种壁律产生的最高五次多项式。实现把势跳量减去几何源合并计算，避免大数相消。面积数值耗散仅使用 $\int D\,dp$，因此沿程压力恒定、零流量的材料台阶不会产生虚假扩散。两腔各有唯一的守恒质量通量。
4. 令 $H=\sqrt{\mathrm{diag}(A)}K\sqrt{\mathrm{diag}(A)}/\rho$，$U=\mathrm{diag}(u)$。波速满足 $\det((\lambda I-U)^2-H)=0$。要求 $H-U^2$ 正定，以保证亚临界区各有两个正负特征速度。波速上界为 $\max |u_i|+\sqrt{\lambda_{\max}(H)}$。边界用内侧状态线性化的两支入射特征同时满足两腔端口条件，允许一腔封闭、另一腔给定压力、流量或阻力。强非线性入射波的精确边界黎曼解尚未实现。
5. 两阶段 SSPRK2 共用步长。同时限制波速、黏性摩擦、破口的压差松弛和供体体积。试算未通过时两腔一起回滚，缩小步长，重新采样边界。波形折点强制落在步末。收支使用同一对阶段通量与权重，各破口正向与逆向体积分开累积。

## 输入与输出

| 设置 | 含义 |
|---|---|
| solver.reconstruction | 默认 `pressure`。`total_head` 在局部总压中计入所用阻力模型的稳态部分，保持[亚临界流动平衡](../validation/dissection/total-head.md) |
| 血管 gamma_profile | 默认 9。准稳态摩擦可指定一个正数或 M 个逐单元正值，2 对应抛物线。见[非圆截面试验](../validation/dissection/sections.md) |
| solver.wall_friction | 默认 `quasi_steady`。`zielke` 要求正黏度，包含稳态阻力。未给 `wall_kernel` 时忽略有效的 `gamma_profile` 设置 |
| 血管 wall_kernel | `zielke` 专用。[由非圆截面计算](../validation/dissection/section-kernel.md)的无量纲阻力参数。可给一个对象或按单元给 M 个对象，不能与 `gamma_profile` 并用 |
| solver.scheme | dissection。原单管和 CoupledNetwork 分别推进的路径不接受此配置 |
| solver.energy_audit | 默认关闭。设为 `true`，启用[机械能收支](../validation/dissection/energy.md)并逐步输出 energy.csv |
| solver.order、Ccfl | 空间阶数 1 或 2，默认 2。CFL 默认 0.4，上限 0.5 |
| solver.dt、nsteps | 二选一，步长上限分别为 dt 秒或 Period/nsteps 秒。dt 可以大于周期。两项均省略时按稳定性自适应，波形折点和周期末仍会截断步长 |
| sn、tn | 四个端点使用互异的正整数，可以跳号 |
| Period、cycles、OUTPUTNSTEP、outputCycles | 以秒为单位的周期、拍数、按已接受步计的快照间隔和开始输出的拍号（从零起）。初态及保存拍的末态均输出 |
| solver.outputSamples | 可选正整数 N，与 OUTPUTNSTEP 互斥。每个保存周期按 T/N 至 T 的 N 个等间距时刻输出已接受场。采样时刻会截断自适应步长，初态单独保留，逐步守恒记录不抽样 |
| dissection.wall | sqrt 或 linear，默认 sqrt |
| dissection.flapCompliance、kappa | 前者为 m²/Pa 的标量或 M 个单元值，后者是两个无量纲的非负权重，至少一个为正 |
| dissection.tears | 可省略。每个破口设置 id、cell（从零计）、R（Pa·s/m³），可另设 area（m²）及 Cd，默认 Cd=1 |
| 血管 M、L 或 xLists | 均匀网格的单元数和长度，或 M+1 个轴向面坐标（m）。xLists 可非均匀，允许省略 M、L |
| A0、R0、RLists | 分别为截面积、等效半径或面半径，三选一。面半径和面厚度在相邻两面取平均得到单元值 |
| beta 或 E | 直接给压力尺度，或使用 $\beta=Eh/[(1-\sigma^2)r]$。后者配 h0、hR 或 hLists。RLists 与 hLists 需要 xLists |
| Pd、Pext、Pinit、Qinit | 舒张参考压、外压、初始内压及轴向流量。默认初压为 Pd+Pext，默认初流量为零。单元属性可用标量或 M 个数给定 |
| inlet、outlet | wall，或包含 type 与 value 的映射。type 可为 flow、pressure、resistance。阻力模式增加 R，满足 $p=value+R Q_{out}$。value 可为常数或覆盖一拍且首末值相同的 [时间, 值] 列表 |
| dissection.periodic | 仅用于轴向周期检验，同时连接两腔各自首末端，不能另给端口条件 |

- paired.csv 逐单元同步记录轴向面、中心、两腔实际面积、流量、压力、压差、面积转移和膜片顺应性。启用 `zielke` 后附加 `WSS_T_Pa`、`WSS_F_Pa` 两个有符号壁面剪切应力。
- balance.csv 每个已接受步记录各腔储血量、步内进出体积与破口交换体积。各腔 defect 为从初态累计的“储血变化减去净流入”，单位 m³。
- tears.csv 逐破口输出步末压差、瞬时流量、该步净转移体积和累计正反向体积。瞬时流量乘步长通常不等于该步的两阶段积分。

C++ 接口位于 [Dissection.hpp](../include/eoncardio1d/Dissection.hpp)。由 [Dissection.cpp](../Dissection.cpp) 实现本构、数值路径、边界和时间推进，[DissectionRun.cpp](../DissectionRun.cpp) 负责输入与输出。[单元测试](../tests/dissection.cpp) 和 [命令行测试](../tests/dissection_cli.py) 可作为调用示例。

## 数值验收

在 EONCardio1D 的 fcc798a4fb11fbdaa15e1a2d2eb947f101cd438e 上应用此功能，使用 macOS arm64、AppleClang、Release 严格浮点和单进程验证。以下都是合成测试，未校准患者数据。

- 对照线性被动隔膜压力方程、平方根管壁律、零膜片顺应性的原动脉通量及解析压力切线。用独立 Simpson 积分核对跨面力，用有限差分对照守恒通量、非守恒项和变材料源项。
- 逐点检查非均匀网格。两腔压力分别恒定但相差 300 Pa，在变半径、壁厚与顺应性下仍保持静止。除节点数不相等外，还专门拒绝单个轴向坐标只差一个双精度浮点间隔的情况。
- 无破口且假腔两端封闭，仅在真腔施加 300 Pa 压力脉冲。膜片锁定时假腔无响应。$C_s=4\times10^{-9}$ m²/Pa 时，假腔峰值压力变化 147.815 Pa，最大储血变化约 $3.4\times10^{-21}$ m³。
- 在相同线性管壁的周期域，同相与反相小扰动的理论波速分别为 $\sqrt{A_0/(\rho b)}$ 和 $\sqrt{A_0/(\rho (b+2C_s))}$。归一化面积 L1 误差如下，分母为输入面积振幅。

| 单元对数 | 同相 | 反相 |
|---:|---:|---:|
| 32 | 0.010509 | 0.009215 |
| 64 | 0.002716 | 0.002417 |
| 128 | 0.000671 | 0.000619 |

[加密脚本](../validation/dissection/refine.py)固定破口中心在 0.022 和 0.218 m。下表列出首拍的逐破口输送体积，单位 mL。正反向体积均为非负数。峰值指两个破口、所有已接受步的最大绝对压差。

| 单元对数 | CFL | 近端正向 | 近端反向 | 远端正向 | 远端反向 | 峰值压差 Pa |
|---:|---:|---:|---:|---:|---:|---:|
| 60 | 0.42 | 1.624879 | 1.511372 | 0.503382 | 0.539924 | 349.536 |
| 60 | 0.21 | 1.624875 | 1.511366 | 0.503383 | 0.539928 | 349.538 |
| 60 | 0.105 | 1.624875 | 1.511365 | 0.503383 | 0.539929 | 349.540 |
| 180 | 0.42 | 1.625804 | 1.512884 | 0.502031 | 0.537709 | 353.696 |
| 540 | 0.42 | 1.628069 | 1.514480 | 0.499839 | 0.536155 | 355.857 |

五组每腔最大累计体积偏差均小于 $4\times10^{-19}$ m³。180 到 540 对单元的四个方向输送量变化不超过 0.44%，峰值压差变化约 0.61%。空间加密时 CFL 固定，步长也随之缩短。各方向体积变化未呈现一致的渐近阶次，不能据此宣称点破口解的二阶收敛。

本页描述单个配对段及其 C++ 端口采样器。多分支或多个配对段使用[夹层网络求解器](dissection-network.md)，在每个时间积分阶段联立求解两腔特征线、分叉、末端与可选的节点破口。两种模式均未包含主动房室运动、膜片惯性接触、黏弹性或完全塌陷。单拍结果不代表周期稳态或实验符合程度。
