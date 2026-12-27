# 大型动脉网络算例

本目录扩展 EONCardio1D 文献验证驱动，链接 EONCardio0D 的数值内核。只对 Boileau B6 使用原有的定量通过标准。其他模型按简化假设分别输出误差和守恒记录。所有压力均为模型输出，仅用于研究复现。

## 准备

在 EONCardio1D 根目录执行。需要 Linux、C++20、gfortran、FFTW3、yaml-cpp、pkg-config 和 Python 3.12。0D 源码版本为 95066ca3ac506739d2c4b362c6f6421215ed6f1e。

```bash
python3 -m pip install "numpy>=2.0,<2.4" scipy pyyaml h5py lxml libcellml==0.7.2 scikit-sundae==1.2.0
cmake -S validation/literature -B build-lit -DCMAKE_BUILD_TYPE=Release \
  -DEONCARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D" -DEONCARDIO0D_NUMERIC_ONLY=ON
cmake --build build-lit --target literature-published-network literature-heart literature-resistance literature-transmission --parallel 4
N=validation/literature/networks
mkdir -p author output
unzip -q Arterial-Networks.zip -d data
(cd data && sha256sum -c SHA256SUMS.txt)
curl -fL https://ndownloader.figshare.com/files/2386684 -o author/Benchmark6_ADAN56.zip
for f in pwdb_model_configs.csv pwdb_onset_times.csv PWs_csv.zip; do
  curl -fL "https://zenodo.org/records/3275625/files/$f?download=1" -o "author/$f"
done
for f in GeometryData.mat model_params.mat; do
  curl -fL "https://raw.githubusercontent.com/jw-liu/cerebral-autoregulation-model/67610c4eed0ebb626eac380e9b323df6490b5560/$f" -o "author/$f"
done
bash "$N/run.sh" verify data author build-lit output/verify
bash "$N/run.sh" b6-2 data author build-lit output/b6-2
```

B6 只需要作者单包，无需其他数据。其余转换使用配套的 Arterial-Networks.zip 原有目录布局。输出目录应为新路径。可独立选择下列任务，长计算结束后用 diagnose.py 或 b6.comparison 复查原始轨迹。上游原件与运行生成的二进制文件不随仓库发布。

| 任务 | 输入及评价范围 |
|---|---|
| b6-10、b6-5、b6-2 | [Boileau 2015](https://doi.org/10.6084/m9.figshare.1586944.v1) 单包。77 段、31 个 RCR，24 周期。原仓库门限为 FVM 和 DCG 各 12 点，压力相对 RMS ≤2%，流量按参考峰值归一化的 RMS ≤5%，最后三周期相邻相对 L2 小于 0.001，质量误差小于 1e-12 m³。LCG、FEM、McC、STM 单独列出。|
| adan4041 | [Müller 2023](https://doi.org/10.3389/fphys.2023.1162391) 的 ADAN 动脉子网。用辅助单位导纳网络定向，交换反向段两端半径，保留 338 个环路。原 778 在一基编号中为 779。每段采用式 3 静态参考切线的端点均值，统一黏度，末端采用独立 15/85 分阻 RCR。自动任务只推进 0.5 ms 三角脉冲。另生成的 case 使用 B6 入口作工程对照。|
| closed | ADAVN 全部 4,402 段，每段一个线性 RLC 单元，稀疏后向欧拉与原生 0D 心脏交换血量。16 周期，STEPS=2400 或 4000。输出表 3 的九个指标。三条静脉回流汇合，取 4 m/s 静脉波速、0.01 mmHg·s/mL 回流阻力和总静脉顺应性 146 mL/mmHg。肺循环为初始切线，关闭房室平面项。未实现主动静脉瓣、Starling 电阻、心肌压迫、颅内压反馈、非线性黏弹壁及原文初始充盈量调整。|
| adan86、adan218 | [PMR 4ac](https://models.physiomeproject.org/workspace/4ac) 的 103、235 个血管模块映射为弹性 1D，B6 统一激励。按 pp_BC_type 取近端 R_T、远端 4 R_T，alpha 为 1。与原始集总闭环配置分开报告。|
| pmr86、pmr218、pmr86fix | 独立 CellML 参考回放。按 SED-ML 的时长和样本数，用 CVODE 与 SciPy BDF 积分同一生成方程。仅在临时副本中补齐导入组件的单位定义、合并封装和修复接口，记录量纲警告。原 86 模型 u_lv 固定为 0，fix 单独启用原文件注释中的左室压力式。|
| reymond | 本目录早期简化诊断沿用外部表格。采用原生黏弹壁、非定常剖面和心室耦合的新研究见[103 段重建](../reymond.md)。此处的简化配置根据 [Reymond 2009](https://doi.org/10.1152/ajpheart.00037.2009) 表 2、4、5。采用图示重建拓扑、100 mmHg 参考扩张性、图 1B 手工读取的近似等容弹性曲线、式 18–20 的内阻（κ=0.0005 s/mL）和理想瓣膜，特征阻抗按中点计算并限制为总阻力的 5% 至 40%。未实现原 Womersley 摩阻、黏弹壁及时变冠脉。诊断表按右侧中点输出最大、最小、时间均值，压力另列脉压。|
| pwdb、cohort | [PWDB](https://zenodo.org/records/3275625)。SUBJECT 默认为 1，可在 1–4374 中选择。以主动脉根部面积乘速度作入口，等相位闭合。中点等效 Eh 和线性弹性管壁，按作者 export_pwdb.m 选择 13 个测点（左肱动脉第 21 段 75%），边界取最近的单元中心。按 500 Hz 及 pwdb_onset_times.csv 的起点偏移对齐压力、流量，不做波形拟合。cohort 用 HR×SV 和积分锥管阻力在 0D 内核计算全人群稳态均压。|
| liu | [WithCAM](https://github.com/jw-liu/cerebral-autoregulation-model/tree/67610c4eed0ebb626eac380e9b323df6490b5560)。三种解剖变异，按原程序读取预计算的一维面积，不重算一维流场。每轮阻力更新由原生 0D 计算线性单位响应。采样压力恢复时序后，按来源程序拆分入口与出口归一化，和 initialize_model.m 的实验均值、Q_1D 流量分配比较。WithoutCAM 沿用作者的基线分流比例推算。|

如需复核时间常数敏感性，复制 ADAVN2023/model.json，仅把 S1 中两项心室 tau2_over_T 的 3 改为 0.4525（EON 示例 0.362 秒除以周期 0.8 秒），用 closed.py 的 --heart-config 传入。这个变体只用于定位差异，不能替换原附表。


## 全网扩展与交叉检查

在上面的构建配置下执行。每次计算指定不存在的目录。周期解支持复用已完成的 PMR 回放。计算 PWDB 瞬态时，配置和波形压缩包外还需要上述起点表。

```bash
bash "$N/run.sh" selftest data author build-lit unused
DIVISIONS=16 HARMONICS=64 bash "$N/run.sh" periodic4041 data author build-lit output/s4041
bash "$N/run.sh" pmr218 data author build-lit output/pmr218
PMR_TRACE=output/pmr218 bash "$N/run.sh" periodic218 data author build-lit output/s218
STEPS=4000 bash "$N/run.sh" devices data author build-lit output/devices4000
for i in 1 2 3 4 5 6; do
  SUBJECT=$i bash "$N/run.sh" pwdb data author build-lit "output/pw$i"
done
```

- periodic4041、periodic86、periodic86fix、periodic218 使用同一套线性频域 1D 算法。C++ 逐段组合传递矩阵，按 EON TerminalLoad 约定计算 RCR 导纳，Python 解稀疏节点方程。守恒检查包括每个频率的复流量残差和直流出入量差。selftest 用独立矩阵指数、锥管积分及瓣膜残差核对。该工具独立于非线性有限体积推进。
- 4041 以式 3 在参考截面处的导数建模，含对面积前因子的求导和黏性项。采用分段线性端值及逐段血液黏度。输入为 Boileau B6 规定流量与独立 RCR。16 等分及 64 阶时平均入口压 95.06 mmHg。不得与原始 ADAVN 闭环表 3 直接验收。
- 86 和 218 使用 PMR 最后 1 秒主动脉瓣流量作为规定入口，对照根部压力。PMR_TRACE 指向对应 pmr86、pmr86fix 或 pmr218 输出。原始 86 无射血，保留零激励结果，单独使用 periodic86fix 对照启用注释公式的参考。压力基准不作平移。
- spectra.npz 数组为从直流到最高阶的单边傅里叶系数，第一维按谐波编号排列。压力以 Pa 计，流量以 m³/s 计，近端流量沿当前定向，节点号从 1 开始。重建 N 点时令 N 大于最高阶的两倍，用 np.fft.irfft(x, n=N, axis=0)*N。segments.csv 按相同段序列出均值。
- devices 在 closed 的基础上拆分 S7/S8 的 83 个接头并增加 105 个静脉末端储血腔。式 19–23、40–42 的门控量按上一步压差精确推进，流量与全网压力隐式耦合。devices.csv 的列先按 S7 后按 S8，门控和流量各 83 列。肺循环式 24 每个宏步更新指数切线，黏性项用上一步末流量。静脉波速暂取 4 m/s，器件初始全开，面积下限取最大面积的百万分之一，颅内压固定为初始值。未实现全网非线性 1D、动态颅内压或心肌压迫，默认关闭首 3 s 充盈量调节。HEART_CONFIG 用于指定独立的敏感性配置。
- PWDB 用作者导出程序的 133.33 Pa/mmHg 还原压力，按各站的速度乘截面积求流量。稳态投影用锥管阻力的解析积分至第 21 段 75% 处。第 1–6 例是 25 至 75 岁六组基线。上一版取右侧中点且未使用各站起始时间的误差应作废。

## 作者补充资料复核

另需 PyMuPDF 1.26.6 和 openpyxl。将 tbme-Blanco-2364522-mm.zip、10439_2015_1313_MOESM1_ESM.xlsx 和 10439_2015_1313_MOESM2_ESM.xlsx 放入 author。每个输入按 SHA256 校验，保留原件。

```bash
bash "$N/run.sh" blanco15 data author build-lit output/b15
bash "$N/run.sh" blanco23 data author build-lit output/b23
DIVISIONS=8 bash "$N/run.sh" blanco15 data author build-lit output/b8
HARMONICS=96 bash "$N/run.sh" blanco15 data author build-lit output/b96
bash "$N/run.sh" mynard396 data author build-lit output/mynard

for name in timing combined; do
  python3 "$N/chamber_variants.py" data/ADAVN2023/model.json "$name" "output/$name.json"
done
FILL=1 STEPS=1600 BEATS=28 bash "$N/run.sh" devices data author build-lit output/s1
for name in timing combined; do
  HEART_CONFIG="output/$name.json" FILL=1 STEPS=1600 BEATS=28 bash "$N/run.sh" devices data author build-lit "output/$name"
done
HEART_CONFIG=output/combined.json STEPS=1600 BEATS=28 bash "$N/run.sh" devices data author build-lit output/nofill
HEART_CONFIG=output/combined.json FILL=1 STEPS=3200 BEATS=40 bash "$N/run.sh" devices data author build-lit output/fine
```

- [Blanco 2015](https://doi.org/10.1109/TBME.2014.2364522) 的两个实验均采用补充图 1 的冠脉末端压、图 2 的流量（按文献均值 112.116 mL/s 归一），以及 2023 网络的解剖、参考状态、总阻力及顺应性。新入口取代生成 case 时的占位流量。blanco15 使用 2015 表 I–III 的材料切线和式 6 的 20% 近端阻力分配。blanco23 保留原投影。黏度按 2023 穿支标记取值。图 3 的八个测点采用同名近端，双侧取右侧，吻合处取最宽的起始端。图线采样不作相位平移。输出 waves.csv 中 P 为 mmHg，Q 为 mL/s，ref 后缀代表数字化曲线。2015 表 IV 的 1436 条供血动脉与投影的 1471 个出口没有逐条配对。此计算用于跨版本诊断。
- [Mynard 2015](https://doi.org/10.1007/s10439-015-1313-8) 两张表按编号解析。式 3 和表 2 生成参考波速及 Eh，头颈和门静脉沿用对应体循环参数。平行数另列。肺血管顺应性按参考状态计算并加上相应血管床。主肺动脉至左房采用式 T2 的稳态黏性损失和 29 个固定参考阻力，以单位压差送入 EONCardio0D，并用独立节点矩阵核对。肺动脉瓣、右室流出道、特征阻抗耦合和 T16 变阻未包含在此直流测试中。其余分区仅导入，保留表中原始连接文本。
- [Müller 2023](https://doi.org/10.3389/fphys.2023.1162391) 2.4.4 节的目标为 2273.643 mL。FILL=1 以管网 C·p 加四心腔和三个肺腔的容积估算初值，在首 3 秒按顺应性比例向 105 个静脉储血腔均匀补充差额。此体积口径和分配方式属于降阶模型假设。timing 取 Mynard 表 4 的心室 τ₂=0.362 s，combined 再取 [2016 勘误](https://doi.org/10.1007/s10439-016-1564-z) 的左右心房 μAV=0.033、0.05（CGS）。这些跨论文敏感性设置并未修改 Müller 原表。未启用勘误时，降阶模型关闭房室平面耦合。

## Physiome 锥形血管网络与静脉回流对照

使用 [PMR 4ac](https://models.physiomeproject.org/workspace/4ac) 的 d0d05dca86894705e03d7bad752782f5354d166a 版本。若使用 PMR-ADAN-86-218.zip，新建目录后解压，将 CSV 下四张表复制到同级 PMR 目录。另可在原有 data/PMR 目录补入 main_ADAN-86-Tapered-ADV.cellml 和 BG_Modules_v2-ADV.cellml。这一组运行无需 Boileau 输入。

```bash
python3 "$N/test_pmr_compare.py"
bash "$N/run.sh" pmr86adv data author build-lit output/ref86
bash "$N/run.sh" pmr218 data author build-lit output/ref218
PMR_TRACE=output/ref86 bash "$N/run.sh" compare86adv data author build-lit output/h86
PMR_TRACE=output/ref218 bash "$N/run.sh" compare218 data author build-lit output/h218
export PMR_TRACE=output/ref86
ZERO_POUT=1 bash "$N/run.sh" fv86adv data author build-lit output/zero
bash "$N/run.sh" fv86adv data author build-lit output/mean
DX=0.005 bash "$N/run.sh" fv86adv data author build-lit output/fine
MATCH_COMPLIANCE=1 bash "$N/run.sh" fv86adv data author build-lit output/law
```

- pmr86adv 使用 422 状态的原始 ADV 心室方程。独立设置 20 秒回放，保留 4 条瓣膜单位警告。pmr218 为 714 状态。两者导出末 2 秒的 states.npz，单位为 SI。CVODE 和 SciPy BDF 使用同一组方程。两者相符仅检验求解一致性。
- pmr_network.py 按源文件逐一核验连接端口、拓扑、半径、长度、模量、壁厚公式及末端参数。用最后一秒的瓣口流量驱动动脉网。218 的周期边界处有非零流量，取首尾均值闭合。原始记录不变。
- compare86adv 和 compare218 默认每段 32 等分、192 阶谐波。降低分辨率可用 DIVISIONS=16 HARMONICS=96。zero、mean、dynamic 依次采用零压、两组静脉均压、两组时变静脉压力。elastic_matched 使用与 PMR 一致的参考弹性切线，wall 另含 0.01 s 黏弹项。以上均使用 C++ 一维传递矩阵。lumped 独立按 CellML 的集总元件重建，保留第二段从第一段近端取压的源连接和远端流量守恒。lumped_dense 将 86 的入口傅里叶积分从 1 kHz 加密至 10 kHz。集总对照仅验证动脉子系统，不是原生一维验证成绩。
- fv86adv 在原生非线性有限体积求解器运行 10 个周期，输入 1 kHz，输出 200 Hz。默认按末端分组给定固定静脉均压。弹性管壁的刚度正比于 E/(1−σ²)，σ=0.5。MATCH_COMPLIANCE=1 使输入模量乘以 0.75，对齐平均半径处的线性切线，单列结果。近端取第一单元中心，其他血管取中点。终端按电容容积变化加远端流出量重建末拍平均流入量。split_tv_pct 为末端流量占比绝对误差之和的一半，以百分点计。压力比较均使用 PMR 的 u_C，不作相位或均值拟合。fv218 是同一求解入口，当前 218 的新对照只覆盖频域。
