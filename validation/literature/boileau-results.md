# Boileau 六组算例的本地复算

依据 [Boileau 等，2015](https://doi.org/10.1002/cnm.2732) 的[正文 §3.8、§4 及表 X](https://cronfa.swan.ac.uk/Record/cronfa22154/Download/0022154-24062016154300.pdf)，使用[作者发布的 Figshare v1 数据](https://doi.org/10.6084/m9.figshare.1586944.v1)。[结果文件](boileau-results.json)保留 21 次计算的输入标识、波形摘要和逐测点 RMS。六组最细网格及对应的加密检查均通过。B1 有两次粗网格失败。

本页保留 MC 的完整结果。另见[特征重构的逐项对照](characteristic-csl.md#公开数据交叉核对)，使用相同参考数据与网格标准。

## 最细网格结果

B2–B6 的各列为相对相应参考数据的最大 RMS 误差，单位为 %。每一列独立取测点最大值。压力按每个时刻的参考压力归一化，流量、半径变化及压差按各自参考峰值归一化。最后一列为本程序中、细网格同相位场量之间最大的相对 L² 差，包含记录的端点观测量。空间和 CFL 时间步同时加密，不能据此推断纯空间精度阶。

|算例|段数 / 单元数|对照数据|压力|流量|半径变化|入口减出口压差|加密差 %|
|---|---:|---|---:|---:|---:|---:|---:|
|B2 颈总动脉|1 / 126|三维|0.313|0.349|1.109|4.219|0.285|
|B3 胸主动脉上段|1 / 242|三维|1.306|1.748|2.601|6.482|0.151|
|B4 主动脉分叉|3 / 256|三维|0.486|1.176|4.309|—|0.042|
|B5 体外网络|37 / 5249|实验|3.773|25.660|—|—|0.128|
|B5 同一计算|37 / 5249|作者 FVM|0.100|0.305|—|—|0.128|
|B6 ADAN56|77 / 8931|作者 FVM|0.115|0.220|—|—|0.257|

B1 以 10 m 管内 0.05–9.95 m 的压力空间剖面比较作者 FVM 和 DCG 的 8 个时刻。输出的第 9 个时刻 1.8 s 只检查时间、空间坐标与压力面积关系。无黏和含黏流体的最大相对 L² 误差分别从 1000 格的 17.885% 和 17.623% 降至 2000 格的 5.237% 和 5.020%，再降至 4000 格的 1.755% 和 1.648%。两次粗网格均超过项目的 15% 阈值。中、细网格最大差 4.1705%，阈值 5%。

B4 分叉处取母管末端。此处对三维数据的压力、流量和半径变化误差为 0.460%、1.176%、4.077%。最细网格全部记录时刻的最大节点流量失配为 2.17×10⁻¹⁹ m³/s，总压失配为 5.28×10⁻¹¹ Pa。B2–B4 用当前时刻的入口流量和电容压力重新求解弹性端点，输出 `vessel_ends.csv`。端点没有使用最后一格的中心值。关闭额外观测后，九次计算的 `waveforms.csv` 均逐字节相同。

B5 的胸主动脉 II 流量偏差最大。另见[管壁黏性对照](../../docs/kelvin-voigt.md#37-段硅胶管网的体外对照)，该组实验保留本页的弹性基准。表 X 中作者的 FVM 在该测点与实验相差 25.43%。本程序与作者的一维解接近，体外实验差异仍然明显。B5 的 26% 上限只用于与论文给出的范围对照。以上结果适用于这批算例和这些测量量，不构成临床或发布资格认证。

## 输入、相位与检查

- [抓取程序](fetch_boileau.py)按版本核对大小和发布方 MD5。[合包程序](assemble_boileau.py)核对 6 个包、共 101 份数值文本的相对路径和 SHA-256 汇总值。独立生成的 ZIP 可能带有不同时间戳，跨次核验使用 `numerical_text_sha256`。
- [输入映射](prepare_boileau.py)将 kPa、mL/s、mm 转为 SI。B5 的 `mesh.txt` 第 10 列按 GPa·s/m³ 乘 10⁹，与 [Alastruey 等的表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/) 一致。这里以数值和原文核对单位，作者附件说明中的 Pa·s/m³ 标签与列值不符。B6 长度乘 0.01，阻力乘 10⁵，顺应性乘 10⁻⁵。
- 一维数据取完整周期。B2、B3、B4 三维记录的相位用 `(t + origin) % T`，起点分别为 8.855、19.1、28.6 s，相当于 55、0、0 ms 的偏移。B5 逐测点使用附件 `time_shifts.txt` 的 `tini`。在作者实际采样相位插值计算值，不拟合时差、幅值或阻力。
- B2–B6 采用 4、2、1 mm 目标网格，依次运行 12、24、32、24、24 个周期。使用 MC 重构、变径平衡及 `CoupledNetwork` 的直接负载接口。常规命令行 WK3 的时间推进另见[动脉边界验证](../arterial-boundaries.md)。
- [波形检查](audit_boileau.py)要求采样齐全、体积残差小于 10⁻¹² m³、负载储量重建误差小于 10⁻¹⁷ m³、末三周期相邻两次的相对 L² 差均小于 10⁻³。[端点检查](boileau_ends.py)独立复核壁律、流入、负载、节点流量和总压。[加密检查](audit_boileau_refinement.py)固定网格以外的输入，B2–B6 的中、细网格差限为 1%。这些工程检查与论文的参考误差分开判断。

## 复算

从 EONCardio1D 根目录执行。使用空的下载目录及新的计算目录。本次环境为 Apple Clang 21、arm64、严格浮点、串行 Release、Python 3.12.16、NumPy 2.5.5、PyYAML 6.0.5。文献项目还编译其他驱动，配置采用本地 EONCardio0D `fe97d8bea9857b1b222fe0b861efb96c65e772b5`。这六组只链接一维求解库。

```sh
s=validation/literature
b=build-literature
cmake -S "$s" -B "$b" -DCMAKE_BUILD_TYPE=Release -DEON_LEGACY_SST=OFF \
  -DEONCARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D"
cmake --build "$b" --target literature-published-network literature-single-pulse --parallel 4
python3 "$s/fetch_boileau.py" "$b/figshare-v1"
python3 "$s/assemble_boileau.py" "$b/figshare-v1" "$b/derived.zip"
python3 "$s/boileau_suite.py" "$b/derived.zip" "$b/evidence" --build "$b" > "$b/results.json"
python3 "$s/boileau_suite.py" "$b/derived.zip" "$b/evidence" > "$b/reaudit.json"
cmp "$b/results.json" "$b/reaudit.json"
```

加 `--cases 2 3 4` 可只运行指定算例。去掉 `--build` 后程序从原始数据重新生成输入并与求解器保存的副本逐字节比对，随后复核现有波形。单独调用 `prepare_boileau.py` 时，为 B2、B3、B4 指定 `--observe-ends` 可启用额外观测。完整波形、数据包和构建目录留在本地。历史审核清单中的外部评审仍需独立完成。
