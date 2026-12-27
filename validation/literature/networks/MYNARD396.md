# Mynard & Smolich 2015 全循环时域验证

[原文](https://doi.org/10.1007/s10439-015-1313-8) 表 1 至 6、图 2 和两份补充工作簿。旧版图 4 驱动的频域模型保留在 AUTONOMOUS.md。时域算例使用本验证目录的独立 C++20 交错网格求解器，未调用生产有限体积内核。原文使用有限元。程序从参数和初始状态出发，不需要任何图 4 波形驱动。无现成参考时可单独运行求解器。

## 2016 年勘误与本地检查

[勘误 DOI](https://doi.org/10.1007/s10439-016-1564-z)与[勘误正文](https://paperity.org/p/75430683/erratum-to-one-dimensional-haemodynamic-modeling-and-wave-dynamics-in-the-entire-adult)说明原刊表 4 的左右房参数颠倒。默认 `erratum` 取 LA 0.033、RA 0.050，单位为 g·cm⁻⁷·s⁻¹。旧命令 `text` 与其等价。`table` 仅重放勘误前的 LA 0.050、RA 0.033。前面三种方式在式 T6 中取同侧心室流出道入口流量。[作者稿正文第 6 页](https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/bb32f23b-2670-5130-90a2-8fb1f521734a/content#page=7)也提及心室容积变化率。可另用 `net` 在勘误后的系数下取心室流出量减去相应房室瓣流入量，即 $-dV/dt$。仅 T6 使用这个变化，T8 的源阻力仍按心腔流出量处理。

每次运行的 `settings.csv` 给出实际系数、流量定义、时间步数和边界控制。审计脚本会检查它们与模式是否一致。历史输出如果缺少这份文件则标记 `unknown`。`mynard_fit.py --mode` 默认使用勘误值，记录拟合与迁移各自的模式。三个指标的最大相对误差小于 0.001 时才写入 `calibrated: true`，这个判断不代表文献验证通过。

[作者稿图 4 读数摘要](mynard-figure4.json)来自墨尔本大学 53 页 PDF 的第 50 页。该版本的图像尺寸为 1890 × 1992，使用 pypdf 和 Pillow 读取。按面板坐标轴的墨迹质心校正起点，0.8 s 刻度距起点约 221 像素，纵轴量程为 168 像素。靠近纵轴的三个像素使用首个有效列值，其余按列读取。与期刊 PDF 的 3969 × 4206 灰度图分开校验和标定，保留期刊版的 PyMuPDF 读取路径。只读取 Model 列，不缩放到表中目标。原始补充表仍要求与 `mynard_tables.py` 内两项 SHA-256 相同。

两个不需要论文文件的 CTest 验证心腔实现和 396 段**合成**回路。前者在 3200 个相位与模式组合上检查 T6，另查心包与瓣膜。后者构造 948 个节点、1114 条连接、24 个层单元，覆盖 4 个调用方式、出错输入和损坏输出。每组 2 拍、每拍 1600 步，末拍容积收支的节点及逐段最大绝对误差均在 $5.6\times10^{-13}$ mL 以内。合成回路没有使用作者的解剖结构或测点，运行结果只走独立收支审计 `audit_raw`。这组检查没有完成两张作者工作簿驱动的全网复算。

## 操作

在仓库根目录设置 N、B、O，参考同目录 README 准备验证构建、两个工作簿所在的 author 目录和 PDF 变量。输出位置要求全新。控制线程数保证小矩阵计算可重复。

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
N=validation/literature/networks
B=build-lit
O=output/mynard-time
mkdir -p "$O"
cmake --build "$B" --target literature-resistance literature-mynard396 literature-mynard-heart
ctest --test-dir "$B" -R '^mynard-' --output-on-failure
bash "$N/run.sh" mynard396 data author "$B" "$O/mynard"
python "$N/mynard_digitize.py" "$PDF" "$O/figure4.csv" --summary "$O/figure4.json"
X="$B/literature-mynard396"
python "$N/test_mynard_time.py" "$O/mynard" "$O/figure4.csv" "$X"
python "$N/mynard_closed.py" "$O/mynard" "$O/grid" --dx .02
python "$N/mynard_closed.py" "$O/mynard" "$O/grid10" --dx .01
run_mynard() {
    "$X" "$O/$2/network.dat" "$O/$1" "$3" "$4" 0 "$5" "$6"
    python "$N/mynard_validate.py" "$O/$1" "$O/figure4.csv" "$O/score_$1"
}
run_mynard main grid10 40 3200 1 erratum
run_mynard space grid 40 3200 1 erratum
run_mynard timehalf grid10 40 1600 1 erratum
run_mynard passive grid10 40 3200 0 erratum
run_mynard table grid10 40 3200 1 table
run_mynard net grid10 40 3200 1 net
run_mynard long grid 100 1600 1 erratum
```

另行校准时，保留上面的基准结果。校准仅使用表 6 心输出量、主动脉均压和肺动脉均压。限制范围是本次实验的数值选择。粗网格上用初始差分雅可比和 Broyden 更新近似求根，查看 history.csv 了解残差。脚本保存最后一次迭代结果，不能自动认定拟合成功。

```bash
python "$N/mynard_fit.py" "$O/grid" "$X" "$O/fit"
python "$N/mynard_fit.py" "$O/grid10" "$X" "$O/transfer" --steps 3200 --apply "$O/fit/fit.json"
python "$N/mynard_fit.py" "$O/grid" "$X" "$O/extended" --beats 100 --apply "$O/fit/fit.json"
for name in transfer extended; do
  python "$N/mynard_validate.py" "$O/$name/simulation" "$O/figure4.csv" "$O/score_$name"
done
```

## 方程和假设

- 管内使用 cm、g、s、mL、mmHg。T1 以单元体积记账。T2 以相邻半段的速度惯性、黏性阻力及节点总压差求流量。T3 在上一时刻面积处取切线，保留 Voigt 项。T4 取塌陷压 −10 mmHg。速度头、部分非线性系数和心肌外压滞后一个内部步。半隐式一步法以稀疏消元求节点压，随后用同一股边流量更新两端体积。端点 A0 和波速来自两表处理脚本，半径及波速沿长度线性插值。每段奇数个单元，输出中点。
- T5 至 T11 采用四腔、心包、左右间隔及房室平面项。表 1 的 T9/T11 舒张项与作者 [2012 式](https://doi.org/10.1002/cnm.1466) 不同。这里按双 Hill 函数取 1/(1+g2)。主组按 2016 年勘误，使用同侧心室流量和右房、左房各自的系数。T12 至 T15 使用四个动态瓣膜，按冻结压差精确推进开启度，阻力中的绝对流量用旧值，面积低于 1e-8 cm² 时通量为零。初始速度和开启度均为零。
- T16 采用固定参考特征阻抗，初压按分压计算。未确认零流压力，默认 0 mmHg。肝脏单独处理双入口。冠脉按 [Mynard 等 2014](https://doi.org/10.1152/ajpheart.00603.2013) 及 2015 图 2 采用 8 个区域、24 层单元和 48 个储血腔。按穿支半径负三次方归一。T17 初始容积以补充表的 C1、C2 乘以 2.5/0.013、8/0.254 估计，Cpa、Cpv 各取相应总顺应性的 10%。R1:Rm:R2 取 1.2:1:0.5，T18/T19 依上步体积更新。层深 1/6、1/2 和 5/6，室间隔在右室和左室之间插值。pSIP 系数为 8.2 mL。
- 另行拟合的两个乘数只改变 19 条体循环及肝脏、29 条肺循环的 T16 电阻。初始参考分压保持不变。额外充盈量按 15 个体循环静脉储血腔的顺应性分配。没有更改 396 条几何或冠脉参数。拟合量不能作为作者原始参数。
- 图 4 取 24 个 Model 面板。评分使用末拍 0 至 799 ms，固定相位，按原图读数比较。图中胸主动脉、大脑中动脉等测点采用 AUTONOMOUS.md 中的映射。表 6 用 1 kHz 梯度近似压力变化率，E/A 以 350 至 649 ms 及 650 至 799 ms 的瓣口流量峰值估计。心率为输入。取门静脉 II 均压。两侧流量分别用于计算体、肺阻力。
- 原文收敛条件为全部血管相邻两拍峰压变化小于 1%。另报中点峰压和全段时空最高压两种算法。第一拍的变化率以 −1 标记。得分文件始终保留 paper_qualified=false。

## 输出字段

network.dat 为求解器输入。dofs、cells、edges、layers 和 topology 使用时域编号，nodes 和 links 为转换前的频域编号。边类型 0 是管内通量，1 为特征阻抗，2 为 T16 电阻，3 为分层冠脉电阻，4 为瓣膜。signals.csv 和 myocardium.csv 保存末两拍，后者 R1、Rm、R2 栏为作用于参考电阻的无量纲倍数。storage、transfers 与 ledger 记录末拍的起止体积和积分流量。储血腔的体积可含任意零点，只比较增量。测试覆盖拓扑、初始充盈、损坏样本、禁止覆盖和独立体积核算。
