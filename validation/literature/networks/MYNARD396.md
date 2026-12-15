# Mynard & Smolich 2015 全循环时域验证

[原文](https://doi.org/10.1007/s10439-015-1313-8) 表 1 至 6、图 2 和两份补充工作簿。旧版图 4 驱动的频域模型保留在 AUTONOMOUS.md。时域算例使用本验证目录的独立 C++20 交错网格求解器，未调用生产有限体积内核。原文使用有限元。程序从参数和初始状态出发，不需要任何图 4 波形驱动。无现成参考时可单独运行求解器。

## 操作

在仓库根目录设置 N、B、O，参考同目录 README 准备验证构建、两个工作簿所在的 author 目录和 PDF 变量。输出位置要求全新。控制线程数保证小矩阵计算可重复。

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
N=validation/literature/networks
B=build-lit
O=output/mynard-time
mkdir -p "$O"
cmake --build "$B" --target literature-resistance literature-mynard396
bash "$N/run.sh" mynard396 data author "$B" "$O/mynard"
python "$N/mynard_digitize.py" "$PDF" "$O/figure4.csv"
X="$B/literature-mynard396"
python "$N/test_mynard_time.py" "$O/mynard" "$O/figure4.csv" "$X"
python "$N/mynard_closed.py" "$O/mynard" "$O/grid" --dx .02
python "$N/mynard_closed.py" "$O/mynard" "$O/grid10" --dx .01
run_mynard() {
    "$X" "$O/$2/network.dat" "$O/$1" "$3" "$4" 0 "$5" "$6"
    python "$N/mynard_validate.py" "$O/$1" "$O/figure4.csv" "$O/score_$1"
}
run_mynard main grid10 40 3200 1 table
run_mynard space grid 40 3200 1 table
run_mynard timehalf grid10 40 1600 1 table
run_mynard passive grid10 40 3200 0 table
run_mynard text grid10 40 3200 1 text
run_mynard long grid 100 1600 1 table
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
- T5 至 T11 采用四腔、心包、左右间隔及房室平面项。表 1 的 T9/T11 舒张项与作者 [2012 式](https://doi.org/10.1002/cnm.1466) 不同。这里按双 Hill 函数取 1/(1+g2)。主组采用表 4 的 RA 0.033、LA 0.050，text 组按正文交换。T12 至 T15 使用四个动态瓣膜，按冻结压差精确推进开启度，阻力中的绝对流量用旧值，面积低于 1e-8 cm² 时通量为零。初始速度和开启度均为零。
- T16 采用固定参考特征阻抗，初压按分压计算。未确认零流压力，默认 0 mmHg。肝脏单独处理双入口。冠脉按 [Mynard 等 2014](https://doi.org/10.1152/ajpheart.00603.2013) 及 2015 图 2 采用 8 个区域、24 层单元和 48 个储血腔。按穿支半径负三次方归一。T17 初始容积以补充表的 C1、C2 乘以 2.5/0.013、8/0.254 估计，Cpa、Cpv 各取相应总顺应性的 10%。R1:Rm:R2 取 1.2:1:0.5，T18/T19 依上步体积更新。层深 1/6、1/2 和 5/6，室间隔在右室和左室之间插值。pSIP 系数为 8.2 mL。
- 另行拟合的两个乘数只改变 19 条体循环及肝脏、29 条肺循环的 T16 电阻。初始参考分压保持不变。额外充盈量按 15 个体循环静脉储血腔的顺应性分配。没有更改 396 条几何或冠脉参数。拟合量不能作为作者原始参数。
- 图 4 取 24 个 Model 面板。评分使用末拍 0 至 799 ms，固定相位，按原图读数比较。图中胸主动脉、大脑中动脉等测点采用 AUTONOMOUS.md 中的映射。表 6 用 1 kHz 梯度近似压力变化率，E/A 以 350 至 649 ms 及 650 至 799 ms 的瓣口流量峰值估计。心率为输入。取门静脉 II 均压。两侧流量分别用于计算体、肺阻力。
- 原文收敛条件为全部血管相邻两拍峰压变化小于 1%。另报中点峰压和全段时空最高压两种算法。第一拍的变化率以 −1 标记。得分文件始终保留 paper_qualified=false。

## 输出字段

network.dat 为求解器输入。dofs、cells、edges、layers 和 topology 使用时域编号，nodes 和 links 为转换前的频域编号。边类型 0 是管内通量，1 为特征阻抗，2 为 T16 电阻，3 为分层冠脉电阻，4 为瓣膜。signals.csv 和 myocardium.csv 保存末两拍，后者 R1、Rm、R2 栏为作用于参考电阻的无量纲倍数。storage、transfers 与 ledger 记录末拍的起止体积和积分流量。储血腔的体积可含任意零点，只比较增量。测试覆盖拓扑、初始充盈、损坏样本、禁止覆盖和独立体积核算。
