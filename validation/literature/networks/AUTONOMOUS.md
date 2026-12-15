# 大动脉网络第五轮验证

与同目录 README 共用数据准备、验证构建和 PMR 固定版本。用 Python 3.12、NumPy 2、SciPy、libCellML 0.7.2、scikit-sundae 1.2、PyYAML、openpyxl、PyMuPDF。下列命令在 EONCardio1D 根目录运行，输出路径应全新。原始作者材料由使用者本地提供。

## 86 与 218

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
N=validation/literature/networks
B=build-lit
O=output/R5
mkdir -p "$O"
cmake --build "$B" --target literature-pmr-heart literature-published-network literature-transmission literature-resistance
python "$N/test_loop.py" data "$B/literature-pmr-heart"
bash "$N/run.sh" pmr86adv data author "$B" "$O/ref86"
bash "$N/run.sh" pmr218 data author "$B" "$O/ref218"
python "$N/pmr_rebuild.py" data "$O/rebuilt"
python "$N/pmr_score.py" states "$O/ref86" "$O/rebuilt" "$O/independent.json"
run_heart86() {
    name=$1
    shift
    mkdir "$O/$name"
    python "$N/pmr_loop.py" data "$O/$name/config.json" "$@"
    "$B/literature-pmr-heart" "$O/$name/config.json" "$O/$name/history.csv" > "$O/$name/log" 2>&1
    python "$N/pmr_score.py" native "$O/ref86" "$O/$name" "$O/$name/score.json"
}
run_heart86 source source
run_heart86 fine source --dx .005
run_heart86 c0 source --c0
run_heart86 source-equilibrated source-equilibrated
run_heart86 serial-equilibrated serial-equilibrated
run_heart86 warm-source source --snapshot "$O/rebuilt/states.npz"
run_heart86 warm-serial serial --snapshot "$O/rebuilt/states.npz"
PMR_TRACE="$O/ref218" MATCH_COMPLIANCE=1 bash "$N/run.sh" fv218 data author "$B" "$O/native218"
mkdir "$O/dyn218"
python "$N/pmr_dynamic.py" data "$O/ref218" "$O/dyn218/config.json"
"$B/literature-pmr-heart" "$O/dyn218/config.json" "$O/dyn218/history.csv" > "$O/dyn218/log" 2>&1
python "$N/pmr_score.py" native "$O/ref218" "$O/dyn218" "$O/dyn218/score.json"
```

- 86-Tapered-ADV 独立实现通过拓扑、几何和参数重建 319 个血流动力学状态，省略 103 个单向被动输运状态。两个实现共用 CVODE，方程组装路径独立。源模型四条单位警告保留。
- 自主射血驱动读取一次配置。四个心腔、五段肺循环、六段体静脉和 43 或 95 个 RCR 通过原生有限体积网络交换流量。血管使用线弹性切线匹配，E 取原值的 0.75，Pd 取零。末端忽略微小惯性，电容压相对静脉压力定义。86 以理想瓣膜压差平方关系耦合，218 使用上一子步根压、冻结压差更新瓣叶、隐式二次阻力更新流量，允许反流。218 日志的理想瓣膜残差字段不适用。
- source 将近端末端流量同时用于右房回流和体静脉激励。守恒量只包含动脉、肺循环和心腔。serial 让远端流量经体静脉回右房，守恒量含全部储血项。单独运行 serial 原初值约 77 ms 后右房容积失效，预期报错，勿用于评分。equilibrated 将体静脉初压设为初始右房压，从右室等量转移容量。warm 取独立重建末状态。所有快照只初始化血管压力，一维管内初流量仍为零。
- c0 仅将升主动脉替换回原始两半电容和串联 RL。按源连接用近端黏弹压驱动 C2，流量从远端半电容扣除。报告的根压为近端电容压。其他自主组报告入口面压力。二者测量定义有别。
- 218 从第 19.5 秒初始化，原模型振荡器初相位 0.1。评分按快照时间在参考末周期循环取样，偏移固定 0.5 秒，不做寻优。fv218 单独使用规定入口与静脉均压。所有波形比较均属 PMR 跨模型验证。

## Mynard & Smolich 2015

```bash
bash "$N/run.sh" mynard396 data author "$B" "$O/mynard"
python "$N/mynard_digitize.py" "$PDF" "$O/figure4.csv"
for h in 96 192; do
    for model in m t; do
        opts=()
        if [ "$model" = t ]; then opts=(--pzf 0); fi
        python "$N/mynard_wave.py" "$O/mynard" "$O/figure4.csv" "$B/literature-transmission" "$O/$model$h" --h "$h" --div "$((h/12))" "${opts[@]}"
        python "$N/mynard_check.py" "$O/mynard" "$O/figure4.csv" "$O/$model$h"
    done
done
```

PDF 指向与哈希匹配的正文。两份原始表由 mynard396 整理。图 4 的 Model 列按横轴 0 至 0.8 s 取样，起始约 13 ms 使用首个有效列值。将 AoRt 与 MPA 流量作为相应流出道入口流量近似，两侧心房压力给定，瓣膜为理想通路。20 条其余曲线与血管中点比较。DTA 取 I，右大脑中动脉取 M1，左浅颞动脉取 LSupTemp。拼写和汇合假设可在 mapping.csv 查看。

T2 稳态压力梯度中密度抵消。T3 在 A0 处线性化，黏弹项保留。传递矩阵中的单位厚度编码等效模量乘厚度，不能作为壁厚数据。使用特征阻抗与并联血管数。固定参考阻力和 T16 分开计算。T16 的零流压力暂取 0 mmHg，由参考压力分压求基准值。冠脉各层按参考电阻并联，区域权重按穿支半径负三次方归一。未实现心肌压迫、动态冠脉电阻、完整非线性管壁与心脏。评分用于定位误差。独立 RK4 核对直流与前八阶谐波的普通连接点，血管床仅核对直流，T16 的平均电流采用输出记录。
