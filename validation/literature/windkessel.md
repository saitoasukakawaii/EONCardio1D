# 四套网络的三元 Windkessel 标定与复跑

随附表格对应[提交 b25be4e7](https://github.com/saitoasukakawaii/EONCardio1D/commit/b25be4e7bac73d83ddd649a362b6f5c1cc9f9fea)。核对随附表格的源码摘要时，请在该提交上使用 `--current`。之后的版本增加了参考面积插值和狭窄惯性选项。用新版重跑 Xiao 的 18 组端面算例，所有已登记文件的摘要均与此版本一致。仅核对表格内容时可省略 `--current`。

在 ADAN17 上，放宽末端负载检查后，标定程序在第 22 个冷启动周期接受参数，脉压误差为 **0.94384%**。从同一份导出文件继续计算，第 29 周期首次越过 1%，第 48 周期达到 **1.01154%**。只看接受参数当时的收缩压和舒张压会漏掉这个问题。

![独立冷启动的脉压变化、工作量和分流误差](windkessel.png)

## 实验条件

[参数和算法](../../docs/windkessel.md)给出 RCR 电容周期映射和分流更新。压力标定依据 [Xiao 等人第 2.5 节](https://bloodflow.engin.umich.edu/wp-content/uploads/sites/165/2014/08/cnm_2598_Rev.pdf#page=6)，对相邻心搏差和稳态剩余误差的区分参考 [Pfaller 等人式 22–23](https://arxiv.org/pdf/2102.00107#page=6)。组合更新采用 [Broyden 的秩一更新](https://doi.org/10.1090/S0025-5718-1965-0198670-6)，正值约束和冷启动判据见实现。本页的步数和误差来自 EON 本地试验。

| 代号 | 输入和测点 | 目标舒张压 / 收缩压（Pa） | 末端数 | 独立复跑至少 |
|---|---|---:|---:|---:|
| CCA | [颈总动脉](../../input/cca/cca.yaml)远端，设置参考压 10900 Pa | 10900 / 16700 | 1 | 30 周期 |
| UTA | [上胸主动脉](../../input/uta_compare/uta.yaml)远端 | 9500 / 16800 | 1 | 30 周期 |
| ADAN17 | [17 段网络](../../input/adan17/adan17.yaml)入口 | 10922.4085 / 16020.1033 | 8 | 48 周期 |
| Xiao20 | [20 段主动脉](xiao.md)第 10 段远端 | 9500 / 16800 | 10 | 36 周期 |

每次在新目录运行。先标定并在标定进程内从原初态复核，导出 `*_new.yaml`，再由另一进程读入导出参数。后一次只改变记录选项、输出周期范围和总周期数，至少多算 15 个周期。逐拍使用所有步的端面极值和通量积分。容许误差分别作用于舒张压与脉压，为 1%，除非指定更严格的目标。

## 速度与误差

表内“评估”指重新求解整网的参数组数。“热 / 冷”依次为标定各轮累计周期数和独立初态验证周期数。步数为两者之和所用的全局步数，另起进程的长程复跑单独记录。两个压力误差均取长程复跑末周期的绝对相对值。`legacy` 只开启记录。`combined` 启用初压平移、Broyden 和负载检查。`split` 还要求实算分流相对目标的误差小于 0.1%。

| 网络 | 设置 | 评估 | 热 / 冷 | 步数 | 舒张压误差 | 脉压误差 |
|---|---|---:|---:|---:|---:|---:|
| CCA | legacy | 3 | 27 / 9 | 306063 | 0.105% | 0.023% |
| CCA | combined | 2 | 18 / 9 | 229481 | 0.700% | 0.366% |
| UTA | legacy | 5 | 33 / 12 | 859500 | 0.212% | 0.633% |
| UTA | combined | 3 | 24 / 16 | 764000 | 0.393% | 0.462% |
| ADAN17 | legacy | 11 | 73 / 22 | 713859 | 0.152% | 0.970% |
| ADAN17 | combined | 6 | 50 / 29 | 595533 | 0.232% | 0.391% |
| ADAN17 | split | 7 | 53 / 29 | 618224 | 0.216% | 0.481% |
| Xiao20 | legacy | 2 | 22 / 14 | 687600 | 0.368% | 0.435% |
| Xiao20 | combined | 2 | 23 / 18 | 783100 | 0.639% | 0.477% |
| Xiao20 | split | 3 | 27 / 18 | 859500 | 0.597% | 0.246% |

- CCA 少一次参数评估，两个压力误差都变大。Xiao20 本来只需两次评估，组合更新多用约 13.9% 的步数。ADAN17 单独启用 Broyden 时只评估 6 组参数，却要 865469 步。比较加速效果需要同时查看每组的周期数和冷启动成本。
- ADAN17 的 `loose_shift` 特意将 `finalLoadTol` 放到 1，作为提前停止的反例。使用正常负载检查的 `shift` 在冷启动第 33 周期通过，末周期脉压误差 0.84649%。入口平移基于并联分流近似，实算流量随网络和参数变化。单端离散周期映射无法保证整个网络已经收敛。
- 对末周期每个出口计算 $|(\bar Q_j/\bar Q_{\rm in})/f_j-1|$，$f_j$ 为归一化的目标份额。ADAN17 的最大值由 0.68154% 降至 0.00393%，Xiao20 由 1.55632% 降至 0.04112%。[逐出口结果](windkessel-results/terminals.csv)还提供份额的原始小数值。小支路目标极低时，绝对百分点差和相对份额误差会相差很大。
- 单个压力目标与流量分配不能唯一确定波形或材料性质。以 CCA 原设置为例，拟合后的近端阻力与参考值相差不到 0.001%，顺应性低约 2.48%。Xiao20 的原表与再标定波形差异见[图 13 和图 14 的独立读图](xiao.md)。这里的标定成功仅表示指定的数值检查通过。

## 复算和核对

在 EONCardio1D 根目录使用严格浮点的求解器和安装 PyYAML 的 Python。完整矩阵含 4 × 9 组通用设置及 2 × 4 组分流设置。具体参数由[实验脚本](windkessel_sweep.py)定义。每组生成 9 份可核验输入或结果。`--resume` 只接受相同二进制、源码、线程数和算例集合，并逐项核对已完成的文件。

```sh
lit=validation/literature
exe="$PWD/build-reference/HREATS-TFBLAB"
python3 "$lit/windkessel_sweep.py" "$exe" build/wk-study --threads 2 --cases xiao20 adan17 uta cca
python3 "$lit/audit_windkessel.py" build/wk-study --output build/wk-report
python3 "$lit/verify_windkessel.py" --directory build/wk-report --current
```

[独立核算](audit_windkessel.py)检查导出文件允许改变的字段、末端初压与周期固定点、参数更新、分流校正、首次满足冷启动条件的周期、末端电容收支以及各段和网络容积残差。`tight`、`split_tight` 收紧压力和周期阈值。`periodic` 只在首轮估算初压。`split_xiao` 沿用论文压力更新。`split_relaxed` 用 0.65 的指数校正份额。`exponential` 使用保持步内平均流量的指数积分。

无需原始轨迹即可运行 `python3 validation/literature/verify_windkessel.py`。它检查[清单](windkessel-results/summary.json)、[逐次标定](windkessel-results/cases.csv)、[独立复跑的每个周期](windkessel-results/holdout.csv)与逐出口表的内部一致性。`--current` 另核对当前实现和输入摘要。[绘图脚本](plot_windkessel.py)只读取通过检查的汇总，需 Pillow 和支持中文的 `--font` 字体文件。
