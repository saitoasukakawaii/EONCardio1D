# Fossan 96 段动脉网络复核

本组包含 [92 个原生算例](fossan-results/runs.csv)，共 2,440 个周期、41,408,000 步。另用 [eon-budget](../../docs/arterial-budget.md) 独立复跑 9 组，共 5,184,000 步。每次复跑都核对了原程序逐周期记录的 SHA-256。[汇总清单](fossan-results/summary.json)记录源文件、二进制文件、输入及各结果表的摘要。

本组结果的源文件摘要对应[合并 CUDA 前的开发提交 e1b8dbd](https://github.com/saitoasukakawaii/EONCardio1D/commit/e1b8dbd21b10621f97c8a4e5b84fe66b9dcaa4a6)。

## 依据与范围

[Fossan 等，2018](https://doi.org/10.1098/rsif.2018.0546)研究如何减少 1D 网络的血管段数。[补充材料](https://doi.org/10.6084/m9.figshare.7422920.v1)给出编号和参数。[作者公开的 STARFiSh 测试算例](https://github.com/Fredf10/starfish_networkReduction_tmp/tree/266211a163eef152f44a900a01498886b0855b04/UnitTesting/Full96Model)包含 XML 与三周期 HDF5。用它检验基线压力、流量和面积。病变对照来自[论文图 13–17](https://pmc.ncbi.nlm.nih.gov/articles/PMC6303799/)，没有对应的完整病变时序。所有误差都针对计算模型，不能当作临床验证结果。

原入口 CSV 未随测试算例公开。把存档入口流量按 0.8 s 折叠，构造分段线性输入，每搏 82.7473 mL。采用 `radiusType: linear_area` 在两端间线性插值参考面积。`linear`、`exponential` 和仅用第一周期的 `first` 为独立对照。

- [逐段对照](fossan-results/archive.csv)在参考解末周期的 160 个原始时刻比较入口、中点和出口。2 mm 档 96 个中点按式 2.13a 计算，压力和流量误差的中位数分别为 0.0793% 和 0.0761%。流量最大值为 3.775%，出现在 61 号段。该支路的微弱平均流在两套解中方向相反，见[支路记录](fossan-results/branches.csv)。
- [全步能量收支](fossan-results/work.csv)中，健康工况末周期的全网能量残差在 4、2、1、0.5 mm 四档依次为 0.318、0.0812、0.0204、0.00510 mJ。[逐段收支](fossan-results/impulse.csv)另列速度方程的有符号残差和绝对残差。网格和固定时间步同步减半，不能据此单独推断空间阶数。
- [缩窄对照](fossan-results/lesions.csv)以 18 号段中点为位置假设。直径减半对应面积减少 75%，长度 1 cm。主算例从分布段扣除这段长度并使用 `stenosis_inertia: false`，另测保留长度、缩窄位置、锥度坐标和惯性项。详见[逐步损失](fossan-results/losses.csv)。
- [曲线比较](fossan-results/panels.csv)与[坐标和采样核对](fossan-results/axes.csv)区分实线与虚线。120 次/分、每搏 44 mL 对应平均流量 88 mL/s。附录给出的起算压力和阻力倍数与这组入口的计算结果有差距。名称含 `amplitude` 的试验会改变实际每搏量，仅用于检查输入重建的敏感性。
- [图 4 的右颈内动脉](fossan-results/ica.csv)分别比较 12、77、64、94 号段，并核对[前 11 个谐波](fossan-results/harmonics.csv)。图示和存档均支持 64 号段入口。图 4 与图 6 的 25 段保留集合不同。60 号切口拟合时，时间常数达到搜索边界。因此图 4 另列混合负载和固定顺应性对照。

## 降阶评估

[周期 RCR 拟合](../../scripts/fit_rcr.py)只用健康全网的切口数据。给定周期压力和流量，固定总阻力，按式 2.13a 最小化压力的平均绝对相对误差。输入 CSV 表头须为 `time_s,pressure_pa,flow_m3_s`，时间等间隔且不重复周期终点。示例命令为 `python3 scripts/fit_rcr.py samples.csv --period 0.8 --pout 666.6`。可用 `--impedance` 提供特征阻抗作为非被动拟合时的回退值。非正平均流量、不可辨识的时间常数等情形会报错。

[相对同工况全网的误差](fossan-results/reductions.csv)与[不同网格及状态下的变化](fossan-results/changes.csv)分列。按论文表 1 的健康状态目标，周期拟合法的结果如下。

| 保留段数 | 比较量 | 原文误差 | 本次误差 | 原文阈值 |
|---|---|---:|---:|---:|
| 31 | 四处压力的平均误差 | 0.33% | 0.350% | 0.4% |
| 25 | 右颈动脉远端流量 | 0.87% | 0.876% | 0.9% |
| 5 | 右颈动脉远端流量 | 3.35% | 3.420% | 3.4% |

5 段模型略超阈值。61 号切口存在逆向平均流，60 号切口缺少可辨识的有限时间常数，不能按同一方法为图示的两个脑动脉网络给出完整的被动负载。43 段和 28 段为保留更多交通血管的敏感性对照。

## 复算

在仓库根目录使用已构建的严格浮点程序、Python 3.12、NumPy 2、SciPy、PyYAML、h5py 和 pypdf 6.21.4。仅第一步请求公开数据。原始算例、PDF、HDF5 和全部轨迹存放在构建目录，需预留数 GiB。运行时使用空目录。无须联网的合成检查可直接执行 `python3 -B -m unittest discover -s validation/literature`。

```sh
set -e
lit=validation/literature
out="$PWD/build/fossan"
src="$out/author"
exe="$PWD/build/HREATS-TFBLAB"
python3 "$lit/fossan_source.py" "$src" --fetch
python3 "$lit/fossan_study.py" "$exe" "$src" "$out/baseline" --cases \
  healthy_4 coarctation_4 ageing_4 healthy_2 coarctation_2 ageing_2 healthy_1 coarctation_1 ageing_1
python3 "$lit/fossan_study.py" "$exe" "$src" "$out/controls" --cases \
  split retained inertial first linear exponential csl half_dt
python3 "$lit/fossan_study.py" "$exe" "$src" "$out/fine" --cases healthy_05 coarctation_05 ageing_05
python3 "$lit/fossan_variants.py" "$exe" "$src" "$out/variants"
python3 "$lit/fossan_lesion.py" "$exe" "$src" "$out/lesions"
python3 "$lit/fossan_pulse.py" "$exe" "$src" "$out/pulses"
python3 "$lit/fossan_reduced_study.py" "$exe" "$src" "$out/baseline/healthy_2" "$out/reduced"
python3 "$lit/fossan_ica.py" "$exe" "$src" "$out"
python3 "$lit/fossan_replay.py" "$PWD/build/eon-budget" "$src" "$out"
python3 "$lit/audit_fossan.py" "$out" "$src" --output "$out/report"
```
