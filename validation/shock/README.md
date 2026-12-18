# P0–P2 激波验证

[算法选择](../../docs/shock-schemes.md) · [13 个 YAML 算例](../../input/shock) · [234 组单管基准](bench_metrics.csv) · [CLI 专项检查](shock-cli.txt) · [与原版比较](compatibility.txt)

## 新增四项验证

[配置、方程和限制](../../docs/shock-advanced.md) · [独立测试程序](../../tests/shock_advanced.py) · [逐项实测数据](advanced-checks.txt)

![四项验证的数值解与参考量](advanced.png)

Windows x64，GCC 12.2，Release，严格浮点，OpenMP，纯 C++ 文本输出。本轮 66 项 CTest 全部通过，原版 3 个单周期算例的 21 个默认文本文件逐字节一致。下列测试独立于单管基准计数。

| 检查 | 结果 |
| --- | --- |
| 全离散熵与保正 | 面积比 10∶1 和 100∶1 的最小面积分别为 10⁻⁴ 和 10⁻⁵ m²。两次总机械能均下降。平滑膨胀波试验触发 9 次限制，最小混合系数 0.997718 |
| 破波前简单波 | 50、100、200、400 格的归一化面积误差依次为 2.523×10⁻⁴、6.032×10⁻⁵、1.492×10⁻⁵ 和 3.721×10⁻⁶。末两档观测阶 2.003 |
| 有摩擦非零恒流 | 锥管在 0.1 m 处外压、刚度突变。正流、反流、静止三组与独立 RK4 参考比较，最大总压误差 2.93×10⁻¹⁰ Pa，最大流量误差 2.90×10⁻¹⁸ m³/s。另加入口扰动，确认稳态可以被打破 |
| 激波穿过分叉 | 每支 50、100、200 格时，40 ms 处的最大波前位置误差依次为 0.512、0.265、0.153 mm。两支管前沿重合，节点流量不平衡低于 10⁻¹⁵ m³/s |
| 刚性 0D 负载 | Cc 取 10⁻¹¹、10⁻¹³、10⁻¹⁵ m³/Pa，均为 344 步。最大半步与 R2 Cc 之比约 9497。按输出的压力、流量和电容状态独立复算，最大半步体积误差低于 2.7×10⁻²⁴ m³，功与储能、耗散之差低于 7×10⁻¹⁷ J |
| 联合试验 | 高阶熵限制、分叉、两个隐式 WK3 同时启用。1D 体积残差 2.88×10⁻¹⁹ m³，电容体积残差 2.61×10⁻²² m³ |

额外 15 组 `fct` 对照使用 5 个均质动静脉算例和 3 档网格。原 219 组逐字段复核一致。全部 234 组最大相对体积残差 8.64×10⁻¹⁵ 以内，整步退回一阶的次数为零。

![动脉和静脉的波前位置与网格误差](shock-results.png)

## 复现

从仓库根目录运行。下例使用已按算法说明构建的命令行程序。Windows 可将路径改成对应的 .exe。基准依赖 Python 3.10+、NumPy、SciPy、pandas 和 PyYAML，绘图另需 matplotlib 和中文字体。每次运行都使用独立临时目录，建议先将输出写入构建目录。

```bash
exe=./build-shock/HREATS-TFBLAB
ctest --test-dir build-shock -R shock --output-on-failure
python tests/shock_cli.py "$exe"
python -B tests/shock_advanced.py "$exe"
python tests/shock_benchmark.py "$exe" build-shock/bench --full --advanced
python validation/shock/plot.py build-shock
python -B validation/shock/plot_advanced.py "$exe" build-shock/advanced.png
```

- [基准程序](../../tests/shock_benchmark.py)生成九组初值和 100、200、400 三档网格。A1、A2、V6、COL 和 EXT 是均匀材料，额外测试熵稳定 LLF。WB、T1early、J2 和 J3 包含材料跃变。J3 的 N 仅计前 0.2 m，全域采用 1.5N 个单元。
- [独立参考程序](../../tests/shock_reference.py)使用 SciPy 计算波曲线、星区状态和参考单元平均值。`bench_metrics.csv` 中 A_rel_L1 为比例，乘 100 得百分数。Q_mean_abs_error 单位 m³/s。位置偏差以网格宽度计，过冲按对应激波跳幅归一化。没有该方向激波的字段留空。逐单元数值解、参考平均和逐次运行表由脚本重建。
- [CLI 检查](../../tests/shock_cli.py)还生成跨临界节点 2V8、3V3、分叉混合示踪剂和光滑简单波。[C++ 检查](../../tests/shock_checks.cpp)含随机状态、精确通量、材料界面和网络试算回滚。
- `python validation/shock/compatibility.py ORIGINAL NEW .` 接受原仓库与新版本的两个可执行文件路径，逐字节比较默认路径在 vein、ibif、cca 各一周期的文本输出。再逐一运行三种新方法。推荐用相同编译器及严格浮点选项构建两份程序。

## 扩展验证

使用 `--full --extended` 复现 219 组，使用 `--full --advanced` 复现 234 组。

省略 `--extended` 可复现初版 150 组的算法组合。扩展版增加 54 组混合重构和 15 组 MUSCL-LLF。`hybrid2` 和 `hybrid3` 分别搭配 SSPRK2 和 ADER3，均用 Godunov 通量。表中 J3 过冲按左行激波跳幅归一化。测量窗口限于波前两侧各 10 格以内，并按解析波速避开邻近膨胀扇。初版在 100 格 EXT 上把邻近的膨胀波计入了过冲，现测量前会检查参考值是否处于跳跃两状态之间。

| 200 格指标 | 原组合 | 扩展组合 |
| --- | ---: | ---: |
| J3，ADER3 左行激波过冲 | 1.1544% | 0.00539% |
| J3，ADER3 面积相对 L1 | 0.06068% | 0.05003% |
| J3，ADER3 激波位置绝对偏差 | 0.055 格 | 0.072 格 |
| EXT，ADER3 右行激波过冲 | 0.758% | 0.976% |
| A2，ADER3 面积相对 L1 | 0.23025% | 0.29721% |
| 静脉小脉冲，LLF 峰值，目标 0.030 Pa | 0.02808 Pa | 0.02979 Pa |

前五行比较 WENO5 与混合 WENO5。混合重构适用于需要降低 J3 过冲的情况。EXT 和 A2 的结果表明此开关有代价，默认选项保持不变。破波前光滑解在 50、100、200、400 格上的误差一致。末行比较分片常数 LLF 和 MUSCL-LLF，后者的到达时间误差为 1.086 ms，在原 2 ms 阈值内。

## 首轮结果

记录自 Windows x64、GCC 12.2、严格浮点、Release，基线 33dbcd2，增量 fad4e8d。CTest 65 项均通过，150 组基准最大相对体积残差低于 8.64×10⁻¹⁵。三套原始算例共 21 份输出与基线一致。详细数值见上方表格。

独立的原仓库 Python 回归初次有 3 项未通过。test_network 延长运行时限后通过，test_tree_clock 另链接旧版 Fortran 结构树和 FFTW 3.3.10 后通过。test_vein_wave_speed 在基线和新版默认路径上均比线性参考提前 2.295 ms，原阈值为 2 ms。保留原有阈值与默认算法。
