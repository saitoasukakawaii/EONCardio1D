# P0–P2 激波验证

[算法说明和最小运行命令](../../docs/shock-schemes.md) · [七个 YAML 算例](../../input/shock) · [150 组基准数据](bench_metrics.csv) · [CLI 专项检查输出](shock-cli.txt) · [与原版比较](compatibility.txt)

![动脉和静脉的波前位置与网格误差](shock-results.png)

## 复现

从仓库根目录运行。下例使用已按算法说明构建的命令行程序。Windows 可将路径改成对应的 .exe。基准依赖 Python 3.10+、NumPy、SciPy、pandas 和 PyYAML，绘图另需 matplotlib 和中文字体。每次运行都使用独立临时目录，建议先将输出写入构建目录。

```bash
exe=./build-shock/HREATS-TFBLAB
ctest --test-dir build-shock -R shock --output-on-failure
python tests/shock_cli.py "$exe"
python tests/shock_benchmark.py "$exe" build-shock/bench --full
python validation/shock/plot.py build-shock
```

- [基准程序](../../tests/shock_benchmark.py)生成九组初值和 100、200、400 三档网格。A1、A2、V6、COL 和 EXT 是均匀材料，额外测试熵稳定 LLF。WB、T1early、J2 和 J3 包含材料跃变。J3 的 N 仅计前 0.2 m，全域采用 1.5N 个单元。
- [独立参考程序](../../tests/shock_reference.py)使用 SciPy 计算波曲线、星区状态和参考单元平均值。`bench_metrics.csv` 中 A_rel_L1 为比例，乘 100 得百分数。Q_mean_abs_error 单位 m³/s。位置偏差以网格宽度计，过冲按对应激波跳幅归一化。没有该方向激波的字段留空。逐单元数值解、参考平均和逐次运行表由脚本重建。
- [CLI 检查](../../tests/shock_cli.py)还生成跨临界节点 2V8、3V3、分叉混合示踪剂和光滑简单波。[C++ 检查](../../tests/shock_checks.cpp)含随机状态、精确通量、材料界面和网络试算回滚。
- `python validation/shock/compatibility.py ORIGINAL NEW .` 接受原仓库与新版本的两个可执行文件路径，逐字节比较默认路径在 vein、ibif、cca 各一周期的文本输出。再逐一运行三种新方法。推荐用相同编译器及严格浮点选项构建两份程序。

## 首轮结果

记录自 Windows x64、GCC 12.2、严格浮点、Release，基线 33dbcd2，增量 fad4e8d。CTest 65 项均通过，150 组基准最大相对体积残差低于 8.64×10⁻¹⁵。三套原始算例共 21 份输出与基线一致。详细数值见上方表格。

独立的原仓库 Python 回归初次有 3 项未通过。test_network 延长运行时限后通过，test_tree_clock 另链接旧版 Fortran 结构树和 FFTW 3.3.10 后通过。test_vein_wave_speed 在基线和新版默认路径上均比线性参考提前 2.295 ms，原阈值为 2 ms。保留原有阈值与默认算法。
