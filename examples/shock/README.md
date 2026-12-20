# EONCardio1D 单管黎曼算例

本目录保留 `e03f480` 的独立单管原型。示例专用的 `ShockTube.hpp` 位于 `examples/shock/include/eoncardio1d/`，配套测试位于 `examples/shock/tests/`。主工程继续使用仓库根目录下的 `include/` 和 `tests/`。只在单独构建此示例时使用原型头文件。

以 e794fd99037ad5f50653a90f8216738bc00341fe 为基线。本目录单独构建，不改变原命令行、库、输入格式或默认数值方法。补丁只增加文件。在原仓库根目录执行以下命令。

```sh
cmake -S examples/shock -B build-shock -DCMAKE_BUILD_TYPE=Release
cmake --build build-shock --config Release --parallel 4
ctest --test-dir build-shock -C Release --output-on-failure
```

需要 C++20。默认构建只运行新方法和界面测试，不需要 Fortran 或 YAML。完整对照使用 yaml-cpp 0.8 以及能导入 numpy、scipy、pandas 的 Python 3.10+。已安装 yaml-cpp 时可略去最后一个路径参数。未安装但允许联网时，可把该参数改成 `-DEONCARDIO1D_ALLOW_FETCH_DEPS=ON`，仓库会取固定版本。

```sh
cmake -S examples/shock -B build-compare -DCMAKE_BUILD_TYPE=Release -DEON_COMPARE_NATIVE=ON -DEON_CHECK_PYTHON=ON -DEONCARDIO1D_YAML_SOURCE_DIR=/absolute/path/to/yaml-cpp
cmake --build build-compare --config Release --parallel 4
ctest --test-dir build-compare -C Release --output-on-failure
```

Windows 的 MinGW 若在中文目录中遇到汇编器路径编码错误，可将源码和构建目录放在全英文路径。已在 GCC 12.2、Ninja、yaml-cpp 0.8.0 环境跑通完整对照。原算法直接编译 Artery.cpp、NetworkStorage.cpp。缩减的比较程序用触发即终止的链接保护函数代替未调用的结构树阻抗入口，只适用于该独立测试目标。禁用快速浮点、OpenMP、输运、黏弹性、摩擦及 HLL 代数改写。对照使用远场两端的物理通量，原内核依次调用 reconstructCellBoundaryValue 和 solverEuler。原分支发生无效更新时记录最后成功状态、失败单元及失败面积，继续其余算例。CTest 的通过条件针对新增算法与参考解，比较组的失败仍会写进数据表。

## 接口与数据

- 在 C++ 中包含 `eoncardio1d/ShockTube.hpp`。使用 `eon::cardio1d::shock` 命名空间。U 为面积和体积流量，Law 为参考面积、刚度、参考压偏置、密度、是否静脉。均用 SI。单管步进的完整调用见 ../shock_tube.cpp。
- 每一段内材料常数相同，跳变与网格面重合。homogeneous 求均质 Godunov 通量，connect 在亚临界无损接口匹配流量和总水头。face 返回分给左右单元的两侧通量。Tube::step 使用特征限制、SSPRK2 和两阶段 CFL 复核，返回实际时间步。CFL 输入上限 0.5。高阶尝试受阻时可整步退回分片常数重构。出错不提交。面积保护为数值检查，未作普遍保正或熵稳定证明。
- 仅支持固定远场通量。长时间有波触及端点时需另建物理边界。不能用于带侧支、损失、阀门、黏弹性、WK3、袖带或 0D 历史的生产网络。常密度跨材料、亚临界连通支是界面假设。近真空和共振等情况可能被拒绝。
- CTest 在构建目录生成 shock_runs.csv 和 shock_cells.csv。启用 Python 时还生成 shock_metrics.csv 和 shock_exact.csv。也可在仓库根目录单独执行 `shock_tube results` 后运行 `python examples/shock/tests/shock_reference.py results`。传入新前缀以保留之前的数据。Python 校验依赖断言，勿用 -O。输出中 j 和 bad_cell 均从 0 计数。min_A 取已接受时间层的最小面积。time 为最后成功时刻。vol_residual 为扣除边界净流入后的相对体积差。J3 对延长域算体积，对原域算误差。未到终时的结果不填终时误差。两种同材料近似与解析参考之间的波位差以单元宽度计，平台半高点作线性插值，overshoot 按局部跳幅归一化。
- A1、A2、V6 对应 Spilimbergo 等 [2024，表 1–2](https://doi.org/10.1016/j.compfluid.2023.106165) 的 Tests 1、2、6。J2、J3 对应 [2021，表 1–3](https://doi.org/10.4208/cicp.OA-2020-0132) 的 Tests 2、3。仅比较水动力分量。WB 由 Test 1 精确等压反算，T1 用原始截断值，T1early 截至 4 ms。T1 长程只作固定边界稳定性诊断。COL 为相向流，EXT 为人为面积比 100 的压力测试。详见 cases()。
