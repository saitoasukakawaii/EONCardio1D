# 跨项目双心搏复核

[固定的 Coupling 夹具](https://github.com/saitoasukakawaii/EONCardioCoupling/blob/356f12c2cd0612a1f31e672bb23a093872049721/tests/native_fixture.hpp)包含四心腔、肺循环、末梢床以及一条 0.1 m 动脉和一条 0.1 m 静脉。0D 版本 [10bfa63e](https://github.com/saitoasukakawaii/EONCardio0D/tree/10bfa63e4a83815778741d47706a3d4dd6396e67)，Coupling 版本 [356f12c2](https://github.com/saitoasukakawaii/EONCardioCoupling/tree/356f12c2cd0612a1f31e672bb23a093872049721)。1D 在本地使用基于 `fcc798a4fb11fbdaa15e1a2d2eb947f101cd438e` 的工作区，有未提交修改。未把本次运行标为该提交的正式复核。

严格浮点、关闭 OpenMP 时，两个适配器、0D 闭环、原生单心搏和周期重启共 5 项通过。[单心搏核查](cross-results/single-cycle.json)检查 2000 步，原生程序报告 0 次拒绝。[周期核查](cross-results/periodic-audit.json)在第 29 圈达到阈值，[原生测试](https://github.com/saitoasukakawaii/EONCardioCoupling/blob/356f12c2cd0612a1f31e672bb23a093872049721/tests/test_native_periodic.cpp)还比较了直接续算和恢复检查点后的下一圈。

## 离线独立核查

[独立脚本](audit_cross_periodic.py)使用导出的[收敛圈](cross-results/periodic_previous.csv)和[下一圈](cross-results/periodic_next.csv)。每圈 0.8 秒，40 个相位，各有 126 个数据通道。可以只用 Python 标准库运行

```bash
python3 -B validation/literature/audit_cross_periodic.py validation/literature/cross-results build/cross-audit.json
python3 -B -m unittest discover -s validation/literature -p 'test_cross_periodic.py'
```

数据有两种时间含义。0D 状态、管内截面积和端口压力是时段末的瞬时量。8 个接口流量是该时段的平均内向通量。故对每个子系统，应核对 $V(t_j)-V(t_{j-1})=0.02\sum_i \bar Q_i(t_j)$。用两圈的 80 行数据可复核 79 个完整时段，包括跨圈的那一个。第一行缺少前一时刻的全部状态，不用末行代替。

* 先按固定标签和原生试验的逐通道量纲重建绝对与相对容差。校验元数据中的阈值，避免放宽阈值后错误放行。
* 取 0D 存储节点各自的初始偏置容积及压力对应的扩张量。压力源储量为零。初始动脉取参考面积，静脉按 $K(\alpha^{10}-\alpha^{-3/2})=1000$ Pa 二分求根，$\alpha=A/A_0$。每相位将导出的 0D 容积从 mL 转换为 m³，另将两条血管的 40 个单元面积逐项乘以单元长度 0.005 m。
* 按 [Liang 等 2014，式 5、6、9、10](https://doi.org/10.1152/ajpheart.00245.2014) 和固定参数核对心房与心室激活、各腔室的瞬时压容关系，以及 10 条阻性支路和理想单向瓣的瞬时流量。0D 端口的压力换算沿用此适配器的 133.322387415 Pa/mmHg。

| [重算结果](cross-results/reconstruction.json) | 值 |
|---|---:|
| 初始总容积 | 881.047776 mL |
| 收敛圈末相对初始容积的绝对漂移 | 2.08329×10⁻¹⁵ m³ |
| 下一圈末绝对漂移 | 2.14813×10⁻¹⁵ m³ |
| 收敛圈重算漂移与元数据的差 | 1.0842×10⁻¹⁹ m³ |
| 分区收支最大绝对残差 | 3.101×10⁻¹⁹ m³ |
| 连接平均净流量最大绝对值 | 2.920×10⁻¹⁵ m³/s |
| 压力传递最大绝对误差 | 1.819×10⁻¹² Pa |
| 压容关系最大绝对误差 | 3.297×10⁻¹² mmHg |
| 两圈全场归一化差值最大值 | 0.19129（阈值 1），0.12 s 的 `d0_q_1` |

[扰动测试](test_cross_periodic.py)包括同时偏移两圈的面积、在跨圈边界把容积从一条管移给另一条、修改压力单位、破坏压容状态、改变通道顺序和放宽容差。[既有验证流程](../../.github/workflows/literature-validation.yml)执行两份上游核查和本地独立核查，并保存四个退出状态。

这个合成试验检查固定接口版本的守恒和周期一致性。相邻两圈都来自同一程序，原始检查点并未随离线样本分发。它不能代替作者网络验证、跨求解后端对照或 LITVAL-16 的全部审核凭据。
