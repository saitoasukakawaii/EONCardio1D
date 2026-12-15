# 袖带下的波传播与局部压缩

按仓库说明构建后，从算例目录启动。各命令写入不同的结果目录。输入为合成脉动压力，单位 Pa。网络几何与材料均为数值测试参数。

```sh
cd input/cuff
../../build/HREATS-TFBLAB -i arm.yaml
../../build/HREATS-TFBLAB -i wrist.yaml
```

## 接入已有动脉树

在袖带边缘切分血管，保留上下游常规血管段。把覆盖区设为内部段 `vesselType: cuff`。上臂例覆盖肱动脉，腕部例由桡、尺两支共同驱动单个气囊。不要将袖带段本身设为入口或终端。关闭旧 Pressurization、调参、黏弹性和输运。支持原生网络和 CoupledNetwork 同步子步，详见[节点黎曼求解与闭环](junction-riemann.md)。原生结构树与心脏边界未接入动态袖带。

| 设置 | 单位与语义 |
| --- | --- |
| Cuff.start_s、inflate_s、hold_s、deflate_s | 开始时刻与线性充气、平台、线性放气时长，秒。仿真须覆盖放气结束 |
| Cuff.peak_mmhg、air_ml | 指令峰值表压 mmHg 和参考气量 mL。气量省略或为零时，压力直接等于指令 |
| L、R0、Pinit、Pext | 长度和零跨壁压半径 m，初始管内表压和背景外压 Pa。Pext 默认 0。不要直接使用舒张期半径作为 R0 |
| a、b、transmission | 负压和正压系数，单位 1/mmHg，最大传压系数 0 至 1 |
| edge_fraction | 每端过渡带占首末单元中心距的比例。0 为均匀加载，正值须覆盖至少两个单元间隔且不超过 0.5 |

写出 P、A、Q、U 和 C 的常规空间采样文件。cuff.csv 记录时间、指令与实际气压、有效排量和各受压血管迄今最大血量残差。残差按全段体积变化减去两端数值通量差的时间积分计算，单位 mL。用 outputCycles 设为 0 保留全过程，OUTPUTNSTEP 调节采样间隔。

## 数学模型

采用 [Babbs 2012 式 4](https://doi.org/10.1186/1475-925X-11-56) 的固定长度面积形式。设 p 为跨壁压（mmHg），r = A/A0。p ≤ 0 时 r = exp(ap)，p > 0 时 r = 1 + (a/b)(1 − exp(−bp))。实现用解析逆函数、波速平方 A(dp/dA)/ρ、特征积分 ∫c dA/A 与动量势 ∫c²dA，求解器内部使用 SI 单位。截面趋近零时仍有残余流道，未模拟两壁接触。

[Wołos 等 2025](https://doi.org/10.3389/fphys.2025.1642645) 提供局部多支加压思路。[Liang 等 2012](https://doi.org/10.1299/jbse.7.15) 提供沿袖带积分血量并耦合气囊的思路。本实现选用三次平滑过渡 w = x²(3 − 2x)，x 为到较近端的归一化距离并截断到 [0,1]。外压为 Pext + 133.322 ηw Pc，η 为 transmission。使用管内压力重构，在左右面按当地外压反算截面，几何源项用同一恒压状态下的动量势差，避免静止状态产生虚假流量。

有效排量 D = 10⁶ Σ ηw(A − Ainit) Δx，跨所有袖下单元累加。气量 B > 0 时，等温近似 Pc = max(0,(760 + Pcmd) B/(B − D) − 760)，D 必须小于 B。零指令时排气。每步以已接受的血量配合中点指令显式加载，步末按更新后的截面同步输出。Pc 与 Pcmd 的差异同时含有慢变和脉动成分。

## 验证和边界

```sh
# 从仓库根目录执行
python3 tests/cuff_transient.py build/HREATS-TFBLAB
ctest --test-dir build -R cuff --output-on-failure
```

原生网络测试核对压力时序、气体方程、截面、流量恢复、零传压对照和各段血量守恒。示例采用 edge_fraction = 0.2。把它设为 0 即可复现外压在两端突跳的均匀加压工况。旧求根器在 150 mmHg 指令下曾失败，现有测试覆盖 150 和 200 mmHg。极小截面仍会限制显式时间步，求解失败不能解释为物理闭塞。尚未通过人体或台架数据标定，不输出临床血压。

## 追踪袖带扰动到下游分叉

[branch.yaml](../input/cuff/branch.yaml) 在袖带出口节点 3 与分叉节点 4 之间保留 0.10 m 普通血管。两个末端使用相同阻力，入口保持脉动。指令第 1 s 开始升压，0.25 s 升至 180 mmHg，保压 0.75 s，放气 1 s，再观察 1 s。以下命令在独立目录写两组结果。对照只将传压系数置零，保留入口波形和气囊指令。

```sh
cd input/cuff
../../build/HREATS-TFBLAB -i branch.yaml
sed -e 's/results_branch/results_control/' -e 's/transmission: 1/transmission: 0/' branch.yaml > control.yaml
../../build/HREATS-TFBLAB -i control.yaml
python3 ../../scripts/cuff_response.py results_branch results_control --start 1 --stop 1.25 --threshold-pa 10
```

- `solver.junctionRiemann: true` 将普通内部节点全部交给 JRS。分叉例和腕部例已开启。旧配置的默认行为保持不变，专用边界仍用各自的求解器。
- `solver.cuffMonitor: true` 开启下述两个文件。监测本身不改变节点求解方法，只报告实际使用 JRS 的节点。每 OUTPUTNSTEP 步写一次，覆盖整个加压过程，独立于 outputCycles，末尾不足一窗也写出。请分目录保存不同配置，避免误读先前运行遗留的文件。
- 0D–1D 同步闭环在 `StepResult.cuffWindow` 返回同样的 nodes 和 segments，每个试算窗口独立累积。只有成功提交的结果才应拼入历史。重新编译依赖 StepResult 的客户端。

### 如何读结果

`cuff_nodes.csv` 每窗每个 JRS 节点一行。node 与 sn、tn 相同，degree 为连接端数。计数和功按窗口累计，最大速度指数与流量不平衡取窗口最大值。last_head_Pa 是最后一个子步黎曼解的节点总压，对应时间 last_mid_s。受限端总压可能偏离该值。

peak_jump_Pa 是该窗所有标记为 shock 的端面中最大的正压差，取同一端面解与其管内重构态的静压之差。peak_s 为对应子步中点，peak_speed_m_s 按从节点向外的局部方向计。peak_vessel 从 1 起按 network 排序，peak_at_start 为 1 表示血管起端，0 表示末端。没有正峰值时 peak_vessel 为 0。端面压差依赖离散尺度，不能用各节点的最大值时刻追认同一道激波。

`cuff_segments.csv` 每窗每条受压段一行。vessel 同样从 1 起，cell 为从 0 起的 M/2 整数下标。cuff_mmhg、area_m2、area_ratio、ptm_mmhg、flow_m3_s 为窗末气囊压力和该单元的截面、A/A0、跨壁压、轴向流量。compressed_s 对每个子步按截面线性插值，累计 A 小于 A0 的时间。这一条件等价于模型中跨壁压为负，仍可有血流。peak_radial_velocity_m_s 为等效圆半径 √(A/π) 的逐步差商中绝对值最大者，保留符号，正值表示扩张。peak_s 为该步中点。该量仅描述截面运动，未模拟组织声传播或听诊器响应，不能据此识别柯氏音。

### 合成工况的对照结果

使用 GCC、严格浮点和上述脉动入口，仅改变 distal 的 M，分别计算有传压和零传压两次。脚本将对照的总压按 last_mid_s 线性插值到加压组的采样时刻，仅使用重叠样本。first_s 表示 1 至 1.25 s 内绝对总压差首次达到 10 Pa 的采样时刻，未达到时为 null。比较前应确保两组的节点编号、几何和入口一致。可先用 0 至 0.99 s 检查基线。

| distal 单元数 | 袖带出口首次响应 s | 分叉首次响应 s | 时差 ms | 分叉全程最大速度指数 | 袖下中心负跨壁压时长 s |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1.000758 | 1.016259 | 15.50 | 0.05584 | 1.32725 |
| 40 | 1.000758 | 1.017745 | 16.99 | 0.05601 | 1.32724 |
| 80 | 1.000571 | 1.017926 | 17.35 | 0.05601 | 1.32726 |

20 单元时，监测到的实际气囊压力峰值为 174.49 mmHg。袖带两端出现临界态，下游分叉无临界态。另将 junctionRiemann 设为 false，使分叉使用旧求解器，仍完成 4 s。两种求解器在桡动脉首单元的采样压力按时间插值后最大差约 1.1×10⁻⁵ Pa。此比较仅覆盖这一合成分叉和载荷。时差受阈值、数值耗散、采样间隔和自适应时间步影响，不能直接解释为激波飞行时间，也不能保证其他网络的稳定性。
