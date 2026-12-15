# 大型动脉网络算例

本目录扩展 EONCardio1D 文献验证驱动，链接 EONCardio0D 的数值内核。只对 Boileau B6 使用原有的定量通过标准。其他模型按简化假设分别输出误差和守恒记录。所有压力均为模型输出，仅用于研究复现。

## 准备

在 EONCardio1D 根目录执行。需要 Linux、C++20、gfortran、FFTW3、yaml-cpp、pkg-config 和 Python 3.12。0D 源码版本为 95066ca3ac506739d2c4b362c6f6421215ed6f1e。

```bash
python3 -m pip install "numpy>=2.0,<2.4" scipy pyyaml h5py lxml libcellml==0.7.2 scikit-sundae==1.2.0
cmake -S validation/literature -B build-lit -DCMAKE_BUILD_TYPE=Release \
  -DEONCARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D" -DEONCARDIO0D_NUMERIC_ONLY=ON
cmake --build build-lit --target literature-published-network literature-heart literature-resistance --parallel 4
N=validation/literature/networks
mkdir -p author output
unzip -q Arterial-Networks.zip -d data
(cd data && sha256sum -c SHA256SUMS.txt)
curl -fL https://ndownloader.figshare.com/files/2386684 -o author/Benchmark6_ADAN56.zip
for f in pwdb_model_configs.csv PWs_csv.zip; do
  curl -fL "https://zenodo.org/records/3275625/files/$f?download=1" -o "author/$f"
done
for f in GeometryData.mat model_params.mat; do
  curl -fL "https://raw.githubusercontent.com/jw-liu/cerebral-autoregulation-model/67610c4eed0ebb626eac380e9b323df6490b5560/$f" -o "author/$f"
done
bash "$N/run.sh" verify data author build-lit output/verify
bash "$N/run.sh" b6-2 data author build-lit output/b6-2
```

B6 只需要作者单包，无需其他数据。其余转换使用配套的 Arterial-Networks.zip 原有目录布局。输出目录应为新路径。可独立选择下列任务，长计算结束后用 diagnose.py 或 b6.comparison 复查原始轨迹。上游原件与运行生成的二进制文件不随仓库发布。

| 任务 | 输入及评价范围 |
|---|---|
| b6-10、b6-5、b6-2 | [Boileau 2015](https://doi.org/10.6084/m9.figshare.1586944.v1) 单包。77 段、31 个 RCR，24 周期。原仓库门限为 FVM 和 DCG 各 12 点，压力相对 RMS ≤2%，流量按参考峰值归一化的 RMS ≤5%，最后三周期相邻相对 L2 小于 0.001，质量误差小于 1e-12 m³。LCG、FEM、McC、STM 单独列出。|
| adan4041 | [Müller 2023](https://doi.org/10.3389/fphys.2023.1162391) 的 ADAN 动脉子网。用辅助单位导纳网络定向，交换反向段两端半径，保留 338 个环路。原 778 在一基编号中为 779。每段采用式 3 静态参考切线的端点均值，统一黏度，末端采用独立 15/85 分阻 RCR。自动任务只推进 0.5 ms 三角脉冲。另生成的 case 使用 B6 入口作工程对照。|
| closed | ADAVN 全部 4,402 段，每段一个线性 RLC 单元，稀疏后向欧拉与原生 0D 心脏交换血量。16 周期，STEPS=2400 或 4000。输出表 3 的九个指标。三条静脉回流汇合，取 4 m/s 静脉波速、0.01 mmHg·s/mL 回流阻力和总静脉顺应性 146 mL/mmHg。肺循环为初始切线，关闭房室平面项。未实现主动静脉瓣、Starling 电阻、心肌压迫、颅内压反馈、非线性黏弹壁及原文初始充盈量调整。|
| adan86、adan218 | [PMR 4ac](https://models.physiomeproject.org/workspace/4ac) 的 103、235 个血管模块映射为弹性 1D，B6 统一激励。按 pp_BC_type 取近端 R_T、远端 4 R_T，alpha 为 1。与原始集总闭环配置分开报告。|
| pmr86、pmr218、pmr86fix | 独立 CellML 参考回放。按 SED-ML 的时长和样本数，用 CVODE 与 SciPy BDF 积分同一生成方程。仅在临时副本中补齐导入组件的单位定义、合并封装和修复接口，记录量纲警告。原 86 模型 u_lv 固定为 0，fix 单独启用原文件注释中的左室压力式。|
| reymond | [Reymond 2009](https://doi.org/10.1152/ajpheart.00037.2009) 表 2、4、5。采用图示重建拓扑、100 mmHg 参考扩张性、双 Hill 近似的 LV 和理想瓣膜，特征阻抗按中点计算并限制为总阻力的 5% 至 40%。未实现原 Womersley 摩阻、黏弹壁及时变冠脉。诊断表按右侧中点输出最大、最小、时间均值，压力另列脉压。|
| pwdb、cohort | [PWDB](https://zenodo.org/records/3275625)。SUBJECT 默认为 1，可在 1–4374 中选择。以主动脉根部面积乘速度作入口，等相位闭合。中点等效 Eh 和线性弹性管壁，比较根部和右肱动脉中点与作者采样的压力。cohort 用 HR×SV 和积分锥管阻力在 0D 内核计算全人群稳态均压。|
| liu | [WithCAM](https://github.com/jw-liu/cerebral-autoregulation-model/tree/67610c4eed0ebb626eac380e9b323df6490b5560)。三种解剖变异，按原程序读取预计算的一维面积，不重算一维流场。每轮阻力更新由原生 0D 计算线性单位响应。采样压力恢复时序后，按来源程序拆分入口与出口归一化，和 initialize_model.m 的实验均值比较。|

如需复核时间常数敏感性，复制 ADAVN2023/model.json，仅把 S1 中两项心室 tau2_over_T 的 3 改为 0.4525（EON 示例 0.362 秒除以周期 0.8 秒），用 closed.py 的 --heart-config 传入。这个变体只用于定位差异，不能替换原附表。
