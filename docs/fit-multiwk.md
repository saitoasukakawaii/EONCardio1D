# 从结构树自动生成 multiWK

在工程根目录运行。转换需要 Python、NumPy、SciPy、PyYAML 和新版 eon-micro。运行生成的模型时只需 eon-micro。Windows 压缩包带静态程序，源码编译步骤见 [构建说明](microcirculation.md)。

```powershell
python scripts/fit_multiwk.py examples/pairedTree.yaml fitted.yaml --exe ./eon-micro.exe --sections 16 --fmax 50
./eon-micro.exe examples/pairedTree.yaml original.csv
./eon-micro.exe fitted.yaml reduced.csv
```

直接试跑已经拟合好的 [16 支路示例](../examples/pairedMultiWK.yaml) 可执行 `./eon-micro.exe examples/pairedMultiWK.yaml reduced.csv`。单端转换把输入换成 examples/singleTree.yaml。脚本自动遍历 microcirculation.beds，转换其中的 pairedTree、singleTree，保持原有 multiWK 和网络参数。输出 YAML 会重新排版，不保留注释。使用新的输出文件名，已有同名文件会覆盖。

## 输出与误差

- fitted.yaml 包含网络、驱动和各床拟合参数。pairedTree 生成保留 artery 和 vein 的双端 multiWK，singleTree 生成原有固定 Pout 的单端 multiWK。原来的单端 8 支路配置仍可运行。
- fitted.bed0.csv 是第 0 个床的原始及拟合复谱，正频率单位 Hz。双端输出三个复导纳，单端输出复阻抗。training 为 0 的频点没有参与最小二乘。零频采用硬约束。
- fitted.metrics.yaml 中 train、holdout 是整个复频谱的相对二范数误差。双端按对称矩阵计算，交叉项计两次。maxPoint 为带内最大逐频相对误差，transfer 单独衡量留出频率的交叉导纳。BEcontour 计入后向 Euler 额外样点，firstStep 仅比较 s=1/dt。误差均为比例，乘 100 得百分数。
- 默认 --bins 1000，0–50 Hz 每 0.05 Hz 采样，每四个正频点用一个训练。--starts 3 为可重现多初值搜索，--iterations 500 为每次最大残差评估数。--sections 可改变阶数。优化为局部搜索，达到评估上限时保存当前最佳参数。更换树、血液参数、时间步或频段后建议重拟合，并检查留出误差和实际波形。带外和任意新参数下的精度没有保证。

## 为什么需要双端扩展

在静脉端也有 1D 求解器时，单端 Pout 无法传回动态静脉压力。双端模型使用 Q=(Qa,Qv)ᵀ，正方向均从 1D 流入微循环。设 e=(1,1)ᵀ，各模式权重 w=(wa,wv)ᵀ。

```text
Z(s) = diag(Rp,Rv) + e eᵀ/(s Ctotal) + Σ wⱼ wⱼᵀ zⱼ(s)
Y(s) = Z(s)⁻¹
普通单元    z(s) = (R+sI)/(1+sRC+s²IC)
parallel    z(s) = sI/(1+sI/R+s²IC)
```

普通单元保留 Ghigo 型 C 并联串联 RI 的结构。parallel: true 为 R、C、I 三者并联，零频压降为零。16 单元示例使用 5 个普通单元、11 个并联单元和 1 个总储血压力，共 33 个动态状态。权重可正可负，属于端口耦合系数。每个模式输入 wᵀQ，返回压力 w p，功率保持一致，所有 R、C、I 为正。各模式代表降阶动力学，不能直接认作具体一条小动脉或静脉。

直流阻力约束为 Rp+Rv+Σ普通 R(wa−wv)²=Rdc。总顺应性 Ctotal 按原树几何逐段累加 1.5πr²L/(Eh/r)，包含同类型血管的实际重数。共模压力满足 Ctotal·dPc/dt=Qa+Qv，床储血变化为 Ctotal·ΔPc。Pa0、Pv0 用于构造稳态初值，之后两侧压力独立变化。

拟合调用 C++ 原树谱，目标为复导纳的实部和虚部，交叉项残差乘 3。另加 24 个后向 Euler 轮廓点和首步系数约束以抑制启动误差。各支路在每步解析消元成 2×2 仿射导纳，沿用原有特征线 Newton 迭代和回滚。每步每床仅需 O(支路数) 状态工作量，无需存储或卷积整段历史。求解器仍需满足 1D CFL 限制。

## 随包示例的验证

闭合泵驱动、dt=0.4 ms、2000 步。Rdc=1.067463802496×10⁹ Pa·s/m³，Ctotal=5.434985359792×10⁻¹⁰ m³/Pa。750 个留出频点导纳相对误差 0.08636%，交叉导纳相对误差 0.18694%，带内最大逐频误差 0.36024%。离散附加样点误差 1.2914%。动静脉端压力均方根差分别为 0.07183、0.01191 Pa。最大储血变化差约 0.00248 µL。结果是同一数值模型的降阶验证，无临床校准。
