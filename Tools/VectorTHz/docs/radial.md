# 径向偏振 THz 辐射与时间窗边界验证

[回旋算例](../examples/cyclotron/README.md)通过反转外磁场检查同一方向的圆偏振旋向。本例让电子沿 $z$ 轴振荡，记录前半球的方向分辨电场。一次分析检验三个独立问题。

- 在整个孔径上，偏振轴能否随方位角旋转？
- 绝对场强、电子电荷符号和时间相位是否与解析解相符？
- 保持粒子运动和时间箱宽完全相同，把观察窗两侧各延长 32 箱，原来首尾两箱的场是否仍然一致？

## 运行和查看结果

按[开发指南](development.md)编译三维双精度 WarpX，在仓库根目录运行下列命令。输出目录必须是新目录。单进程即可。

```bash
cd Tools/VectorTHz
python -m pip install -r requirements.txt
python -m examples.radial ../../build/bin/warpx.3d results/radial
```

[驱动脚本](../examples/radial.py)使用[完整的 WarpX 输入](../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_radial)运行两次。输出目录包含以下文件。

| 文件 | 用途 |
|---|---|
| `narrow/inputs`、`wide/inputs` | 实际运行的两份输入，只有三个屏幕参数不同 |
| 两个子目录下的 `run.log`、`diags/reducedfiles/rad.txt` | WarpX 日志和九列三分量场数据 |
| `radial.png` | 1 THz 偏振方向、赤道 Stokes 参数和时域波形 |
| `radial.npz` | 窄窗 0–5 THz 的复场、能谱和偏振量。数组约定见[光学分析](optics.md) |
| `validation.json` | 频率、立体角、解析波形误差、偏振误差、两种基底的模式指标和宽窄窗差异 |

![用实际 WarpX 输出绘制的 1 THz 方向图、赤道 Stokes 参数与波形对照](radial.png)

图中每条短线表示从复场提取的线偏振轴，旋转 $180^\circ$ 表示同一根轴。颜色表示归一化谱强度。图的两个坐标是 $\theta\cos\phi$ 和 $\theta\sin\phi$，不能直接用图上的平面面积计算辐射能量。中心处电场为零，偏振方向无定义。方位接缝在绘图时只显示一次，积分采用两个端点半权。

## 规定轨道与独立的电场基准

单个电子从静止出发，电荷 $q=-e$、权重为 1。外加电场仅通过粒子推进器施加，关闭网格电流沉积和自场采集。取 $E_z^{\rm ext}=E_d\cos(\omega t)$，$E_d=10^9\ \mathrm{V/m}$，$\omega=2\pi\times10^{12}\ \mathrm{rad/s}$。恒定时间步 $h=7.8125$ fs，每周期 128 步。连续运动方程给出

$$
u_z(t)=\frac{p_z}{m_e c}=\frac{qE_d}{m_e c\omega}\sin(\omega t),
\qquad \beta_z(t)=\frac{u_z(t)}{\sqrt{1+u_z^2(t)}} .
$$

这里 $u_z$ 表示无量纲动量。另用 $\tau=t-z(t)\cos\theta/c$ 表示扣除 $R/c$ 的观察时间。由[远场加速度项](kernel.md)得

$$
E_\theta(\tau)=\frac{q\sin\theta}{4\pi\epsilon_0 cR}
\frac{\dot{\beta}_z(t)}{(1-\beta_z(t)\cos\theta)^3},
\qquad E_\phi=0.
$$

在赤道 $\theta=\pi/2$，有 $\tau=t$、$\mathbf e_\theta=-\mathbf e_z$。因此不需要从数值轨道反演迟滞时间，即可直接写出每个时间箱的精确平均场

$$
-\overline E_{z,j}=\overline E_{\theta,j}=
\frac{q}{4\pi\epsilon_0 cR}\,
\frac{\beta_z(\tau_{j+1})-\beta_z(\tau_j)}
{\tau_{j+1}-\tau_j}.
$$

`equatorial_mean` 只用外场参数、物理常数和箱边界生成参考值。检验量为各时间箱及各赤道方位角上最大绝对误差除以解析峰值，阈值 $10^{-3}$。它同时对整体符号、半步相位和时间平均敏感。若只核对谱峰位置，三种错误都可能遗漏。

## 为什么会看到径向偏振

设球坐标基下的基频幅度为 $F(\theta)$，与方位角无关。在沿子午线平行移动的探测基中，

$$
(A,B)=F(\theta)(\cos\phi,\sin\phi),\qquad
\frac{(S_1,S_2,S_3)}{S_0}=(\cos 2\phi,\sin 2\phi,0).
$$

所以 $S_3/S_0$ 处处接近零也可以具有空间变化的偏振。沿亮环走一圈，线偏振轴随 $\phi$ 旋转，归一化 Stokes 曲线绕赤道两圈。脚本逐点比较三个归一化分量，同时要求轴上暗点被屏蔽。

全方位角积分后，平行移动基的归一化相干矩阵为 $I/2$，对应经典非可分离度 $C=1$、Schmidt 数 $K=2$。在球坐标基中场只有 $\theta$ 分量，$C=0$、$K=1$。两套数值对应同一电场，差别来自方向相关的基底变换。它们不能直接解释为量子纠缠度。这里的“径向”指探测图上的线偏振方向，传播方向上的纵向残量 `radial_fraction` 应接近零。

## 时间窗怎样检验

| 参数 | 窄窗 | 宽窗 |
|---|---:|---:|
| `time_min` 至 `time_max` | 0.5–4.5 ps | 0–5 ps |
| `n_time` | 257 | 321 |
| 有效时间箱数 | 256 | 320 |
| 单箱宽 | 15.625 fs | 15.625 fs |
| 频点间隔 | 0.25 THz | 0.20 THz |

两个输入均推进 641 步，观察方向为 7 个极角和 17 个方位角，半径 1 m。赤道上，窄窗的两端都穿过源步的中间位置。若整段丢弃，本例首末时间箱各少约四分之一的场。宽窗中这些位置位于内部，提供相同离散轨道的参照。

`compare_windows` 先核对角网格和箱边界的物理时刻，再逐点计算

$$
\delta=\frac{\max_{j,\theta,\phi}\|\mathbf E^{\rm narrow}_j-
\mathbf E^{\rm wide}_{j+32}\|_2}
{\max_{j,\theta,\phi}\|\mathbf E^{\rm narrow}_j\|_2}.
$$

要求 $\delta<10^{-10}$，另单报 $j=0,255$ 的最大值。比较对象是同一时刻的带符号矢量场。两个窗的 FFT 频率网格和记录时长不同，不能直接逐下标相减。周期外驱动在边缘处仍有场是预期行为。真实脉冲须额外检查扩窗后新增的辐射能量，详见[选窗方法](kernel.md#观察时间窗的选取与复核)。

## 双精度 CPU 运行记录

三维显式 Boris 推进，OpenMP 单线程，AMReX 26.04，屏半径 1 m。下表来自本页命令的 `validation.json`，记录的是指定工况的数值结果。

| 量 | 实测值 |
|---|---:|
| 孔径积分谱峰 | 1 THz |
| 赤道波形对连续解析箱均值的最大误差，按解析峰值归一化 | $2.086\times10^{-4}$ |
| 两个窗口重叠部分的最大场差，按窄窗峰值归一化 | $4.306\times10^{-14}$ |
| 首箱、末箱的最大归一化场差 | 此次输出精度下为 0 |
| 三个归一化 Stokes 分量对理论值的最大偏差 | $4.44\times10^{-16}$ |
| 平行移动基与球坐标基的 $(C,K)$ | $(1,2)$ 和 $(2.11\times10^{-17},1)$ |

同一离散轨道的两个窗高度一致，仍可存在有限推进步长引起的误差。评估物理精度时优先看连续解析场的误差，并分别细化推进步长和屏采样间隔。

## 开发与复核

原生 CTest 用窄窗执行一次 WarpX，调用 [analysis_radial.py](../../../Examples/Tests/time_domain_radiation/analysis_radial.py) 核对解析场和偏振。两窗复核需要运行本页开头的驱动脚本。独立的[负对照测试](../tests/test_radial.py)人为减少首箱或末箱的场、错开时间轴、翻转一个角环的场分量，确保检查器能识别错误。

```bash
# From the repository root, after reconfiguring and rebuilding with BUILD_TESTING=ON
ctest --test-dir build -R '^test_3d_time_domain_radiation_radial' --output-on-failure
cd Tools/VectorTHz
python -m unittest discover -s tests -p test_radial.py -v
```

本例检验规定外场下的单电子辐射与角分辨分析。模拟磁化等离子体时，仍需比较粒子辐射与独立网格场诊断，并做时间分辨率、角分辨率、粒子数和观察孔径收敛测试。
