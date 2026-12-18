# 诊断内核、积分与计算预算

## 源码和计算链

基准为 [440d99dfbe31c27636b5bbc329122202cd404ce4](https://github.com/jiecaix/WarpX/tree/440d99dfbe31c27636b5bbc329122202cd404ce4)。表中源码链接固定在修改前，方便复查问题。当前文件和调用关系见[开发指南](development.md)。

| 位置 | 原分支行为及处理 |
| --- | --- |
| [时域内核](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Diagnostics/TimeDomainRadiation_K.H) | 越界即丢弃整段。现按区间交集沉积，用中点速度和几何量计算场。 |
| [时域宿主](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Diagnostics/TimeDomainRadiation.cpp) | 网格含两个端点。每个 MPI 进程有整屏，回传主机后做 ReduceRealSum，再逐值除一次箱宽。现增加整数上限及分辨率检查。 |
| [动量与位置](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Particles/PhysicalParticleContainer.cpp#L1512-L1714) | PushPX 先存旧位置和动量，更新动量，再更新位置。只在显式全步路径累计。带过滤和不带过滤的两个入口均传 q 乘 w，现同时开启交错适配。 |
| [显式退半步](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Evolve/WarpXEvolve.cpp#L660-L692) | 从同步态开始，先后退半步动量。位置与动量差半个时间步。 |
| [过滤器](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Particles/Filter/FilterFunctors.H) | unistride 按粒子 ID 取模，random_fraction 在累计时抽样，均无补偿。相空间条件采用推进后位置及动量，筛选门自身可能产生谱结构。 |
| [输出器](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Diagnostics/ReducedDiags/TimeDomainRadiationDiag.cpp) | step、sim_time、time_index、radiation_time、theta、phi、Ex、Ey、Ez，角度以 rad 计。按 time、theta、phi 的顺序展平，phi 最快。写出时 step 从 0 开始，intervals 按 step+1 判定。 |
| [波荡器输入](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_undulator) | 150 至 800 fs 是 650 fs，独立 DFT 频率间隔 1.53846 THz，单个方位。只适合作为已有功能回归。 |

## 时域推导

源时间为 $t$，探测方向为 $\mathbf n$，去掉公共真空传播时间 $R/c$ 后的到达时间为

$$
u(t)=t+\frac{|R\mathbf n-\mathbf x(t)|-R}{c}
\simeq t-\frac{\mathbf n\cdot\mathbf x(t)}{c},\qquad
\frac{du}{dt}=1-\mathbf n\cdot\boldsymbol\beta=\kappa>0 .
$$

右端导数采用远场方向。用 $\mathbf p/(mc)=\gamma\boldsymbol\beta$ 获得 $\boldsymbol\beta=\mathbf u_p/\sqrt{1+|\mathbf u_p|^2}$。分支内部动量数组已除质量，调用前还需除 $c$。单宏粒子的 SI 辐射项为

$$
\mathbf E(u)=\frac{qw}{4\pi\epsilon_0 cR}
\frac{\mathbf n\times[(\mathbf n-\boldsymbol\beta)\times\dot{\boldsymbol\beta}]}{\kappa^3}.
$$

点导数相对于源时间，电荷 $q$ 保留符号。用观察时间跨度累计时，雅可比已进入 $du$，不得再乘一次 $\kappa$。固定远场方向还有一个积分校验式。设 $\mathbf F=\mathbf n\times(\mathbf n\times\boldsymbol\beta)/\kappa$，对源时间求导并代入 $du=\kappa\,dt$，可得

$$
\int_{u_a}^{u_b}\mathbf E\,du=\frac{qw}{4\pi\epsilon_0 cR}
\big[\mathbf F(\boldsymbol\beta_b)-\mathbf F(\boldsymbol\beta_a)\big].
$$

[离轴验证](../bench/README.md) 用该式对每个时间箱独立构造基准。当前实现保留分段常场近似。记源步为 $h$，显式全步传入的右端时间为 $t_{n+1}$，左右动量属于 $t_n\mp h/2$。几何量改为

$$
t_L=t_n-h/2,\quad t_R=t_n+h/2,\quad
\mathbf x_L=\mathbf x^n-\tfrac12ch\boldsymbol\beta_L,\qquad
\mathbf x_R=\tfrac12(\mathbf x^n+\mathbf x^{n+1}).
$$

用 $\boldsymbol\beta_m=(\boldsymbol\beta_L+\boldsymbol\beta_R)/2$、$\dot{\boldsymbol\beta}_m=(\boldsymbol\beta_R-\boldsymbol\beta_L)/h$ 计算场。连续固定步长、无跳变时，相邻段的端点相接。直接传入同步解析轨迹时关闭 leapfrog 适配。首段向初态前延伸半步，末段也提前半步结束。模拟需要前后保护区，不能用未推进的零填充代替。该假设不外推至可变步长、瞬时碰撞、电离出生、周期坐标回绕、级别切换或 boost 系。发生这些情况时应检查端点连续性及源门效应。

有限距离选项用 $(|\mathbf x|^2-2R\mathbf n\cdot\mathbf x)/(|R\mathbf n-\mathbf x|+R)$ 计算路径差以减轻相消。场强和方向取两位置的几何中点。仍然只有 $1/R$ 加速度项，缺少 $1/R^2$ 速度场。分析能流时使用远场模式并检查横向性、半径缩放和最大频率对应的源尺寸条件，建议 $R\gg D$ 且 $\pi D^2/(\lambda_{\min} R)\ll1$。有限距离或介质内部应改用实际电磁场和坡印廷通量。

## 观察时间窗的选取与复核

在真空远场，设可能产生目标信号的源时间区间为 $[t_a,t_b]$。在全部入选粒子和观察方向上求投影 $d=\mathbf n\cdot\mathbf x$ 的上下界 $d_{\min}, d_{\max}$，均用实验室坐标，单位 m。由 $u=t-d/c$ 得到保守包络

$$
L\le t_a-\frac{d_{\max}}c,\qquad H\ge t_b-\frac{d_{\min}}c.
$$

若只知道源始终在以坐标原点为中心、半径 $a$ 的球内，可取 $d_{\min}=-a$、$d_{\max}=a$。例如源区半径 $60\ \mu\mathrm m$，目标源时间 2–22 ps，则每侧至少预留约 0.20014 ps。以 10 fs 为箱宽向外取整，每侧增加 21 箱后，观察窗为 1.79–22.21 ps，`n_time = 2043`。该包络只覆盖指定时段的源。若源在起止时刻仍辐射，需先延长模拟并确认所关注的脉冲已完整通过。

具体复核时，先保持同一条轨迹和相同的 $\Delta u$，把窗口两端分别外移整数个箱，比较公共时间上的三个带符号分量。首尾差异显著时，先检查时间下标、时钟错位和跨界积分。公共区域一致后，对孤立脉冲还需统计扩窗新增的时域能流，并继续加宽至满足实验所需的精度。若源只有少量粒子或干涉暗区很强，归一化时用公共区域峰值。避免用接近零的局部场作分母。

[双时间窗算例](radial.md)给出逐点比较代码。它验证内部与外边界采用相同的累积规则。对未知脉冲，单次文件末行恒零，无法证明物理信号已经结束。

## 时间箱与相干权重

设观察窗为 $[L,H]$，$N=n_{time}-1$，边缘为 $u_j=L+j\Delta u$，$\Delta u=(H-L)/N$。对每个源段令 $a=\max(L,u_L)$，$b=\min(H,u_R)$，当 $b\le a$ 时返回，否则

$$
I_j\mathrel{+}=\mathbf E_m\,[\min(b,u_{j+1})-\max(a,u_j)]_+,\qquad
\overline{\mathbf E}_j=\sum_{ranks} I_j/\Delta u.
$$

因此 $\sum_j I_j=\mathbf E_m (b-a)$ 对常场严格成立。末行只标记右边缘。输出已经是 V/m，后处理取箱中心作时间坐标，不再除箱宽。区间守恒约束的是场的时间积分。箱内波动会使 $|\overline{E}|^2$ 低于 $\overline{|E|^2}$，高频能量必须另做收敛检验。

总场为 $\sum_i q_i w_i \mathcal E_i$，先相加再取模方。该近似要求宏粒子代表的电荷团在目标波段相干，且空间相位和形状因子均已充分解析。随机抽样 $Z_i\sim\mathrm{Bernoulli}(p)$ 即使引入 $1/p$，对独立抽样的复贡献 $a_i$ 仍有

$$
\mathbb E\left|\sum_i Z_i a_i/p\right|^2
=\left|\sum_i a_i\right|^2+\frac{1-p}{p}\sum_i |a_i|^2 .
$$

当前诊断没有 $1/p$ 补偿。绝对标定使用全粒子、无 parser 门、unistride=1，避免在本来应抵消的区域测出随机残差。变电荷态物种的 ionizationLevel 未在诊断入口乘入，故先限定电子及固定电荷物种。将采样粒子数加倍并按比例减小权重，改变粒子装载种子，分别报告亮区与暗区的噪声底。宏粒子在高频下的粒度噪声不能解释为物理非相干谱。

## V100 16 GB 部署与规模估算

在支持 sm_70 的 CUDA 12.x 工具链上使用 [编译脚本](../examples/build_v100.sh)。分支要求 CMake 至少 3.24，开启 3D、CUDA、MPI、场与粒子双精度，默认关闭本例用不到的模块。需准备可用的 AMReX 依赖或其本地源码。CUDA 13 不再支持 Volta 离线编译，见 [NVIDIA 工具链说明](https://docs.nvidia.com/cuda/archive/12.9.0/cuda-toolkit-release-notes/)。推荐先单卡，随后每个 MPI rank 绑定一张卡，按集群调度器提供的 GPU 可见性启动。没有实测加速比。

| n_time × n_theta × n_phi | 每 rank 诊断主数组 | 单次输出行数 | 按 160 字节/行估计 |
| --- | ---: | ---: | ---: |
| 401 × 9 × 17 | 1.40 MiB | 61,353 | 9.8 MB |
| 2001 × 17 × 33 | 25.69 MiB | 1,122,561 | 180 MB |
| 4001 × 33 × 65 | 196.43 MiB | 8,582,145 | 1.37 GB |
| 4001 × 65 × 129 | 767.86 MiB | 33,548,385 | 5.37 GB |

每个进程都分配 $24N_t N_\theta N_\phi$ 字节主数组，主机还有同量级副本，未计 PIC 场、粒子、额外历史属性、过滤临时数组及分配器开销。额外保存六个双精度历史量最多约 48 字节/粒子，复用 prev_x 等属性时增量较小。原子加竞争和每个粒子每步遍历全部方向通常更值得先测。以 17×33 个方向为例，每步每百万个入选粒子需评估 5.61 亿次方向，1000 步就是 5610 亿次。不要按显存空余直接放大角网格。

建议先按 1×1、5×9、9×17 试运行几十至几百步，记录启用前后每步时间、显存峰值、主机归约和写盘耗时，再选目标孔径。多卡时全屏按 rank 复制，不会按卡数均分。对照单卡与多卡的复振幅、暗区残差、能量，不要求 GPU 浮点求和逐位相同。先试 17×33，再加密到 33×65，比较同孔径积分与公共角点。大屏可在确定性重复运行中分角度采集，不能把不同噪声实现下的方向拼成一个相干模式。

参考 [经典辐射推导](https://galileoandeinstein.phys.virginia.edu/Elec_Mag/2022_Lectures/EM_67_Lienard_Weichert.html) 和 [分支常数](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/ablastr/constant.H)。独立 CPU 测试使用这组常数。统一约定和一侧能谱见 [光学后处理](optics.md)。
