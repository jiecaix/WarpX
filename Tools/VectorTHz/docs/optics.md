# 角分辨复场与经典空间–偏振分析

## 先确认数据对应什么

`vthz.optics.analyze(t, theta, phi, E, radius, *, frame="transport", window="rect", fmin=0.0, fmax=None, block=128, floor=1e-12)` 接收实场，返回只包含 NumPy 数组的字典，可用 `np.savez_compressed(path, **result)` 存储。时间、长度、角度、频率、电场分别使用 s、m、rad、Hz 和 V/m。传入 `E[时间, 极角, 方位角, xyz]`，`t` 为等间隔时间箱中心。原始 WarpX 文件中保留的终点行须先移除，左边界须平移半个时间箱。若采用 `time_max - time_min = 650 fs`，完整时间窗的频率间隔为 1.53846 THz，补零不增加独立频率信息。解析 0.1 THz 间隔至少需要 10 ps，若要区分相近谱线还需考虑窗函数与脉冲物理长度。

每个方向要先累加所有相关粒子的带符号场，保留相位抵消。多份输出若为累计快照，选取其中一个完整快照即可。仅当贡献互不重叠且记录在相同的观察时间、角度网格和相同参考半径时，才可将场逐点相加。不能把同一粒子贡献重复计入。若每个样本代表一次不同的实验发次，直接平均复场要求相位参考一致。对偏振统计通常应平均相干矩阵或 Stokes 量，不能用单次确定性 Jones 场估计发次间退偏。

## 从实验坐标系到探测面

记 $s_\theta{}=\sin \theta{}$、$c_\theta{}=\cos \theta{}$，对 $\phi{}$ 作同样记号。远场方向和右手局域坐标为

$$
\mathbf n=(s_\theta{} c_\phi{},s_\theta{} s_\phi{},c_\theta{}),\qquad
\mathbf e_\theta{}=(c_\theta{} c_\phi{},c_\theta{} s_\phi{},-s_\theta{}),\quad
\mathbf e_\phi{}=(-s_\phi{},c_\phi{},0).
$$

`basis(theta,phi,"spherical")` 返回 $\mathbf e_\theta{},\mathbf e_\phi{},\mathbf n$。`transport` 把 $+z$ 方向的 $x,y$ 轴沿子午线平行移动，基矢为

$$
\mathbf e_1=c_\phi{}\mathbf e_\theta{}-s_\phi{}\mathbf e_\phi{},\qquad
\mathbf e_2=s_\phi{}\mathbf e_\theta{}+c_\phi{}\mathbf e_\phi{}.
$$

这组基矢在 $\theta{}=0$ 与方位角无关，在 $\theta{}=\pi{}$ 处仍有路径依赖。对前向圆锥，可将其理解为理想无扭转的角度映射。若实际透镜、窗口、晶体或天线引入不同的 Jones 传递，需按光路校准。比较实验和模拟时必须说明角度范围、收集效率和坐标约定。

记 $x_j=\mathbf E_j\cdot\mathbf e_1$，$y_j=\mathbf E_j\cdot\mathbf e_2$。程序另算径向泄漏分数 $\sum w_\Omega{} h_j^2 |\mathbf E_j\cdot\mathbf n|^2/\sum w_\Omega{} h_j^2 |\mathbf E_j|^2$。无立体角权重时仅以等权采样点做诊断。真空辐射远场中的该值应接近零。若存在强径向场，要检查几何、观察距离和字段含义。以下能量公式假定场横向、外向传播且处于真空远场。有限距离的加速度场本身不足以确定一般近场的 Poynting 通量。

## 时间积分与能量归一化

对 $N$ 个时间箱，$t_j=t_0+j\Delta t$、$f_k=k/(N\Delta t)$。用 NumPy 正变换符号定义

$$
A_k=\Delta t\,e^{-2\pi{} i f_k t_0}\sum_{j=0}^{N-1}h_j x_j e^{-2\pi{} i j k/N},\qquad B_k=A_k[x\mapsto y].
$$

相位参考为分支的观察时间原点，含箱中心的公共相位修正。若恢复物理到达时刻 $t+R/c$，两分量同乘 $\exp(-2\pi{} i fR/c)$。默认矩形窗 $h_j=1$。`hann` 使用对称余弦窗 $h_j=[1-\cos(2\pi{} j/(N-1))]/2$，输出对应加窗后的信号，既不扣均值也不乘经验振幅增益。物理总能量应用覆盖完整脉冲的矩形窗检验。箱平均对单频场带来 $\mathrm{sinc}(\pi{} f\Delta t)$ 幅度响应，此处 $\mathrm{sinc}(u)=\sin u/u$。程序不反卷积该响应，输出是箱均值序列的中心采样谱。高频偏差需要细化时间箱与粒子步长分别检查。

实信号一侧谱取 $k=0,\ldots,\lfloor N/2\rfloor$。DC 和偶数长度时的 Nyquist 项权重 $g_k=1$，其他项 $g_k=2$。单侧权重只用于能量。由 $\mathbf B_{\rm rad}=\mathbf n\times\mathbf E/c$ 和离散 Parseval 关系得到

$$
D_k=\frac{d^2 W}{df\,d\Omega{}}(f_k)=\epsilon_0 c R^2 g_k(|A_k|^2+|B_k|^2),
\qquad \Delta f\sum_k D_k=\epsilon_0 c R^2\Delta t\sum_j h_j^2(x_j^2+y_j^2).
$$

按离散频点求和时乘 $\Delta f$，不再对首末点施加梯形半权。Parseval 检查只验证离散变换和单位的一致性，物理辐射能量还需用独立的 Liénard 公式或其他基准检验。截窗、有限孔径、未解析的高频、箱内平均和相干干涉都会影响物理能量比较。

## Stokes、相位与椭圆

$$
S_0=|A|^2+|B|^2,\quad S_1=|A|^2-|B|^2,\quad
S_2=2\Re(A^*B),\quad S_3=2\Im(A^*B).
$$

定义相位差 $\delta=\arg(A^* B)$、长轴方向 $\psi=\tfrac12\operatorname{atan2}(S_2,S_1)$（模 $\pi{}$）、带符号椭圆率角 $\chi=\tfrac12\operatorname{atan2}(S_3,\sqrt{S_1^2+S_2^2})$。短长轴比为 $|\tan\chi|$。在此约定下，第一分量为 $\cos \omega{}t$、第二分量为 $+\sin \omega{}t$ 时 $S_3/S_0=-1$。改变傅里叶符号、基矢顺序或观察方向可改变手性标签，建议用该算例核对仪器正负号。

每个非零确定性 Jones 向量都满足 $S_1^2+S_2^2+S_3^2=S_0^2$。单方向单频点的偏振度恒为一，不能据此排除实验退偏。若探测器对多频或多次独立发次做强度平均，应先以响应函数对各 Stokes 量加权求和，再归一化。若将不同传播方向相干聚焦到同一点，应先传播并叠加复场。

## 空间与偏振的非可分离性

在一个频点，固定角度到共同偏振基的映射，令 $\mathbf u_a=(A_a,B_a)^T$。对同一个相干场的不同方向 $a$ 取部分迹

$$
G=\frac{\sum_a w_a\mathbf u_a\mathbf u_a^\dagger}{\sum_a w_a\mathbf u_a^\dagger\mathbf u_a},\quad
C=2\sqrt{\lambda_1\lambda_2},\qquad K=(\lambda_1^2+\lambda_2^2)^{-1},
$$

其中 $\lambda_{1,2}$ 为 $G$ 的特征值。若场处处等于同一 Jones 向量乘标量空间模式，则 $C=0,K=1$。若两正交偏振承载正交且等能量的空间模式，则 $C=1,K=2$。强度趋近零时该比值无定义。近秩一时，程序将原始复场投影到弱本征方向，直接重算较小本征值，以降低消去误差。

固定全局酉变换保持 $C$ 和 $K$。随方向变化的基变换会改写偏振与空间的划分。测试中的径向偏振环在 `transport` 下给出 $C=1$，在 `spherical` 下成为单一分量，给出 $C\approx0$。应结合收集光路给出可操作的基底，比较同一孔径的结果并检查角分辨率收敛。强偏振随机混合也可给出相同的二阶矩阵。这里只讨论单次相干经典矢量场的模式分解，不能据此认定量子纠缠，也不构成量子态测量。

## 输出与判据

| 键 | 含义与单位 |
| --- | --- |
| `f_Hz, df_Hz, dt_s, t0_s, n_samples, radius_m, theta_rad, phi_rad, frame, window, floor` | 坐标和计算选项，频率按闭区间筛选 |
| `A, B` | 角分辨复场，V·s/m，谱图轴顺序统一为频率、极角、方位角 |
| `S0, S1, S2, S3` | 原始谱 Stokes，(V·s/m)²，未除以强度 |
| `phase_rad, psi_rad, chi_rad` | 相位差、长轴角与椭圆率角，掩码外为 NaN |
| `valid, phase_valid, psi_valid` | 椭圆率角、相位差、长轴角的有效性 |
| `dW_df_dOmega, dW_df` | 每单位立体角的能量谱 J/(Hz·sr) 与孔径积分谱 J/Hz |
| `dW_dOmega_time, dW_dOmega_fft, dW_dOmega_band` | 每 sr 的时域能量、全频谱积分和所选频带积分，J/sr |
| `parseval_rel, radial_fraction` | 各方向时频绝对差的最大值除以时域最大值，以及径向泄漏分数 |
| `solid_angle_sr, gram, concurrence, schmidt_number` | 立体角权重、归一化偏振矩阵及经典模式指标 $C,K$ |

极角和方位角各至少两个点，严格递增，极角在 $[0,\pi{}]$ 内，方位跨度不超过 $2\pi{}$ 时，才按 $-\cos \theta{}$ 和 $\phi{}$ 两轴的梯形权重积分。只覆盖首末采样角之间的孔径。完整方位角应包含相隔 $2\pi{}$ 的两个端点，端点各取半宽。输入 $0,\pi{}/2,\pi{},3\pi{}/2$ 仅覆盖四分之三圈。单条射线、单个角切片或带符号极角扫描仍返回逐方向结果，孔径积分与模式指标为 NaN。

`valid` 要求非 DC、非 Nyquist，且 $S_0$ 大于 `floor` 乘本次全频全角峰值。额外的舍入误差下限用于屏蔽纯径向场投影产生的数值残量。模式指标对孔径平均强度施加同一阈值。`phase_valid` 另要求两个分量各自功率占比均大于 `floor`。`psi_valid` 另要求线偏振分量占比大于 $\sqrt{\mathtt{floor}}$。阈值默认 $10^{-12}$，仅排除相对弱信号，实际噪声应另外标定。低于阈值的数据仍计入能量。对于全零场，Parseval 相对误差约定返回 0，径向分数未定义。

`block` 控制每次 FFT 的方向数。时间域输入可用内存映射，输出仍保留所有选频后的谱图。若内存紧张，先收窄 `fmin, fmax`，再调小 `block`。在包根目录执行 `python -m unittest discover -s tests -p test_optics.py -v` 可独立检验本模块。
