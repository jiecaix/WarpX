# 时域辐射内核的独立物理校验

在仓库的 `Tools/VectorTHz` 目录执行下列命令。需要 Linux、支持 C++17 的 g++、Python 和 NumPy。可用环境变量 CXX 指定编译器，临时目录必须允许加载共享库。

```bash
python -m bench.run
python -m unittest discover -s tests -p test_kernel.py -v
```

第一条命令生成数值记录 `results/bench.json` 和九列合成样例 `results/rad_demo.txt`。第二条执行带容差的断言。程序直接编译[当前内核](../../../Source/Diagnostics/TimeDomainRadiation_K.H)，调用 `deposit_segment` 与 `accumulate_particle`。若本地 Git 历史含基线 `440d99d` 且支持 `--no-lazy-fetch`，可执行 `VECTOR_THZ_COMPARE_BASE=1 bash verify_cpu.sh` 做前后对照。适配器从 Git 对象库读取旧文件并核验 SHA-256，无需切换分支。输出中 `upstream` 指这个固定基线，`patched` 指当前工作树。C++ 接口见 `bridge.cpp`。测试只用一个 CPU 线程，以 `std::array`、双精度标量和普通加法替代 AMReX 数组及原子操作。常数与该提交的 `Source/ablastr/constant.H` 对齐。`cpu.screen` 在主机模拟一次除以探测时间格宽的步骤。这项单元测试不覆盖 WarpX 粒子推进、粒子筛选、实际 MPI 归约、输出器或 GPU。集成验证见[回旋算例](../examples/cyclotron/README.md)。

## 积分与计时

设源轨迹段在探测时间上的端点为 $a,b$，按大小排序后，第 $j$ 格的积分是

$$I_j=E_{ab}\max[0,\min(b,t_{j+1})-\max(a,t_j)].$$

数值基准用 NumPy 对全部格子独立求交，覆盖随机区间、反向端点、零长度、同时跨两端、边界相切和分段可加性。最后的边界行应为零。反向端点的排序只测试沉积函数本身。上层轨迹函数要求延迟时间单调递增。

轨迹行按 $[t,x,y,z,\gamma\beta_x,\gamma\beta_y,\gamma\beta_z]$ 排列。默认用同步端点。交错验证把 $x^n,x^{n+1}$ 和 $\beta^{n-1/2},\beta^{n+1/2}$ 输入适配器，独立生成对应半步位置和时间，再比较两个屏幕。有限距离测试采用一步横向运动，从 $-d$ 到 $+d$，对称布置使端点路径差相同，延迟为 $(\sqrt{R^2+d^2}-R)/c$。该测试核对中点辐射项的离散公式，不包含速度近场。

## 绝对场强、偏振与相干性

取单电子 $q=-e$，$b=0.35$，$f=1$ THz，$\omega=2\pi f$，$T=1/f$，$R=1$ m。以 $\boldsymbol\beta=b(\sin\omega t,-r\cos\omega t,0)$ 及其解析位置作为输入。沿正 z 方向，$\boldsymbol n\cdot\boldsymbol\beta=0$ 且 $u=t$，远场为

$$\boldsymbol E = E_0(\cos\omega t,r\sin\omega t,0),\quad E_0=\frac{eb\omega}{4\pi\epsilon_0 cR}.$$

每周期划分 $N=256$ 格，源步与探测格对齐。格均值等于中心值乘 $\sin(\pi/N)/(\pi/N)$。由于有限差分在此几何上直接给出速度变化量，格均值可达到浮点误差水平。只有本单频整周期验证在报告峰值时除去已知的平均效应，不能据此将任意脉冲的数值误差视为浮点误差。

FFT 采用 $e^{-i\omega t}$，定义 $S_3=2\operatorname{Im}(E_1^* E_2)$。归一化向量 $(S_1,S_2,S_3)/S_0=(1-r^2,0,-2r)/(1+r^2)$。依次检查 $r=0,1,0.5,-1$，包括两种相反旋向。

将电子沿正 z 平移 $\Delta z$，信号应提前 $\Delta z/c$。在共同且完整的周期内，两个同轨迹、同电荷辐射源的场相加，轴向能流积分相对单电子为 $2+2\cos(2\pi\Delta z/\lambda)$，在 $0,\lambda/4,\lambda/2$ 处依次为 4、2、0。另检验 $R\mapsto3R$、$q\mapsto7q$ 与异号场抵消，以及匀速粒子不发射。电荷缩放只检验传给内核的有效电荷，宏粒子权重从 PIC 数据传入的过程需要独立核对。

## 离轴延迟与空间变化偏振

令 $\beta_z=b\sin\omega t$，$z=bc(1-\cos\omega t)/\omega$，$\mu=\cos\theta$。有 $u=t-\mu z/c$ 及 $du/dt=1-\mu\beta_z>0$。每个探测边界独立用二分法求出对应源时刻 $t_j$。由远场公式得到

$$E_\theta=\frac{q\sin\theta}{4\pi\epsilon_0 cR}\frac{\dot\beta_z}{(1-\mu\beta_z)^3},\qquad
\overline E_{\theta,j}=\frac{q\sin\theta}{4\pi\epsilon_0 cR\Delta u}
\left[\frac{\beta_z}{1-\mu\beta_z}\right]_{t_j}^{t_{j+1}}.$$

以 128 个固定探测格、$\theta=0.78$ rad 核对源步加密后的相对二范数误差。相邻阶数由 $\log_2(e_h/e_{h/2})$ 给出。此处使用同步解析端点，测量中点场近似的误差，和跨窗裁剪测试相互独立。

合成样例使用同一轴向轨迹，观察 4 ps，共 256 个有效探测格，另含末端零行。角度为 15°、30°、45°，方位 0° 至 360° 每隔 45° 采样一次，包含两端，积分时需给接缝两端半权。理论上 $E_\phi=0$，沿子午线平行移动到共同参考基后 Jones 分量正比于 $(\cos\phi,\sin\phi)$，归一化 Stokes 向量为 $(\cos2\phi,\sin2\phi,0)$。主频位于第 4 个正频率格。该样例仅覆盖一个环形孔径。

## 全空间辐射能量

对上面的横向圆轨迹取 $r=1$。速度模恒定，$\boldsymbol\beta\cdot\dot{\boldsymbol\beta}=0$。起点与终点均在原点，因而所有方向的探测窗恰好覆盖一个完整周期。解析 Liénard 辐射能量及数值积分为

$$W_{\rm ref}=\frac{e^2}{6\pi\epsilon_0 c}\frac{(b\omega)^2}{(1-b^2)^2}T,\quad
W_{\rm num}=\epsilon_0 cR^2\sum_{j,k}\Delta u\,w_k\lvert\overline{\boldsymbol E}_{jk}\rvert^2.$$

对 $\mu$ 采用 24 点 Gauss–Legendre 求积，方位用 48 个不重端点的均匀采样，探测格 64 至 512，源步数取探测格数的两倍。格均值的平方通常低于平方的格均值，所以检查加密后误差下降。这个守恒关系检验辐射通量与规定轨迹的理论辐射功率相符。未检验自洽 PIC 场、粒子动能和辐射反作用的能量收支。
