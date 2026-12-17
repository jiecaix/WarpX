# 单电子回旋辐射和多网格并行验证

这组测试对照连续轨道和离散 Boris 闭式解，分别检查绝对场强、边缘积分、半步相位和电子在相反磁场中的旋向。固定输入为[正磁场](../../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_cyclotron_plus)和[负磁场](../../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_cyclotron_minus)。编译方法与本次结果见[开发指南](../../docs/development.md)。

## 实际运行

在仓库的 `Tools/VectorTHz` 目录运行。使用三维双精度 WarpX 和一个尚不存在的输出目录。

```bash
python -m examples.cyclotron.run ../../build/bin/warpx.3d results/e2e --tiles --angular
python -m examples.cyclotron.check \
    results/e2e/plus/diags/reducedfiles/rad.txt \
    results/e2e/minus/diags/reducedfiles/rad.txt
python -m vthz.plot results/e2e/plus.npz --thz 1 -o results/e2e/plus_1THz.png
```

第一条命令默认运行两个单电子轴上算例。两项可选参数同时使用时共运行六次 WarpX，每次保留 `inputs`、`run.log` 和 `diags/reducedfiles/rad.txt`。第二条命令单独复核已生成的轴上数据。任一判据失败都会以非零状态退出。阈值只适用于这组固定输入。

| 子目录 | 检查内容 |
|---|---|
| `plus`、`minus` | 单电子，轴上方向。独立闭式解给出每个时间箱的期望矢量场 |
| `plus_cone`、`minus_cone` | `--angular` 增加两个 $9\times17$ 的前向圆锥，极角覆盖 0 到 0.4 rad，方位覆盖 $0$ 到 $2\pi$。检查横向性、Parseval 关系及轴上 $S_3$ 奇分量 |
| `cumulative` | `--tiles` 增加四个独立网格块、四个 OpenMP 线程。权重 1、2、3、4，同相轴上场按 10 倍验证。五帧累计输出，只取最后一帧 |
| `increments` | 同样的四个粒子，筛选 $x>0$，权重和为 6。每次写出后清零，五帧在同一时间网格逐点加场 |

轴上和角度算例均使用半径 1 m。`plus.npz` 和 `minus.npz` 在指定 `--angular` 时存放圆锥谱，否则存放轴上谱。`parity.npz` 保存反转结果，`validation.json` 汇总数值判据。轴上窗口刻意截在周期边界。对于偏轴方向，几何延迟会改变首尾照明，这组角度图用于测试接口和对称性。研究脉冲能量时需另加时间保护区。

## 两个 MPI 进程的复核

先完成上面的 `--tiles` 运行，再使用带 MPI 的可执行程序重跑这两份派生输入。在 `Tools/VectorTHz` 执行以下命令。按所在集群替换启动器及进程绑定参数。每次采用新目录。

```bash
set -eu
exe="$(realpath ../../build-mpi/bin/warpx.3d)"
export OMP_NUM_THREADS=1
for mode in cumulative increments; do
    input="$(realpath "results/e2e/$mode/inputs")"
    mkdir "results/mpi-$mode"
    (cd "results/mpi-$mode" && mpiexec -n 2 "$exe" "$input" >run.log 2>&1)
done
python - <<'PY'
import numpy as np
from vthz import read_screen
for mode in ("cumulative", "increments"):
    def load(folder):
        return read_screen(folder + "/diags/reducedfiles/rad.txt",
                           mode=mode, shape=(1025, 1, 1))
    x = load("results/e2e/" + mode)
    y = load("results/mpi-" + mode)
    err = np.max(np.abs(x.E - y.E)) / np.max(np.abs(x.E))
    print(mode, y.steps, err)
    assert x.steps == y.steps == (204, 409, 614, 819, 1024)
    assert err < 1e-12
PY
```

工况仅用于检验并行正确性。四个粒子不足以测量扩展效率。若只有 C++ 编译器和 Python，可执行 `python -m examples.cyclotron.selftest`。该命令用独立磁旋转和诊断头文件合成数据，并故意损坏首末时间箱、翻转分量、滞后一格和加倍振幅，要求检查器逐一拒绝。

## 连续轨道的绝对基准

给初态 $\gamma\boldsymbol\beta=(0.1,0,0)$ 的单个电子施加 $B_z=sB_0$，其中 $s=\pm1$，$B_0=35.902042585837\ \mathrm T$。关闭粒子向网格沉积和网格场采集，保留直接作用于粒子的常磁场，排除自场影响。粒子权重为 1，轨道半径约 $4.75\ \mu\mathrm m$，整个运动范围落在半宽 $100\ \mu\mathrm m$ 的模拟盒内。

$$
\gamma=\sqrt{1+0.1^2},\quad \beta=0.1/\gamma,\quad
\omega=\frac{e B_0}{\gamma m_e}=2\pi\times10^{12}\ \mathrm{rad/s},\quad
\boldsymbol\beta(t)=\beta(\cos\omega t,s\sin\omega t,0).
$$

这里 $e>0$。电子的电荷是 $-e$。沿 $+z$ 观察，$\mathbf n\cdot\mathbf x=\mathbf n\cdot\boldsymbol\beta=0$，扣除 $R/c$ 后的到达时间就等于源时间。Liénard–Wiechert 辐射项给出

$$
\mathbf E(t)=E_0(-\sin\omega t,s\cos\omega t,0),\quad
E_0=\frac{e\omega\beta}{4\pi\varepsilon_0 cR}
=3.00296505\times10^{-6}\ \mathrm{V/m}\quad(R=1\ \mathrm m).
$$

每个时间箱的精确平均场等于中心时刻的场乘以 $\sin(\omega h/2)/(\omega h/2)$。窗口包含四个整周期，FFT 的频率间隔为 $0.25\ \mathrm{THz}$。采用 $\exp(-i2\pi ft)$ 和基底 $(x,y)$，基频复幅之比为 $A:B=i:s$，所以相位差 $\arg B-\arg A=-s\pi/2$，$S_3/S_0=2\operatorname{Im}(A^*B)/S_0=-s$。一个观察方向仅能给出 $dW/d\Omega=\varepsilon_0 c R^2 E_0^2 T$，不能推断全天球能量。

## 离散 Boris 推进的独立闭式解

屏时间箱宽和推进步长相同，$h=1\ \mathrm{ps}/256$。显式主循环先把动量退半步。记

$$
\alpha=2\arctan(\omega h/2),\qquad
\alpha_h=2\arctan(\omega h/4).
$$

第 $k$ 次完整推进前后的无符号相角为 $k\alpha-\alpha_h$ 和 $(k+1)\alpha-\alpha_h$。其速度差商对应以 $kh$ 为中心的常场，幅值为 $E_0\,2\sin(\alpha/2)/(\omega h)$。屏上第 $j$ 格 $[jh,(j+1)h)$ 各取第 $j$、$j+1$ 段的一半。精确离散均值为

$$
\overline{\mathbf E}_j=E_0\frac{\sin\alpha}{\omega h}
(-\sin\psi_j,s\cos\psi_j,0),
\qquad \psi_j=(j+1)\alpha-\alpha_h.
$$

`rad.intervals = 1025:1025` 只写最后一次输出。其首列为从零计数的 1024，第二列为模拟时间 4.00390625 ps。1025 次推进覆盖 1024 个时间箱，首末段都跨越时间窗边界。舍弃任一跨界段会使相应边缘场损失约一半。闭式解计入了 Boris 数值色散，预期相位斜率对应 $0.9999498051\ \mathrm{THz}$。检查器同时核对离散闭式解和连续极限，避免把 FFT 峰值落在 1 THz 频点误当成数值色散已消失。

| 验收量 | 上限或目标 |
|---|---|
| 离散波形最大矢量误差除以 $E_0$ | $2\times10^{-7}$ |
| 连续箱平均波形的归一化均方根误差 | $1.5\times10^{-3}$ |
| 相位斜率相对 Boris 频率误差 | $10^{-7}$ |
| $A$ 的绝对相位误差 | $1.5\times10^{-3}$ rad |
| 两分量相位差误差 | $3\times10^{-4}$ rad |
| 归一化 Stokes 三个分量的最大偏差 | $3\times10^{-4}$ |
| 角能量相对连续基准的偏差 | $6\times10^{-4}$ |

源代码依据为固定提交的 [显式半步退推](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Evolve/WarpXEvolve.cpp#L661-L691)、[Boris 更新](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Particles/Pusher/UpdateMomentumBoris.H#L28-L55)、[恒定时间步](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Evolve/WarpXComputeDt.cpp#L62-L64)、[半步退推使用外磁场](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Particles/PhysicalParticleContainer.cpp#L1286-L1319)、[外场和网格场的分离](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/Particles/PhysicalParticleContainer.cpp#L1529-L1548) 和 [物理常数](https://github.com/jiecaix/WarpX/blob/440d99dfbe31c27636b5bbc329122202cd404ce4/Source/ablastr/constant.H#L51-L71)。
