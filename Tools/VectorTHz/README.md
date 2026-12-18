# WarpX 矢量太赫兹诊断

在三维显式 WarpX 模拟中，`TimeDomainRadiation` 逐步累加所选物种的带符号辐射电场。这里的 Python 工具把九列时域输出转成方向分辨的复振幅、Stokes 谱、偏振椭圆和孔径能量。适合研究相干 THz 辐射、反向磁场下的旋向变化和空间偏振结构。原生计算使用 SI 单位，频段由后处理选取。

先读[回旋算例](examples/cyclotron/README.md)了解验收量。算法推导分成[粒子辐射与时间窗](docs/kernel.md)和[复场、能量与偏振](docs/optics.md)。开发者可从[编译、调用链和测试记录](docs/development.md)进入。研究设计见[磁化等离子体](docs/magnetized.md)。

## 1. 快速验证

从仓库根目录进入工具目录。下列示例使用 Linux、Python 3.12 和 g++。若只分析已有的九列输出，安装 Python 依赖即可。

```bash
cd Tools/VectorTHz
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash verify_cpu.sh
```

脚本直接编译工作树中的诊断内核，使用轻量 CPU 接口和解析轨迹，生成 `results/bench.json`、`results/demo.npz`、`results/screen.png` 等。合成径向场含四个完整周期，边缘幅值告警符合预期。完整 WarpX 的测试要另外运行。

## 2. 用 WarpX 产生数据

按[开发指南](docs/development.md)在仓库根目录构建 `build/bin/warpx.3d`，然后在 `Tools/VectorTHz` 运行以下命令。驱动脚本要求使用新输出目录，重跑时请更换 `results/e2e`。

```bash
python -m examples.cyclotron.run ../../build/bin/warpx.3d results/e2e --tiles --angular
python -m vthz.plot results/e2e/plus.npz --thz 1 -o results/e2e/plus_1THz.png
python -m vthz results/e2e/plus_cone/diags/reducedfiles/rad.txt \
    --radius 1 --shape 1025 9 17 --band-thz 0 5 --keep-time -o results/e2e/screen.npz
```

`results/e2e/validation.json` 给出闭式解误差和偏振判据。沿 $+z$ 观察时，正、负轴向磁场各有一个 1 THz 峰。采用 $e^{-i2\pi ft}$ 和 $S_3=2\operatorname{Im}(A^*B)$，预期 $S_3/S_0$ 分别为 −1、+1。由零开始的 FFT 第 4 个正频率格即为基频。可直接读回核对。

```python
import numpy as np

with np.load("results/e2e/screen.npz", allow_pickle=False) as d:
    k = int(np.argmin(abs(d["f_Hz"] - 1e12)))
    ix = (k, 0, 0)
    assert d["valid"][ix]
    print(d["f_Hz"][k] / 1e12, d["S3"][ix] / d["S0"][ix])
    print("J/sr", d["dW_dOmega_band"][0, 0])
    print("J in aperture", d["df_Hz"] * d["dW_df"].sum())
```

### 径向偏振与宽窄窗对照

在同一个工具目录中运行[轴向振荡算例](docs/radial.md)。脚本两次启动 WarpX，分别记录 0.5–4.5 ps 和 0–5 ps，保持时间箱宽为 15.625 fs。它会把两份三分量场对齐到相同的物理时刻，分别检查全窗、首箱和末箱，并绘制前半球 1 THz 偏振方向。

```bash
python -m examples.radial ../../build/bin/warpx.3d results/radial
```

打开 `results/radial/radial.png` 查看方向图和解析波形对照。`results/radial/validation.json` 中的 `nested_edge_error_over_peak` 是两个窗在原首末时间箱的最大矢量场差除以窄窗峰值。它和 `edge_peak_ratio` 所衡量的边缘幅值是两个独立的量。

## 3. 接到自己的输入文件

把 [rad_20ps.in](examples/rad_20ps.in) 合入已有三维输入，保留原有的其他诊断名。它是诊断片段，假设 25001 个 1 fs 步、电子物种名为 `electron`。改用实际的物种、观察窗和末次输出步。此实现只允许一个时域辐射屏，可同时选择多个物种并相干相加。

| 输入 | 物理或数值含义 |
|---|---|
| `warpx.reduced_diags_names = rad` 和 `rad.type = TimeDomainRadiation` | 注册屏幕，默认输出 `diags/reducedfiles/rad.txt` |
| `species`、`radius` | 物种名列表、正观察半径（m）。文本未记录半径，后处理须手动传同一数值 |
| `time_min/max`、`n_time` | 去掉 $R/c$ 的到达时间（s），两端都计入。2001 个边界构成 2000 个时间箱 |
| `theta_min/max`、`phi_min/max`、`n_theta`、`n_phi` | 极角从 $+z$ 起，方位角从 $+x$ 向 $+y$ 增长，单位 rad。单点用下界 |
| `precision = 17` | 建议使用双精度场、双精度粒子和 17 位文本输出，避免小时间差舍入 |
| `far_field_approx = 1` | 默认远场，设 0 仍只计算加速度场。谱能量公式要求真空远场 |
| `intervals`、`reset_after_output` | 输出频率与清零方式。每个显式全步都积累，按 `step+1` 触发输出 |
| `filter.random_fraction`、`filter.unistride` | 默认均为 1，抽样没有相干场权重补偿。可按 `filter.function(t,x,y,z,ux,uy,uz)` 选择源群体 |

在模拟工作目录保留每次独立运行的数据。下例从工具目录读入一个单帧 20 ps 屏，实际使用时替换路径。

```bash
python -m vthz /path/to/diags/reducedfiles/rad.txt --shape 2001 17 33 \
    --radius 1 --frame transport --window rect --band-thz 0.1 5 \
    --keep-time --block 64 -o results/field.npz
python -m vthz.plot results/field.npz --thz 1 -o results/field_1THz.png
```

使用本工具时，`n_time` 至少为 3，才能形成两个可读箱。要得到非 DC、非 Nyquist 的偏振频点，矩形窗至少需要 4 个边界，Hann 窗至少需要 5 个边界。多点角轴必须严格递增。实际选窗应按[源区几何与到达时间](docs/kernel.md#观察时间窗的选取与复核)预留保护区。

一个输出含 `n_time*n_theta*n_phi` 行。列依次为从零计的步号、模拟时间、时间索引、屏时间左边界、极角、方位角、Ex、Ey、Ez。最后一个时间平面必须全零。读入后每个值是对应时间箱的平均场，采用箱中心时间。程序会核对网格和帧结构。指定 `--shape` 有助于识别截断。

| 原始文件情况 | 读取方式 |
|---|---|
| 单次完整输出 | 默认 `--mode single`，遇到多帧报错 |
| 多次输出且 `reset_after_output = 0` | `--mode cumulative`，只取最后一个完整快照 |
| 每次输出后清零且所有帧齐全 | `--mode increments`，在同一到达时间网格逐点相加电场，再做 FFT |

不要拼接各帧时间轴或叠加各帧强度。续算前确认辐射屏状态和写出范围，防止漏段或重复。频率间隔由物理记录长度决定。20 ps 对应 0.05 THz，10 fs 的屏间距对应 50 THz Nyquist 频率。对含光学驱动的源须另做防混叠与时间步收敛检查。滤出 THz 频带无法消除已经发生的混叠。

## 4. 结果和适用范围

- `f_Hz, theta_rad, phi_rad` 定义谱数组的三个轴。`A, B` 单位为 V·s/m。`S0...S3` 为未归一化谱 Stokes 量。`phase_rad, psi_rad, chi_rad` 分别是相对相位、椭圆方位角、椭圆率角。用 `valid, phase_valid, psi_valid` 排除暗点和退化点。
- `dW_df_dOmega` 为 J/(Hz·sr)，`dW_dOmega_band` 为 J/sr，`dW_df` 为给定孔径的 J/Hz。单方向或角度切片无有效立体角，孔径积分和模式指标为 NaN。选择 `--keep-time` 可保留 `t_s, E_V_per_m`。
- `parseval_rel` 检查全频数值归一化，`radial_fraction` 检查径向泄漏，`edge_peak_ratio` 检查截窗风险。对非周期脉冲应移动、扩展时间窗复算，检查能量与偏振是否稳定。加 Hann 窗会改变能量。
- `python -m vthz.reversal results/e2e/plus.npz results/e2e/minus.npz -o results/parity.npz` 分解反向磁场下的奇偶响应。双折射时延的输入必须包含透射总场和真空参考，详见[传播算例](docs/magnetized.md)。

本程序估计所选带电粒子的自由空间相干辐射。绝对标定优先使用固定电荷、无抽样、无周期回绕的单层三维显式模拟。磁化等离子体的透射、吸收、边界散射和入射背景需要用独立电磁场诊断交叉核对。非相干 Betatron X 射线的粒子强度叠加另需相应的统计模型。
