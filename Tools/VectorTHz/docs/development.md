# 开发指南与验证记录

本目录和 WarpX 内核一起维护。比较基线为 [440d99d](https://github.com/jiecaix/WarpX/commit/440d99dfbe31c27636b5bbc329122202cd404ce4)。此次保留 `TimeDomainRadiation` 的输入名、球面网格及九列输出格式。跨窗轨迹和半步对齐后的数值会变化，旧文件中已经丢弃的辐射贡献需要重新运行模拟才能补回。

## 1. 从源码构建

以下命令从仓库根目录执行。准备支持 C++ 的编译器、CMake、MPI 头文件和启动器，以及可用的 Python 环境。在虚拟环境中装 Python 依赖并配置三维双精度 OpenMP 版本。使用本地 AMReX 26.04 时，在 `cmake` 配置行追加 `-DWarpX_amrex_src=/absolute/path/to/amrex`。默认依赖获取方式要求网络可用。

```bash
python3 -m venv Tools/VectorTHz/.venv
source Tools/VectorTHz/.venv/bin/activate
python -m pip install -r Tools/VectorTHz/requirements.txt
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
    -DWarpX_DIMS=3 -DWarpX_COMPUTE=OMP -DWarpX_MPI=ON \
    -DWarpX_PRECISION=DOUBLE -DWarpX_PARTICLE_PRECISION=DOUBLE \
    -DWarpX_EB=OFF -DWarpX_OPENPMD=OFF -DWarpX_QED=OFF \
    -DWarpX_PYTHON=OFF -DWarpX_FFT=OFF -DBUILD_TESTING=ON
cmake --build build --parallel 6
OMP_NUM_THREADS=1 ctest --test-dir build \
    -R '^test_3d_time_domain_radiation' --output-on-failure
```

这条分支的 [CTest 启动逻辑](../../../Examples/CMakeLists.txt) 会在测试程序前加 MPI 启动器。若构建 `-DWarpX_MPI=OFF`，可为 CTest 另加 `-DMPIEXEC_EXECUTABLE="$(command -v mpiexec)" -DMPIEXEC_NUMPROC_FLAG=-n`。没有启动器时直接执行下面的驱动脚本。测试单进程、非 MPI 的程序只依赖该程序本身。

```bash
cd Tools/VectorTHz
bash verify_cpu.sh
python -m examples.cyclotron.run ../../build/bin/warpx.3d results/e2e --tiles --angular
```

`verify_cpu.sh` 重新生成解析验证数据。`examples.cyclotron.run` 在新目录写实际输入和原始输出，已有目录会被拒绝。要独立比较 MPI 开关，分别用 `build` 和 `build-mpi` 两个构建目录，详见[双进程复核](../examples/cyclotron/README.md)。V100 建议先在仓库根目录执行 `bash Tools/VectorTHz/examples/build_v100.sh`，脚本检查 CUDA 工具链的 sm_70 目标。生产前必须实测设备上的原子加、筛选路径和精度。

## 2. 数据流和维护位置

| 位置 | 职责和约束 |
|---|---|
| [WarpX.cpp](../../../Source/WarpX.cpp) 和 [MultiReducedDiags.cpp](../../../Source/Diagnostics/ReducedDiags/MultiReducedDiags.cpp) | `WarpX` 持有唯一屏对象，归约诊断工厂按 `type` 创建输出器。无该诊断时不分配屏 |
| [TimeDomainRadiation.H](../../../Source/Diagnostics/TimeDomainRadiation.H) 和 [实现](../../../Source/Diagnostics/TimeDomainRadiation.cpp) | 解析物种、网格、过滤条件和重置方式。初始化三角函数表，分配、回传、归约和清空屏。检查整数计数上限及时间步能否分辨 |
| [PhysicalParticleContainer.cpp](../../../Source/Particles/PhysicalParticleContainer.cpp) | 选中的物种保存旧位置及旧动量。显式整步后，`AccumulateTimeDomainRadiation` 按当前 tile 和粒子子区间调用设备函数 |
| [TimeDomainRadiation_K.H](../../../Source/Diagnostics/TimeDomainRadiation_K.H) | `accumulate_particle` 接收已经除以 $mc$ 的动量和带符号的宏电荷 $qw$，计算中点场与探测端点。`deposit_segment` 做时间箱交集，`component_offset` 计算下标 |
| [TimeDomainRadiationDiag.cpp](../../../Source/Diagnostics/ReducedDiags/TimeDomainRadiationDiag.cpp) | `ComputeDiags` 在输出步归约，只在配置要求时清空设备屏。`WriteToFile` 依次写时间、极角、方位角，列定义见[用户指南](../README.md) |
| [io.py](../vthz/io.py) 和 [optics.py](../vthz/optics.py) | 两遍分块读取，校验网格、帧、末端零行，重建时间箱中心。投影横向基、FFT、角积分和有效性掩码 |
| [reversal.py](../vthz/reversal.py) 和 [delay.py](../vthz/delay.py) | 比较相同采样与相位参考的两组复场。反转奇偶分量和相位导数的解释见[磁化等离子体方案](magnetized.md) |
| [原生测试](../../../Examples/Tests/time_domain_radiation/CMakeLists.txt) 和 [基准](../bench/README.md) | CTest 覆盖主程序到文本的全链路，独立 C++ 适配器用于隔离核函数的数学误差 |

CMake 已包含正式诊断源码。本次同步补齐两处 GNU Make 源文件清单。`bench/shim` 只为独立 CPU 测试提供最小 AMReX 接口，不应加入生产构建的头文件路径。

## 3. 必须保持的数值约定

**位置、动量和时刻。** 两条粒子路径都把 `t+dt` 与 `leapfrog=true` 送入内核。动量属于 $t\pm\Delta t/2$。和位置同步后，整个源段在到达时间上的边界由两个端点分别计算。直接回放同步解析轨迹时传 `leapfrog=false`。改变推进器、可变步长或粒子出生时刻前，先重做动量的时间归属推导。见[物理原理](kernel.md)。

**交集和守恒。** 对单位场、观察窗 $[0,1]$，源段 $[-0.1,0.1]$ 应留下 0.1，$[0.9,1.1]$ 应留下 0.1，$[-0.5,1.5]$ 应留下 1。接触边界但不重叠的段贡献为零。先裁剪再求下标，首个箱遇浮点商向上舍入时回查左邻。末箱右边界直接取 `time_max`。每次写入的是电场乘有效重叠时长，单位 V·s/m。此处检查场积分守恒，辐射能量还要检验源步和时间箱的独立收敛。

**内存和并发。** 令 $N=N_tN_\theta N_\phi$。设备上是三个连续分量块，地址为 `c*N + (it*n_theta + ith)*n_phi + iph`。`it = n_time-1` 恒为零，`3*N` 不能超过 `int` 上限。每个 MPI 进程保留整屏。同一进程的不同 tile 可命中同一时间箱，统一使用 `amrex::HostDevice::Atomic::Add`，以覆盖 OpenMP 线程和设备线程。条件筛选在进入并行循环前预编译共享表达式，标记、前缀和及压缩索引使用 `Gpu::AsyncVector`，避免异步核仍在读取已释放的临时存储。主机回传后 `ReduceRealSum`，再除以一次箱宽。切勿在 Python 中重复除以箱宽。

**筛选和重置。** 全量路径和筛选路径应给相同粒子传相同电荷与半步标志。改变抽样比例会改变相干场。输出间隔只决定何时读屏。累计帧互相包含，清零帧对应不同源时间段，但到达时间仍可重叠。原始文本缺少半径、筛选和重置信息，务必同时保留输入、实际参数、提交号及日志。未验证从检查点恢复该屏的完整历史。

## 4. 验证记录

### 首次集成的回归结果（8a99d8c）

首次集成使用 GNU C++ 14.2、CMake 4.5.1、Python 3.12、NumPy 2.3.5 和 [AMReX 26.04 源码](https://github.com/AMReX-Codes/amrex/tree/9219ba416b7ba2073dd1b12bf19fdce27391f17b)。源码归档无 Git 标签信息，运行横幅显示 26.03，版本按归档提交标识确定。为缩短构建时间，本次两套本地 CMake Release 配置均覆盖 `-DCMAKE_CXX_FLAGS_RELEASE="-O0 -DNDEBUG"`，并关闭 ccache。下表为正确性测试，不能用于估计生产速度。

| 检验对象 | 实际结果 |
|---|---|
| 解析及接口测试 | `python -m unittest discover -s tests -v` 通过 27 项。覆盖跨窗、半步、相干抵消、有限距离、读写、偏振基、时延和反转 |
| 离轴解析轨迹 | 128 个固定时间箱，2048 源步每周期，相对二范数误差 $1.013\times10^{-5}$ |
| 全空间能量 | 512 个时间箱，1024 源步，相对 Liénard 理论能量偏差 $3.959\times10^{-5}$ |
| 3D OpenMP 双精度 | 无 MPI 构建和启用 MPI 构建各通过 8/8 项时域辐射 CTest。每套均为四个单进程工况的运行和分析 |
| 单电子两种磁场 | 相对离散 Boris 闭式解的最大矢量误差除以 $E_0$ 为 $2.212\times10^{-13}$ 以内。首尾箱最大归一化误差 $1.903\times10^{-13}$ 以内。相对连续箱平均解的归一化 RMS 为 $7.394\times10^{-4}$ |
| 频率和旋向 | FFT 峰 1 THz，相位斜率 0.9999498051 THz。正、负磁场轴上 $S_3/S_0$ 分别为 −0.9999999987 和 +0.9999999987 |
| 四网格块、四线程 | 五帧累计、筛选后清零两组的有效权重和为 10、6。按权重和还原后两组离散解误差均低于 $2.22\times10^{-13}$ |
| MPICH 5.0.2，同机双进程，每进程一线程 | 相对单进程四线程的最大分量差除以参考场最大绝对分量，累计模式 $4.51\times10^{-16}$，清零模式 $1.88\times10^{-16}$ |
| 正磁场圆锥屏 | $9\times17$ 个方向、1024 个有效箱，Parseval 相对误差 $9.59\times10^{-16}$。从原始文本重算与直接分析返回的 34 个数组逐项一致 |

双进程运行使用 MPICH 的 OFI 共享内存通道，设 `MPIR_CVAR_CH4_NETMOD=ofi FI_PROVIDER=shm FI_SHM_DISABLE_CMA=1 MPIR_CVAR_CH4_CMA_ENABLE=0` 以适应本地进程间通信限制。集群按自身 MPI 配置启动。未进行多节点、CUDA、V100、GNU Make 全编译或自洽等离子体工况测试。

### 新增的空间偏振与时间窗回归

增加本例后，使用 AMReX 26.04 的 Git 检出版本重新构建三维双精度 OpenMP 程序，关闭 MPI，编译参数同上。独立测试通过 30/30 项，时域辐射 CTest 通过 10/10 项，包含 5 个算例的运行和分析。另用实际可执行程序复跑两种时间窗和回旋例的 `--tiles --angular` 组合。前表的双进程验证属于首次集成，这次未对新增算例运行 MPI 或 CUDA。

[径向偏振算例](radial.md)使用 [examples/_warpx.py](../examples/_warpx.py) 和回旋算例共用的单进程启动函数。每个子目录只接受一次运行，保存完整输入和标准输出。脚本对未使用的 WarpX 参数报错，避免输入名变动后悄悄跳过驱动场或诊断配置。

- `examples.radial.check_screen` 在实际写出的角网格上检查径向偏振，检验频点、暗轴、半球积分和两种探测基。`equatorial_mean` 提供独立的解析参考。原生 `test_3d_time_domain_radiation_radial` 只需窄窗运行和分析。
- `examples.radial.compare_windows` 负责配对宽窄窗。若改变 `n_time` 或采样间隔，请同步更新两窗的整数偏移 `PAD`、网格断言和输入，再按实际箱边界核对物理时刻。`tests/test_radial.py` 覆盖故意丢失边缘场、物理时钟错位和角环方向错误。
- 新增算例后的完整验收命令为 `bash verify_cpu.sh`、`python -m examples.radial ../../build/bin/warpx.3d results/radial` 和本页开头的 CTest 命令。前两条从 `Tools/VectorTHz` 运行。增加测试后需要重新运行 CMake 配置，确认 CTest 已列出径向测试。

## 5. 修改和定位问题

1. 先用 `python -m unittest discover -s tests -p test_kernel.py -v` 隔离内核。若跨窗或分割一致性失败，检查区间边界和最后一行。若只有波形相位不符，检查动量交错及时间箱中心。
2. 修改 C++ 后重新构建，再跑全部时域辐射 CTest。主峰落在 1 THz 的容许区间仍可能掩盖半步误差，保留离散闭式解和相位判据。
3. 改变筛选器、线程策略或场布局时运行 `--tiles` 与双进程复核。对消很强的暗区用亮区峰值归一化或比较绝对场。保留基线精度和测试阈值。
4. 增加后处理量时，先在 `tests/test_optics.py` 添加有解析解的输入，再维护 CLI、单位与无定义点掩码。改变输出格式时同步更新读入器、版本说明和多帧测试。
5. 在仓库根目录运行 `python .github/workflows/source/check_inputs.py`、`ruff check Tools/VectorTHz Examples/Tests/time_domain_radiation` 和 `ruff format --check Tools/VectorTHz Examples/Tests/time_domain_radiation`。参数定义位于[参数手册](../../../Docs/source/usage/parameters.rst)，英文示例位于[数据分析指南](../../../Docs/source/dataanalysis/workflows/vector_thz.rst)。
