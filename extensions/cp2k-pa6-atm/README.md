# CP2K 2026.2 · PA6 周期三体色散 CUDA 补丁

This experimental extension accelerates the periodic D3 Axilrod–Teller–Muto
(ATM) sum for a fixed-cell, 152-atom PA6 calculation. It targets one MPI
rank and forces without stress. The two patches are alternatives for separate
CP2K source trees. The CUDA build requires GPU plane waves and a CPU grid.

本目录保存独立构建补丁和合成算例。版本固定在 [CP2K 2026.2 的 67b5da876dd6](https://github.com/cp2k/cp2k/tree/67b5da876dd6a76b8b021d5a04d1c81ba79a4c50)。测试机器使用 Linux、CUDA 13.1 和 RTX 5080。此分支不修改既有 PE 或 PA6 归档。

## 补丁与接口

| 文件 | 作用 |
| --- | --- |
| [pa6-atm-cuda.patch](pa6-atm-cuda.patch) | 完整补丁，含 CPU 缓存、Fortran 接口、CUDA 源文件和 CMake 修改 |
| [cache-only.patch](cache-only.patch) | 独立对照，保留同一套有序原子对缓存、配位数导数累加和包围盒筛选，三体求和留在 CPU |
| [pa6_atm.cu](pa6_atm.cu) | 完整补丁中 CUDA 文件的逐字节副本，供审阅和单元测试 |
| [sources.json](sources.json) | 上游提交和补丁应用前后的 SHA-256 摘要 |
| [verify.py](verify.py) 和 [derivatives.py](derivatives.py) | 核对补丁、能量、周期计数、坐标与配位数偏导 |

每次计算用当前配位数重建有序原子对的 C6 及两个偏导。原有 CP2K 邻居表提供 AB 记录。Fortran 用 `BIND(C)` 将记录、周期平移、坐标及参数传给 `pa6_atm`。一个线程束处理一个 AB 和一个候选晶胞，按 C 的索引分工。`triple` 写入分散的双精度部分和，`combine` 按分量归并。Fortran 根据各原子累计的配位数权重遍历邻居，将间接导数写回原数组。二体项与长程修正沿用原路径。

输出前两个数是三体能量和计数，随后每个原子依次保存三个坐标导数以及配位数的负偏导。遵循 CP2K 内部的梯度符号约定。CPU 实空间网格、平面波 FFT 和对角化沿用上游内核。两个补丁都在进入 `src` 子目录前显式设置 `CP2K_DBCSR_USE_CPU_ONLY`。

## 应用与构建

以本目录为当前目录，`CP2K_SRC` 指向上面提交的干净、独立 CP2K 源码副本，使用 LF 换行。先运行只读检查。脚本在临时目录分别应用并反向应用两个补丁。

```bash
set -eu
ext="$PWD"
: "${CP2K_SRC:?set CP2K_SRC to a fresh CP2K 2026.2 source tree}"
python3 verify.py --source "$CP2K_SRC" --patches-only
git -C "$CP2K_SRC" apply --check "$ext/pa6-atm-cuda.patch"
git -C "$CP2K_SRC" apply "$ext/pa6-atm-cuda.patch"
```

以下是本实验用到的主要 CMake 选项。需要已配置的 CP2K 依赖、MPI、CPU 版 DBCSR、OpenBLAS、ScaLAPACK 和 NVIDIA 工具链。依本机环境设置编译器、`CMAKE_PREFIX_PATH` 及依赖前缀。使用独立的构建目录。

```bash
cmake -S "$CP2K_SRC" -B "$CP2K_SRC/build-pa6" \
  -DCMAKE_BUILD_TYPE=Release -DCP2K_USE_EVERYTHING=OFF \
  -DCP2K_USE_MPI=ON -DCP2K_USE_MPI_F08=ON -DCP2K_USE_DBCSR_CONFIG=ON \
  -DCP2K_USE_ACCEL=CUDA -DCMAKE_CUDA_ARCHITECTURES=120 -DCMAKE_CUDA_STANDARD=17 \
  -DCP2K_ENABLE_PW_GPU=ON -DCP2K_ENABLE_GRID_GPU=OFF -DCP2K_ENABLE_DBM_GPU=OFF \
  -DCP2K_USE_TBLITE=ON -DCP2K_USE_CUSOLVER_MP=ON -DCP2K_USE_NVHPC=OFF \
  -DCP2K_BLAS_VENDOR=OpenBLAS -DCP2K_SCALAPACK_VENDOR=GENERIC
cmake --build "$CP2K_SRC/build-pa6" --target cp2k-bin --parallel 4
"$CP2K_SRC/build-pa6/bin/cp2k.psmp" --version
```

CUDA 补丁需要同时启用 CUDA 和 `CP2K_ENABLE_PW_GPU` 才会链接 `pa6_atm`。只选 CPU 时，在另一份干净源码上单独应用 `cache-only.patch`，使用 `CP2K_USE_ACCEL=NONE` 和 `CP2K_USE_CUSOLVER_MP=OFF`，去掉上面的 CUDA 和 GPU 开关。两份补丁均已包含共享逻辑，不可叠加使用。完整复核还应保留一份未打补丁的 CPU 程序。

## 验证与使用边界

用 Python 3 和 NumPy 执行。第一行用 C++17 主机实现，Linux 默认使用 g++，Windows x64 使用 Zig。第二行在 Linux 下通过 nvcc 运行实际设备内核。

```bash
python3 verify.py
python3 verify.py --cuda --arch sm_120
```

测试独立枚举非周期和周期三元组，检查能量、周期计数、平移不变性及坐标和配位数的中心差分。能量绝对误差限值为 1e-12，最大导数绝对误差限值为 5e-10。`--patches-only` 不需要 NumPy。以上检查不能取代全程序同坐标对照。

- 使用 `DFTD3(BJ)` 并开启 `CALCULATE_C9_TERM T`。实际调用时，标准输出中的 `PA6_ATM_CUDA` 依次记录 AB 记录数、晶胞数、有效三体项数与能量（Ha）。未触发时检查分支条件。
- CUDA 入口按原子数和计算选项选择，**不识别材料名称**。验证范围限于本项目的 152 原子固定胞、单 MPI 进程、求力、无应力、无原子能量分解的体系。使用动态配位数，不含排除对及分子过滤。还检查截断平滑区和候选晶胞数。未满足条件时走主机路径。
- AB 缓冲最多容纳 1,000,000 条，候选晶胞上限为 10,000。AB 溢出或设备调用失败会终止本次计算。浮点归并顺序可变，应比较能量和逐原子力的误差，不要求逐位相等。
- 应独立核对未修改 CPU 程序的能量、力与三体项计数。对照必须固定坐标、基组、k 点和网格。晶胞优化、多 MPI 进程及其他材料未做 GPU 验证。
- 补丁仅包含计算内核和编译接入。几何更新、轨迹管理、私有结构、性能数据和机器路径均独立保存。

## 来源与许可

修改以 CP2K developers group 的 [qs_dispersion_d3.F](https://github.com/cp2k/cp2k/blob/67b5da876dd6a76b8b021d5a04d1c81ba79a4c50/src/qs_dispersion_d3.F) 为基础，保留上游文件的版权和 SPDX 声明。此目录内的 CP2K 补丁、内核和测试按 GPL-2.0-or-later 提供，见 [COPYING](COPYING)。这项声明仅涵盖本扩展目录。
