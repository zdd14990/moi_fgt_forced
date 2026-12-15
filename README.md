# Forced & Semilinear Heat Solver via Clipped MOI-FGT (`moi_fgt_forced`)

在水平 $1$-周期、上下零温壁（$z=0,1$）区域 $D=[0,1)\times[0,1]$ 上，仅利用单次自适应目标裁剪热核变换（`MOI_CLIP`）结合近壁短时响应解析亏量补正（`wall_bl_corr`），直接对 Duhamel 体热势执行时间求积，高精度求解受迫与半线性热方程

$$
\partial_t u = d\,\Delta u + f, \qquad u(x+1,z,t)=u(x,z,t), \qquad u(x,0,t)=u(x,1,t)=0, \qquad u\big|_{t=0}=u_0.
$$

本仓库完全自包含，**无任何外部库或同级目录依赖**（已内置全部无源 MOI-FGT 算子模块、二维自适应体 BoxFGT 内核及参考 BLAS/LAPACK Fortran 源码），全程 **0 次 FMM / 全局椭圆 Poisson 求解**，仅需 `gfortran` 与 `make` 即可在 **macOS**、**Windows** 和 **Linux** 上直接编译运行。

---

## 核心特性

1. **7 种单步与多步 Duhamel 体热势时间求积格式**（左端点与齐次传播项自动合并）：
   | 格式常量 | 方法说明 | 理论阶 | 启动需求 | 每步 FGT 调用数 |
   |---|---|:---:|---|:---:|
   | `METH_TRAP (1)` | 步内二阶梯形 / EAM2 | $O(\Delta t^2)$ | 自启动 | **1 次** |
   | `METH_GL1 (2)` | 步内中点 / 1 点 Gauss–Legendre | $O(\Delta t^2)$ | 自启动 | **2 次** |
   | `METH_SIMPSON (3)` | 步内 Simpson / 3 点 Gauss–Lobatto | $O(\Delta t^4)$ | 自启动 | **2 次** |
   | `METH_EAM3 (6)` | 三阶多步指数 Adams–Moulton | $O(\Delta t^3)$ | 1 步自启动 | **2 次** |
   | `METH_GL2 (4)` | 步内 2 点 Gauss–Legendre | $O(\Delta t^4)$ | 自启动 | **3 次** |
   | `METH_EAM4 (7)` | 四阶多步指数 Adams–Moulton | $O(\Delta t^4)$ | 2 步自启动 | **3 次** |
   | `METH_GL3 (5)` | 步内 3 点 Gauss–Legendre | $O(\Delta t^6)$ | 自启动 | **4 次** |

2. **近壁短时响应解析亏量补正（`wall_bl_corr = .true.`）**：
   消除奇延拓体热势在源项壁面偶阶法向导数 $\partial_z^{2k}f\big|_{z=0,1}\neq 0$（含 $f\big|_{z=0,1}\neq 0$）时由热边界层非解析半整数幂诱导的时间求积降阶，修正项直接加在体热势上。表中给出各格式的设计阶。实际误差还取决于空间分辨率、时间步长和数据光滑性。

3. **半线性与一般非线性真自启动求解器（`solve_forced_semilinear`）**：
   提供**逐点隐式求根**（`SEMI_IMPLICIT_PT`，二次反应采用无大数相减 Citardauq 闭式根，每步 $s-1$ 次 FGT）、**AB–AM 预测–校正**（`SEMI_PC_AB_AM`，校正步 0 次额外 FGT）以及面向一般前向非线性算子的**三点外推黑盒 $\mathrm{PECE}$ 预测–校正 `EAM4-PEC`**（`SEMI_PC_EAM`，每步 2 次非线性求值、$s-1=3$ 次 FGT、0 次求逆，含 4 子盒 256 点过采样二次去混淆），从 $t=0$ 的初值启动。

4. **动态 2:1 平衡四叉树场代数**：
   所有状态与源项定义在 $8\times 8$ 第一类 Chebyshev 叶节点上，支持精确双七次细分延拓、多树并集线性组合及保 2:1 平衡的自底向上粗化。

---

## 跨平台构建与测试（macOS / Windows / Linux）

### 1. 环境准备

- **macOS（Apple Silicon / Intel）**：安装 Xcode Command Line Tools 及 Homebrew GCC：
  ```bash
  brew install gcc
  ```
- **Windows（MSYS2 UCRT64 / MinGW-w64）**：安装 `gfortran` 与 `mingw32-make`（或 GNU `make`）。默认自动识别 `C:/msys64/ucrt64/bin`，也可通过 `MOI_TOOLCHAIN=D:/path/to/bin` 覆盖或直接使用系统 `PATH` 中的 `gfortran`。
- **Linux**：安装 `gfortran`、`make`、`binutils`。

### 2. 编译与自检命令

在仓库根目录执行（Windows PowerShell / `cmd.exe` 下若使用 MinGW Make，将 `make` 替换为 `mingw32-make`）：

```bash
# 并行编译静态库 (build/libmoi_heat.a, build/libmoi_forced.a) 与主驱动 build/forced_driver
make -j4

# 运行完整数学与算法自检套件 (i^n erfc 精度、闭式矩、L=18 条件数、边界层恢复与多项式精确度)
make test

# 使用 -O0 -g -fcheck=all 全量数组越界与运行期严检模式编译并验证
make check

# 清理构建目录
make clean
```

### 3. 命令行驱动子命令示例

编译完成后可直接调用 `build/forced_driver`（Windows 下为 `build\forced_driver.exe`）运行各类收敛与性能实验：

```bash
# 完整单元自检与对抗审计
./build/forced_driver selftest

# 壁面不相容源项收敛验证：<compat_case 1..3> <method_id> <n_steps> <eps_fgt> [wall_corr 0|1]
./build/forced_driver conv_compat 3 5 16 1.0e-11 1

# 多模态光滑源收敛验证：<method_id> <n_steps> <eps_fgt> <uniform_lev>
./build/forced_driver conv_modal 3 16 1.0e-10 0

# 半线性反应扩散收敛验证：<order 2|4> <semi_mode 1|2|3> <n_steps> <eps_fgt>
./build/forced_driver conv_semi 4 1 16 1.0e-10

# 无外源二维 Fisher-KPP 自由演化（含 EAM4-PEC 黑盒模式 semi_mode=3）：
./build/forced_driver conv_fisher 4 3 32 1.0e-12 1 build/fisher_snap.bin
```

---

## Fortran 调用接口

链接 `build/libmoi_forced.a` 与 `build/libmoi_heat.a`，并在编译时添加 `-Ibuild/obj`：

```fortran
use moi_cheb, only: rk
use forced_heat_solver, only: solver_cfg, step_stats, METH_SIMPSON, METH_GL3, &
    SEMI_IMPLICIT_PT, SEMI_PC_AB_AM, SEMI_PC_EAM, solve_forced_linear, solve_forced_semilinear
use forced_tree_ops, only: pfield

type(solver_cfg) :: cfg
type(pfield) :: u_end
type(step_stats) :: tot_stats, last_step_stats
integer :: status

cfg%d = 0.2_rk
cfg%eps_fgt = 1.0e-10_rk
cfg%tol_tree = 1.0e-11_rk
cfg%wall_bl_corr = .true.

call solve_forced_linear(u0_fun, f_src_fun, t_final, n_steps, METH_GL3, cfg, &
    u_end, tot_stats, last_step_stats, status)
```

---

## 使用和诊断

- 默认采用严格分辨率检查。如果 `status` 非零，请先检查参数和网格，丢弃该次输出。容量不足时可提高 `max_lev`、`max_phys_boxes`、`max_ext_boxes` 或 `extra_levels`。只有明确接受封顶近似时才设置 `clamp_at_max_lev=.true.`。
- 对窄源项，可在 `cfg%probes(2,n)` 的每列传入一个已知位置的 `(x,z)`。有限采样无法保证检出任意黑盒函数中的窄峰。
- 变步长推进使用实际时间节点，壁面修正覆盖求积中用到的最大滞后。双周期问题应关闭壁面修正。
- `make check` 同时运行底层网格操作和壁面历史的独立回归测试。

## 目录结构

```text
moi_fgt_forced/
├── Makefile                    # 跨平台构建脚本（支持 macOS / Windows / Linux）
├── README.md                   # 说明文档与接口指南
├── src/
│   ├── forced_tree_ops.f90     # 自适应 2:1 平衡四叉树代数、细分延拓、并集组合与粗化
│   ├── forced_wall_bl.f90      # 近壁短时渐近求积亏量补正、i^n erfc 求值与高阶法向导数提取
│   └── forced_heat_solver.f90  # 单步/多步 Duhamel 热势推进与半线性反应扩散求解器
├── tests/
│   ├── forced_ops_guards.f90  # 首次调用、网格转移、历史时间与异常输入测试
│   └── forced_driver.f90       # 四倍精度数学校验、对抗审计及线性/半线性收敛与计时驱动
└── vendor/
    ├── moi_fgt/                # 内置无源自适应裁剪 MOI-FGT 算子模块
    ├── fgt/src/                # 二维自适应体 BoxFGT/目标裁剪内核与参考 BLAS/LAPACK
    └── platform/               # 纯 Fortran BLAS 符号桥接与追踪统计块
```
