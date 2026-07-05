# SecFloat-Inspired `sinpi` 近似方法实验

本仓库用于课程报告实验：

```text
面向安全浮点计算的初等函数近似方法比较：以 SecFloat 中的 sinpi 计算为例
```

实验目标不是重写完整 SecFloat，而是围绕 `sinpi(x) = sin(pi * x)` 的 range-reduced core，比较不同近似/系数生成方法在以下维度上的取舍：

```text
1. 明文精度：max_abs_error / mean_abs_error / p99_abs_error
2. 明文运行时间：runtime_seconds_mean
3. 2PC 成本：total_time_ms / FP ops/s / communication bits per op / rounds
```

核心论点是：SecFloat 当前 hardcoded piecewise coefficient table 在固定 32-bit secure floating-point setting 下精度和 2PC 成本都较好，但可移植性差；一旦更换精度、分段、degree、range reduction 或目标函数，系数表就需要重新生成、量化并验证。Taylor、Chebyshev 和 least-squares 方法更容易自动生成，但在 secure 2PC 中会暴露不同的精度和协议成本问题。

## 当前实验状态

已经完成的对照组和实验组：

```text
Control group:
- SecFloatCurrent
  - 使用 EzPC/SCI 原始 FPMath::sinpi
  - 使用 fp-math-coeffs.h 中的 sin_coeffs_1 / sin_coeffs_2

Experimental groups:
- TaylorDegree3/5/7/9
- ChebyshevDegree3/5/7/9
- PiecewiseLeastSquaresDegree5Segments8/16/32/43
```

每一组都已经有：

```text
1. plaintext metrics
2. SCI local two-party 2PC smoke metrics
```

## 我做了哪些修改

根仓库中新增/维护了课程实验脚本、结果表和报告骨架：

```text
scripts/run_secfloat_control.py
  解析 fp-math-coeffs.h，解码 SCI packed FP 系数，明文模拟 SecFloatCurrent sinpi core。

scripts/run_sinpi_methods.py
  生成 Taylor 3/5/7/9 明文 baseline。

scripts/run_chebyshev_baseline.py
  生成 Chebyshev 3/5/7/9 明文 baseline。

scripts/run_piecewise_least_squares_baseline.py
  生成 PiecewiseLeastSquares degree-5, segments 8/16/32/43 明文 baseline。

docs/report_skeleton.docx
  中文课程报告 Word 骨架，宋体小四、1.5 倍行距。

results/tables/*.csv
results/tables/*.md
  所有明文和 2PC smoke 实验结果表。
```

EzPC fork 中新增了独立 SCI benchmark 文件。注意这些文件都没有改动 `FPMath::sinpi` 原实现，而是作为独立实验 binary 加入：

```text
third_party/EzPC/SCI/tests/test_float_taylor_sinpi.cpp
  Taylor 3/5/7/9 secure 2PC polynomial baseline。

third_party/EzPC/SCI/tests/test_float_chebyshev_sinpi.cpp
  Chebyshev 3/5/7/9 secure 2PC baseline，使用 Clenshaw evaluation。

third_party/EzPC/SCI/tests/test_float_piecewise_ls_sinpi.cpp
  PiecewiseLeastSquares degree-5 secure 2PC baseline，segments = 8/16/32/43。
  当前实现使用线性 secure comparison + if_else 选择 active segment。
```

对应 CMake 目标：

```text
SCI/build/bin/taylor_sinpi-float
SCI/build/bin/chebyshev_sinpi-float
SCI/build/bin/piecewise_ls_sinpi-float
```

EzPC fork 中相关提交：

```text
b939e56 Add standalone Taylor sinpi SCI benchmark
02e34e0 Add standalone Chebyshev sinpi SCI benchmark
f5f04cd Add standalone piecewise least squares sinpi SCI benchmark
```

课程项目根仓库中相关提交：

```text
7d540f1 Add SecFloat sinpi control baseline
47a87ef Add Taylor sinpi baselines
bc37bbe Normalize metrics table names
a4c6600 Add piecewise least squares baseline and report skeleton
2458e98 Add 2PC sinpi smoke metrics
06614a1 Add Chebyshev 2PC sinpi smoke metrics
4e10629 Add piecewise least squares 2PC sinpi smoke metrics
```

## 目录结构

```text
.
├── README.md
├── docs/
│   ├── report_skeleton.docx
│   └── submission_package.md
├── notes/
├── results/
│   ├── figures/
│   └── tables/
│       ├── secfloat_current_metrics.{csv,md}
│       ├── taylor_metrics.{csv,md}
│       ├── chebyshev_metrics.{csv,md}
│       ├── piecewise_least_squares_metrics.{csv,md}
│       ├── secfloat_2pc_sinpi_smoke_metrics.{csv,md}
│       ├── taylor_2pc_sinpi_smoke_metrics.{csv,md}
│       ├── chebyshev_2pc_sinpi_smoke_metrics.{csv,md}
│       └── piecewise_least_squares_2pc_sinpi_smoke_metrics.{csv,md}
├── scripts/
│   ├── run_secfloat_control.py
│   ├── run_sinpi_methods.py
│   ├── run_chebyshev_baseline.py
│   └── run_piecewise_least_squares_baseline.py
└── third_party/
    └── EzPC/        # 本地 EzPC fork/clone，根仓库暂不跟踪
```

## 主要结果摘要

明文精度上：

```text
SecFloatCurrent:
  max_abs_error = 2.7474e-08

Taylor:
  degree 3: 7.5168e-02
  degree 5: 4.5249e-03
  degree 7: 1.5690e-04
  degree 9: 3.5426e-06

Chebyshev:
  degree 3: 2.7349e-03
  degree 5: 1.4135e-05
  degree 7: 3.9069e-08
  degree 9: 6.7114e-11

PiecewiseLeastSquares:
  segments 8:  9.1648e-11
  segments 16: 1.4375e-12
  segments 32: 2.7423e-14
  segments 43: 8.8818e-15
```

2PC smoke 结果上：

```text
SecFloatCurrent:
  ~2303 ms, ~3556 FP ops/s, 641 rounds

TaylorDegree9:
  ~2454 ms, ~3338 FP ops/s, 719 rounds

ChebyshevDegree7:
  ~8832 ms, ~928 FP ops/s, 2489 rounds

PiecewiseLeastSquaresSegments8:
  ~26.1 s, ~314 FP ops/s, 7619 rounds
```

实验结论：

```text
Taylor:
  2PC 成本低，但精度明显差。

Chebyshev:
  明文精度好，degree 7 已接近 SecFloatCurrent；但 Clenshaw 形式在 2PC 中很重。

PiecewiseLeastSquares:
  明文精度极强；但朴素 secure segment selection 成本爆炸。

SecFloatCurrent:
  精度高，2PC 成本相对受控。优势不仅来自分段多项式系数，还来自协议友好的 interval selection / coefficient selection 设计。
```

## 运行明文实验

在根仓库运行：

```bash
python3 scripts/run_secfloat_control.py
python3 scripts/run_sinpi_methods.py
python3 scripts/run_chebyshev_baseline.py
python3 scripts/run_piecewise_least_squares_baseline.py
```

输出位置：

```text
results/tables/*_metrics.csv
results/tables/*_metrics.md
```

## EzPC / SCI 安装步骤

本项目的 2PC smoke test 基于 EzPC 的 SCI / SecFloat 代码。最小构建路线如下：

```bash
sudo apt install -y build-essential cmake make libgmp-dev libmpfr-dev libssl-dev
cd third_party/EzPC/SCI
mkdir -p build
cmake -S . -B build \
  -DCMAKE_INSTALL_PREFIX=./install \
  -DBUILD_TESTS=ON \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build build --target install --parallel
```

重点关注这些位置：

```text
third_party/EzPC/SCI/src/FloatingPoint/fp-math.cpp
third_party/EzPC/SCI/src/FloatingPoint/fp-math-coeffs.h
third_party/EzPC/SCI/src/FloatingPoint/floating-point.cpp
third_party/EzPC/SCI/tests/test_float_math.cpp
third_party/EzPC/SCI/tests/test_float_taylor_sinpi.cpp
third_party/EzPC/SCI/tests/test_float_chebyshev_sinpi.cpp
third_party/EzPC/SCI/tests/test_float_piecewise_ls_sinpi.cpp
```

其中：

```text
fp-math.cpp
  原始 SecFloat FPMath::sinpi / cospi / tanpi 实现。

fp-math-coeffs.h
  SecFloat hardcoded knots 和 coefficients。
  这些 coefficient 是 SCI packed FP 编码，不是普通 int32 float bit pattern。

floating-point.cpp
  GetCoeffs 等 SCI floating-point coefficient selection 逻辑。

test_float_math.cpp
  原始 math-float 测试入口，用于 SecFloatCurrent 2PC 对照组。
```

## 运行 2PC smoke test

示例：原始 SecFloatCurrent `SINPI` 对照组：

```bash
cd third_party/EzPC/SCI/build/bin
./math-float r=1 o=0 p=32001
./math-float r=2 o=0 p=32001
```

示例：Taylor：

```bash
./taylor_sinpi-float r=1 p=32013 d=3
./taylor_sinpi-float r=2 p=32013 d=3
```

示例：Chebyshev：

```bash
./chebyshev_sinpi-float r=1 p=32107 d=7
./chebyshev_sinpi-float r=2 p=32107 d=7
```

示例：PiecewiseLeastSquares：

```bash
./piecewise_ls_sinpi-float r=1 p=32208 s=8
./piecewise_ls_sinpi-float r=2 p=32208 s=8
```

实际结果已经整理在：

```text
results/tables/*_2pc_sinpi_smoke_metrics.{csv,md}
```

## 报告写作主线

报告建议围绕这句话展开：

```text
SecFloat 的专用分段系数表在固定配置下提供了很强的精度和可控的 2PC 成本，但这种优势来自专门化的离线系数生成和协议友好的选择机制；更通用、可自动生成的 Taylor / Chebyshev / least-squares 方法虽然更易移植，却可能在精度或 secure selection 成本上付出明显代价。
```

建议章节：

```text
1. 引言
2. 背景：SecFloat、sinpi、range reduction、piecewise polynomial、SCI
3. 方法：SecFloatCurrent / Taylor / Chebyshev / PiecewiseLeastSquares
4. 数据预处理与实验设置
5. 指标
6. 实验结果
7. 消融实验：degree ablation + segment ablation
8. 讨论：hardcoded coefficient table 的精度、成本和可移植性 tradeoff
9. 相关工作
10. 结论
```

## EzPC Fork 复现注意事项

本地 EzPC 构建包含一个 SEAL submodule 修复，用于让旧版 SEAL 在 GCC 16 下通过编译：

```text
SEAL submodule commit: dba2b899 Include mutex for shared lock guard
EzPC parent commit:    7f66b13 Track reproducible SCI build fixes
```

如果之后希望别人从 Git 直接复现 EzPC 构建，需要先把 SEAL 的 `dba2b899` 推送到一个可访问的 SEAL fork 或 remote，再把指向该 submodule commit 的 EzPC 父仓库 commit 推送到可访问的 EzPC fork。否则，别人只拿到 EzPC 父仓库 commit 时，`git submodule update` 会找不到仍然只存在于本机的 SEAL commit。

当前课程项目根仓库仍然忽略 `third_party/EzPC/`。等 EzPC fork 和 SEAL fork 的远端都准备好后，再决定是否把 EzPC 作为 submodule 纳入根仓库。
