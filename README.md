# SecFloat 中 `sin` 近似方法的课程实验

这个目录用于课程报告：

```text
面向安全浮点计算的初等函数近似方法比较：以 SecFloat 中的 sinpi 计算为例
```

当前阶段先把项目根目录整理成一个干净的课程实验仓库。`notes/`、`results/`、`scripts/` 保留目录结构，后续再逐步放入实验设计、实验脚本和结果表格。`docs/` 用于保存课程提交相关文档。

## 目录结构

```text
.
├── README.md
├── docs/
├── notes/
├── results/
│   ├── figures/
│   └── tables/
├── scripts/
└── third_party/
    └── EzPC/        # 本地 EzPC fork/clone，根仓库暂不跟踪
```

## EzPC / SCI 安装步骤

本项目后续会基于 EzPC 的 SCI / SecFloat 代码研究 `sinpi` 的分段多项式与系数表实现。最小构建路线如下：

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

构建完成后，重点关注这些位置：

```text
third_party/EzPC/SCI/src/FloatingPoint/fp-math.cpp
third_party/EzPC/SCI/src/FloatingPoint/fp-math-coeffs.h
third_party/EzPC/SCI/src/FloatingPoint/floating-point.cpp
third_party/EzPC/SCI/tests/test_float_math.cpp
```

其中 `fp-math.cpp` 包含 `sinpi` / `cospi` / `tanpi` 的核心逻辑，`fp-math-coeffs.h` 保存 knots 和 coefficients，`GetCoeffs` 相关逻辑在 `floating-point.cpp`。

## EzPC Fork 复现注意事项

本地 EzPC 构建目前包含一个 SEAL submodule 修复，用于让旧版 SEAL 在 GCC 16 下通过编译：

```text
SEAL submodule commit: dba2b899 Include mutex for shared lock guard
EzPC parent commit:    7f66b13 Track reproducible SCI build fixes
```

如果之后希望别人从 Git 直接复现 EzPC 构建，需要先把 SEAL 的 `dba2b899` 推送到一个可访问的 SEAL fork 或 remote，再把指向该 submodule commit 的 EzPC 父仓库 commit 推送到可访问的 EzPC fork。否则，别人只拿到 EzPC 父仓库 commit 时，`git submodule update` 会找不到仍然只存在于本机的 SEAL commit。

因此，当前课程项目根仓库先忽略 `third_party/EzPC/`。等 EzPC fork 和 SEAL fork 的远端都准备好后，再决定是否把 EzPC 作为 submodule 纳入根仓库。
