# SecFloat 论文引用笔记

Zotero 条目：

```text
Title: SecFloat: Accurate Floating-Point meets Secure 2-Party Computation
Authors: Deevashwer Rathee, Anwesh Bhattacharya, Rahul Sharma, Divya Gupta, Nishanth Chandran, Aseem Rastogi
Venue: IEEE Symposium on Security and Privacy, 2022
Zotero item key: ECWCLCSZ
BibTeX key: rathee_secfloat_2022
PDF attachment key: Z2CSRSH2
```

BibTeX 已导出到：

```text
docs/references.bib
```

## 可用于报告的核心引用点

1. SecFloat 的问题定位

SecFloat 认为，普通精确数学库中的实现虽然适合 CPU，但并不适合 2PC；已有安全计算库中的浮点功能要么缺失，要么精度不足。因此 SecFloat 的目标是在 32-bit 单精度浮点上提供准确且 crypto-friendly 的 2PC 浮点运算和初等函数。

报告中可写：

```text
SecFloat 将问题定位为精确浮点数学库与 secure 2PC 代价模型之间的矛盾：标准 libm/MKL 风格实现依赖对 CPU 便宜但对 2PC 昂贵的操作，而已有 2PC 浮点实现又往往精度不足 [rathee_secfloat_2022]。
```

2. 标准 math function 的三阶段结构

SecFloat 明确指出标准数学函数通常遵循三步：

```text
range reduction
polynomial approximation
output compensation
```

报告中可写：

```text
本文实验保留 SecFloat 对初等函数的核心分解思想，即先将输入缩减到小区间，再在缩减区间上比较多项式或分段多项式近似方法，最后从精度与 2PC 成本两个角度评估近似策略 [rathee_secfloat_2022]。
```

3. SecFloat 的 spline / piecewise polynomial 设计

SecFloat 的数学函数使用 splines，即分段多项式。论文将 spline 定义为 knots 加上每个区间的一组多项式系数。主要任务不是只做多项式求值，还包括在 secret 输入下选择正确区间和系数。

报告中可写：

```text
SecFloat 的初等函数近似并不是单个全局 Taylor 多项式，而是使用由 knots 和局部多项式组成的 spline；在安全计算场景下，active interval 和 coefficient selection 本身就是核心成本来源 [rathee_secfloat_2022]。
```

4. 为什么 SecFloat 的分段选择更适合 2PC

论文中特别强调，SecFloat 设置 knots，使 active interval 可以只通过输入的少量 exponent/mantissa bits 确定。随后使用专门的 crypto-friendly coefficient selection 功能；该功能相对于 baseline 对 SecFloat 中出现的 splines 最多降低 3.9x 通信。

报告中可写：

```text
这解释了本文实验中 PiecewiseLeastSquares 的现象：明文上自动生成的分段最小二乘系数精度极高，但如果用线性 secure comparison 和 if_else 扫描所有区间，2PC 成本会随 segments 爆炸。SecFloat 的优势不仅来自分段系数，也来自协议友好的 interval/coefficient selection 设计 [rathee_secfloat_2022]。
```

5. sinpi 的具体结构

SecFloat 对 `sinpi` 先用奇偶性和周期性做 range reduction，将 `|alpha| in [2^-14, 2^23)` 的输入缩减到 `delta in [0, 0.5]`。对很小输入，使用 `pi * alpha`；其余输入使用 degree-5 spline，形式是：

```text
theta_1 * delta + theta_3 * delta^3 + theta_5 * delta^5
```

它分成两个 reduced-domain case：

```text
delta in [2^-14, 1/32): 9-piece spline F1
delta in [1/32, 0.5]: 34-piece spline F2
```

报告中可写：

```text
本文选择 `[0, 0.5]` 作为主要实验区间，是因为它对应 SecFloat `sinpi` 的 range-reduced core；SecFloat 在该区间上进一步使用 degree-5 分段多项式，并将 `[2^-14,1/32)` 与 `[1/32,0.5]` 分别交给 9-piece 和 34-piece spline 处理 [rathee_secfloat_2022]。
```

6. 精度验证方式

SecFloat 使用 MPFR 高精度计算建模真实结果，并对所有 32-bit float 输入做 exhaustive testing，要求数学函数的 ULP error bound 小于 1。

报告中可写：

```text
SecFloat 的正式精度保证依赖 MPFR 高精度参考和全输入穷举验证；相比之下，本文实验使用 dense sampling 和 double-precision reference，因此应被表述为课程实验级的近似比较，而不是完整正确舍入证明 [rathee_secfloat_2022]。
```

7. 和本文结果的对应关系

本文实验可以这样归纳：

```text
Taylor:
  可自动生成，2PC 成本低，但精度明显差。

Chebyshev:
  全局误差控制较好，但 Clenshaw evaluation 在 SCI 2PC 中成本高。

PiecewiseLeastSquares:
  自动生成分段系数后明文精度极强，但朴素 secure segment selection 成本远高于 SecFloatCurrent。

SecFloatCurrent:
  使用 hardcoded piecewise coefficient table 和协议友好的 selection 机制，在精度和 2PC 成本之间取得较好平衡。
```

## 从 SecFloat 参考文献中适合纳入报告的条目

这些条目可以扩展到最终至少 20 篇参考文献：

```text
[3] IEEE 754-2019 floating-point standard
[25] Cody and Waite, Software Manual for the Elementary Functions
[32] MPFR multiple-precision binary floating-point library
[33] Goldberg, What Every Computer Scientist Should Know About Floating-Point Arithmetic
[27] ABY-F / automated synthesis of optimized circuits for secure computation
[28] ABY mixed-protocol secure two-party computation
[2] EMP-toolkit
[9] MP-SPDZ
[10], [11] secure computation on floating-point numbers
[13], [39] CBMC-GC / ANSI C to secure two-party computation
[37] Berkeley SoftFloat
[63] SIRNN / mixed-bitwidth building blocks used by SecFloat
[29] lookup tables in secure computation
[35], [36] formal verification of floating-point elementary functions
```

## 引用格式建议

正文首次引用：

```text
Rathee et al. 提出的 SecFloat 是本文的主要对照系统，其目标是在 secure 2PC 中提供准确且 crypto-friendly 的 32-bit floating-point primitive operations 和 math functions [rathee_secfloat_2022]。
```

BibTeX 引用键：

```text
\cite{rathee_secfloat_2022}
```

Markdown / Pandoc 引用：

```text
[@rathee_secfloat_2022]
```
