<span data-align="center"> **面向安全浮点计算的初等函数近似方法比较**\
**——以 SecFloat 中的 sinpi 计算为例** </span>

## 摘要

安全浮点计算需要在保护输入和中间值隐私的同时执行浮点算术与初等函数。普通数学库中的三角函数实现依赖分支、查表和高精度中间表示，而这些操作在两方安全计算中会转化为通信、轮数和选择协议成本。本文以
SecFloat 中的 `sinpi(x)` 为对象，在 range-reduced domain `[0,0.5]`
上比较 SecFloatCurrent、Taylor、Chebyshev 和 Piecewise Least
Squares。实验同时报告最大绝对误差、明文 CPU 运行时间和 SCI 2PC smoke
benchmark。结果显示，明文精度最高的方法并不一定适合直接进入安全协议：Piecewise
Least Squares 在 43 segments 下达到最低明文误差，但朴素 secure segment
selection 带来最高 2PC 成本；Chebyshev 明文误差显著优于 Taylor，但
Clenshaw 递推在 2PC 中更重；SecFloatCurrent 的优势来自分段系数表、range
reduction 和协议友好的 active interval selection
的联合设计。本文认为，安全浮点初等函数近似应同时考虑 worst-case
error、明文运行时间、系数表规模和安全选择成本。

关键词：安全浮点计算；SecFloat；sinpi；多项式近似；两方安全计算

## 1 引言

安全多方计算和两方安全计算已经能支持通用布尔电路、算术电路和混合协议，例如
ABY、MP-SPDZ、CrypTFlow
等系统<sup>\[9\]\[19\]\[21\]\[29\]</sup>。但浮点数比定点数更难安全执行：IEEE
754
语义包含规格化、舍入、异常值、比较和非线性函数<sup>\[3\]\[13\]</sup>；普通
CPU 上便宜的查表、MUX、比较和浮点乘法，在 2PC
中都可能变成通信和轮数开销。

初等函数是安全浮点计算中的典型难点。MPFR 和正确舍入数学库强调高精度与
worst-case
可靠性<sup>\[12\]\[22\]</sup>，经典数学库通常采用“区间规约、局部近似、输出补偿“的结构<sup>\[8\]</sup>。SecFloat
将这一结构重新设计为适合 32-bit secure 2PC floating-point
的实现，并报告了比既有安全浮点实现更好的精度和效率<sup>\[28\]</sup>。本文聚焦
SecFloat 的 `sinpi(x)=sin(pi*x)`，因为它同时包含 range
reduction、分段系数选择和多项式求值，是研究系数表可迁移性的合适切口。

本文比较当前 SecFloatCurrent 系数实现、Taylor 多项式、Chebyshev 多项式和
Piecewise Least Squares 分段多项式。核心问题是：若替换或重新生成
SecFloat 风格的 `sinpi`
系数表，哪些方法能在相近安全计算成本下获得更低误差，哪些方法虽然明文精度较好却会引入过大的
selection cost？

这个问题的实际背景是，安全浮点库中的初等函数往往不是一次性写完即可长期复用的组件。若应用从
32-bit float 迁移到更高精度，或从 `sinpi`
扩展到其他周期函数，原有系数表、区间划分和位级选择逻辑都可能失效。普通数值计算中，重新拟合一个多项式通常只是离线脚本问题；但在
2PC
中，系数布局还会决定后续是否需要大量秘密比较、是否可以用少量索引位完成选择，以及每次函数调用会引入多少通信。因此，本文把“系数如何生成”与“系数如何在密态下被选中”放在同一条实验主线中考察。

本文的贡献可以概括为三点。首先，本文把 SecFloat 的 `sinpi` reduced core
提取为可复现实验对象，并给出与原始 SCI secure `SINPI`
路径对应的对照组。其次，本文实现 Taylor、Chebyshev 和 Piecewise Least
Squares 三类替代近似，并分别给出明文误差与独立 SCI 2PC smoke
benchmark。最后，本文用统一表格和图形比较 worst-case error、plaintext
runtime、rounds、communication 和 proxy
cost，说明为什么只看明文误差会高估某些自动分段方法的可用性。

## 2 背景与相关工作

### 2.1 SecFloat 与安全浮点计算

早期隐私保护机器学习系统常把浮点模型转为定点模型运行，例如
SecureML、MiniONN、Delphi、CrypTFlow 和
CrypTFlow2<sup>\[23\]\[25\]\[26\]\[29\]</sup>。该路线适合量化后仍稳定的模型，但在动态范围较大或包含指数、除法、三角函数和概率归一化时，手工选择缩放因子会带来溢出、下溢和精度损失。

已有工作也研究过 MPC 或同态加密下的浮点数，包括安全浮点协议、Shamir
分享下浮点运算、混合定点/浮点模型和加密浮点计算<sup>\[4\]\[5\]\[6\]\[7\]\[11\]\[18\]\[20\]\[24\]\[27\]</sup>。SecFloat
的特点是把 32-bit 浮点基础操作和数学函数作为统一 2PC
库设计，而不是只实现少量算子<sup>\[28\]</sup>。本文不重写完整库，而是以
`sinpi` 的 reduced-domain polynomial core
为对象，研究专用系数表与自动系数生成方法之间的取舍。

### 2.2 sinpi 函数与区间规约

`sinpi(x)=sin(πx)`
将周期信息放进函数定义中，便于围绕整数部分、小数部分和符号位设计 range
reduction。SecFloat 因此提供 `sinpi`、`cospi` 和 `tanpi`
接口，而不是直接复用普通 `sin/cos/tan`<sup>\[28\]</sup>。对于
`sinpi`，SecFloat 主要利用：

``` math
\mathrm{\text{sinpi}}( - x) = - \mathrm{\text{sinpi}}(x)
```

``` math
\mathrm{\text{sinpi}}(x + 2k) = \mathrm{\text{sinpi}}(x)
```

``` math
\mathrm{\text{sinpi}}(1 - x) = \mathrm{\text{sinpi}}(x)
```

边界处理后，输入先取 `β=|α|`，并分解为：

``` math
\beta = 2K + a + n,\quad K \in {\mathbb{N}},\quad a \in \left\{ 0,1 \right\},\quad n \in \lbrack 0,1)
```

随后映射到 reduced domain：

``` math
\delta = n,\quad n < 0.5
```

``` math
\delta = 1 - n,\quad n \geq 0.5
```

因此 `δ∈[0,0.5]`。SecFloat 对 `δ<2^-14` 使用 `π·δ`；对其余输入使用
degree-5 奇次分段多项式：

``` math
P(\delta) = \theta_{1}\delta + \theta_{3}\delta^{3} + \theta_{5}\delta^{5}
```

系数选择上，SecFloat 将 reduced domain 分为 `[2^-14,1/32)` 的 9-piece
spline F1 和 `[1/32,0.5]` 的 34-piece spline
F2<sup>\[28\]</sup>。本文实验沿用
`[0,0.5]`，以隔离多项式系数和分段选择本身。

选择这个 reduced domain
还有一个实验上的好处：所有方法面对同一个单调、平滑、端点已知的小区间，Taylor
的展开点偏置、Chebyshev 的全区间误差均衡、Piecewise LS
的局部拟合能力，以及 SecFloatCurrent
的非均匀分段策略都能在同一坐标系下比较。若直接在完整实数输入上比较，range
reduction 的差异会掩盖系数本身的效果；若只比较非常小的区间，Taylor
又会得到过于有利的设置。因此 `[0,0.5]` 是一个既贴近 SecFloat
代码路径、又能暴露端点误差和分段选择成本的折中。

### 2.3 多项式近似与系数表

在 reduced domain 上，初等函数通常用多项式近似<sup>\[8\]</sup>：

``` math
P_{d(t)} = c_{0} + c_{1}t + c_{2}t^{2} + \ldots + c_{d}t^{d}
```

Taylor 从展开点导数出发，生成简单但端点误差较大；Chebyshev
更关注整个区间误差；Remez/minimax
直接面向最大误差目标<sup>\[15\]\[16\]\[22\]</sup>；SecFloat
则更接近分段多项式/样条路线。实际求值通常采用 Horner 形式：

``` math
P_{d(t)} = c_{0} + t\left( c_{1} + t\left( c_{2} + \ldots + tc_{d} \right) \right)
```

分段方法还需要根据输入选择 active
segment。明文程序中这是数组索引；secret input 的 2PC 中则需要比较、MUX
或 oblivious lookup。已有工作指出 lookup/selection
本身可能成为通信瓶颈<sup>\[10\]</sup>。因此，本文把
degree、segments、coefficient table size 和 selection proxy
都作为指标，而不只比较明文误差。

从数值分析角度看，Taylor、Chebyshev 和 least-squares
都是在给定函数空间中选择系数；从安全计算角度看，它们还隐含了不同的电路形状。Taylor
的优势是形式固定、常数少、Horner 求值直接，适合作为低成本基线。Chebyshev
的优势是全区间误差更均衡，但若直接使用 Clenshaw recurrence，会引入比
Horner 更多的中间状态更新。Piecewise LS
的优势是每段局部误差很小，但每增加一个 segment
都会增加一组系数和一次潜在的秘密选择。本文的实验设计正是围绕这些不同电路形状展开，而不是只比较多项式名字。

## 3 方法设计

### 3.1 SecFloatCurrent 对照组

SecFloatCurrent 表示 EzPC/SCI 中当前 `FPMath::sinpi`
路径。其核心代码位于 `src/FloatingPoint/fp-math.cpp`，系数来自
`fp-math-coeffs.h` 中的 `sin_coeffs_1`、`sin_coeffs_2` 和 knot
tables。本文用 `scripts/run_secfloat_control.py` 解析这些 packed FP
constants，在 `[0,0.5]` 上明文复现 SecFloat reduced-domain
core，并记录原始 secure `SINPI` smoke benchmark 作为 2PC 对照。

选择 SecFloatCurrent 作为对照组有两个目的。第一，它给出当前 EzPC/SCI
代码中真实使用的系数表精度，而不是重新拟合出来的理想 double
baseline。第二，它提供 2PC 执行时间、rounds 和通信量的校准点，使后续
Taylor、Chebyshev 和 Piecewise LS 不只是在普通 CPU
上比较误差，也能和安全协议成本发生对应。

需要区分的是，本文的 SecFloatCurrent 明文复现并不等同于重新实现完整 IEEE
754 `sinpi`。它只模拟 range reduction 之后的 polynomial core，并把
packed FP constants
解码为普通浮点值。这种复现适合作为系数表精度的观察窗口；真正的协议成本仍以
SCI 中原始 `math-float` 的 secure `SINPI` smoke benchmark
为准。因此，报告中的 SecFloatCurrent
同时扮演两个角色：在明文表中它是当前 hardcoded coefficients
的数值校准点，在 2PC 表中它是原始安全路径的工程对照点。

### 3.2 Taylor 多项式近似

Taylor baseline 使用 `sin(πx)` 在 0 附近的奇次展开，degree 取
3、5、7、9。它没有分段和查表，coefficient table 很小，主要成本来自
Horner 乘加。明文实验由 `scripts/run_sinpi_methods.py` 生成；2PC
实验使用独立文件
`third_party/EzPC/SCI/tests/test_float_taylor_sinpi.cpp`，没有修改原始
`FPMath::sinpi`。

Taylor 的预期作用不是战胜
SecFloatCurrent，而是给出“最容易移植”的下界方法。只要目标函数和展开点确定，系数可以直接由解析式写出，不依赖离线优化器，也不需要复杂
knot table。缺点同样清楚：在 `[0,0.5]` 的右端，函数已经接近 `1`，而
Taylor 在 0 附近的局部性质无法保证整个区间的 worst-case
error。若安全协议极端重视低轮数，Taylor 可能仍有参考价值；若目标是接近
SecFloat 的精度，它通常只能作为 baseline。

### 3.3 Chebyshev 多项式近似

Chebyshev baseline 将 `[0,0.5]` 映射到 `[-1,1]`，在 Chebyshev basis
上拟合 degree 3、5、7、9。系数由 `scripts/run_chebyshev_baseline.py` 在
Chebyshev-Lobatto nodes 上生成，2PC 版本位于
`test_float_chebyshev_sinpi.cpp`。该实现使用 Clenshaw
recurrence，因此明文误差较强，但 2PC 中状态更新和乘加更多。

Chebyshev 方法代表一种更自动化的全局系数生成方式。与 Taylor
相比，它不把展开点附近的精度放在首位，而是让误差在整个区间上更均衡分布，因此更接近
worst-case error 的优化目标。本文保留 Chebyshev basis 与 Clenshaw
recurrence，是为了观察“数值上自然的表示”直接进入 SCI 后的成本；未来若把
Chebyshev 系数转换为 power basis 再用 Horner 求值，可能会得到不同的 2PC
成本曲线。

### 3.4 Piecewise Least Squares 分段最小二乘近似

Piecewise Least Squares 将 `[0,0.5]` 均匀划分为 8、16、32、43 个
segments，每段拟合 local degree-5 多项式。每个 segment 内使用局部变量
`u∈[-1,1]` 做尺度归一化。明文脚本为
`scripts/run_piecewise_least_squares_baseline.py`；2PC 版本为
`test_float_piecewise_ls_sinpi.cpp`。当前 2PC selection 使用线性 secure
comparisons 和
`if_else`，因此它是一个清晰但朴素的成本上界。这个实现没有复用 SecFloat
针对 exponent/mantissa bits 的 selection
设计，因而可以突出分段拟合在安全执行中的主要风险：明文中一次数组索引，在
secret input 下会变成一组比较和条件选择。

Piecewise LS 之所以保留 43 segments，是因为它和 SecFloat
的总分段数量相近，便于观察“自动生成的均匀分段系数”与“手工设计的 SecFloat
分段表”之间的差异。它不是 SecFloat
的替代实现，而是一个压力测试：如果只追求明文 reduced-core
精度，均匀分段最小二乘很容易得到极小误差；如果把同样结构放进
2PC，并用最直接的线性扫描选择 active segment，成本会随 segments
近似线性增长。这个对比能说明 SecFloat
的难点并不只在系数数值本身，也在于如何让系数选择适配 secret input。

## 4 数据预处理与实验设置

本文的输入预处理是数值任务中的 domain reduction：把完整 `sinpi(x)`
问题规约为 `[0,0.5]` 上的 reduced core。明文实验在该区间生成 100001
个均匀采样点并保留端点。Taylor/Chebyshev 测试 degree
3、5、7、9；Piecewise Least Squares 固定 local degree 5，segments 取
8、16、32、43。参考值使用 double precision `sin(pi*x)`，误差解释以
`max_abs_error` 和 p99 tail metrics 为主。

实验分为两类。明文脚本生成 `results/tables/*_metrics.{csv,md}`；SCI 2PC
smoke benchmark 调用原始 `math-float` 和新增独立 test binaries，生成
`results/tables/*_2pc_sinpi_smoke_metrics.{csv,md}`。明文实验用于观察系数来源本身的数值误差，2PC
smoke benchmark 用于观察同一类 polynomial core 放入 SCI
后的成本变化。二者口径不同，因此本文在结果表中分开报告，不把明文 runtime
当成 secure runtime。

在采样上，均匀网格能够稳定覆盖端点和 segment 边界附近的输入。端点对
`sinpi` 尤其重要：`0` 附近涉及线性近似和相对误差分母问题，`0.5`
附近则对应函数峰值和 Taylor 端点误差。Piecewise LS
的每段局部变量被归一化到 `[-1,1]`，避免不同 segment
宽度带来的系数尺度差异。所有方法使用相同采样点和相同参考值计算误差，使差异主要来自
coefficient source、degree 和 segment layout，而不是输入分布。

SCI 2PC smoke benchmark
的输入规模较小，目标是比较协议路径形状，而不是模拟完整应用吞吐量。本文保留
`max_abs_error`、rounds、`total_time_ms` 和 ALICE communication bits per
operation，是因为它们分别反映近似精度、协议交互深度、端到端本地运行时间和通信体积。对于
WAN 环境，rounds 往往比本地 runtime
更敏感；对于带宽受限环境，communication bits 更接近瓶颈。因此，2PC
表格不只报告时间，也保留精度、rounds 和 communication。

## 5 评价指标

### 5.1 主指标

本文使用三类主指标，如表 5-1 所示。

<figure>
<div data-align="center">
<table>
<thead>
<tr>
<th><p>metric group</p></th>
<th><p>reported fields</p></th>
<th><p>interpretation</p></th>
</tr>
</thead>
<tbody>
<tr>
<td><p>accuracy</p></td>
<td><p><code>max_abs_error</code></p></td>
<td><p>衡量 worst-case approximation
error，是本文最主要的精度指标。</p></td>
</tr>
<tr>
<td><p>plaintext runtime</p></td>
<td><p><code>runtime_seconds_mean</code></p></td>
<td><p>衡量普通 CPU 上的工程运行时间，但不代表 2PC 成本。</p></td>
</tr>
<tr>
<td><p>secure runtime</p></td>
<td><p>2PC <code>total_time_ms</code>, <code>rounds</code>,
<code>comm_bits_per_operation</code></p></td>
<td><p>衡量 SCI smoke benchmark
中的密态执行时间、交互轮数和通信量。</p></td>
</tr>
</tbody>
</table>
</div>
</figure>

密态 runtime 是本文第三个主指标，直接来自 SCI 2PC smoke benchmark 的
`total_time_ms`、`rounds`
和通信量。`multiplication_count_proxy`、`coefficient_table_size` 和
`selection_index_bits` 不作为主指标，只用于解释为什么某些方法在 2PC
中更慢。对于固定 degree 的全局多项式，乘法次数随 degree 增加；对于固定
local degree 的分段方法，乘法次数不一定增加，但 coefficient table 和
selection cost 会增加。SecFloat
的关键设计正是在这两个方向之间取平衡：通过分段降低局部多项式误差，同时让
active interval 可以由少量 exponent/mantissa bits
推出，避免朴素线性扫描。

### 5.2 辅指标

辅指标用于解释 worst-case error 是否由少数边界点造成，如表 5-2
所示。相对误差统一使用 `max(|reference|, eps)` 避免零点附近分母过小。

<figure>
<div data-align="center">
<table>
<thead>
<tr>
<th><p>metric</p></th>
<th><p>role in analysis</p></th>
</tr>
</thead>
<tbody>
<tr>
<td><p><code>mean_abs_error</code></p></td>
<td><p>观察整体平均误差，避免只根据单个 worst-case
点判断方法优劣。</p></td>
</tr>
<tr>
<td><p><code>p95_abs_error</code></p></td>
<td><p>观察大多数输入上的 tail behavior。</p></td>
</tr>
<tr>
<td><p><code>p99_abs_error</code></p></td>
<td><p>判断 worst-case error 是否只是极少数边界点造成。</p></td>
</tr>
<tr>
<td><p><code>max_relative_error_with_eps</code></p></td>
<td><p>在带 epsilon 分母的口径下观察相对误差上界。</p></td>
</tr>
<tr>
<td><p><code>mean_relative_error_with_eps</code></p></td>
<td><p>观察相对误差的平均水平，辅助解释零点附近误差。</p></td>
</tr>
</tbody>
</table>
</div>
</figure>

## 6 实验结果

### 6.1 总体结果比较

表 6-1 给出明文 reduced-domain 总体比较。Taylor 和 Chebyshev 选取 degree
9；Piecewise LS 同时列出 segments 8 和 43。

<figure>
<div data-align="center">
<table>
<thead>
<tr>
<th><p>method</p></th>
<th><p>config</p></th>
<th style="text-align: right;"><p>max_abs_error</p></th>
<th style="text-align: right;"><p>runtime_s</p></th>
<th><p>proxy summary</p></th>
</tr>
</thead>
<tbody>
<tr>
<td><p>SecFloat plain</p></td>
<td><p>deg5, seg43</p></td>
<td style="text-align: right;"><p>2.747e-08</p></td>
<td style="text-align: right;"><p>8.788e-02</p></td>
<td><p>coeffs=129, bits=6</p></td>
</tr>
<tr>
<td><p>Taylor</p></td>
<td><p>deg9, seg1</p></td>
<td style="text-align: right;"><p>3.543e-06</p></td>
<td style="text-align: right;"><p>6.260e-02</p></td>
<td><p>coeffs=5, bits=0</p></td>
</tr>
<tr>
<td><p>Chebyshev</p></td>
<td><p>deg9, seg1</p></td>
<td style="text-align: right;"><p>6.711e-11</p></td>
<td style="text-align: right;"><p>6.098e-02</p></td>
<td><p>coeffs=10, bits=0</p></td>
</tr>
<tr>
<td><p>Piecewise LS</p></td>
<td><p>deg5, seg8</p></td>
<td style="text-align: right;"><p>9.165e-11</p></td>
<td style="text-align: right;"><p>4.789e-02</p></td>
<td><p>coeffs=48, bits=3</p></td>
</tr>
<tr>
<td><p>Piecewise LS</p></td>
<td><p>deg5, seg43</p></td>
<td style="text-align: right;"><p>8.882e-15</p></td>
<td style="text-align: right;"><p>4.791e-02</p></td>
<td><p>coeffs=258, bits=6</p></td>
</tr>
</tbody>
</table>
</div>
</figure>

明文精度排序为 Piecewise LS 最强，Chebyshev 次之，Taylor
最弱。SecFloatCurrent 的明文复现误差为 `2.75e-08`，不是 double plaintext
baseline 中的最优点，但它面向 32-bit secure floating-point 和 SCI packed
FP representation 设计。

表 6-2 给出代表性 SCI 2PC smoke benchmark，同时列出对应 reduced-core
精度。

<figure>
<div data-align="center">
<table>
<thead>
<tr>
<th><p>method</p></th>
<th><p>config</p></th>
<th style="text-align: right;"><p>max_abs_error</p></th>
<th style="text-align: right;"><p>total_time_ms</p></th>
<th style="text-align: right;"><p>rounds</p></th>
<th style="text-align: right;"><p>ALICE comm bits/op</p></th>
</tr>
</thead>
<tbody>
<tr>
<td><p>SecFloatCurrent</p></td>
<td><p>original SINPI</p></td>
<td style="text-align: right;"><p>2.747e-08</p></td>
<td style="text-align: right;"><p>2303.122</p></td>
<td style="text-align: right;"><p>641</p></td>
<td style="text-align: right;"><p>99684</p></td>
</tr>
<tr>
<td><p>Taylor</p></td>
<td><p>deg9 core</p></td>
<td style="text-align: right;"><p>3.543e-06</p></td>
<td style="text-align: right;"><p>2454.559</p></td>
<td style="text-align: right;"><p>719</p></td>
<td style="text-align: right;"><p>101976</p></td>
</tr>
<tr>
<td><p>Chebyshev</p></td>
<td><p>deg9 core</p></td>
<td style="text-align: right;"><p>6.711e-11</p></td>
<td style="text-align: right;"><p>11090.208</p></td>
<td style="text-align: right;"><p>3089</p></td>
<td style="text-align: right;"><p>469534</p></td>
</tr>
<tr>
<td><p>Piecewise LS</p></td>
<td><p>deg5, seg8 core</p></td>
<td style="text-align: right;"><p>9.165e-11</p></td>
<td style="text-align: right;"><p>26107.454</p></td>
<td style="text-align: right;"><p>7619</p></td>
<td style="text-align: right;"><p>1096322</p></td>
</tr>
<tr>
<td><p>Piecewise LS</p></td>
<td><p>deg5, seg43 core</p></td>
<td style="text-align: right;"><p>8.882e-15</p></td>
<td style="text-align: right;"><p>144553.267</p></td>
<td style="text-align: right;"><p>41079</p></td>
<td style="text-align: right;"><p>5894682</p></td>
</tr>
</tbody>
</table>
</div>
</figure>

2PC 排序与明文精度不同。Taylor 成本接近 SecFloatCurrent
但误差不足；Chebyshev 精度强但 Clenshaw 递推较重；Piecewise LS
明文精度最好，但朴素 segment selection 使 rounds 和 communication
快速上升。这个结果说明，secure floating-point math
的核心并不是单独寻找最低误差的多项式，而是在误差、degree、table size 和
active interval selection 之间找到协议友好的组合。

### 6.2 Error-runtime tradeoff

图 6-1 展示 plaintext reduced-core runtime 与 `max_abs_error`
的关系。Piecewise LS 在明文图中几乎支配其他方法，但这只反映普通 CPU
上查表和索引很便宜，不能直接说明安全协议中的优劣。

<figure>
<p><img src="docs/figures/error_runtime_tradeoff.png"
style="width:88.0%"
alt="图 6-1 Plaintext error-runtime tradeoff on reduced-domain sinpi" /></p>
<figcaption><p>图 6-1 Plaintext error-runtime tradeoff on reduced-domain
sinpi</p></figcaption>
</figure>

Chebyshev 在相近 runtime 下明显优于 Taylor；Piecewise LS 在增加 segments
后误差继续下降，而明文 runtime 变化不大。SecFloat plain 仅作为当前
hardcoded table
的明文校准点。需要注意的是，这张图不能单独作为最终结论。对于普通
CPU，segment index 和 table lookup 只是轻量操作；对于 2PC，选择哪个
segment 本身必须保密，因而会引入额外比较、MUX 或 oblivious lookup。

### 6.3 Error-secure execution cost tradeoff

图 6-2 使用 SCI 2PC `total_time_ms` 作为横轴。SecFloat 点来自原始 secure
`SINPI` path；Taylor、Chebyshev 和 Piecewise LS 来自独立 reduced-core
SCI tests。

<figure>
<p><img src="docs/figures/error_2pc_time_tradeoff.png"
style="width:88.0%"
alt="图 6-2 Error vs measured SCI 2PC time on reduced-domain sinpi" /></p>
<figcaption><p>图 6-2 Error vs measured SCI 2PC time on reduced-domain
sinpi</p></figcaption>
</figure>

结果显示，ChebyshevDegree9 达到 `6.71e-11` 的误差，但耗时约 11090
ms；Piecewise LS segments 43 误差最低，但耗时约 144553
ms。SecFloatCurrent 的明文误差不是最低，却以约 2303 ms 和 641 rounds
完成原始 secure `SINPI` smoke test，说明其价值在于 range
reduction、coefficient table、selection 和 polynomial evaluation
的共同设计。

因此，图 6-1 和图 6-2 应联合阅读。图 6-1 回答“如果只把 reduced core
当成普通数值程序，哪种系数来源更快更准”；图 6-2
回答“如果把相近计算结构放入 SCI
2PC，哪些成本会被放大”。二者之间的差距正是安全浮点近似的研究价值：一个
plaintext Pareto frontier 上很好的点，可能因为 secret selection 或
recurrence 结构而在 secure execution frontier
上移动到很差的位置。本文后续消融实验也围绕这个差距展开。

## 7 消融实验

### 7.1 Degree ablation

图 7-1 比较 Taylor 和 Chebyshev 在 degree 3、5、7、9 下的误差和 2PC
时间。

<figure>
<p><img src="docs/figures/degree_ablation.png" style="width:88.0%"
alt="图 7-1 Degree ablation on Taylor and Chebyshev sinpi cores" /></p>
<figcaption><p>图 7-1 Degree ablation on Taylor and Chebyshev sinpi
cores</p></figcaption>
</figure>

Taylor 随 degree 增加误差下降，但 degree 9 仍为
`3.54e-06`。ChebyshevDegree9 达到 `6.71e-11`，但 2PC time 约 11090
ms。该消融说明 degree
不是单纯越大越好：它降低误差，也增加协议乘加和轮数。

从报告主问题看，degree ablation
的作用是分离“系数生成方法”和“多项式阶数”两个因素。如果只比较 Taylor
degree 3 和 Chebyshev degree 9，结论会混合方法差异与阶数差异；在
3、5、7、9 上同时观察两条曲线后，可以看到 Chebyshev
的优势并非只来自使用更高 degree，而是来自更适合区间误差控制的 basis
和节点选择。相反，Taylor 即使增加到 degree 9，端点误差仍明显高于
Chebyshev，这说明局部展开与 reduced-domain
全区间目标之间存在结构性不匹配。

### 7.2 Segment ablation

图 7-2 展示 Piecewise LS 在 8、16、32、43 segments 下的消融。

<figure>
<p><img src="docs/figures/segment_ablation.png" style="width:88.0%"
alt="图 7-2 Segment ablation on Piecewise Least Squares sinpi core" /></p>
<figcaption><p>图 7-2 Segment ablation on Piecewise Least Squares sinpi
core</p></figcaption>
</figure>

Segments 增加显著降低误差：8 segments 已达 `9.16e-11`，43 segments 达
`8.88e-15`。但 2PC time 从约 26107 ms 增至 144553 ms。原因不是 local
degree 增加，而是线性 secure comparisons 和 `if_else` 选择 active
segment 的成本随 segments 增长。

Segment ablation
则分离“局部多项式精度”和“区间选择成本”。在明文中，segments 从 8 增加到
43 后，误差进入接近 double precision 噪声的范围，而 runtime
几乎没有同幅度增加；在 2PC
中，同样的增加会扩大比较次数、条件选择次数和通信量。这个现象解释了为什么
SecFloat 没有简单采用任意均匀分段表，而是围绕浮点表示的
exponent/mantissa bits 设计 knots 和 coefficient
selection。分段本身是有用的，但分段方式必须服务于密态选择。

## 8 讨论与局限

### 8.1 结果解释

Taylor 代表低成本下限：无分段、无查表，2PC 成本主要来自 Horner
乘加，但端点误差较大。Chebyshev 更适合控制全局 worst-case error，但
Clenshaw recurrence 在 SCI 中更重。Piecewise LS
揭示了核心矛盾：分段局部拟合极强，但 secret input 下的 naive segment
selection 会压垮安全执行成本。

这些结果也说明，安全浮点初等函数的评价不能简单套用普通 libm
的直觉。普通数学库可以为了降低误差使用较大的查表、分支和特化路径，因为这些操作主要影响缓存和流水线；在
2PC 中，同样的结构会改变协议轮数和通信模式。反过来，一个普通 CPU
上看起来不够优雅的低阶多项式，可能因为电路形状简单而在安全协议中具有竞争力。报告中的
Taylor、Chebyshev 和 Piecewise LS 分别代表这种光谱上的三个点。

### 8.2 与 SecFloat 设计取向的关系

SecFloatCurrent 的意义不只是使用了 degree-5 分段多项式，而是将 range
reduction、knot table、packed FP constants、coefficient selection 和
polynomial evaluation 一起设计。其 hardcoded coefficient table
可以视为针对固定 32-bit secure floating-point setting
的工程化启发式结果；迁移到 SecDouble、自定义浮点格式、不同 degree
或不同函数时，必须重新生成、量化和验证。

本文实验中的自动系数方法提供了这种迁移过程的候选工具，但它们还缺少
SecFloat 式的 selection path 设计。因此，真正可用的替代实现应同时包含
coefficient generation 和 protocol-aware coefficient selection
两部分。换言之， 只把明文分段最小二乘系数搬入 2PC
并不充分，还需要重新设计 active interval
如何在不泄露输入区间的情况下被低成本选出。

### 8.3 局限性与未来工作

本文主要评估 reduced-domain core，而非完整 IEEE 754
输入空间；Taylor、Chebyshev 和 Piecewise LS 尚未作为 drop-in replacement
接入 production `FPMath::sinpi` path；Remez/minimax baseline
也尚未实现。后续可加入 Remez、float32 coefficient quantization、ULP
error、边界输入测试，并研究 protocol-friendly active interval
selection。

此外，本文的 2PC 实验仍属于 smoke
benchmark，而不是完整端到端应用评测。它能够反映 polynomial core 在 SCI
中的相对成本，但没有覆盖真实模型中的输入分布、批量大小、网络环境和协议组合。
若后续把 `sinpi`
放入更大的隐私保护推理任务，还需要观察该函数在整体计算图中的调用频率，
以及通信轮数是否会成为系统瓶颈。

另一个局限是参考值精度和输入覆盖范围仍弱于正确舍入数学库的验证标准。SecFloat
论文使用 MPFR 和更完整的 32-bit 输入验证来支持 ULP
级结论，而本文主要使用 dense sampling 和 double precision
reference。因此，本文可以比较不同近似方法在同一 reduced domain
上的相对趋势，却不能声称得到正确舍入数学库。若继续推进，最自然的扩展是把
MPFR reference、float32 coefficient quantization 和 exhaustive float
input sampling 加入脚本，再重新评估本文观察到的 Pareto 关系是否保持。

## 9 结论

本文比较了 SecFloatCurrent、Taylor、Chebyshev 和 Piecewise Least Squares
在 `sinpi` reduced-domain 上的误差、明文 runtime 和 SCI 2PC
成本。实验表明，明文精度最高的方法未必适合安全执行：Piecewise LS
精度极高但 selection 成本过大，Chebyshev 精度强但递推较重，Taylor
成本低但误差不足。SecFloatCurrent 的优势来自专门系数表与协议友好
selection path 的结合。安全浮点初等函数近似应同时考虑 worst-case
error、普通 runtime、coefficient table size 和 secure selection cost。
若只追求明文误差，Piecewise LS 很容易胜出；若只追求协议时间，Taylor
会显得更轻；但二者都没有同时达到 SecFloatCurrent
所体现的平衡。本文的实验结果因此支持一种更实际的设计原则： 先在 reduced
domain
上选择可自动生成且误差稳定的系数，再为该系数结构设计低成本的秘密区间选择机制。

对后续改 EzPC/SCI
的实验而言，最值得继续的方向不是直接把某一组明文最优系数替换进
`FPMath::sinpi`，而是把系数生成、量化、packed FP 表示和 selection path
作为一个整体 pipeline。只有当新的系数表能够在明文误差、2PC
rounds、communication 和代码可维护性之间同时成立时，它才真正优于当前
hardcoded table。本文完成的是这个 pipeline 的第一步：建立可复现的
reduced-domain 对照、替代方法和指标体系。

## 参考文献

\[1\] ABY: A Framework for Efficient Mixed-Protocol Secure Two-Party
Computation\[EB/OL\]. (2015). https://github.com/encryptogroup/ABY.

\[2\] EMP-toolkit: Efficient MultiParty computation toolkit\[EB/OL\].
(2016). https://github.com/emp-toolkit.

\[3\] IEEE. IEEE Standard for Floating-Point Arithmetic: IEEE Std
754-2019\[S\]. 2019.

\[4\] Aliasgari M, Blanton M, Bayatbabolghani F. Secure computation of
hidden markov models and secure floating-point arithmetic in the
malicious model\[J\]. International Journal of Information Security,
2017.

\[5\] Aliasgari M, Blanton M, Zhang Y, et al. Secure computation on
floating point numbers\[C\]//NDSS. 2013.

\[6\] Archer D W, Atapoor S, Smart N P. The Cost of IEEE Arithmetic in
Secure Computation\[R\]. Cryptology ePrint Archive, Report 2021/054,
2021.

\[7\] Catrina O. Evaluation of floating-point arithmetic protocols based
on Shamir secret sharing\[C\]//ICETE Selected Papers. 2019.

\[8\] Cody W J, Waite W. Software Manual for the Elementary
Functions\[M\]. USA: Prentice-Hall, 1980.

\[9\] Demmler D, Schneider T, Zohner M. ABY - A Framework for Efficient
Mixed-Protocol Secure Two-Party Computation\[C\]//NDSS. 2015.

\[10\] Dessouky G, Koushanfar F, Sadeghi A, et al. Pushing the
Communication Barrier in Secure Computation using Lookup
Tables\[C\]//NDSS. 2017.

\[11\] Dimitrov V, Kerik L, Krips T, et al. Alternative implementations
of secure real numbers\[C\]//CCS. 2016.

\[12\] Fousse L, Hanrot G, Lefevre V, et al. MPFR: A multiple-precision
binary floating-point library with correct rounding\[J\]. ACM
Transactions on Mathematical Software, 2007.

\[13\] Goldberg D. What every computer scientist should know about
floating-point arithmetic\[J\]. ACM Computing Surveys, 1991, 23(1).

\[14\] Goldreich O, Micali S, Wigderson A. How to Play any Mental Game
or A Completeness Theorem for Protocols with Honest Majority\[C\]//ACM
STOC. 1987.

\[15\] Harrison J. Floating point verification in HOL Light: The
exponential function\[J\]. Formal Methods in System Design, 2000, 16(3).

\[16\] Harrison J. Formal verification of floating point trigonometric
functions\[C\]//FMCAD. Lecture Notes in Computer Science, 1954. 2000.

\[17\] Ishai Y, Kilian J, Nissim K, et al. Extending Oblivious Transfers
Efficiently\[C\]//CRYPTO 2003. 2003.

\[18\] Kamm L, Willemson J. Secure floating point arithmetic and private
satellite collision analysis\[J\]. International Journal of Information
Security, 2015, 14(6).

\[19\] Keller M. MP-SPDZ: A versatile framework for multi-party
computation\[C\]//CCS. 2020.

\[20\] Krips T, Willemson J. Hybrid model of fixed and floating point
numbers in secure multiparty computations\[C\]//ISC. 2014.

\[21\] Kumar N, Rathee M, Chandran N, et al. CrypTFlow: Secure
TensorFlow inference\[C\]//IEEE Symposium on Security and Privacy. 2020.

\[22\] Lim J P, Nagarakatte S. RLIBM-32: high performance correctly
rounded math libraries for 32-bit floating point
representations\[C\]//PLDI. 2021.

\[23\] Liu J, Juuti M, Lu Y, et al. Oblivious Neural Network Predictions
via MiniONN Transformations\[C\]//CCS. 2017.

\[24\] Liu X, Deng R H, Ding W, et al. Privacy-preserving outsourced
calculation on floating point numbers\[J\]. IEEE Transactions on
Information Forensics and Security, 2016, 11(11).

\[25\] Mishra P, Lehmkuhl R, Srinivasan A, et al. Delphi: A
Cryptographic Inference Service for Neural Networks\[C\]//USENIX
Security. 2020.

\[26\] Mohassel P, Zhang Y. SecureML: A System for Scalable
Privacy-Preserving Machine Learning\[C\]//IEEE Symposium on Security and
Privacy. 2017.

\[27\] Pullonen P, Siim S. Combining secret sharing and garbled circuits
for efficient private IEEE 754 floating-point
computations\[C\]//Financial Cryptography Workshops. 2015.

\[28\] Rathee D, Bhattacharya A, Sharma R, et al. SecFloat: Accurate
floating-point meets secure 2-party computation: full version\[R\].
Cryptology ePrint Archive, Report 2022/322, 2022.
https://ia.cr/2022/322.

\[29\] Rathee D, Rathee M, Kumar N, et al. CrypTFlow2: Practical 2-Party
Secure Inference\[C\]//CCS. 2020.

\[30\] Shamir A. How to share a secret\[J\]. Communications of the ACM,
1979.

\[31\] Yao A C. How to Generate and Exchange Secrets: Extended
Abstract\[C\]//FOCS. 1986.

<div class="page-break" data-wrapper="1">

------------------------------------------------------------------------

</div>

## 附录

### A.1 实验命令

本文的明文实验脚本位于 `scripts/`
目录，所有命令均在项目根目录下运行。SecFloatCurrent 对照组通过解析
EzPC/SCI 的 `fp-math-coeffs.h` 明文复现 reduced-domain sinpi
core；Taylor、Chebyshev 和 Piecewise Least Squares
分别由独立脚本生成指标表。

``` bash
python3 scripts/run_secfloat_control.py
python3 scripts/run_sinpi_methods.py
python3 scripts/run_chebyshev_baseline.py
python3 scripts/run_piecewise_least_squares_baseline.py
```

SCI 2PC smoke test 依赖 EzPC/SCI 构建。本文使用的最小构建命令如下：

``` bash
sudo apt install -y build-essential cmake make libgmp-dev libmpfr-dev libssl-dev
cd third_party/EzPC/SCI
mkdir -p build
cmake -S . -B build \
  -DCMAKE_INSTALL_PREFIX=./install \
  -DBUILD_TESTS=ON \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build build --target install --parallel
```

原始 SecFloatCurrent 的 secure `SINPI` 对照组通过 `math-float`
运行。实验时需要分别启动 ALICE 和 BOB 两个进程，示例如下：

``` bash
cd third_party/EzPC/SCI/build/bin
./math-float r=1 o=0 p=32001
./math-float r=2 o=0 p=32001
```

Taylor、Chebyshev 和 Piecewise Least Squares 使用本文新增的独立 SCI test
binaries。示例命令如下：

``` bash
./taylor_sinpi-float r=1 p=32013 d=9
./taylor_sinpi-float r=2 p=32013 d=9

./chebyshev_sinpi-float r=1 p=32109 d=9
./chebyshev_sinpi-float r=2 p=32109 d=9

./piecewise_ls_sinpi-float r=1 p=32208 s=8
./piecewise_ls_sinpi-float r=2 p=32208 s=8
```

其中 `d` 表示 Taylor/Chebyshev 多项式 degree，取值为 3、5、7、9；`s`
表示 Piecewise Least Squares 的 segments，取值为 8、16、32、43。

### A.2 附加结果表

完整结果表保存在 `results/tables/` 目录中。明文 reduced-domain
实验对应以下文件：

``` text
results/tables/secfloat_current_metrics.{csv,md}
results/tables/taylor_metrics.{csv,md}
results/tables/chebyshev_metrics.{csv,md}
results/tables/piecewise_least_squares_metrics.{csv,md}
```

SCI 2PC smoke benchmark 对应以下文件：

``` text
results/tables/secfloat_2pc_sinpi_smoke_metrics.{csv,md}
results/tables/taylor_2pc_sinpi_smoke_metrics.{csv,md}
results/tables/chebyshev_2pc_sinpi_smoke_metrics.{csv,md}
results/tables/piecewise_least_squares_2pc_sinpi_smoke_metrics.{csv,md}
```

报告正文中的图由上述结果表生成，图像文件位于 `docs/figures/`：

``` text
docs/figures/error_runtime_tradeoff.png
docs/figures/error_2pc_time_tradeoff.png
docs/figures/degree_ablation.png
docs/figures/segment_ablation.png
```

这些表格分别保留
`max_abs_error`、`mean_abs_error`、`p95_abs_error`、`p99_abs_error`、`runtime_seconds_mean`、`multiplication_count_proxy`、`coefficient_table_size`、`selection_index_bits`、`total_time_ms`、`rounds`
和 communication bits per operation
等列。正文只选取代表性配置展示，完整参数网格以附加表格为准。

### A.3 项目结构与源码链接

项目源码仓库为：

``` text
https://github.com/junyu33/secfloat-sinpi-approx
```

项目根目录中的主要文件结构如下：

``` text
.
├── README.md
├── docs/
│   ├── report_skeleton.md
│   ├── report_skeleton.docx
│   ├── references.bib
│   ├── secfloat_references_gb7714.md
│   └── figures/
├── results/
│   └── tables/
├── scripts/
│   ├── run_secfloat_control.py
│   ├── run_sinpi_methods.py
│   ├── run_chebyshev_baseline.py
│   └── run_piecewise_least_squares_baseline.py
└── third_party/
    └── EzPC/
```

本文新增的 SCI 2PC 实验文件位于 EzPC/SCI tests 目录：

``` text
third_party/EzPC/SCI/tests/test_float_taylor_sinpi.cpp
third_party/EzPC/SCI/tests/test_float_chebyshev_sinpi.cpp
third_party/EzPC/SCI/tests/test_float_piecewise_ls_sinpi.cpp
```

这些文件作为独立 benchmark 加入，没有直接修改 EzPC/SCI 原始
`FPMath::sinpi` 实现。SecFloatCurrent
对照组仍使用原始路径，主要相关源码包括：

``` text
third_party/EzPC/SCI/src/FloatingPoint/fp-math.cpp
third_party/EzPC/SCI/src/FloatingPoint/fp-math-coeffs.h
third_party/EzPC/SCI/src/FloatingPoint/floating-point.cpp
third_party/EzPC/SCI/tests/test_float_math.cpp
```

复现 EzPC fork 时还需要注意 SEAL submodule。当前本地构建使用的 SEAL 修复
commit 为 `dba2b899`，EzPC 父仓库对应 commit 为
`7f66b13`。若第三方需要从远端完整复现构建，需要确保 SEAL 修复 commit
已推送到可访问 remote，并且 EzPC fork 中的 submodule 指针能够解析到该
commit。
