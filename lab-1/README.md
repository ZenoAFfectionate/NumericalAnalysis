# 数值计算实验 Lab 1

## 实验概述

本实验实现了七个经典的数值计算算法，涵盖**误差分析、多项式插值、样条插值、数据拟合与数值积分**等核心内容。所有算法均使用 C 语言（C99 标准）实现，采用 `long double` 高精度浮点运算，并通过 163 项严格单元测试验证正确性，参考值均与 scipy 计算结果交叉对比。

## 项目结构

```
lab-1/
├── main.c                          # 主程序入口（交互式菜单 / 命令行模式）
├── Makefile                        # 编译脚本
├── README.md                       # 本文件
├── src/                            # 源代码目录
│   ├── significant_digits.h/c      # 问题1：有效数字丢失现象
│   ├── lagrange.h/c                # 问题2：Lagrange 插值
│   ├── newton.h/c                  # 问题3：Newton 插值
│   ├── cubic_spline.h/c            # 问题4：三次样条插值
│   ├── linear_fit.h/c              # 问题5：单变量数据拟合
│   ├── adaptive_trapezoidal.h/c    # 问题6：自动选取步长梯形法
│   └── romberg.h/c                 # 问题7：Romberg 求积法
├── data/                           # 测试数据目录
│   ├── sin_table.txt               # sin 函数表（问题2、3）
│   ├── spline_test1.txt            # 样条插值测试1：自然样条
│   ├── spline_test2.txt            # 样条插值测试2：第一类边界
│   └── fit_data.txt                # 数据拟合测试数据
└── tests/                          # 测试代码目录
    └── test_all.c                  # 全面单元测试（163 项）
```

## 快速开始

### 环境要求

- GCC（支持 C99 标准）
- Make
- 数学库（`-lm`，通常随 GCC 安装）

### 编译与运行

```bash
# 编译主程序
make

# 编译并运行全部演示
make run

# 交互式运行（进入菜单选择）
./lab1

# 编译并运行全部 163 项测试
make test

# 清理所有生成文件
make clean

# 一键清理并重新编译
make rebuild
```

### 命令行用法

```bash
./lab1              # 交互式菜单模式
./lab1 --all        # 直接运行全部七题演示
```

## 七个问题详解

---

### 问题1：有效数字丢失现象

**问题描述：** 考察两个数学上等价的函数在浮点运算中的差异：

$$f_1(x) = \sqrt{x} \cdot (\sqrt{x+1} - \sqrt{x})$$

$$f_2(x) = \frac{\sqrt{x}}{\sqrt{x+1} + \sqrt{x}}$$

**核心原理：** 当 $x$ 很大时，$\sqrt{x+1}$ 与 $\sqrt{x}$ 非常接近，两者相减导致**相近数相减丢失有效数字**。而 $f_2(x)$ 通过分子有理化避免了减法运算，始终能保持精度。

**实验结果：**

| x | f1(x) | f2(x) | 差异 |
|---|-------|-------|------|
| 1 | 0.41421356 | 0.41421356 | 无 |
| 1e5 | 0.49999875 | 0.49999875 | 微小 |
| 1e10 | ≈0 | 0.49999999 | **严重丢失** |
| 1e15 | =0 | 0.50000000 | **完全丢失** |

**API：**
```c
long double sig_func_1(long double x);  // 原始形式（大x时有精度问题）
long double sig_func_2(long double x);  // 有理化形式（始终精确）
void significant_digits_demo(void);      // 演示函数
```

---

### 问题2：Lagrange 插值

**问题描述：** 给定 $n$ 个插值结点 $(x_i, y_i)$，构造 Lagrange 插值多项式并计算任意点的近似值。

$$L(x) = \sum_{i=0}^{n-1} y_i \prod_{\substack{k=0 \\ k \neq i}}^{n-1} \frac{x - x_k}{x_i - x_k}$$

**算法特点：**
- 形式直观，直接使用基函数
- 每次求值需 $O(n^2)$ 运算
- 增加结点时需全部重新计算

**实验用例：** sin 函数表（5个结点），求 sin(1.75) 的近似值

| x | 1.70 | 1.74 | 1.78 | 1.82 | 1.86 |
|---|------|------|------|------|------|
| y=sin(x) | 0.9917 | 0.9856 | 0.9780 | 0.9689 | 0.9584 |

**结果：** L(1.75) ≈ 0.9839（4次多项式插值）

**API：**
```c
long double lagrange_interpolate(int n, const long double *x_arr,
                                  const long double *y_arr, long double xx);
void lagrange_demo(const char *filename, long double xx);
```

---

### 问题3：Newton 插值

**问题描述：** 利用差商（均差）的递推性质构造 Newton 形式的插值多项式。

$$N(x) = f[x_0] + \sum_{k=1}^{n-1} f[x_0, x_1, \ldots, x_k] \cdot \omega_k(x)$$

其中 $\omega_k(x) = (x - x_0)(x - x_1) \cdots (x - x_{k-1})$

**差商递推公式：**

$$f[x_i, \ldots, x_k] = \frac{f[x_{i+1}, \ldots, x_k] - f[x_i, \ldots, x_{k-1}]}{x_k - x_i}$$

**算法特点：**
- 增加结点时只需增加一项，无需重新计算
- 使用 Horner 形式（嵌套乘法）高效求值
- 与 Lagrange 插值数学等价，结果一致

**API：**
```c
long double newton_interpolate(int n, const long double *x_arr,
                                const long double *y_arr, long double xx);
void newton_demo(const char *filename, long double xx);
```

---

### 问题4：三次样条插值

**问题描述：** 在每个子区间 $[x_i, x_{i+1}]$ 上构造三次多项式 $s_i(x)$，满足：

1. **插值条件：** $s(x_i) = y_i$
2. **连续性：** $s, s', s''$ 在内节点处连续
3. **边界条件：**

| 类型 | 条件 | 说明 |
|------|------|------|
| 第一类 | $s'(x_0) = m_0$, $s'(x_{n-1}) = m_{n-1}$ | 给定端点一阶导数 |
| 第二类 | $s''(x_0) = 0$, $s''(x_{n-1}) = 0$ | 自然样条 |

**三转角方程组：** 以一阶导数 $m_i$ 为未知量，内点方程：

$$(1 - \alpha_i) m_{i-1} + 2 m_i + \alpha_i m_{i+1} = \beta_i$$

其中 $\alpha_i = \frac{h_{i-1}}{h_{i-1} + h_i}$，$\beta_i = 3\left[\frac{1-\alpha_i}{h_{i-1}}(y_i - y_{i-1}) + \frac{\alpha_i}{h_i}(y_{i+1} - y_i)\right]$

使用**追赶法**求解三对角方程组。

**Hermite 插值公式：** 在每个子区间上

$$s_i(x) = H_{00}(t) y_i + H_{10}(t) y_{i+1} + h_i \left[H_{01}(t) m_i + H_{11}(t) m_{i+1}\right]$$

其中 $t = \frac{x - x_i}{h_i}$，基函数：
- $H_{00}(t) = (1+2t)(1-t)^2$
- $H_{10}(t) = (3-2t)t^2$
- $H_{01}(t) = t(1-t)^2$
- $H_{11}(t) = -t^2(1-t)$

**实验用例与 scipy 参考值：**

| 用例 | x | s(x) 参考值 |
|------|---|-------------|
| 自然样条 | {1,2,4,5} y={1,3,1,2} | s(3) = 2.1875 |
| 第一类边界 | {27.7,28,29,30} y={4.1,4.3,4.1,3.0} | s(28.5) ≈ 4.1234 |

**API：**
```c
long double cubic_spline_interpolate(int n, const long double *x_arr,
                                      const long double *y_arr,
                                      int bc_type, long double m0, long double mn,
                                      long double xx);
void cubic_spline_demo(const char *filename, long double xx);
```

> **注意：** 自然样条（第二类边界）对二次函数不精确，因为 $s''=0$ 的边界条件与 $y''=2$ 矛盾。第一类边界给定正确导数时可精确。

---

### 问题5：单变量数据拟合

**问题描述：** 用最小二乘法对数据点进行线性拟合 $y = a + bx$。

**最小二乘公式：**

$$a = \frac{S_{xx} S_y - S_x S_{xy}}{n S_{xx} - S_x^2}, \quad b = \frac{n S_{xy} - S_x S_y}{n S_{xx} - S_x^2}$$

其中 $S_x = \sum x_i$，$S_y = \sum y_i$，$S_{xx} = \sum x_i^2$，$S_{xy} = \sum x_i y_i$

**实验用例：** 6 个实验数据点的线性拟合，结果 $a \approx 0.46$，$b \approx 1.84$。

**API：**
```c
typedef struct { long double a, b; } LinearFitResult;
LinearFitResult linear_fit(int n, const long double *x_arr, const long double *y_arr);
void linear_fit_demo(const char *filename);
```

---

### 问题6：自动选取步长梯形法

**问题描述：** 用复化梯形公式逐步二分区间，自适应地提高精度。

**递推公式：**

$$T_{2n} = \frac{1}{2} T_n + \frac{h}{2} \sum_{k=1}^{n} f\left(a + (2k-1) \frac{h}{2}\right)$$

其中 $h = b - a$。

**终止条件：** $|T_{2n} - T_n| < 3\varepsilon$（误差估计为步长差的三分之一）

**实验用例：** $\int_0^1 \frac{\sin x}{x} dx \approx 0.94608307$，精度 $\varepsilon = 10^{-8}$

**API：**
```c
typedef long double (*IntegrandFunc)(long double);
long double adaptive_trapezoidal(IntegrandFunc f, long double a, long double b,
                                  long double epsilon, int *iterations);
void adaptive_trapezoidal_demo(void);
```

---

### 问题7：Romberg 求积法

**问题描述：** 在梯形公式的基础上，利用 Richardson 外推加速收敛。

**外推公式：**

$$T_m^{(k-m)} = \frac{4^m T_{m-1}^{(k-m+1)} - T_{m-1}^{(k-m)}}{4^m - 1}$$

其中 $T_0^{(k)}$ 为梯形序列，$T_m^{(k-m)}$ 为第 $m$ 次外推值。

**算法优势：** 对光滑函数，Romberg 法比单纯梯形法收敛快得多。例如计算 $\int_0^1 \frac{\sin x}{x} dx$，精度 $10^{-10}$：
- 梯形法需 14 次迭代
- Romberg 法仅需 4 次迭代

**实验用例：** $\int_0^1 x^{3/2} dx = \frac{2}{5} = 0.4$（非光滑函数，考验算法鲁棒性）

**API：**
```c
long double romberg_integrate(IntegrandFunc f, long double a, long double b,
                               long double epsilon, int *iterations);
void romberg_demo(void);
```

---

## 测试体系

### 测试规模

共 **163 项**严格单元测试，覆盖全部 7 个算法 + 交叉验证。

### 测试分类

| 测试模块 | 测试数 | 覆盖内容 |
|----------|--------|----------|
| 有效数字丢失 | 19 | 等价性验证、极限行为、单调性、相对误差分析 |
| Lagrange 插值 | 19 | 精确插值（1-4次）、结点精确性、常数函数、非等距结点 |
| Newton 插值 | 17 | Newton=Lagrange 一致性、精确插值、差商递推验证 |
| 三次样条插值 | 32 | scipy 参考值对比、两类边界条件、结点精确性、对称性 |
| 线性拟合 | 18 | 精确数据、噪声数据、负斜率、负x值、非等距 |
| 自适应梯形法 | 14 | 解析解对比、收敛性、精度控制、非光滑函数 |
| Romberg 求积 | 16 | 解析解对比、π的计算、收敛加速验证 |
| 交叉验证 | 10 | 算法间一致性、梯形法 vs Romberg、插值方法对比 |

### 测试方法

1. **精确数学恒等式：** 线性/多项式函数的插值应精确还原原函数
2. **scipy 参考值对比：** 三次样条结果与 `scipy.interpolate.CubicSpline` 交叉验证
3. **算法等价性：** Lagrange 与 Newton 插值结果一致
4. **收敛性验证：** 更高精度要求需要更多迭代，Romberg 收敛更快
5. **边界情况：** 常数函数、两个结点、非等距结点、大跨度区间

### 运行测试

```bash
make test
```

预期输出：`测试结果: 163 通过, 0 失败, 共 163 项`

---

## 数据文件格式

### sin_table.txt（插值数据）

```
5                        # 结点数 n
1.70 0.99166481          # x0 y0
1.74 0.98561055          # x1 y1
1.78 0.97802610          # x2 y2
1.82 0.96894964          # x3 y3
1.86 0.95842158          # x4 y4
```

### spline_test1.txt（自然样条数据）

```
4 2                      # 结点数 n, 边界条件类型（2=自然样条）
1 1                      # x0 y0
2 3                      # x1 y1
4 1                      # x2 y2
5 2                      # x3 y3
```

### spline_test2.txt（第一类边界数据）

```
4 1                      # 结点数 n, 边界条件类型（1=第一类）
27.7 4.1                 # x0 y0
28.0 4.3                 # x1 y1
29.0 4.1                 # x2 y2
30.0 3.0                 # x3 y3
3.0 -4.0                 # m0 mn（端点一阶导数）
```

### fit_data.txt（拟合数据）

```
6                        # 数据点数 n
0.0 0.0                  # x0 y0
0.5 1.75                 # x1 y1
1.0 2.54                 # x2 y2
1.5 3.28                 # x3 y3
2.0 4.12                 # x4 y4
2.5 4.87                 # x5 y5
```

---

## Makefile 命令

| 命令 | 说明 |
|------|------|
| `make` | 编译主程序 `lab1` |
| `make run` | 编译并运行全部演示 |
| `make test` | 编译并运行 163 项测试 |
| `make clean` | 清理所有生成文件 |
| `make rebuild` | 清理后重新编译 |

---

## 已知发现并修复的 BUG

在代码审查过程中发现并修复了以下问题：

### 三次样条 Hermite 基函数公式错误

**位置：** `src/cubic_spline.c` 插值求值部分

**错误：**
```c
long double term2 = (1.0L + 2.0L * t2) * t1 * t1 * y_arr[i + 1];
// (1+2*t2) = 2t-1，但正确的 Hermite 基函数应为 (3-2t)
```

**修复：**
```c
long double term2 = (3.0L - 2.0L * t1) * t1 * t1 * y_arr[i + 1];
// H₁₀(t) = (3-2t)t² 是正确的右端值基函数
```

**影响：** 修复前 s(28.5) = 2.07（严重偏离），修复后 s(28.5) = 4.1234（与 scipy 一致）
