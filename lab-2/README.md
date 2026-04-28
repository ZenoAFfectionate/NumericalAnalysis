# 数值计算实验二：线性方程组求解与非线性方程求根

## 实验概述

本实验实现了十种经典数值计算算法，涵盖三大领域：

| 领域 | 算法 |
|------|------|
| 直接法求解线性方程组 | 顺序高斯消去法、列主元高斯消去法、全主元高斯消去法、LU直接分解法 |
| 迭代法求解线性方程组 | Jacobi迭代法、Gauss-Seidel迭代法、松弛迭代法(SOR) |
| 非线性方程求根 | 对分法、松弛法迭代求根、牛顿法 |

## 项目结构

```
lab-2/
├── Makefile              # 构建脚本
├── main.c                # 主程序（交互式菜单）
├── README.md             # 本文档
├── data/                 # 测试数据文件
│   ├── gauss_basic.txt
│   ├── gauss_pivot.txt
│   └── iterative_test.txt
├── src/                  # 源代码
│   ├── common.h          # 公共定义（MAT宏、函数指针typedef、错误码）
│   ├── gauss_elim.h/c    # 问题一~三：高斯消去法
│   ├── lu_decomp.h/c     # 问题四：LU分解法
│   ├── iterative_linear.h/c  # 问题五~七：迭代法
│   ├── bisection.h/c     # 问题八：对分法
│   ├── relaxation_root.h/c   # 问题九：松弛法求根
│   └── newton_root.h/c   # 问题十：牛顿法
└── tests/
    └── test_all.c        # 全面测试（174项）
```

## 快速开始

### 编译与运行

```bash
# 编译主程序
make

# 运行主程序（交互模式）
./lab2

# 运行全部演示
./lab2 --all

# 编译并运行测试
make test

# 清理
make clean

# 完全重新编译
make rebuild
```

### 交互菜单

程序启动后显示菜单，可按编号选择算法演示，输入 `0` 运行全部，输入 `q` 退出。

---

## 公共定义 (`common.h`)

所有模块共享的定义：

```c
/* 矩阵访问宏：A 为 n×n 行优先一维数组 */
#define MAT(A, n, i, j) ((A)[(i) * (n) + (j)])

/* 函数指针类型 */
typedef long double (*RootFunc)(long double x);   /* f(x) */
typedef long double (*IterFunc)(long double x);   /* φ(x) */
typedef long double (*DerivFunc)(long double x);  /* f'(x) 或 φ'(x) */

/* 统一错误码 */
#define NUM_SUCCESS    0   /* 成功 */
#define NUM_ERR_SING  -1   /* 矩阵奇异 / 分解失败 */
#define NUM_ERR_CONV  -2   /* 未收敛 */
#define NUM_ERR_PARAM -3   /* 参数错误 */
```

---

## 算法原理与API文档

### 问题一：顺序高斯消去法

**原理**：对线性方程组 Ax=b，通过前向消元将系数矩阵 A 化为上三角矩阵，然后回代求解。

**消元公式**：
$$T = \frac{a_{ik}}{a_{kk}}, \quad a_{ij} = a_{ij} - T \cdot a_{kj}, \quad b_i = b_i - T \cdot b_k$$

**回代公式**：
$$x_n = \frac{b_n}{a_{nn}}, \quad x_i = \frac{b_i - \sum_{j=i+1}^{n} a_{ij} x_j}{a_{ii}}$$

**缺点**：当主元 $a_{kk}$ 很小时会导致数值不稳定；若 $a_{kk}=0$ 则无法继续。

```c
int gauss_sequential(int n, long double *A, long double *b,
                     long double *x, long double epsilon);
// 返回：NUM_SUCCESS=成功, NUM_ERR_SING=奇异矩阵
```

### 问题二：列主元高斯消去法

**原理**：在每步消元前，在当前列中选择绝对值最大的元素作为主元，交换行后继续消元。

**选主元**：
$$|a_{i_k,k}| = \max_{k \le i \le n} |a_{ik}|$$

**优点**：避免了主元过小导致的数值不稳定问题。

```c
int gauss_column_pivot(int n, long double *A, long double *b,
                       long double *x, long double epsilon);
```

### 问题三：全主元高斯消去法

**原理**：在消元子矩阵中全局搜索绝对值最大的元素，同时交换行和列。

**选主元**：
$$|a_{i_k,j_k}| = \max_{k \le i,j \le n} |a_{ij}|$$

**列交换处理**：需要记录列交换的变量映射 `d[]`，回代后将解恢复到原始变量顺序。

**优点**：数值稳定性最好，但计算量略大。

```c
int gauss_full_pivot(int n, long double *A, long double *b,
                     long double *x, long double epsilon);
```

### 问题四：LU直接分解法

**原理**：将矩阵 A 分解为单位下三角矩阵 L 和上三角矩阵 U（A = LU），然后分两步求解：
1. 解 Ly = b（前代）
2. 解 Ux = y（回代）

**分解公式**：
$$u_{kj} = a_{kj} - \sum_{m=1}^{k-1} l_{km} u_{mj}, \quad l_{ik} = \frac{a_{ik} - \sum_{m=1}^{k-1} l_{im} u_{mk}}{u_{kk}}$$

**实现特点**：原位分解——L 和 U 共用 A 的存储空间（上三角存 U，严格下三角存 L），只在需要输出时才提取。

```c
int lu_decompose(int n, long double *A, long double *b,
                 long double *x, long double *L, long double *U,
                 long double epsilon);
// L, U 可为 NULL（不需要输出分解矩阵时）
```

### 问题五：Jacobi迭代法

**原理**：将 Ax=b 改写为 x = Bx + g 的迭代格式。每次迭代使用上一次的完整向量计算新值。

**迭代公式**：
$$x_i^{(k+1)} = \frac{b_i - \sum_{j \ne i} a_{ij} x_j^{(k)}}{a_{ii}}$$

**收敛条件**：系数矩阵严格对角占优时收敛。

**实现特点**：不需要显式构建迭代矩阵 B，直接从 A、b 计算，节省 O(n²) 内存。

```c
int jacobi_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters);
// 返回：NUM_SUCCESS=成功, NUM_ERR_SING=奇异, NUM_ERR_CONV=未收敛
// iters 可为 NULL
```

### 问题六：Gauss-Seidel迭代法

**原理**：与 Jacobi 类似，但每次计算 $x_i^{(k+1)}$ 时，立刻使用已计算出的 $x_1^{(k+1)}, \ldots, x_{i-1}^{(k+1)}$。

**迭代公式**：
$$x_i^{(k+1)} = \frac{b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)}}{a_{ii}}$$

**优点**：通常比 Jacobi 收敛更快（迭代次数更少）。

```c
int seidel_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters);
```

### 问题七：松弛迭代法(SOR)

**原理**：在 Seidel 迭代基础上引入松弛因子 ω，加速收敛。

**迭代公式**：
$$x_i^{(k+1)} = (1-\omega)x_i^{(k)} + \frac{\omega}{a_{ii}} \left(b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)}\right)$$

- ω = 1 时退化为 Gauss-Seidel
- 1 < ω < 2 为超松弛（加速收敛）
- 0 < ω < 1 为欠松弛

```c
int sor_iter(int n, const long double *A, const long double *b,
             const long double *y0, long double *x,
             long double omega, long double epsilon,
             int max_iter, int *iters);
```

### 问题八：对分法求根

**原理**：给定连续函数 f(x) 和区间 [a,b]（满足 f(a)·f(b) < 0），逐步二分区间缩小根的范围。

**停止条件**：
- |f(x_k)| < δ（函数值精度）
- b_k - a_k ≤ ε（区间精度）

**收敛速度**：线性收敛，每步区间缩小一半。

**实现特点**：
- 检查前置条件 f(a)·f(b) < 0
- 缓存 f(a) 避免每次迭代重复计算
- 增加最大迭代次数限制

```c
long double bisection(RootFunc f, long double a, long double b,
                      long double delta, long double epsilon,
                      int max_iter, int *iters);
```

### 问题九：松弛法迭代求根

**原理**：将 f(x)=0 等价改写为 x = φ(x)，利用自适应松弛因子加速收敛。

**迭代公式**：
$$\omega_k = \frac{1}{1 - \phi'(x_k)}, \quad x_{k+1} = (1-\omega_k) x_k + \omega_k \phi(x_k)$$

当 |φ'(x*)| < 1 时，松弛法可将线性收敛加速为局部二次收敛。

**实现特点**：
- φ'(x)≈1 时自动退化为普通迭代（除零保护）
- 增加最大迭代次数参数

```c
long double relaxation_root(IterFunc phi, DerivFunc dphi,
                            long double x0, long double epsilon,
                            int max_iter, int *iters);
```

### 问题十：牛顿法求根

**原理**：利用函数 f(x) 在当前点处的切线近似来逼近根。

**迭代公式**：
$$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$$

**收敛速度**：局部二次收敛（在根附近误差平方递减），但需提供导数且对初始值敏感。

**实现特点**：
- f'(x)≈0 时自动停止（除零保护）
- 增加最大迭代次数参数

```c
long double newton_root(RootFunc f, DerivFunc df,
                        long double x0, long double epsilon,
                        int max_iter, int *iters);
```

---

## 数据文件格式

矩阵和向量数据文件格式：

```
n                # 方程阶数
a11 a12 ... a1n  # 系数矩阵第1行
a21 a22 ... a2n  # 系数矩阵第2行
...
b1 b2 ... bn     # 右端项
```

---

## 测试体系

共 **174 项**测试，分类如下：

| 类别 | 测试数 | 覆盖内容 |
|------|--------|----------|
| 1. 顺序高斯消去 | 16 | 基本方程、单位矩阵、2x2、奇异矩阵、对角矩阵、4x4、小系数 |
| 2. 列主元高斯消去 | 13 | a[0][0]=0、小对角元、与顺序法一致、奇异矩阵、Hilbert矩阵、全0列 |
| 3. 全主元高斯消去 | 12 | 基本方程、与列主元一致、奇异矩阵、需列交换、与顺序法一致、对角矩阵 |
| 4. LU分解法 | 18 | 基本方程、L/U结构验证、与高斯一致、奇异矩阵、2x2、L/U=NULL |
| 5. Jacobi迭代 | 11 | 对角占优收敛、2x2、非对角占优不收敛、对角元为0、非零初值 |
| 6. Seidel迭代 | 10 | 同方程组、比Jacobi快、对角元为0、2x2 |
| 7. SOR | 9 | ω=1退化、ω=1.5超松弛、ω=0.5欠松弛、对角元为0、不同ω对比 |
| 8. 对分法 | 9 | x³-3x+1=0、√2、√10、π、cos(x)=x、精度与迭代、ln(2) |
| 9. 松弛求根 | 8 | x³-3x+1=0、比普通迭代快、cos(x)=x、初始值近根 |
| 10. 牛顿法 | 10 | √2、√10、π、ln(2)、二次收敛验证、x=e^(-x)、比对分法快 |
| 交叉验证 | 17 | 三种高斯+LU一致、迭代法=直接法、对分=牛顿、对分=松弛、三种求根=标准值 |

### 精度等级

- `TOL_STRICT` = 1e-12：用于精确运算（如单位矩阵、对角矩阵）
- `TOL_NORMAL` = 1e-8：一般精度要求
- `TOL_LOOSE` = 1e-4：迭代法结果（取决于迭代精度设置）

---

## 实验结果

### 线性方程组求解

方程组 `2x₁+x₂+x₃=4, 4x₁+3x₂-x₃=6, 8x₁+x₂+2x₃=11` 的解为 `x₁=1, x₂=1, x₃=1`，四种直接法结果完全一致。

### 迭代法对比

对角占优方程组 `10x₁-x₂-2x₃=7.2, -x₁+10x₂-2x₃=8.3, -x₁-x₂+5x₃=4.2`（精确解 x₁=1.1, x₂=1.2, x₃=1.3）：

| 方法 | 迭代次数(ε=1e-6) |
|------|-------------------|
| Jacobi | ~20 |
| Gauss-Seidel | ~10 |
| SOR(ω=1.5) | ~8 |

### 非线性方程求根

| 方程 | 方法 | 根 | 迭代次数 |
|------|------|-----|----------|
| x³-3x+1=0, [0,1] | 对分法 | 0.3472963553 | ~34 |
| x²-2=0, [1,2] | 牛顿法 | 1.4142135624 | ~5 |
| x²-10=0, [3,4] | 牛顿法 | 3.1622776602 | ~5 |
| x³-3x+1=0 | 松弛法 | 0.3472963553 | ~5 |

---

## 代码优化亮点

| 优化项 | 改进前 | 改进后 |
|--------|--------|--------|
| 公共定义 | MAT宏4处重复、typedef用hack防重 | 统一 `common.h`，一处定义 |
| 高斯消去法 | 消元+回代代码3处重复 | 抽取 `eliminate()`、`back_substitute()` 等辅助函数 |
| LU分解 | 分配 tL+tU 双倍内存再拷贝 | 原位分解，仅需要时提取 L/U |
| 迭代法 | 构建 B 矩阵 O(n²) 额外内存 | 直接从 A/b 计算，只需 O(n) 的 inv_d 和 x_old |
| 对分法 | 无最大迭代限制、无前置检查、重复计算 f(a) | 增加 max_iter、前置条件检查、缓存 f(a) |
| 牛顿法/松弛法 | 硬编码 10000、无除零保护 | max_iter 参数化、导数≈0 自动保护 |
| 错误码 | 所有错误返回 -1 | 区分 NUM_ERR_SING(-1) 和 NUM_ERR_CONV(-2) |

---

## 编译环境

- 编译器：GCC (C99标准)
- 编译选项：`-Wall -Wextra -std=c99 -O2`
- 依赖：数学库 (`-lm`)
- 测试环境：macOS / Linux

## 已知限制

1. 顺序高斯消去法在主元过小时数值不稳定
2. 迭代法需要系数矩阵严格对角占优才能保证收敛
3. 松弛法求根要求 |φ'(x*)| < 1
4. 牛顿法需要提供导数，且初始值需要足够接近根
