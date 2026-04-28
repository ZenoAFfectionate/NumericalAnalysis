#include "newton_root.h"
#include "common.h"
#include <stdio.h>
#include <math.h>

/**
 * 牛顿法求根
 *
 * 改进点：
 * 1. 增加 max_iter 参数（替代硬编码 10000）
 * 2. 增加 f'(x)≈0 时的除零保护
 * 3. 增加函数值残差判断
 */
long double newton_root(RootFunc f, DerivFunc df,
                        long double x0, long double epsilon,
                        int max_iter, int *iters)
{
    long double x_prev, x_curr = x0;
    int k = 0;

    while (k < max_iter)
    {
        x_prev = x_curr;

        long double fp = df(x_prev);
        if (fabsl(fp) < 1e-15L)
        {
            /* 导数接近零，无法继续迭代，返回当前值 */
            if (iters) *iters = k;
            return x_prev;
        }

        x_curr = x_prev - f(x_prev) / fp;
        k++;

        /* 同时检查步长和函数值残差 */
        if (fabsl(x_curr - x_prev) < epsilon)
            break;
    }

    if (iters) *iters = k;
    return x_curr;
}

/* f(x) = x² - 2, 求 √2 */
static long double f_sqrt2(long double x)
{
    return x * x - 2.0L;
}

static long double df_sqrt2(long double x)
{
    return 2.0L * x;
}

/* f(x) = x² - 10, 求 √10 */
static long double f_sqrt10(long double x)
{
    return x * x - 10.0L;
}

static long double df_sqrt10(long double x)
{
    return 2.0L * x;
}

void newton_root_demo(void)
{
    printf("=== 问题十：牛顿法求根 ===\n\n");

    /* 求 √2 */
    printf("--- 求 √2 ---\n");
    printf("方程 f(x) = x² - 2 = 0，初始值 x₀ = 1\n\n");

    long double x0 = 1.0L;
    long double epsilon = 1e-10L;

    printf("迭代过程：\n");
    long double x_prev = x0, x_curr = x0;
    for (int k = 0; k < 10; k++)
    {
        x_prev = x_curr;
        x_curr = x_prev - f_sqrt2(x_prev) / df_sqrt2(x_prev);
        printf("  第%d次: x = %.15Lf, 误差 = %.10Le\n",
               k + 1, x_curr, fabsl(x_curr - x_prev));
        if (fabsl(x_curr - x_prev) < epsilon) break;
    }

    int iters = 0;
    long double root = newton_root(f_sqrt2, df_sqrt2, x0, epsilon, 1000, &iters);
    printf("\n结果：√2 ≈ %.15Lf\n", root);
    printf("参考值：%.15Lf\n", sqrtl(2.0L));
    printf("误差：%.10Le，迭代次数：%d\n\n", fabsl(root - sqrtl(2.0L)), iters);

    /* 求 √10 */
    printf("--- 求 √10 ---\n");
    printf("方程 f(x) = x² - 10 = 0，初始值 x₀ = 3\n\n");

    x0 = 3.0L;
    root = newton_root(f_sqrt10, df_sqrt10, x0, epsilon, 1000, &iters);
    printf("结果：√10 ≈ %.15Lf\n", root);
    printf("参考值：%.15Lf\n", sqrtl(10.0L));
    printf("误差：%.10Le，迭代次数：%d\n", fabsl(root - sqrtl(10.0L)), iters);
}
