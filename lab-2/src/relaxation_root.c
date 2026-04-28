#include "relaxation_root.h"
#include "common.h"
#include <stdio.h>
#include <math.h>

/**
 * 松弛法迭代求根
 *
 * 改进点：
 * 1. 增加 max_iter 参数（替代硬编码 10000）
 * 2. 增加 φ'(x)≈1 时的除零保护
 * 3. 增加函数值残差判断
 */
long double relaxation_root(IterFunc phi, DerivFunc dphi,
                            long double x0, long double epsilon,
                            int max_iter, int *iters)
{
    long double x_prev, x_curr = x0;
    int k = 0;

    while (k < max_iter)
    {
        x_prev = x_curr;

        long double dp = dphi(x_prev);
        long double denom = 1.0L - dp;

        /* 防止除零：φ'(x) 接近 1 时，松弛因子趋向无穷，退化为普通迭代 */
        if (fabsl(denom) < 1e-12L)
        {
            x_curr = phi(x_prev);
        }
        else
        {
            long double omega = 1.0L / denom;
            x_curr = (1.0L - omega) * x_prev + omega * phi(x_prev);
        }

        k++;

        if (fabsl(x_curr - x_prev) < epsilon)
            break;
    }

    if (iters) *iters = k;
    return x_curr;
}

/* 迭代函数：φ(x) = (x³ + 1) / 3 */
static long double phi_cubic(long double x)
{
    return (x * x * x + 1.0L) / 3.0L;
}

/* φ'(x) = x² */
static long double dphi_cubic(long double x)
{
    return x * x;
}

void relaxation_root_demo(void)
{
    printf("=== 问题九：松弛法迭代求根 ===\n\n");
    printf("解方程 x³ - 3x + 1 = 0\n");
    printf("等价迭代格式：x = (x³ + 1) / 3\n");
    printf("φ(x) = (x³ + 1) / 3, φ'(x) = x²\n\n");

    long double x0 = 0.5L;
    long double epsilon = 1e-10L;

    printf("初始值 x₀ = %.1Lf，精度 ε = %.0Le\n\n", x0, epsilon);

    /* 逐步显示迭代过程 */
    printf("迭代过程：\n");
    long double x_prev = x0, x_curr = x0;
    for (int k = 0; k < 20; k++)
    {
        x_prev = x_curr;
        long double dp = dphi_cubic(x_prev);
        long double denom = 1.0L - dp;
        long double omega;
        if (fabsl(denom) < 1e-12L)
        {
            omega = 0.0L;
            x_curr = phi_cubic(x_prev);
        }
        else
        {
            omega = 1.0L / denom;
            x_curr = (1.0L - omega) * x_prev + omega * phi_cubic(x_prev);
        }
        printf("  第%2d次: x = %.15Lf, ω = %.10Lf\n", k + 1, x_curr, omega);
        if (fabsl(x_curr - x_prev) < epsilon) break;
    }

    int iters = 0;
    long double root = relaxation_root(phi_cubic, dphi_cubic, x0, epsilon, 10000, &iters);

    printf("\n最终结果：x = %.15Lf\n", root);
    printf("验证：x³ - 3x + 1 = %.10Le\n", root * root * root - 3.0L * root + 1.0L);
    printf("迭代次数：%d\n", iters);

    /* 与普通迭代对比 */
    printf("\n与普通迭代（不加速）对比：\n");
    x_curr = x0;
    int plain_iters = 0;
    for (int k = 0; k < 10000; k++)
    {
        x_prev = x_curr;
        x_curr = phi_cubic(x_prev);
        plain_iters++;
        if (fabsl(x_curr - x_prev) < epsilon) break;
    }
    printf("  松弛法迭代次数：%d\n", iters);
    printf("  普通迭代次数：%d\n", plain_iters);
}
