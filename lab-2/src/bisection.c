#include "bisection.h"
#include "common.h"
#include <stdio.h>
#include <math.h>

/**
 * 对分法求根
 *
 * 改进点：
 * 1. 检查前置条件 f(a)*f(b) < 0
 * 2. 缓存 f(a) 避免每次迭代重复计算
 * 3. 增加最大迭代次数限制，防止无限循环
 */
long double bisection(RootFunc f, long double a, long double b,
                      long double delta, long double epsilon, int max_iter, int *iters)
{
    long double fa = f(a);
    long double fb = f(b);

    /* 前置条件检查：f(a) 与 f(b) 必须异号 */
    if (fa * fb >= 0.0L)
    {
        /* 特殊情况：f(a) 或 f(b) 本身就是根 */
        if (fabsl(fa) < delta) { if (iters) *iters = 0; return a; }
        if (fabsl(fb) < delta) { if (iters) *iters = 0; return b; }
        if (iters) *iters = 0;
        return (a + b) / 2.0L; /* 区间不合法，返回中点作为最佳估计 */
    }

    int k = 0;
    while (k < max_iter)
    {
        long double mid = (a + b) / 2.0L;

        if ((b - a) / 2.0L <= epsilon)
        {
            if (iters) *iters = k;
            return mid;
        }

        long double fmid = f(mid);

        if (fabsl(fmid) < delta)
        {
            if (iters) *iters = k;
            return mid;
        }

        /* 利用缓存的 fa 避免重复计算 f(a) */
        if (fa * fmid < 0.0L)
        {
            b = mid;
            /* fb = fmid; 不需要更新 fb，因为下一轮只用 fa */
        }
        else
        {
            a = mid;
            fa = fmid; /* 更新 fa 缓存 */
        }

        k++;
    }

    if (iters) *iters = max_iter;
    return (a + b) / 2.0L;
}

/* 测试函数：f(x) = x³ - 3x + 1 */
static long double f_cubic(long double x)
{
    return x * x * x - 3.0L * x + 1.0L;
}

void bisection_demo(void)
{
    printf("=== 问题八：对分法求根 ===\n\n");
    printf("求方程 x³ - 3x + 1 = 0 在 [0, 1] 内的实根\n\n");

    long double a = 0.0L, b = 1.0L;
    long double delta = 1e-10L;
    long double epsilon = 1e-10L;

    printf("区间: [%.1Lf, %.1Lf]\n", a, b);
    printf("f(0) = %.10Lf, f(1) = %.10Lf\n\n", f_cubic(a), f_cubic(b));

    /* 逐步显示迭代过程 */
    printf("迭代过程：\n");
    long double aa = a, bb = b;
    long double faa = f_cubic(aa);
    for (int k = 0; k < 30; k++)
    {
        long double mid = (aa + bb) / 2.0L;
        long double fmid = f_cubic(mid);
        printf("  第%2d次: [%.10Lf, %.10Lf], x = %.10Lf, f(x) = %.10Le\n",
               k + 1, aa, bb, mid, fmid);

        if (fabsl(fmid) < delta || (bb - aa) / 2.0L <= epsilon)
            break;

        if (faa * fmid < 0)
            bb = mid;
        else
        {
            aa = mid;
            faa = fmid;
        }
    }

    int iters = 0;
    long double root = bisection(f_cubic, a, b, delta, epsilon, 1000, &iters);

    printf("\n最终结果：x = %.15Lf\n", root);
    printf("f(x) = %.10Le\n", f_cubic(root));
    printf("迭代次数：%d\n", iters);
}
