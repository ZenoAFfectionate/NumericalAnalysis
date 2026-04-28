#include "adaptive_trapezoidal.h"
#include <stdio.h>
#include <math.h>

long double adaptive_trapezoidal(IntegrandFunc f, long double a, long double b,
                                  long double epsilon, int *iterations)
{
    long double h = (b - a) / 2.0L;
    long double T_0 = 0.0L;
    long double T_1 = (f(a) + f(b)) * h;
    int n = 1;
    int count = 0;

    while (fabsl(T_1 - T_0) >= 3.0L * epsilon)
    {
        T_0 = T_1;
        long double new_sum = 0.0L;
        long double sub_h = h / n;  /* 新增点的间距 */

        /* 计算细分引入的新函数值之和 */
        for (int k = 1; k <= n; k++)
        {
            new_sum += f(a + (2 * k - 1) * sub_h);
        }

        /* 更新积分近似值 */
        T_1 = T_0 / 2.0L + new_sum * sub_h;

        n = 2 * n;
        count++;
    }

    if (iterations) *iterations = count;
    return T_1;
}

/* 被积函数: f(x) = sin(x)/x, f(0) = 1 */
static long double sinc_func(long double x)
{
    if (fabsl(x) < 1e-30L) return 1.0L;
    return sinl(x) / x;
}

void adaptive_trapezoidal_demo(void)
{
    printf("=== 问题六：自动选取步长梯形法 ===\n\n");
    printf("计算积分: I = ∫₀¹ sin(x)/x dx\n\n");

    long double a = 0.0L;
    long double b = 1.0L;
    long double epsilon = 1e-8L;

    printf("积分区间: [%.1Lf, %.1Lf]\n", a, b);
    printf("精度要求: ε = %.10Lf\n", epsilon);

    /* 逐步显示迭代过程 */
    long double h = (b - a) / 2.0L;
    long double T_0 = 0.0L;
    long double T_1 = (sinc_func(a) + sinc_func(b)) * h;
    int n = 1;
    int count = 0;

    printf("\n迭代过程：\n");
    printf("  第 0 次积分结果：%.7Lf\n", T_1);

    while (fabsl(T_1 - T_0) >= 3.0L * epsilon)
    {
        T_0 = T_1;
        long double new_sum = 0.0L;
        long double sub_h = h / n;
        for (int k = 1; k <= n; k++)
        {
            new_sum += sinc_func(a + (2 * k - 1) * sub_h);
        }
        T_1 = T_0 / 2.0L + new_sum * sub_h;
        n = 2 * n;
        count++;
        printf("  第 %d 次积分结果：%.7Lf\n", count, T_1);
    }

    printf("\n达到要求精度的积分结果：%.7Lf\n", T_1);
    printf("迭代次数：%d\n", count);
}
