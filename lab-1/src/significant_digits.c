#include "significant_digits.h"
#include <stdio.h>
#include <math.h>

long double sig_func_1(long double x)
{
    return sqrtl(x) * (sqrtl(x + 1) - sqrtl(x));
}

long double sig_func_2(long double x)
{
    return sqrtl(x) / (sqrtl(x + 1) + sqrtl(x));
}

void significant_digits_demo(void)
{
    printf("=== 问题一：有效数字丢失现象 ===\n\n");
    printf("%-18s %-25s %-25s\n", "x", "f1(x)", "f2(x)");
    printf("-------------------------------------------------------------------------\n");

    long double x = 1.0L;
    for (int i = 0; i <= 15; i++)
    {
        long double f1 = sig_func_1(x);
        long double f2 = sig_func_2(x);
        printf("%-18.0Lf %-25.18Lf %-25.18Lf\n", x, f1, f2);
        x *= 10.0L;
    }

    /* 当 x = 10^15 时，展示详细的中间计算结果 */
    printf("\n--- x = 1e15 时的详细分析 ---\n");
    x = 1e15L;
    long double sqrt_x = sqrtl(x);
    long double sqrt_x_plus_one = sqrtl(x + 1);
    long double difference = sqrt_x_plus_one - sqrt_x;
    long double sum = sqrt_x + sqrt_x_plus_one;

    printf("sqrt(x+1) = %.18Lf\n", sqrt_x_plus_one);
    printf("sqrt(x)   = %.18Lf\n", sqrt_x);
    printf("diff      = %.18Lf\n", difference);
    printf("sum       = %.18Lf\n", sum);
    printf("\nf1(x) = sqrt(x) * diff = %.18Lf\n", sqrt_x * difference);
    printf("f2(x) = sqrt(x) / sum = %.18Lf\n", sqrt_x / sum);
    printf("\n结论：f1(x) 中的两个相近数相减导致有效数字丢失，f2(x) 结果更精确\n");
}
