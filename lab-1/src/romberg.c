#include "romberg.h"
#include <stdio.h>
#include <math.h>

long double romberg_integrate(RombergIntegrandFunc f, long double a, long double b,
                               long double epsilon, int *iterations)
{
    long double T[ROMBERG_MAX_K + 1][ROMBERG_MAX_K + 1];
    int k;

    /* 初始化 T[0][0] */
    T[0][0] = (b - a) / 2.0L * (f(a) + f(b));

    for (k = 1; k <= ROMBERG_MAX_K; k++)
    {
        /* 4. 按复化梯形公式计算 T[0][k] */
        long double temp = 0.0L;
        long double range = (b - a);
        for (int i = 1; i <= (1 << (k - 1)); i++)
        {
            temp += f(a + (2 * i - 1) * (range / (1 << k)));
        }
        T[0][k] = (T[0][k - 1] + range / (1 << (k - 1)) * temp) / 2.0L;

        /* 5. 计算第 k 行元素 */
        for (int m = 1; m <= k; m++)
        {
            long double four_m = powl(4.0L, (long double)m);
            T[m][k - m] = (four_m * T[m - 1][k - m + 1] - T[m - 1][k - m]) / (four_m - 1);
        }

        /* 6. 精度控制 */
        if (fabsl(T[k][0] - T[k - 1][0]) < epsilon)
        {
            if (iterations) *iterations = k;
            return T[k][0];
        }
    }

    if (iterations) *iterations = k;
    return T[k - 1][0];
}

/* 被积函数: f(x) = x * sqrt(x) = x^(3/2) */
static long double xsqrtx_func(long double x)
{
    return x * sqrtl(x);
}

void romberg_demo(void)
{
    printf("=== 问题七：Romberg求积法 ===\n\n");
    printf("计算积分: I = ∫₀¹ x^(3/2) dx\n\n");

    long double a = 0.0L;
    long double b = 1.0L;
    long double epsilon = 1e-6L;

    printf("积分区间: [%.1Lf, %.1Lf]\n", a, b);
    printf("精度要求: ε = %.10Lf\n\n", epsilon);

    /* 构造 Romberg 表格并逐步显示 */
    long double T[ROMBERG_MAX_K + 1][ROMBERG_MAX_K + 1];
    T[0][0] = (b - a) / 2.0L * (xsqrtx_func(a) + xsqrtx_func(b));

    printf("  k   T_0(k)      T_1(k)      T_2(k)      T_3(k)      T_4(k)      T_5(k)\n");
    printf("  0   %.6Lf\n", T[0][0]);

    int k;
    for (k = 1; k <= ROMBERG_MAX_K; k++)
    {
        long double temp = 0.0L;
        for (int i = 1; i <= (1 << (k - 1)); i++)
        {
            temp += xsqrtx_func(a + (2.0L * i - 1) * ((b - a) / (1 << k)));
        }
        T[0][k] = (T[0][k - 1] + ((b - a) / (1 << (k - 1))) * temp) / 2.0L;

        for (int m = 1; m <= k; m++)
        {
            long double four_m = powl(4.0L, (long double)m);
            T[m][k - m] = (four_m * T[m - 1][k - m + 1] - T[m - 1][k - m]) / (four_m - 1);
        }

        printf("  %d   ", k);
        for (int i = 0; i <= k; i++)
        {
            printf("%.6Lf  ", T[i][k - i]);
        }
        printf("\n");

        if (fabsl(T[k][0] - T[k - 1][0]) < epsilon)
        {
            break;
        }
    }

    printf("\n达到要求精度的积分结果：%.6Lf\n", T[k][0]);

    /* 真实值 = 2/5 = 0.4 */
    long double true_val = 0.4L;
    printf("真实值 2/5 = %.6Lf\n", true_val);
    printf("误差 = %.10Lf\n", fabsl(T[k][0] - true_val));
}
