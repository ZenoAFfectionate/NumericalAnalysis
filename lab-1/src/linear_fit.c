#include "linear_fit.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

LinearFitResult linear_fit(int n, const long double *x_arr, const long double *y_arr)
{
    LinearFitResult result;
    long double s_x = 0.0L, s_y = 0.0L, s_xx = 0.0L, s_xy = 0.0L;

    for (int i = 0; i < n; i++)
    {
        s_x += x_arr[i];
        s_y += y_arr[i];
        s_xx += x_arr[i] * x_arr[i];
        s_xy += x_arr[i] * y_arr[i];
    }

    long double denom = n * s_xx - s_x * s_x;
    if (fabsl(denom) < 1e-30L)
    {
        result.a = 0.0L;
        result.b = 0.0L;
        return result;
    }
    result.a = (s_xx * s_y - s_x * s_xy) / denom;
    result.b = (n * s_xy - s_x * s_y) / denom;

    return result;
}

void linear_fit_demo(const char *data_file)
{
    printf("=== 问题五：单变量数据拟合 ===\n\n");

    FILE *fp = fopen(data_file, "r");
    if (!fp)
    {
        printf("错误：无法打开数据文件 %s\n", data_file);
        return;
    }

    int n;
    if (fscanf(fp, "%d", &n) != 1)
    {
        printf("错误：读取数据点数量失败\n");
        fclose(fp);
        return;
    }

    long double *x_arr = (long double *)malloc(n * sizeof(long double));
    long double *y_arr = (long double *)malloc(n * sizeof(long double));
    if (!x_arr || !y_arr)
    {
        printf("错误：内存分配失败\n");
        free(x_arr); free(y_arr); fclose(fp);
        return;
    }

    for (int i = 0; i < n; i++)
    {
        if (fscanf(fp, "%Lf %Lf", &x_arr[i], &y_arr[i]) != 2)
        {
            printf("错误：读取第 %d 个数据点失败\n", i);
            free(x_arr);
            free(y_arr);
            fclose(fp);
            return;
        }
    }
    fclose(fp);

    printf("数据点数量 n = %d\n", n);
    printf("数据点：\n");
    for (int i = 0; i < n; i++)
    {
        printf("  x[%d] = %.2Lf, y[%d] = %.2Lf\n", i, x_arr[i], i, y_arr[i]);
    }

    LinearFitResult result = linear_fit(n, x_arr, y_arr);
    printf("\n拟合结果：\n");
    printf("  截距 a = %.8Lf\n", result.a);
    printf("  斜率 b = %.8Lf\n", result.b);
    printf("  拟合函数：y = %.8Lf + %.8Lf * x\n", result.a, result.b);

    /* 计算残差平方和 */
    long double rss = 0.0L;
    for (int i = 0; i < n; i++)
    {
        long double predicted = result.a + result.b * x_arr[i];
        long double residual = y_arr[i] - predicted;
        rss += residual * residual;
    }
    printf("  残差平方和 RSS = %.10Lf\n", rss);

    free(x_arr);
    free(y_arr);
}
