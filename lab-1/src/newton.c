#include "newton.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

long double newton_interpolate(int n, const long double *x_arr,
                                const long double *y_arr, long double xx)
{
    long double *dd = (long double *)malloc(n * sizeof(long double));
    if (!dd) return 0.0L;
    long double w = 1.0L;
    dd[0] = y_arr[0];
    long double yy = y_arr[0];

    for (int k = 1; k < n; k++)
    {
        dd[k] = y_arr[k];
        for (int i = 0; i <= k - 1; i++)
        {
            dd[k] = (dd[i] - dd[k]) / (x_arr[i] - x_arr[k]);
        }
        w = w * (xx - x_arr[k - 1]);
        yy = yy + w * dd[k];
    }

    free(dd);
    return yy;
}

void newton_demo(const char *data_file, long double xx)
{
    printf("=== 问题三：Newton插值 ===\n\n");

    FILE *fp = fopen(data_file, "r");
    if (!fp)
    {
        printf("错误：无法打开数据文件 %s\n", data_file);
        return;
    }

    int n;
    if (fscanf(fp, "%d", &n) != 1)
    {
        printf("错误：读取结点数失败\n");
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
            printf("错误：读取第 %d 个结点数据失败\n", i);
            free(x_arr);
            free(y_arr);
            fclose(fp);
            return;
        }
    }
    fclose(fp);

    printf("插值结点数 n = %d\n", n);
    printf("待近似值 xx = %.8Lf\n", xx);
    printf("插值结点：\n");
    for (int i = 0; i < n; i++)
    {
        printf("  x[%d] = %.4Lf, y[%d] = %.8Lf\n", i, x_arr[i], i, y_arr[i]);
    }

    long double yy = newton_interpolate(n, x_arr, y_arr, xx);
    printf("\nNewton插值结果: yy = %.8Lf\n", yy);

    /* 对 sin 函数的测试，输出真实值和误差 */
    long double true_val = sinl(xx);
    printf("真实值 sin(%.2Lf) = %.8Lf\n", xx, true_val);
    printf("误差 = %.10Lf\n", fabsl(yy - true_val));

    free(x_arr);
    free(y_arr);
}
