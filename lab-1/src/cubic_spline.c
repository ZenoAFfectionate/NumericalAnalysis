#include "cubic_spline.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

long double cubic_spline_interpolate(int n, const long double *x_arr,
                                      const long double *y_arr,
                                      int bc_type, long double m0, long double mn,
                                      long double xx)
{
    /* 2. 计算 h_i */
    long double *h_arr = (long double *)malloc((n - 1) * sizeof(long double));
    if (!h_arr) return 0.0L;
    for (int i = 0; i <= n - 2; i++)
    {
        h_arr[i] = x_arr[i + 1] - x_arr[i];
    }

    /* 3. 计算 alpha_i 和 beta_i */
    long double *al = (long double *)malloc(n * sizeof(long double));
    long double *be = (long double *)malloc(n * sizeof(long double));
    if (!al || !be) { free(h_arr); free(al); free(be); return 0.0L; }

    if (bc_type == 1)
    {
        /* 第一类边界条件 */
        al[0] = 0.0L;
        be[0] = 2.0L * m0;
        al[n - 1] = 1.0L;
        be[n - 1] = 2.0L * mn;
    }
    else
    {
        /* 第二类边界条件 */
        al[0] = 1.0L;
        be[0] = 3.0L / h_arr[0] * (y_arr[1] - y_arr[0]);
        al[n - 1] = 0.0L;
        be[n - 1] = 3.0L / h_arr[n - 2] * (y_arr[n - 1] - y_arr[n - 2]);
    }

    for (int i = 1; i <= n - 2; i++)
    {
        al[i] = h_arr[i - 1] / (h_arr[i - 1] + h_arr[i]);
        be[i] = 3.0L * ((1.0L - al[i]) / h_arr[i - 1] * (y_arr[i] - y_arr[i - 1]) +
                         al[i] / h_arr[i] * (y_arr[i + 1] - y_arr[i]));
    }

    /* 4. 计算 a_i 与 b_i（追赶法） */
    long double *a_arr = (long double *)malloc(n * sizeof(long double));
    long double *b_arr = (long double *)malloc(n * sizeof(long double));
    if (!a_arr || !b_arr) { free(h_arr); free(al); free(be); free(a_arr); free(b_arr); return 0.0L; }

    a_arr[0] = -(al[0] / 2.0L);
    b_arr[0] = be[0] / 2.0L;

    for (int i = 1; i <= n - 1; i++)
    {
        long double denom = 2.0L + (1.0L - al[i]) * a_arr[i - 1];
        a_arr[i] = -(al[i] / denom);
        b_arr[i] = (be[i] - (1.0L - al[i]) * b_arr[i - 1]) / denom;
    }

    /* 5. 计算 m_i（回代） */
    long double *m_arr = (long double *)malloc(n * sizeof(long double));
    if (!m_arr) { free(h_arr); free(al); free(be); free(a_arr); free(b_arr); return 0.0L; }
    m_arr[n - 1] = b_arr[n - 1];
    for (int i = n - 2; i >= 0; i--)
    {
        m_arr[i] = a_arr[i] * m_arr[i + 1] + b_arr[i];
    }

    /* 6. 判断 xx 所在区间并求 s(xx) */
    long double yy = 0.0L;
    int found = 0;
    for (int i = 0; i <= n - 2; i++)
    {
        if (x_arr[i] <= xx && xx <= x_arr[i + 1])
        {
            long double hi = x_arr[i + 1] - x_arr[i];
            long double t1 = (xx - x_arr[i]) / hi;
            long double t2 = (xx - x_arr[i + 1]) / hi;

            long double term1 = (1.0L + 2.0L * t1) * t2 * t2 * y_arr[i];
            long double term2 = (3.0L - 2.0L * t1) * t1 * t1 * y_arr[i + 1];
            long double term3 = (xx - x_arr[i]) * t2 * t2 * m_arr[i];
            long double term4 = (xx - x_arr[i + 1]) * t1 * t1 * m_arr[i + 1];

            yy = term1 + term2 + term3 + term4;
            found = 1;
            break;
        }
    }

    /* xx 超出插值范围时，使用最近的端点区间外推 */
    if (!found)
    {
        int i = (xx < x_arr[0]) ? 0 : n - 2;
        long double hi = x_arr[i + 1] - x_arr[i];
        long double t1 = (xx - x_arr[i]) / hi;
        long double t2 = (xx - x_arr[i + 1]) / hi;

        long double term1 = (1.0L + 2.0L * t1) * t2 * t2 * y_arr[i];
        long double term2 = (3.0L - 2.0L * t1) * t1 * t1 * y_arr[i + 1];
        long double term3 = (xx - x_arr[i]) * t2 * t2 * m_arr[i];
        long double term4 = (xx - x_arr[i + 1]) * t1 * t1 * m_arr[i + 1];

        yy = term1 + term2 + term3 + term4;
    }

    free(h_arr);
    free(al);
    free(be);
    free(a_arr);
    free(b_arr);
    free(m_arr);

    return yy;
}

void cubic_spline_demo(const char *data_file, long double xx)
{
    printf("=== 问题四：三次样条插值 ===\n\n");

    FILE *fp = fopen(data_file, "r");
    if (!fp)
    {
        printf("错误：无法打开数据文件 %s\n", data_file);
        return;
    }

    int n, bc_type;
    if (fscanf(fp, "%d %d", &n, &bc_type) != 2)
    {
        printf("错误：读取结点数和边界条件类型失败\n");
        fclose(fp);
        return;
    }

    long double m0 = 0.0L, mn = 0.0L;
    if (bc_type == 1)
    {
        if (fscanf(fp, "%Lf %Lf", &m0, &mn) != 2)
        {
            printf("错误：读取边界条件参数失败\n");
            fclose(fp);
            return;
        }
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
    printf("边界条件类型 = %d%s\n", bc_type,
           bc_type == 1 ? "（第一类：给定端点微商）" : "（第二类：自然样条）");
    if (bc_type == 1)
    {
        printf("m_0 = %.4Lf, m_n = %.4Lf\n", m0, mn);
    }
    printf("待近似值 xx = %.4Lf\n", xx);
    printf("插值结点：\n");
    for (int i = 0; i < n; i++)
    {
        printf("  x[%d] = %.4Lf, y[%d] = %.4Lf\n", i, x_arr[i], i, y_arr[i]);
    }

    long double yy = cubic_spline_interpolate(n, x_arr, y_arr, bc_type, m0, mn, xx);
    printf("\n三次样条插值结果: yy = %.6Lf\n", yy);

    free(x_arr);
    free(y_arr);
}
