#include "gauss_elim.h"
#include "common.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ==================== 内部辅助函数 ==================== */

/* 交换行 ik 和行 k */
static void swap_rows(int n, long double *A, long double *b, int ik, int k)
{
    if (ik == k) return;
    for (int j = 0; j < n; j++)
    {
        long double temp = MAT(A, n, ik, j);
        MAT(A, n, ik, j) = MAT(A, n, k, j);
        MAT(A, n, k, j) = temp;
    }
    long double temp = b[ik];
    b[ik] = b[k];
    b[k] = temp;
}

/* 交换列 jk 和列 k，并更新列映射 d */
static void swap_cols(int n, long double *A, int *d, int jk, int k)
{
    if (jk == k) return;
    for (int i = 0; i < n; i++)
    {
        long double temp = MAT(A, n, i, jk);
        MAT(A, n, i, jk) = MAT(A, n, i, k);
        MAT(A, n, i, k) = temp;
    }
    int temp_d = d[jk];
    d[jk] = d[k];
    d[k] = temp_d;
}

/* 对第 k 步执行消元（假定主元已选好并换到 (k,k) 位置） */
static void eliminate(int n, long double *A, long double *b, int k)
{
    for (int i = k + 1; i < n; i++)
    {
        long double T = MAT(A, n, i, k) / MAT(A, n, k, k);
        b[i] -= T * b[k];
        for (int j = k + 1; j < n; j++)
        {
            MAT(A, n, i, j) -= T * MAT(A, n, k, j);
        }
        /* 显式置零下三角元素，保证消元后矩阵干净 */
        MAT(A, n, i, k) = 0.0L;
    }
}

/* 回代求解上三角方程组，结果写入 x */
static int back_substitute(int n, const long double *A, const long double *b,
                           long double *x, long double epsilon)
{
    if (fabsl(MAT(A, n, n - 1, n - 1)) < epsilon)
        return NUM_ERR_SING;

    for (int i = n - 1; i >= 0; i--)
    {
        long double sum = 0.0L;
        for (int j = i + 1; j < n; j++)
            sum += MAT(A, n, i, j) * x[j];
        if (fabsl(MAT(A, n, i, i)) < epsilon)
            return NUM_ERR_SING;
        x[i] = (b[i] - sum) / MAT(A, n, i, i);
    }
    return NUM_SUCCESS;
}

/* 回代后根据列映射 d 恢复原始变量顺序 */
static void reorder_solution(int n, const long double *Z, long double *x, const int *d)
{
    for (int j = 0; j < n; j++)
        x[d[j]] = Z[j];
}

/* ==================== 顺序高斯消去法 ==================== */

int gauss_sequential(int n, long double *A, long double *b,
                     long double *x, long double epsilon)
{
    /* 消元 */
    for (int k = 0; k < n - 1; k++)
    {
        if (fabsl(MAT(A, n, k, k)) < epsilon)
            return NUM_ERR_SING;
        eliminate(n, A, b, k);
    }

    /* 回代 */
    return back_substitute(n, A, b, x, epsilon);
}

/* ==================== 列主元高斯消去法 ==================== */

int gauss_column_pivot(int n, long double *A, long double *b,
                       long double *x, long double epsilon)
{
    for (int k = 0; k < n - 1; k++)
    {
        /* 选列主元 */
        int ik = k;
        long double max_val = fabsl(MAT(A, n, k, k));
        for (int i = k + 1; i < n; i++)
        {
            if (fabsl(MAT(A, n, i, k)) > max_val)
            {
                ik = i;
                max_val = fabsl(MAT(A, n, i, k));
            }
        }

        if (max_val < epsilon)
            return NUM_ERR_SING;

        swap_rows(n, A, b, ik, k);
        eliminate(n, A, b, k);
    }

    return back_substitute(n, A, b, x, epsilon);
}

/* ==================== 全主元高斯消去法 ==================== */

int gauss_full_pivot(int n, long double *A, long double *b,
                     long double *x, long double epsilon)
{
    int *d = (int *)malloc(n * sizeof(int));
    if (!d) return NUM_ERR_SING;
    for (int i = 0; i < n; i++) d[i] = i;

    for (int k = 0; k < n - 1; k++)
    {
        /* 选全主元 */
        int ik = k, jk = k;
        long double max_val = 0.0L;
        for (int i = k; i < n; i++)
        {
            for (int j = k; j < n; j++)
            {
                long double v = fabsl(MAT(A, n, i, j));
                if (v > max_val)
                {
                    ik = i;
                    jk = j;
                    max_val = v;
                }
            }
        }

        if (max_val < epsilon)
        {
            free(d);
            return NUM_ERR_SING;
        }

        swap_rows(n, A, b, ik, k);
        swap_cols(n, A, d, jk, k);
        eliminate(n, A, b, k);
    }

    /* 回代 */
    long double *Z = (long double *)malloc(n * sizeof(long double));
    if (!Z) { free(d); return NUM_ERR_SING; }

    int ret = back_substitute(n, A, b, Z, epsilon);
    if (ret == NUM_SUCCESS)
        reorder_solution(n, Z, x, d);

    free(Z);
    free(d);
    return ret;
}

/* ==================== 辅助打印函数 ==================== */

static void print_matrix(int n, const long double *A, const long double *b)
{
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
            printf("%10.4Lf ", MAT(A, n, i, j));
        printf(" | %10.4Lf\n", b[i]);
    }
}

static void print_solution(int n, const long double *x)
{
    for (int i = 0; i < n; i++)
        printf("x%d = %.10Lf  ", i + 1, x[i]);
    printf("\n");
}

/* ==================== 演示函数 ==================== */

void gauss_sequential_demo(void)
{
    printf("=== 问题一：顺序高斯消去法 ===\n\n");

    long double A[] = {2, 1, 1,
                       4, 3, -1,
                       8, 1, 2};
    long double b[] = {4, 6, 11};
    int n = 3;
    long double x[3];
    long double epsilon = 1e-12L;

    printf("系数矩阵 A 和右端项 b：\n");
    print_matrix(n, A, b);

    long double A2[9], b2[3];
    memcpy(A2, A, sizeof(A));
    memcpy(b2, b, sizeof(b));

    int ret = gauss_sequential(n, A2, b2, x, epsilon);

    if (ret == NUM_SUCCESS)
    {
        printf("\n消元后的上三角矩阵：\n");
        print_matrix(n, A2, b2);
        printf("\n求解结果：\n");
        print_solution(n, x);
    }
    else
    {
        printf("求解失败：矩阵奇异\n");
    }
}

void gauss_column_pivot_demo(void)
{
    printf("=== 问题二：列主元高斯消去法 ===\n\n");

    long double A[] = {0, 2, 1,
                       1, 1, 2,
                       2, 1, 1};
    long double b[] = {5, 7, 4};
    int n = 3;
    long double x[3];
    long double epsilon = 1e-12L;

    printf("系数矩阵 A 和右端项 b：\n");
    print_matrix(n, A, b);
    printf("\n注意：a[0][0] = 0，顺序消去法将失败，列主元法通过交换行解决\n");

    long double A2[9], b2[3];
    memcpy(A2, A, sizeof(A));
    memcpy(b2, b, sizeof(b));

    int ret = gauss_column_pivot(n, A2, b2, x, epsilon);

    if (ret == NUM_SUCCESS)
    {
        printf("\n消元后的上三角矩阵：\n");
        print_matrix(n, A2, b2);
        printf("\n求解结果：\n");
        print_solution(n, x);
    }
    else
    {
        printf("求解失败：矩阵奇异\n");
    }
}

void gauss_full_pivot_demo(void)
{
    printf("=== 问题三：全主元高斯消去法 ===\n\n");

    long double A[] = {0, 3, 1,
                       2, 1, 0,
                       1, 0, 2};
    long double b[] = {5, 3, 5};
    int n = 3;
    long double x[3];
    long double epsilon = 1e-12L;

    printf("系数矩阵 A 和右端项 b：\n");
    print_matrix(n, A, b);
    printf("\n注意：全主元法同时选行列主元，数值稳定性最好\n");

    long double A2[9], b2[3];
    memcpy(A2, A, sizeof(A));
    memcpy(b2, b, sizeof(b));

    int ret = gauss_full_pivot(n, A2, b2, x, epsilon);

    if (ret == NUM_SUCCESS)
    {
        printf("\n消元后的上三角矩阵：\n");
        print_matrix(n, A2, b2);
        printf("\n求解结果：\n");
        print_solution(n, x);
    }
    else
    {
        printf("求解失败：矩阵奇异\n");
    }
}
