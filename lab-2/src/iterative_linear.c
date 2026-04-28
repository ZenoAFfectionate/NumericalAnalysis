#include "iterative_linear.h"
#include "common.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/**
 * 迭代法核心思路：
 *   方程组第 i 行：a_{i1}x1 + ... + a_{ii}xi + ... + a_{in}xn = bi
 *   迭代格式：   xi = (bi - Σ_{j≠i} a_{ij}*xj) / a_{ii}
 *
 * 不需要显式构建迭代矩阵 B，直接从 A、b 计算即可。
 * 这节省 O(n²) 内存并减少一次矩阵乘法的开销。
 */

/* 检查对角元是否为0，并预计算 1/a_{ii} */
static long double *compute_inv_diag(int n, const long double *A, long double epsilon)
{
    long double *inv_d = (long double *)malloc(n * sizeof(long double));
    if (!inv_d) return NULL;
    for (int i = 0; i < n; i++)
    {
        if (fabsl(MAT(A, n, i, i)) < epsilon)
        {
            free(inv_d);
            return NULL;
        }
        inv_d[i] = 1.0L / MAT(A, n, i, i);
    }
    return inv_d;
}

/* 计算 x[i] = (b[i] - Σ_{j≠i} A[i][j]*x[j]) / A[i][i] 的一次 Jacobi 更新 */
static long double jacobi_update(int n, const long double *A, const long double *b,
                                  const long double *x_old, int i, long double inv_di)
{
    long double sum = b[i];
    for (int j = 0; j < n; j++)
    {
        if (j != i) sum -= MAT(A, n, i, j) * x_old[j];
    }
    return sum * inv_di;
}

/* ==================== Jacobi迭代法 ==================== */

int jacobi_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters)
{
    long double *inv_d = compute_inv_diag(n, A, epsilon);
    if (!inv_d) return NUM_ERR_SING;

    long double *x_old = (long double *)malloc(n * sizeof(long double));
    if (!x_old) { free(inv_d); return NUM_ERR_SING; }

    /* 初始化 */
    for (int i = 0; i < n; i++)
    {
        x[i] = y0[i];
        x_old[i] = y0[i];
    }

    int k = 0;
    while (k < max_iter)
    {
        /* Jacobi: 使用上一步的 x_old 计算所有新值 */
        for (int i = 0; i < n; i++)
            x[i] = jacobi_update(n, A, b, x_old, i, inv_d[i]);

        /* 计算差向量的 2-范数 */
        long double dist = 0.0L;
        for (int i = 0; i < n; i++)
        {
            long double d = x[i] - x_old[i];
            dist += d * d;
        }

        if (sqrtl(dist) < epsilon)
        {
            if (iters) *iters = k + 1;
            free(inv_d); free(x_old);
            return NUM_SUCCESS;
        }

        k++;
        for (int i = 0; i < n; i++)
            x_old[i] = x[i];
    }

    if (iters) *iters = max_iter;
    free(inv_d); free(x_old);
    return NUM_ERR_CONV; /* 未收敛 */
}

/* ==================== Gauss-Seidel迭代法 ==================== */

int seidel_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters)
{
    long double *inv_d = compute_inv_diag(n, A, epsilon);
    if (!inv_d) return NUM_ERR_SING;

    long double *x_old = (long double *)malloc(n * sizeof(long double));
    if (!x_old) { free(inv_d); return NUM_ERR_SING; }

    for (int i = 0; i < n; i++)
    {
        x[i] = y0[i];
        x_old[i] = y0[i];
    }

    int k = 0;
    while (k < max_iter)
    {
        /* Seidel: 使用最新的 x 值（即时更新） */
        for (int i = 0; i < n; i++)
        {
            long double sum = b[i];
            for (int j = 0; j < n; j++)
            {
                if (j != i) sum -= MAT(A, n, i, j) * x[j];
            }
            x[i] = sum * inv_d[i];
        }

        long double dist = 0.0L;
        for (int i = 0; i < n; i++)
        {
            long double d = x[i] - x_old[i];
            dist += d * d;
        }

        if (sqrtl(dist) < epsilon)
        {
            if (iters) *iters = k + 1;
            free(inv_d); free(x_old);
            return NUM_SUCCESS;
        }

        k++;
        for (int i = 0; i < n; i++)
            x_old[i] = x[i];
    }

    if (iters) *iters = max_iter;
    free(inv_d); free(x_old);
    return NUM_ERR_CONV;
}

/* ==================== 松弛迭代法（SOR） ==================== */

int sor_iter(int n, const long double *A, const long double *b,
             const long double *y0, long double *x,
             long double omega, long double epsilon,
             int max_iter, int *iters)
{
    long double *inv_d = compute_inv_diag(n, A, epsilon);
    if (!inv_d) return NUM_ERR_SING;

    long double *x_old = (long double *)malloc(n * sizeof(long double));
    if (!x_old) { free(inv_d); return NUM_ERR_SING; }

    for (int i = 0; i < n; i++)
    {
        x[i] = y0[i];
        x_old[i] = y0[i];
    }

    int k = 0;
    while (k < max_iter)
    {
        /* SOR: x_new = (1-ω)*x_old + ω * Seidel_update */
        for (int i = 0; i < n; i++)
        {
            long double sum = b[i];
            for (int j = 0; j < n; j++)
            {
                if (j != i) sum -= MAT(A, n, i, j) * x[j];
            }
            long double seidel_val = sum * inv_d[i];
            x[i] = (1.0L - omega) * x[i] + omega * seidel_val;
        }

        long double dist = 0.0L;
        for (int i = 0; i < n; i++)
        {
            long double d = x[i] - x_old[i];
            dist += d * d;
        }

        if (sqrtl(dist) < epsilon)
        {
            if (iters) *iters = k + 1;
            free(inv_d); free(x_old);
            return NUM_SUCCESS;
        }

        k++;
        for (int i = 0; i < n; i++)
            x_old[i] = x[i];
    }

    if (iters) *iters = max_iter;
    free(inv_d); free(x_old);
    return NUM_ERR_CONV;
}

/* ==================== 演示函数 ==================== */

static void print_iter_result(const char *name, int n, const long double *x,
                              int iters, int ret)
{
    printf("%s：\n", name);
    if (ret == NUM_SUCCESS)
    {
        for (int i = 0; i < n; i++)
            printf("  x%d = %.10Lf", i + 1, x[i]);
        printf("\n  迭代次数：%d\n", iters);
    }
    else
    {
        printf("  未收敛\n");
    }
}

void jacobi_demo(void)
{
    printf("=== 问题五：Jacobi迭代算法 ===\n\n");

    long double A[] = {10, -1, -2,
                       -1, 10, -2,
                       -1, -1, 5};
    long double b[] = {7.2, 8.3, 4.2};
    long double y0[] = {0, 0, 0};
    int n = 3;
    long double x[3];
    int iters = 0;

    printf("系数矩阵 A 和右端项 b：\n");
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
            printf("%8.4Lf ", MAT(A, n, i, j));
        printf(" | %8.4Lf\n", b[i]);
    }
    printf("\n初始向量：[0, 0, 0]，精度：1e-6\n\n");

    /* 逐步显示前几次迭代 */
    printf("迭代过程：\n");
    long double inv_d[3];
    for (int i = 0; i < n; i++) inv_d[i] = 1.0L / MAT(A, n, i, i);
    long double xx[3] = {0, 0, 0}, yy[3] = {0, 0, 0};
    for (int k = 0; k < 10; k++)
    {
        for (int i = 0; i < n; i++)
            xx[i] = jacobi_update(n, A, b, yy, i, inv_d[i]);
        printf("  第%2d次: x = [%.8Lf, %.8Lf, %.8Lf]\n", k + 1, xx[0], xx[1], xx[2]);
        for (int i = 0; i < n; i++) yy[i] = xx[i];
    }

    /* 精确求解 */
    int ret = jacobi_iter(n, A, b, y0, x, 1e-6L, 1000, &iters);
    print_iter_result("最终结果", n, x, iters, ret);
}

void seidel_demo(void)
{
    printf("=== 问题六：Gauss-Seidel迭代算法 ===\n\n");

    long double A[] = {10, -1, -2,
                       -1, 10, -2,
                       -1, -1, 5};
    long double b[] = {7.2, 8.3, 4.2};
    long double y0[] = {0, 0, 0};
    int n = 3;
    long double x[3];
    int iters = 0;

    printf("系数矩阵同Jacobi，初始向量：[0, 0, 0]，精度：1e-6\n\n");

    int ret = seidel_iter(n, A, b, y0, x, 1e-6L, 1000, &iters);
    print_iter_result("Seidel迭代结果", n, x, iters, ret);

    /* 与Jacobi比较迭代次数 */
    long double x2[3];
    int iters_j = 0;
    jacobi_iter(n, A, b, y0, x2, 1e-6L, 1000, &iters_j);
    printf("\n对比：Jacobi迭代次数 = %d，Seidel迭代次数 = %d\n", iters_j, iters);
}

void sor_demo(void)
{
    printf("=== 问题七：松弛迭代算法（SOR） ===\n\n");

    long double A[] = {10, -1, -2,
                       -1, 10, -2,
                       -1, -1, 5};
    long double b[] = {7.2, 8.3, 4.2};
    long double y0[] = {0, 0, 0};
    int n = 3;
    long double x[3];
    int iters = 0;

    printf("松弛因子 ω = 1.5，精度：1e-6\n\n");

    int ret = sor_iter(n, A, b, y0, x, 1.5L, 1e-6L, 1000, &iters);
    print_iter_result("SOR(ω=1.5)结果", n, x, iters, ret);

    /* 测试不同 ω 值 */
    printf("\n不同松弛因子对比：\n");
    long double omegas[] = {0.5L, 0.8L, 1.0L, 1.2L, 1.5L, 1.8L};
    for (int i = 0; i < 6; i++)
    {
        long double xt[3];
        int it = 0;
        int r = sor_iter(n, A, b, y0, xt, omegas[i], 1e-6L, 1000, &it);
        printf("  ω=%.1f: 迭代次数=%d%s\n", (double)omegas[i], it,
               r != 0 ? " (未收敛)" : "");
    }
}
