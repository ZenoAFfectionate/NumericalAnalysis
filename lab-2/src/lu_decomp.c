#include "lu_decomp.h"
#include "common.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/**
 * LU 分解（Doolittle 分解）：A = L * U
 *
 * 原位分解策略：
 *   - 上三角部分存储 U 的元素
 *   - 严格下三角部分存储 L 的元素（对角线 L[i][i]=1 不显式存储）
 *   - 只在需要输出 L/U 时才额外分配内存拷贝
 */
int lu_decompose(int n, long double *A, long double *b,
                 long double *x, long double *L, long double *U,
                 long double epsilon)
{
    /* 原位 LU 分解 */
    for (int k = 0; k < n; k++)
    {
        /* 计算 U 的第 k 行：U[k][j] = A[k][j] - Σ_{m=0}^{k-1} L[k][m]*U[m][j] */
        for (int j = k; j < n; j++)
        {
            long double sum = 0.0L;
            for (int m = 0; m < k; m++)
                sum += MAT(A, n, k, m) * MAT(A, n, m, j);
            MAT(A, n, k, j) -= sum;
        }

        if (fabsl(MAT(A, n, k, k)) < epsilon)
            return NUM_ERR_SING;

        /* 计算 L 的第 k 列：L[i][k] = (A[i][k] - Σ_{m=0}^{k-1} L[i][m]*U[m][k]) / U[k][k] */
        for (int i = k + 1; i < n; i++)
        {
            long double sum = 0.0L;
            for (int m = 0; m < k; m++)
                sum += MAT(A, n, i, m) * MAT(A, n, m, k);
            MAT(A, n, i, k) = (MAT(A, n, i, k) - sum) / MAT(A, n, k, k);
        }
    }

    /* 如果需要输出 L 和 U，从原位分解结果中提取 */
    if (L)
    {
        for (int i = 0; i < n * n; i++) L[i] = 0.0L;
        for (int i = 0; i < n; i++)
        {
            MAT(L, n, i, i) = 1.0L;
            for (int j = 0; j < i; j++)
                MAT(L, n, i, j) = MAT(A, n, i, j);
        }
    }
    if (U)
    {
        for (int i = 0; i < n * n; i++) U[i] = 0.0L;
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++)
                MAT(U, n, i, j) = MAT(A, n, i, j);
    }

    /* 解 LY = b（前代） */
    long double *y = (long double *)malloc(n * sizeof(long double));
    if (!y) return NUM_ERR_SING;

    for (int i = 0; i < n; i++)
    {
        long double sum = 0.0L;
        for (int j = 0; j < i; j++)
            sum += MAT(A, n, i, j) * y[j];  /* L[i][j] 存在 A 的下三角 */
        y[i] = b[i] - sum;
    }

    /* 解 UX = Y（回代） */
    if (fabsl(MAT(A, n, n - 1, n - 1)) < epsilon)
    {
        free(y);
        return NUM_ERR_SING;
    }

    x[n - 1] = y[n - 1] / MAT(A, n, n - 1, n - 1);
    for (int i = n - 2; i >= 0; i--)
    {
        long double sum = 0.0L;
        for (int j = i + 1; j < n; j++)
            sum += MAT(A, n, i, j) * x[j];  /* U[i][j] 存在 A 的上三角 */
        if (fabsl(MAT(A, n, i, i)) < epsilon)
        {
            free(y);
            return NUM_ERR_SING;
        }
        x[i] = (y[i] - sum) / MAT(A, n, i, i);
    }

    free(y);
    return NUM_SUCCESS;
}

void lu_decomp_demo(void)
{
    printf("=== 问题四：LU直接分解法 ===\n\n");

    long double A[] = {2, 1, 1,
                       4, 3, -1,
                       8, 1, 2};
    long double b[] = {4, 6, 11};
    int n = 3;
    long double x[3];
    long double L[9], U[9];
    long double epsilon = 1e-12L;

    printf("系数矩阵 A 和右端项 b：\n");
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
            printf("%10.4Lf ", MAT(A, n, i, j));
        printf(" | %10.4Lf\n", b[i]);
    }

    long double A2[9], b2[3];
    memcpy(A2, A, sizeof(A));
    memcpy(b2, b, sizeof(b));

    int ret = lu_decompose(n, A2, b2, x, L, U, epsilon);

    if (ret == NUM_SUCCESS)
    {
        printf("\n分解结果：\n");
        printf("L 矩阵：                U 矩阵：\n");
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
                printf("%8.4Lf ", MAT(L, n, i, j));
            printf("    ");
            for (int j = 0; j < n; j++)
                printf("%8.4Lf ", MAT(U, n, i, j));
            printf("\n");
        }

        /* 验证 L*U = A */
        printf("\n验证 L*U = A：\n");
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                long double sum = 0.0L;
                for (int k = 0; k < n; k++)
                    sum += MAT(L, n, i, k) * MAT(U, n, k, j);
                printf("%8.4Lf ", sum);
            }
            printf("\n");
        }

        printf("\n求解结果：\n");
        for (int i = 0; i < n; i++)
            printf("x%d = %.10Lf  ", i + 1, x[i]);
        printf("\n");
    }
    else
    {
        printf("求解失败：分解失败\n");
    }
}
