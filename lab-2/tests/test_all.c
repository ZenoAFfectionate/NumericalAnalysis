/**
 * test_all.c - 数值计算实验二 全面测试
 *
 * 覆盖十个数值计算问题的完整测试
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "src/common.h"
#include "src/gauss_elim.h"
#include "src/lu_decomp.h"
#include "src/iterative_linear.h"
#include "src/bisection.h"
#include "src/relaxation_root.h"
#include "src/newton_root.h"

/* ==================== 测试框架 ==================== */

static int g_total = 0;
static int g_passed = 0;
static int g_failed = 0;

#define TOL_LOOSE  1e-4L
#define TOL_NORMAL 1e-8L
#define TOL_STRICT 1e-12L

#define ASSERT_TRUE(cond, msg) do { \
    g_total++; \
    if (cond) { g_passed++; } \
    else { g_failed++; printf("  FAIL [%d]: %s\n", g_total, msg); } \
} while(0)

#define ASSERT_APPROX(actual, expected, tol, msg) do { \
    g_total++; \
    long double _a = (actual), _e = (expected), _t = (tol); \
    if (fabsl(_a - _e) <= _t) { g_passed++; } \
    else { g_failed++; printf("  FAIL [%d]: %s (got %.12Le, want %.12Le, diff %.2Le)\n", \
           g_total, msg, _a, _e, fabsl(_a - _e)); } \
} while(0)

#define ASSERT_EQ(actual, expected, msg) do { \
    g_total++; \
    if ((actual) == (expected)) { g_passed++; } \
    else { g_failed++; printf("  FAIL [%d]: %s (got %d, want %d)\n", \
           g_total, msg, (int)(actual), (int)(expected)); } \
} while(0)

/* ==================== 测试用的函数 ==================== */

/* f(x) = x³ - 3x + 1 */
static long double f_cubic(long double x) { return x*x*x - 3.0L*x + 1.0L; }

/* f(x) = x² - 2 */
static long double f_sqrt2(long double x) { return x*x - 2.0L; }

/* f'(x) = 2x */
static long double df_linear2(long double x) { (void)x; return 2.0L*x; }

/* f(x) = x² - 10 */
static long double f_sqrt10(long double x) { return x*x - 10.0L; }

/* f(x) = sin(x) */
static long double f_sin(long double x) { return sinl(x); }
static long double df_cos(long double x) { return cosl(x); }

/* f(x) = e^x - 2 */
static long double f_exp2(long double x) { return expl(x) - 2.0L; }
static long double df_exp(long double x) { (void)x; return expl(x); }

/* φ(x) = (x³ + 1) / 3 */
static long double phi_cubic(long double x) { return (x*x*x + 1.0L) / 3.0L; }
static long double dphi_cubic(long double x) { return x*x; }

/* φ(x) = cos(x) - 固定点求 x = cos(x) */
static long double phi_cos(long double x) { return cosl(x); }
static long double dphi_neg_sin(long double x) { return -sinl(x); }

/* f(x) = cos(x) - x */
static long double f_cosx(long double x) { return cosl(x) - x; }

/* f(x) = x - e^(-x) */
static long double f_expneg(long double x) { return x - expl(-x); }
static long double df_expneg(long double x) { return 1.0L + expl(-x); }

/* ==================== 1. 顺序高斯消去法测试 ==================== */

static void test_gauss_sequential(void)
{
    printf("\n--- 1. 顺序高斯消去法 ---\n");
    long double eps = 1e-12L;

    /* 1.1 基本测试: 2x1+x2+x3=4, 4x1+3x2-x3=6, 8x1+x2+2x3=11 */
    {
        long double A[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b[] = {4, 6, 11};
        long double x[3];
        int ret = gauss_sequential(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "顺序高斯: 基本方程求解成功");
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "顺序高斯: x1=1");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "顺序高斯: x2=1");
        ASSERT_APPROX(x[2], 1.0L, TOL_NORMAL, "顺序高斯: x3=1");
    }

    /* 1.2 单位矩阵 */
    {
        long double A[] = {1,0,0, 0,1,0, 0,0,1};
        long double b[] = {3, 5, 7};
        long double x[3];
        int ret = gauss_sequential(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "顺序高斯: 单位矩阵求解");
        ASSERT_APPROX(x[0], 3.0L, TOL_STRICT, "顺序高斯: I*x, x1=3");
        ASSERT_APPROX(x[1], 5.0L, TOL_STRICT, "顺序高斯: I*x, x2=5");
        ASSERT_APPROX(x[2], 7.0L, TOL_STRICT, "顺序高斯: I*x, x3=7");
    }

    /* 1.3 2x2 方程组 */
    {
        long double A[] = {3, 1, 1, 2};
        long double b[] = {9, 8};
        long double x[2];
        int ret = gauss_sequential(2, A, b, x, eps);
        ASSERT_EQ(ret, 0, "顺序高斯: 2x2求解");
        /* 3x1+x2=9, x1+2x2=8 => x1=2, x2=3 */
        ASSERT_APPROX(x[0], 2.0L, TOL_NORMAL, "顺序高斯: 2x2, x1=2");
        ASSERT_APPROX(x[1], 3.0L, TOL_NORMAL, "顺序高斯: 2x2, x2=3");
    }

    /* 1.4 奇异矩阵 */
    {
        long double A[] = {1, 2, 2, 4};
        long double b[] = {3, 6};
        long double x[2];
        int ret = gauss_sequential(2, A, b, x, eps);
        ASSERT_EQ(ret, NUM_ERR_SING, "顺序高斯: 奇异矩阵应失败");
    }

    /* 1.5 对角矩阵 */
    {
        long double A[] = {2,0,0, 0,5,0, 0,0,3};
        long double b[] = {4, 10, 9};
        long double x[3];
        int ret = gauss_sequential(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "顺序高斯: 对角矩阵");
        ASSERT_APPROX(x[0], 2.0L, TOL_STRICT, "顺序高斯: 对角x1=2");
        ASSERT_APPROX(x[1], 2.0L, TOL_STRICT, "顺序高斯: 对角x2=2");
        ASSERT_APPROX(x[2], 3.0L, TOL_STRICT, "顺序高斯: 对角x3=3");
    }

    /* 1.6 4x4 系统 */
    {
        long double A[] = {1,1,1,1, 0,1,1,1, 0,0,1,1, 0,0,0,1};
        long double b[] = {10, 9, 7, 4};
        long double x[4];
        int ret = gauss_sequential(4, A, b, x, eps);
        ASSERT_EQ(ret, 0, "顺序高斯: 4x4上三角");
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "顺序高斯: 4x4 x1=1");
        ASSERT_APPROX(x[1], 2.0L, TOL_NORMAL, "顺序高斯: 4x4 x2=2");
        ASSERT_APPROX(x[2], 3.0L, TOL_NORMAL, "顺序高斯: 4x4 x3=3");
        ASSERT_APPROX(x[3], 4.0L, TOL_NORMAL, "顺序高斯: 4x4 x4=4");
    }

    /* 1.7 带小系数的方程 */
    {
        long double A[] = {1e-3L, 1, 1, 1};
        long double b[] = {1.001L, 2};
        long double x[2];
        /* 这个矩阵 a[0][0] 很小，顺序消去可能数值不稳定 */
        int ret = gauss_sequential(2, A, b, x, 1e-15L);
        /* 0.001*x1+x2=1.001, x1+x2=2 => x1=1, x2=1 */
        ASSERT_EQ(ret, 0, "顺序高斯: 小系数矩阵");
        ASSERT_APPROX(x[0], 1.0L, TOL_LOOSE, "顺序高斯: 小系数x1≈1");
        ASSERT_APPROX(x[1], 1.0L, TOL_LOOSE, "顺序高斯: 小系数x2≈1");
    }
}

/* ==================== 2. 列主元高斯消去法测试 ==================== */

static void test_gauss_column_pivot(void)
{
    printf("\n--- 2. 列主元高斯消去法 ---\n");
    long double eps = 1e-12L;

    /* 2.1 a[0][0]=0 的方程组 */
    {
        long double A[] = {0,2,1, 1,1,2, 2,1,1};
        long double b[] = {5, 7, 4};
        long double x[3];
        int ret = gauss_column_pivot(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "列主元: a[0][0]=0 求解");
        /* x1=0, x2=1, x3=3 (0*x1+2*x2+x3=5, x1+x2+2*x3=7, 2*x1+x2+x3=4) */
        ASSERT_APPROX(x[0], 0.0L, TOL_NORMAL, "列主元: x1=0");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "列主元: x2=1");
        ASSERT_APPROX(x[2], 3.0L, TOL_NORMAL, "列主元: x3=3");
    }

    /* 2.2 小对角元 */
    {
        long double A[] = {1e-10L, 1, 1, 1};
        long double b[] = {1.0L + 1e-10L, 2.0L};
        long double x[2];
        int ret = gauss_column_pivot(2, A, b, x, eps);
        ASSERT_EQ(ret, 0, "列主元: 小对角元");
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "列主元: 小对角x1=1");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "列主元: 小对角x2=1");
    }

    /* 2.3 与顺序法一致（不需换行时） */
    {
        long double A1[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b1[] = {4, 6, 11};
        long double x1[3];
        long double A2[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b2[] = {4, 6, 11};
        long double x2[3];
        gauss_sequential(3, A1, b1, x1, eps);
        gauss_column_pivot(3, A2, b2, x2, eps);
        ASSERT_APPROX(x1[0], x2[0], TOL_STRICT, "列主元=顺序: x1一致");
        ASSERT_APPROX(x1[1], x2[1], TOL_STRICT, "列主元=顺序: x2一致");
        ASSERT_APPROX(x1[2], x2[2], TOL_STRICT, "列主元=顺序: x3一致");
    }

    /* 2.4 奇异矩阵 */
    {
        long double A[] = {1, 2, 2, 4};
        long double b[] = {3, 6};
        long double x[2];
        int ret = gauss_column_pivot(2, A, b, x, eps);
        ASSERT_EQ(ret, NUM_ERR_SING, "列主元: 奇异矩阵应失败");
    }

    /* 2.5 Hilbert矩阵 3x3 (数值病态) */
    {
        long double A[] = {1.0L, 0.5L, 1.0L/3.0L,
                           0.5L, 1.0L/3.0L, 0.25L,
                           1.0L/3.0L, 0.25L, 0.2L};
        long double b[] = {1.0L + 0.5L + 1.0L/3.0L,
                           0.5L + 1.0L/3.0L + 0.25L,
                           1.0L/3.0L + 0.25L + 0.2L};
        /* 解为 x = [1, 1, 1] */
        long double x[3];
        int ret = gauss_column_pivot(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "列主元: Hilbert 3x3");
        ASSERT_APPROX(x[0], 1.0L, TOL_LOOSE, "列主元: Hilbert x1≈1");
        ASSERT_APPROX(x[1], 1.0L, TOL_LOOSE, "列主元: Hilbert x2≈1");
        ASSERT_APPROX(x[2], 1.0L, TOL_LOOSE, "列主元: Hilbert x3≈1");
    }

    /* 2.6 全0列 */
    {
        long double A[] = {0, 1, 0, 2};
        long double b[] = {1, 2};
        long double x[2];
        int ret = gauss_column_pivot(2, A, b, x, eps);
        ASSERT_EQ(ret, NUM_ERR_SING, "列主元: 全0列应失败");
    }
}

/* ==================== 3. 全主元高斯消去法测试 ==================== */

static void test_gauss_full_pivot(void)
{
    printf("\n--- 3. 全主元高斯消去法 ---\n");
    long double eps = 1e-12L;

    /* 3.1 基本测试 */
    {
        long double A[] = {0,3,1, 2,1,0, 1,0,2};
        long double b[] = {5, 3, 5};
        long double x[3];
        int ret = gauss_full_pivot(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "全主元: 基本方程求解");
        /* x1=1, x2=1, x3=2 */
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "全主元: x1=1");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "全主元: x2=1");
        ASSERT_APPROX(x[2], 2.0L, TOL_NORMAL, "全主元: x3=2");
    }

    /* 3.2 与列主元一致 */
    {
        long double A1[] = {0,2,1, 1,1,2, 2,1,1};
        long double b1[] = {5, 7, 4};
        long double x1[3];
        long double A2[] = {0,2,1, 1,1,2, 2,1,1};
        long double b2[] = {5, 7, 4};
        long double x2[3];
        gauss_column_pivot(3, A1, b1, x1, eps);
        gauss_full_pivot(3, A2, b2, x2, eps);
        ASSERT_APPROX(x1[0], x2[0], TOL_NORMAL, "全主元=列主元: x1一致");
        ASSERT_APPROX(x1[1], x2[1], TOL_NORMAL, "全主元=列主元: x2一致");
        ASSERT_APPROX(x1[2], x2[2], TOL_NORMAL, "全主元=列主元: x3一致");
    }

    /* 3.3 奇异矩阵 */
    {
        long double A[] = {1, 2, 2, 4};
        long double b[] = {3, 6};
        long double x[2];
        int ret = gauss_full_pivot(2, A, b, x, eps);
        ASSERT_EQ(ret, NUM_ERR_SING, "全主元: 奇异矩阵应失败");
    }

    /* 3.4 需要列交换的方程组 */
    {
        long double A[] = {0, 0, 1, 0, 1, 0, 1, 0, 0};
        long double b[] = {1, 2, 3};
        long double x[3];
        int ret = gauss_full_pivot(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "全主元: 需列交换");
        ASSERT_APPROX(x[0], 3.0L, TOL_NORMAL, "全主元: 列交换 x1=3");
        ASSERT_APPROX(x[1], 2.0L, TOL_NORMAL, "全主元: 列交换 x2=2");
        ASSERT_APPROX(x[2], 1.0L, TOL_NORMAL, "全主元: 列交换 x3=1");
    }

    /* 3.5 与顺序法一致（不需选主元时） */
    {
        long double A1[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b1[] = {4, 6, 11};
        long double x1[3];
        long double A2[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b2[] = {4, 6, 11};
        long double x2[3];
        gauss_sequential(3, A1, b1, x1, eps);
        gauss_full_pivot(3, A2, b2, x2, eps);
        ASSERT_APPROX(x1[0], x2[0], TOL_NORMAL, "全主元=顺序: x1一致");
        ASSERT_APPROX(x1[1], x2[1], TOL_NORMAL, "全主元=顺序: x2一致");
        ASSERT_APPROX(x1[2], x2[2], TOL_NORMAL, "全主元=顺序: x3一致");
    }

    /* 3.6 对角矩阵 */
    {
        long double A[] = {5,0,0, 0,3,0, 0,0,7};
        long double b[] = {10, 6, 21};
        long double x[3];
        int ret = gauss_full_pivot(3, A, b, x, eps);
        ASSERT_EQ(ret, 0, "全主元: 对角矩阵");
        ASSERT_APPROX(x[0], 2.0L, TOL_STRICT, "全主元: 对角x1=2");
        ASSERT_APPROX(x[1], 2.0L, TOL_STRICT, "全主元: 对角x2=2");
        ASSERT_APPROX(x[2], 3.0L, TOL_STRICT, "全主元: 对角x3=3");
    }
}

/* ==================== 4. LU分解法测试 ==================== */

static void test_lu_decompose(void)
{
    printf("\n--- 4. LU直接分解法 ---\n");
    long double eps = 1e-12L;

    /* 4.1 基本测试 */
    {
        long double A[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b[] = {4, 6, 11};
        long double x[3], L[9], U[9];
        long double A2[9], b2[3];
        memcpy(A2, A, sizeof(A));
        memcpy(b2, b, sizeof(b));
        int ret = lu_decompose(3, A2, b2, x, L, U, eps);
        ASSERT_EQ(ret, 0, "LU分解: 基本方程求解");
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "LU分解: x1=1");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "LU分解: x2=1");
        ASSERT_APPROX(x[2], 1.0L, TOL_NORMAL, "LU分解: x3=1");

        /* 验证 L*U = A */
        for (int i = 0; i < 3; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                long double sum = 0.0L;
                for (int k = 0; k < 3; k++)
                    sum += MAT(L,3,i,k) * MAT(U,3,k,j);
                ASSERT_APPROX(sum, MAT(A,3,i,j), TOL_NORMAL, "LU分解: L*U=A 验证");
            }
        }
    }

    /* 4.2 L为单位下三角，U为上三角 */
    {
        long double A[] = {1,2,3, 4,5,6, 7,8,10};
        long double b[] = {6, 15, 25};
        long double x[3], L[9], U[9];
        long double A2[9], b2[3];
        memcpy(A2, A, sizeof(A));
        memcpy(b2, b, sizeof(b));
        int ret = lu_decompose(3, A2, b2, x, L, U, eps);
        ASSERT_EQ(ret, 0, "LU分解: L/U 结构验证");

        /* L 对角线为 1 */
        ASSERT_APPROX(MAT(L,3,0,0), 1.0L, TOL_STRICT, "LU: L[0][0]=1");
        ASSERT_APPROX(MAT(L,3,1,1), 1.0L, TOL_STRICT, "LU: L[1][1]=1");
        ASSERT_APPROX(MAT(L,3,2,2), 1.0L, TOL_STRICT, "LU: L[2][2]=1");

        /* U 上三角（下三角为0） */
        ASSERT_APPROX(MAT(U,3,1,0), 0.0L, TOL_STRICT, "LU: U[1][0]=0");
        ASSERT_APPROX(MAT(U,3,2,0), 0.0L, TOL_STRICT, "LU: U[2][0]=0");
        ASSERT_APPROX(MAT(U,3,2,1), 0.0L, TOL_STRICT, "LU: U[2][1]=0");
    }

    /* 4.3 与高斯消去法结果一致 */
    {
        long double A1[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b1[] = {4, 6, 11};
        long double x1[3];
        long double A2[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b2[] = {4, 6, 11};
        long double x2[3];
        gauss_sequential(3, A1, b1, x1, eps);
        lu_decompose(3, A2, b2, x2, NULL, NULL, eps);
        ASSERT_APPROX(x1[0], x2[0], TOL_STRICT, "LU=高斯: x1一致");
        ASSERT_APPROX(x1[1], x2[1], TOL_STRICT, "LU=高斯: x2一致");
        ASSERT_APPROX(x1[2], x2[2], TOL_STRICT, "LU=高斯: x3一致");
    }

    /* 4.4 奇异矩阵 */
    {
        long double A[] = {1, 2, 2, 4};
        long double b[] = {3, 6};
        long double x[2];
        long double A2[4], b2[2];
        memcpy(A2, A, sizeof(A));
        memcpy(b2, b, sizeof(b));
        int ret = lu_decompose(2, A2, b2, x, NULL, NULL, eps);
        ASSERT_EQ(ret, NUM_ERR_SING, "LU分解: 奇异矩阵应失败");
    }

    /* 4.5 2x2 方程组 */
    {
        long double A[] = {3, 1, 1, 2};
        long double b[] = {9, 8};
        long double x[2];
        long double A2[4], b2[2];
        memcpy(A2, A, sizeof(A));
        memcpy(b2, b, sizeof(b));
        int ret = lu_decompose(2, A2, b2, x, NULL, NULL, eps);
        ASSERT_EQ(ret, 0, "LU分解: 2x2求解");
        ASSERT_APPROX(x[0], 2.0L, TOL_NORMAL, "LU: 2x2 x1=2");
        ASSERT_APPROX(x[1], 3.0L, TOL_NORMAL, "LU: 2x2 x2=3");
    }

    /* 4.6 L=NULL, U=NULL 也能求解 */
    {
        long double A[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b[] = {4, 6, 11};
        long double x[3];
        long double A2[9], b2[3];
        memcpy(A2, A, sizeof(A));
        memcpy(b2, b, sizeof(b));
        int ret = lu_decompose(3, A2, b2, x, NULL, NULL, eps);
        ASSERT_EQ(ret, 0, "LU分解: L/U=NULL也能求解");
        ASSERT_APPROX(x[0], 1.0L, TOL_NORMAL, "LU: NULL输出x1=1");
        ASSERT_APPROX(x[1], 1.0L, TOL_NORMAL, "LU: NULL输出x2=1");
        ASSERT_APPROX(x[2], 1.0L, TOL_NORMAL, "LU: NULL输出x3=1");
    }
}

/* ==================== 5. Jacobi迭代法测试 ==================== */

static void test_jacobi(void)
{
    printf("\n--- 5. Jacobi迭代法 ---\n");

    /* 5.1 严格对角占优方程组 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x[3];
        int iters = 0;
        int ret = jacobi_iter(3, A, b, y0, x, 1e-6L, 1000, &iters);
        ASSERT_EQ(ret, 0, "Jacobi: 对角占优收敛");
        /* 精确解 x1=1.1, x2=1.2, x3=1.3 */
        ASSERT_APPROX(x[0], 1.1L, TOL_LOOSE, "Jacobi: x1≈1.1");
        ASSERT_APPROX(x[1], 1.2L, TOL_LOOSE, "Jacobi: x2≈1.2");
        ASSERT_APPROX(x[2], 1.3L, TOL_LOOSE, "Jacobi: x3≈1.3");
        ASSERT_TRUE(iters > 0 && iters < 100, "Jacobi: 迭代次数合理");
    }

    /* 5.2 2x2 方程组 */
    {
        long double A[] = {3, 1, 1, 2};
        long double b[] = {9, 8};
        long double y0[] = {0, 0};
        long double x[2];
        int iters = 0;
        int ret = jacobi_iter(2, A, b, y0, x, 1e-8L, 1000, &iters);
        ASSERT_EQ(ret, 0, "Jacobi: 2x2求解");
        ASSERT_APPROX(x[0], 2.0L, TOL_NORMAL, "Jacobi: 2x2 x1=2");
        ASSERT_APPROX(x[1], 3.0L, TOL_NORMAL, "Jacobi: 2x2 x2=3");
    }

    /* 5.3 不收敛（非对角占优） */
    {
        long double A[] = {1, 2, 3, 1};
        long double b[] = {3, 4};
        long double y0[] = {0, 0};
        long double x[2];
        int iters = 0;
        int ret = jacobi_iter(2, A, b, y0, x, 1e-6L, 50, &iters);
        ASSERT_EQ(ret, NUM_ERR_CONV, "Jacobi: 非对角占优不收敛");
    }

    /* 5.4 对角元为0应失败 */
    {
        long double A[] = {0, 1, 1, 1};
        long double b[] = {1, 2};
        long double y0[] = {0, 0};
        long double x[2];
        int ret = jacobi_iter(2, A, b, y0, x, 1e-6L, 100, NULL);
        ASSERT_EQ(ret, NUM_ERR_SING, "Jacobi: 对角元为0失败");
    }

    /* 5.5 非零初始值 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {1, 1, 1};
        long double x[3];
        int ret = jacobi_iter(3, A, b, y0, x, 1e-8L, 1000, NULL);
        ASSERT_EQ(ret, 0, "Jacobi: 非零初始值");
        ASSERT_APPROX(x[0], 1.1L, TOL_LOOSE, "Jacobi: 非零初值x1≈1.1");
        ASSERT_APPROX(x[1], 1.2L, TOL_LOOSE, "Jacobi: 非零初值x2≈1.2");
        ASSERT_APPROX(x[2], 1.3L, TOL_LOOSE, "Jacobi: 非零初值x3≈1.3");
    }
}

/* ==================== 6. Gauss-Seidel迭代法测试 ==================== */

static void test_seidel(void)
{
    printf("\n--- 6. Gauss-Seidel迭代法 ---\n");

    /* 6.1 与Jacobi同样的方程组 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x[3];
        int iters = 0;
        int ret = seidel_iter(3, A, b, y0, x, 1e-6L, 1000, &iters);
        ASSERT_EQ(ret, 0, "Seidel: 对角占优收敛");
        ASSERT_APPROX(x[0], 1.1L, TOL_LOOSE, "Seidel: x1≈1.1");
        ASSERT_APPROX(x[1], 1.2L, TOL_LOOSE, "Seidel: x2≈1.2");
        ASSERT_APPROX(x[2], 1.3L, TOL_LOOSE, "Seidel: x3≈1.3");
    }

    /* 6.2 Seidel比Jacobi迭代次数少 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x_j[3], x_s[3];
        int iters_j = 0, iters_s = 0;
        jacobi_iter(3, A, b, y0, x_j, 1e-6L, 1000, &iters_j);
        seidel_iter(3, A, b, y0, x_s, 1e-6L, 1000, &iters_s);
        ASSERT_TRUE(iters_s <= iters_j, "Seidel: 迭代次数<=Jacobi");
    }

    /* 6.3 对角元为0应失败 */
    {
        long double A[] = {0, 1, 1, 1};
        long double b[] = {1, 2};
        long double y0[] = {0, 0};
        long double x[2];
        int ret = seidel_iter(2, A, b, y0, x, 1e-6L, 100, NULL);
        ASSERT_EQ(ret, NUM_ERR_SING, "Seidel: 对角元为0失败");
    }

    /* 6.4 2x2 方程组 */
    {
        long double A[] = {4, 1, 1, 3};
        long double b[] = {7, 7};
        long double y0[] = {0, 0};
        long double x[2];
        int ret = seidel_iter(2, A, b, y0, x, 1e-8L, 1000, NULL);
        ASSERT_EQ(ret, 0, "Seidel: 2x2求解");
        /* 4x1+x2=7, x1+3x2=7 => x1≈1.2727, x2≈1.9091 */
        ASSERT_APPROX(x[0], 14.0L/11.0L, TOL_LOOSE, "Seidel: 2x2 x1≈14/11");
        ASSERT_APPROX(x[1], 21.0L/11.0L, TOL_LOOSE, "Seidel: 2x2 x2≈21/11");
    }
}

/* ==================== 7. 松弛迭代法(SOR)测试 ==================== */

static void test_sor(void)
{
    printf("\n--- 7. 松弛迭代法(SOR) ---\n");

    /* 7.1 omega=1 退化为 Seidel */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x_s[3], x_sor[3];
        int iters_s = 0, iters_sor = 0;
        seidel_iter(3, A, b, y0, x_s, 1e-6L, 1000, &iters_s);
        sor_iter(3, A, b, y0, x_sor, 1.0L, 1e-6L, 1000, &iters_sor);
        ASSERT_APPROX(x_s[0], x_sor[0], TOL_LOOSE, "SOR(ω=1)=Seidel: x1一致");
        ASSERT_APPROX(x_s[1], x_sor[1], TOL_LOOSE, "SOR(ω=1)=Seidel: x2一致");
        ASSERT_APPROX(x_s[2], x_sor[2], TOL_LOOSE, "SOR(ω=1)=Seidel: x3一致");
        ASSERT_EQ(iters_s, iters_sor, "SOR(ω=1)=Seidel: 迭代次数一致");
    }

    /* 7.2 omega=1.5 超松弛 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x[3];
        int iters = 0;
        int ret = sor_iter(3, A, b, y0, x, 1.5L, 1e-6L, 1000, &iters);
        ASSERT_EQ(ret, 0, "SOR(ω=1.5): 收敛");
        ASSERT_APPROX(x[0], 1.1L, TOL_LOOSE, "SOR(ω=1.5): x1≈1.1");
        ASSERT_APPROX(x[1], 1.2L, TOL_LOOSE, "SOR(ω=1.5): x2≈1.2");
        ASSERT_APPROX(x[2], 1.3L, TOL_LOOSE, "SOR(ω=1.5): x3≈1.3");
    }

    /* 7.3 omega=0.5 欠松弛 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x[3];
        int ret = sor_iter(3, A, b, y0, x, 0.5L, 1e-6L, 1000, NULL);
        ASSERT_EQ(ret, 0, "SOR(ω=0.5): 收敛");
        ASSERT_APPROX(x[0], 1.1L, TOL_LOOSE, "SOR(ω=0.5): x1≈1.1");
    }

    /* 7.4 对角元为0 */
    {
        long double A[] = {0, 1, 1, 1};
        long double b[] = {1, 2};
        long double y0[] = {0, 0};
        long double x[2];
        int ret = sor_iter(2, A, b, y0, x, 1.5L, 1e-6L, 100, NULL);
        ASSERT_EQ(ret, NUM_ERR_SING, "SOR: 对角元为0失败");
    }

    /* 7.5 不同omega的收敛性对比 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};
        long double x1[3], x2[3];
        int it1 = 0, it2 = 0;
        sor_iter(3, A, b, y0, x1, 1.0L, 1e-8L, 1000, &it1);
        sor_iter(3, A, b, y0, x2, 1.3L, 1e-8L, 1000, &it2);
        ASSERT_TRUE(it1 > 0 && it2 > 0, "SOR: 两种omega都收敛");
        ASSERT_APPROX(x1[0], x2[0], TOL_LOOSE, "SOR: 不同omega结果一致");
    }
}

/* ==================== 8. 对分法求根测试 ==================== */

static void test_bisection(void)
{
    printf("\n--- 8. 对分法求根 ---\n");

    /* 8.1 x³ - 3x + 1 = 0 在 [0, 1] */
    {
        int iters = 0;
        long double root = bisection(f_cubic, 0.0L, 1.0L, 1e-10L, 1e-10L, 1000, &iters);
        ASSERT_TRUE(iters > 0, "对分法: 有迭代");
        ASSERT_APPROX(root, 0.3472963553L, TOL_NORMAL, "对分法: x³-3x+1=0 在[0,1]");
        ASSERT_TRUE(fabsl(f_cubic(root)) < 1e-8L, "对分法: f(root)≈0");
    }

    /* 8.2 求 √2: x² - 2 = 0 在 [1, 2] */
    {
        long double root = bisection(f_sqrt2, 1.0L, 2.0L, 1e-12L, 1e-12L, 1000, NULL);
        ASSERT_APPROX(root, sqrtl(2.0L), TOL_NORMAL, "对分法: √2");
    }

    /* 8.3 求 √10: x² - 10 = 0 在 [3, 4] */
    {
        long double root = bisection(f_sqrt10, 3.0L, 4.0L, 1e-12L, 1e-12L, 1000, NULL);
        ASSERT_APPROX(root, sqrtl(10.0L), TOL_NORMAL, "对分法: √10");
    }

    /* 8.4 求 sin(x) = 0 在 [3, 4] (即 π) */
    {
        long double root = bisection(f_sin, 3.0L, 4.0L, 1e-12L, 1e-12L, 1000, NULL);
        ASSERT_APPROX(root, M_PI, TOL_NORMAL, "对分法: π");
    }

    /* 8.5 cos(x) - x = 0 在 [0, 1] */
    {
        long double root = bisection(f_cosx, 0.0L, 1.0L, 1e-12L, 1e-12L, 1000, NULL);
        /* Dottie number ≈ 0.7390851332 */
        ASSERT_APPROX(root, 0.7390851332L, TOL_NORMAL, "对分法: cos(x)=x");
    }

    /* 8.6 精度与迭代次数关系 */
    {
        int it1 = 0, it2 = 0;
        bisection(f_sqrt2, 1.0L, 2.0L, 1e-6L, 1e-6L, 1000, &it1);
        bisection(f_sqrt2, 1.0L, 2.0L, 1e-12L, 1e-12L, 1000, &it2);
        ASSERT_TRUE(it2 >= it1, "对分法: 更高精度需要更多迭代");
    }

    /* 8.7 e^x - 2 = 0 在 [0, 1] (即 ln2) */
    {
        long double root = bisection(f_exp2, 0.0L, 1.0L, 1e-12L, 1e-12L, 1000, NULL);
        ASSERT_APPROX(root, logl(2.0L), TOL_NORMAL, "对分法: ln(2)");
    }
}

/* ==================== 9. 松弛法迭代求根测试 ==================== */

static void test_relaxation_root(void)
{
    printf("\n--- 9. 松弛法迭代求根 ---\n");

    /* 9.1 φ(x) = (x³+1)/3, 解 x³-3x+1=0 */
    {
        int iters = 0;
        long double root = relaxation_root(phi_cubic, dphi_cubic, 0.5L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, 0.3472963553L, TOL_NORMAL, "松弛求根: x³-3x+1=0");
        ASSERT_TRUE(fabsl(f_cubic(root)) < 1e-6L, "松弛求根: f(root)≈0");
        ASSERT_TRUE(iters > 0 && iters < 100, "松弛求根: 迭代次数合理");
    }

    /* 9.2 比普通迭代更快收敛 */
    {
        long double x0 = 0.5L;
        long double eps = 1e-10L;

        /* 松弛法迭代次数 */
        int iters_relax = 0;
        relaxation_root(phi_cubic, dphi_cubic, x0, eps, 10000, &iters_relax);

        /* 普通迭代次数 */
        long double x_prev = x0, x_curr = x0;
        int iters_plain = 0;
        for (int k = 0; k < 10000; k++)
        {
            x_prev = x_curr;
            x_curr = phi_cubic(x_prev);
            iters_plain++;
            if (fabsl(x_curr - x_prev) < eps) break;
        }

        ASSERT_TRUE(iters_relax <= iters_plain, "松弛求根: 比普通迭代更快或相同");
    }

    /* 9.3 φ(x) = cos(x), 解 x = cos(x) */
    {
        int iters = 0;
        long double root = relaxation_root(phi_cos, dphi_neg_sin, 0.5L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, 0.7390851332L, TOL_NORMAL, "松弛求根: cos(x)=x");
        ASSERT_TRUE(iters > 0, "松弛求根: cos迭代次数>0");
    }

    /* 9.4 初始值接近根时收敛快 */
    {
        int it1 = 0, it2 = 0;
        relaxation_root(phi_cubic, dphi_cubic, 0.4L, 1e-10L, 10000, &it1);
        relaxation_root(phi_cubic, dphi_cubic, 0.1L, 1e-10L, 10000, &it2);
        ASSERT_TRUE(it1 <= it2, "松弛求根: 初始值近根时迭代更少");
    }
}

/* ==================== 10. 牛顿法求根测试 ==================== */

static void test_newton_root(void)
{
    printf("\n--- 10. 牛顿法求根 ---\n");

    /* 10.1 求 √2 */
    {
        int iters = 0;
        long double root = newton_root(f_sqrt2, df_linear2, 1.0L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, sqrtl(2.0L), TOL_NORMAL, "牛顿法: √2");
        ASSERT_TRUE(iters > 0 && iters <= 10, "牛顿法: √2 迭代次数少");
    }

    /* 10.2 求 √10 */
    {
        int iters = 0;
        long double root = newton_root(f_sqrt10, df_linear2, 3.0L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, sqrtl(10.0L), TOL_NORMAL, "牛顿法: √10");
        ASSERT_TRUE(iters > 0 && iters <= 10, "牛顿法: √10 迭代次数少");
    }

    /* 10.3 求 sin(x)=0 的根 π */
    {
        int iters = 0;
        long double root = newton_root(f_sin, df_cos, 3.0L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, M_PI, TOL_NORMAL, "牛顿法: π");
    }

    /* 10.4 求 ln(2) */
    {
        int iters = 0;
        long double root = newton_root(f_exp2, df_exp, 0.5L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, logl(2.0L), TOL_NORMAL, "牛顿法: ln(2)");
    }

    /* 10.5 二次收敛性：误差平方递减 */
    {
        long double x_prev = 1.0L, x_curr = 1.0L;
        long double err_prev = fabsl(x_curr - sqrtl(2.0L));
        long double err_curr;
        for (int k = 0; k < 5; k++)
        {
            x_prev = x_curr;
            x_curr = x_prev - f_sqrt2(x_prev) / df_linear2(x_prev);
            err_curr = fabsl(x_curr - sqrtl(2.0L));
            if (err_prev > 1e-4L && err_curr > 0)
            {
                /* 验证误差比率接近平方（不是第一次） */
                long double ratio = err_curr / (err_prev * err_prev);
                ASSERT_TRUE(ratio < 10.0L, "牛顿法: 二次收敛验证");
            }
            err_prev = err_curr;
        }
    }

    /* 10.6 x - e^(-x) = 0 */
    {
        int iters = 0;
        long double root = newton_root(f_expneg, df_expneg, 0.5L, 1e-10L, 10000, &iters);
        ASSERT_APPROX(root, 0.5671432904L, TOL_NORMAL, "牛顿法: x=e^(-x)");
        ASSERT_TRUE(fabsl(f_expneg(root)) < 1e-8L, "牛顿法: f(root)≈0");
    }

    /* 10.7 牛顿法比对分法更快 */
    {
        int it_newton = 0, it_bisect = 0;
        newton_root(f_sqrt2, df_linear2, 1.5L, 1e-10L, 10000, &it_newton);
        bisection(f_sqrt2, 1.0L, 2.0L, 1e-10L, 1e-10L, 1000, &it_bisect);
        ASSERT_TRUE(it_newton < it_bisect, "牛顿法: 比对分法迭代少");
    }
}

/* ==================== 交叉验证测试 ==================== */

static void test_cross_validation(void)
{
    printf("\n--- 交叉验证 ---\n");

    /* 11.1 三种高斯消去法 + LU 对同一方程组结果一致 */
    {
        long double A_orig[] = {2,1,1, 4,3,-1, 8,1,2};
        long double b_orig[] = {4, 6, 11};
        long double x1[3], x2[3], x3[3], x4[3];

        long double A1[9], b1[3]; memcpy(A1, A_orig, 72); memcpy(b1, b_orig, 24);
        long double A2[9], b2[3]; memcpy(A2, A_orig, 72); memcpy(b2, b_orig, 24);
        long double A3[9], b3[3]; memcpy(A3, A_orig, 72); memcpy(b3, b_orig, 24);
        long double A4[9], b4[3]; memcpy(A4, A_orig, 72); memcpy(b4, b_orig, 24);

        gauss_sequential(3, A1, b1, x1, 1e-12L);
        gauss_column_pivot(3, A2, b2, x2, 1e-12L);
        gauss_full_pivot(3, A3, b3, x3, 1e-12L);
        lu_decompose(3, A4, b4, x4, NULL, NULL, 1e-12L);

        for (int i = 0; i < 3; i++)
        {
            ASSERT_APPROX(x1[i], x2[i], TOL_NORMAL, "交叉: 顺序=列主元");
        }
        for (int i = 0; i < 3; i++)
        {
            ASSERT_APPROX(x1[i], x3[i], TOL_NORMAL, "交叉: 顺序=全主元");
        }
        for (int i = 0; i < 3; i++)
        {
            ASSERT_APPROX(x1[i], x4[i], TOL_NORMAL, "交叉: 顺序=LU");
        }
    }

    /* 11.2 迭代法与直接法结果一致 */
    {
        long double A[] = {10,-1,-2, -1,10,-2, -1,-1,5};
        long double b[] = {7.2, 8.3, 4.2};
        long double y0[] = {0, 0, 0};

        /* 直接法 */
        long double A2[9], b2[3];
        memcpy(A2, A, 72); memcpy(b2, b, 24);
        long double x_direct[3];
        gauss_column_pivot(3, A2, b2, x_direct, 1e-12L);

        /* Jacobi */
        long double x_j[3];
        jacobi_iter(3, A, b, y0, x_j, 1e-10L, 1000, NULL);
        ASSERT_APPROX(x_j[0], x_direct[0], TOL_LOOSE, "交叉: Jacobi≈直接法 x1");
        ASSERT_APPROX(x_j[1], x_direct[1], TOL_LOOSE, "交叉: Jacobi≈直接法 x2");
        ASSERT_APPROX(x_j[2], x_direct[2], TOL_LOOSE, "交叉: Jacobi≈直接法 x3");

        /* Seidel */
        long double x_s[3];
        seidel_iter(3, A, b, y0, x_s, 1e-10L, 1000, NULL);
        ASSERT_APPROX(x_s[0], x_direct[0], TOL_LOOSE, "交叉: Seidel≈直接法 x1");
        ASSERT_APPROX(x_s[1], x_direct[1], TOL_LOOSE, "交叉: Seidel≈直接法 x2");
        ASSERT_APPROX(x_s[2], x_direct[2], TOL_LOOSE, "交叉: Seidel≈直接法 x3");

        /* SOR */
        long double x_sor[3];
        sor_iter(3, A, b, y0, x_sor, 1.5L, 1e-10L, 1000, NULL);
        ASSERT_APPROX(x_sor[0], x_direct[0], TOL_LOOSE, "交叉: SOR≈直接法 x1");
    }

    /* 11.3 对分法与牛顿法结果一致 */
    {
        long double root_bisect = bisection(f_sqrt2, 1.0L, 2.0L, 1e-12L, 1e-12L, 1000, NULL);
        long double root_newton = newton_root(f_sqrt2, df_linear2, 1.5L, 1e-12L, 10000, NULL);
        ASSERT_APPROX(root_bisect, root_newton, TOL_NORMAL, "交叉: 对分=牛顿(√2)");
    }

    /* 11.4 松弛求根与对分法结果一致 */
    {
        long double root_bisect = bisection(f_cubic, 0.0L, 1.0L, 1e-10L, 1e-10L, 1000, NULL);
        long double root_relax = relaxation_root(phi_cubic, dphi_cubic, 0.5L, 1e-10L, 10000, NULL);
        ASSERT_APPROX(root_bisect, root_relax, TOL_NORMAL, "交叉: 对分=松弛(x³-3x+1)");
    }

    /* 11.5 三种求根方法对 √2 一致 */
    {
        long double r_bisect = bisection(f_sqrt2, 1.0L, 2.0L, 1e-12L, 1e-12L, 1000, NULL);
        long double r_newton = newton_root(f_sqrt2, df_linear2, 1.5L, 1e-12L, 10000, NULL);
        ASSERT_APPROX(r_bisect, sqrtl(2.0L), TOL_NORMAL, "交叉: 对分=标准√2");
        ASSERT_APPROX(r_newton, sqrtl(2.0L), TOL_NORMAL, "交叉: 牛顿=标准√2");
    }
}

/* ==================== 主函数 ==================== */

int main(void)
{
    printf("============================================================\n");
    printf("    数值计算实验二 - 全面测试\n");
    printf("============================================================\n");

    test_gauss_sequential();
    test_gauss_column_pivot();
    test_gauss_full_pivot();
    test_lu_decompose();
    test_jacobi();
    test_seidel();
    test_sor();
    test_bisection();
    test_relaxation_root();
    test_newton_root();
    test_cross_validation();

    printf("\n============================================================\n");
    printf("    测试结果: %d 通过 / %d 失败 / %d 总计\n", g_passed, g_failed, g_total);
    printf("============================================================\n");

    return g_failed > 0 ? 1 : 0;
}
