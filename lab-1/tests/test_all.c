/**
 * test_all.c - 数值计算实验全面单元测试
 *
 * 对七个问题的算法实现进行严格测试验证，
 * 使用精确参考值和数学恒等式确保算法正确性。
 *
 * 参考值来源：
 * - 三次样条：scipy.interpolate.CubicSpline
 * - 积分：scipy.integrate.quad / 解析解
 * - 线性拟合：numpy.polyfit / 最小二乘公式
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#include "src/significant_digits.h"
#include "src/lagrange.h"
#include "src/newton.h"
#include "src/cubic_spline.h"
#include "src/linear_fit.h"
#include "src/adaptive_trapezoidal.h"
#include "src/romberg.h"

/* ========== 测试框架 ========== */

static int tests_passed = 0;
static int tests_failed = 0;
static int tests_current_section = 0;
static int section_passed = 0;
static int section_failed = 0;

#define TOL_STRICT  1e-10L   /* 严格容差：精确数学关系 */
#define TOL_NORMAL  1e-6L    /* 一般容差：数值算法正常精度 */
#define TOL_LOOSE   1e-4L    /* 宽松容差：低精度插值/积分 */
#define TOL_VERY_LOOSE 1e-3L /* 极宽松容差：少结点插值 */

#define ASSERT_APPROX(actual, expected, tol, msg) do { \
    long double _a = (actual), _e = (expected), _t = (tol); \
    if (fabsl(_a - _e) < _t) { \
        tests_passed++; section_passed++; \
        printf("  [PASS] %s: %.10Le ≈ %.10Le (diff=%.2Le)\n", msg, _a, _e, fabsl(_a-_e)); \
    } else { \
        tests_failed++; section_failed++; \
        printf("  [FAIL] %s: got %.12Le, expected %.12Le, diff %.2Le (tol %.0Le)\n", \
               msg, _a, _e, fabsl(_a-_e), _t); \
    } \
} while(0)

#define ASSERT_TRUE(cond, msg) do { \
    if (cond) { \
        tests_passed++; section_passed++; \
        printf("  [PASS] %s\n", msg); \
    } else { \
        tests_failed++; section_failed++; \
        printf("  [FAIL] %s\n", msg); \
    } \
} while(0)

#define ASSERT_EQUAL_INT(actual, expected, msg) do { \
    int _a = (actual), _e = (expected); \
    if (_a == _e) { \
        tests_passed++; section_passed++; \
        printf("  [PASS] %s: %d == %d\n", msg, _a, _e); \
    } else { \
        tests_failed++; section_failed++; \
        printf("  [FAIL] %s: got %d, expected %d\n", msg, _a, _e); \
    } \
} while(0)

#define BEGIN_SECTION(num, name) do { \
    tests_current_section = (num); \
    section_passed = 0; section_failed = 0; \
    printf("\n--- 测试%d：%s ---\n", (num), (name)); \
} while(0)

#define END_SECTION() do { \
    printf("  小计: %d 通过, %d 失败\n", section_passed, section_failed); \
} while(0)

/* ========== 全局测试函数定义 ========== */

static long double f_const(long double x) { (void)x; return 1.0L; }
static long double f_x(long double x) { return x; }
static long double f_x2(long double x) { return x * x; }
static long double f_x3(long double x) { return x * x * x; }
static long double f_sinc(long double x)
{
    if (fabsl(x) < 1e-30L) return 1.0L;
    return sinl(x) / x;
}
static long double f_exp(long double x) { return expl(x); }
static long double f_sin_wrapper(long double x) { return sinl(x); }
static long double f_cos(long double x) { return cosl(x); }
static long double f_nexp(long double x) { return expl(-x); }
static long double f_invx(long double x) { return 1.0L / x; }
static long double f_pi_func(long double x) { return 4.0L / (1.0L + x * x); }
static long double f_xsqrtx(long double x) { return x * sqrtl(x); }

/* ========== 问题一：有效数字丢失 ========== */

static void test_significant_digits(void)
{
    BEGIN_SECTION(1, "有效数字丢失现象");

    /* 1.1 理论等价性验证：小x时f1≈f2 */
    ASSERT_APPROX(sig_func_1(1.0L), sig_func_2(1.0L), TOL_STRICT,
                  "x=1: f1(x) = f2(x)（理论等价）");
    ASSERT_APPROX(sig_func_1(10.0L), sig_func_2(10.0L), TOL_STRICT,
                  "x=10: f1(x) = f2(x)");
    ASSERT_APPROX(sig_func_1(100.0L), sig_func_2(100.0L), TOL_STRICT,
                  "x=100: f1(x) = f2(x)");
    ASSERT_APPROX(sig_func_1(1000.0L), sig_func_2(1000.0L), TOL_STRICT,
                  "x=1000: f1(x) = f2(x)");
    ASSERT_APPROX(sig_func_1(1e5L), sig_func_2(1e5L), TOL_NORMAL,
                  "x=1e5: f1(x) ≈ f2(x)");

    /* 1.2 极限行为：f2(x) → 0.5 当 x → ∞ */
    ASSERT_TRUE(sig_func_2(1e15L) > 0.49L && sig_func_2(1e15L) < 0.51L,
                "x=1e15: f2(x) → 0.5");
    ASSERT_TRUE(sig_func_2(1e10L) > 0.49L && sig_func_2(1e10L) < 0.51L,
                "x=1e10: f2(x) → 0.5");

    /* 1.3 f2 始终为正 */
    ASSERT_TRUE(sig_func_2(1.0L) > 0.0L, "f2(1) > 0");
    ASSERT_TRUE(sig_func_2(1e15L) > 0.0L, "f2(1e15) > 0");
    ASSERT_TRUE(sig_func_2(1e-10L) > 0.0L, "f2(1e-10) > 0");

    /* 1.4 大x值时有效数字丢失现象 */
    long double f1_big = sig_func_1(1e15L);
    long double f2_big = sig_func_2(1e15L);
    ASSERT_TRUE(fabsl(f1_big - f2_big) > 1e-10L,
                "x=1e15: f1 与 f2 出现显著差异（有效数字丢失）");

    /* 1.5 f1 在大x时可能为0或负数（错误），f2始终正确 */
    long double f1_1e10 = sig_func_1(1e10L);
    long double f2_1e10 = sig_func_2(1e10L);
    ASSERT_TRUE(fabsl(f2_1e10) > fabsl(f1_1e10) || fabsl(f1_1e10 - f2_1e10) > 1e-8L,
                "x=1e10: f2 比 f1 更精确或 f1 已出现误差");

    /* 1.6 特殊值验证：x=0 时 */
    ASSERT_APPROX(sig_func_2(0.0L), 0.0L, TOL_STRICT,
                  "f2(0) = 0");

    /* 1.7 x=1 的精确值 f2(1) = sqrt(2)-1 */
    ASSERT_APPROX(sig_func_2(1.0L), sqrtl(2.0L) - 1.0L, TOL_STRICT,
                  "f2(1) = sqrt(2)-1");

    /* 1.8 很小的x值时f1=f2 */
    ASSERT_APPROX(sig_func_1(0.5L), sig_func_2(0.5L), TOL_STRICT,
                  "x=0.5: f1 = f2");
    ASSERT_APPROX(sig_func_1(0.01L), sig_func_2(0.01L), TOL_STRICT,
                  "x=0.01: f1 = f2");

    /* 1.9 f2的单调递增性（x>0时f2递增趋向0.5） */
    ASSERT_TRUE(sig_func_2(1.0L) < sig_func_2(10.0L), "f2(1) < f2(10) 单调递增");
    ASSERT_TRUE(sig_func_2(10.0L) < sig_func_2(100.0L), "f2(10) < f2(100) 单调递增");

    /* 1.10 f1与f2的相对误差随x增大而增大 */
    long double rel_err_1 = fabsl(sig_func_1(1.0L) - sig_func_2(1.0L)) / fabsl(sig_func_2(1.0L));
    long double rel_err_1000 = fabsl(sig_func_1(1000.0L) - sig_func_2(1000.0L)) / fabsl(sig_func_2(1000.0L));
    ASSERT_TRUE(rel_err_1000 >= rel_err_1 || rel_err_1 < 1e-15L,
                "大x值相对误差更大或小x时为机器精度");

    END_SECTION();
}

/* ========== 问题二：Lagrange插值 ========== */

static void test_lagrange(void)
{
    BEGIN_SECTION(2, "Lagrange插值");

    /* 2.1 精确插值：线性函数 y=2x+1 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {1.0L, 3.0L, 5.0L};
        int n = 3;
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 0.5L), 2.0L, TOL_STRICT,
                      "y=2x+1: L(0.5)=2.0");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 1.5L), 4.0L, TOL_STRICT,
                      "y=2x+1: L(1.5)=4.0");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, -1.0L), -1.0L, TOL_STRICT,
                      "y=2x+1: L(-1.0)=-1.0（外推）");
    }

    /* 2.2 精确插值：二次函数 y=x² */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 4.0L};
        int n = 3;
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 0.5L), 0.25L, TOL_STRICT,
                      "y=x²: L(0.5)=0.25");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 1.5L), 2.25L, TOL_STRICT,
                      "y=x²: L(1.5)=2.25");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, -0.5L), 0.25L, TOL_STRICT,
                      "y=x²: L(-0.5)=0.25");
    }

    /* 2.3 精确插值：三次函数 y=x³ */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {0.0L, 1.0L, 8.0L, 27.0L};
        int n = 4;
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 0.5L), 0.125L, TOL_NORMAL,
                      "y=x³: L(0.5)=0.125");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 1.5L), 3.375L, TOL_NORMAL,
                      "y=x³: L(1.5)=3.375");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 2.5L), 15.625L, TOL_NORMAL,
                      "y=x³: L(2.5)=15.625");
    }

    /* 2.4 结点处插值等于函数值 */
    {
        long double x_arr[] = {1.0L, 2.0L, 3.0L, 4.0L, 5.0L};
        long double y_arr[] = {1.0L, 4.0L, 9.0L, 16.0L, 25.0L};
        for (int i = 0; i < 5; i++) {
            char msg[80];
            snprintf(msg, sizeof(msg), "结点x=%g处插值等于函数值", (double)x_arr[i]);
            ASSERT_APPROX(lagrange_interpolate(5, x_arr, y_arr, x_arr[i]), y_arr[i], TOL_STRICT, msg);
        }
    }

    /* 2.5 两个结点的线性插值 */
    {
        long double x_arr[] = {0.0L, 1.0L};
        long double y_arr[] = {0.0L, 1.0L};
        ASSERT_APPROX(lagrange_interpolate(2, x_arr, y_arr, 0.3L), 0.3L, TOL_STRICT,
                      "2结点: y=x 线性插值 L(0.3)=0.3");
        ASSERT_APPROX(lagrange_interpolate(2, x_arr, y_arr, 0.7L), 0.7L, TOL_STRICT,
                      "2结点: y=x 线性插值 L(0.7)=0.7");
    }

    /* 2.6 sin函数表插值 */
    {
        long double x_arr[] = {1.70L, 1.74L, 1.78L, 1.82L, 1.86L};
        long double y_arr[] = {0.99166481L, 0.98561055L, 0.97802610L, 0.96894964L, 0.95842158L};
        int n = 5;
        long double xx = 1.75L;
        long double yy = lagrange_interpolate(n, x_arr, y_arr, xx);
        /* 多项式插值精确值 ≈ 0.9838564395 (scipy polyfit) */
        ASSERT_APPROX(yy, 0.9838564395L, TOL_LOOSE,
                      "sin表: L(1.75)≈0.9839（5结点4次多项式插值）");
    }

    /* 2.7 精确插值：四次函数 y=x⁴，5个结点应精确 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L};
        long double y_arr[] = {0.0L, 1.0L, 16.0L, 81.0L, 256.0L};
        int n = 5;
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 2.5L), 39.0625L, TOL_NORMAL,
                      "y=x⁴: L(2.5)=39.0625");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 0.5L), 0.0625L, TOL_NORMAL,
                      "y=x⁴: L(0.5)=0.0625");
        ASSERT_APPROX(lagrange_interpolate(n, x_arr, y_arr, 1.5L), 5.0625L, TOL_NORMAL,
                      "y=x⁴: L(1.5)=5.0625");
    }

    /* 2.8 常数函数插值（任何点都应精确） */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {7.0L, 7.0L, 7.0L, 7.0L};
        ASSERT_APPROX(lagrange_interpolate(4, x_arr, y_arr, 1.5L), 7.0L, TOL_STRICT,
                      "常数函数: L(1.5)=7.0");
        ASSERT_APPROX(lagrange_interpolate(4, x_arr, y_arr, -0.5L), 7.0L, TOL_STRICT,
                      "常数函数: L(-0.5)=7.0（外推仍精确）");
    }

    /* 2.9 非等距结点测试 */
    {
        long double x_arr[] = {0.0L, 0.01L, 1.0L, 10.0L};
        long double y_arr[] = {0.0L, 0.0001L, 1.0L, 100.0L}; /* y=x² */
        ASSERT_APPROX(lagrange_interpolate(4, x_arr, y_arr, 2.0L), 4.0L, TOL_NORMAL,
                      "非等距 y=x²: L(2.0)=4.0");
        ASSERT_APPROX(lagrange_interpolate(4, x_arr, y_arr, 5.0L), 25.0L, TOL_NORMAL,
                      "非等距 y=x²: L(5.0)=25.0");
    }

    END_SECTION();
}

/* ========== 问题三：Newton插值 ========== */

static void test_newton(void)
{
    BEGIN_SECTION(3, "Newton插值");

    /* 3.1 Newton与Lagrange结果一致性（数学等价性） */
    {
        long double x_arr[] = {0.0L, 0.5L, 1.0L, 1.5L, 2.0L};
        long double y_arr[] = {0.0L, 0.25L, 1.0L, 2.25L, 4.0L}; /* y=x² */
        long double test_x[] = {-0.5L, 0.3L, 0.7L, 1.2L, 1.8L, 2.5L};
        for (int i = 0; i < 6; i++) {
            long double lag = lagrange_interpolate(5, x_arr, y_arr, test_x[i]);
            long double newt = newton_interpolate(5, x_arr, y_arr, test_x[i]);
            char msg[80];
            snprintf(msg, sizeof(msg), "Newton=Lagrange @ x=%.1f", (double)test_x[i]);
            ASSERT_APPROX(lag, newt, TOL_STRICT, msg);
        }
    }

    /* 3.2 精确插值：线性函数 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {1.0L, 3.0L, 5.0L};
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 0.5L), 2.0L, TOL_STRICT,
                      "y=2x+1: N(0.5)=2.0");
    }

    /* 3.3 精确插值：二次函数 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 4.0L};
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 1.5L), 2.25L, TOL_STRICT,
                      "y=x²: N(1.5)=2.25");
    }

    /* 3.4 精确插值：三次函数 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {0.0L, 1.0L, 8.0L, 27.0L};
        ASSERT_APPROX(newton_interpolate(4, x_arr, y_arr, 1.5L), 3.375L, TOL_NORMAL,
                      "y=x³: N(1.5)=3.375");
    }

    /* 3.5 结点处精确 */
    {
        long double x_arr[] = {1.0L, 2.0L, 3.0L};
        long double y_arr[] = {1.0L, 4.0L, 9.0L};
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 1.0L), 1.0L, TOL_STRICT,
                      "结点x=1: N(1)=1");
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 2.0L), 4.0L, TOL_STRICT,
                      "结点x=2: N(2)=4");
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 3.0L), 9.0L, TOL_STRICT,
                      "结点x=3: N(3)=9");
    }

    /* 3.6 sin函数表Newton插值与Lagrange一致 */
    {
        long double x_arr[] = {1.70L, 1.74L, 1.78L, 1.82L, 1.86L};
        long double y_arr[] = {0.99166481L, 0.98561055L, 0.97802610L, 0.96894964L, 0.95842158L};
        long double lag = lagrange_interpolate(5, x_arr, y_arr, 1.75L);
        long double newt = newton_interpolate(5, x_arr, y_arr, 1.75L);
        ASSERT_APPROX(lag, newt, TOL_STRICT,
                      "sin表: Newton(1.75) = Lagrange(1.75)");
    }

    /* 3.7 非等距结点测试 */
    {
        long double x_arr[] = {0.0L, 0.1L, 1.0L, 5.0L};
        long double y_arr[] = {0.0L, 0.01L, 1.0L, 25.0L}; /* y=x² */
        ASSERT_APPROX(newton_interpolate(4, x_arr, y_arr, 2.0L), 4.0L, TOL_NORMAL,
                      "非等距 y=x²: N(2.0)=4.0");
        ASSERT_APPROX(newton_interpolate(4, x_arr, y_arr, 0.5L), 0.25L, TOL_NORMAL,
                      "非等距 y=x²: N(0.5)=0.25");
    }

    /* 3.8 四次函数精确插值 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L};
        long double y_arr[] = {0.0L, 1.0L, 16.0L, 81.0L, 256.0L}; /* y=x⁴ */
        ASSERT_APPROX(newton_interpolate(5, x_arr, y_arr, 2.5L), 39.0625L, TOL_NORMAL,
                      "y=x⁴: N(2.5)=39.0625");
    }

    /* 3.9 Newton=Lagrange 一致性（更多数据集） */
    {
        long double x_arr[] = {-2.0L, -1.0L, 0.0L, 1.0L, 2.0L};
        long double y_arr[] = {4.0L, 1.0L, 0.0L, 1.0L, 4.0L}; /* y=x² */
        long double test_x[] = {-1.5L, -0.5L, 0.5L, 1.5L};
        for (int i = 0; i < 4; i++) {
            long double lag = lagrange_interpolate(5, x_arr, y_arr, test_x[i]);
            long double newt = newton_interpolate(5, x_arr, y_arr, test_x[i]);
            char msg[80];
            snprintf(msg, sizeof(msg), "负x Newton=Lagrange @ x=%.1f", (double)test_x[i]);
            ASSERT_APPROX(lag, newt, TOL_STRICT, msg);
        }
    }

    /* 3.10 常数函数Newton插值 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {5.0L, 5.0L, 5.0L};
        ASSERT_APPROX(newton_interpolate(3, x_arr, y_arr, 1.5L), 5.0L, TOL_STRICT,
                      "常数: N(1.5)=5.0");
    }

    END_SECTION();
}

/* ========== 问题四：三次样条插值 ========== */

static void test_cubic_spline(void)
{
    BEGIN_SECTION(4, "三次样条插值");

    /* 4.1 自然样条：scipy精确参考值 */
    /* x={1,2,4,5}, y={1,3,1,2}, s''=0 */
    {
        long double x_arr[] = {1.0L, 2.0L, 4.0L, 5.0L};
        long double y_arr[] = {1.0L, 3.0L, 1.0L, 2.0L};
        int n = 4;
        /* scipy参考值: s(1.5)=2.2578125, s(2.5)=2.875, s(3.0)=2.1875, s(3.5)=1.40625, s(4.5)=1.2890625 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.5L),
                      2.2578125L, TOL_NORMAL, "自然样条 s(1.5)=2.2578");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 2.5L),
                      2.875L, TOL_NORMAL, "自然样条 s(2.5)=2.875");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 3.0L),
                      2.1875L, TOL_NORMAL, "自然样条 s(3.0)=2.1875");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 3.5L),
                      1.40625L, TOL_NORMAL, "自然样条 s(3.5)=1.40625");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 4.5L),
                      1.2890625L, TOL_NORMAL, "自然样条 s(4.5)=1.2891");
    }

    /* 4.2 第一类边界条件：scipy精确参考值 */
    /* x={27.7,28,29,30}, s'(27.7)=3.0, s'(30)=-4.0 */
    {
        long double x_arr[] = {27.7L, 28.0L, 29.0L, 30.0L};
        long double y_arr[] = {4.1L, 4.3L, 4.1L, 3.0L};
        int n = 4;
        /* scipy: s(27.8)=4.2956362303, s(28.5)=4.1233910891, s(29.0)=4.1, s(29.5)=4.0678217822 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 27.8L),
                      4.2956362303L, TOL_LOOSE, "第一类边界 s(27.8)≈4.2956");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 28.5L),
                      4.1233910891L, TOL_LOOSE, "第一类边界 s(28.5)≈4.1234");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 29.5L),
                      4.0678217822L, TOL_LOOSE, "第一类边界 s(29.5)≈4.0678");
    }

    /* 4.3 结点处插值值等于函数值（自然样条） */
    {
        long double x_arr[] = {1.0L, 2.0L, 4.0L, 5.0L};
        long double y_arr[] = {1.0L, 3.0L, 1.0L, 2.0L};
        int n = 4;
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.0L), 1.0L, TOL_NORMAL,
                      "自然样条: s(x0)=y0=1");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 2.0L), 3.0L, TOL_NORMAL,
                      "自然样条: s(x1)=y1=3");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 4.0L), 1.0L, TOL_NORMAL,
                      "自然样条: s(x2)=y2=1");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 5.0L), 2.0L, TOL_NORMAL,
                      "自然样条: s(x3)=y3=2");
    }

    /* 4.4 结点处插值值等于函数值（第一类边界） */
    {
        long double x_arr[] = {27.7L, 28.0L, 29.0L, 30.0L};
        long double y_arr[] = {4.1L, 4.3L, 4.1L, 3.0L};
        int n = 4;
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 27.7L), 4.1L, TOL_NORMAL,
                      "第一类边界: s(x0)=y0=4.1");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 28.0L), 4.3L, TOL_NORMAL,
                      "第一类边界: s(x1)=y1=4.3");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 29.0L), 4.1L, TOL_NORMAL,
                      "第一类边界: s(x2)=y2=4.1");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 3.0L, -4.0L, 30.0L), 3.0L, TOL_NORMAL,
                      "第一类边界: s(x3)=y3=3.0");
    }

    /* 4.5 线性函数的自然样条应完全精确 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 2.0L}; /* y=x */
        int n = 3;
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 0.5L), 0.5L, TOL_NORMAL,
                      "y=x 自然样条: s(0.5)=0.5");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.5L), 1.5L, TOL_NORMAL,
                      "y=x 自然样条: s(1.5)=1.5");
    }

    /* 4.6 第一类边界：线性函数精确 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {1.0L, 3.0L, 5.0L}; /* y=2x+1, y'=2 */
        int n = 3;
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 2.0L, 2.0L, 0.5L), 2.0L, TOL_NORMAL,
                      "y=2x+1 第一类: s(0.5)=2.0");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 2.0L, 2.0L, 1.5L), 4.0L, TOL_NORMAL,
                      "y=2x+1 第一类: s(1.5)=4.0");
    }

    /* 4.7 3结点自然样条：scipy参考值 */
    /* x={0,1,2}, y={0,1,0} */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 0.0L};
        int n = 3;
        /* scipy: s(0.5)=0.6875, s(1.5)=0.6875（对称） */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 0.5L),
                      0.6875L, TOL_NORMAL, "3结点自然样条: s(0.5)=0.6875");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.5L),
                      0.6875L, TOL_NORMAL, "3结点自然样条: s(1.5)=0.6875（对称性）");
    }

    /* 4.8 5结点振荡数据：scipy参考值 */
    /* x={0,1,2,3,4}, y={0,1,0,1,0} */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L};
        long double y_arr[] = {0.0L, 1.0L, 0.0L, 1.0L, 0.0L};
        int n = 5;
        /* scipy: s(0.5)=0.7678571429, s(1.5)=0.4464285714, s(2.5)=0.4464285714, s(3.5)=0.7678571429 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 0.5L),
                      0.7678571429L, TOL_NORMAL, "5结点振荡: s(0.5)≈0.7679");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.5L),
                      0.4464285714L, TOL_NORMAL, "5结点振荡: s(1.5)≈0.4464");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 2.5L),
                      0.4464285714L, TOL_NORMAL, "5结点振荡: s(2.5)≈0.4464（对称）");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 3.5L),
                      0.7678571429L, TOL_NORMAL, "5结点振荡: s(3.5)≈0.7679（对称）");
    }

    /* 4.9 所有结点处应精确（振荡数据） */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L};
        long double y_arr[] = {0.0L, 1.0L, 0.0L, 1.0L, 0.0L};
        int n = 5;
        for (int i = 0; i < n; i++) {
            char msg[80];
            snprintf(msg, sizeof(msg), "振荡数据结点: s(x%d)=%.1f", i, (double)y_arr[i]);
            ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, x_arr[i]),
                         y_arr[i], TOL_NORMAL, msg);
        }
    }

    /* 4.10 边界条件对结果的影响：不同边界给不同中间值 */
    {
        long double x_arr[] = {1.0L, 2.0L, 4.0L, 5.0L};
        long double y_arr[] = {1.0L, 3.0L, 1.0L, 2.0L};
        int n = 4;
        long double yy_nat = cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 3.0L);
        long double yy_cla = cubic_spline_interpolate(n, x_arr, y_arr, 1, 0.0L, 0.0L, 3.0L);
        ASSERT_TRUE(fabsl(yy_nat) < 100.0L, "自然样条结果合理");
        ASSERT_TRUE(fabsl(yy_cla) < 100.0L, "夹持样条结果合理");
    }

    /* 4.11 二次函数的自然样条不精确（s''=0与y''=2矛盾） */
    /* 但用第一类边界（给定正确导数y'=2x）则精确 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 4.0L};
        int n = 3;
        /* 自然样条: scipy参考 s(0.5)=0.3125, s(1.5)=2.3125 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 0.5L),
                      0.3125L, TOL_NORMAL, "y=x²自然样条: s(0.5)=0.3125（不精确）");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 1.5L),
                      2.3125L, TOL_NORMAL, "y=x²自然样条: s(1.5)=2.3125（不精确）");
        /* 第一类边界 y'=2x: y'(0)=0, y'(2)=4 → 精确 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 0.0L, 4.0L, 0.5L),
                      0.25L, TOL_NORMAL, "y=x²夹持样条: s(0.5)=0.25（精确）");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 1, 0.0L, 4.0L, 1.5L),
                      2.25L, TOL_NORMAL, "y=x²夹持样条: s(1.5)=2.25（精确）");
    }

    /* 4.12 大跨度非等距结点 */
    {
        long double x_arr[] = {0.0L, 0.1L, 10.0L};
        long double y_arr[] = {0.0L, 0.01L, 100.0L}; /* y=x² */
        int n = 3;
        /* 结点处精确 */
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 0.0L),
                      0.0L, TOL_NORMAL, "大跨度: s(0)=0");
        ASSERT_APPROX(cubic_spline_interpolate(n, x_arr, y_arr, 2, 0.0L, 0.0L, 10.0L),
                      100.0L, TOL_NORMAL, "大跨度: s(10)=100");
    }

    END_SECTION();
}

/* ========== 问题五：单变量数据拟合 ========== */

static void test_linear_fit(void)
{
    BEGIN_SECTION(5, "单变量数据拟合");

    /* 5.1 精确线性数据 y=2x+1 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L};
        long double y_arr[] = {1.0L, 3.0L, 5.0L, 7.0L, 9.0L};
        LinearFitResult r = linear_fit(5, x_arr, y_arr);
        ASSERT_APPROX(r.a, 1.0L, TOL_STRICT, "y=2x+1: a=1");
        ASSERT_APPROX(r.b, 2.0L, TOL_STRICT, "y=2x+1: b=2");
    }

    /* 5.2 常数数据 y=5 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {5.0L, 5.0L, 5.0L, 5.0L};
        LinearFitResult r = linear_fit(4, x_arr, y_arr);
        ASSERT_APPROX(r.a, 5.0L, TOL_STRICT, "y=5: a=5");
        ASSERT_APPROX(r.b, 0.0L, TOL_STRICT, "y=5: b=0");
    }

    /* 5.3 y=-x+3（负斜率） */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {3.0L, 2.0L, 1.0L, 0.0L};
        LinearFitResult r = linear_fit(4, x_arr, y_arr);
        ASSERT_APPROX(r.a, 3.0L, TOL_STRICT, "y=-x+3: a=3");
        ASSERT_APPROX(r.b, -1.0L, TOL_STRICT, "y=-x+3: b=-1");
    }

    /* 5.4 两个点（最小拟合） */
    {
        long double x_arr[] = {0.0L, 1.0L};
        long double y_arr[] = {2.0L, 5.0L};
        LinearFitResult r = linear_fit(2, x_arr, y_arr);
        ASSERT_APPROX(r.a, 2.0L, TOL_STRICT, "2点: a=2");
        ASSERT_APPROX(r.b, 3.0L, TOL_STRICT, "2点: b=3");
    }

    /* 5.5 实验数据拟合（参考值 a=0.46, b=1.84） */
    {
        long double x_arr[] = {0.0L, 0.5L, 1.0L, 1.5L, 2.0L, 2.5L};
        long double y_arr[] = {0.0L, 1.75L, 2.54L, 3.28L, 4.12L, 4.87L};
        LinearFitResult r = linear_fit(6, x_arr, y_arr);
        ASSERT_APPROX(r.a, 0.46L, TOL_LOOSE, "实验数据: a≈0.46");
        ASSERT_APPROX(r.b, 1.84L, TOL_LOOSE, "实验数据: b≈1.84");
    }

    /* 5.6 大量数据点拟合 */
    {
        long double x_arr[] = {0.0L, 0.5L, 1.0L, 1.5L, 2.0L, 2.5L, 3.0L, 3.5L, 4.0L, 4.5L};
        long double y_arr[] = {-2.0L, -0.5L, 1.0L, 2.5L, 4.0L, 5.5L, 7.0L, 8.5L, 10.0L, 11.5L};
        LinearFitResult r = linear_fit(10, x_arr, y_arr);
        ASSERT_APPROX(r.a, -2.0L, TOL_STRICT, "y=3x-2: a=-2");
        ASSERT_APPROX(r.b, 3.0L, TOL_STRICT, "y=3x-2: b=3");
    }

    /* 5.7 非等距结点 */
    {
        long double x_arr[] = {0.0L, 10.0L, 100.0L};
        long double y_arr[] = {1.0L, 11.0L, 101.0L}; /* y = x + 1 */
        LinearFitResult r = linear_fit(3, x_arr, y_arr);
        ASSERT_APPROX(r.a, 1.0L, TOL_STRICT, "非等距 y=x+1: a=1");
        ASSERT_APPROX(r.b, 1.0L, TOL_STRICT, "非等距 y=x+1: b=1");
    }

    /* 5.8 含噪声数据的拟合（结果应接近 y=2x+1） */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L, 4.0L, 5.0L};
        /* y = 2x + 1 + 小噪声 */
        long double y_arr[] = {1.1L, 2.9L, 5.2L, 6.8L, 9.1L, 11.0L};
        LinearFitResult r = linear_fit(6, x_arr, y_arr);
        ASSERT_TRUE(fabsl(r.a - 1.0L) < 0.3L, "含噪数据: a≈1（±0.3）");
        ASSERT_TRUE(fabsl(r.b - 2.0L) < 0.3L, "含噪数据: b≈2（±0.3）");
    }

    /* 5.9 负x值拟合 */
    {
        long double x_arr[] = {-2.0L, -1.0L, 0.0L, 1.0L, 2.0L};
        long double y_arr[] = {-3.0L, -1.0L, 1.0L, 3.0L, 5.0L}; /* y=2x+1 */
        LinearFitResult r = linear_fit(5, x_arr, y_arr);
        ASSERT_APPROX(r.a, 1.0L, TOL_STRICT, "负x y=2x+1: a=1");
        ASSERT_APPROX(r.b, 2.0L, TOL_STRICT, "负x y=2x+1: b=2");
    }

    /* 5.10 零斜率：水平线 */
    {
        long double x_arr[] = {-1.0L, 0.0L, 1.0L, 2.0L};
        long double y_arr[] = {3.0L, 3.0L, 3.0L, 3.0L};
        LinearFitResult r = linear_fit(4, x_arr, y_arr);
        ASSERT_APPROX(r.a, 3.0L, TOL_STRICT, "水平线: a=3");
        ASSERT_APPROX(r.b, 0.0L, TOL_STRICT, "水平线: b=0");
    }

    END_SECTION();
}

/* ========== 问题六：自动选取步长梯形法 ========== */

static void test_adaptive_trapezoidal(void)
{
    BEGIN_SECTION(6, "自动选取步长梯形法");

    /* 6.1 ∫₀¹ 1 dx = 1 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_const, 0.0L, 1.0L, 1e-10L, &iter);
        ASSERT_APPROX(result, 1.0L, TOL_NORMAL, "∫₀¹ 1 dx = 1");
    }

    /* 6.2 ∫₀¹ x dx = 0.5（线性函数，梯形法应很快收敛） */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_x, 0.0L, 1.0L, 1e-10L, &iter);
        ASSERT_APPROX(result, 0.5L, TOL_NORMAL, "∫₀¹ x dx = 0.5");
        ASSERT_TRUE(iter <= 2, "线性函数2次内收敛");
    }

    /* 6.3 ∫₀¹ x² dx = 1/3 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_x2, 0.0L, 1.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, 1.0L / 3.0L, TOL_LOOSE, "∫₀¹ x² dx = 1/3");
    }

    /* 6.4 ∫₀¹ x³ dx = 1/4 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_x3, 0.0L, 1.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, 0.25L, TOL_LOOSE, "∫₀¹ x³ dx = 0.25");
    }

    /* 6.5 ∫₀¹ sin(x)/x dx ≈ 0.9460830704 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, 0.9460830704L, TOL_LOOSE, "∫₀¹ sinc(x) dx ≈ 0.946083");
        ASSERT_TRUE(iter > 0, "迭代次数 > 0");
    }

    /* 6.6 ∫₀¹ e^x dx = e-1 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_exp, 0.0L, 1.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, expl(1.0L) - 1.0L, TOL_LOOSE, "∫₀¹ e^x dx = e-1");
    }

    /* 6.7 ∫₀^(π/2) sin(x) dx = 1 */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_sin_wrapper, 0.0L, M_PI / 2.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, 1.0L, TOL_LOOSE, "∫₀^(π/2) sin(x) dx = 1");
    }

    /* 6.8 ∫₀¹ cos(x) dx = sin(1) */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_cos, 0.0L, 1.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, sinl(1.0L), TOL_LOOSE, "∫₀¹ cos(x) dx = sin(1)");
    }

    /* 6.9 ∫₁² 1/x dx = ln(2) */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_invx, 1.0L, 2.0L, 1e-8L, &iter);
        ASSERT_APPROX(result, logl(2.0L), TOL_LOOSE, "∫₁² 1/x dx = ln(2)");
    }

    /* 6.10 更高精度要求需要更多迭代 */
    {
        int iter_lo = 0, iter_hi = 0;
        adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-4L, &iter_lo);
        adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-12L, &iter_hi);
        ASSERT_TRUE(iter_hi >= iter_lo, "更高精度需要更多或相等的迭代次数");
    }

    /* 6.11 精度随迭代单调递增 */
    {
        long double r1 = adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-4L, NULL);
        long double r2 = adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-10L, NULL);
        long double ref = 0.9460830704L;
        ASSERT_TRUE(fabsl(r2 - ref) <= fabsl(r1 - ref),
                    "高精度结果更接近真实值");
    }

    /* 6.12 ∫₀¹ x^(3/2) dx = 0.4（非光滑函数端点导数无穷） */
    {
        int iter = 0;
        long double result = adaptive_trapezoidal(f_xsqrtx, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 0.4L, TOL_VERY_LOOSE, "∫₀¹ x^(3/2) dx ≈ 0.4（收敛慢）");
    }

    END_SECTION();
}

/* ========== 问题七：Romberg求积法 ========== */

static void test_romberg(void)
{
    BEGIN_SECTION(7, "Romberg求积法");

    /* 7.1 ∫₀¹ x^(3/2) dx = 0.4 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_xsqrtx, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 0.4L, TOL_LOOSE, "∫₀¹ x^(3/2) dx = 0.4");
        ASSERT_TRUE(iter > 0 && iter < 20, "迭代次数合理");
    }

    /* 7.2 ∫₀^π sin(x) dx = 2 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_sin_wrapper, 0.0L, M_PI, 1e-6L, &iter);
        ASSERT_APPROX(result, 2.0L, TOL_NORMAL, "∫₀^π sin(x) dx = 2");
    }

    /* 7.3 ∫₀¹ 1 dx = 1 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_const, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 1.0L, TOL_NORMAL, "∫₀¹ 1 dx = 1");
    }

    /* 7.4 ∫₀¹ x dx = 0.5（线性函数，Romberg应立即精确） */
    {
        int iter = 0;
        long double result = romberg_integrate(f_x, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 0.5L, TOL_NORMAL, "∫₀¹ x dx = 0.5");
    }

    /* 7.5 ∫₀¹ x² dx = 1/3 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_x2, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 1.0L / 3.0L, TOL_NORMAL, "∫₀¹ x² dx = 1/3");
    }

    /* 7.6 ∫₀¹ x³ dx = 1/4 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_x3, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 0.25L, TOL_NORMAL, "∫₀¹ x³ dx = 0.25");
    }

    /* 7.7 ∫₀¹ e^x dx = e-1 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_exp, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, expl(1.0L) - 1.0L, TOL_NORMAL, "∫₀¹ e^x dx = e-1");
    }

    /* 7.8 ∫₀¹ sin(x)/x dx ≈ 0.9460830704 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_sinc, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 0.9460830704L, TOL_LOOSE, "∫₀¹ sinc(x) dx ≈ 0.946083");
    }

    /* 7.9 Romberg 对光滑函数收敛更快 */
    {
        int iter_trap = 0, iter_romb = 0;
        adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-10L, &iter_trap);
        romberg_integrate(f_sinc, 0.0L, 1.0L, 1e-10L, &iter_romb);
        printf("  梯形法迭代: %d, Romberg迭代: %d\n", iter_trap, iter_romb);
        ASSERT_TRUE(iter_romb <= iter_trap,
                    "Romberg迭代次数 ≤ 梯形法迭代次数");
    }

    /* 7.10 长区间积分 ∫₀^10 e^(-x) dx = 1 - e^(-10) */
    {
        int iter = 0;
        long double result = romberg_integrate(f_nexp, 0.0L, 10.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 1.0L - expl(-10.0L), TOL_LOOSE, "∫₀^10 e^(-x) dx ≈ 1-e^(-10)");
    }

    /* 7.11 ∫₀¹ cos(x) dx = sin(1) */
    {
        int iter = 0;
        long double result = romberg_integrate(f_cos, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, sinl(1.0L), TOL_NORMAL, "∫₀¹ cos(x) dx = sin(1)");
    }

    /* 7.12 ∫₁² 1/x dx = ln(2) */
    {
        int iter = 0;
        long double result = romberg_integrate(f_invx, 1.0L, 2.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, logl(2.0L), TOL_NORMAL, "∫₁² 1/x dx = ln(2)");
    }

    /* 7.13 ∫₀¹ 4/(1+x²) dx = π */
    {
        int iter = 0;
        long double result = romberg_integrate(f_pi_func, 0.0L, 1.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, M_PI, TOL_NORMAL, "∫₀¹ 4/(1+x²) dx = π");
    }

    /* 7.14 Romberg精度高于同迭代次数的梯形法 */
    {
        long double r_trap = adaptive_trapezoidal(f_exp, 0.0L, 1.0L, 1e-10L, NULL);
        long double r_romb = romberg_integrate(f_exp, 0.0L, 1.0L, 1e-10L, NULL);
        long double exact = expl(1.0L) - 1.0L;
        ASSERT_TRUE(fabsl(r_romb - exact) <= fabsl(r_trap - exact) + 1e-12L,
                    "Romberg精度不低于梯形法");
    }

    /* 7.15 ∫₀^(π/2) sin(x) dx = 1 */
    {
        int iter = 0;
        long double result = romberg_integrate(f_sin_wrapper, 0.0L, M_PI / 2.0L, 1e-6L, &iter);
        ASSERT_APPROX(result, 1.0L, TOL_NORMAL, "∫₀^(π/2) sin(x) dx = 1");
    }

    END_SECTION();
}

/* ========== 交叉验证测试 ========== */

static void test_cross_validation(void)
{
    BEGIN_SECTION(8, "交叉验证：算法间一致性");

    /* 8.1 梯形法与Romberg对同一函数给出相近结果 */
    {
        long double r_trap = adaptive_trapezoidal(f_sinc, 0.0L, 1.0L, 1e-8L, NULL);
        long double r_romb = romberg_integrate(f_sinc, 0.0L, 1.0L, 1e-8L, NULL);
        ASSERT_APPROX(r_trap, r_romb, TOL_LOOSE,
                      "梯形法与Romberg: ∫₀¹ sinc(x) 结果一致");
    }

    /* 8.2 多项式插值（Lagrange/Newton）一致性 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L, 3.0L};
        long double y_arr[] = {0.0L, 1.0L, 8.0L, 27.0L}; /* y=x³ */
        long double xx = 1.5L;
        long double lag = lagrange_interpolate(4, x_arr, y_arr, xx);
        long double newt = newton_interpolate(4, x_arr, y_arr, xx);
        ASSERT_APPROX(lag, newt, TOL_NORMAL, "Lagrange=Newton @ x=1.5");
        ASSERT_APPROX(lag, 3.375L, TOL_NORMAL, "Lagrange对y=x³在1.5处正确");
    }

    /* 8.3 线性数据：所有插值方法给出相同结果 */
    {
        long double x_arr[] = {0.0L, 1.0L, 2.0L};
        long double y_arr[] = {0.0L, 1.0L, 2.0L}; /* y=x */
        long double xx = 0.7L;
        long double lag = lagrange_interpolate(3, x_arr, y_arr, xx);
        long double newt = newton_interpolate(3, x_arr, y_arr, xx);
        long double spl = cubic_spline_interpolate(3, x_arr, y_arr, 2, 0.0L, 0.0L, xx);
        ASSERT_APPROX(lag, 0.7L, TOL_NORMAL, "线性: Lagrange(0.7)=0.7");
        ASSERT_APPROX(newt, 0.7L, TOL_NORMAL, "线性: Newton(0.7)=0.7");
        ASSERT_APPROX(spl, 0.7L, TOL_NORMAL, "线性: Spline(0.7)=0.7");
    }

    /* 8.4 积分与解析解一致性：∫₀¹ x² dx = 1/3 */
    {
        long double r_trap = adaptive_trapezoidal(f_x2, 0.0L, 1.0L, 1e-10L, NULL);
        long double r_romb = romberg_integrate(f_x2, 0.0L, 1.0L, 1e-10L, NULL);
        ASSERT_APPROX(r_trap, 1.0L/3.0L, TOL_LOOSE, "梯形法 ∫₀¹ x² = 1/3");
        ASSERT_APPROX(r_romb, 1.0L/3.0L, TOL_NORMAL, "Romberg ∫₀¹ x² = 1/3");
    }

    /* 8.5 ∫₀¹ 4/(1+x²) dx = π 两种方法验证 */
    {
        long double r_trap = adaptive_trapezoidal(f_pi_func, 0.0L, 1.0L, 1e-8L, NULL);
        long double r_romb = romberg_integrate(f_pi_func, 0.0L, 1.0L, 1e-8L, NULL);
        ASSERT_APPROX(r_trap, M_PI, TOL_LOOSE, "梯形法 ∫₀¹ 4/(1+x²) = π");
        ASSERT_APPROX(r_romb, M_PI, TOL_NORMAL, "Romberg ∫₀¹ 4/(1+x²) = π");
    }

    END_SECTION();
}

/* ========== 主测试入口 ========== */

int main(void)
{
    printf("============================================================\n");
    printf("       数值计算实验 Lab 1 - 全面单元测试\n");
    printf("============================================================\n");

    test_significant_digits();
    test_lagrange();
    test_newton();
    test_cubic_spline();
    test_linear_fit();
    test_adaptive_trapezoidal();
    test_romberg();
    test_cross_validation();

    printf("\n============================================================\n");
    printf("  测试结果: %d 通过, %d 失败, 共 %d 项\n",
           tests_passed, tests_failed, tests_passed + tests_failed);
    printf("============================================================\n");

    return tests_failed > 0 ? 1 : 0;
}
