#ifndef ROMBERG_H
#define ROMBERG_H

/**
 * 问题七：Romberg求积法
 *
 * 输入：被积函数 f(x)，积分区间 [a,b]，精度 epsilon
 * 输出：数值积分结果
 */

#ifndef ROMBERG_MAX_K
#define ROMBERG_MAX_K 20
#endif

/**
 * 被积函数指针类型
 */
typedef long double (*RombergIntegrandFunc)(long double x);

/**
 * Romberg求积法
 * @param f       被积函数
 * @param a       积分下界
 * @param b       积分上界
 * @param epsilon 精度要求
 * @param iterations 输出迭代次数（可为NULL）
 * @return        积分近似值
 */
long double romberg_integrate(RombergIntegrandFunc f, long double a, long double b,
                               long double epsilon, int *iterations);

/**
 * 演示：计算 ∫₀¹ x^(3/2) dx
 */
void romberg_demo(void);

#endif /* ROMBERG_H */
