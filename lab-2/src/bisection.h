#ifndef BISECTION_H
#define BISECTION_H

#include "common.h"

/**
 * 问题八：对分法求根
 */

/**
 * 对分法求根
 * @param f         连续函数
 * @param a         左端点
 * @param b         右端点
 * @param delta     函数值精度（|f(x_k)| < delta 时停止）
 * @param epsilon   区间精度（b_k - a_k <= epsilon 时停止）
 * @param max_iter  最大迭代次数
 * @param iters     迭代次数（可为NULL）
 * @return          近似根
 */
long double bisection(RootFunc f, long double a, long double b,
                      long double delta, long double epsilon,
                      int max_iter, int *iters);

void bisection_demo(void);

#endif /* BISECTION_H */
