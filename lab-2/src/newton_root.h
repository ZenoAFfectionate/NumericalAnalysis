#ifndef NEWTON_ROOT_H
#define NEWTON_ROOT_H

#include "common.h"

/**
 * 问题十：牛顿法求根
 *
 * 给定 f(x) 和 f'(x)，迭代公式：
 *   x_{k+1} = x_k - f(x_k) / f'(x_k)
 */

/**
 * 牛顿法求根
 * @param f        目标函数
 * @param df       导数函数
 * @param x0       初始值
 * @param epsilon  精度要求（|x_{k+1} - x_k| < epsilon 时停止）
 * @param max_iter 最大迭代次数
 * @param iters    迭代次数（可为NULL）
 * @return         近似根
 */
long double newton_root(RootFunc f, DerivFunc df,
                        long double x0, long double epsilon,
                        int max_iter, int *iters);

void newton_root_demo(void);

#endif /* NEWTON_ROOT_H */
