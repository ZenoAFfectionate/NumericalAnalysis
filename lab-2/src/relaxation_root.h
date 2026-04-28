#ifndef RELAXATION_ROOT_H
#define RELAXATION_ROOT_H

#include "common.h"

/**
 * 问题九：松弛法迭代求根
 */

/**
 * 松弛法迭代求根
 * @param phi      迭代函数 φ(x)
 * @param dphi     φ 的导数 φ'(x)
 * @param x0       初始值
 * @param epsilon  精度要求（|x_{k+1} - x_k| < epsilon 时停止）
 * @param max_iter 最大迭代次数
 * @param iters    迭代次数（可为NULL）
 * @return         近似根
 */
long double relaxation_root(IterFunc phi, DerivFunc dphi,
                            long double x0, long double epsilon,
                            int max_iter, int *iters);

void relaxation_root_demo(void);

#endif /* RELAXATION_ROOT_H */
