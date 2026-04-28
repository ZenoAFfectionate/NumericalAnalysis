#ifndef ITERATIVE_LINEAR_H
#define ITERATIVE_LINEAR_H

#include "common.h"

/**
 * 问题五~七：迭代法求解线性方程组
 * Jacobi迭代、Gauss-Seidel迭代、松弛法（SOR）
 */

/**
 * Jacobi迭代法
 * @param n        阶数
 * @param A        系数矩阵（n*n 行优先），不会被修改
 * @param b        右端项（n），不会被修改
 * @param y0       初始向量（n）
 * @param x        解向量（n），输出
 * @param epsilon  精度要求
 * @param max_iter 最大迭代次数
 * @param iters    实际迭代次数（可为NULL）
 * @return         NUM_SUCCESS=成功, NUM_ERR_SING=奇异, NUM_ERR_CONV=未收敛
 */
int jacobi_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters);

/**
 * Gauss-Seidel迭代法
 */
int seidel_iter(int n, const long double *A, const long double *b,
                const long double *y0, long double *x,
                long double epsilon, int max_iter, int *iters);

/**
 * 松弛迭代法（SOR）
 * @param omega 松弛因子（1<omega<2 为超松弛，omega=1 退化为 Seidel）
 */
int sor_iter(int n, const long double *A, const long double *b,
             const long double *y0, long double *x,
             long double omega, long double epsilon,
             int max_iter, int *iters);

void jacobi_demo(void);
void seidel_demo(void);
void sor_demo(void);

#endif /* ITERATIVE_LINEAR_H */
