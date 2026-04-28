#ifndef GAUSS_ELIM_H
#define GAUSS_ELIM_H

#include "common.h"

/**
 * 问题一~三：高斯消去法（顺序、列主元、全主元）
 *
 * 求解线性方程组 Ax = b
 * 矩阵A使用一维数组行优先存储：A[i*n + j] 对应 a_{ij} (0-based)
 */

/**
 * 顺序高斯消去法
 * @param n       方程组阶数
 * @param A       系数矩阵（n*n 行优先），函数内部会修改
 * @param b       右端项（n），函数内部会修改
 * @param x       解向量（n），输出
 * @param epsilon 小主元容限
 * @return        NUM_SUCCESS=成功, NUM_ERR_SING=奇异矩阵
 */
int gauss_sequential(int n, long double *A, long double *b,
                     long double *x, long double epsilon);

/**
 * 列主元高斯消去法
 */
int gauss_column_pivot(int n, long double *A, long double *b,
                       long double *x, long double epsilon);

/**
 * 全主元高斯消去法
 */
int gauss_full_pivot(int n, long double *A, long double *b,
                     long double *x, long double epsilon);

void gauss_sequential_demo(void);
void gauss_column_pivot_demo(void);
void gauss_full_pivot_demo(void);

#endif /* GAUSS_ELIM_H */
