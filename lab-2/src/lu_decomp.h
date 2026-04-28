#ifndef LU_DECOMP_H
#define LU_DECOMP_H

#include "common.h"

/**
 * 问题四：LU直接分解法
 *
 * 将A分解为 L*U，然后解 LY=b, UX=Y
 * L为单位下三角矩阵，U为上三角矩阵
 */

/**
 * LU分解法求解线性方程组
 * @param n       阶数
 * @param A       系数矩阵（n*n 行优先），函数内部会修改（原位存储L/U）
 * @param b       右端项（n），函数内部会修改
 * @param x       解向量（n），输出
 * @param L       下三角矩阵输出（n*n，可为NULL）
 * @param U       上三角矩阵输出（n*n，可为NULL）
 * @param epsilon 容限
 * @return        NUM_SUCCESS=成功, NUM_ERR_SING=失败
 */
int lu_decompose(int n, long double *A, long double *b,
                 long double *x, long double *L, long double *U,
                 long double epsilon);

void lu_decomp_demo(void);

#endif /* LU_DECOMP_H */
