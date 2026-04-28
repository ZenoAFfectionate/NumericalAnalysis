#ifndef COMMON_H
#define COMMON_H

/**
 * common.h - 公共定义
 *
 * 统一矩阵访问宏、函数指针类型、错误码
 */

/* 矩阵访问宏：A 为 n×n 行优先一维数组 */
#define MAT(A, n, i, j) ((A)[(i) * (n) + (j)])

/* 函数指针类型 */
typedef long double (*RootFunc)(long double x);   /* f(x) */
typedef long double (*IterFunc)(long double x);   /* φ(x) */
typedef long double (*DerivFunc)(long double x);  /* f'(x) 或 φ'(x) */

/* 统一错误码 */
#define NUM_SUCCESS    0    /* 成功 */
#define NUM_ERR_SING  (-1)  /* 矩阵奇异 / 分解失败 */
#define NUM_ERR_CONV  (-2)  /* 未收敛 */
#define NUM_ERR_PARAM (-3)  /* 参数错误（预留，如区间不合法、除零） */

#endif /* COMMON_H */
