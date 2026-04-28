#ifndef SIGNIFICANT_DIGITS_H
#define SIGNIFICANT_DIGITS_H

/**
 * 问题一：有效数字丢失现象
 *
 * 两个理论上等价的函数：
 *   f1(x) = sqrt(x) * (sqrt(x+1) - sqrt(x))
 *   f2(x) = sqrt(x) / (sqrt(x+1) + sqrt(x))
 * 当x增大时，f1(x) 会出现有效数字丢失现象
 */

/* 模拟函数 f1(x) = sqrt(x) * (sqrt(x+1) - sqrt(x)) */
long double sig_func_1(long double x);

/* 模拟函数 f2(x) = sqrt(x) / (sqrt(x+1) + sqrt(x)) */
long double sig_func_2(long double x);

/**
 * 观察有效数字丢失现象
 * 对 x = 1, 10, 100, ..., 10^15 分别计算 f1(x) 和 f2(x)
 * 并打印比较结果
 */
void significant_digits_demo(void);

#endif /* SIGNIFICANT_DIGITS_H */
