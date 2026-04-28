#ifndef LINEAR_FIT_H
#define LINEAR_FIT_H

/**
 * 问题五：单变量数据拟合
 *
 * 输入：数据 {(x0,y0),...,(xn,yn)}
 * 输出：线性拟合函数的截距 a 与斜率 b
 *       y = a + b*x
 */

/**
 * 线性拟合结果
 */
typedef struct {
    long double a;  /* 截距 */
    long double b;  /* 斜率 */
} LinearFitResult;

/**
 * 单变量线性数据拟合
 * @param n     数据点个数
 * @param x_arr 数据点的x坐标数组
 * @param y_arr 数据点的y坐标数组
 * @return      拟合结果 {a, b}
 */
LinearFitResult linear_fit(int n, const long double *x_arr, const long double *y_arr);

/**
 * 从数据文件读取数据并执行线性拟合
 * @param data_file 数据文件路径
 */
void linear_fit_demo(const char *data_file);

#endif /* LINEAR_FIT_H */
