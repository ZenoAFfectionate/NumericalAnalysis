#ifndef LAGRANGE_H
#define LAGRANGE_H

/**
 * 问题二：n次插值的Lagrange形式
 *
 * 输入：插值结点 {(x0,y0),...,(xn,yn)}，待近似值 xx
 * 输出：xx 对应的函数近似值 yy
 */

/**
 * Lagrange插值
 * @param n     插值结点个数
 * @param x_arr 插值结点的x坐标数组
 * @param y_arr 插值结点的y坐标数组
 * @param xx    待近似的自变量值
 * @return      yy - 插值结果
 */
long double lagrange_interpolate(int n, const long double *x_arr,
                                  const long double *y_arr, long double xx);

/**
 * 从数据文件读取插值结点并执行Lagrange插值
 * @param data_file 数据文件路径
 * @param xx        待近似的自变量值
 */
void lagrange_demo(const char *data_file, long double xx);

#endif /* LAGRANGE_H */
