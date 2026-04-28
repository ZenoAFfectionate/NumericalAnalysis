#ifndef CUBIC_SPLINE_H
#define CUBIC_SPLINE_H

/**
 * 问题四：三次样条插值
 *
 * 输入：插值结点 {(x0,y0),...,(xn,yn)}，边界条件类型及参数，待近似值 xx
 * 输出：xx 对应的函数近似值 yy
 *
 * 边界条件类型：
 *   type=1: 第一类边界条件（给定端点微商 m_0, m_n）
 *   type=2: 第二类边界条件（给定端点二阶微商 M_0=0, M_n=0，即自然样条）
 */

/**
 * 三次样条插值
 * @param n       插值结点个数
 * @param x_arr   插值结点的x坐标数组
 * @param y_arr   插值结点的y坐标数组
 * @param bc_type 边界条件类型 (1 或 2)
 * @param m0      边界条件：左端微商（bc_type=1时使用）
 * @param mn      边界条件：右端微商（bc_type=1时使用）
 * @param xx      待近似的自变量值
 * @return        yy - 插值结果
 */
long double cubic_spline_interpolate(int n, const long double *x_arr,
                                      const long double *y_arr,
                                      int bc_type, long double m0, long double mn,
                                      long double xx);

/**
 * 从数据文件读取插值结点并执行三次样条插值
 * @param data_file 数据文件路径
 * @param xx        待近似的自变量值
 */
void cubic_spline_demo(const char *data_file, long double xx);

#endif /* CUBIC_SPLINE_H */
