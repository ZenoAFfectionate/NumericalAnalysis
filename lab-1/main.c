/**
 * main.c - 数值计算实验主程序
 *
 * 包含七个数值计算问题的演示：
 * 1. 有效数字丢失现象
 * 2. Lagrange插值
 * 3. Newton插值
 * 4. 三次样条插值
 * 5. 单变量数据拟合
 * 6. 自动选取步长梯形法
 * 7. Romberg求积法
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "src/significant_digits.h"
#include "src/lagrange.h"
#include "src/newton.h"
#include "src/cubic_spline.h"
#include "src/linear_fit.h"
#include "src/adaptive_trapezoidal.h"
#include "src/romberg.h"

static void print_menu(void)
{
    printf("\n");
    printf("============================================================\n");
    printf("         数值计算实验 - Lab 1\n");
    printf("============================================================\n");
    printf("  1. 有效数字丢失现象\n");
    printf("  2. Lagrange插值\n");
    printf("  3. Newton插值\n");
    printf("  4. 三次样条插值（测试1: 自然样条）\n");
    printf("  5. 三次样条插值（测试2: 第一类边界）\n");
    printf("  6. 单变量数据拟合\n");
    printf("  7. 自动选取步长梯形法\n");
    printf("  8. Romberg求积法\n");
    printf("  0. 运行全部演示\n");
    printf("  q. 退出\n");
    printf("============================================================\n");
    printf("请选择: ");
}

static void run_all_demos(void)
{
    printf("\n");
    printf("###########################################################\n");
    printf("#           运行全部七个问题的演示                        #\n");
    printf("###########################################################\n");

    significant_digits_demo();
    printf("\n");

    lagrange_demo("data/sin_table.txt", 1.75L);
    printf("\n");

    newton_demo("data/sin_table.txt", 1.75L);
    printf("\n");

    cubic_spline_demo("data/spline_test1.txt", 3.0L);
    printf("\n");

    cubic_spline_demo("data/spline_test2.txt", 28.5L);
    printf("\n");

    linear_fit_demo("data/fit_data.txt");
    printf("\n");

    adaptive_trapezoidal_demo();
    printf("\n");

    romberg_demo();
    printf("\n");

    printf("###########################################################\n");
    printf("#           全部演示运行完毕                              #\n");
    printf("###########################################################\n");
}

int main(int argc, char *argv[])
{
    /* 命令行模式：直接运行全部 */
    if (argc > 1 && strcmp(argv[1], "--all") == 0)
    {
        run_all_demos();
        return 0;
    }

    /* 交互模式 */
    char choice[16];
    while (1)
    {
        print_menu();
        if (scanf("%15s", choice) != 1) break;

        if (strcmp(choice, "q") == 0 || strcmp(choice, "Q") == 0)
        {
            printf("再见！\n");
            break;
        }

        int sel = atoi(choice);
        switch (sel)
        {
        case 0:
            run_all_demos();
            break;
        case 1:
            significant_digits_demo();
            break;
        case 2:
            lagrange_demo("data/sin_table.txt", 1.75L);
            break;
        case 3:
            newton_demo("data/sin_table.txt", 1.75L);
            break;
        case 4:
            cubic_spline_demo("data/spline_test1.txt", 3.0L);
            break;
        case 5:
            cubic_spline_demo("data/spline_test2.txt", 28.5L);
            break;
        case 6:
            linear_fit_demo("data/fit_data.txt");
            break;
        case 7:
            adaptive_trapezoidal_demo();
            break;
        case 8:
            romberg_demo();
            break;
        default:
            printf("无效选择，请重新输入。\n");
            break;
        }
    }

    return 0;
}
