/**
 * main.c - 数值计算实验二 主程序
 *
 * 包含十个数值计算问题的演示：
 * 1.  顺序高斯消去法
 * 2.  列主元高斯消去法
 * 3.  全主元高斯消去法
 * 4.  LU直接分解法
 * 5.  Jacobi迭代法
 * 6.  Gauss-Seidel迭代法
 * 7.  松弛迭代法（SOR）
 * 8.  对分法求根
 * 9.  松弛法迭代求根
 * 10. 牛顿法求根
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "src/gauss_elim.h"
#include "src/lu_decomp.h"
#include "src/iterative_linear.h"
#include "src/bisection.h"
#include "src/relaxation_root.h"
#include "src/newton_root.h"

static void print_menu(void)
{
    printf("\n");
    printf("============================================================\n");
    printf("         数值计算实验 - Lab 2\n");
    printf("============================================================\n");
    printf("  1.  顺序高斯消去法\n");
    printf("  2.  列主元高斯消去法\n");
    printf("  3.  全主元高斯消去法\n");
    printf("  4.  LU直接分解法\n");
    printf("  5.  Jacobi迭代法\n");
    printf("  6.  Gauss-Seidel迭代法\n");
    printf("  7.  松弛迭代法（SOR）\n");
    printf("  8.  对分法求根\n");
    printf("  9.  松弛法迭代求根\n");
    printf("  10. 牛顿法求根\n");
    printf("  0.  运行全部演示\n");
    printf("  q.  退出\n");
    printf("============================================================\n");
    printf("请选择: ");
}

static void run_all_demos(void)
{
    printf("\n");
    printf("###########################################################\n");
    printf("#           运行全部十个问题的演示                        #\n");
    printf("###########################################################\n");

    gauss_sequential_demo();
    printf("\n");

    gauss_column_pivot_demo();
    printf("\n");

    gauss_full_pivot_demo();
    printf("\n");

    lu_decomp_demo();
    printf("\n");

    jacobi_demo();
    printf("\n");

    seidel_demo();
    printf("\n");

    sor_demo();
    printf("\n");

    bisection_demo();
    printf("\n");

    relaxation_root_demo();
    printf("\n");

    newton_root_demo();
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
            gauss_sequential_demo();
            break;
        case 2:
            gauss_column_pivot_demo();
            break;
        case 3:
            gauss_full_pivot_demo();
            break;
        case 4:
            lu_decomp_demo();
            break;
        case 5:
            jacobi_demo();
            break;
        case 6:
            seidel_demo();
            break;
        case 7:
            sor_demo();
            break;
        case 8:
            bisection_demo();
            break;
        case 9:
            relaxation_root_demo();
            break;
        case 10:
            newton_root_demo();
            break;
        default:
            printf("无效选择，请重新输入。\n");
            break;
        }
    }

    return 0;
}
