#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define T_INIT 0.0
#define T_FINISH 1.0
#define DT 1e-4

#define N 20
#define DX (1.0 / (double)N)

#define SYS_SIZE (N - 1) 

double InitFunc(double x) {
    if (x < 0.5) return 0.0;
    else return 1.0;
}

// LU分解
void lu_decompose_inplace(double A[SYS_SIZE][SYS_SIZE]) {
    for (int i = 0; i < SYS_SIZE; i++) {
        // U
        for (int j = i; j < SYS_SIZE; j++) {
            for (int k = 0; k < i; k++) {
                A[i][j] -= A[i][k] * A[k][j];
            }
        }
        // L
        for (int j = i + 1; j < SYS_SIZE; j++) {
            for (int k = 0; k < i; k++) {
                A[j][i] -= A[j][k] * A[k][i];
            }
            A[j][i] /= A[i][i];
        }
    }
}

// Ax = b 
void lu_solve(double LU[SYS_SIZE][SYS_SIZE], double b[SYS_SIZE], double x[SYS_SIZE]) {
    double y[SYS_SIZE];

    // 前進代入 
    for (int i = 0; i < SYS_SIZE; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++) {
            y[i] -= LU[i][j] * y[j];
        }
    }

    // 後退代入 
    for (int i = SYS_SIZE - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < SYS_SIZE; j++) {
            x[i] -= LU[i][j] * x[j];
        }
        x[i] /= LU[i][i];
    }
}

int main(void) {

	int steps = (int)(T_FINISH-T_INIT)/DT;

    //int steps = (int)((T_FINISH - T_INIT) / DT);
    double a = DT / (DX * DX); 

    double u[N + 1], u_next[N + 1];

    
    for (int i = 0; i <= N; i++) {
        double x = DX * i;
        u[i] = InitFunc(x);
    }

    // ---- 行列 A   ----
    double A[SYS_SIZE][SYS_SIZE] = {0};

    for (int i = 0; i < SYS_SIZE; i++) {
        A[i][i] = 1.0 + 2.0 * a;       // 対角成分
        if (i > 0) A[i][i - 1] = -a;   // 左隣
        if (i < SYS_SIZE - 1) A[i][i + 1] = -a; // 右隣
    }

    // ---- LU分解 ----
    lu_decompose_inplace(A);

    // ---- 時間発展 ----
    for (int t = 0; t < steps; t++) {
        double b[SYS_SIZE];
        double x[SYS_SIZE];

        // b
        for (int i = 0; i < SYS_SIZE; i++) {
            b[i] = u[i + 1];
        }

        // 境界条件
        b[0] += a * 0.0; 
        b[SYS_SIZE - 1] += a * 0.0; 

        // 連立方程式
        lu_solve(A, b, x);

        u_next[0] = 0.0;       // 境界条件
        u_next[N] = 0.0;       // 境界条件
        for (int i = 0; i < SYS_SIZE; i++) {
            u_next[i + 1] = x[i];
        }

        for (int i = 0; i <= N; i++) {
            u[i] = u_next[i];
        }
    }
    for (int i = 0; i <= N; i++)
        printf("%f %f\n", DX * i, u[i]);
    /*FILE *fp = fopen("ex7-3.txt", "w");
    if (fp == NULL) {
        printf("ファイルを開けませんでした。\n");
        return 1;
    }
    for (int i = 0; i <= N; i++)
        fprintf(fp, "%f %f\n", DX * i, u[i]);
    fclose(fp);*/


    return 0;
}