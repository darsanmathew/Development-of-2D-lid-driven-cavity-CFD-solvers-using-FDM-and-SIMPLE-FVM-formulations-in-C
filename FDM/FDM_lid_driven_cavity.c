#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define TOL 1e-6

void domain_discretization(int N, double *x, double *y, double l)
{
    double dx;
    dx = l / (N - 1);
    for (int i = 0; i < N; i++)
    {
        x[i] = i * dx;
        y[i] = i * dx;
    }
}

void apply_IC(int N, double **U, double **psi, double **zeta, double **V)
{
    for (int i = 0; i < N; i++)
    {
        U[i][0] = 0;
        V[i][0] = 0;

        U[i][N - 1] = 1;
        V[i][N - 1] = 0;
    }

    for (int j = 0; j < N; j++)
    {
        U[0][j] = 0;
        U[N - 1][j] = 0;

        V[0][j] = 0;
        V[N - 1][j] = 0;
    }
}

double **allocateMatrix(int N)
{
    double **matrix = (double **)malloc(N * sizeof(double *));
    for (int i = 0; i < N; i++)
    {
        matrix[i] = (double *)malloc(N * sizeof(double));
    }
    return matrix;
}

void freeMatrix(double **matrix, int N)
{
    for (int i = 0; i < N; i++)
    {
        free(matrix[i]);
    }
    free(matrix);
}

double calculate_norm(double *t, int N)
{
    double norm = 0, sum = 0;
    for (int i = 0; i < N; i++)
    {
        sum = sum + t[i] * t[i];
    }
    norm = sqrt(sum);
    return norm;
}

// s-Main diagonal, u-Bottom diagonal, v-Top diagonal
// y-temporary temperature matrix

void TDMA_xline(int N, int j, double **t, double **zeta, double dx)
{
    int M = N - 2;

    double *s = malloc(M * sizeof(double));
    double *u = malloc(M * sizeof(double));
    double *v = malloc(M * sizeof(double));
    double *y = malloc(M * sizeof(double));
    double *b = malloc(M * sizeof(double));

    if (!s || !u || !v || !y || !b)
    {
        printf("TDMA allocation failed\n");
        exit(1);
    }

    for (int i = 0; i < M; i++)
    {
        s[i] = -4;
        u[i] = 1;
        v[i] = 1;
        b[i] = -t[i + 1][j - 1] - t[i + 1][j + 1] - dx * dx * zeta[i + 1][j];
    }

    b[0] -= t[0][j];
    b[M - 1] -= t[N - 1][j];
    u[0] = 0;
    v[M - 1] = 0;

    for (int i = 1; i < M; i++)
    {
        double m = u[i] / s[i - 1];

        s[i] -= m * v[i - 1];
        b[i] -= m * b[i - 1];
    }

    y[M - 1] = b[M - 1] / s[M - 1];
    for (int i = M - 2; i >= 0; i--)
    {
        y[i] = (b[i] - v[i] * y[i + 1]) / s[i];
    }

    for (int i = 0; i < M; i++)
    {
        t[i + 1][j] = y[i];
    }

    free(s);
    free(u);
    free(v);
    free(y);
    free(b);
}

void FTCS_scheme(int N, double **U, double **V, double dt, double L, double **psi, double **zeta, double Re, double *locx, double *locy)
{
    double w = 1.2, *error, error_norm = 1, current_time = 0, **zeta_new, residual_norm = 1, *residual;
    int iter = 0;
    double dx = L / (N - 1);

    FILE *fptr, *fptr1, *fptr2;
    fptr = fopen("output_1.dat", "w");
    fptr1 = fopen("residual.dat", "w");
    fptr2 = fopen("streamline_res.dat", "w");

    residual = malloc((N * N + N) * sizeof(double));
    error = malloc((N * N + N) * sizeof(double));
    zeta_new = allocateMatrix(N);

    apply_IC(N, U, psi, zeta, V);
    while (error_norm > TOL)
    {
        iter++;
        int count1 = 0;
        error_norm = 0;

        for (int j = 1; j < N - 1; j++)
        {
            zeta[0][j] = -2 * (psi[1][j] - psi[0][j]) / (dx * dx);
            zeta[N - 1][j] = -2 * (psi[N - 2][j] - psi[N - 1][j]) / (dx * dx);
        }

        for (int i = 1; i < N - 1; i++)
        {
            zeta[i][0] = -2 * (psi[i][1] - psi[i][0]) / (dx * dx);
            zeta[i][N - 1] = -2 * (psi[i][N - 2] - psi[i][N - 1]) / (dx * dx) - 2 * U[i][N - 1] / dx;
        }
        for (int i = 1; i < N - 1; i++)
        {
            for (int j = 1; j < N - 1; j++)
            {
                zeta_new[i][j] = zeta[i][j] - 0.5 * dt / dx * (U[i][j] * (zeta[i + 1][j] - zeta[i - 1][j]) + V[i][j] * (zeta[i][j + 1] - zeta[i][j - 1])) +
                                 dt / (dx * dx * Re) * (zeta[i + 1][j] + zeta[i - 1][j] + zeta[i][j + 1] + zeta[i][j - 1] - 4 * zeta[i][j]);

                error[count1] = fabs(zeta_new[i][j] - zeta[i][j]);
                count1++;
            }
        }

        error_norm = calculate_norm(error, count1);

        for (int i = 1; i < N - 1; i++)
        {
            for (int j = 1; j < N - 1; j++)
            {
                zeta[i][j] += w * (zeta_new[i][j] - zeta[i][j]);
            }
        }
        int psi_iter = 0;
        int count2 = 0;
        residual_norm = 1;
        // fprintf(fptr2, "iteration %d\n", iter);
        while (residual_norm > TOL)
        {
            int count2 = 0;
            residual_norm = 0;
            for (int j = 1; j < N - 1; j++)
            {
                TDMA_xline(N, j, psi, zeta, dx);
            }

            for (int i = 1; i < N - 1; i++)
            {
                for (int j = 1; j < N - 1; j++)
                {
                    residual[count2] = fabs(
                        (psi[i + 1][j] + psi[i - 1][j] + psi[i][j + 1] +
                         psi[i][j - 1] - 4 * psi[i][j]) /
                            (dx * dx) +
                        zeta[i][j]);

                    count2++;
                }
            }
            residual_norm = calculate_norm(residual, count2);
            psi_iter++;
            if (psi_iter == 500)
            {
                break;
            }
        }
        printf("Overall Iteration: %d\tError norm: %e\n", iter, error_norm);
        printf("TDMA iterations done: %d\t residual norm: %e\n", psi_iter, residual_norm);
        // fprintf(fptr2, "%d\t%e\n", psi_iter, residual_norm);
        for (int i = 1; i < N - 1; i++)
        {
            for (int j = 1; j < N - 1; j++)
            {
                U[i][j] = (psi[i][j + 1] - psi[i][j - 1]) / (2 * dx);
                V[i][j] = -(psi[i + 1][j] - psi[i - 1][j]) / (2 * dx);
            }
        }
        fprintf(fptr1, "%d\t%e\n", iter, error_norm);
    }
    fprintf(fptr, "iterations done: %d\n", iter);
    fprintf(fptr, "x-loc\ty-loc\tvorticity\tsream function\tU\tV\n");
    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            fprintf(fptr, "%lf %lf %lf %lf %lf %lf \n", locx[i], locy[j],
                    zeta[i][j], psi[i][j], U[i][j], V[i][j]);
        }
    }
}

int main()
{
    int N;
    double length, alpha, dt, Re;
    double *locx, *locy, **U, **V, **psi, **zeta;
    char line[100];

    FILE *fptr1;
    fptr1 = fopen("input_1.dat", "r");

    if (fptr1 == NULL)
    {
        printf("File not available");
    }

    fscanf(fptr1, "No. of nodes= %d", &N);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "Length= %lf", &length);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "Reynold's no.= %lf", &Re);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "time step= %lf", &dt);

    locx = malloc(N * sizeof(double));
    locy = malloc(N * sizeof(double));
    U = allocateMatrix(N);
    V = allocateMatrix(N);
    psi = allocateMatrix(N);
    zeta = allocateMatrix(N);

    domain_discretization(N, locx, locy, length);
    FTCS_scheme(N, U, V, dt, length, psi, zeta, Re, locx, locy);

    fclose(fptr1);

    return 0;
}