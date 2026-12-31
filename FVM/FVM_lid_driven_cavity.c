#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define TOL 1e-6

double **allocateMatrix(int m, int n)
{
    double **matrix = (double **)malloc(m * sizeof(double *));
    for (int i = 0; i < m; i++)
    {
        matrix[i] = (double *)malloc(n * sizeof(double));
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

void domain_discretization(int N, double *x, double *y, double l)
{
    double dx, dy;
    dx = l / N;
    dy = l / N;
    for (int i = 0; i < N; i++)
    {
        x[i] = (i + 0.5) * dx;
        y[i] = (i + 0.5) * dy;
    }
}

void apply_BC(int N, double **U, double **p, double **V)
{
    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j <= N; j++)
        {
            V[i][0] = 0;
            V[i][N] = 0;
        }
    }

    for (int i = 0; i <= N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            U[0][j] = 0;
            U[N][j] = 0;
        }
    }
}

void SIMPLE_scheme(int N, double **U, double **V, double **pressure,
                   double Re, double *xloc, double *yloc, double length)
{
    double divergence = 1, residual, res_norm = 1, d, **U_center, **V_center, alpha = 0.3, D_wall;
    U_center = allocateMatrix(N, N);
    V_center = allocateMatrix(N, N);
    int iter = 0;

    FILE *fptr, *fptr1, *fptr2;
    fptr = fopen("output_SIMPLE.dat", "w");
    fptr1 = fopen("pressure_residual.dat", "w");
    fptr2 = fopen("residual.dat", "w");
    fprintf(fptr, "x-loc\ty-loc\tU\tV\tPressure\n");

    double **U_guess, **V_guess, **pressure_guess;
    U_guess = allocateMatrix(N + 1, N);
    V_guess = allocateMatrix(N, N + 1);
    pressure_guess = allocateMatrix(N, N);

    double **U_correction, **V_correction, **pressure_correction;
    U_correction = allocateMatrix(N + 1, N);
    V_correction = allocateMatrix(N, N + 1);
    pressure_correction = allocateMatrix(N, N);

    double dx, dy;
    dx = length / N;
    dy = length / N;

    // Coefficients of momentum equation for V control volume
    double De, Dw, Ds, Dn, F_ev, F_wv, F_sv, F_nv, **a_ev, **a_wv, **a_nv, **a_sv, **a_pv, **b_v;
    a_ev = allocateMatrix(N, N + 1);
    a_wv = allocateMatrix(N, N + 1);
    a_nv = allocateMatrix(N, N + 1);
    a_sv = allocateMatrix(N, N + 1);
    a_pv = allocateMatrix(N, N + 1);
    b_v = allocateMatrix(N, N + 1);

    // Coefficients of momentum equation for U control volume
    double F_eu, F_wu, F_su, F_nu, **a_eu, **a_wu, **a_nu, **a_su, **a_pu, **b_u;
    a_eu = allocateMatrix(N + 1, N);
    a_wu = allocateMatrix(N + 1, N);
    a_nu = allocateMatrix(N + 1, N);
    a_su = allocateMatrix(N + 1, N);
    a_pu = allocateMatrix(N + 1, N);
    b_u = allocateMatrix(N + 1, N);

    // Coefficients for pressure correction equation
    double **a_Pe, **a_Pw, **a_Pn, **a_Ps, **a_Pp, **b;
    a_Pe = allocateMatrix(N, N);
    a_Pw = allocateMatrix(N, N);
    a_Pn = allocateMatrix(N, N);
    a_Ps = allocateMatrix(N, N);
    a_Pp = allocateMatrix(N, N);
    b = allocateMatrix(N, N);

    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            pressure[i][j] = 0;
            pressure_guess[i][j] = 0;
            pressure_correction[i][j] = 0;
            b[i][j] = 0;
        }
    }
    for (int i = 0; i <= N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            U[i][j] = 0;
            U_guess[i][j] = 0;
            U_correction[i][j] = 0;
        }
    }
    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j <= N; j++)
        {
            V[i][j] = 0;
            V_guess[i][j] = 0;
            V_correction[i][j] = 0;
        }
    }

    apply_BC(N, U, pressure, V);

    De = dy / (Re * dx);
    Dw = dy / (Re * dx);
    Dn = dx / (Re * dy);
    Ds = dx / (Re * dy);
    D_wall = 2 * dx / (Re * dy);

    while (divergence > TOL && res_norm > TOL)
    {
        divergence = 0;
        for (int i = 1; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                a_eu[i][j] = 0;
                a_wu[i][j] = 0;
                a_nu[i][j] = 0;
                a_su[i][j] = 0;
                a_pu[i][j] = 0;
                b_u[i][j] = 0;
                // Assuming density as 1
                F_eu = 0.5 * (U[i + 1][j] + U[i][j]) * dy;
                F_wu = 0.5 * (U[i - 1][j] + U[i][j]) * dy;
                F_su = 0.5 * (V[i - 1][j] + V[i][j]) * dx;
                F_nu = 0.5 * (V[i - 1][j + 1] + V[i][j + 1]) * dx;

                a_eu[i][j] = De + fmax(-F_eu, 0);
                a_wu[i][j] = Dw + fmax(F_wu, 0);
                a_nu[i][j] = Dn + fmax(-F_nu, 0);
                a_su[i][j] = Ds + fmax(F_su, 0);
                a_pu[i][j] = a_eu[i][j] + a_wu[i][j] + a_nu[i][j] + a_su[i][j] +
                             F_eu - F_wu + F_nu - F_su;

                if (j == 0)
                {
                    a_pu[i][j] += D_wall;
                    b_u[i][j] += D_wall * 0; // bottom wall-no slip
                }
                if (j == N - 1)
                {
                    a_pu[i][j] += D_wall;
                    b_u[i][j] += D_wall * 1; // top lid
                }
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 1; j < N; j++)
            {
                a_ev[i][j] = 0;
                a_wv[i][j] = 0;
                a_nv[i][j] = 0;
                a_sv[i][j] = 0;
                a_pv[i][j] = 0;
                b_v[i][j] = 0;

                F_ev = 0.5 * (U[i + 1][j - 1] + U[i + 1][j]) * dy;
                F_wv = 0.5 * (U[i][j - 1] + U[i][j]) * dy;
                F_sv = 0.5 * (V[i][j - 1] + V[i][j]) * dx;
                F_nv = 0.5 * (V[i][j + 1] + V[i][j]) * dx;

                a_ev[i][j] = De + fmax(-F_ev, 0);
                a_wv[i][j] = Dw + fmax(F_wv, 0);
                a_nv[i][j] = Dn + fmax(-F_nv, 0);
                a_sv[i][j] = Ds + fmax(F_sv, 0);
                a_pv[i][j] = a_ev[i][j] + a_wv[i][j] + a_nv[i][j] + a_sv[i][j] +
                             F_ev - F_wv + F_nv - F_sv;

                if (i == 0)
                {
                    a_pv[i][j] += D_wall;
                    b_v[i][j] += D_wall * 0;
                }
                if (i == N - 1)
                {
                    a_pv[i][j] += D_wall;
                    b_v[i][j] += D_wall * 0;
                }
            }
        }

        for (int i = 1; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                b_u[i][j] += dy * (pressure_guess[i - 1][j] - pressure_guess[i][j]);
                double sum_nb = 0;

                if (i < N)
                {
                    sum_nb += a_eu[i][j] * U_guess[i + 1][j];
                }
                if (i > 1)
                {
                    sum_nb += a_wu[i][j] * U_guess[i - 1][j];
                }
                if (j < N - 1)
                {
                    sum_nb += a_nu[i][j] * U_guess[i][j + 1];
                }
                if (j > 0)
                {
                    sum_nb += a_su[i][j] * U_guess[i][j - 1];
                }

                U_guess[i][j] = (sum_nb + b_u[i][j]) / a_pu[i][j];
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 1; j < N; j++)
            {
                b_v[i][j] = dx * (pressure_guess[i][j - 1] - pressure_guess[i][j]);
                double sum_nb = 0;

                if (i < N - 1)
                {
                    sum_nb += a_ev[i][j] * V_guess[i + 1][j];
                }
                if (i > 0)
                {
                    sum_nb += a_wv[i][j] * V_guess[i - 1][j];
                }
                if (j < N - 1)
                {
                    sum_nb += a_nv[i][j] * V_guess[i][j + 1];
                }
                if (j > 1)
                {
                    sum_nb += a_sv[i][j] * V_guess[i][j - 1];
                }

                V_guess[i][j] = (sum_nb + b_v[i][j]) / a_pv[i][j];
            }
        }

        res_norm = 1;
        int pr_iter = 0;
        while (res_norm > TOL)
        {
            res_norm = 0;

            for (int i = 0; i < N; i++)
            {
                for (int j = 0; j < N; j++)
                {
                    a_Pe[i][j] = 0;
                    a_Pw[i][j] = 0;
                    a_Pn[i][j] = 0;
                    a_Ps[i][j] = 0;
                    a_Pp[i][j] = 0;

                    if (i < N - 1 && a_pu[i + 1][j] > 0)
                    {
                        a_Pe[i][j] = dy * dy / a_pu[i + 1][j];
                    }
                    if (i > 0 && a_pu[i][j] > 0)
                    {
                        a_Pw[i][j] = dy * dy / a_pu[i][j];
                    }
                    if (j < N - 1 && a_pv[i][j + 1] > 0)
                    {
                        a_Pn[i][j] = dx * dx / a_pv[i][j + 1];
                    }
                    if (j > 0 && a_pv[i][j] > 0)
                    {
                        a_Ps[i][j] = dx * dx / a_pv[i][j];
                    }

                    a_Pp[i][j] = a_Pe[i][j] + a_Pw[i][j] + a_Pn[i][j] + a_Ps[i][j];

                    b[i][j] = (U_guess[i][j] - U_guess[i + 1][j]) * dy +
                              (V_guess[i][j] - V_guess[i][j + 1]) * dx;

                    double sum_nb = 0;
                    pressure_correction[0][0] = 0;
                    pressure_correction[N - 1][N - 1] = 0;
                    pressure_correction[0][N - 1] = 0;
                    pressure_correction[N - 1][0] = 0;
                    if (i < N - 1)
                    {
                        sum_nb += a_Pe[i][j] * pressure_correction[i + 1][j];
                    }
                    if (i > 0)
                    {
                        sum_nb += a_Pw[i][j] * pressure_correction[i - 1][j];
                    }
                    if (j < N - 1)
                    {
                        sum_nb += a_Pn[i][j] * pressure_correction[i][j + 1];
                    }
                    if (j > 0)
                    {
                        sum_nb += a_Ps[i][j] * pressure_correction[i][j - 1];
                    }

                    pressure_correction[i][j] = (sum_nb + b[i][j]) / a_Pp[i][j];
                }
            }

            for (int i = 0; i < N; i++)
            {
                for (int j = 0; j < N; j++)
                {
                    double sum_nb = 0;

                    if (i < N - 1)
                    {
                        sum_nb += a_Pe[i][j] * pressure_correction[i + 1][j];
                    }
                    if (i > 0)
                    {
                        sum_nb += a_Pw[i][j] * pressure_correction[i - 1][j];
                    }
                    if (j < N - 1)
                    {
                        sum_nb += a_Pn[i][j] * pressure_correction[i][j + 1];
                    }
                    if (j > 0)
                    {
                        sum_nb += a_Ps[i][j] * pressure_correction[i][j - 1];
                    }

                    residual = fabs(sum_nb + b[i][j] - a_Pp[i][j] * pressure_correction[i][j]);
                    if (residual > res_norm)
                    {
                        res_norm = residual;
                    }
                }
            }

            pr_iter++;
            if (pr_iter == 100)
            {
                break;
            }
        }
        printf("pressure convergence iteration %d completed with residual %e\n", pr_iter, res_norm);
        // fprintf(fptr1, "Iteration %d\n", pr_iter);
        fprintf(fptr1, "%d\t%e\n", pr_iter, res_norm);

        for (int i = 1; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                U_correction[i][j] = -(dy / a_pu[i][j]) *
                                     (pressure_correction[i][j] - pressure_correction[i - 1][j]);
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 1; j < N; j++)
            {
                V_correction[i][j] = -(dx / a_pv[i][j]) *
                                     (pressure_correction[i][j] - pressure_correction[i][j - 1]);
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                U[i][j] = U_guess[i][j] + U_correction[i][j];
            }
        }
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                V[i][j] = V_guess[i][j] + V_correction[i][j];
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                d = (U[i + 1][j] - U[i][j]) * dy + (V[i][j + 1] - V[i][j]) * dx;

                if (fabs(d) > divergence)
                {
                    divergence = fabs(d);
                }
            }
        }
        for (int i = 0; i <= N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                U_guess[i][j] = U[i][j];
            }
        }

        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j <= N; j++)
            {
                V_guess[i][j] = V[i][j];
            }
        }
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                U_center[i][j] = 0.5 * (U[i][j] + U[i + 1][j]);
                V_center[i][j] = 0.5 * (V[i][j] + V[i][j + 1]);
            }
        }
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                pressure_guess[i][j] = pressure[i][j];
                pressure[i][j] = pressure_guess[i][j] + alpha * pressure_correction[i][j];
                pressure_correction[i][j] = 0;
            }
        }

        iter++;
        printf("iteration %d completed with residual %e\n", iter, divergence);
        fprintf(fptr2, "%d\t%e\n", iter, divergence);
        if (iter == 2500)
        {
            break;
        }
    }
    printf("Iterations: %d\n", iter);
    for (int i = 0; i < N; i++)
    {
        for (int j = 0; j < N; j++)
        {
            fprintf(fptr, "%.3lf\t%.3lf\t%lf\t%lf\t%lf\n",
                    xloc[i], yloc[j], U_center[i][j], V_center[i][j], pressure[i][j]);
        }
    }
}

int main()
{
    int N;
    double length, alpha, dt, Re;
    double *xloc, *yloc, **U, **V, **pressure;
    char line[100];

    FILE *fptr1;
    fptr1 = fopen("input_1.dat", "r");

    if (fptr1 == NULL)
    {
        printf("File not available\n");
    }

    fscanf(fptr1, "No. of nodes= %d", &N);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "Length= %lf", &length);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "Reynold's no.= %lf", &Re);
    fgets(line, sizeof(line), fptr1);
    fscanf(fptr1, "time step= %lf", &dt);

    xloc = malloc(N * sizeof(double));
    yloc = malloc(N * sizeof(double));

    U = allocateMatrix(N + 1, N);
    V = allocateMatrix(N, N + 1);
    pressure = allocateMatrix(N, N);

    domain_discretization(N, xloc, yloc, length);
    SIMPLE_scheme(N, U, V, pressure, Re, xloc, yloc, length);

    fclose(fptr1);

    return 0;
}