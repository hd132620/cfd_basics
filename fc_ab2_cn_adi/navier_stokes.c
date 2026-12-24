#include "navier_stokes.h"
#include "poisson.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <sys/stat.h>

// 전역 변수: u, v, p (cell-centered)
double **u = NULL, **v = NULL, **p = NULL;

void ns_init(void) {
    u = (double **)malloc(NX * sizeof(double *));
    v = (double **)malloc(NX * sizeof(double *));
    p = (double **)malloc(NX * sizeof(double *));
    for (int i = 0; i < NX; i++) {
        u[i] = (double *)calloc(NY, sizeof(double));
        v[i] = (double *)calloc(NY, sizeof(double));
        p[i] = (double *)calloc(NY, sizeof(double));
    }
    // 내부 전체 u=0, v=0, p=0
    for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NY; j++) {
            u[i][j] = 0.0;
            v[i][j] = 0.0;
            p[i][j] = 0.0;
        }
    }
    // ghost 셀 경계조건 (no-slip / moving lid)
    for (int j = 0; j < NY; j++) {
        u[0][j]    = -u[1][j];
        u[NX-1][j] = -u[NX-2][j];
        v[0][j]    = -v[1][j];
        v[NX-1][j] = -v[NX-2][j];
    }
    for (int i = 0; i < NX; i++) {
        u[i][0]    = -u[i][1];
        v[i][0]    = -v[i][1];
    }
    for (int i = 0; i < NX; i++) {
        u[i][NY-1] =  2.0*1.0 - u[i][NY-2];
        v[i][NY-1] = -v[i][NY-2];
    }
}

void ns_finalize(void) {
    for (int i = 0; i < NX; i++) {
        free(u[i]); free(v[i]); free(p[i]);
    }
    free(u); free(v); free(p);
}


void ns_print_results(const char *filename_u, const char *filename_v, const char *filename_p) {
    FILE *fu = fopen(filename_u, "w");
    FILE *fv = fopen(filename_v, "w");
    FILE *fp = fopen(filename_p, "w");
    // 양 끝 한 줄씩이 ghost 셀이므로 물리 영역은 (NX-2) x (NY-2)개의 셀이다
    double dx = 1.0/(NX-2), dy = 1.0/(NY-2);
    for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NY; j++) {
            double x = (i-0.5)*dx, y = (j-0.5)*dy; // 셀 중심 좌표
            fprintf(fu, "%d %d %e %e %e\n", i, j, x, y, u[i][j]);
            fprintf(fv, "%d %d %e %e %e\n", i, j, x, y, v[i][j]);
            fprintf(fp, "%d %d %e %e %e\n", i, j, x, y, p[i][j]);
        }
        fprintf(fu, "\n"); fprintf(fv, "\n"); fprintf(fp, "\n");
    }
    fclose(fu); fclose(fv); fclose(fp);
}

void ns_solve(void) {
    // 양 끝 한 줄씩이 ghost 셀이고 벽은 ghost/내부 셀 사이에 있으므로 dx = 1/(NX-2)
    double dx = 1.0/(NX-2), dy = 1.0/(NY-2);

    mkdir("outputs", 0755); // 결과 저장 디렉토리 (이미 있으면 무시)

    double **u_star   = (double **)malloc(NX * sizeof(double *));
    double **v_star   = (double **)malloc(NX * sizeof(double *));
    double **p_prime  = (double **)malloc(NX * sizeof(double *));
    double **rhs      = (double **)malloc(NX * sizeof(double *));
    double **N_u      = (double **)malloc(NX * sizeof(double *));
    double **N_u_old  = (double **)malloc(NX * sizeof(double *));
    double **N_v      = (double **)malloc(NX * sizeof(double *));
    double **N_v_old  = (double **)malloc(NX * sizeof(double *));
    double **u_old    = (double **)malloc(NX * sizeof(double *));
    for (int i = 0; i < NX; i++) {
        u_star[i]   = (double *)calloc(NY, sizeof(double));
        v_star[i]   = (double *)calloc(NY, sizeof(double));
        p_prime[i]  = (double *)calloc(NY, sizeof(double));
        rhs[i]      = (double *)calloc(NY, sizeof(double));
        N_u[i]      = (double *)calloc(NY, sizeof(double));
        N_u_old[i]  = (double *)calloc(NY, sizeof(double));
        N_v[i]      = (double *)calloc(NY, sizeof(double));
        N_v_old[i]  = (double *)calloc(NY, sizeof(double));
        u_old[i]    = (double *)calloc(NY, sizeof(double));
    }
    
    // face-centered 압력 구배 (dp/dx: 세로 face, dp/dy: 가로 face)
    double **dpdx_fc = (double **)malloc((NX - 1) * sizeof(double *));
    for (int i = 0; i < NX - 1; i++) {
        dpdx_fc[i] = (double *)calloc(NY, sizeof(double));
    }
    double **dpdy_fc = (double **)malloc(NX * sizeof(double *));
    for (int i = 0; i < NX; i++) {
        dpdy_fc[i] = (double *)calloc(NY - 1, sizeof(double));
    }

    for (int n = 1; n <= NT; n++) {
        //-----------------------------------------------------
        // 0) 이전 시점 속도 보관
        //-----------------------------------------------------
        for (int i = 0; i < NX; i++) {
            for (int j = 0; j < NY; j++) {
                u_old[i][j] = u[i][j];
            }
        }

        //-----------------------------------------------------
        // 1) 대류항 계산: 2차 중심 차분 + AB2
        //-----------------------------------------------------
        for (int i = 1; i < NX-1; i++) {
            for (int j = 1; j < NY-1; j++) {
                // u-momentum convection: u * du/dx + v * du/dy
                double u_val = u[i][j];
                double v_val = v[i][j];
                double dudx = (u[i+1][j] - u[i-1][j]) / (2*dx);
                double dudy = (u[i][j+1] - u[i][j-1]) / (2*dy);
                N_u[i][j] = u_val * dudx + v_val * dudy;

                // v-momentum convection: u * dv/dx + v * dv/dy
                double dvdx = (v[i+1][j] - v[i-1][j]) / (2*dx);
                double dvdy = (v[i][j+1] - v[i][j-1]) / (2*dy);
                N_v[i][j] = u_val * dvdx + v_val * dvdy;
            }
        }

        if (n == 1) {
            for (int i = 0; i < NX; i++) {
                for (int j = 0; j < NY; j++) {
                    N_u_old[i][j] = N_u[i][j];
                    N_v_old[i][j] = N_v[i][j];
                }
            }
        }
        //-----------------------------------------------------
        // CN Diffusion
        //-----------------------------------------------------
        cn_diffusion_adi(u, v, N_u, N_u_old, N_v, N_v_old, NX, NY, dx, dy, DT, NU, u_star, v_star);

        for (int j = 0; j < NY; j++) {
            u_star[0][j]     = -u_star[1][j];
            u_star[NX-1][j]  = -u_star[NX-2][j];
            v_star[0][j]     = -v_star[1][j];
            v_star[NX-1][j]  = -v_star[NX-2][j];
        }
        for (int i = 0; i < NX; i++) {
            u_star[i][0]     = -u_star[i][1];
            v_star[i][0]     = -v_star[i][1];
        }
        for (int i = 0; i < NX; i++) {
            u_star[i][NY-1]  = 2.0 * 1.0 - u_star[i][NY-2];
            v_star[i][NY-1]  = -v_star[i][NY-2];
        }
        // =====================================================================


        //-----------------------------------------------------
        // 3) 압력 Poisson 방정식 (Projection)
        //-----------------------------------------------------
        for (int i = 1; i < NX-1; i++) {
            for (int j = 1; j < NY-1; j++) {
                rhs[i][j] = RHO / DT 
                            * ( (u_star[i+1][j] - u_star[i-1][j])/(2*dx)
                              + (v_star[i][j+1] - v_star[i][j-1])/(2*dy) );
            }
        }

        for(int i=0; i<NX; i++) for(int j=0; j<NY; j++) p_prime[i][j] = 0.0; // p_prime 초기화
        poisson_pressure_solver(p_prime, rhs, NX, NY, dx, dy, 100000, P_TOL);

        // p_prime 경계조건 적용 (Neumann, dp/dn = 0)
        for (int j = 0; j < NY; j++) {
            p_prime[0][j]     = p_prime[1][j];
            p_prime[NX-1][j]  = p_prime[NX-2][j];
        }
        for (int i = 0; i < NX; i++) {
            p_prime[i][0]     = p_prime[i][1];
            p_prime[i][NY-1]  = p_prime[i][NY-2];
        }

        //-----------------------------------------------------
        // 4) 속도 보정 및 경계조건
        //-----------------------------------------------------
        for (int i = 0; i < NX - 1; i++) {
            for (int j = 1; j < NY - 1; j++) {
                dpdx_fc[i][j] = (p_prime[i+1][j] - p_prime[i][j]) / dx;
            }
        }

        for (int i = 1; i < NX - 1; i++) {
            for (int j = 0; j < NY - 1; j++) {
                dpdy_fc[i][j] = (p_prime[i][j+1] - p_prime[i][j]) / dy;
            }
        }

        // face에서 셀 중심으로 평균하는 것은 압력 구배뿐이다. 속도(u_star)까지
        // face로 보간했다가 되돌리면 매 스텝 dx^2/(4*DT) 크기의 인공 점성이 생긴다.
        for (int i = 1; i < NX-1; i++) {
            for (int j = 1; j < NY-1; j++) {
                u[i][j] = u_star[i][j] - (DT / RHO) * 0.5 * (dpdx_fc[i][j] + dpdx_fc[i-1][j]);
                v[i][j] = v_star[i][j] - (DT / RHO) * 0.5 * (dpdy_fc[i][j] + dpdy_fc[i][j-1]);
            }
        }

        for (int j = 0; j < NY; j++) {
            u[0][j]     = -u[1][j];
            u[NX-1][j]  = -u[NX-2][j];
            v[0][j]     = -v[1][j]; 
            v[NX-1][j]  = -v[NX-2][j];
        }
        for (int i = 0; i < NX; i++) {
            u[i][0]     = -u[i][1];
            v[i][0]     = -v[i][1];
        }
        // Moving lid (top wall)
        for (int i = 0; i < NX; i++) {
            u[i][NY-1]  = 2.0 * 1.0 - u[i][NY-2];
            v[i][NY-1]  = -v[i][NY-2];
        }

        // 압력 배열 업데이트
        // 중간 속도 식에 압력 구배가 없으므로 p_prime은 증분이 아닌 압력 전체이다
        for (int i = 1; i < NX - 1; i++) {
            for (int j = 1; j < NY - 1; j++) {
                p[i][j] = p_prime[i][j];
            }
        }
        for (int j = 0; j < NY; j++) {
            p[0][j]     = p[1][j];
            p[NX-1][j]  = p[NX-2][j];
        }
        for (int i = 0; i < NX; i++) {
            p[i][0]     = p[i][1];
            p[i][NY-1]  = p[i][NY-2];
        }

        //-----------------------------------------------------
        // 5) N_u_old, N_v_old 업데이트 및 수렴 체크
        //-----------------------------------------------------
        for (int i = 0; i < NX; i++) {
            for (int j = 0; j < NY; j++) {
                N_u_old[i][j] = N_u[i][j];
                N_v_old[i][j] = N_v[i][j];
            }
        }

        // 수정: 수렴 판정 로직 수정 (정상 상태 도달 시 종료)
        double error = 0.0;
        double all_error = 0.0;
        for (int i = 1; i < NX - 1; i++) {
            for (int j = 1; j < NY - 1; j++) {
                error += fabs(u[i][j] - u_old[i][j]);
                all_error += fabs(u[i][j]);
            }
        }
        error = error / all_error;
        // 발산 감지
        if (isnan(error) || error > 1e5) {
            printf("Divergence detected at step %d with residual %e\n", n, error);
            break;
        }

        print_result(u); // 중간 결과 출력
        printf("Step %d Time %f - residual: %e\n", n, n * DT, error);

        printf("Writing VTK file at step %d...\n", n);
        print_vtk_vector("velocity", n, u, v);
        print_vtk_scalar("pressure", n, p);

        if (error < eps) {
            printf("Steady state reached at step %d (residual %e < %e)\n", n, error, eps);
            break;
        }
    }

    for (int i = 0; i < NX; i++) {
        free(u_star[i]); free(v_star[i]); free(p_prime[i]); free(rhs[i]);
        free(N_u[i]); free(N_u_old[i]); free(N_v[i]); free(N_v_old[i]);
        free(u_old[i]);
    }
    free(u_star); free(v_star); free(p_prime); free(rhs);
    free(N_u); free(N_u_old); free(N_v); free(N_v_old);
    free(u_old);

    for (int i = 0; i < NX - 1; i++) {
        free(dpdx_fc[i]);
    }
    free(dpdx_fc);
    for (int i = 0; i < NX; i++) {
        free(dpdy_fc[i]);
    }
    free(dpdy_fc);
}
