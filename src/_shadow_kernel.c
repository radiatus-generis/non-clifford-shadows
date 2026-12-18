#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * Exact single-threaded evaluator for S_k(U) and its Euclidean gradient grad_U
 * satisfying dS_k = Re Tr(grad_U^dag dU).
 *
 * Input arrays Ur_T, Ui_T are column-major (transposed) N x N matrices,
 * i.e. Ur_T[c * N + r] = Re(U[r, c]), Ui_T[c * N + r] = Im(U[r, c]),
 * where N = 1 << k.
 * Output grad_r_T, grad_i_T have the same transposed layout.
 *
 * Memory usage: 4 matrices of size N x N (4 * 8 * N^2 bytes = 2 MB at k=8).
 */
void eval_shadow_and_grad(
    int k,
    const double * restrict Ur_T,
    const double * restrict Ui_T,
    double * restrict out_val,
    double * restrict grad_r_T,
    double * restrict grad_i_T,
    int compute_grad
) {
    int N = 1 << k;
    double *Mr = (double*)aligned_alloc(64, (size_t)N * N * sizeof(double));
    double *Mi = (double*)aligned_alloc(64, (size_t)N * N * sizeof(double));
    double *Gr = (double*)aligned_alloc(64, (size_t)N * N * sizeof(double));
    double *Gi = (double*)aligned_alloc(64, (size_t)N * N * sizeof(double));

    if (compute_grad) {
        memset(grad_r_T, 0, (size_t)N * N * sizeof(double));
        memset(grad_i_T, 0, (size_t)N * N * sizeof(double));
    }

    double total = 0.0;

    for (int a = 0; a < N; a++) {
        int m = __builtin_popcount(a);
        /* For a > 0, M_{a, bar{c_S}} = M_{a, c_S}^dag gives identical contribution,
         * so we halve the c_S loop and double the weight. */
        int n_cS = (a == 0) ? 1 : (1 << (m - 1));
        int n_cSc = 1 << (k - m);
        double weight = (a == 0) ? 1.0 : (double)(1 << (m + 1));

        int S[16], Sc[16], si = 0, sci = 0;
        for (int j = 0; j < k; j++) {
            if ((a >> j) & 1) S[si++] = j;
            else Sc[sci++] = j;
        }

        for (int cs = 0; cs < n_cS; cs++) {
            int base_c = 0;
            for (int i = 0; i < m; i++) {
                if ((cs >> i) & 1) base_c |= (1 << S[i]);
            }

            memset(Mr, 0, (size_t)N * N * sizeof(double));
            memset(Mi, 0, (size_t)N * N * sizeof(double));

            for (int csc = 0; csc < n_cSc; csc++) {
                int c = base_c;
                int par = __builtin_popcount(csc) & 1;
                double sgn = par ? -1.0 : 1.0;
                for (int i = 0; i < k - m; i++) {
                    if ((csc >> i) & 1) c |= (1 << Sc[i]);
                }
                int ca = c ^ a;
                const double * restrict ur1 = Ur_T + (size_t)ca * N;
                const double * restrict ui1 = Ui_T + (size_t)ca * N;
                const double * restrict ur2 = Ur_T + (size_t)c * N;
                const double * restrict ui2 = Ui_T + (size_t)c * N;

                for (int r = 0; r < N; r++) {
                    double a_r = sgn * ur1[r];
                    double a_i = sgn * ui1[r];
                    double * restrict mr = Mr + (size_t)r * N;
                    double * restrict mi = Mi + (size_t)r * N;
                    for (int col = 0; col < N; col++) {
                        mr[col] += a_r * ur2[col] + a_i * ui2[col];
                        mi[col] += a_i * ur2[col] - a_r * ui2[col];
                    }
                }
            }

            memcpy(Gr, Mr, (size_t)N * N * sizeof(double));
            memcpy(Gi, Mi, (size_t)N * N * sizeof(double));

            for (int j = 0; j < k; j++) {
                int bit = 1 << j;
                int step = bit << 1;
                for (int r0 = 0; r0 < N; r0 += step) {
                    for (int r = r0; r < r0 + bit; r++) {
                        int r1 = r + bit;
                        double * restrict gr0 = Gr + (size_t)r * N;
                        double * restrict gr1 = Gr + (size_t)r1 * N;
                        double * restrict gi0 = Gi + (size_t)r * N;
                        double * restrict gi1 = Gi + (size_t)r1 * N;
                        for (int c0 = 0; c0 < N; c0 += step) {
                            for (int col = c0; col < c0 + bit; col++) {
                                int col1 = col + bit;
                                double tr_r = 0.5 * (gr0[col] + gr1[col1]);
                                double tr_i = 0.5 * (gi0[col] + gi1[col1]);
                                gr0[col] = 0.5 * gr0[col] + tr_r;
                                gi0[col] = 0.5 * gi0[col] + tr_i;
                                gr1[col1] = 0.5 * gr1[col1] + tr_r;
                                gi1[col1] = 0.5 * gi1[col1] + tr_i;
                                gr0[col1] *= 0.5;
                                gi0[col1] *= 0.5;
                                gr1[col] *= 0.5;
                                gi1[col] *= 0.5;
                            }
                        }
                    }
                }
            }

            double tr_val = 0.0;
            for (int idx = 0; idx < N * N; idx++) {
                tr_val += Mr[idx] * Gr[idx] + Mi[idx] * Gi[idx];
            }
            total += weight * tr_val;

            if (compute_grad) {
                double gw = 2.0 * weight;
                for (int csc = 0; csc < n_cSc; csc++) {
                    int c = base_c;
                    int par = __builtin_popcount(csc) & 1;
                    double sgn = par ? -1.0 : 1.0;
                    double coeff = gw * sgn;
                    for (int i = 0; i < k - m; i++) {
                        if ((csc >> i) & 1) c |= (1 << Sc[i]);
                    }
                    int ca = c ^ a;

                    const double * restrict ur_ca = Ur_T + (size_t)ca * N;
                    const double * restrict ui_ca = Ui_T + (size_t)ca * N;
                    const double * restrict ur_c  = Ur_T + (size_t)c * N;
                    const double * restrict ui_c  = Ui_T + (size_t)c * N;

                    double * restrict gr_c  = grad_r_T + (size_t)c * N;
                    double * restrict gi_c  = grad_i_T + (size_t)c * N;
                    double * restrict gr_ca = grad_r_T + (size_t)ca * N;
                    double * restrict gi_ca = grad_i_T + (size_t)ca * N;

                    /* grad[:, ca] += coeff * (G @ u_c) */
                    for (int r = 0; r < N; r++) {
                        const double * restrict gr_row = Gr + (size_t)r * N;
                        const double * restrict gi_row = Gi + (size_t)r * N;
                        double sum_r = 0.0, sum_i = 0.0;
                        for (int col = 0; col < N; col++) {
                            sum_r += gr_row[col] * ur_c[col] - gi_row[col] * ui_c[col];
                            sum_i += gr_row[col] * ui_c[col] + gi_row[col] * ur_c[col];
                        }
                        gr_ca[r] += coeff * sum_r;
                        gi_ca[r] += coeff * sum_i;
                    }

                    /* grad[:, c] += coeff * (G^dag @ u_{ca}) */
                    /* Note: G^dag[col, r] = conj(G[r, col]), so we accumulate over r into col! */
                    for (int r = 0; r < N; r++) {
                        double u_r = coeff * ur_ca[r];
                        double u_i = coeff * ui_ca[r];
                        const double * restrict gr_row = Gr + (size_t)r * N;
                        const double * restrict gi_row = Gi + (size_t)r * N;
                        for (int col = 0; col < N; col++) {
                            /* conj(G[r, col]) * u_{ca}[r] */
                            gr_c[col] += gr_row[col] * u_r + gi_row[col] * u_i;
                            gi_c[col] += gr_row[col] * u_i - gi_row[col] * u_r;
                        }
                    }
                }
            }
        }
    }

    *out_val = total;
    free(Mr);
    free(Mi);
    free(Gr);
    free(Gi);
}
