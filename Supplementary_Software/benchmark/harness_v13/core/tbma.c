/* Trellis BMA (Srinivasavaradhan, Gopi, Pfister & Yekhanin, ISIT 2021, arXiv:2107.06440, Sec. IV-B), uncoded
 * inner code (one base per input symbol), on the same positional IDS channel as detect.c / fit.c.
 *  1. For each read k, a backward pass with the input prior P (pilots known, other bases uniform) gives beta_k.
 *  2. Forward passes of all reads advance together, base by base.  At base i every read forms a belief
 *        V_k(a) = P_i(a) * sum_j F_k[j] (d_i beta_k[i+1][j]^bb + T(a, y_j) beta_k[i+1][j+1]^bb)
 *     and its forward values are advanced with the "new prior" gamma_k(a) = V_k(a)^bi prod_{l != k} V_l(a)^be.
 *  3. Output posterior U_i(a) propto (prod_k V_k(a))^bo  (normalised).
 * Clusters are processed in parallel.  U must hold S*N*4 doubles; clusters without reads get the prior. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static inline double Tm(const double *K, double d, double s, int a, int y) { double pc = 1 - d - s; return a == y ? pc : s * K[a * 4 + y]; }

static void tbma_cluster(int N, int mode, int nr, const signed char **ys, const int *Ms, const double *g, const double *d,
                         const double *s, const double *u, const double *K, const double *P, double bb, double bi, double be,
                         double bo, double *U) {
    int maxW = 0; for (int k = 0; k < nr; k++) if (Ms[k] + 1 > maxW) maxW = Ms[k] + 1;
    double *E = malloc(sizeof(double) * N * 4);
    for (int i = 0; i < N; i++) for (int y = 0; y < 4; y++) { double v = 0; for (int a = 0; a < 4; a++) v += P[i * 4 + a] * Tm(K, d[i], s[i], a, y); E[i * 4 + y] = v; }
    double *bet = malloc(sizeof(double) * (size_t)nr * (N + 1) * maxW);
    double *F = malloc(sizeof(double) * (size_t)nr * maxW), *Fn = malloc(sizeof(double) * maxW), *tmp = malloc(sizeof(double) * maxW);
    double *V = malloc(sizeof(double) * nr * 4), *lV = malloc(sizeof(double) * nr * 4);
    int *alive = malloc(sizeof(int) * nr);
    /* backward passes (scaled per i) */
    for (int k = 0; k < nr; k++) {
        int M = Ms[k], W = M + 1; const signed char *y = ys[k]; alive[k] = 1;
        double *bk = bet + (size_t)k * (N + 1) * maxW;
        for (int i = N; i >= 0; i--) {
            double *bi_ = bk + (size_t)i * maxW;
            if (i == N) { for (int j = 0; j < W; j++) tmp[j] = 0; tmp[M] = 1; }
            else { double *bn = bk + (size_t)(i + 1) * maxW; for (int j = 0; j < W; j++) { double v = d[i] * bn[j]; if (j < M) v += E[i * 4 + y[j]] * bn[j + 1]; tmp[j] = v; } }
            double gg = g[i];
            if (mode == 0) { double run = 0; for (int j = M; j >= 0; j--) { run = (1 - gg) * tmp[j] + (j < M ? gg * u[y[j]] * run : 0); bi_[j] = run; } }
            else { for (int j = M; j >= 0; j--) bi_[j] = (1 - gg) * tmp[j] + (j < M ? gg * u[y[j]] * tmp[j + 1] : 0); }
            double mx = 0; for (int j = 0; j < W; j++) if (bi_[j] > mx) mx = bi_[j];
            if (!(mx > 0)) { alive[k] = 0; break; }
            for (int j = 0; j < W; j++) bi_[j] /= mx;
            if (bb != 1.0) for (int j = 0; j < W; j++) bi_[j] = pow(bi_[j], bb);
        }
        /* forward init: slot-0 insertions */
        double *f = F + (size_t)k * maxW;
        for (int j = 0; j < W; j++) tmp[j] = 0; tmp[0] = 1;
        double gg = g[0];
        if (mode == 0) { double run = 0; for (int j = 0; j < W; j++) { run = tmp[j] + (j ? run * gg * u[y[j - 1]] : 0); f[j] = run * (1 - gg); } }
        else { for (int j = 0; j < W; j++) f[j] = tmp[j] * (1 - gg) + (j ? tmp[j - 1] * gg * u[y[j - 1]] : 0); }
    }
    for (int i = 0; i < N; i++) {
        /* beliefs */
        for (int k = 0; k < nr; k++) {
            double *v = V + k * 4;
            if (!alive[k]) { for (int a = 0; a < 4; a++) v[a] = 1; continue; }
            int M = Ms[k]; const signed char *y = ys[k]; double *f = F + (size_t)k * maxW;
            double *bn = bet + ((size_t)k * (N + 1) + i + 1) * maxW;
            double del = 0, l[4] = {0, 0, 0, 0};
            for (int j = 0; j <= M; j++) { del += f[j] * bn[j]; if (j < M) { double w = f[j] * bn[j + 1]; for (int a = 0; a < 4; a++) l[a] += w * Tm(K, d[i], s[i], a, y[j]); } }
            double tot = 0; for (int a = 0; a < 4; a++) { v[a] = P[i * 4 + a] * (d[i] * del + l[a]); tot += v[a]; }
            if (!(tot > 0)) { alive[k] = 0; for (int a = 0; a < 4; a++) v[a] = 1; continue; }
            for (int a = 0; a < 4; a++) v[a] /= tot;
        }
        double sl[4] = {0, 0, 0, 0};
        for (int k = 0; k < nr; k++) for (int a = 0; a < 4; a++) { lV[k * 4 + a] = log(fmax(V[k * 4 + a], 1e-300)); if (alive[k]) sl[a] += lV[k * 4 + a]; }
        { double mx = -1e300, t = 0; for (int a = 0; a < 4; a++) if (bo * sl[a] > mx) mx = bo * sl[a];
          for (int a = 0; a < 4; a++) { U[i * 4 + a] = exp(bo * sl[a] - mx); t += U[i * 4 + a]; }
          for (int a = 0; a < 4; a++) U[i * 4 + a] /= t; }
        /* forward update with gamma_k */
        for (int k = 0; k < nr; k++) {
            if (!alive[k]) continue;
            int M = Ms[k], W = M + 1; const signed char *y = ys[k]; double *f = F + (size_t)k * maxW;
            double ga[4], mx = -1e300, t = 0;
            for (int a = 0; a < 4; a++) { ga[a] = bi * lV[k * 4 + a] + be * (sl[a] - lV[k * 4 + a]); if (ga[a] > mx) mx = ga[a]; }
            for (int a = 0; a < 4; a++) { ga[a] = P[i * 4 + a] * exp(ga[a] - mx); t += ga[a]; }
            for (int a = 0; a < 4; a++) ga[a] /= t;
            double em[4]; for (int yy = 0; yy < 4; yy++) { em[yy] = 0; for (int a = 0; a < 4; a++) em[yy] += ga[a] * Tm(K, d[i], s[i], a, yy); }
            for (int j = 0; j < W; j++) { double v = f[j] * d[i]; if (j) v += f[j - 1] * em[y[j - 1]]; tmp[j] = v; }
            double gg = g[i + 1];
            if (mode == 0) { double run = 0; for (int j = 0; j < W; j++) { run = tmp[j] + (j ? run * gg * u[y[j - 1]] : 0); Fn[j] = run * (1 - gg); } }
            else { for (int j = 0; j < W; j++) Fn[j] = tmp[j] * (1 - gg) + (j ? tmp[j - 1] * gg * u[y[j - 1]] : 0); }
            double m2 = 0; for (int j = 0; j < W; j++) if (Fn[j] > m2) m2 = Fn[j];
            if (!(m2 > 0)) { alive[k] = 0; continue; }
            for (int j = 0; j < W; j++) f[j] = Fn[j] / m2;
        }
    }
    free(E); free(bet); free(F); free(Fn); free(tmp); free(V); free(lV); free(alive);
}

/* S clusters; cluster c has reads rstart[c] .. rstart[c+1]-1 (offsets/lengths into ycat); prior[S*N*4]; U[S*N*4] */
void tbma_batch(int N, int mode, int S, const int *rstart, const int *off, const int *len, const signed char *ycat,
                const double *g, const double *d, const double *s, const double *u, const double *K, const double *prior,
                double bb, double bi, double be, double bo, double *U) {
    #pragma omp parallel for schedule(dynamic, 8)
    for (int c = 0; c < S; c++) {
        int nr = rstart[c + 1] - rstart[c];
        const double *P = prior + (size_t)c * N * 4; double *Uc = U + (size_t)c * N * 4;
        if (nr == 0) { memcpy(Uc, P, sizeof(double) * N * 4); continue; }
        const signed char **ys = malloc(sizeof(void *) * nr); int *Ms = malloc(sizeof(int) * nr);
        for (int k = 0; k < nr; k++) { ys[k] = ycat + off[rstart[c] + k]; Ms[k] = len[rstart[c] + k]; }
        tbma_cluster(N, mode, nr, ys, Ms, g, d, s, u, K, P, bb, bi, be, bo, Uc);
        free(ys); free(Ms);
    }
}
