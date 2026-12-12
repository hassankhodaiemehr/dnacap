/* Soft-output detection for the positional quaternary IDS channel (same model as fit.c).
 * For one read y and per-position input priors P[i][a], computes the extrinsic likelihoods
 *   L[i][a]  propto  p(y | x_i = a)  with the other positions marginalised under their priors,
 * by forward-backward on the (N+1) x (|y|+1) alignment lattice.  L is normalised to sum 1 over a.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static inline double T(const double *K, double d, double s, int a, int y) {
    double pc = 1 - d - s; return a == y ? pc : s * K[a * 4 + y];
}

double detect_read(int N, int mode, const signed char *y, int M, const double *g, const double *d, const double *s,
                   const double *u, const double *K, const double *P, double *L, double *buf) {
    int W = M + 1;
    double *A = buf, *B = buf + (size_t)(N + 1) * W, *bA = buf + 2 * (size_t)(N + 1) * W, *bB = buf + 3 * (size_t)(N + 1) * W;
    double *Ib = buf + 4 * (size_t)(N + 1) * W, *sc = Ib + W;
    double *E = sc + (N + 1);              /* E[i*4+y]: marginal emission prob of output y from base i */
    for (int i = 0; i < N; i++) for (int yy = 0; yy < 4; yy++) {
        double v = 0; for (int a = 0; a < 4; a++) v += P[i * 4 + a] * T(K, d[i], s[i], a, yy); E[i * 4 + yy] = v;
    }
    double logscale = 0;
    for (int i = 0; i <= N; i++) {
        double *ai = A + (size_t)i * W, *bi = B + (size_t)i * W;
        if (i == 0) { for (int j = 0; j < W; j++) ai[j] = 0; ai[0] = 1; }
        else {
            double *bp = B + (size_t)(i - 1) * W;
            for (int j = 0; j < W; j++) { double v = bp[j] * d[i - 1]; if (j) v += bp[j - 1] * E[(i - 1) * 4 + y[j - 1]]; ai[j] = v; }
        }
        double gg = g[i];
        if (mode == 0) { double run = 0; for (int j = 0; j < W; j++) { run = ai[j] + (j ? run * gg * u[y[j - 1]] : 0); bi[j] = run * (1 - gg); } }
        else { for (int j = 0; j < W; j++) bi[j] = ai[j] * (1 - gg) + (j ? ai[j - 1] * gg * u[y[j - 1]] : 0); }
        double mx = 0; for (int j = 0; j < W; j++) if (bi[j] > mx) mx = bi[j];
        if (!(mx > 0)) { for (int t = 0; t < N * 4; t++) L[t] = 0.25; return -INFINITY; }
        sc[i] = mx; for (int j = 0; j < W; j++) { ai[j] /= mx; bi[j] /= mx; }
        logscale += log(mx);
    }
    double Pt = B[(size_t)N * W + M];
    if (!(Pt > 0)) { for (int t = 0; t < N * 4; t++) L[t] = 0.25; return -INFINITY; }
    for (int i = N; i >= 0; i--) {
        double *bbi = bB + (size_t)i * W, *bai = bA + (size_t)i * W;
        if (i == N) { for (int j = 0; j < W; j++) bbi[j] = 0; bbi[M] = 1; }
        else {
            double *ban = bA + (size_t)(i + 1) * W;
            for (int j = 0; j < W; j++) { double v = d[i] * ban[j]; if (j < M) v += E[i * 4 + y[j]] * ban[j + 1]; bbi[j] = v / sc[i + 1]; }
        }
        double gg = g[i];
        if (mode == 0) { for (int j = M; j >= 0; j--) Ib[j] = (1 - gg) * bbi[j] + (j < M ? gg * u[y[j]] * Ib[j + 1] : 0); for (int j = 0; j < W; j++) bai[j] = Ib[j]; }
        else { for (int j = M; j >= 0; j--) bai[j] = (1 - gg) * bbi[j] + (j < M ? gg * u[y[j]] * bbi[j + 1] : 0); }
    }
    for (int i = 0; i < N; i++) {
        double *bi = B + (size_t)i * W, *ban = bA + (size_t)(i + 1) * W;
        double l[4] = {0, 0, 0, 0}, del = 0;
        for (int j = 0; j <= M; j++) {
            del += bi[j] * ban[j];
            if (j < M) { double w = bi[j] * ban[j + 1]; int yy = y[j]; for (int a = 0; a < 4; a++) l[a] += w * T(K, d[i], s[i], a, yy); }
        }
        double tot = 0; for (int a = 0; a < 4; a++) { l[a] += d[i] * del; tot += l[a]; }
        for (int a = 0; a < 4; a++) L[i * 4 + a] = tot > 0 ? l[a] / tot : 0.25;
    }
    return logscale + log(Pt);
}

void detect_batch(int N, int mode, int R, const int *off, const int *len, const signed char *ycat, const int *strand,
                  const double *g, const double *d, const double *s, const double *u, const double *K,
                  const double *prior, double *out, double *ll) {
    int maxM = 0; for (int r = 0; r < R; r++) if (len[r] > maxM) maxM = len[r];
    #pragma omp parallel
    {
        double *buf = (double *)malloc(sizeof(double) * (5 * (size_t)(N + 1) * (maxM + 1) + (maxM + 1) + (N + 1) + 4 * N + 16));
        #pragma omp for schedule(dynamic, 64)
        for (int r = 0; r < R; r++)
            ll[r] = detect_read(N, mode, ycat + off[r], len[r], g, d, s, u, K, prior + (size_t)strand[r] * N * 4, out + (size_t)r * N * 4, buf);
        free(buf);
    }
}

/* ---------- joint detection of two reads (geometric-insertion model only) ---------- */
static void ins_fwd(double *X, int M1, int M2, const signed char *y1, const signed char *y2, double g, const double *u, int axis) {
    int W2 = M2 + 1;
    if (axis == 1) {
        for (int j2 = 0; j2 <= M2; j2++) { double run = 0; for (int j1 = 0; j1 <= M1; j1++) { double *p = X + (size_t)j1 * W2 + j2; run = *p + (j1 ? run * g * u[y1[j1 - 1]] : 0); *p = run * (1 - g); } }
    } else {
        for (int j1 = 0; j1 <= M1; j1++) { double run = 0, *row = X + (size_t)j1 * W2; for (int j2 = 0; j2 <= M2; j2++) { run = row[j2] + (j2 ? run * g * u[y2[j2 - 1]] : 0); row[j2] = run * (1 - g); } }
    }
}
static void ins_bwd(double *X, int M1, int M2, const signed char *y1, const signed char *y2, double g, const double *u, int axis) {
    int W2 = M2 + 1;
    if (axis == 1) {
        for (int j2 = 0; j2 <= M2; j2++) { double run = 0; for (int j1 = M1; j1 >= 0; j1--) { double *p = X + (size_t)j1 * W2 + j2; run = (1 - g) * *p + (j1 < M1 ? g * u[y1[j1]] * run : 0); *p = run; } }
    } else {
        for (int j1 = 0; j1 <= M1; j1++) { double run = 0, *row = X + (size_t)j1 * W2; for (int j2 = M2; j2 >= 0; j2--) { run = (1 - g) * row[j2] + (j2 < M2 ? g * u[y2[j2]] * run : 0); row[j2] = run; } }
    }
}
/* L[i*4+a] propto p(y1,y2 | x_i = a), other positions marginalised under prior P */
double detect_pair(int N, const signed char *y1, int M1, const signed char *y2, int M2, const double *g, const double *d,
                   const double *s, const double *u, const double *K, const double *P, double *L) {
    size_t S2 = (size_t)(M1 + 1) * (M2 + 1); int W2 = M2 + 1;
    double *F = (double *)malloc(sizeof(double) * S2 * (N + 1));   /* forward after insertions (B states) */
    double *Bk = (double *)malloc(sizeof(double) * S2 * (N + 1));  /* backward at A states (arrival) */
    double *cur = (double *)malloc(sizeof(double) * S2), *sc = (double *)malloc(sizeof(double) * (N + 1));
    double logscale = 0;
    /* forward */
    memset(cur, 0, sizeof(double) * S2); cur[0] = 1;
    for (int i = 0; i <= N; i++) {
        if (i > 0) {
            double *Bp = F + S2 * (i - 1); double di = d[i - 1], si = s[i - 1];
            double E1[4], E2[4]; const double *Pi = P + (i - 1) * 4;
            for (int yy = 0; yy < 4; yy++) { double v = 0; for (int a = 0; a < 4; a++) v += Pi[a] * T(K, di, si, a, yy); E1[yy] = v; }
            double E12[16]; for (int y1v = 0; y1v < 4; y1v++) for (int y2v = 0; y2v < 4; y2v++) { double v = 0; for (int a = 0; a < 4; a++) v += Pi[a] * T(K, di, si, a, y1v) * T(K, di, si, a, y2v); E12[y1v * 4 + y2v] = v; }
            for (int j1 = 0; j1 <= M1; j1++) for (int j2 = 0; j2 <= M2; j2++) {
                double v = di * di * Bp[(size_t)j1 * W2 + j2];
                if (j1) v += di * Bp[(size_t)(j1 - 1) * W2 + j2] * E1[y1[j1 - 1]];
                if (j2) v += di * Bp[(size_t)j1 * W2 + j2 - 1] * E1[y2[j2 - 1]];
                if (j1 && j2) v += Bp[(size_t)(j1 - 1) * W2 + j2 - 1] * E12[y1[j1 - 1] * 4 + y2[j2 - 1]];
                cur[(size_t)j1 * W2 + j2] = v;
            }
        }
        ins_fwd(cur, M1, M2, y1, y2, g[i], u, 1); ins_fwd(cur, M1, M2, y1, y2, g[i], u, 2);
        double mx = 0; for (size_t t = 0; t < S2; t++) if (cur[t] > mx) mx = cur[t];
        if (!(mx > 0)) { for (int t = 0; t < N * 4; t++) L[t] = .25; free(F); free(Bk); free(cur); free(sc); return -INFINITY; }
        sc[i] = mx; for (size_t t = 0; t < S2; t++) cur[t] /= mx; logscale += log(mx);
        memcpy(F + S2 * i, cur, sizeof(double) * S2);
    }
    double Pt = F[S2 * N + S2 - 1];
    /* backward: start at B(N) = indicator of (M1,M2); bA(i) = insertion-adjoint of bB(i) */
    memset(cur, 0, sizeof(double) * S2); cur[S2 - 1] = 1;
    for (int i = N; i >= 0; i--) {
        if (i < N) {
            double *bAn = Bk + S2 * (i + 1); double di = d[i], si = s[i]; const double *Pi = P + i * 4;
            double E1[4]; for (int yy = 0; yy < 4; yy++) { double v = 0; for (int a = 0; a < 4; a++) v += Pi[a] * T(K, di, si, a, yy); E1[yy] = v; }
            double E12[16]; for (int y1v = 0; y1v < 4; y1v++) for (int y2v = 0; y2v < 4; y2v++) { double v = 0; for (int a = 0; a < 4; a++) v += Pi[a] * T(K, di, si, a, y1v) * T(K, di, si, a, y2v); E12[y1v * 4 + y2v] = v; }
            for (int j1 = 0; j1 <= M1; j1++) for (int j2 = 0; j2 <= M2; j2++) {
                double v = di * di * bAn[(size_t)j1 * W2 + j2];
                if (j1 < M1) v += di * bAn[(size_t)(j1 + 1) * W2 + j2] * E1[y1[j1]];
                if (j2 < M2) v += di * bAn[(size_t)j1 * W2 + j2 + 1] * E1[y2[j2]];
                if (j1 < M1 && j2 < M2) v += bAn[(size_t)(j1 + 1) * W2 + j2 + 1] * E12[y1[j1] * 4 + y2[j2]];
                cur[(size_t)j1 * W2 + j2] = v / sc[i + 1];
            }
        }
        /* cur now = backward at B(i); apply adjoint of insertions (axis 2 then axis 1 reversed order) */
        ins_bwd(cur, M1, M2, y1, y2, g[i], u, 2); ins_bwd(cur, M1, M2, y1, y2, g[i], u, 1);
        memcpy(Bk + S2 * i, cur, sizeof(double) * S2);
    }
    /* per-position likelihoods: transitions from F(i) (B states) through base i to A(i+1) with backward Bk(i+1) */
    for (int i = 0; i < N; i++) {
        double *Bi = F + S2 * i, *bAn = Bk + S2 * (i + 1); double di = d[i], si = s[i];
        double l[4] = {0, 0, 0, 0}, dd = 0;
        for (int j1 = 0; j1 <= M1; j1++) for (int j2 = 0; j2 <= M2; j2++) {
            double f = Bi[(size_t)j1 * W2 + j2]; if (f == 0) continue;
            dd += f * di * di * bAn[(size_t)j1 * W2 + j2];
            if (j1 < M1) { double w = f * di * bAn[(size_t)(j1 + 1) * W2 + j2]; for (int a = 0; a < 4; a++) l[a] += w * T(K, di, si, a, y1[j1]); }
            if (j2 < M2) { double w = f * di * bAn[(size_t)j1 * W2 + j2 + 1]; for (int a = 0; a < 4; a++) l[a] += w * T(K, di, si, a, y2[j2]); }
            if (j1 < M1 && j2 < M2) { double w = f * bAn[(size_t)(j1 + 1) * W2 + j2 + 1]; for (int a = 0; a < 4; a++) l[a] += w * T(K, di, si, a, y1[j1]) * T(K, di, si, a, y2[j2]); }
        }
        double tot = 0; for (int a = 0; a < 4; a++) { l[a] += dd; tot += l[a]; }
        for (int a = 0; a < 4; a++) L[i * 4 + a] = tot > 0 ? l[a] / tot : .25;
    }
    free(F); free(Bk); free(cur); free(sc);
    return logscale + log(Pt);
}

void detect_pair_batch(int N, int R, const int *off1, const int *len1, const int *off2, const int *len2, const signed char *ycat,
                       const double *g, const double *d, const double *s, const double *u, const double *K,
                       const double *prior, double *out, double *ll) {
    #pragma omp parallel for schedule(dynamic, 4)
    for (int r = 0; r < R; r++)
        ll[r] = detect_pair(N, ycat + off1[r], len1[r], ycat + off2[r], len2[r], g, d, s, u, K, prior + (size_t)r * N * 4, out + (size_t)r * N * 4);
}
