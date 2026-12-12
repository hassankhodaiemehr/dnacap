/* Quaternary insertion-deletion-substitution (IDS) strand channel.
 * Per input position i: with prob pi a uniform base is inserted BEFORE x_i;
 * then x_i is deleted (pd), substituted uniformly by one of the 3 other bases (ps),
 * or kept (pc = 1 - pd - ps).  Bases are 0..3.
 * Source: "change chain": first base uniform; each next base equals the previous one with
 * prob 1-p (only if the current run is shorter than h), otherwise it is one of the 3 others
 * uniformly; a run of length h forces a change.  h = 0 means no run-length limit.
 * All log values are natural logs.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* log W_x(y): forward over input positions, rescaled */
double log_W(int N, const signed char *x, int m, const signed char *y,
             double pi, double pd, double ps) {
    double pc = 1.0 - pd - ps, ins = pi / 4.0, sub = ps / 3.0;
    double *A = calloc(m + 1, sizeof(double)), *B = calloc(m + 1, sizeof(double));
    double lsc = 0.0;
    A[0] = 1.0;
    for (int i = 0; i < N; i++) {
        /* insertion stage */
        for (int j = m; j >= 0; j--) B[j] = (1 - pi) * A[j] + (j ? ins * A[j - 1] : 0.0);
        /* symbol stage */
        double mx = 0.0;
        for (int j = m; j >= 0; j--) {
            double v = pd * B[j];
            if (j) v += B[j - 1] * (y[j - 1] == x[i] ? pc : sub);
            A[j] = v; if (v > mx) mx = v;
        }
        if (mx <= 0) { free(A); free(B); return -INFINITY; }
        for (int j = 0; j <= m; j++) A[j] /= mx;
        lsc += log(mx);
    }
    double r = A[m] > 0 ? log(A[m]) + lsc : -INFINITY;
    free(A); free(B);
    return r;
}

/* log q(y) for the change-chain source with parameters (p, h); one read */
double log_q(int N, int m, const signed char *y, double p, int h,
             double pi, double pd, double ps) {
    double pc = 1.0 - pd - ps, ins = pi / 4.0, sub = ps / 3.0;
    int H = h > 0 ? h : 1;                      /* run-length states */
    int S = 4 * H;
    double *F = calloc((size_t)(m + 1) * S, sizeof(double));
    double *G = calloc((size_t)(m + 1) * S, sizeof(double));
    double lsc = 0.0;
#define IX(j, b, r) ((size_t)(j) * S + (b) * H + (r))
    /* first symbol: state (b, r=0) with prob 1/4, then channel */
    for (int b = 0; b < 4; b++) G[IX(0, b, 0)] = 0.25;
    for (int i = 0; i < N; i++) {
        if (i > 0) {
            /* source transition F -> G */
            memset(G, 0, sizeof(double) * (m + 1) * S);
            for (int j = 0; j <= m; j++) {
                double tot[4] = {0, 0, 0, 0};       /* mass that changes away from b */
                for (int b = 0; b < 4; b++)
                    for (int r = 0; r < H; r++) {
                        double v = F[IX(j, b, r)];
                        if (v == 0) continue;
                        if (h == 0) { G[IX(j, b, 0)] += v * (1 - p); tot[b] += v * p; }
                        else if (r < h - 1) { G[IX(j, b, r + 1)] += v * (1 - p); tot[b] += v * p; }
                        else tot[b] += v;            /* forced change */
                    }
                double all = tot[0] + tot[1] + tot[2] + tot[3];
                for (int b = 0; b < 4; b++) G[IX(j, b, 0)] += (all - tot[b]) / 3.0;
            }
        }
        /* channel: insertion stage then symbol stage, in place into F */
        double mx = 0.0;
        for (int j = m; j >= 0; j--)
            for (int s = 0; s < S; s++) {
                int b = s / H;
                double Bj = (1 - pi) * G[(size_t)j * S + s] + (j ? ins * G[(size_t)(j - 1) * S + s] : 0.0);
                double Bj1 = 0.0;
                if (j) Bj1 = (1 - pi) * G[(size_t)(j - 1) * S + s] + (j > 1 ? ins * G[(size_t)(j - 2) * S + s] : 0.0);
                double v = pd * Bj + (j ? Bj1 * (y[j - 1] == b ? pc : sub) : 0.0);
                F[(size_t)j * S + s] = v; if (v > mx) mx = v;
            }
        if (mx <= 0) { free(F); free(G); return -INFINITY; }
        for (size_t k = 0; k < (size_t)(m + 1) * S; k++) F[k] /= mx;
        lsc += log(mx);
    }
    double tot = 0.0;
    for (int s = 0; s < S; s++) tot += F[IX(m, 0, 0) + s];
    free(F); free(G);
    return tot > 0 ? log(tot) + lsc : -INFINITY;
#undef IX
}

/* log q(y1,y2): two conditionally independent reads */
double log_q2(int N, int m1, const signed char *y1, int m2, const signed char *y2,
              double p, int h, double pi, double pd, double ps) {
    double pc = 1.0 - pd - ps, ins = pi / 4.0, sub = ps / 3.0;
    int H = h > 0 ? h : 1, S = 4 * H;
    size_t W2 = (size_t)(m2 + 1), L = (size_t)(m1 + 1) * W2 * S;
    double *F = calloc(L, sizeof(double)), *G = calloc(L, sizeof(double)), *T = calloc(L, sizeof(double));
    double lsc = 0.0;
#define IX2(a, c, s) (((size_t)(a) * W2 + (c)) * S + (s))
    for (int b = 0; b < 4; b++) G[IX2(0, 0, b * H)] = 0.25;
    for (int i = 0; i < N; i++) {
        if (i > 0) {
            memset(G, 0, sizeof(double) * L);
            for (int a = 0; a <= m1; a++)
                for (int c = 0; c <= m2; c++) {
                    double tot[4] = {0, 0, 0, 0};
                    for (int b = 0; b < 4; b++)
                        for (int r = 0; r < H; r++) {
                            double v = F[IX2(a, c, b * H + r)];
                            if (v == 0) continue;
                            if (h == 0) { G[IX2(a, c, b * H)] += v * (1 - p); tot[b] += v * p; }
                            else if (r < h - 1) { G[IX2(a, c, b * H + r + 1)] += v * (1 - p); tot[b] += v * p; }
                            else tot[b] += v;
                        }
                    double all = tot[0] + tot[1] + tot[2] + tot[3];
                    for (int b = 0; b < 4; b++) G[IX2(a, c, b * H)] += (all - tot[b]) / 3.0;
                }
        }
        /* read 1 channel: G -> T */
        for (int a = m1; a >= 0; a--)
            for (int c = 0; c <= m2; c++)
                for (int s = 0; s < S; s++) {
                    int b = s / H;
                    double Ba = (1 - pi) * G[IX2(a, c, s)] + (a ? ins * G[IX2(a - 1, c, s)] : 0.0);
                    double Ba1 = 0.0;
                    if (a) Ba1 = (1 - pi) * G[IX2(a - 1, c, s)] + (a > 1 ? ins * G[IX2(a - 2, c, s)] : 0.0);
                    T[IX2(a, c, s)] = pd * Ba + (a ? Ba1 * (y1[a - 1] == b ? pc : sub) : 0.0);
                }
        /* read 2 channel: T -> F */
        double mx = 0.0;
        for (int a = 0; a <= m1; a++)
            for (int c = m2; c >= 0; c--)
                for (int s = 0; s < S; s++) {
                    int b = s / H;
                    double Bc = (1 - pi) * T[IX2(a, c, s)] + (c ? ins * T[IX2(a, c - 1, s)] : 0.0);
                    double Bc1 = 0.0;
                    if (c) Bc1 = (1 - pi) * T[IX2(a, c - 1, s)] + (c > 1 ? ins * T[IX2(a, c - 2, s)] : 0.0);
                    double v = pd * Bc + (c ? Bc1 * (y2[c - 1] == b ? pc : sub) : 0.0);
                    F[IX2(a, c, s)] = v; if (v > mx) mx = v;
                }
        if (mx <= 0) { free(F); free(G); free(T); return -INFINITY; }
        for (size_t k = 0; k < L; k++) F[k] /= mx;
        lsc += log(mx);
    }
    double tot = 0.0;
    for (int s = 0; s < S; s++) tot += F[IX2(m1, m2, s)];
    free(F); free(G); free(T);
    return tot > 0 ? log(tot) + lsc : -INFINITY;
#undef IX2
}

/* batch versions for speed: X is n x N, Y concatenated with offsets */
void batch_logW(int n, int N, const signed char *X, const int *off, const int *len, const signed char *Y,
                double pi, double pd, double ps, double *out) {
    for (int t = 0; t < n; t++) out[t] = log_W(N, X + (size_t)t * N, len[t], Y + off[t], pi, pd, ps);
}
void batch_logq(int n, int N, const int *off, const int *len, const signed char *Y,
                double p, int h, double pi, double pd, double ps, double *out) {
    for (int t = 0; t < n; t++) out[t] = log_q(N, len[t], Y + off[t], p, h, pi, pd, ps);
}

/* W_x(y) for every output y of length 0..2N, y indexed by (4^l-1)/3 + base-4 value (first symbol most significant) */
void row_W(int N, const signed char *x, double pi, double pd, double ps, double *out) {
    signed char y[64];
    size_t off = 0;
    for (int l = 0; l <= 2 * N; l++) {
        size_t cnt = (size_t)1 << (2 * l);
        for (size_t v = 0; v < cnt; v++) {
            size_t t = v;
            for (int k = l - 1; k >= 0; k--) { y[k] = t & 3; t >>= 2; }
            double lw = log_W(N, x, l, y, pi, pd, ps);
            out[off + v] = isinf(lw) ? 0.0 : exp(lw);
        }
        off += cnt;
    }
}

/* log q(y1,y2,y3) for the unconstrained change chain (h = 0): three conditionally independent reads */
static void chan_stage(double *G, double *T, int n1, int n2, int n3, int axis, const signed char *y,
                       double pi, double pd, double ps) {
    /* apply one read's insertion+symbol stage along the given axis; layout idx = ((a*n2 + c)*n3 + e)*4 + b */
    double pc = 1.0 - pd - ps, ins = pi / 4.0, sub = ps / 3.0;
    size_t s1 = (size_t)n2 * n3 * 4, s2 = (size_t)n3 * 4, s3 = 4;
    size_t st = axis == 0 ? s1 : axis == 1 ? s2 : s3;
    int len = axis == 0 ? n1 : axis == 1 ? n2 : n3;
    for (int a = 0; a < n1; a++) for (int c = 0; c < n2; c++) for (int e = 0; e < n3; e++) {
        int j = axis == 0 ? a : axis == 1 ? c : e;
        size_t base = ((size_t)a * n2 + c) * n3 * 4 + (size_t)e * 4;
        for (int b = 0; b < 4; b++) {
            size_t k = base + b;
            double Bj = (1 - pi) * G[k] + (j ? ins * G[k - st] : 0.0);
            double v = pd * Bj;
            if (j) {
                double Bj1 = (1 - pi) * G[k - st] + (j > 1 ? ins * G[k - 2 * st] : 0.0);
                v += Bj1 * (y[j - 1] == b ? pc : sub);
            }
            T[k] = v;
        }
    }
    (void)len;
}
double log_q3(int N, int m1, const signed char *y1, int m2, const signed char *y2, int m3, const signed char *y3,
              double p, double pi, double pd, double ps) {
    int n1 = m1 + 1, n2 = m2 + 1, n3 = m3 + 1;
    size_t L = (size_t)n1 * n2 * n3 * 4;
    double *F = calloc(L, sizeof(double)), *G = calloc(L, sizeof(double)), *T = calloc(L, sizeof(double));
    double lsc = 0.0;
    for (int b = 0; b < 4; b++) G[b] = 0.25;
    for (int i = 0; i < N; i++) {
        if (i > 0) {
            for (size_t k = 0; k < L; k += 4) {
                double tot = F[k] + F[k + 1] + F[k + 2] + F[k + 3];
                for (int b = 0; b < 4; b++) G[k + b] = F[k + b] * (1 - p) + (tot - F[k + b]) * p / 3.0;
            }
        }
        chan_stage(G, T, n1, n2, n3, 0, y1, pi, pd, ps);
        chan_stage(T, G, n1, n2, n3, 1, y2, pi, pd, ps);
        chan_stage(G, F, n1, n2, n3, 2, y3, pi, pd, ps);
        double mx = 0.0;
        for (size_t k = 0; k < L; k++) if (F[k] > mx) mx = F[k];
        if (mx <= 0) { free(F); free(G); free(T); return -INFINITY; }
        for (size_t k = 0; k < L; k++) F[k] /= mx;
        lsc += log(mx);
    }
    size_t last = (((size_t)m1 * n2 + m2) * n3 + m3) * 4;
    double tot = F[last] + F[last + 1] + F[last + 2] + F[last + 3];
    free(F); free(G); free(T);
    return tot > 0 ? log(tot) + lsc : -INFINITY;
}
