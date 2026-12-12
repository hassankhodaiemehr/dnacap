/* EM (Baum-Welch) fitting of a position-dependent quaternary IDS channel to reads aligned to known references.
 * Slots i = 0..N (slot i sits before base i; slot N is after the last base).
 * In slot i: insertions with parameter g[i] (mode 0: geometric number, mode 1: at most one), inserted base ~ u.
 * Base i (0..N-1): deleted w.p. d[i]; else emitted through confusion matrix M[i-class][x][y]
 * (we store per-position total substitution prob s[i] and a global 4x4 substitution kernel K[x][y], K[x][x]=0, rows sum 1).
 * Returns per read log-likelihood; accumulates expected counts.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef struct {
    int N, mode;
    const double *g, *d, *s, *u, *K;   /* g[N+1], d[N], s[N], u[4], K[16] */
    const double *pin;                  /* input law used when x == 4 (marginalised input) */
    /* expected-count accumulators */
    double *cIns, *cSlot, *cDel, *cSub, *cBase, *cU, *cK;   /* cIns[N+1], cSlot[N+1] (slot visits =1 per read), cDel[N], cSub[N], cBase[N], cU[4], cK[16] */
} model_t;

static inline double emitp(const model_t *m, int i, int x, int y) {
    double pc = 1 - m->d[i] - m->s[i];
    if (x == 4) { double v = 0; for (int b = 0; b < 4; b++) v += m->pin[b] * (b == y ? pc : m->s[i] * m->K[b * 4 + y]); return v; }
    return x == y ? pc : m->s[i] * m->K[x * 4 + y];
}

/* one read: x[N], y[M]. work buffers sized (N+1)*(M+1)*4 */
double em_read(model_t *m, const signed char *x, const signed char *y, int M, double *buf, int accumulate) {
    int N = m->N, W = M + 1;
    double *Ain = buf, *I = buf + (N + 1) * W, *B = buf + 2 * (N + 1) * W, *I0 = buf + 3 * (N + 1) * W;
    /* forward with per-i scaling */
    double logscale = 0.0;
    double *sc = (double *)malloc(sizeof(double) * (N + 1));
    for (int i = 0; i <= N; i++) {
        double *ai = Ain + i * W, *ii = I + i * W, *bi = B + i * W, *i0 = I0 + i * W;
        if (i == 0) { for (int j = 0; j < W; j++) ai[j] = 0; ai[0] = 1.0; }
        else {
            double *bp = B + (i - 1) * W;
            for (int j = 0; j < W; j++) {
                double v = bp[j] * m->d[i - 1];
                if (j > 0) v += bp[j - 1] * emitp(m, i - 1, x[i - 1], y[j - 1]);
                ai[j] = v;
            }
        }
        double g = m->g[i];
        if (m->mode == 0) {
            for (int j = 0; j < W; j++) { ii[j] = ai[j] + (j > 0 ? ii[j - 1] * g * m->u[y[j - 1]] : 0); bi[j] = ii[j] * (1 - g); i0[j] = 0; }
        } else {
            for (int j = 0; j < W; j++) { i0[j] = ai[j]; ii[j] = j > 0 ? ai[j - 1] * g * m->u[y[j - 1]] : 0; bi[j] = i0[j] * (1 - g) + ii[j]; }
        }
        double mx = 0; for (int j = 0; j < W; j++) if (bi[j] > mx) mx = bi[j];
        if (mx <= 0) { free(sc); return -INFINITY; }
        sc[i] = mx;
        for (int j = 0; j < W; j++) { ai[j] /= mx; ii[j] /= mx; bi[j] /= mx; i0[j] /= mx; }
        logscale += log(mx);
    }
    double P = B[N * W + M];
    if (!(P > 0)) { free(sc); return -INFINITY; }
    double ll = logscale + log(P);
    if (!accumulate) { free(sc); return ll; }
    /* backward: bB(i,j) = prob of rest given in state B(i,j) (after slot i insertions), scaled consistently.
       We use bB scaled so that alpha*beta products / P give posteriors with forward scaling factors cancelling:
       posterior(B(i,j)) = B(i,j) * bB(i,j) / P with bB scaled by prod_{k>i} 1/sc[k]. */
    double *bB = (double *)malloc(sizeof(double) * (N + 1) * W), *bA = (double *)malloc(sizeof(double) * (N + 1) * W);
    double *bI = (double *)malloc(sizeof(double) * W);
    for (int i = N; i >= 0; i--) {
        double *bbi = bB + i * W, *bai = bA + i * W;
        if (i == N) { for (int j = 0; j < W; j++) bbi[j] = 0; bbi[M] = 1.0; }
        else {
            double *ban = bA + (i + 1) * W;
            for (int j = 0; j < W; j++) {
                double v = m->d[i] * ban[j];
                if (j < M) v += emitp(m, i, x[i], y[j]) * ban[j + 1];
                bbi[j] = v / sc[i + 1];
            }
        }
        double g = m->g[i];
        /* bA(i,j): prob of rest from arrival into slot i at output j */
        if (m->mode == 0) {
            for (int j = M; j >= 0; j--) { bI[j] = (1 - g) * bbi[j] + (j < M ? g * m->u[y[j]] * bI[j + 1] : 0); bai[j] = bI[j]; }
        } else {
            for (int j = M; j >= 0; j--) { bai[j] = (1 - g) * bbi[j] + (j < M ? g * m->u[y[j]] * bbi[j + 1] : 0); }
        }
    }
    /* posteriors. forward quantities at column i are scaled by prod_{k<=i} 1/sc[k]; backward from column i by prod_{k>i} 1/sc[k];
       so product / (P) with P = B[N,M] (scaled by all) gives posterior. */
    for (int i = 0; i <= N; i++) {
        double *ai = Ain + i * W, *ii = I + i * W, *bbi = bB + i * W, *bai = bA + i * W, *i0 = I0 + i * W;
        double g = m->g[i], nins = 0;
        if (m->mode == 0) {
            /* insertion transitions I(i,j-1) -> I(i,j); backward from I(i,j) is bA-like value bI; recompute */
            double *bIi = (double *)malloc(sizeof(double) * W);
            for (int j = M; j >= 0; j--) bIi[j] = (1 - g) * bbi[j] + (j < M ? g * m->u[y[j]] * bIi[j + 1] : 0);
            for (int j = 1; j <= M; j++) {
                double w = ii[j - 1] * g * m->u[y[j - 1]] * bIi[j] / P;
                nins += w; m->cU[y[j - 1]] += w;
            }
            free(bIi);
            m->cIns[i] += nins; m->cSlot[i] += 1.0;     /* geometric: g = ins/(ins+slots) */
        } else {
            for (int j = 1; j <= M; j++) {
                double w = i0[j - 1] * g * m->u[y[j - 1]] * bbi[j] / P;
                nins += w; m->cU[y[j - 1]] += w;
            }
            m->cIns[i] += nins; m->cSlot[i] += 1.0;     /* single: g = ins/slots */
        }
        (void)ai; (void)bai;
        if (i < N) {
            double *bi = B + i * W, *ban = bA + (i + 1) * W;
            double nd = 0, nsb = 0, nb = 0;
            for (int j = 0; j <= M; j++) {
                double wd = bi[j] * m->d[i] * ban[j] / sc[i + 1] / P;
                nd += wd;
                if (j < M) {
                    double we = bi[j] * emitp(m, i, x[i], y[j]) * ban[j + 1] / sc[i + 1] / P;
                    nb += we;
                    if (x[i] != y[j]) { nsb += we; m->cK[x[i] * 4 + y[j]] += we; }
                }
            }
            m->cDel[i] += nd; m->cSub[i] += nsb; m->cBase[i] += nd + nb;
        }
    }
    free(bB); free(bA); free(bI); free(sc);
    return ll;
}

/* batch: R reads, read r aligned to reference ref_idx[r]; refs packed N each */
double em_batch(int N, int mode, int R, const signed char *refs, const int *ref_idx, const int *off, const int *len,
                const signed char *ycat, const double *g, const double *d, const double *s, const double *u, const double *K,
                double *cIns, double *cSlot, double *cDel, double *cSub, double *cBase, double *cU, double *cK,
                double *ll_out, int accumulate) {
    int maxM = 0; for (int r = 0; r < R; r++) if (len[r] > maxM) maxM = len[r];
    double tot = 0;
    int nc = 2 * (N + 1) + 3 * N + 20;
    #pragma omp parallel reduction(+:tot)
    {
        double *acc = (double *)calloc(nc, sizeof(double));
        model_t m = {N, mode, g, d, s, u, K, NULL, acc, acc + (N + 1), acc + 2 * (N + 1), acc + 2 * (N + 1) + N,
                     acc + 2 * (N + 1) + 2 * N, acc + 2 * (N + 1) + 3 * N, acc + 2 * (N + 1) + 3 * N + 4};
        double *buf = (double *)malloc(sizeof(double) * 4 * (N + 1) * (maxM + 1));
        #pragma omp for schedule(dynamic, 256)
        for (int r = 0; r < R; r++) {
            double ll = em_read(&m, refs + (size_t)ref_idx[r] * N, ycat + off[r], len[r], buf, accumulate);
            ll_out[r] = ll;
            if (isfinite(ll)) tot += ll;
        }
        #pragma omp critical
        {
            for (int i = 0; i <= N; i++) { cIns[i] += m.cIns[i]; cSlot[i] += m.cSlot[i]; }
            for (int i = 0; i < N; i++) { cDel[i] += m.cDel[i]; cSub[i] += m.cSub[i]; cBase[i] += m.cBase[i]; }
            for (int k = 0; k < 4; k++) cU[k] += m.cU[k];
            for (int k = 0; k < 16; k++) cK[k] += m.cK[k];
        }
        free(buf); free(acc);
    }
    return tot;
}

/* log q(y) = log sum_x prod p(x_i) W(y|x) for i.i.d. input p (nats), R reads */
void lq_batch(int N, int mode, int R, const int *off, const int *len, const signed char *ycat,
              const double *g, const double *d, const double *s, const double *u, const double *K, const double *pin, double *ll_out) {
    int maxM = 0; for (int r = 0; r < R; r++) if (len[r] > maxM) maxM = len[r];
    signed char *x4 = (signed char *)malloc(N); memset(x4, 4, N);
    #pragma omp parallel
    {
        model_t m = {N, mode, g, d, s, u, K, pin, NULL, NULL, NULL, NULL, NULL, NULL, NULL};
        double *buf = (double *)malloc(sizeof(double) * 4 * (N + 1) * (maxM + 1));
        #pragma omp for schedule(dynamic, 256)
        for (int r = 0; r < R; r++) ll_out[r] = em_read(&m, x4, ycat + off[r], len[r], buf, 0);
        free(buf);
    }
    free(x4);
}
