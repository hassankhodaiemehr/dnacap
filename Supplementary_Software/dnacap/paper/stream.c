/* Streaming Blahut-Arimoto support for the quaternary IDS strand channel (insertion before each base).
 * Outputs y of length 0..2N are enumerated depth-first; the forward column for a prefix is computed from
 * the columns of its two shorter prefixes, so each output costs O(N).  Output index:
 * idx(y) = (4^|y| - 1)/3 + sum_k y_k 4^{|y|-1-k}.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef struct { int N; const signed char *x; double pi, pd, ps; int mode; double wt;
                 double *qbuf; const double *qin; double H, cross; double *cols; long long *off; } ctx_t;

static void dfs(ctx_t *c, int j, long long val) {
    int N = c->N;
    double *A = c->cols + (size_t)j * (N + 1), *A1 = c->cols + (size_t)(j - 1) * (N + 1);
    double *A2 = j >= 2 ? c->cols + (size_t)(j - 2) * (N + 1) : NULL;
    double pc = 1 - c->pd - c->ps, ins = c->pi / 4, sub = c->ps / 3, ni = 1 - c->pi;
    for (int b = 0; b < 4; b++) {
        A[0] = 0.0;
        for (int i = 1; i <= N; i++) {
            double Bj = ni * A[i - 1] + ins * A1[i - 1];
            double Bjm1 = ni * A1[i - 1] + (A2 ? ins * A2[i - 1] : 0.0);
            A[i] = c->pd * Bj + Bjm1 * (c->x[i - 1] == b ? pc : sub);
        }
        long long v = val * 4 + b, idx = c->off[j] + v;
        double w = A[N];
        if (w > 0) {
            double lw = log(w);
            c->H -= w * lw;
            if (c->mode == 0) c->qbuf[idx] += c->wt * w;
            else c->cross += w * (lw - log(c->qin[idx]));
        }
        if (j < 2 * N) dfs(c, j + 1, v);
    }
}

/* one pass over the representatives.  mode 0: qbuf(thread-summed) += wt_r * W_r(.), returns H_r (nats);
 * mode 1: s_r = sum_y W_r(y) log(W_r(y)/qin(y)) (nats) */
void stream_pass(int N, int R, const signed char *reps, const double *wts, double pi, double pd, double ps,
                 int mode, double *qout, const double *qin, double *H, double *s, int nthreads) {
    long long L = 0; long long off[64];
    for (int l = 0; l <= 2 * N; l++) { off[l] = L; L += 1LL << (2 * l); }
    int T = nthreads;
    double **bufs = calloc(T, sizeof(double *));
    if (mode == 0) { bufs[0] = qout; for (int t = 1; t < T; t++) bufs[t] = calloc(L, sizeof(double)); }
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
    for (int r = 0; r < R; r++) {
        int t = omp_get_thread_num();
        ctx_t c; c.N = N; c.x = reps + (size_t)r * N; c.pi = pi; c.pd = pd; c.ps = ps; c.mode = mode;
        c.wt = wts ? wts[r] : 0.0; c.qbuf = mode == 0 ? bufs[t] : NULL; c.qin = qin; c.H = 0; c.cross = 0;
        c.off = off;
        c.cols = calloc((size_t)(2 * N + 1) * (N + 1), sizeof(double));
        double p0 = (1 - pi) * pd; c.cols[0] = 1.0;
        for (int i = 1; i <= N; i++) c.cols[i] = c.cols[i - 1] * p0;
        double w0 = c.cols[N];
        if (w0 > 0) { c.H -= w0 * log(w0); if (mode == 0) c.qbuf[0] += c.wt * w0; else c.cross += w0 * (log(w0) - log(qin[0])); }
        dfs(&c, 1, 0);
        H[r] = c.H; if (s) s[r] = mode == 1 ? c.cross : 0.0;
        free(c.cols);
    }
    if (mode == 0) {
        for (int t = 1; t < T; t++) { for (long long k = 0; k < L; k++) qout[k] += bufs[t][k]; free(bufs[t]); }
    }
    free(bufs);
}

/* symmetrise over the 24 base permutations: out(y) = (1/24) sum_sigma in(sigma(y)) */
void symmetrise(int N, const double *in, double *out, int nthreads) {
    int P[24][4], np = 0;
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) for (int c = 0; c < 4; c++) for (int d = 0; d < 4; d++)
        if (a != b && a != c && a != d && b != c && b != d && c != d) { P[np][0] = a; P[np][1] = b; P[np][2] = c; P[np][3] = d; np++; }
    long long off = 0;
    for (int l = 0; l <= 2 * N; l++) {
        long long cnt = 1LL << (2 * l);
        #pragma omp parallel for num_threads(nthreads)
        for (long long v = 0; v < cnt; v++) {
            double acc = 0.0;
            for (int s = 0; s < 24; s++) {
                long long w = 0;
                for (int k = l - 1; k >= 0; k--) { int dgt = (v >> (2 * k)) & 3; w = w * 4 + P[s][dgt]; }
                acc += in[off + w];
            }
            out[off + v] = acc / 24.0;
        }
        off += cnt;
    }
}
