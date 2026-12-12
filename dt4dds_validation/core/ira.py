"""Systematic irregular-repeat-accumulate (IRA) code with sum-product decoding (numpy)."""
import numpy as np

class IRA:
    def __init__(self, n, rate, q=3, seed=0, q_hi=None, frac_hi=0.0):
        rng = np.random.default_rng(seed)
        K = int(round(rate * n)); P = n - K
        deg = np.full(K, q)
        if q_hi and frac_hi > 0:
            deg[rng.choice(K, int(frac_hi * K), replace=False)] = q_hi
        sockets = np.repeat(np.arange(K), deg)                  # info-bit id per socket
        rng.shuffle(sockets)
        # assign sockets to P checks as evenly as possible
        E = len(sockets); base = E // P; extra = E % P
        cdeg = np.full(P, base); cdeg[rng.choice(P, extra, replace=False)] += 1
        chk_of_socket = np.repeat(np.arange(P), cdeg)
        self.K, self.P, self.n = K, P, n
        self.info_sock, self.info_chk = sockets, chk_of_socket
        # edges: info edges, parity edges (p_m in check m and m+1)
        ev = [sockets, K + np.arange(P), K + np.arange(P - 1)]
        ec = [chk_of_socket, np.arange(P), np.arange(1, P)]
        v = np.concatenate(ev); c = np.concatenate(ec)
        o = np.argsort(c, kind='stable')
        self.ev, self.ec = v[o], c[o]
        self.cstart = np.concatenate([[0], np.flatnonzero(np.diff(self.ec)) + 1])
        self.ne = len(self.ev)

    def encode(self, m):
        s = np.zeros(self.P, np.uint8)
        np.bitwise_xor.at(s, self.info_chk, m[self.info_sock].astype(np.uint8))
        p = np.bitwise_xor.accumulate(s)
        return np.concatenate([m.astype(np.uint8), p])

    def syndrome_ok(self, x):
        s = np.zeros(self.P, np.uint8); np.bitwise_xor.at(s, self.ec, x[self.ev].astype(np.uint8)); return not s.any()

    def decode(self, llr, iters=60, return_ext=False):
        """llr: channel LLRs (log P(0)/P(1)). Returns hard decision, posterior LLR (and extrinsic)."""
        ev, cs = self.ev, self.cstart
        c2v = np.zeros(self.ne)
        post = llr.copy()
        for it in range(iters):
            v2c = post[ev] - c2v
            t = np.tanh(np.clip(v2c, -30, 30) / 2)
            sgn = np.where(t < 0, -1.0, 1.0); mag = np.log(np.maximum(np.abs(t), 1e-300))
            ssum = np.add.reduceat(mag, cs); nneg = np.add.reduceat((sgn < 0).astype(np.int64), cs)
            ce = np.repeat(np.arange(len(cs)), np.diff(np.append(cs, self.ne)))
            ex_mag = ssum[ce] - mag
            ex_sgn = np.where((nneg[ce] - (sgn < 0)) % 2 == 1, -1.0, 1.0)
            prod = ex_sgn * np.exp(np.minimum(ex_mag, 0))
            c2v = 2 * np.arctanh(np.clip(prod, -1 + 1e-15, 1 - 1e-15))
            post = llr + np.bincount(ev, weights=c2v, minlength=self.n)
            hard = (post < 0).astype(np.uint8)
            if self.syndrome_ok(hard): break
        if return_ext: return hard, post, post - llr, it + 1
        return hard, post, it + 1

if __name__ == '__main__':
    # sanity: BI-AWGN, rate 1/2 and 0.8
    for R in (0.5, 0.8):
        code = IRA(100000, R, q=3, seed=1)
        rng = np.random.default_rng(0); m = rng.integers(0, 2, code.K)
        x = code.encode(m); assert code.syndrome_ok(x)
        for snr in (1.0, 1.5, 2.0, 3.0, 4.0):
            sig = np.sqrt(1 / (2 * R * 10 ** (snr / 10)))
            yv = (1 - 2.0 * x) + sig * rng.standard_normal(len(x))
            hard, post, it = code.decode(2 * yv / sig ** 2)
            print(R, snr, 'info errors', int((hard[:code.K] != m).sum()), 'iters', it)
