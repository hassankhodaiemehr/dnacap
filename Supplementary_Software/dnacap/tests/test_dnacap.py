"""Tests on simulated reads: run with `python -m pytest tests`."""
import numpy as np, pytest
import dnacap as dc

@pytest.fixture(scope='module')
def sim():
    return dc.simulate(n_designs=600, N=60, reads_per_design=6, p_ins=0.004, p_del=0.012, p_sub=0.008, seed=3)

@pytest.fixture(scope='module')
def ch(sim):
    return dc.fit_channel(sim, iters=15)

def test_fit_recovers_rates(ch):
    m = ch.summary()
    assert abs(m['p_del'] - 0.012) < 0.003 and abs(m['p_sub'] - 0.008) < 0.003 and abs(m['p_ins'] - 0.004) < 0.002

def test_bounds_sandwich(ch):
    b = dc.bounds(ch, ks=[1, 2, 3])
    for r in b['rows']: assert 0 < r['lower'] <= r['upper'] <= 2 + 1e-9
    lows = [r['lower'] for r in b['rows']]; assert lows == sorted(lows)
    assert b['uniqueness_length'] == ch.N          # low error rates: Theorem 2 holds over the whole strand

def test_air_between_bounds(sim, ch):
    a, se = dc.air(sim, ch); b = dc.bounds(ch, ks=[1])
    assert a <= b['rows'][0]['upper'] + 3 * se and a > 1.7

def test_pool_and_cost():
    w = np.ones(1000)
    pi = dc.coverage_law(w, 3.0); assert abs(pi.sum() - 1) < 1e-9 and abs(pi[0] - np.exp(-3)) < 1e-3
    r = dc.pool_rate({1: 1.6, 2: 1.9, 3: 1.95}, w, 3.0)
    assert 0 < r < 1.95
    c = dc.cost_optimum({1: 1.6, 2: 1.9, 3: 1.95}, w, rho=1e-4, N=110)
    assert c['coverage'] > 5                       # cheap reads: high coverage is optimal

def test_channel_roundtrip(tmp_path, ch):
    p = tmp_path / 'm.json'; ch.save(p); c2 = dc.Channel.load(p)
    assert np.allclose(c2.d, ch.d) and c2.N == ch.N

def test_decode_small(sim, ch):
    r = dc.decode_experiment(sim, ch, rate=0.8, coverage=5, method='turbo', n_strands=600)
    assert r['ok']
