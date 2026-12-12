"""Store a prospective pool in the DT4DDS digital twin and sequence it.
usage: python sim.py SCENARIO ROLE [--knob name=value ...]
ROLE = cal (1 codeword, DT4DDS seed 101) or test (5 codewords, DT4DDS seed 202).
Writes runs/<tag>/R1.fq.gz, designs.txt (index+payload), meta.json."""
import sys, os, json, time, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'core'))
import dt4dds
from dnastore import Pool

FWD, REV = "ACACGACGCTCTTCCGATCT", "AGACGTGTGCTCTTCCGATCT"
SCEN = {   # synthesis, pcr, aging half-lives, arm (L_I, pilot_every, rate)
    'A': dict(syn='Twist', pcr='HiFi', cycles=15, aging=0, L_I=10, pe=0, rate=0.90),
    'B': dict(syn='CustomArray', pcr='Taq', cycles=15, aging=0, L_I=16, pe=10, rate=0.80),
    'C': dict(syn='Photolithographic', pcr='HiFi', cycles=15, aging=0, L_I=16, pe=5, rate=0.70),
    'D': dict(syn='Twist', pcr='HiFi', cycles=15, aging=2, L_I=10, pe=0, rate=0.85),
}
ROLE = {'cal': dict(F=1, dt_seed=101, pool_seed=3001), 'test': dict(F=5, dt_seed=202, pool_seed=5001)}

def run(scen, role, knobs, out, phys=50, depth=15):
    c = dict(SCEN[scen]); c.update(knobs); r = dict(ROLE[role])
    S = int(c.get('S', 1500)); r['F'] = int(c.get('F', r['F']))
    dt4dds.config.show_progressbars = False
    dt4dds.config.set_random_seed(r['dt_seed'] + int(c.get('rep', 0)))
    pool = Pool(N=110, S=S, F=r['F'], rate=c['rate'], pilot_every=c['pe'], L_I=c['L_I'], seed=r['pool_seed'] + int(c.get('rep', 0)))
    rng = np.random.default_rng(r['pool_seed'] + 77 + int(c.get('rep', 0)))
    data = rng.integers(0, 256, r['F'] * ((pool.K - 64) // 8), dtype=np.uint8).tobytes()
    strands, msgs = pool.encode(data)
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, 'designs.txt'), 'w').write('\n'.join(strands) + '\n')
    t0 = time.time()
    syn_kw = {}
    if 'sigma' in c: syn_kw = dict(oligo_distribution_type='lognormal', oligo_distribution_params={'mean': 0, 'sigma': float(c['sigma'])})
    sset = getattr(dt4dds.settings.defaults, 'ArraySynthesis_' + c['syn'])(**syn_kw)
    L = len(strands[0])
    for k in ('deletion_length_bias', 'insertion_length_bias', 'substitution_length_bias'):   # calibrated on 117-nt oligos:
        v = getattr(sset, k, None)                                                          # stretch to this length
        if v is not None and len(v) != L:
            setattr(sset, k, list(np.interp(np.linspace(0, len(v) - 1, L), np.arange(len(v)), np.asarray(v, float))))
    syn = dt4dds.processes.ArraySynthesis(sset)
    syn.process(strands)
    p = syn.sample_by_counts(phys * len(strands))
    p = dt4dds.generators.attach_primers_to_pool(p, FWD, REV); p.volume = 1
    if c['aging']:
        p = dt4dds.processes.Aging(dt4dds.settings.defaults.Aging(), n_halflives=float(c['aging'])).process(p); p.volume = 1
    pcr = dt4dds.processes.PCR(getattr(dt4dds.settings.defaults, 'PCR_' + c['pcr'])(
        primers=[FWD, REV], template_volume=1, volume=20, efficiency_mean=0.95, n_cycles=int(c['cycles'])))
    p = pcr.process(p)
    seq = dt4dds.processes.SBSSequencing(dt4dds.settings.defaults.iSeq100(
        output_directory=out, n_reads=int(depth * len(strands)), read_length=150, read_mode='paired-end'))
    seq.process(p)
    os.remove(os.path.join(out, 'R2.fq.gz'))
    meta = dict(scenario=scen, role=role, knobs=knobs, cfg=c, N=110, S=S, F=r['F'], rate=c['rate'], pilot_every=c['pe'],
                L_I=c['L_I'], pool_seed=r['pool_seed'] + int(c.get('rep', 0)), dt_seed=r['dt_seed'] + int(c.get('rep', 0)),
                data_seed=r['pool_seed'] + 77 + int(c.get('rep', 0)), phys=phys, depth=depth, density=2 * c['rate'] * pool.Nd / pool.N, sim_seconds=round(time.time() - t0, 1),
                fwd=FWD, rev=REV)
    json.dump(meta, open(os.path.join(out, 'meta.json'), 'w'), indent=1)
    return meta

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('scen'); ap.add_argument('role'); ap.add_argument('--knob', action='append', default=[])
    ap.add_argument('--tag', default=None); ap.add_argument('--depth', type=int, default=15); ap.add_argument('--phys', type=int, default=50)
    a = ap.parse_args()
    knobs = {}
    for kv in a.knob:
        k, v = kv.split('='); knobs[k] = v if k in ('syn', 'pcr') else float(v)
        if k in ('S', 'F', 'pe', 'L_I'): knobs[k] = int(float(v))
    tag = a.tag or f'{a.scen}_{a.role}'
    m = run(a.scen, a.role, knobs, os.path.join(HERE, 'runs', tag), phys=a.phys, depth=a.depth)
    print(json.dumps(m))
