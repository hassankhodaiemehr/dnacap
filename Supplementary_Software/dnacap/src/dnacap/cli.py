"""Command-line interface: dnacap {fit,bounds,air,pool,cost,decode,simulate}."""
import argparse, json, sys
import numpy as np

def _reads(a):
    import dnacap as dc
    return dc.load_clusters(a.clusters) if getattr(a, 'clusters', None) else dc.load_pairs(a.pairs, a.designs)

def _add_input(p):
    p.add_argument('--pairs', help="TSV 'design_index<TAB>read'"); p.add_argument('--designs', help='FASTA of designs')
    p.add_argument('--clusters', help="cluster file ('evyat' format) instead of --pairs/--designs")

def main(argv=None):
    import dnacap as dc
    ap = argparse.ArgumentParser(prog='dnacap', description=__doc__)
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('simulate', help='simulate a read set'); p.add_argument('--out', required=True)
    p.add_argument('--n', type=int, default=500); p.add_argument('--N', type=int, default=110)
    p.add_argument('--reads', type=float, default=8); p.add_argument('--pi', type=float, default=0.005)
    p.add_argument('--pd', type=float, default=0.01); p.add_argument('--ps', type=float, default=0.01)
    p = sp.add_parser('fit', help='fit the channel'); _add_input(p); p.add_argument('-o', '--out', required=True)
    p.add_argument('--constant', action='store_true', help='constant-rate model instead of position-dependent')
    p = sp.add_parser('bounds', help='bounds for a fitted channel'); p.add_argument('model')
    p.add_argument('--ks', default='1,2,3'); p.add_argument('--block-cap', action='store_true')
    p = sp.add_parser('air', help='single-read achievable rate measured on reads'); _add_input(p); p.add_argument('model')
    p = sp.add_parser('pool', help='pool-level rate'); p.add_argument('--rates', required=True, help="JSON {k: rate}, e.g. '{\"1\":1.6,\"2\":1.85}'")
    p.add_argument('--abundance', help='file with one relative abundance per strand (default: uniform)')
    p.add_argument('--coverage', type=float, nargs='+', required=True)
    p = sp.add_parser('cost', help='cost-optimal coverage'); p.add_argument('--rates', required=True)
    p.add_argument('--abundance'); p.add_argument('--N', type=int, required=True); p.add_argument('--rho', type=float, nargs='+', required=True)
    p = sp.add_parser('decode', help='decode a file from reads'); _add_input(p); p.add_argument('model')
    p.add_argument('--rate', type=float, required=True); p.add_argument('--coverage', type=float, nargs='+', required=True)
    p.add_argument('--method', default='turbo'); p.add_argument('--strands', type=int, default=1500); p.add_argument('--pilots', type=int, default=0)
    a = ap.parse_args(argv)
    out = None
    if a.cmd == 'simulate':
        r = dc.simulate(a.n, a.N, a.reads, a.pi, a.pd, a.ps)
        with open(a.out + '.fa', 'w') as f:
            for j, d in enumerate(r.designs): f.write(f'>{j}\n{d}\n')
        with open(a.out + '.tsv', 'w') as f:
            for j, y in r.pairs: f.write(f'{j}\t{y}\n')
        out = dict(designs=a.out + '.fa', pairs=a.out + '.tsv', reads=r.n_reads())
    elif a.cmd == 'fit':
        ch = dc.fit_channel(_reads(a), positional=not a.constant); ch.save(a.out); out = ch.summary() | ch.meta
    elif a.cmd == 'bounds':
        out = dc.bounds(dc.Channel.load(a.model), ks=[int(k) for k in a.ks.split(',')], with_block_cap=a.block_cap)
    elif a.cmd == 'air':
        r, se = dc.air(_reads(a), dc.Channel.load(a.model)); out = dict(air=r, se=se)
    elif a.cmd in ('pool', 'cost'):
        rates = {int(k): v for k, v in json.loads(a.rates).items()}
        w = np.loadtxt(a.abundance) if a.abundance else np.ones(1000)
        if a.cmd == 'pool': out = {str(c): dc.pool_rate(rates, w, c) for c in a.coverage}
        else: out = {str(r): dc.cost_optimum(rates, w, r, a.N) for r in a.rho}
    elif a.cmd == 'decode':
        rd = _reads(a); ch = dc.Channel.load(a.model)
        out = {str(c): dc.decode_experiment(rd, ch, a.rate, c, a.method, min(a.strands, len(rd.designs)), a.pilots) for c in a.coverage}
    json.dump(out, sys.stdout, indent=1); print()

if __name__ == '__main__':
    main()
