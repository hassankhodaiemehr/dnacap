import sys, json, time
from decode_demo import Experiment
P = './data/proc/'
name, rate = sys.argv[1], float(sys.argv[2]); S = int(sys.argv[3]); nsub = int(sys.argv[4]) if len(sys.argv) > 4 else 0
pil = int(sys.argv[5]) if len(sys.argv) > 5 else 0
LF = (float(sys.argv[6]), float(sys.argv[7])) if len(sys.argv) > 7 else (0.75, 1.35)
BETA = float(sys.argv[8]) if len(sys.argv) > 8 else 1.0
pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
CL = {int(k): v for k, v in json.load(open(f'clus_{name}.json'))['clusters'].items()}
ex = Experiment(name, pf, f'air_{name}.json', S=S, nsub=nsub, clusters=CL, lenfilter=LF); ex.beta = BETA; ex.setup_code(rate, pilot_every=pil)
GRID = [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50]
out = dict(name=name, rate=rate, density=ex.density, pilot_every=pil, N=ex.N, S=ex.S, mean_avail=ex.mean_avail, methods={})
print(name, rate, 'density', round(ex.density, 3), 'pilots', pil, 'N', ex.N, 'S', ex.S, 'avail', round(ex.mean_avail, 1), flush=True)
start = 0
for meth in ['turbo', 'cons_hard']:
    res = {}; cmin = None
    for gi, c in enumerate(GRID):
        if gi < start: continue
        if c > 0.95 * ex.mean_avail: break
        rs = [ex.run(c, sd, meth) for sd in (1, 2, 3)]
        res[c] = [(r['ok'], r['info_err'], r['dropout']) for r in rs]
        print(meth, c, res[c], flush=True)
        if sum(r['ok'] for r in rs) >= 2: cmin = c; break
    out['methods'][meth] = dict(cmin=cmin, trials=res)
    # weaker receivers cannot need less coverage than turbo: start scanning a little below previous cmin
    if cmin is not None: start = max(0, GRID.index(cmin) - 2)
    json.dump(out, open(f'dec_{name}_{rate}_p{pil}_clus.json', 'w'), indent=1)
print('DONE', {m: v['cmin'] for m, v in out['methods'].items()})
