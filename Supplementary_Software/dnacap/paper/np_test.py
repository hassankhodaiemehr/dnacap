import sys, time
from decode_demo import Experiment
from bench_decoders import CFG, P
name=sys.argv[1]; covs=[float(c) for c in sys.argv[2].split(',')]; meth=sys.argv[3]
rate, pil, nsub, lf, beta = CFG[name]
pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
ex = Experiment(name, pf, f'air_{name}.json', S=1500, nsub=nsub, lenfilter=lf); ex.beta = beta
ex.setup_code(rate, pilot_every=pil); d=ex.density; ex.setup_code(d/2, pilot_every=0)
for c in covs:
    t=time.time(); r=ex.run(c,1,meth); print(meth,c,r['ok'],r['info_err'],round(time.time()-t,1),flush=True)
