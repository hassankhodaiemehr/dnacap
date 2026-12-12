import sys, time
from decode_demo import Experiment
import bench_decoders as B
name=sys.argv[1]; covs=[float(c) for c in sys.argv[2].split(',')]; algo=sys.argv[3]
rate, pil, nsub, lf, beta = B.CFG[name]
pf = B.P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
ex = Experiment(name, pf, f'air_{name}.json', S=1500, nsub=nsub, lenfilter=lf); ex.beta = beta
ex.setup_code(rate, pilot_every=pil)
for c in covs:
    t=time.time(); print(algo,c,B.run_baseline(ex,c,1,algo),round(time.time()-t,1),flush=True)
