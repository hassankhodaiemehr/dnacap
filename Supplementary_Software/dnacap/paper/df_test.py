import time, numpy as np
from decode_demo import Experiment
import dnaformer_wrap as DF
P='./data/proc/'
t0=time.time(); DF._load(); print('load',round(time.time()-t0,1),flush=True)
for name in ['dnaf_nano','dnaf_illu']:
    ex=Experiment(name,P+name+'.pp',f'air_{name}.json',S=200)
    for cov in [3,6]:
        reads,rng=ex.sample(cov,1)
        t=time.time(); pr=DF.probs(reads)
        est=pr.argmax(-1); truth=ex.x[:,12:]
        has=np.array([len(r)>0 for r in reads])
        print(name,cov,'time/cluster',round((time.time()-t)/len(reads),3),'symbol err',round(float((est!=truth)[has].mean()),4),'strand exact',round(float((est==truth).all(1)[has].mean()),3),flush=True)
