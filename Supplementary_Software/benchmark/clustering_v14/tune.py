"""Tune clustering parameters per dataset on strand set 0 at the ideal-cluster threshold coverage (tuning subsample
seed 5, never used in the benchmark). Rule: highest recall among settings with purity >= 0.995."""
import sys, json, gzip, numpy as np, itertools
sys.path.insert(0,'core')
import clusterer as C
C0={'song_0d':3.5,'organick':3,'meiser_unaged':3.5,'cnr':3.5,'chandak0':2.75,'antk_f1':3.5,'lietard_capped':2.75}
name=sys.argv[1]; cov=C0[name]
d=json.load(gzip.open(f'data/{name}_s0.json.gz','rt')); N=d['N']
rng=np.random.default_rng(5); p=min(1,cov/d['mean_avail'])
reads=[[r for r in rs if rng.random()<p] for rs in d['reads']]
orig=C.cluster_pool; res=[]
for k,thr,b in itertools.product([6,7,8],[0.15,0.2,0.25,0.3,0.35,0.4],[16,24]):
    C.cluster_pool=lambda pool,N_,k=8,thrf=0.15,seed=0,_b=b: orig(pool,N_,k=k,thrf=thrf,bands=_b,seed=seed)
    out,st=C.clustered_reads(reads,N,k,thr,1); res.append(((k,thr,b),st))
ok=[r for r in res if r[1]['purity']>=0.995]
best=max(ok,key=lambda r:(r[1]['recall'],-r[0][2],-r[0][1])) if ok else None
paper={'song_0d':(8,0.15),'organick':(8,0.15),'meiser_unaged':(8,0.15),'cnr':(8,0.3),'chandak0':(8,0.3),'antk_f1':(7,0.3),'lietard_capped':(7,0.3)}[name]
print(json.dumps(dict(name=name,best=best[0],stats={a:round(v,4) for a,v in best[1].items()})))
