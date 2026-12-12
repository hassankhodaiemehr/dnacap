import sys, numpy as np, time
from decode_demo import Experiment, detect, detect_pairs, enc
from bench_decoders import CFG, P
name=sys.argv[1]; cov=float(sys.argv[2])
rate, pil, nsub, lf, beta = CFG[name]
pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
ex = Experiment(name, pf, f'air_{name}.json', S=200, nsub=nsub, lenfilter=lf); ex.beta=beta
reads, rng = ex.sample(cov, 1); N=ex.N
pairs=[]; psid=[]; singles=[]; ssid=[]
for j,rs in enumerate(reads):
    v=[enc(r) for r in rs]
    for k in range(0,len(v)-1,2): pairs.append((v[k],v[k+1])); psid.append(j)
    if len(v)%2: singles.append(v[-1]); ssid.append(j)
t=time.time()
pri=np.full((len(pairs),N,4),0.25)
lp,_=detect_pairs(ex.model,N,pairs,pri)
L=np.zeros((ex.S,N,4)); np.add.at(L,np.array(psid),beta*np.log(np.maximum(lp,1e-300)))
if singles:
    ls,_=detect(ex.model,N,singles,np.array(ssid),np.full((ex.S,N,4),0.25).reshape(-1)); np.add.at(L,np.array(ssid),beta*np.log(np.maximum(ls,1e-300)))
has=np.array([len(r)>0 for r in reads])
print('pairs',len(pairs),'time',round(time.time()-t,1),'SER',float((L.argmax(-1)!=ex.x)[has].mean()))
