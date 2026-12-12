"""Symbol error rate of per-strand soft estimates (before the outer code) for pilot-free variants vs pilots."""
import sys, json, numpy as np
from decode_demo import Experiment, detect, detect_pairs, consensus, enc
from bench_decoders import CFG, P
out = {}
for name in sys.argv[1].split(','):
  rate, pil, nsub, lf, beta = CFG[name]
  pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
  ex = Experiment(name, pf, f'air_{name}.json', S=300, nsub=nsub, lenfilter=lf); ex.beta=beta
  N = ex.N
  for cov in (4, 6):
    reads, rng = ex.sample(cov, 1)
    ys=[enc(r) for rs in reads for r in rs]; sid=np.array([j for j,rs in enumerate(reads) for _ in rs])
    has=np.array([len(r)>0 for r in reads]); uni=np.full((ex.S,N,4),0.25)
    def comb(like):
        L=np.zeros((ex.S,N,4)); np.add.at(L,sid,beta*np.log(np.maximum(like,1e-300))); return L
    def ser_L(L, mask=None):
        e=(L.argmax(-1)!=ex.x)
        if mask is not None: e=e[:, ~mask]
        return float(e[has].mean())
    r = {}
    like,_=detect(ex.model,N,ys,sid,uni.reshape(-1)); r['uniform prior'] = ser_L(comb(like))
    # leave-one-out iteration (4 passes)
    ll = np.log(np.maximum(like,1e-300))
    for p in range(4):
        tot=np.zeros((ex.S,N,4)); np.add.at(tot,sid,ll); pri=beta*(tot[sid]-ll); pri=np.exp(pri-pri.max(-1,keepdims=True)); pri/=pri.sum(-1,keepdims=True)
        pri=0.99*pri+0.0025
        lk=np.empty_like(like)
        for k in range(len(ys)): lk[k]=detect(ex.model,N,[ys[k]],np.array([0]),pri[k].reshape(-1))[0][0]
        ll=np.log(np.maximum(lk,1e-300))
    r['leave-one-out iteration'] = ser_L(comb(lk))
    # consensus anchor
    pr=uni.copy()
    for j,rs in enumerate(reads):
        if len(rs)<2: continue
        cs=consensus(rs,rng)
        if len(cs)!=N: continue
        v=enc(cs); pj=np.full((N,4),0.1); pj[np.arange(N),v]=0.7; pr[j]=pj
    like,_=detect(ex.model,N,ys,sid,pr.reshape(-1)); r['consensus anchor'] = ser_L(comb(like))
    # joint pairs
    pairs=[]; psid=[]; singles=[]; ssid=[]
    for j,rs in enumerate(reads):
        v=[enc(x) for x in rs]
        for k in range(0,len(v)-1,2): pairs.append((v[k],v[k+1])); psid.append(j)
        if len(v)%2: singles.append(v[-1]); ssid.append(j)
    L=np.zeros((ex.S,N,4))
    if pairs:
        lp,_=detect_pairs(ex.model,N,pairs,np.full((len(pairs),N,4),0.25)); np.add.at(L,np.array(psid),beta*np.log(np.maximum(lp,1e-300)))
    if singles:
        ls,_=detect(ex.model,N,singles,np.array(ssid),uni.reshape(-1)); np.add.at(L,np.array(ssid),beta*np.log(np.maximum(ls,1e-300)))
    r['joint pairs'] = ser_L(L)
    for pe in (10, 5):
        m=np.zeros(N,bool); m[pe//2::pe]=True; q=uni.copy(); q[:,m]=1e-6
        for j in range(ex.S): q[j,m,ex.x[j,m]]=1
        like,_=detect(ex.model,N,ys,sid,q.reshape(-1)); r[f'pilots every {pe}'] = ser_L(comb(like), m)
    out[f'{name}_{cov}'] = r; print(name, cov, {k: round(v,3) for k,v in r.items()}, flush=True)
json.dump(out, open('nopilot_ser.json','w'), indent=1)
