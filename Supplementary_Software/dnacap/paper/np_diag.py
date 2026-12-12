import sys, numpy as np
from decode_demo import Experiment, detect, consensus, enc
from bench_decoders import CFG, P
name=sys.argv[1]; cov=float(sys.argv[2])
rate, pil, nsub, lf, beta = CFG[name]
pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
ex = Experiment(name, pf, f'air_{name}.json', S=300, nsub=nsub, lenfilter=lf); ex.beta=beta
reads, rng = ex.sample(cov, 1); N=ex.N
ys=[enc(r) for rs in reads for r in rs]; sid=np.array([j for j,rs in enumerate(reads) for _ in rs])
def ser(prior):
    like,_=detect(ex.model,N,ys,sid,prior.reshape(-1))
    L=np.zeros((ex.S,N,4)); np.add.at(L,sid,beta*np.log(np.maximum(like,1e-300)))
    has=np.array([len(r)>0 for r in reads])
    return float((L.argmax(-1)!=ex.x)[has].mean())
uni=np.full((ex.S,N,4),0.25); print('uniform prior SER',ser(uni))
for pe in (10,5):
    pp=uni.copy(); m=np.zeros(N,bool); m[pe//2::pe]=True
    pp[:,m]=1e-6; np.put_along_axis(pp[:,m],ex.x[:,m][...,None],1,-1)
    q=uni.copy(); q[:,m]=1e-6
    for j in range(ex.S):
        q[j,m,ex.x[j,m]]=1
    print('pilots every',pe,'SER',ser(q))
for a in (0.5,0.7,0.9):
    pr=uni.copy(); nok=0
    for j,rs in enumerate(reads):
        if len(rs)<2: continue
        cs=consensus(rs,rng)
        if len(cs)!=N: continue
        nok+=1; v=enc(cs); pj=np.full((N,4),(1-a)/3); pj[np.arange(N),v]=a; pr[j]=pj
    print('consensus anchor',a,'SER',ser(pr),'cons len ok',nok)
for a in (0.6,):
    pr=uni.copy()
    for j,rs in enumerate(reads):
        if not rs: continue
        cs=consensus(rs,rng) if len(rs)>1 else rs[0]
        v=enc(cs)[:N]; n=len(v)
        pj=np.full((N,4),0.25); pj[:n]=(1-a)/3; pj[np.arange(n),v]=a
        pr[j]=pj
    print('consensus anchor any length',a,'SER',ser(pr))
    # two passes: re-anchor with own posterior (self-consistent)
    like,_=detect(ex.model,N,ys,sid,pr.reshape(-1))
    L=np.zeros((ex.S,N,4)); np.add.at(L,sid,beta*np.log(np.maximum(like,1e-300)))
    Pb=np.exp(L-L.max(-1,keepdims=True)); Pb/=Pb.sum(-1,keepdims=True)
    pr2=0.8*Pb+0.2*0.25
    print('second pass SER',ser(pr2))
