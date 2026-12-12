"""Two reads per strand: certified intervals for I(X^N; Y1, Y2)/N.
Z2 = f(X) - log2 W_X(Y1) - log2 W_X(Y2) + log2 q(Y1,Y2) lies in [0, f(X) + h(E1) + h(E2)].
The law of h(E1)+h(E2) is computed from h's law rounded UP to a 0.02-bit grid (conservative tail)."""
import json, sys, zlib, numpy as np
from math import log, log2, sqrt
from multiprocessing import Pool
from certify import *
from ids import logW, logq2, sample_source, channel_batch
GRID=0.02
def hh_law(N,ch):
    hv,hp,LB=h_law(N,ch)
    k=np.ceil(hv/GRID).astype(np.int64); k-=k.min()*0
    w=np.bincount(k,weights=hp)
    w2=np.convolve(w,w)
    v=np.nonzero(w2>0)[0]
    return v*GRID, w2[v], LB
def sample_Z2(N,p,h,ch,n,seed):
    rng=np.random.default_rng(seed); pi,pd,ps=ch; pc=1-pd-ps
    a=-log2(1-p); b=-log2(p/3)
    X=sample_source(N,p,h,n,rng)
    Y1,I1,D1,S1=channel_batch(X,ch,rng); Y2,I2,D2,S2=channel_batch(X,ch,rng)
    Z=np.empty(n); G=np.empty(n); LB={}
    for t in range(n):
        x=X[t]; nch=(x[1:]!=x[:-1]).sum(); f=2+nch*b+(N-1-nch)*a
        Z[t]=f+(logq2(N,Y1[t],Y2[t],p,h,ch)-logW(x,Y1[t],ch)-logW(x,Y2[t],ch))/LN2
        g=f
        for (Y,I_,D_,S_) in ((Y1[t],I1[t],D1[t],S1[t]),(Y2[t],I2[t],D2[t],S2[t])):
            m=len(Y)
            if m not in LB: LB[m]=logB(N,m,ch)
            g+=LB[m]-(I_*log(pi/4)+(N-I_)*log(1-pi)+D_*log(pd)+S_*log(ps/3)+(N-D_-S_)*log(pc))/LN2
        G[t]=g
    return Z,G
def run(t):
    name,N,p,n=t; S=json.load(open('settings.json')); ch=tuple(S[name])
    seed=zlib.crc32(f'two-{name}-{N}'.encode())
    Z,G=sample_Z2(N,p,0,ch,n,seed); assert (Z<=G+1e-7).all() and (Z>=-1e-7).all()
    r=interval(N,p,0,ch,Z,laws=hh_law(N,ch)); r.update(name=name,N=N,p=p,reads=2)
    np.save(f'Z/two_{name}_N{N}.npy',Z)
    return {k:(float(v) if isinstance(v,np.floating) else v) for k,v in r.items()}
if __name__=='__main__':
    N=int(sys.argv[1]); n=int(sys.argv[2]); P=json.load(open('pilot.json'))
    best={}
    for r in P:
        if r['h']==0 and (r['name'] not in best or r['est']>best[r['name']]['est']): best[r['name']]=r
    tasks=[(nm,N,best[nm]['p'],n) for nm in best]
    with Pool(2) as Pp: R=Pp.map(run,tasks,chunksize=1)
    json.dump(R,open(f'two_N{N}.json','w'),indent=1)
    for r in R: print(r['name'],r['N'],r['p'],round(r['est'],5),round(r['lo'],5),round(r['hi'],5),round(r['lo1'],5))
