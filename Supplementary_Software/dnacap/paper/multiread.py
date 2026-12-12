"""k = 1, 2, 3 reads at a common N: certified intervals for I(X;Y^k)/N from the same samples."""
import json, sys, zlib, ctypes, numpy as np
from math import log, log2
from multiprocessing import Pool
from certify import *
from ids import _lib, _c8, p8, logW, logq, logq2, sample_source, channel_batch
_lib.log_q3.restype=ctypes.c_double; _lib.log_q3.argtypes=[ctypes.c_int,ctypes.c_int,_c8,ctypes.c_int,_c8,ctypes.c_int,_c8,ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_double]
GRID=0.02
def logq3(N,y1,y2,y3,p,ch):
    z=np.zeros(1,np.int8); f=lambda y:p8(y if len(y) else z)
    return _lib.log_q3(N,len(y1),f(y1),len(y2),f(y2),len(y3),f(y3),p,*ch)
def eta_law_k(N,ch,k):
    hv,hp,_=h_law(N,ch)
    w=np.bincount(np.ceil(hv/GRID).astype(np.int64),weights=hp); out=w.copy()
    for _ in range(k-1): out=np.convolve(out,w)
    v=np.nonzero(out>0)[0]; return v*GRID, out[v]
def run(t):
    name,N,p,n=t; ch=tuple(json.load(open('settings.json'))[name]); pi,pd,ps=ch; pc=1-pd-ps
    rng=np.random.default_rng(zlib.crc32(f'multi-{name}-{N}'.encode()))
    X=sample_source(N,p,0,n,rng); R=[channel_batch(X,ch,rng) for _ in range(3)]
    a=-log2(1-p); b=-log2(p/3); LB={}
    Z=np.empty((3,n)); G=np.empty((3,n))
    for t_ in range(n):
        x=X[t_]; nch=(x[1:]!=x[:-1]).sum(); f=2+nch*b+(N-1-nch)*a
        ys=[R[r][0][t_] for r in range(3)]
        lw=[logW(x,y,ch) for y in ys]
        etas=[]
        for r in range(3):
            m=len(ys[r]); I_,D_,S_=R[r][1][t_],R[r][2][t_],R[r][3][t_]
            if m not in LB: LB[m]=logB(N,m,ch)
            etas.append(LB[m]-(I_*log(pi/4)+(N-I_)*log(1-pi)+D_*log(pd)+S_*log(ps/3)+(N-D_-S_)*log(pc))/LN2)
        lq=[logq(N,ys[0],p,0,ch), logq2(N,ys[0],ys[1],p,0,ch), logq3(N,ys[0],ys[1],ys[2],p,ch)]
        for k in range(3):
            Z[k,t_]=f+(lq[k]-sum(lw[:k+1]))/LN2; G[k,t_]=f+sum(etas[:k+1])
    assert (Z<=G+1e-7).all() and (Z>=-1e-7).all()
    out=[]
    for k in range(3):
        r=interval(N,p,0,ch,Z[k],laws=(*eta_law_k(N,ch,k+1),None)); r.update(name=name,N=N,p=p,reads=k+1)
        out.append({kk:(float(v) if isinstance(v,np.floating) else v) for kk,v in r.items()})
    np.save(f'Z/multi_{name}_N{N}.npy',Z)
    return out
if __name__=='__main__':
    N=int(sys.argv[1]); n=int(sys.argv[2]); P=json.load(open('pilot.json')); best={}
    for r in P:
        if r['h']==0 and (r['name'] not in best or r['est']>best[r['name']]['est']): best[r['name']]=r
    with Pool(2) as Pp: R=Pp.map(run,[(nm,N,best[nm]['p'],n) for nm in best],chunksize=1)
    R=[x for r in R for x in r]; json.dump(R,open(f'multi_N{N}.json','w'),indent=1)
    for r in R: print(r['name'],r['reads'],round(r['est'],4),round(r['lo1'],4),round(r['hi'],4),round(r['tau_over_N'],2))
