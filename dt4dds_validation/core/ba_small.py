"""Exact block capacity C_N of the quaternary IDS strand channel for small N, with the
base-permutation symmetry (S4) and the dual certificate max_o s_o - I."""
import ctypes, itertools, json, sys, time, numpy as np
from ids import _lib, p8, _cd, LN2
_lib.row_W.restype=None; _lib.row_W.argtypes=[ctypes.c_int,ctypes.POINTER(ctypes.c_int8),ctypes.c_double,ctypes.c_double,ctypes.c_double,_cd]
PERMS=list(itertools.permutations(range(4)))
def canon(x):  # relabel bases in order of first appearance
    m={}; return tuple(m.setdefault(b,len(m)) for b in x)
def outputs_perm_index(N):
    """for each permutation s, index array idx_s with y -> s(y)"""
    idxs=[]
    for s in PERMS:
        s=np.array(s); parts=[]; off=0
        for l in range(2*N+1):
            v=np.arange(4**l,dtype=np.int64); digits=[(v>>(2*(l-1-k)))&3 for k in range(l)]
            w=np.zeros_like(v)
            for d in digits: w=w*4+s[d]
            parts.append(off+w); off+=4**l
        idxs.append(np.concatenate(parts))
    return idxs
def maxrun(x):
    r=m=1
    for i in range(1,len(x)):
        r=r+1 if x[i]==x[i-1] else 1; m=max(m,r)
    return m
def capacity(N,ch,tol=1e-10,maxit=200000,h=0):
    reps={}
    for x in itertools.product(range(4),repeat=N):
        if h and maxrun(x)>h: continue
        reps.setdefault(canon(x),[]).append(x)
    R=list(reps); sizes=np.array([len(reps[r]) for r in R],float)
    L=(4**(2*N+1)-1)//3
    Wr=np.empty((len(R),L))
    for k,r in enumerate(R): _lib.row_W(N,p8(np.array(r)),*ch,Wr[k].ctypes.data_as(_cd))
    assert np.allclose(Wr.sum(1),1,atol=1e-10)
    idx=outputs_perm_index(N)
    H=np.array([-(w[w>0]*np.log(w[w>0])).sum() for w in Wr])   # row entropies (nats)
    w=sizes/sizes.sum()
    for it in range(maxit):
        qt=w@Wr; q=sum(qt[i] for i in idx)/len(idx)          # symmetrised output law
        lq=np.log(np.where(q>0,q,1)); cross=-(Wr@lq)           # -sum W log q
        s=cross-H                                             # D(W_rep||q) in nats
        I=(w*s).sum()
        gap=s.max()-I
        if gap<tol: break
        w=w*np.exp(s-s.max()); w/=w.sum()
    return I/LN2, s.max()/LN2, it, len(R)
if __name__=='__main__':
    N=int(sys.argv[1]); h=int(sys.argv[2]) if len(sys.argv)>2 else 0; out={}
    settings=json.load(open('settings.json'))
    for name,ch in settings.items():
        t=time.time(); I,U,it,nr=capacity(N,tuple(ch),h=h)
        out[name]=dict(N=N,I=I,U=U,IperN=I/N,UperN=U/N,iters=it,orbits=nr)
        print(name,N,round(I/N,6),round(U/N,6),it,nr,round(time.time()-t,1),flush=True)
        json.dump(out,open(f'ba_N{N}'+(f'_h{h}' if h else '')+'.json','w'),indent=1)
