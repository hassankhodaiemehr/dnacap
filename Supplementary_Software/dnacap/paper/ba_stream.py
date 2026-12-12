"""Streaming Blahut-Arimoto with S4 symmetry and dual certificate (one read), optional homopolymer limit h."""
import ctypes, itertools, json, sys, time, numpy as np
from math import log
lib=ctypes.CDLL('./libstream.so'); D=ctypes.c_double; I=ctypes.c_int; P8=ctypes.POINTER(ctypes.c_int8); PD=ctypes.POINTER(ctypes.c_double)
lib.stream_pass.restype=None; lib.stream_pass.argtypes=[I,I,P8,PD,D,D,D,I,PD,PD,PD,PD,I]
lib.symmetrise.restype=None; lib.symmetrise.argtypes=[I,PD,PD,I]
LN2=log(2)
def canon(x):
    m={}; return tuple(m.setdefault(b,len(m)) for b in x)
def maxrun(x):
    r=m=1
    for i in range(1,len(x)):
        r=r+1 if x[i]==x[i-1] else 1; m=max(m,r)
    return m
def reps_of(N,h=0):
    reps={}
    for x in itertools.product(range(4),repeat=N):
        if h and maxrun(x)>h: continue
        reps.setdefault(canon(x),0); reps[canon(x)]+=1
    R=list(reps); return np.array(R,np.int8), np.array([reps[r] for r in R],float)
def run(N,ch,h=0,maxit=60,tol=1e-9,T=2,log_=print):
    R,sz=reps_of(N,h); nR=len(R); L=(4**(2*N+1)-1)//3
    qt=np.zeros(L); q=np.empty(L); H=np.empty(nR); s=np.empty(nR)
    w=sz/sz.sum(); pr=lambda a:a.ctypes.data_as(PD)
    hist=[]
    for it in range(maxit):
        qt[:]=0; t0=time.time()
        lib.stream_pass(N,nR,R.ctypes.data_as(P8),pr(w),*ch,0,pr(qt),None,pr(H),None,T)
        lib.symmetrise(N,pr(qt),pr(q),T)
        lib.stream_pass(N,nR,R.ctypes.data_as(P8),None,*ch,1,None,pr(q),pr(H),pr(s),T)
        Ival=float((w*s).sum()); U=float(s.max())
        hist.append(dict(it=it,I=Ival/LN2/N,U=U/LN2/N)); log_(N,h,it,round(Ival/LN2/N,7),round(U/LN2/N,7),round(time.time()-t0,1))
        if (U-Ival)/LN2<tol: break
        w=w*np.exp(s-s.max()); w/=w.sum()
    return dict(N=N,h=h,IperN=Ival/LN2/N,UperN=U/LN2/N,iters=it+1,orbits=nR,hist=hist)
if __name__=='__main__':
    N=int(sys.argv[1]); h=int(sys.argv[2]); names=sys.argv[3].split(','); S=json.load(open('settings.json')); out={}
    fn=f'bas_N{N}'+(f'_h{h}' if h else '')+'.json'
    try: out=json.load(open(fn))
    except Exception: pass
    for nm in names:
        out[nm]=run(N,tuple(S[nm]),h,log_=lambda *a:print(nm,*a,flush=True)); json.dump(out,open(fn,'w'),indent=1)
