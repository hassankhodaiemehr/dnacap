import json,gzip,ctypes,sys,numpy as np
L=ctypes.CDLL('./libair.so'); dp=ctypes.POINTER(ctypes.c_double); bp=ctypes.POINTER(ctypes.c_byte)
for f in (L.logq_iid,L.logq_markov): f.restype=ctypes.c_double
D=lambda a: np.ascontiguousarray(a,np.float64).ctypes.data_as(dp)
ENC=np.full(256,-1,np.int8)
for c,v in zip(b'ACGT',range(4)): ENC[c]=v
BASE='/sessions/'  # unused
root=sys.argv[1]; names=sys.argv[2].split(','); nper=int(sys.argv[3]); LT=float(sys.argv[4]) if len(sys.argv)>4 else 9.0
out={}
for name in names:
    rng=np.random.default_rng(1)
    X=[];Y=[];model=None
    for st in range(5):
        d=json.load(gzip.open(f'{root}/{name}_s{st}.json.gz','rt'))
        if model is None: model=d['model']; N=d['N']
        x=np.asarray(d['x'],np.int8)
        for j,rs in enumerate(d['reads']):
            X.append(x[j])
            if rs: Y.append((len(X)-1, rs[rng.integers(len(rs))], len(rs)))
    X=np.array(X)
    # design statistics
    eq=(X[:,1:]==X[:,:-1]).mean()
    C=np.zeros((4,4)); np.add.at(C,(X[:,:-1].ravel(),X[:,1:].ravel()),1)
    Tr=(C+0.5)/(C+0.5).sum(1,keepdims=True); f=np.bincount(X.ravel(),minlength=4)/X.size
    p0=np.bincount(X[:,0],minlength=4)+0.5; p0=p0/p0.sum()
    Hrate=-(f[:,None]*Tr*np.log2(Tr)).sum()  # bits/nt (stationary approx)
    NR=(np.ones((4,4))-np.eye(4))/3; u4=np.full(4,.25)
    m=model; g=np.asarray(m['g']);dd=np.asarray(m['d']);ss=np.asarray(m['s']);u=np.asarray(m['u']);K=np.asarray(m['K']).ravel();mode=m['mode']
    PU=np.full((N,4),.25)
    idx=rng.permutation(len(Y))[:nper]
    sU=[];sE=[];sN=[];CN=[]
    for t in idx:
        j,r,cn=Y[t]; y=ENC[np.frombuffer(r.encode(),np.uint8)]
        if (y<0).any() or abs(len(y)-N)>LT*N: continue
        y=np.ascontiguousarray(y); M=len(y); yb=y.ctypes.data_as(bp)
        Px=np.zeros((N,4)); Px[np.arange(N),X[j]]=1
        lw=L.logq_iid(N,mode,yb,M,D(g),D(dd),D(ss),D(u),D(K),D(Px))
        lu=L.logq_iid(N,mode,yb,M,D(g),D(dd),D(ss),D(u),D(K),D(PU))
        le=L.logq_markov(N,mode,yb,M,D(g),D(dd),D(ss),D(u),D(K),D(p0),D(Tr))
        ln=L.logq_markov(N,mode,yb,M,D(g),D(dd),D(ss),D(u),D(K),D(u4),D(NR))
        sU.append(lw-lu); sE.append(lw-le); sN.append(lw-ln); CN.append(cn)
    c=1/np.log(2)/N
    def ms(a): a=np.array(a)*c; return float(a.mean()), float(a.std(ddof=1)/np.sqrt(len(a)))
    from scipy.stats import spearmanr
    a=np.array(sE)*c; cnA=np.array(CN); rho,pv=spearmanr(cnA,a); q=np.quantile(cnA,[.25,.75]); lowq=a[cnA<=q[0]].mean(); hiq=a[cnA>=q[1]].mean()
    out[name]=dict(abund_spearman=float(rho),abund_p=float(pv),air_lowq=float(lowq),air_highq=float(hiq),N=N,n=len(sU),frac_equal_adjacent=float(eq),base_freq=f.tolist(),H_markov_emp=float(Hrate),
                   air_uniform=ms(sU),air_empirical_markov=ms(sE),air_norepeat=ms(sN),transition=Tr.tolist())
    print(name,'rho',round(rho,3),'p',round(pv,3),'lowQ',round(lowq,4),'highQ',round(hiq,4),N,len(sU),'eq',round(eq,4),'Hemp',round(Hrate,4),'AIR U',[round(v,4) for v in ms(sU)],'emp',[round(v,4) for v in ms(sE)],'norep',[round(v,4) for v in ms(sN)],flush=True)
json.dump(out,open(f'air_ref_{names[0]}.json','w'),indent=1)
