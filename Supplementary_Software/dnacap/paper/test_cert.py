import itertools, numpy as np
from math import exp, log
from ids import *
from certify import *
import ba_small
for (N,p,h,ch) in [(4,0.6,0,(0.057,0.062,0.026)),(4,0.8,2,(0.033,0.033,0.034)),(4,0.75,0,(0.0018,0.0016,0.0036))]:
    X=list(itertools.product(range(4),repeat=N)); L=(4**(2*N+1)-1)//3
    W=np.empty((len(X),L))
    for k,x in enumerate(X): ba_small._lib.row_W(N,p8(np.array(x)),*ch,W[k].ctypes.data_as(ba_small._cd))
    px=np.array([exp(source_logp(np.array(x),p,h)) for x in X])
    q=px@W; m=px>0
    Iex=(px[m,None]*W[m]*np.log(np.where(W[m]>0,W[m],1)/np.where(q>0,q,1))).sum()/LN2
    # law checks
    fv,fp=f_law(N,p,h); HX=(fv*fp).sum(); HXex=-(px[m]*np.log2(px[m])).sum()
    hv,hp,_=h_law(N,ch)
    Z,G=sample_Z(N,p,h,ch,40000,7)
    r=interval(N,p,h,ch,Z,laws=(hv,hp,None))
    Eg=(fv*fp).sum()+(hv*hp).sum()
    print("gSE",G.std()/np.sqrt(len(G)));print(N,p,h,'I/N exact',Iex/N,'est',r['est'],'+-',r['se'],'CI',r['lo'],r['hi'],'| H ok',abs(HX-HXex)<1e-9,
          '| Z<=g',bool((Z<=G+1e-9).all()),'Z>=0',bool((Z>=-1e-9).all()),'| Eg law',Eg,'sample',G.mean(),'| fsum',fp.sum(),'hsum',hp.sum())
