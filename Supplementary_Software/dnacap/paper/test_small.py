import itertools, numpy as np
from math import exp, log
from ids import *
rng=np.random.default_rng(1)
ch=(0.07,0.11,0.13)
def brute_W(x,ch):
    # enumerate all event sequences -> distribution over outputs
    pi,pd,ps=ch; dist={}
    def rec(i,out,pr):
        if i==len(x): dist[tuple(out)]=dist.get(tuple(out),0)+pr; return
        for insv in [None,0,1,2,3]:
            pr1=pr*((1-pi) if insv is None else pi/4); o1=out+([] if insv is None else [insv])
            rec2(i,o1,pr1)
    def rec2(i,out,pr):
        b=x[i]
        rec(i+1,out,pr*ch[1])
        for s in range(1,4): rec(i+1,out+[(b+s)%4],pr*ch[2]/3)
        rec(i+1,out+[b],pr*(1-ch[1]-ch[2]))
    rec(0,[],1.0); return dist
for N in [1,2,3]:
    for x in itertools.product(range(4),repeat=N):
        d=brute_W(np.array(x),ch); tot=sum(d.values())
        err=max(abs(exp(logW(np.array(x,np.int8),np.array(y,np.int8),ch))-v) for y,v in d.items())
        assert abs(tot-1)<1e-12 and err<1e-14, (x,err,tot)
print('W ok')
# q vs brute for source with h
for (p,h) in [(0.4,0),(0.7,2),(0.2,1),(0.5,3)]:
    N=4
    X=list(itertools.product(range(4),repeat=N))
    px=np.array([exp(source_logp(np.array(x),p,h)) for x in X]); assert abs(px.sum()-1)<1e-12
    ys=[np.array(rng.integers(0,4,rng.integers(0,9)),np.int8) for _ in range(30)]
    for y in ys:
        q=sum(px[k]*exp(logW(np.array(X[k],np.int8),y,ch)) for k in range(len(X)) if px[k]>0)
        q2=exp(logq(N,y,p,h,ch)); assert abs(q-q2)<=1e-12*max(q,1e-300)+1e-300, (p,h,y,q,q2)
        y2=np.array(rng.integers(0,4,rng.integers(0,9)),np.int8)
        qq=sum(px[k]*exp(logW(np.array(X[k],np.int8),y,ch)+logW(np.array(X[k],np.int8),y2,ch)) for k in range(len(X)) if px[k]>0)
        qq2=exp(logq2(N,y,y2,p,h,ch)); assert abs(qq-qq2)<=1e-11*qq+1e-300,(qq,qq2)
print('q, q2 ok')
# sampler check: empirical source law
X=sample_source(4,0.7,2,200000,rng)
from collections import Counter
c=Counter(map(tuple,X)); mx=max(abs(c[x]/200000-exp(source_logp(np.array(x),0.7,2))) for x in itertools.product(range(4),repeat=4))
print('sampler max dev',mx)
