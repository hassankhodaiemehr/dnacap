"""Recompute all intervals with tau chosen deterministically (no samples) to minimize the range term plus the tail:
tau = argmin 7 tau ln(2/delta')/(3(n-1)) + t(tau)."""
import json, numpy as np
from math import log, sqrt
from certify import f_law, h_law, tail, mp_dev, FP_SLACK, entropy_bits
from multiread import eta_law_k
from tworead import hh_law
S=json.load(open('settings.json'))
def best_tau(fv,fp,hv,hp,n,dl):
    L=log(2/dl); hi=float(fv.max()+hv.max())
    grid=np.linspace(0.02*hi,hi,60); vals=[7*t*L/(3*(n-1))+tail(fv,fp,hv,hp,t) for t in grid]
    k=int(np.argmin(vals)); lo_,hi_=grid[max(k-1,0)],grid[min(k+1,len(grid)-1)]
    for _ in range(25):
        a=lo_+(hi_-lo_)/3; b=hi_-(hi_-lo_)/3
        fa=7*a*L/(3*(n-1))+tail(fv,fp,hv,hp,a); fb=7*b*L/(3*(n-1))+tail(fv,fp,hv,hp,b)
        if fa<fb: hi_=b
        else: lo_=a
    return 0.5*(lo_+hi_)
def bounds(N,p,h,Z,laws,delta=1e-3):
    HX,fv,fp=entropy_bits(N,p,h); hv,hp=laws; n=len(Z); out={}
    for key,dl in (('lo1',delta),('two',delta/2)):
        tau=best_tau(fv,fp,hv,hp,n,dl); t=tail(fv,fp,hv,hp,tau); Zc=np.minimum(Z,tau); dev=mp_dev(Zc,tau,dl)
        if key=='lo1': out.update(lo1=(HX-Zc.mean()-dev-t)/N-FP_SLACK, tau1=tau/N, t1=t/N, range1=7*tau*log(2/dl)/(3*(n-1))/N)
        else: out.update(lo=(HX-Zc.mean()-dev-t)/N-FP_SLACK, hi=(HX-Zc.mean()+dev)/N+FP_SLACK, tau2=tau/N)
    out.update(est=(HX-Z.mean())/N, n=n, HX_over_N=HX/N); return out
res={'main':[], 'two':[], 'multi':[]}
HL={}
def hl(N,ch):
    k=(N,ch)
    if k not in HL: hv,hp,_=h_law(N,ch); HL[k]=(hv,hp)
    return HL[k]
for r in json.load(open('main.json')):
    ch=tuple(S[r['name']]); Z=np.load(f"Z/{r['name']}_h{r['h']}_N{r['N']}.npy")
    b=bounds(r['N'],r['p'],r['h'],Z,hl(r['N'],ch)); b.update(name=r['name'],h=r['h'],N=r['N'],p=r['p'],old_lo1=r['lo1']); res['main'].append(b)
    print('main',r['name'],r['h'],r['N'],round(r['lo1'],5),'->',round(b['lo1'],5),flush=True)
for r in json.load(open('two_N100.json')):
    ch=tuple(S[r['name']]); Z=np.load(f"Z/two_{r['name']}_N100.npy"); hv,hp,_=hh_law(100,ch)
    b=bounds(100,r['p'],0,Z,(hv,hp)); b.update(name=r['name'],N=100,p=r['p'],reads=2,old_lo1=r['lo1']); res['two'].append(b)
    print('two',r['name'],round(r['lo1'],5),'->',round(b['lo1'],5),flush=True)
for r in json.load(open('multi_N40.json')):
    ch=tuple(S[r['name']]); Z=np.load(f"Z/multi_{r['name']}_N40.npy")[r['reads']-1]
    b=bounds(40,r['p'],0,Z,eta_law_k(40,ch,r['reads'])); b.update(name=r['name'],N=40,p=r['p'],reads=r['reads'],old_lo1=r['lo1']); res['multi'].append(b)
    print('multi',r['name'],r['reads'],round(r['lo1'],5),'->',round(b['lo1'],5),flush=True)
json.dump(res,open('retau.json','w'),indent=1,default=float)
