import json,numpy as np
from scipy.interpolate import PchipInterpolator as P
A=json.load(open('../v9/audit.json'))['pool']; B=json.load(open('modelB.json')); TC=json.load(open('trunc_corr.json'))
def tc(n,c,key):
    if n not in TC: return 0.0
    cs=[1,10,15,20,30,50]; v=[TC[n][str(x)][key] for x in cs]
    return float(np.interp(min(c,50),cs,v))
lit=json.load(open('../v9/lit.json'))
def gv(n,c,key):
    d=A[n]; cs=np.array(sorted(map(float,d))); kk=lambda x:(str(int(x)) if x==int(x) else str(x))
    y=np.array([d[kk(x)][key] for x in cs])
    if c>cs[-1]:
        return 2.0 if key=='up' else (0.0 if key.startswith('pi0') else float(y[-1]))
    return float(P(np.log(cs),y)(np.log(c)))
def dB(n,c,key):
    rows=B[n]['rows']; cs=sorted(map(float,rows)); c2=min(cs,key=lambda x:abs(x-c))
    if abs(c2-c)>0.6 and c<50: raise SystemExit(f'no B row for {n} {c}')
    if c>51: return 0.0
    return rows[str(c2) if str(c2) in rows else (str(int(c2)) if c2==int(c2) else str(c2))][key]
UPX={'array':['song_0d','dnaf_illu','organick','meiser_unaged']}; LOX={'array':['song_0d','dnaf_illu']}
res=[]
for L in lit:
    pr=L['proxy']; ups=UPX.get(pr,[pr]); los=LOX.get(pr,[pr]); c=L['cov']; idx=np.log2(L['M'])/L['N']
    U=[]; Lo=[]
    for n in ups:
        for mB in (0,1):
            u=gv(n,c,'up')+(tc(n,c,'up') if c<=50 else 0)+(dB(n,c,'dup') if mB else 0); p0=gv(n,c,'pi0_up')+(dB(n,c,'dpi0') if mB else 0)
            U.append(min(u,2.0)-(1-p0)*idx)
    for n in los:
        for mB in (0,1):
            l=gv(n,c,'lo')+(tc(n,c,'lo') if c<=50 else 0)+(dB(n,c,'dlo') if mB else 0); p0=gv(n,c,'pi0')
            Lo.append(l-(1-p0)*idx)
    e=dict(work=L['work'],R=L['R'],cov=c,M=L['M'],N=L['N'],proxies_up=ups,proxies_lo=los,lo_min=min(Lo),lo_max=max(Lo),up_min=min(U),up_max=max(U),eff_lo=L['R']/max(U),eff_hi=L['R']/min(U))
    res.append(e); print(f"{L['work']:30s} R={L['R']:.3f} c={c:6.1f} lo {min(Lo):.3f}-{max(Lo):.3f} up {min(U):.3f}-{max(U):.3f} eff {100*e['eff_lo']:.0f}-{100*e['eff_hi']:.0f}%")
json.dump(res,open('audit12.json','w'),indent=1)
