import json,numpy as np
from pool import coverage_law
R={r['name']:r for r in json.load(open('../v9/results_all.json'))}
A=json.load(open('../v9/audit.json'))['pool']; C=json.load(open('counts.json'))
def curves(r,kmax=60):
    lo=np.zeros(kmax+1);best=0;meas={}
    for d in (r['air_hard'],r['air_soft']):
        for k,v in d.items(): meas[int(k)]=max(meas.get(int(k),0),v)
    for k in range(1,kmax+1):
        if k in meas: best=max(best,meas[k])
        lo[k]=best
    ub={int(k):v for k,v in r['ub'].items()}; up=np.zeros(kmax+1)
    for k in range(1,kmax+1):
        kk=min([x for x in ub if x>=k],default=None); up[k]=ub[kk] if kk is not None else 2.0
    return lo,up
for n,cnt in C.items():
    r=R[n]; w=np.array(cnt); lo,up=curves(r); f=r['full_frac']; errs=[]
    for c in ['1','2','3','5','10']:
        cc=float(c); pl=coverage_law(w,cc*f,60)@lo; pu=coverage_law(w,cc,60)@up
        a=A[n][c]; errs.append((c,round(pl-a['lo'],4),round(pu-a['up'],4)))
    print(n,f'f={f:.3f}',errs)
