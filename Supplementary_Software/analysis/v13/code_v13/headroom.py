import json, numpy as np, math, sys
from scipy.interpolate import PchipInterpolator as P
R={r['name']:r for r in json.load(open('../v9/results_all.json'))}
A=json.load(open('../v9/audit.json'))['pool']
def grid(n,key):
    d=A[n]; cs=np.array(sorted(map(float,d))); kk=lambda x:(str(int(x)) if x==int(x) else str(x))
    return cs,np.array([d[kk(x)][key] for x in cs])
def at(n,key,c):
    cs,y=grid(n,key); return float(P(np.log(cs),y)(np.log(c)))
M=1e6
SHOW=['dnaf_illu','song_0d','song_28d','dnaf_nano','cnr','chandak0','lietard_capped','antk_f1','organick','meiser_unaged']
out={}
for c in (3.0,10.0):
    for n in SHOW:
        r=R[n]; f=r['full_frac']; N=r['N']
        s1=2*(1-math.exp(-c)); s2=2*(1-at(n,'pi0_up',c)); s3=at(n,'up',c); s4=at(n,'up',c*f) if c*f>=1 else None
        s5=at(n,'lo',c); idx=(1-at(n,'pi0',c))*math.log2(M)/N; s6=s5-idx
        d=dict(N=N,f=f,S1=s1,S2=s2,S3=s3,S4=s4,S5=s5,S6=s6,
               sampling=2-s1, bias=s1-s2, errors=s2-s3, truncation=(s3-s4) if s4 else None,
               sync=(s4-s5) if s4 else None, index=idx, net=s6)
        out[f'{n}|{c:g}']=d
        print(f"c={c:g} {n:15s} net {s6:.3f} | sampling {2-s1:.3f} bias {s1-s2:.3f} errors {s2-s3:.3f} trunc {d['truncation'] if s4 is None else round(s3-s4,3)} sync {None if s4 is None else round(s4-s5,3)} index {idx:.3f}")
json.dump(out,open('headroom.json','w'),indent=1)
