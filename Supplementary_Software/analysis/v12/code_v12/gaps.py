import json,numpy as np
from scipy.interpolate import PchipInterpolator as P
R={r['name']:r for r in json.load(open('../v9/results_all.json'))}
A=json.load(open('../v9/audit.json'))['pool']
out={}
for n in ['song_0d','dnaf_illu','organick','meiser_unaged','dnaf_nano','cnr','chandak0','antk_f1','lietard_capped']:
    d=A[n]; cs=np.array(sorted(map(float,d))); key=lambda c: (str(int(c)) if c==int(c) else str(c))
    lo=np.array([d[key(c)]['lo'] for c in cs]); up=np.array([d[key(c)]['up'] for c in cs])
    U=P(np.log(cs),up); f=R[n]['full_frac']; rows=[]
    for c in [1.5,2,3,4,5,6,8,10]:
        i=list(cs).index(c); ucf=float(U(np.log(c*f))) if c*f>=1 else None
        rows.append(dict(c=c,lo=lo[i],up=up[i],up_cf=ucf,model_gap=None if ucf is None else ucf-lo[i],trunc=None if ucf is None else up[i]-ucf,total=up[i]-lo[i]))
    out[n]=dict(f=f,rows=rows)
    print(n,'f=%.3f'%f,' '.join(f"c{r['c']:g}: tot {r['total']:.3f} model {r['model_gap'] if r['model_gap'] is None else round(r['model_gap'],3)}" for r in rows))
json.dump(out,open('gaps.json','w'),indent=1)
