import json,numpy as np
from scipy.stats import norm, binom
from pool import coverage_law
exec(open('validate.py').read().split('for n,cnt')[0])
def lo_conf(r,z,kmax=60):
    meas={}
    for d,s in ((r['air_hard'],r['air_hard_se']),(r['air_soft'],r['air_soft_se'])):
        for k,v in d.items(): meas[int(k)]=max(meas.get(int(k),-9),v-z*s[k])
    lo=np.zeros(kmax+1);best=0
    for k in range(1,kmax+1):
        if k in meas: best=max(best,meas[k])
        lo[k]=best
    return lo
res={}
for n in ['song_0d','organick','meiser_unaged','dnaf_illu','dnaf_nano','cnr','chandak0','antk_f1','lietard_capped']:
    r=R[n]; w=np.array(C[n]); lo,up=curves(r); f=r['full_frac']
    m=len(r['air_hard'])+len(r['air_soft']); z=norm.ppf(1-0.05/m)
    lc=lo_conf(r,z); row={'m':m,'z':round(z,2)}
    for c in [2,3,5]:
        pi=coverage_law(w,c*f,60); dC=float(pi@lc-pi@lo)
        # binomial thinning of the observed counts (replay law), usable fraction applied as extra thinning
        p=c*f/w.mean()
        if p<=1:
            k=np.arange(61); pib=np.mean([binom.pmf(k,int(nj),p) for nj in w],axis=0)
            dB=float(pib@lo-pi@lo); dBu=float(pib@up-pi@up)
        else: dB=dBu=None
        row[c]=dict(conf=round(dC,4),binom_lo=None if dB is None else round(dB,4),binom_up=None if dBu is None else round(dBu,4))
    res[n]=row; print(n,row)
json.dump(res,open('sens.json','w'),indent=1)
