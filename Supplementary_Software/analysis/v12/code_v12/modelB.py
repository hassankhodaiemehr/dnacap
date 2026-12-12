import json,numpy as np
from scipy.stats import poisson, nbinom
from scipy.interpolate import PchipInterpolator as P
from pool import coverage_law
exec(open('validate.py').read().split('for n,cnt')[0])
A=json.load(open('../v9/audit.json'))['pool']
def latent_law(cnt,c,kmax=200):
    cnt=np.asarray(cnt,float); m=cnt.mean(); v=cnt.var()
    cv2=max((v-m)/m**2,1e-4)              # latent CV^2 after removing Poisson noise
    shape=1/cv2
    p_nb0=nbinom.pmf(0,shape,shape/(shape+m)); z=(cnt==0).mean()
    drop=max(0.0,(z-p_nb0)/(1-p_nb0))     # excess zeros = structural dropouts
    # renormalise so that the mean of non-dropped strands keeps overall mean 1
    k=np.arange(kmax+1); mu=c/(1-drop)
    pi=(1-drop)*nbinom.pmf(k,shape,shape/(shape+mu)); pi[0]+=drop
    return pi, dict(cv_obs=float(np.sqrt(v)/m),cv_lat=float(np.sqrt(cv2)),drop=float(drop))
def gridval(n,c,key):
    d=A[n]; cs=np.array(sorted(map(float,d))); kk=lambda x:(str(int(x)) if x==int(x) else str(x))
    y=np.array([d[kk(x)][key] for x in cs])
    if c>cs[-1]: return float(y[-1])
    return float(P(np.log(cs),y)(np.log(c)))
out={}
for n in C:
    r=R[n]; w=np.array(C[n]); lo,up=curves(r,200); f=r['full_frac']; rows={}
    for c in [1,1.5,2,3,4,4.5,5,6,7.9,8,10,10.5,15,20,30,32.9,50,51]:
        piA_lo=coverage_law(w,c*f,200); piA_up=coverage_law(w,c,200)
        piB_lo,info=latent_law(w,c*f); piB_up,_=latent_law(w,c)
        rows[c]=dict(dlo=float(piB_lo@lo-piA_lo@lo), dup=float(piB_up@up-piA_up@up), dpi0=float(piB_up[0]-piA_up[0]))
    out[n]=dict(info=info,rows=rows)
    print(n,info,{c:(round(v['dlo'],3),round(v['dup'],3)) for c,v in rows.items() if c in (2,3,5,10)})
json.dump(out,open('modelB.json','w'),indent=1)
