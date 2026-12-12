import numpy as np, json
from fitids import *
VARIANTS=[('paper_const',1,dict(positional=False,free_u=False,free_K=False,trailing=False)),
          ('const_trail',1,dict(positional=False,free_u=False,free_K=False,trailing=True)),
          ('const_full',1,dict(positional=False,trailing=True)),
          ('geom_const_full',0,dict(positional=False,trailing=True)),
          ('pos_full',1,dict(positional=True,trailing=True)),
          ('geom_pos_full',0,dict(positional=True,trailing=True))]
def run(name, refs, pairs, nfit=50000, seed=0, iters=40, variants=VARIANTS):
    d=Data(refs,pairs); rng=np.random.default_rng(seed)
    m=np.zeros(d.R,bool); m[rng.choice(d.R,min(nfit,d.R),replace=False)]=True
    dfit=d.subset(m); dval=d.subset(~m) if (~m).sum()>0 else dfit
    if dval.R>nfit: 
        mm=np.zeros(dval.R,bool); mm[rng.choice(dval.R,nfit,replace=False)]=True; dval=dval.subset(mm)
    out=dict(N=d.N,R=d.R,nfit=dfit.R,nval=dval.R,models={})
    for vn,mode,kw in variants:
        P,tot,ll=fit(dfit,mode=mode,iters=iters,**kw)
        tv,llv,_=estep(dval,P,mode,accumulate=False)
        k=len(P['g'])+2*len(P['d'])+7 if kw.get('positional') else 3+1+7
        out['models'][vn]=dict(mode=mode,ll_fit=tot/dfit.R,ll_val=float(np.nansum(np.where(np.isfinite(llv),llv,0))/dval.R),
            n_inf_val=int((~np.isfinite(llv)).sum()),**summary(P),g=P['g'].tolist(),d=P['d'].tolist(),s=P['s'].tolist())
        print(name,vn,round(out['models'][vn]['ll_val'],4),{k2:round(out['models'][vn][k2],5) for k2 in ['pi','pi_trail','pd','ps']},flush=True)
    json.dump(out,open(f'fit_{name}.json','w'))
    return out
