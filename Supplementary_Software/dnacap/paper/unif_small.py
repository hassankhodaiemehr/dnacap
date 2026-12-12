import json, numpy as np, ba_small, itertools
from ids import _lib,p8,_cd,LN2
S=json.load(open('settings.json')); out={}
for N in [2,3,4]:
    reps={}
    for x in itertools.product(range(4),repeat=N): reps.setdefault(ba_small.canon(x),[]).append(x)
    R=list(reps); sizes=np.array([len(reps[r]) for r in R],float); L=(4**(2*N+1)-1)//3
    idx=ba_small.outputs_perm_index(N)
    for name,ch in S.items():
        Wr=np.empty((len(R),L))
        for k,r in enumerate(R): ba_small._lib.row_W(N,p8(np.array(r)),*ch,Wr[k].ctypes.data_as(_cd))
        H=np.array([-(w[w>0]*np.log(w[w>0])).sum() for w in Wr]); w=sizes/sizes.sum()
        qt=w@Wr; q=sum(qt[i] for i in idx)/len(idx); s=-(Wr@np.log(np.where(q>0,q,1)))-H
        out.setdefault(name,{})[N]=float((w*s).sum()/LN2/N)
        print(N,name,out[name][N],flush=True)
json.dump(out,open('unif_small.json','w'),indent=1)
