import json, sys, numpy as np
from multiprocessing import Pool
from certify import *
S=json.load(open('settings.json')); N=150
grid={0:[0.45,0.55,0.6,0.65,0.7,0.75],3:[0.55,0.65,0.7,0.75,0.8,0.85]}
tasks=[(name,h,p) for name in S for h in (0,3) for p in grid[h]]
def run(t):
    name,h,p=t; ch=tuple(S[name])
    seed=hash((name,h,p,'pilot'))%2**32
    Z,G=sample_Z(N,p,h,ch,8000,seed); HX,_,_=entropy_bits(N,p,h)
    return dict(name=name,h=h,p=p,est=(HX-Z.mean())/N,se=Z.std(ddof=1)/np.sqrt(len(Z))/N)
if __name__=='__main__':
    with Pool(2) as P: R=P.map(run,tasks)
    json.dump(R,open('pilot.json','w'),indent=1)
    for r in R: print(r['name'],r['h'],r['p'],round(r['est'],5),round(r['se'],5))
