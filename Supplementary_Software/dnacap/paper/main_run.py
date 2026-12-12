"""Fresh-sample certified intervals: settings x N x {h=0,h=3}, p fixed from pilot.json."""
import json, sys, zlib, numpy as np
from multiprocessing import Pool
from certify import *
S=json.load(open('settings.json')); P=json.load(open('pilot.json'))
best={}
for r in P:
    k=(r['name'],r['h'])
    if k not in best or r['est']>best[k]['est']: best[k]=r
NS=[100,150,200]; n=int(sys.argv[1]) if len(sys.argv)>1 else 100000
tasks=[(name,h,N) for N in NS for name in S for h in (0,3)]
def run(t):
    name,h,N=t; ch=tuple(S[name]); p=best[(name,h)]['p']
    seed=zlib.crc32(f'main-{name}-{h}-{N}'.encode())
    Z,G=sample_Z(N,p,h,ch,n,seed)
    assert (Z<=G+1e-7).all() and (Z>=-1e-7).all()
    r=interval(N,p,h,ch,Z); r.update(name=name,h=h,N=N,p=p,seed=seed)
    np.save(f'Z/{name}_h{h}_N{N}.npy',Z)
    return {k:(float(v) if isinstance(v,(np.floating,)) else v) for k,v in r.items()}
if __name__=='__main__':
    import os; os.makedirs('Z',exist_ok=True)
    with Pool(2) as Pp: R=Pp.map(run,tasks,chunksize=1)
    json.dump(R,open('main.json','w'),indent=1)
    for r in R: print(r['name'],r['h'],r['N'],r['p'],round(r['est'],5),round(r['lo'],5),round(r['hi'],5),round(r['lo1'],5))
