import json,numpy as np
from scipy.interpolate import PchipInterpolator as P
from pool import coverage_law
exec(open('validate.py').read().split('for n,cnt')[0])
for n in ['organick','meiser_unaged','cnr','dnaf_nano']:
    r=R[n]; w=np.array(C[n]); lo,up=curves(r); f=r['full_frac']
    grid=[1,1.5,2,3,4,5,6,8,10,15,20,30,50]
    ug=np.array([coverage_law(w,c,60)@up for c in grid]); U=P(np.log(grid),ug)
    errs=[float(U(np.log(c*f))-coverage_law(w,c*f,60)@up) for c in [1.5,2,3,4,5,6,8,10] if c*f>=1]
    print(n,'max |interp err| %.5f'%max(abs(e) for e in errs))
