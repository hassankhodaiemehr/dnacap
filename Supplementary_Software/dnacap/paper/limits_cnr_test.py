import json, numpy as np, time
from theory_gen import *
F=json.load(open('fit_cnr.json'))
for name in ['paper_const','geom_pos_full']:
    P,mode=model_from_fit(F['models'][name]); t=time.time()
    G=thmG(P,mode); S=sandwich(P,mode,ks=[1,2,3,5,10,20,30])
    print(name,mode,'thmG',round(G['lb'],4),'Delta',round(S['Delta'],4),'rho',round(S['rho'],4),[(o['k'],round(o['lb'],3),round(o['lb_mono'],3),round(o['ub'],3)) for o in S['rows']],round(time.time()-t,1))
