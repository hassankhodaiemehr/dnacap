import numpy as np
from fitids import *
from ids import channel_batch, _lib
import theory
rng=np.random.default_rng(2); N=40; ch=(0.02,0.05,0.03)
X=rng.integers(0,4,(20000,N)).astype(np.int8)
Ys,I,Dd,S=channel_batch(X,ch,rng)
refs=[''.join('ACGT'[b] for b in x) for x in X]
pairs=[(k,''.join('ACGT'[b] for b in y)) for k,y in enumerate(Ys)]
d=Data(refs,pairs)
P=init(N,g=ch[0],d=ch[1],s=ch[2],trailing=False)
m,se,z=air(d,P,1)
print('AIR true model',m,'+-',se)
import json; print(json.load(open('unif_small.json')).keys() if False else '')
