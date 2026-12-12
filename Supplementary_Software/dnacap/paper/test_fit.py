import numpy as np, time
from fitids import *
from ids import channel_batch
rng=np.random.default_rng(1); N=60
X=rng.integers(0,4,(20000,N)).astype(np.int8)
Ys,I,Dd,S=channel_batch(X,(0.02,0.05,0.03),rng)
refs=[''.join('ACGT'[b] for b in x) for x in X]
pairs=[(k,''.join('ACGT'[b] for b in y)) for k,y in enumerate(Ys)]
d=Data(refs,pairs); t=time.time()
P,tot,ll=fit(d,mode=1,positional=False,trailing=False,iters=40)
print(time.time()-t, summary(P), tot/d.R)
print('true counts', I.mean()/N, Dd.mean()/N, S.mean()/N)
