import itertools, numpy as np, ctypes
from math import exp
from ids import *
from ids import _lib, _c8
_lib.log_q3.restype=ctypes.c_double; _lib.log_q3.argtypes=[ctypes.c_int,ctypes.c_int,_c8,ctypes.c_int,_c8,ctypes.c_int,_c8,ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_double]
def logq3(N,y1,y2,y3,p,ch):
    z=np.zeros(1,np.int8); f=lambda y:p8(y if len(y) else z)
    return _lib.log_q3(N,len(y1),f(y1),len(y2),f(y2),len(y3),f(y3),p,*ch)
rng=np.random.default_rng(5); ch=(0.07,0.11,0.13)
for N,p in [(3,0.6),(4,0.75)]:
    X=list(itertools.product(range(4),repeat=N)); px=np.array([exp(source_logp(np.array(x),p,0)) for x in X])
    for _ in range(25):
        ys=[np.array(rng.integers(0,4,rng.integers(0,2*N+1)),np.int8) for _ in range(3)]
        q=sum(px[k]*exp(sum(logW(np.array(X[k],np.int8),y,ch) for y in ys)) for k in range(len(X)))
        q3=exp(logq3(N,*ys,p,ch)); assert abs(q-q3)<=1e-11*q+1e-300,(q,q3)
print('q3 ok')
import time; ys=[np.array(rng.integers(0,4,40),np.int8) for _ in range(3)]
t=time.time(); [logq3(40,*ys,0.75,(0.033,0.033,0.034)) for _ in range(5)]; print('N=40 per call',(time.time()-t)/5)
