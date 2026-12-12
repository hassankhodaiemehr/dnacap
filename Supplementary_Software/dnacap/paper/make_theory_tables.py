"""Writes theory2.json and rows3.json (all closed-form numbers used in the paper)."""
import json, numpy as np
from math import exp, lgamma, log, floor, ceil
from theory import S, thmA, thmB, hE, HL, rho, rho_inf, uniq_ok, H, log2
R=json.load(open('retau.json')); M={(r['name'],r['h'],r['N']):r for r in R['main']}; MR={(r['name'],r['reads']):r for r in R['multi']}; TW={r['name']:r for r in R['two']}
B5=json.load(open('ba_N5.json'))
fl=lambda x,k=4:floor(x*10**k)/10**k; ce=lambda x,k=4:ceil(x*10**k)/10**k
def pois(a,k): return exp(-a+k*log(a)-lgamma(k+1))
out={}
for nm,ch in S.items():
    pi,pd,ps=ch
    out[nm]=dict(A={N:thmA(N,ch) for N in (5,40,100,150,200)}, Ainf=2*(1+pi-pd)-hE(*ch)+rho_inf(*ch),
                 B=[0]+[thmB(k,ch) for k in range(1,41)], Nstar=max(N for N in range(1,3001) if uniq_ok(N,ch)),
                 hE=hE(*ch), HLN={N:HL(N,pi,pd)/N for N in (100,150,200)})
json.dump(out,open('theory2.json','w'),indent=1)
lab2={'Twist':'Twist','CustomArray':'CustomArray','Agilent':'Agilent','LightDirected':'Light-dir.$^*$','Nanopore':'Nanopore'}
t1=[];t2=[];t3=[]
for nm in ['Twist','CustomArray','Agilent','LightDirected','Nanopore']:
    T=out[nm]; A=T['A']
    t1.append(f"{lab2[nm]} & {T['hE']:.4f} & "+" & ".join(f"{fl(A[N]):.4f} & [{fl(M[(nm,0,N)]['lo']):.4f}, {ce(M[(nm,0,N)]['hi']):.4f}]" for N in (100,200))+f" & {fl(T['Ainf']):.4f} & {ce(T['B'][1]):.4f} & {ce(B5[nm]['UperN']):.4f} & {T['Nstar']} \\\\")
    t2.append(f"{lab2[nm]} & {fl(max(MR[(nm,1)]['lo1'],A[40])):.4f} & "+" & ".join(f"{fl(MR[(nm,k)]['lo1']):.4f}" for k in (2,3))+" & "+" & ".join(f"{ce(T['B'][k]):.4f}" for k in (1,2,3))+f" & {fl(TW[nm]['lo1']):.4f} \\\\")
    row=[]
    for a in (1,3,5):
        up=sum(pois(a,k)*T['B'][k] for k in range(1,41))+sum(pois(a,k)*2 for k in range(41,120)); lo=(1-exp(-a))*A[150]
        row.append(f"{fl(lo,3):.3f}--{ce(up,3):.3f}")
    t3.append(f"{lab2[nm]} & "+" & ".join(row)+" \\\\")
json.dump(dict(t1=t1,t2=t2,t3=t3),open('rows3.json','w'))
print('\n'.join(t1+t2+t3))
for nm in out: print(nm,'A100',round(out[nm]['A'][100],5),'est',round(M[(nm,0,100)]['est'],5),'hi',round(M[(nm,0,100)]['hi'],5),'gap hi-A',round(M[(nm,0,100)]['hi']-out[nm]['A'][100],4),'HL/N',{k:round(v,4) for k,v in out[nm]['HLN'].items()})
