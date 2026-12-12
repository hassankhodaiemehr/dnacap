"""Closed-form bounds for the quaternary IDS strand channel (insertion before each base).
Thm A (lower):  C_N/N >= I_unif/N >= 2(1+pi-pd) - hE + (H(L) + rho_N)/N
Thm B (upper, k reads, alignment genie): C_N^(k)/N <= sum_m Bin(m;k,1-pd) c_m, c_m = I of m QSC looks (uniform)
Thm C (uniqueness): a^N (1+|lam|^N) > P(L=N), a=(1-pi)(1-pd), lam = 1-4s'/3, s'=ps/(1-pd)."""
import json, itertools, numpy as np
from math import log2, lgamma, exp, log, comb
S=json.load(open('settings.json'))
def H(*p): return -sum(x*log2(x) for x in p if x>0)
def hE(pi,pd,ps): pc=1-pd-ps; return H(pi,1-pi)+2*pi+H(pd,ps,pc)+ps*log2(3)
def binpmf(n,p): return np.array([exp(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)+(k*log(p) if k else 0)+((n-k)*log(1-p) if n-k else 0)) for k in range(n+1)])
def len_law(N,pi,pd):
    a=binpmf(N,pi); b=binpmf(N,pd); out=np.zeros(2*N+1)
    for i in range(N+1): out[N+i-np.arange(N+1)]+=a[i]*b
    return out
def HL(N,pi,pd): L=len_law(N,pi,pd); L=L[L>0]; return float(-(L*np.log2(L)).sum())
def run_terms(r,pi,pd,ps):
    """expected entropy of hidden locations for one run of length r>=2 (Theorem 1):
    one deletion with the other positions kept and no insertion in the r-1 interior slots (r locations), or
    all positions kept and exactly one insertion, of the run's base, in the r slots preceding the run's positions (r locations)"""
    pc=1-pd-ps
    return (r*pd*pc**(r-1)*(1-pi)**(r-1) + r*(pi/4)*(1-pi)**(r-1)*pc**r)*log2(r)
def nruns(N,r): return (0.25**(N-1)) if r==N else 0.25**(r-1)*(2*0.75+(N-r-1)*9/16)
def rho(N,pi,pd,ps): return sum(nruns(N,r)*run_terms(r,pi,pd,ps) for r in range(2,N+1))
def rho_inf(pi,pd,ps): return sum((9/16)*0.25**(r-1)*run_terms(r,pi,pd,ps) for r in range(2,300))
def thmA(N,ch,with_rho=True):
    pi,pd,ps=ch; return 2*(1+pi-pd)-hE(pi,pd,ps)+(HL(N,pi,pd)+(rho(N,pi,pd,ps) if with_rho else 0))/N
def c_m(m,s):
    # I(X;Z^m) for uniform X on 4 letters, m independent q-ary symmetric looks with crossover s
    if m==0: return 0.0
    Hc=0.0
    for n0 in range(m+1):
        for n1 in range(m-n0+1):
            for n2 in range(m-n0-n1+1):
                n3=m-n0-n1-n2; n=(n0,n1,n2,n3)
                # probability of this count vector given X=0 (multinomial over which letter each look shows)
                lp=lgamma(m+1)-sum(lgamma(k+1) for k in n)+n0*log(1-s)+(m-n0)*log(s/3) if s>0 else (0 if n0==m else -np.inf)
                if lp==-np.inf: continue
                pr=exp(lp)
                lik=np.array([nk*log(1-s)+(m-nk)*log(s/3) for nk in n]); post=np.exp(lik-lik.max()); post/=post.sum()
                Hc+=pr*float(-(post[post>0]*np.log2(post[post>0])).sum())
    return 2-Hc
def thmB(k,ch,cache={}):
    pi,pd,ps=ch; s=ps/(1-pd); bm=binpmf(k,1-pd)
    return float(sum(bm[m]*c_m(m,s) for m in range(k+1)))
def uniq_ok(N,ch):
    pi,pd,ps=ch; a=(1-pi)*(1-pd); s=ps/(1-pd); lam=abs(1-4*s/3)
    PL=len_law(N,pi,pd)[N]
    return a**N*(1+lam**N) > PL
if __name__=='__main__':
    res={}
    for nm,ch in S.items():
        Nstar=max(N for N in range(1,3001) if uniq_ok(N,ch)) if uniq_ok(1,ch) else 0
        allok=all(uniq_ok(N,ch) for N in range(1,Nstar+1))
        r=dict(A={N:thmA(N,ch) for N in (5,40,100,150,200)}, A_norho={N:thmA(N,ch,False) for N in (100,150,200)},
               A_inf=2*(1+ch[0]-ch[1])-hE(*ch)+rho_inf(*ch), B={k:thmB(k,ch) for k in (1,2,3,4,6,10)}, Nstar=Nstar, contiguous=allok)
        res[nm]=r
        print(nm,'A',{k:round(v,4) for k,v in r['A'].items()},'A_inf',round(r['A_inf'],4),'B',{k:round(v,4) for k,v in r['B'].items()},'N*',Nstar,allok)
    json.dump(res,open('theory.json','w'),indent=1)
