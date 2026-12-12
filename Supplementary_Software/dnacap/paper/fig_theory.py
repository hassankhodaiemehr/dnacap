import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from theory import thmB, S, HL, hE, log2
plt.rcParams.update({'font.size':8,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.6})
T=json.load(open('theory2.json')); R=json.load(open('retau.json'))
M={(r['name'],r['h'],r['N']):r for r in R['main']}; MR={(r['name'],r['reads']):r for r in R['multi']}
B={N:json.load(open(f'ba_N{N}.json')) for N in (2,3,4,5)}
names=['Agilent','Twist','CustomArray','Nanopore','LightDirected']; lab={'LightDirected':'Light-directed','Nanopore':'Nanopore-like'}
cols=['#1b9e77','#d95f02','#7570b3','#e7298a','#66a61e']
from theory import thmA as A
fig,ax=plt.subplots(1,2,figsize=(7.0,2.7))
Ns=np.unique(np.round(np.logspace(np.log10(2),np.log10(200),30)).astype(int))
for nm,c in zip(names,cols):
    ch=tuple(S[nm])
    ax[0].plot(Ns,[A(N,ch) for N in Ns],'-',color=c,lw=1)
    ax[0].plot([2,3,4,5],[B[N][nm]['IperN'] for N in (2,3,4,5)],'o',color=c,ms=3)
    ax[0].plot([100,150,200],[M[(nm,0,N)]['lo1'] for N in (100,150,200)],'s',color=c,ms=3.2,mfc='none')
    ax[0].axhline(T[nm]['B'][1],color=c,ls=':',lw=0.8)
    ks=np.arange(1,7); ax[1].plot(ks,[thmB(int(k),ch) for k in ks],':',color=c,lw=1)
    ax[1].plot([1,2,3],[MR[(nm,k)]['lo1'] for k in (1,2,3)],'s-',color=c,ms=3,lw=1,label=lab.get(nm,nm))
ax[0].set_xscale('log'); ax[0].set_xticks([2,5,10,20,50,100,200]); ax[0].set_xticklabels(['2','5','10','20','50','100','200'])
ax[0].set_xlabel('strand length $N$'); ax[0].set_ylabel('bits per nucleotide'); ax[0].grid(alpha=.3,lw=.4)
ax[0].set_title('(a) one read: Thm. 1 (lines), Thm. 2 (dotted),\nexact $C_N/N$ (dots), certified simulation (squares)',fontsize=7.5)
ax[1].set_xlabel('number of reads $k$'); ax[1].grid(alpha=.3,lw=.4); ax[1].set_ylim(1.0,2.02)
ax[1].set_title('(b) Thm. 2 upper bound (dotted) and certified\nlower bound at $N=40$ (squares)',fontsize=7.5)
ax[1].legend(fontsize=6.5,frameon=False,loc='lower right',bbox_to_anchor=(1.0,0.02))
fig.tight_layout(); fig.savefig('../dnapaper/figures/fig_theory.pdf'); fig.savefig('../dnapaper/figures/fig_theory.png',dpi=150)
