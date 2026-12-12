import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
S=json.load(open('results/summary.json'))
T={'A':'A  array','B':'B  electrochemical','C':'C  photolithographic','D':'D  array, aged 2 half-lives','Acyc5':'Taq 5 cycles','Acyc15':'Taq 15 cycles','Acyc25':'Taq 25 cycles','Acyc35':'Taq 35 cycles','Asig015':'spread 0.15','Asig06':'spread 0.6','Asig10':'spread 1.0','Aage1':'ageing 1 half-life','Aage3':'ageing 3 half-lives'}
fig,axs=plt.subplots(4,4,figsize=(7.08,7.2)); axs=axs.ravel()
for ax,(k,v) in zip(axs,S.items()):
    for rx,col,mk in [('turbo','#2a78d6','o'),(v['observed']['tbma_setting'],'#c2185b','s')]:
        P=v['curves'][rx]['points']; c=[p['cov'] for p in P]; f=[max(p['fer'],5e-3) for p in P]
        lo=[max(p['fer'],5e-3)-max(p['ci'][0],5e-3) for p in P]; hi=[max(p['ci'][1],5e-3)-max(p['fer'],5e-3) for p in P]
        ax.errorbar(c,f,yerr=[lo,hi],color=col,lw=0.8,ms=0,capsize=1)
        for ci,fi,p in zip(c,f,P): ax.plot(ci,fi,mk,ms=3,mfc=('white' if p['fails']==0 else col),mec=col,mew=0.7)
    pr=v['predictions']; ax.axvline(pr['c_UB'],color='#444',lw=0.8); ax.axvline(pr['c_LB'],color='#444',lw=0.8,ls=':')
    ax.axhline(0.1,color='#999',lw=0.6,ls='--'); ax.set_yscale('log'); ax.set_ylim(4e-3,1.4)
    ax.set_title(T[k],fontsize=7,loc='left'); ax.tick_params(labelsize=6)
for ax in axs[len(S):]: ax.axis('off')
axs[13].plot([],[],'o-',color='#2a78d6',label='this work'); axs[13].plot([],[],'s-',color='#c2185b',label='Trellis BMA')
axs[13].plot([],[],color='#444',label='$c_{\\rm UB}$'); axs[13].plot([],[],color='#444',ls=':',label='$c_{\\rm LB}$'); axs[13].legend(fontsize=7,loc='center',frameon=False)
fig.supxlabel('index-assigned reads per strand',fontsize=8); fig.supylabel('file error rate',fontsize=8)
fig.tight_layout(); fig.savefig(sys.argv[1]+'/fig_twin_all.pdf'); fig.savefig(sys.argv[1]+'/fig_twin_all.png',dpi=150)
