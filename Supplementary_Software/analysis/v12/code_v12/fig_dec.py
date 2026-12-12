import json,sys,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=json.load(open(sys.argv[1])); OUT=sys.argv[2]
plt.rcParams.update({'font.size':7,'axes.titlesize':7.5,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6,
 'axes.grid':True,'grid.color':'#e4e3df','grid.linewidth':0.5,'xtick.direction':'in','ytick.direction':'in','pdf.fonttype':42,'font.family':'DejaVu Sans'})
DS=[('song_0d','Song 0 d',1.80),('dnaf_illu','DNAformer Illumina',1.80),('organick','Organick id20',1.70),('meiser_unaged','Meiser unaged',1.70),
    ('dnaf_nano','DNAformer nanopore',1.44),('cnr','Microsoft CNR',1.44),('chandak0','Chandak exp. 0',0.96),('antk_f1','Antkowiak File 1',1.12),('lietard_capped','Lietard capped',1.12)]
ME={'turbo':('this work','#0b0b0b','o','-'),'tbma':('Trellis BMA','#2a78d6','s','-'),'tbma_pil':('Trellis BMA','#2a78d6','s','-'),
    'abpoa':('abPOA','#eb6834','^','--'),'abpoa_pil':('abPOA','#eb6834','^','--'),'iterative':('Iterative reconstr.','#1baf7a','v',':'),
    'dnaformer':('DNAformer','#8a4fbf','D','-.')}
fig,axs=plt.subplots(3,3,figsize=(7.08,6.0))
for ax,(n,lab,dens) in zip(axs.ravel(),DS):
    for m in ['turbo','tbma','tbma_pil','abpoa','abpoa_pil','iterative','dnaformer']:
        k=f'{n}|{m}'
        if k not in S: continue
        P=S[k]['points']; c=np.array([p['cov'] for p in P]); f=np.array([p['fer'] for p in P]); lo=np.array([p['lo'] for p in P]); hi=np.array([p['hi'] for p in P])
        l,col,mk,ls=ME[m]
        ax.errorbar(c,f,yerr=[f-lo,hi-f],color=col,marker=mk,ms=3,lw=1.0,ls=ls,capsize=1.5,elinewidth=0.6,mfc='white' if m!='turbo' else col,label=l)
    ax.axhline(0.1,color='#9a9993',lw=0.7,ls=(0,(4,2)))
    ax.set_title(f'{lab}  ({dens:.2f} bits/nt)',loc='left'); ax.set_ylim(-0.03,1.03)
for ax in axs[-1]: ax.set_xlabel('mean coverage (reads per strand)')
for ax in axs[:,0]: ax.set_ylabel('file error rate')
H={}
for ax in axs.ravel():
    for h,l in zip(*ax.get_legend_handles_labels()): H.setdefault(l,h)
fig.legend(list(H.values()),list(H.keys()),loc='upper center',ncol=6,bbox_to_anchor=(0.5,1.025),frameon=False,fontsize=7)
fig.tight_layout(rect=(0,0,1,0.975)); fig.savefig(OUT+'.pdf',bbox_inches='tight'); fig.savefig(OUT+'.png',dpi=300,bbox_inches='tight')
