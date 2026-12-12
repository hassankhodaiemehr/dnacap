import json, numpy as np, matplotlib, sys
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=json.load(open('headroom.json')); B=json.load(open('../pool/modelB.json'))
OUT=sys.argv[1]
plt.rcParams.update({'font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':7,'legend.fontsize':6.3,
 'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.grid':True,'grid.color':'#e4e3df','grid.linewidth':0.5,'xtick.direction':'in'})
DS=[('dnaf_illu','DNAformer Illumina','array, Illumina'),('song_0d','Song 0 d','array, Illumina'),('dnaf_nano','DNAformer nanopore','array, nanopore'),
    ('cnr','Microsoft CNR','array, nanopore'),('chandak0','Chandak exp. 0','array, nanopore'),('song_28d','Song 28 d at 70 C','aged, Illumina'),
    ('lietard_capped','Lietard capped','photolith., Illumina'),('antk_f1','Antkowiak File 1','photolith., Illumina')]
COMP=[('sampling','unread strands (Poisson)','#c9c7bf',None),('bias','excess unread (uneven coverage)','#eda100',None),('errors','genie error loss (lower bound)','#2a78d6',None),
      ('truncation','full-read gap (rejected/truncated reads)','#8a4fbf',None),('sync','genie-to-AIR residual','#eb6834','////'),('index','index (estimate)','#6f6e69','....')]
fig,axs=plt.subplots(1,2,figsize=(7.08,3.4),sharey=True)
for ax,c in zip(axs,('3','10')):
    for i,(n,lab,tech) in enumerate(DS):
        d=H[f'{n}|{c}']; x=0
        ax.barh(i,d['net'],left=0,color='#1baf7a',height=0.62,label='net density' if i==0 else None); x=d['net']
        for k,l,col,h in COMP:
            v=d[k] or 0.0
            ax.barh(i,v,left=x,color=col,height=0.62,hatch=h,edgecolor='white' if h else None,lw=0,label=l if i==0 else None); x+=v
        ax.text(d['net']/2,i,f"{d['net']:.2f}",ha='center',va='center',fontsize=6,color='white',weight='bold')
        # model-B range for coverage bias (lower bias when sampling noise of counts is removed)
        if n in B:
            rows=B[n]['rows']; dp=rows['3' if c=='3' else '10']['dpi0']
            bB=max(0.0,d['bias']+2*dp); 
            ax.plot([d['net']+d['sampling']+bB]*2,[i-0.36,i+0.36],color='k',lw=0.8)
    ax.set_xlim(0,2); ax.set_title(('a' if c=='3' else 'b')+f'   mean coverage {c} reads per strand',loc='left',weight='bold')
    ax.set_xlabel('bits per payload nucleotide (ordered clusters, 10$^6$ strands)')
axs[0].set_yticks(range(len(DS))); axs[0].set_yticklabels([f'{l}\n({t})' for _,l,t in DS],fontsize=6.3); axs[0].invert_yaxis()
h,l=axs[0].get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=4,bbox_to_anchor=(0.5,1.10),frameon=False,fontsize=6.3,handlelength=1.2)
fig.tight_layout(rect=(0,0,1,0.93)); fig.savefig(OUT+'.pdf',bbox_inches='tight'); fig.savefig(OUT+'.png',dpi=300,bbox_inches='tight')
