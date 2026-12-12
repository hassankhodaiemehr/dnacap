import sys, json
from fit_dataset import run
name, pf = sys.argv[1], sys.argv[2]
V=[('paper_const',1,dict(positional=False,free_u=False,free_K=False,trailing=False)),
   ('const_full',1,dict(positional=False,trailing=True)),
   ('geom_const_full',0,dict(positional=False,trailing=True)),
   ('geom_pos_full',0,dict(positional=True,trailing=True))]
refs=[l.strip() for l in open(pf+'.ref.fa') if not l.startswith('>')]
pairs=[]; nall=0
for l in open(pf):
    if l.startswith('#'): continue
    t=l.rstrip('\n').split('\t'); nall+=1
    if len(t)<3 or t[2]=='1': pairs.append((int(t[0]),t[1]))
print(name,'full',len(pairs),'of',nall,flush=True)
o=run(name,refs,pairs,nfit=40000,iters=30,variants=V)
