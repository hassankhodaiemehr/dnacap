from fit_dataset import run
base='./data/ms/'
C=[l.strip() for l in open(base+'Centers.txt')]
cl=[];cur=[]
for l in open(base+'Clusters.txt'):
    l=l.strip()
    if l.startswith('='): cl.append(cur);cur=[]
    elif l: cur.append(l)
cl.append(cur); cl=cl[1:]
pairs=[(i,r) for i,c in enumerate(cl) for r in c]
run('cnr',C,pairs)
