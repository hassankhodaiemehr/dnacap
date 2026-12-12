import json,gzip,numpy as np,sys
root=sys.argv[1]; out={}
for n in ['song_0d','organick','meiser_unaged','dnaf_illu','dnaf_nano','cnr','chandak0','antk_f1','lietard_capped']:
    cnt=[]
    for st in range(5):
        d=json.load(gzip.open(f'{root}/{n}_s{st}.json.gz','rt'))
        cnt+= [len(r) for r in d['reads']]
    cnt=np.array(cnt,float); out[n]=cnt.tolist()
    print(n,len(cnt),'mean',cnt.mean().round(2),'CV',(cnt.std()/cnt.mean()).round(3),'zeros',(cnt==0).mean().round(4))
json.dump(out,open('counts.json','w'))
