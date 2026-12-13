"""Stress tests for the relation between mass and recorded tumours."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[name]='1'
import json,sys
import numpy as np
from inputs import Data,HERE,fetch
from prune import Tree
from fit import fit,profile

def robust(d,obj,start):
    seeds=[np.r_[start[:-2],-.1,-.45],np.r_[start[:-2],-3.,-.1]]
    rows=[fit(d,obj,x) for x in seeds]
    return min(rows,key=lambda x:x['nll'])

def one(folder,key,scenario):
    r=json.loads((HERE/(key+'.json')).read_text())
    k=key.split('_')[0]
    terms=r['terms']
    d=Data(folder,k,terms)
    drop=[]
    if scenario.startswith('omit '):
        order=scenario[5:]
        drop=[s for s,o in zip(d.names,d.orders) if o==order]
    if scenario=='placental':
        drop=[s for s,o in zip(d.names,d.orders) if o in ['Diprotodontia','Didelphimorphia']]
    if scenario=='same87':
        drop=set(d.names)-set(Data(folder,k,['gestation']).names)
    if scenario=='same85':
        drop=set(d.names)-set(Data(folder,k,['gestation','longevity']).names)
    if scenario=='n50':
        drop=[s for s,n in zip(d.names,d.n) if n<50]
    d=Data(folder,k,terms,drop)
    if scenario=='within':
        # Include order means as a separate regressor. X[:,1] is within-order.
        between=np.array([d.mass[d.orders==o].mean() for o in d.orders])
        d.X[:,1]=d.mass-between
        d.X=np.column_stack([d.X,between-between.mean()])
    obj=Tree(d,144,10)
    if scenario=='trim':
        # Remove the common stem. This changes the random effect shared by all mammals.
        stem=obj.children[-1]
        assert len(stem)==1
        i=stem[0]
        share=obj.var[i]
        obj.var[i]=0
        obj.var/=1-share
        d.C=(d.C-share)/(1-share)
    start=np.array(r['theta'])
    if scenario=='within':start=np.r_[start[:-2],0,start[-2:]]
    if scenario.startswith('omit '):
        z=robust(d,obj,start)
    else:
        z=profile(d,obj,np.r_[start[:-2],-.1,-.45],starts=[np.r_[start[:-2],-3.,-.1]])
    return dict(key=key,scenario=scenario,n=len(d.y),slope=z['slope'],interval=z.get('interval'),
                theta=z['theta'],sd=z['sd'],nll=z['nll'])

if __name__=='__main__':
    fetch(sys.argv[1])
    out=HERE/'sensitivity.json'
    rows=[]
    for key in ['malignancy','neoplasia','fraction','malignancy_gestation','malignancy_path','neoplasia_gestation']:
        d=Data(sys.argv[1],key.split('_')[0])
        tests=['omit '+o for o in sorted(set(d.orders)) if sum(d.orders==o)>=4]
        tests+=['trim','placental','within']
        if key in ('malignancy','neoplasia'):tests+=['same87','same85','n50']
        if key=='malignancy_gestation':tests+=['same85','n50']
        for test in tests:
            z=one(sys.argv[1],key,test)
            print(key,test,z['n'],round(z['slope'],4),z['interval'],flush=True)
            rows.append(z)
            out.write_text(json.dumps(rows,indent=2))
