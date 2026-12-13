"""Plug-in parametric null bootstrap. Preserve species, tree, trial counts and predictors."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[name]='1'
import json,sys,time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import beta
from inputs import Data,HERE,fetch
from prune import Tree
from fit import fit

KEYS=['mortality','malignancy','neoplasia','malignancy_gestation','malignancy_path','fraction']

@lru_cache(None)
def setup(folder,key):
    r=json.loads((HERE/(key+'.json')).read_text())
    d=Data(folder,key.split('_')[0],r['terms'])
    obj=Tree(d,128,10)
    null=fit(d,obj,r['theta'],{1:0})
    t=np.array(null['theta'])
    if t[-2]<-4:
        alt=t.copy()
        alt[-2]=-.5
        trial=fit(d,obj,alt,{1:0})
        if trial['nll']<null['nll']:null=trial;t=np.array(trial['theta'])
    a,b=np.exp(t[-2:])
    L=np.linalg.cholesky(a*a*d.C+b*b*np.eye(len(d.y)))
    return d,obj,t,d.X@t[:-2],L,null['nll'],r['nll']

def one(task):
    folder,key,i=task
    d,obj,t,off,L,n0,n1=setup(folder,key)
    rng=np.random.default_rng([67844,KEYS.index(key),i])
    d.y=rng.binomial(d.n.astype(int),expit(off+L@rng.standard_normal(len(off)))).astype(float)
    def pair(start):
        null=fit(d,obj,start,{1:0})
        free=fit(d,obj,null['theta'])
        return null,free
    try:
        start=t.copy()
        start[-2:]=np.maximum(start[-2:],-1.)
        r,s=pair(start)
        if min(r['theta'][-2:]+s['theta'][-2:]) < -4 or s['nll']>r['nll']+1e-6:
            q,u=pair(np.r_[t[:-2],.1,-.7])
            r=min(r,q,key=lambda a:a['nll'])
            s=min(s,u,key=lambda a:a['nll'])
        if s['nll']>r['nll']+1e-5:raise ArithmeticError('non-nested optima')
        return [key,i,2*(r['nll']-s['nll']),s['slope'],*s['sd'],2*(n0-n1)]
    except (ArithmeticError,ValueError) as e:return [key,i,None,str(e)]

def summarize(path):
    rows=[json.loads(x) for x in path.read_text().splitlines()]
    summary={}
    for key in sorted(set(r[0] for r in rows)):
        records=[r for r in rows if r[0]==key]
        good=[r for r in records if r[2] is not None]
        if not good:continue
        lr=np.array([r[2] for r in good])
        n=len(lr)
        obs=good[0][-1]
        k=int(sum(lr>=obs))
        summary[key]=dict(success=n,failed=len(records)-n,observed_lr=obs,
            exceedances=k,plus_one_p=(k+1)/(n+1),
            mc_interval=[beta.ppf(.025,k,n-k+1) if k else 0,beta.ppf(.975,k+1,n-k) if k<n else 1],
            null_95=np.quantile(lr,.95),null_size=float(np.mean(lr>3.84145882)),
            lower_boundary_fits=sum(int(min(r[4:6])<.003) for r in good))
    return summary

if __name__=='__main__':
    folder,output,count,jobs,*keys=sys.argv[1:]
    fetch(folder)
    path=Path(output)
    done=set()
    if path.exists():
        for line in path.read_text().splitlines():done.add(tuple(json.loads(line)[:2]))
    todo=[(folder,k,i) for i in range(int(count)) for k in keys if (k,i) not in done]
    start=time.time()
    with ProcessPoolExecutor(int(jobs)) as pool,path.open('a') as f:
        for n,r in enumerate(pool.map(one,todo),1):
            print(json.dumps(r),file=f,flush=True)
            if n%100==0 or n==10:print(n,len(todo),round(time.time()-start,1),flush=True)
    print(json.dumps(summarize(path),indent=2))
