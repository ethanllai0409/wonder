import json,sys,time
import numpy as np
from inputs import Data,HERE,fetch
from fit import profile,fit,laplace
from prune import Tree

def analyze(folder,k,terms,base):
    d=Data(folder,k,terms)
    obj=Tree(d,160,10)
    full=Tree(d,448,16)
    initial=np.r_[base['theta'][:2],np.zeros(len(terms)),base['theta'][-2:]]
    if k=='fraction':initial[:2]=[.4,0]
    r=profile(d,obj,initial,starts=[np.r_[initial[0],-.1,np.zeros(len(terms)),-.6,.1]])
    r['terms']=list(terms)
    r['n_species']=len(d.y)
    r['events']=int(d.y.sum())
    r['records']=int(d.n.sum())
    r['missing']=d.missing
    for x in [r,*r['limits']]:
        x['fine_minus_coarse']=full(x['theta'])-x['nll']
        assert abs(x['fine_minus_coarse'])<1e-5
    if not terms and k in ('mortality','malignancy'):
        r['log_integral_corrections']=[x['nll']-full(x['theta']) for x in [base,*base['limits']]]
        r['fine_fit']=fit(d,full,r['theta'])
    return r

if __name__=='__main__':
    fetch(sys.argv[1])
    baseline=json.loads((HERE/'laplace.json').read_text())
    for k,sets in [('mortality',[(),('life',),('coverage',),('life','coverage')]),
                   ('malignancy',[(),('path',),('gestation',),('longevity',),('gestation','longevity')]),
                   ('neoplasia',[(),('gestation',)]),('fraction',[(),('gestation',)])]:
        for terms in sets:
            if len(sys.argv)>2 and k not in sys.argv[2:]:continue
            t=time.time()
            key='_'.join([k,*terms])
            r=analyze(sys.argv[1],k,terms,baseline.get(k,baseline["malignancy"]))
            print(key,round(time.time()-t,2),r['theta'],r['interval'],r['LR_zero'],flush=True)
            (HERE/(key+'.json')).write_text(json.dumps(r,indent=2))


