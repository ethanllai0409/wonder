"""Maximum likelihood and likelihood ratio profiles, plus independent Laplace check."""
import numpy as np
from scipy.optimize import minimize,brentq
from scipy.linalg import cho_solve, cholesky
from scipy.special import expit, logsumexp

def laplace(d,theta,diagnostic=False):
    a,b=np.exp(theta[-2:])
    K=a*a*d.C+b*b*np.eye(len(d.y))
    L=cholesky(K,lower=True)
    offset=d.X@theta[:-2]
    z=np.zeros(len(d.y))
    def loss(z):
        eta=offset+L@z
        return d.n@np.logaddexp(0,eta)-d.y@eta+z@z/2
    for _ in range(80):
        eta=offset+L@z
        p=expit(eta)
        g=L.T@(d.n*p-d.y)+z
        H=L.T@((d.n*p*(1-p))[:,None]*L)+np.eye(len(z))
        R=cholesky(H,lower=True)
        step=cho_solve((R,True),g)
        if max(abs(step))<1e-8:break
        while loss(z-step)>loss(z)+1e-11:step*=.5
        z-=step
    else: raise ArithmeticError('mode did not converge')
    value=loss(z)+np.log(R.diagonal()).sum()
    if not diagnostic:return value
    rng=np.random.default_rng(808)
    out=[]
    for _ in range(3):
        weights=[]
        for i in range(20):
            v=rng.normal(size=(len(z),1000))
            sample=z[:,None]+np.linalg.solve(R.T,v)
            pred=offset[:,None]+L@sample
            w=d.y@pred-d.n@np.logaddexp(0,pred)+loss(z)+((v*v-sample*sample).sum(0))/2
            weights.extend(w)
        w=np.array(weights)
        out.append(dict(log_correction=logsumexp(w)-np.log(w.size),
                        ess=np.exp(2*logsumexp(w)-logsumexp(2*w))))
    return out

def fit(d,objective,initial=None,fixed=None):
    if initial is None:
        initial=np.r_[np.log(d.y.sum()/(d.n-d.y).sum()),np.zeros(d.X.shape[1]-1),0.,-.4]
    initial=np.array(initial)
    limits=[(-15,10)]+[(-8,8)]*(len(initial)-3)+[(-6,1.8)]*2
    free=np.ones(len(initial),bool)
    for i,v in (fixed or {}).items():
        initial[i]=v
        free[i]=False
    def expand(x):
        full=initial.copy()
        full[free]=x
        return full
    result=minimize(lambda x:objective(expand(x)),initial[free],method='L-BFGS-B',
        bounds=[b for b,f in zip(limits,free) if f],
        options=dict(ftol=2e-13,gtol=2e-6,eps=1e-6,maxls=40))
    if not result.success and np.max(abs(result.jac))>.002:raise ArithmeticError(result.message)
    theta=expand(result.x)
    return dict(theta=theta.tolist(),sd=np.exp(theta[-2:]).tolist(),nll=result.fun,
                slope=theta[1],evaluations=result.nfev,grad_max=float(max(abs(result.jac))))

def profile(d,obj,initial=None,starts=(),scale=.4):
    fits=[fit(d,obj,x) for x in [initial,*starts]]
    best=min(fits,key=lambda r:r['nll'])
    best['start_nll']=[r['nll'] for r in fits]
    cache={best['slope']:best.copy()}
    def deviation(s):
        if s not in cache:
            near=min(cache,key=lambda k:abs(s-k))
            warm=cache[near]['theta']
            row=fit(d,obj,warm,{1:s})
            if min(row['theta'][-2:]) < -3.5 or min(warm[-2:]) < -3.5:
                cold=np.r_[best['theta'][:-2],-.2,-.4]
                row=min(row,fit(d,obj,cold,{1:s}),key=lambda z:z['nll'])
            cache[s]=row
        return 2*(cache[s]['nll']-best['nll'])-3.841458820694124
    ends=[]
    for sign in [-1,1]:
        s=best['slope']
        step=sign*scale
        while deviation(s+step)<0:step*=1.5
        x=brentq(deviation,s,s+step,xtol=1e-6)
        deviation(x)
        ends.append(cache[x])
    best['limits']=ends
    best['interval']=[r['slope'] for r in ends]
    best['LR_zero']=deviation(0.)+3.841458820694124
    return best

if __name__=='__main__':
    import json,sys
    from inputs import Data,fetch
    fetch(sys.argv[1])
    records={}
    for k in ['mortality','malignancy']:
        d=Data(sys.argv[1],k)
        r=profile(d,lambda x:laplace(d,x),starts=[[-3,.4,-1,0],[-2,-.3,.5,-1]])
        r['diagnostics']=laplace(d,r['theta'],True)
        print(k,r['slope'],r['interval'],r['nll'],r['sd'],r['diagnostics'],flush=True)
        records[k]=r
    with open(sys.argv[2],'w') as f:json.dump(records,f,indent=2)

