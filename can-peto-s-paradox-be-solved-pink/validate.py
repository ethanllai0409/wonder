"""Check data, covariance, normalization and quadrature without using R3 code."""
import sys,json
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermitenorm,logsumexp
from inputs import Data,fetch,HERE
from prune import Tree
from fit import laplace

def check(k,folder):
    d=Data(folder,k)
    base=json.loads((HERE/'laplace.json').read_text())[k]
    t=np.array(base['theta'])
    a,b=np.exp(t[-2:])
    obj=Tree(d,160,10)
    # Effective covariance of the contracted scalar Markov tree, including unequal depths.
    paths=np.zeros((len(d.y),len(obj.var)))
    paths[:,:len(d.y)]=np.eye(len(d.y))
    for i,kids in enumerate(obj.children,len(d.y)):paths[:,i]=paths[:,kids].sum(1)
    B=paths*obj.scale[:,None]*np.sqrt(a*a*obj.var+b*b*obj.extra)
    cov_error=np.max(abs(B@B.T-a*a*d.C-b*b*np.eye(len(d.y))))
    assert cov_error<1e-10
    # No phylogenetic variance. Compare with separately centered adaptive scalar integrals.
    ind=0.
    for n,y,m in zip(d.n,d.y,d.X@t[:-2]):
        center=y*np.log(max(1,y)/n)+(n-y)*np.log(max(1,n-y)/n)
        def f(z):
            e=m+b*z
            return np.exp(y*e-n*np.logaddexp(0,e)-center-z*z/2)/np.sqrt(2*np.pi)
        ind-=np.log(quad(f,-14,14,epsabs=1e-20,epsrel=1e-11,points=[0])[0])+center
    ind_diff=obj(np.r_[t[:2],-30,t[-1]])-ind
    assert abs(ind_diff)<1e-7,ind_diff
    # Two related species selected for modest counts. Integrate in whitened coordinates.
    pool=np.where(d.n<=45)[0]
    cor=d.C[np.ix_(pool,pool)]-np.eye(len(pool))
    pair=pool[list(np.unravel_index(np.argmax(cor),cor.shape))]
    tiny=Data(folder,k,exclude=set(d.names)-{d.names[j] for j in pair})
    L=np.linalg.cholesky(a*a*tiny.C+b*b*np.eye(2))
    def gh(degree):
        z,w=roots_hermitenorm(degree)
        xy=np.array(np.meshgrid(z,z)).reshape(2,-1)
        eta=L@xy+(tiny.X@t[:2])[:,None]
        weights=np.outer(w,w).ravel()/(2*np.pi)
        keep=weights>0
        return -logsumexp((tiny.y@eta-tiny.n@np.logaddexp(0,eta))[keep]+np.log(weights[keep]))
    err=Tree(tiny,256,14)(t)-gh(600)
    assert abs(err)<2e-7,err
    r=json.loads((HERE/(k+'.json')).read_text())
    changes=[]
    for pt in (r,*r['limits']):
        changes.append(Tree(d,640,18)(pt['theta'])-pt['nll'])
    assert max(map(abs,changes))<1e-6
    assert abs(laplace(d,t)-base['nll'])<1e-6
    return dict(covariance_max_error=cov_error,independent_NLL_error=ind_diff,
        pair=tiny.names,hermite_NLL_error=err,grid_changes=changes)

if __name__=='__main__':
    fetch(sys.argv[1])
    print(json.dumps({k:check(k,sys.argv[1]) for k in ['mortality','malignancy']},indent=2))

