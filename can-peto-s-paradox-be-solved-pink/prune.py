"""One-dimensional Gaussian message passing on the original tree."""
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
from scipy.special import expit
from scipy.linalg import cholesky,cho_solve

def center(d,offset,a,b):
    # Translate the Gaussian by K g. The density ratio then contributes
    # -g' u - g' K g / 2, where u is the centered random deviation.
    # At the conditional mode g is exactly the binomial score. No Hessian
    # approximation is used to integrate the translated likelihood.
    L=cholesky(a*d.C+b*np.eye(len(d.n)),lower=True,check_finite=False)
    I=np.eye(len(d.n))
    z=np.zeros(len(d.n))
    def loss(v):
        e=offset+L@v
        return d.n@np.logaddexp(0,e)-d.y@e+v@v/2
    for _ in range(60):
        p=expit(offset+L@z)
        w=d.n*p*(1-p)
        Q=cholesky(I+L.T@(w[:,None]*L),lower=True,check_finite=False)
        step=cho_solve((Q,True),L.T@(d.n*p-d.y)+z,check_finite=False)
        if max(abs(step))<1e-8:break
        while loss(z-step)>loss(z)+1e-11:step*=.5
        z-=step
    else:raise ArithmeticError('centering failed')
    g=d.y-d.n*expit(offset+L@z)
    shift=L@(L.T@g)
    return offset+shift,g,-.5*(g@shift)

class Tree:
    def __init__(self,d,half=384,width=12.):
        self.d=d
        self.x=np.linspace(-width,width,2*half+1)
        self.mid=half
        self.m=len(self.x)
        self.fft=next_fast_len(2*self.m,real=True)
        self.f=-.5*(2*np.pi*np.fft.rfftfreq(self.fft,width/half))**2
        height=d.depth.mean()
        self.scale=np.sqrt(height/d.depth)
        # Contract all unary nodes, keeping the full shared stem.
        active=set(d.length)
        self.children=[]
        self.var=list(np.zeros(len(d.y)))
        tips={v:i for i,v in enumerate(d.leaves)}
        def build(v,dist):
            kids=[c for c in v.clades if c in active]
            if not kids:
                i=tips[v]
                self.var[i]=dist/height
                return i
            if len(kids)==1 and v!=d.root:
                child=kids[0]
                return build(child,dist+d.length[child])
            self.children.append([build(c,d.length[c]) for c in kids])
            self.var.append(dist/height)
            return len(self.var)-1
        self.root=build(d.root,0)
        self.var=np.array(self.var)
        self.extra=np.zeros_like(self.var)
        self.extra[:len(d.y)]=1/self.scale**2
        self.levels=[]
        depth=[0]*len(d.y)
        for kids in self.children:depth.append(1+max(depth[k] for k in kids))
        for h in range(max(depth)+1):self.levels.append(np.where(np.array(depth)==h)[0])
    def conv(self,arr,g):
        return irfft(rfft(arr,n=self.fft)*g,n=self.fft)[:,:self.m]
    def __call__(self,t):
        d=self.d
        a,b=np.exp(2*np.array(t[-2:]))
        kernel=np.exp((a*self.var+b*self.extra)[:,None]*self.f)
        mode,g,constant=center(d,d.X@t[:-2],a,b)
        delta=self.scale[:,None]*self.x
        eta=mode[:,None]+delta
        ll=d.y[:,None]*eta-d.n[:,None]*np.logaddexp(0,eta)-g[:,None]*delta
        return self.integrate(ll,kernel,constant)

    def integrate(self,ll,kernel,constant):
        d=self.d
        peak=ll.max(axis=1)
        value=peak.sum()+constant
        msg=np.empty((len(self.var),self.m))
        for level,nodes in enumerate(self.levels):
            if not level: vals=np.exp(ll-peak[:,None])
            else:
                vals=np.ones((len(nodes),self.m))
                for j,i in enumerate(nodes):
                    for k in self.children[i-len(d.y)]:vals[j]*=msg[k]
                maxima=vals.max(axis=1)
                if np.any(maxima<=0):return 1e12
                value+=np.log(maxima).sum()
                vals/=maxima[:,None]
            if level==len(self.levels)-1:
                return -value-np.log(max(vals[0,self.mid],1e-300))
            msg[nodes]=np.maximum(0.,self.conv(vals,kernel[nodes]))

if __name__=='__main__':
    import json,sys,time
    from inputs import Data,HERE,fetch
    from fit import profile
    fetch(sys.argv[1])
    baseline=json.loads((HERE/'laplace.json').read_text())
    for k,r in baseline.items():
        d=Data(sys.argv[1],k)
        for half,width in [(128,10),(192,12),(256,12),(384,12),(512,16),(768,18),(1024,24)]:
            obj=Tree(d,half,width)
            start=time.time()
            err=[case['nll']-obj(case['theta']) for case in [r,*r['limits']]]
            print(k,half,width,np.round(err,9),round((time.time()-start)/3,4),flush=True)


