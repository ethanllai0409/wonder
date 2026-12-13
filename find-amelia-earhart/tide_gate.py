"""Project feasible trajectories backwards from the reef. See TIDE_GATE.md."""
import numpy as np, csv, hashlib, subprocess
from pathlib import Path
from scipy.interpolate import RegularGridInterpolator
from weather import model,G,H,geo
from reach import chart,norm,windbox,fields
TIDE='https://raw.githubusercontent.com/byrohan/wonder/6d0cb5211f2c8c3bc7f6f31076452cb9889599e5/find-amelia-earhart-olive/out/tide_gardner_1937.csv'
def tide():
    f=Path('tide.csv')
    if not f.exists():
        subprocess.run(['curl','--max-time','90','--max-filesize','1000000','--retry','2','--retry-delay','10','-fsSL',TIDE,'-o',str(f)],check=True)
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='9bd7b4eca24b9c368149397e9179a93bc6d7f361374efb7490f63da51dc4f6f4'
    with f.open() as fp:
        a=[(int(s[11:13])*60+int(s[14:16]),float(y)) for s,y,_ in csv.reader(fp)
             if s.startswith('1937-07-02') and 19<=int(s[11:13])<=23]
    t,z=np.array(a).T
    assert (np.diff(z)>0).all()
    return t+13,z-128

def wind_model(m,feet=1000,sd=0):
    if feet:
        f=fields(m,feet)
        if sd==0:return f,0
        return f,sd
    # Include even the bounding pressure levels and permit any changes.
    pp=np.exp(m.grid[1])
    values=m.values[:,pp>=749.9]
    assert abs(pp[pp>=749.9].min()-750)<1e-4 and abs(pp.max()-1000)<1e-4
    low=(values[...,:2]-sd*values[...,2:]).min(axis=1)
    high=(values[...,:2]+sd*values[...,2:]).max(axis=1)
    a=np.concatenate([.5*(high+low),.5*(high-low)],axis=-1)
    return RegularGridInterpolator((m.grid[0],m.grid[2],m.grid[3]),a),1

def clip(C,r,n,k):
    """Box around disc(C,r) intersect {X : n dot X >= k}, rowwise."""
    q=np.clip(k-C@n,-r,r)
    b=np.sqrt(np.maximum(0,r*r-q*q))[:,None]*abs(n[::-1])
    y=C+q[:,None]*n
    lo=np.where(-r[:,None]*n>=q[:,None],C-r[:,None],y-b)
    hi=np.where( r[:,None]*n>=q[:,None],C+r[:,None],y+b)
    return lo-1e-6,hi+1e-6

def span(f,start,end,v,n,aim,step=1.,passes=5):
    """Upper support of the starting set in direction n (unit vector).
    Iterations are refinements of outer bounds, with no fixed point assumption.
    """
    w,sd=f
    assert abs(norm(n)-1)<1.e-9
    times=np.linspace(start,end,1+int(np.ceil((end-start)/step)))
    dt=np.diff(times)/60
    D=chart(G)
    z=w.values
    a=np.tile((z[...,:2]-sd*z[...,2:]).min(axis=(0,1,2)),(len(dt),1))
    b=np.tile((z[...,:2]+sd*z[...,2:]).max(axis=(0,1,2)),(len(dt),1))
    vmax=norm(np.maximum(abs(a),abs(b))).max()
    assert vmax<v
    speed=v+.006*(v+vmax)
    target=aim*1.006+1e-5
    def integrate(x):return np.cumsum(x[::-1],axis=0)[::-1]
    def evaluate(a,b):
        return D@n+target+sum(dt*(speed-(np.where(n>0,a,b)@n)))+1e-5
    def tighten(a,b,threshold):
        for _ in range(passes):
            cap=evaluate(a,b)
            if cap<threshold:return cap
            mid=(a+b)/2
            C=D-integrate(mid*dt[:,None])
            r=target+integrate((speed+norm(b-a)/2)*dt)
            floor=threshold-np.cumsum((speed-np.where(n>0,a,b)@n)*dt)
            if np.any(C@n+r+1e-5<floor):return threshold-1e-6
            lo,hi=clip(C,r,n,floor)
            if (np.maximum(lo,chart((-186,-6)))>np.minimum(hi,chart((-169,6)))).any():
                return threshold-1e-6
            a,b=windbox(w,lo,hi,times[:-1],times[1:],sd)
        return evaluate(a,b)
    # If the test fails at k, lower the upper bound to k (never to the
    # conditional support for the restricted set). Otherwise try higher.
    hi=evaluate(a,b)
    lo=D@n-1
    for _ in range(14):
        mid=.5*(lo+hi)
        if tighten(a,b,mid)<mid:hi=mid
        else:lo=mid
    return hi+1e-5

def axis(start,end):
    # Fixed guess suffices. Any unit direction gives a range lower bound.
    d=chart(G)+np.array([14.,0])*(end-start)/60
    return -d/norm(d)
N=np.array([0.,1.])
def ranges(f,start,end,v,aim=0,step=1.):
    y=span(f,start,end,v,N,aim,step)
    along=span(f,start,end,v,axis(start,end),aim,step)
    return y,min(300,max(0,-along/1.006))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--suite',choices=['quick','main','stress'],default='quick')
    args=p.parse_args()
    t,z=tide()
    m=model()
    cases=[(1000,0,150,0)]
    if args.suite!='quick':
        cases+=[(1000,0,v,0) for v in (140,160,170)]+[(0,sd,v,2) for sd in (0,1) for v in (150,170)]
    if args.suite=='stress':
        cases+=[(0,sd,v,10) for sd in (0,1,2) for v in (150,170,185)]
    with open('gates_'+args.suite+'.csv','w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('level end feet sd v aim step at north_upper range_lower'.split())
        for ft,sd,v,aim in cases:
            f=wind_model(m,ft,sd)
            for level in ([-160,20] if args.suite!='stress' else [-260,-160,-100,-40,20]):
                end=np.interp(level,z,t)
                assert z[0]<=level<=z[-1]
                for step in ([2.,.5,.125] if ft==1000 and v==150 else [1.]):
                    for start in (1152,1168,1213):
                        out=ranges(f,start,end,v,aim,step)
                        row=[level,end,ft,sd,v,aim,step,start,*out]
                        wr.writerow(row)
                        print(np.round(row,4),flush=True)
                        fp.flush()

