"""Propagate the link between 1928 and 2013, rather than bounding ranges separately."""
import numpy as np
from reach import norm,bound,model,fields,chart
from corridor import W,P,geo
import argparse,csv,time

def nearest(B,g,C,h):
    """Minimum origin distance to disc(B,g) intersect disc(C_i,h).
    Returns +inf for disjoint discs. B is far from the origin."""
    dist=norm(B)
    assert dist>g
    foot=B*(1-g/dist)
    d=norm(C-B)
    z=norm(C)
    safe=np.maximum(d,1e-12)
    # Common chord at x along the direction from B towards C.
    u=(C-B)/safe[:,None]
    x=(d*d+g*g-h*h)/(2*safe)
    m=B+x[:,None]*u
    a=np.sqrt(np.maximum(0,g*g-x*x))
    offset=np.stack([-u[:,1],u[:,0]],axis=1)*a[:,None]
    val=np.minimum(norm(m+offset),norm(m-offset))
    # Allow the unconstrained closest point on each circle, including
    # containment. Slightly inflate the test to favor lower bounds.
    b=norm(C-foot)<=h+1.e-7
    c=norm(C*np.maximum(0,1-h/np.maximum(z,1e-12))[:,None]-B)<=g+1.e-7
    val=np.where(c,np.maximum(0,z-h),val)
    val=np.where(b,dist-g,val)
    return np.where(d>h+g+1.e-7,np.inf,val-1.e-5)

def coupled(discs,limit=.125,north=True):
    """Enclose M on squares. Bound r above and q below conditionally.
    Work on the chart. The internal lower value is for pruning only."""
    F,R,B,g,Z,S=discs
    center=F[None,:]
    half=R
    best=0.
    delta=np.array([[-1,-1],[1,-1],[-1,1],[1,1]])
    while len(center):
        err=np.sqrt(2)*half+1e-7
        able=norm(center-F)<=R+err
        if north:able &= center[:,1]+half>=-1e-7
        center=center[able]
        if len(center)==0: break
        q=nearest(B,g,center+Z,S+err)
        ratio=(norm(center)+err)/q
        hi=max(best,ratio.max())
        if half*2<=limit or hi<=best+1.e-7:return hi
        # All pruned values <= best are accounted for in the reported max.
        live=ratio>best
        center=center[live]
        ratio=ratio[live]
        if not len(center):break
        good=norm(center-F)<=R
        if north:good &= center[:,1]>=0
        if np.any(good):
            M=center[good]
            best=max(best,float(np.max(norm(M)/nearest(B,g,M+Z,S))))
        half/=2
        center=(center[ratio>best,None,:]+delta*half).reshape(-1,2)
    return best

def scan(w,h,early,v,sd,end,width,dt,res,aim=0,north=True):
    n=round(210/width)
    assert abs(n*width-210)<1e-8
    ss=-60+(np.arange(n)+.5)*width
    x,y,_=geo.fwd(np.full_like(ss,h[0]),np.full_like(ss,h[1]),
                  np.full_like(ss,337.),1852*ss)
    points=chart(np.stack([x,y],axis=1))
    z=w.values
    maxwind=norm(abs(z[:,:,:,:2])+sd*z[:,:,:,2:]).max()
    assert maxwind<v
    pad=.006*(v+maxwind)
    for s,C in zip(ss,points):
        discs=bound(w,('scan',s,early/60,v,0,0),end,dt,pad,sd,6,aim*1.006,
                  origin=C,cell=1.006*width/2,discs=True)
        if discs is None: continue
        F,R,B,g,Z,S=discs
        if north and F[1]+R<0:continue
        if norm(B)-g<=0:raise ValueError('last disc includes origin')
        # For a last-call geodesic leaving |lat|<=6, use the minimum
        # distance to that boundary instead of a scale bound.
        fallback=(norm(F)+R)/(.998*300.)
        ratio=coupled(discs,res,north)
        if ratio>0:yield s,ratio,max(ratio*1.006/.998,fallback)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--width',type=float,default=2.)
    ap.add_argument('--dt',type=float,default=2.)
    ap.add_argument('--res',type=float,default=.25)
    ap.add_argument('--out',default='scan.csv')
    ap.add_argument('--suite',choices=['test','speed','times','weather','full'],default='test')
    args=ap.parse_args()
    data=model()
    cases=[(1122,150,0,1314.385,0,1000)]
    if args.suite=='speed':
        cases=[(1122,v,0,1314.385,0,1000) for v in [135,140,145,150,155,160,165,170]]
    if args.suite=='times':
        cases=[(t,150,0,end,0,1000) for t in [1122,1130,1140,1150] for end in [1304,1314.385,1324]]
    if args.suite=='weather':
        cases=[(1122,150,sd,1314.385,aim,ft) for sd in (0,1) for aim in (0,10) for ft in (1000,3000,8000)]
    if args.suite=='full':
        cases=[(t,v,0,1314.385,0,1000) for t in [1122,1130,1140,1150] for v in [140,145,150,155]]
    with open(args.out,'w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('chart early speed sd end aim ft width dt res s chart_upper upper'.split())
        for t,v,sd,end,aim,ft in cases:
            w=fields(data,ft)
            for name,h in [('Williams',W),('Pink',P)]:
                prefix=[name,t,v,sd,end,aim,ft,args.width,args.dt,args.res]
                begin=time.monotonic()
                rows=list(scan(w,h,t,v,sd,end,args.width,args.dt,args.res,aim,args.suite!='full'))
                for r in rows:wr.writerow([*prefix,*r])
                if not rows:wr.writerow([*prefix,*['empty']*3])
                fp.flush()
                best=max(rows,key=lambda r:r[2]) if rows else []
                print(prefix,len(rows),np.round(best,5),round(time.monotonic()-begin,2),flush=True)
