"""Independent obstacle-path upper bound on closest approach. See CLEARANCE.md."""
from math import sqrt
import csv
import numpy as np
from corridor import W,P
from weather import G,H,geo,model
from reach import chart,SCALE,norm
from wind_paths import fields

def tangent(a,b,r):
    """Shortest length between each pair of endpoints outside an open circle."""
    x=norm(a)
    y=norm(b)
    theta=np.arccos(np.clip((a*b).sum(axis=-1)/(x*y),-1,1))
    arc=theta-np.arccos(np.clip(r/x,0,1))-np.arccos(np.clip(r/y,0,1))
    d=np.sqrt(np.maximum(0,x*x-r*r))+np.sqrt(np.maximum(0,y*y-r*r))
    return np.where(arc<=0,norm(a-b),d+arc*r)

def reach_length(d,t,v,bias,e,delta):
    """Upper bound on chart length via integrated squared velocity.
    d is nominal endpoint displacement with uncertainty radius delta."""
    return np.sqrt(np.maximum(0,t*t*((v+e)**2-norm(bias)**2)
              +2*t*((bias*d).sum(axis=-1)+delta*norm(bias))))+1e-6

def envelope(w,sd):
    # Combine all 18,21,24 values enclosing the whole experiment.
    z=w.values[1:]
    low=(z[:,:,:,:2]-sd*z[:,:,:,2:]).min(axis=0)
    high=(z[:,:,:,:2]+sd*z[:,:,:,2:]).max(axis=0)
    zz=norm(abs(z[:,:,:,:2])+sd*z[:,:,:,2:]).max()
    return low,high,zz

def boxes(lo,hi,low,high):
    # Each box includes all nodes needed for interpolation.
    a=np.floor(lo/SCALE+np.array([H[0]+360-174,H[1]+8])).astype(int)
    b=np.ceil(hi/SCALE+np.array([H[0]+360-174,H[1]+8])).astype(int)
    a=np.clip(a,[0,0],[17,16])
    b=np.clip(b,[0,0],[17,16])
    ab,indices=np.unique(np.c_[a,b],axis=0,return_inverse=True)
    bands=[]
    for l,s,r,n in ab:
        bands.append([low[s:n+1,l:r+1].min(axis=(0,1)),high[s:n+1,l:r+1].max(axis=(0,1))])
    return np.array(bands)[indices.ravel()]

def limits_for_path(w,h,v=150.,early=1122.,end=1314.385,width=.25,sd=0,aim=0,require_north=True):
    """Cover the whole -60 to +150 NM segment. Returned rows are outer tests."""
    assert abs(round(210/width)*width-210)<1e-8
    s=np.arange(-60+width/2,150,width)
    x,y,_=geo.fwd(np.full_like(s,h[0]),np.full_like(s,h[1]),np.full_like(s,337.),1852*s)
    a=chart(np.stack([x,y],axis=1))
    b=chart(G)
    d=b-a
    t=(end-early)/60
    tau=(end-1213)/60
    dc=width*1.006/2+1e-6
    dg=aim*1.006+1e-6
    delta=dc+dg
    low,high,z=envelope(w,sd)
    assert z<v
    # Travel may wait at the start and end of the window in this relaxation.
    inflation=.006*(v+z)
    lo=np.full_like(a,-2000)
    hi=np.full_like(a,2000)
    possible=np.ones(len(s),dtype=bool)
    for _ in range(5):
        limits=boxes(lo,hi,low,high)
        drift=limits.mean(axis=1)
        e=norm(limits[:,1]-limits[:,0])/2+inflation
        budget=reach_length(d,t,v,drift,e,delta)
        possible &= norm(d)<=budget+delta
        # For every visited point the sum of distances to nominal endpoints
        # is at most budget + delta. Take extrema of the enclosing ellipse.
        span=np.sqrt(np.maximum(0,(budget+delta)[:,None]**2-d[:,::-1]**2))/2
        lo=(a+b)/2-span-1e-6
        hi=(a+b)/2+span+1e-6
    return s,a,b,dc,dg,possible,drift,e,budget

def table(w,h,v=150.,early=1122.,end=1314.385,width=.25,sd=0,aim=0,require_north=True):
    s,a,b,dc,dg,possible,drift,e,budget=limits_for_path(w,h,v,early,end,width,sd,aim)
    delta=dc+dg
    tau=(end-1213)/60
    q=np.maximum(0,(norm(b-drift*tau)-(v+e)*tau-dg-1e-6)/1.006)
    q=np.minimum(300.,q)
    # Reflect the start in the horizontal axis if a northern visit is
    # required and start is south. A path north crosses that axis.
    # Reflection to |y| is 1-Lipschitz on the initial uncertainty disc.
    c=a.copy()
    if require_north:c[:,1]=np.abs(c[:,1])
    possible &= norm(b-c)<=budget+delta
    # Append nominal endpoints. Clearance can shrink by at most max(dc,dg).
    l=np.zeros_like(s)
    r=np.minimum(norm(c),norm(b))
    for _ in range(35):
        m=(l+r)/2
        ok=tangent(c,b,m)<=budget+delta+1.e-6
        l=np.where(ok,m,l)
        r=np.where(ok,r,m)
    upper=(r+max(dc,dg)+1e-6)/.998
    return np.c_[s,upper,q,upper/np.maximum(q,1.e-9),budget,e][possible]

if __name__=='__main__':
    data=model()
    with open('clearance.csv','w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('chart north ft early end speed sd aim width s ratio_u closest_u q_lower'.split())
        for ft in (1000,3000,8000):
            w=fields(data,ft)
            for name,h in [('Pink',P),('Williams',W)]:
                for north in (True,False):
                    for v in (135,140,145,150,155,160,165,170):
                        cases=[(1122,1314.385,0,0)]
                        if v in (145,150,155,160):
                            cases.extend([(1130,1314.385,0,0),(1140,1314.385,0,0),
                                          (1122,1304,0,0),(1122,1324,0,0),
                                          (1122,1314.385,1,0),(1122,1314.385,0,10)])
                        for early,end,sd,aim in cases:
                            for width in (1.,.25,.0625):
                                z=table(w,h,v,early,end,width,sd,aim,north)
                                prefix=[name,north,ft,early,end,v,sd,aim,width]
                                if len(z):
                                    best=z[np.argmax(z[:,3])]
                                    wr.writerow(prefix+[best[0],best[3],max(z[:,1]),min(z[:,2])])
                                else:wr.writerow(prefix+['empty']*4)
                                if width==.0625 and north and ft==1000 and early==1122 and end==1314.385 and not sd and not aim:
                                    print(name,v,len(z),np.round(best,4) if len(z) else [],flush=True)

