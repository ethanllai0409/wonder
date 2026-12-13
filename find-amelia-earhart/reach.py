"""Outer bounds for ANY steering on a declared local chart. See REACH.md."""
import numpy as np
from weather import H,G,model
from wind_paths import fields
from bends import ROWS,route
from csv import writer
from math import hypot
SCALE=np.array([60.10,59.70])
def chart(pt):return (np.array(pt)-H)*SCALE
def norm(x):return np.linalg.norm(x,axis=-1)

def support(A,R,B,S,direction):
    """Upper projection of each lens on a unit vector. Inputs are rowwise.
    If an unconstrained extremum of either disc is feasible, it wins.
    Otherwise use the two common boundary points.
    """
    d=norm(B-A)
    assert np.min(R+S-d)>-1e-7
    u=(B-A)/d[:,None]
    a=np.einsum('ij,...j->i',A,direction)
    b=np.einsum('ij,...j->i',B,direction)
    c=(b-a)/d
    proj=(R*R-S*S+d*d)/(2*d)
    value=a+proj*c+np.sqrt(np.maximum(0,(R**2-proj**2)*(1-c*c)))
    return np.where((R*c>=proj)|(R+d<=S),a+R,
           np.where((d+S*c<=proj)|(S+d<=R),b+S,value))

def rectangle(A,R,B,S):
    e,n=np.eye(2)
    lo=np.stack([-support(A,R,B,S,-i) for i in (e,n)],axis=1)
    hi=np.stack([support(A,R,B,S,i) for i in (e,n)],axis=1)
    return lo-1e-7,hi+1e-7

def windbox(w,lo,hi,t0,t1,spread):
    """Exact extrema of piecewise trilinear interpolant over boxes:
    clip grid knots onto the box, retain every intervening node.
    """
    x=lo/SCALE+H
    y=hi/SCALE+H
    limits=np.array([[174-360,-8],[191-360,8]])
    x=np.maximum(x,limits[0])
    y=np.minimum(y,limits[1])
    assert (x<=y).all()
    left=np.c_[t0/60,x[:,1],x[:,0]+360]
    right=np.c_[t1/60,y[:,1],y[:,0]+360]
    stride=np.array([3,1,1])
    n=1+np.max(np.ceil(right/stride)-np.floor(left/stride),axis=0).astype(int)
    grid=np.indices(n).reshape(3,-1).T
    nodes=np.clip((np.floor(left[:,None,:]/stride)+grid)*stride,left[:,None,:],right[:,None,:])
    vals=w(nodes)
    low=(vals[:,:,:2]-spread*vals[:,:,2:]).min(axis=1)
    high=(vals[:,:,:2]+spread*vals[:,:,2:]).max(axis=1)
    return low-1e-8,high+1e-8

def bound(w,row,end=1314,step=1.,speed_add=0.,spread=0.,iters=6,extra=0.,
          origin=None,cell=0.,north=False,discs=False):
    name,s,t,v,b,p=row
    C=chart(route(s,b)[0]) if origin is None else origin
    D=chart(G)
    speed=v+speed_add
    start=60*t
    calls=[1152.,1168.,1170.,1213.,1216.]
    times=np.unique(np.r_[np.arange(start,end,step),calls,end])
    dt=np.diff(times)/60
    idx=np.searchsorted(times,calls)
    # Global component bounds at every knot of the weather domain.
    z=w.values
    low=np.tile((z[:,:,:,:2]-spread*z[:,:,:,2:]).min(axis=(0,1,2)),(len(dt),1))
    high=np.tile((z[:,:,:,:2]+spread*z[:,:,:,2:]).max(axis=(0,1,2)),(len(dt),1))
    def integrate(a):return np.cumsum(a,axis=0)
    for it in range(iters+1):
        avg=(high+low)/2
        rad=speed+norm(high-low)/2
        a=avg*dt[:,None]
        b=rad*dt
        F=C+integrate(a)
        R=integrate(b)+cell
        J=D-integrate(a[::-1])[::-1]
        S=integrate(b[::-1])[::-1]+extra
        if norm(F[-1]-D)>R[-1]+extra+1e-6:return None
        if it==iters:break
        # For any time in the slab, expand to the full slab. The last
        # partial disc is nested since rad >= |avg| in these experiments.
        assert np.min(rad-norm(avg))>0
        lo,hi=rectangle(F,R,J,S)
        low,high=windbox(w,lo,hi,times[:-1],times[1:],spread)
    A,r,B,g=F[idx-1],R[idx-1],J[idx],S[idx]
    if discs:
        # Fwd 1928, backward 2013, displacement 1928 to 2013
        return A[1],r[1],B[3],g[3],A[3]-A[1],r[3]-r[1]
    # Upper norm by bounding every direction with a finite direction net.
    # A point has a projection >= its norm times cos(half angular spacing).
    ang=np.arange(720)*np.pi/360
    u=np.stack([np.cos(ang),np.sin(ang)],axis=1)
    d=norm(B-A)
    a=A@u.T
    h=B@u.T
    c=(h-a)/d[:,None]
    x=((r*r-g*g+d*d)/(2*d))[:,None]
    r,g,d=r[:,None],g[:,None],d[:,None]
    vals=np.where((r*c>=x)|(r+d<=g),a+r,np.where((d+g*c<=x)|(g+d<=r),
          h+g,a+x*c+np.sqrt(np.maximum(0,(r*r-x*x)*(1-c*c)))))
    upper=vals.max(axis=1)/np.cos(np.pi/720)+1e-5
    lower=np.maximum(0,-vals.min(axis=1)-1e-5)
    if north:
        # Only at the middle call restrict the position to y>=0.
        # Bound support by both individual circular caps as well as the lens.
        i=1
        top=vals[i,:361].copy()
        if vals[i,180]<-1e-6:return None
        for center,rad0 in [(A[i],r[i,0]),(B[i],g[i,0])]:
            if center[1]+rad0 < -1e-6:return None
            edge=np.sqrt(max(0,rad0**2-center[1]**2))
            east=u[:361,0]
            vert=u[:361,1]
            cap=np.where(center[1]+rad0*vert<0,
                         center[0]*east+edge*abs(east),center@u[:361].T+rad0)
            top=np.minimum(top,cap)
        upper[i]=max(0,top.max())/np.cos(np.pi/720)+1e-5
    return upper,lower,norm(high-low).max()/2

if __name__=='__main__':
    data=model()
    with open('reach.csv','w',newline='') as fp:
        wr=writer(fp)
        wr.writerow('row ft end step extra speed_add spread U1912 U1928 U1930 L2013 L2016 ratio err'.split())
        for row in ROWS:
            for ft in [1000,3000,8000]:
                w=fields(data,ft)
                for end in [1314,1314.385,1324]:
                    for aim in [0,10]:
                        for dv in [0,1,5,10]:
                            for sd in [0,1]:
                                for step in [2.,.5,.1]:
                                    test=bound(w,row,end,step,dv,sd,extra=aim)
                                    result=[row[0],ft,end,step,aim,dv,sd]
                                    if test is None:
                                        wr.writerow(result+['empty']*7)
                                        continue
                                    upper,lower,err=test
                                    ratio=upper[1]/lower[3] if lower[3]>0 else np.inf
                                    wr.writerow(result+[*upper[:3],*lower[3:],ratio,err])
                                    if ft==1000 and end==1314.385 and aim==0 and step==.1:
                                        print(row[0],dv,sd,np.round([upper[1],lower[3],ratio,err],4),flush=True)

