"""Independent checks of cone.py with pyproj, numpy and scipy."""
import numpy as np
from pyproj import Geod
from scipy.optimize import minimize_scalar
from cone import *

H=(-176.617361,.807176)
G=(-174.5441,-4.6595)
B=(-176.478274,.195536)
g=Geod(ellps='WGS84')
def polar(pt):
    a,_,d=g.inv(*H,*pt)
    return a,d/1852
def pos(a,r):
    return g.fwd(*H,a,r*1852)[:2]
assert abs(polar(G)[0]-AZ)<1e-9 and abs(polar(G)[1]-L)<1e-9

def check(v,end,k,cont):
    S,T=v*.75,v*(end-LAST)/60
    # Directly solve for maximum angle using a path-length budget.
    def sep(q,r,ang):
        if cont and q*cos(ang)<r:
            return r*(ang-acos(r/q))+sqrt(q*q-r*r)
        return hypot(q*cos(ang)-r,q*sin(ang))
    def maxangle(q):
        lo,hi=0.,pi
        for _ in range(44):
            a=(lo+hi)/2
            r=max(k*q,q*cos(a))
            if sep(q,r,a)>S:hi=a
            else:lo=a
        b=acos(min(1,(q*q+L*L-T*T)/(2*q*L)))
        return min(pi,lo+b)
    res=minimize_scalar(lambda q:-maxangle(q),bounds=(L-T,L+T),method='bounded')
    p=cone(v,end,k,cont,eps=.00001)
    assert abs(degrees(-res.fun)-p['upper'])<.00002,(res,p)
    # Map the maximizing curve onto WGS84, sum 2048 sub-chords.
    r,q=p['r'],p['q']
    assert p['upper']<180
    a=AZ-p['lower']
    b=AZ-p['second']
    def line(a,r,b,q):
        z=r*np.exp(1j*radians(a))
        w=q*np.exp(1j*radians(b))
        u=np.linspace(z,w,2049)
        return np.angle(u,deg=True),np.abs(u)
    def length(az,r):
        x,y=g.fwd(np.full(len(az),H[0]),np.full(len(az),H[1]),az,r*1852)[:2]
        return sum(g.inv(x[:-1],y[:-1],x[1:],y[1:])[2])/1852
    c=max(a,b-degrees(acos(min(1,r/q)))) if cont else a
    arc=length(np.linspace(a,c,2049),np.full(2049,r))
    leg1=arc+length(*line(c,r,b,q))
    leg2=length(*line(b,q,AZ,L))
    assert max(leg1-S,leg2-T)<1e-6
    return S-leg1,T-leg2
if __name__=='__main__':
    errors=[check(150,end,k,cont) for end in [1270,1290,1314]
            for k in [1,.9,.75,.5,.25] for cont in [True,False]]
    print('WGS84 shortfall in NM over 30 boundary examples, max by leg',np.max(errors,axis=0))
    # Time and aim tolerances
    for start,last,extra in [(1168,1213,0),(1168,1216,0),(1163,1213,0),
                             (1168,1213,10),(1163,1216,10)]:
        for k in (1,.75,.5):
            kw=dict(start=start,last=last,extra=extra)
            p=cone(150,1314,k,**kw)
            print(start,last,extra,k,'first azimuth',round(AZ-p['upper'],3),
                  'due N minimum kt',round(threshold(AZ,1314,k,**kw)[1],3))
