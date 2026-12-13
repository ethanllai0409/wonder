"""A separating plane for Itasca and Swan. See LIGHTS.md."""
from green import *
from math import asin
# Jacobson NAVIG p3 rows 131 and 132. Coordinates in (latitude, longitude).
I0=(5+18.79/60,-177-13.45/60)
I1=(5+21.55/60,-177-2.82/60)
I=tuple(a+(b-a)/12 for a,b in zip(I0,I1))
W=(5+23.90/60,-174-1.50/60)
def loss(p,nm):
    angle=1.852*nm/R
    return angle/cos(rad(abs(p[0]))+angle)
def cert(ierr=0,werr=0,ia=0,wa=0):
    # x cross north=-east,
    # so N(B)=sin(B)*north - cos(B)*east.
    x=dot(normal(I,0),point(W))
    y=dot(normal(I,90),point(W))
    worst=trigmax(x,y,rad(75-ia),rad(75+ia))
    a=-worst-loss(I,ierr)-1.852*werr/R-1.e-10
    b=-dot(normal(I,75),direct(W,180))-rad(ia+wa)-loss(I,ierr)-loss(W,werr)-1.e-10
    return a,b
def rel(p,q):
    return deg(atan2(dot(direct(p,90),point(q)),dot(direct(p,0),point(q))))%360
def critical(ierr=3,werr=10,wa=10):
    lo,hi=0.,25.
    assert min(cert(ierr,werr,lo,wa))>0 and min(cert(ierr,werr,hi,wa))<0
    for _ in range(50):
        m=(lo+hi)/2
        if min(cert(ierr,werr,m,wa))>0:lo=m
        else:hi=m
    return lo
def ecef(p):
    phi=rad(p[0])
    e2=1-(1-1/298.257223563)**2
    scale=6378.137/sqrt(1-e2*sin(phi)**2)
    x,y,z=point(p)
    return (x*scale,y*scale,z*(1-e2)*scale)
def ellipsoid():
    # A straight ray from W in the local vertical plane at the measured
    # azimuth is W+k*u+j*z, k,j >=0. Project onto the Itasca normal.
    N=normal(I,75)
    return dot(N,ecef(W))-dot(N,ecef(I)),dot(N,direct(W,180)),dot(N,point(W))
if __name__=='__main__':
    print('Itasca, SWAN',I,W)
    print('separation km',R*arc(point(W),I),'bearings',rel(I,W),rel(W,I))
    for case in [(0,0,0,0),(3,10,0,0),(3,10,5,10),(3,10,8,15),(10,20,3,10)]:
        a,b=cert(*case)
        print(case,'projection gaps',round(a,8),round(b,8),'plane gap km',round(R*min(a,b),4))
    print('Itasca angular tolerance of sufficient test',critical())
    print('WGS84 nominal ECEF coefficients',ellipsoid())
    assert max(ellipsoid())<0
    # Cross-check the nominal plane distance at its nearby perpendicular foot.
    n=normal(I,75)
    P=point(W)
    raw=tuple(x-dot(n,P)*k for x,k in zip(P,n))
    foot=ll(tuple(t/size(raw) for t in raw))
    assert abs(rel(I,foot)-75)<1e-8
    print('nearest point on great circle',foot,'distance km',R*arc(P,foot))
    for az in (67.5,56.25,45.):print('Howland angle',az,solve(H,az,I,75))


