"""Do the July 5 sight lines meet? Numerical geometry, no ephemeris required.
Only elementary math. Read LIGHTS.md before interpreting.
"""
from math import sin,cos,acos,atan2,pi,dist,sqrt,radians as rad,degrees as deg
R=6371.
H=(.807176,-176.617361)
S=(5+19/60,-177-27/60)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
def size(x):return sqrt(dot(x,x))
def point(p):
    lat,lon=map(rad,p)
    return (cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat))
def direct(p,b):
    phi,lam,a=map(rad,(*p,b))
    north=(-sin(phi)*cos(lam),-sin(phi)*sin(lam),cos(phi))
    east=(-sin(lam),cos(lam),0)
    return tuple(cos(a)*n+sin(a)*e for n,e in zip(north,east))
def normal(p,b):return cross(point(p),direct(p,b))
def arc(x,p):return atan2(size(cross(x,point(p))),dot(x,point(p)))
def along(p,b,t):return tuple(cos(t)*x+sin(t)*u for x,u in zip(point(p),direct(p,b)))
def ll(x):return deg(atan2(x[2],sqrt(x[0]**2+x[1]**2))),deg(atan2(x[1],x[0]))
def solve(p,b,q,c):
    x=cross(normal(p,b),normal(q,c))
    x=tuple(t/size(x) for t in x)
    if dot(x,direct(p,b))<0:x=tuple(-u for u in x)
    assert dot(x,direct(q,c))>0
    m,n=arc(x,p),arc(x,q)
    assert max(m,n)<pi/2
    assert dist(along(p,b,m),along(q,c,n))<1e-9
    return R*m,R*n,R*(1/cos(max(m,n))-1)
def trigmax(x,y,lo,hi):
    """Max x cos(a) + y sin(a) over a bounded interval."""
    a=atan2(y,x)
    if any(lo<=a+k*2*pi<=hi for k in (-1,0,1)):return sqrt(x*x+y*y)
    return max(x*cos(t)+y*sin(t) for t in (lo,hi))
def margin(height,sector=(56.25,78.75),motion=25,b_err=0,dip=0):
    # For given true bearing at S, bound normal projection of every point
    # in the island sector reachable up to this height.
    horizon=acos(R*cos(rad(dip))/(R+height))+rad(dip)
    n=max(1,round(b_err*200))
    best=-1
    for i in range(n+1):
        N=normal(S,75-b_err+2*b_err*i/n)
        start=dot(N,point(H))
        speed=trigmax(dot(N,direct(H,0)),dot(N,direct(H,90)),*map(rad,sector))
        best=max(best,trigmax(start,speed,0,horizon))
    delta=motion*1.852/R
    # Lipschitz error for displacement of ship, plus half a grid interval.
    return -best-delta/cos(rad(abs(S[0]))+delta)-rad(b_err/n)-1e-10
def threshold(**kw):
    low,high=0.,5000.
    assert margin(high,**kw)<=0
    for _ in range(45):
        mid=(low+high)/2
        if margin(mid,**kw)>0:low=mid
        else:high=mid
    return low
def clocks():
    # Minutes past 00:00 GMT July 6. Offsets are scenarios.
    recorded=[('Itasca',21*60+5,690),('Howland',22*60+25,630),('SWAN',21*60+32,660)]
    for name,local,offset in recorded:
        gm=local+offset-1440
        print(name,gm//60,gm%60,gm-515)
    print('Howland minus ship clock needed for exact match',22*60+25-(21*60+5))
if __name__=='__main__':
    clocks()
    print('20:00 ship to island km',R*arc(point(S),H))
    for name,p in [('20:00',S),('east15',ll(along(S,90,15*1.852/R)))]:
        for a in [67.5,56.25,45]:
            print(name,a,'Howland km, ship km, altitude km',*(round(x,3) for x in solve(H,a,p,75)))
    for b in [0,1,2,3,5,10]:
        for dip in [0,.5,1.]:
            print('B +/-',b,'dip',dip,'120 km margin',round(margin(120,b_err=b,dip=dip),7),
              'altitude floor',round(threshold(b_err=b,dip=dip),4))
    for h in [1,10,50,80,100,120,150,200,300]:
        print('altitude km',h,'max two-station surface separation km',round(2*R*acos(R/(R+h)),2))

