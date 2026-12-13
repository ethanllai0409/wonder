"""Check explicit examples and the geometry used for exclusions."""
from pair_check import *
from tide_gate import clip
from coupled import nearest
from scipy.optimize import minimize_scalar

def lipschitz(w):
    # Vector wind variation per hour and per degree. Derivatives of the
    # interpolant within each cell are convex combinations of differences.
    return np.array([norm(np.diff(w.values[...,:2],axis=i)).max()/step
                     for i,step in enumerate((3,1,1))])

def verify(row,m):
    ft,level,left,frac,excluded,p,b,coarse,v1,v2,l1,a1,l2,a2=map(float,row)
    w=wind_model(m,int(ft))[0]
    t,z=tide()
    end=np.interp(level,z,t)
    xy=np.array([[l1,a1],[l2,a2],G])
    A,B=xy[:2]
    az=np.degrees(np.arctan2(*chart(A)))%360
    assert left<az<300
    ratio=geo.inv(*H,*A)[2]/geo.inv(*H,*B)[2]
    assert ratio>frac
    n=16384
    # Check independently through subsegment inverse geodesics, using
    # their start bearings at the left endpoint. Include continuous error.
    peak=[]
    Lt,Ly,Lx=lipschitz(w)
    for P,Q,t0,t1 in zip(xy[:-1],xy[1:],[1095,1213],[1213,end]):
        path=np.array([P,*geo.npts(*P,*Q,n-1),Q])
        x,y=path.T
        h,_,d=geo.inv(x[:-1],y[:-1],x[1:],y[1:])
        assert max(abs(y))<5.99 and min(x%360)>174.01 and max(x%360)<190.99
        dt=(t1-t0)/60/n
        v=d/1852/dt
        assert v.max()*dt<.1 and np.ptp(v)<1e-5
        u,wv=w((t0/60+np.arange(n)*dt,y[:-1],x[:-1]%360))[:,:2].T
        speed=np.hypot(v*np.sin(np.radians(h))-u,v*np.cos(np.radians(h))-wv)
        # Both angle coordinate rates <= Vg/59 degrees per hour. The
        # geodesic azimuth rate is at most the absolute longitude rate.
        L=Lt+(Lx+Ly+v.max()*np.pi/180)*v.max()/59
        peak.append(speed.max()+L*dt+1e-4)
    assert max(peak)>excluded and max(peak)>=max(v1,v2)-1e-5
    return az,ratio,max(peak)

def check_disc():
    rng=np.random.default_rng(20260702)
    errors=[]
    for _ in range(600):
        B=np.array([rng.uniform(200,400),0.])
        g=rng.uniform(30,B[0]-1)
        h=rng.uniform(2,150)
        C=B+u(rng.uniform(0,360))*rng.uniform(0,h+g)
        val=nearest(B,g,C[None,:],h)[0]
        # One-dimensional search in coordinates along the common line.
        v=(C-B)/norm(C-B)
        a,b=B@v,B@np.array([-v[1],v[0]])
        c=C@v
        def obj(x):
            y=min(np.sqrt(max(0,g*g-(x-a)**2)),np.sqrt(max(0,h*h-(x-c)**2)))
            return np.hypot(x,max(0,abs(b)-y))
        l,r=max(a-g,c-h),min(a+g,c+h)
        # Golden section via scipy plus boundary checks.
        res=minimize_scalar(obj,method='bounded',bounds=(l,r),options={'xatol':1e-12})
        ref=min(res.fun,obj(l),obj(r))
        errors.append(ref-val)
    assert min(errors)>-1.e-6 and max(errors)<.001,(min(errors),max(errors))
    print('600 disc checks, signed difference range',min(errors),max(errors))

def check_cap():
    rng=np.random.default_rng(20260702)
    C=rng.uniform(-600,600,(1500,2))
    r=rng.uniform(1,500,len(C))
    N=u(292)
    k=C@N+r*rng.uniform(-1.5,.999,len(C))
    lo,hi=clip(C,r,N,k)
    count=0
    for theta in np.arange(0,360,.5):
        p=C+r[:,None]*u(theta)
        ok=p@N>=k
        count+=sum(ok)
        assert (p[ok]>=lo[ok]).all() and (p[ok]<=hi[ok]).all()
    print('cap boundary samples included',count)

if __name__=='__main__':
    check_cap()
    check_disc()
    m=model()
    with open('pair_checks.csv') as fp:
        rows=csv.reader(fp)
        next(rows)
        for row in rows:
            az,r,v=verify(row,m)
            print(*row[:4],'excluded through',round(float(row[4]),5),'az, p/q, upper',az,r,round(v,5))

