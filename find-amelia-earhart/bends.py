"""Additional late-call predictions for R189 and R197. No upstream code run.
Track each leg with the WGS84 forward geodesic and midpoint time steps.
"""
import numpy as np
from weather import H,G,geo,model
from wind_paths import fields
from scipy.optimize import minimize_scalar
from csv import writer

B=(-176.478274,.195536)
W=(-176-43/60,49/60)
ROWS=[('R189',60.81065067,18.945627,147.5043,6,123.68),
      ('R197',47.978072881362,18.99712,142.632,8,123.80)]
def move(p,a,d):
    return geo.fwd(*p,a,1852*d)[:2]

def route(offset,bend,length=100):
    p=move(W,337.,offset)
    az,_,total=geo.inv(*p,*G)
    turn=move(p,az+bend,length)
    heading,_,rem=geo.inv(*turn,*G)
    return p,az+bend,length,turn,heading,rem/1852,total/1852

def locations(path,d):
    p,a,l,q,b,rem,_=path
    d=np.asarray(d)
    v=np.where(d<=l,0,1)
    x,y,back=geo.fwd(np.take([p[0],q[0]],v),np.take([p[1],q[1]],v),
                       np.take([a,b],v),np.where(v,d-l,d)*1852)
    return x,y,np.radians(back+180)

def radial(path,d,point=H):
    x,y,_=locations(path,d)
    az,_,r=geo.inv(np.full_like(x,point[0]),np.full_like(y,point[1]),x,y)
    return np.asarray(r)/1852,np.asarray(az)%360

def near(path,pt):
    l=path[2]
    def dist(s):return float(radial(path,np.array([s]),pt)[0][0])
    trials=[minimize_scalar(dist,bounds=b,method='bounded') for b in [(0,l),(l,l+path[5])]]
    res=min(trials,key=lambda trial:trial.fun)
    return res.x,res.fun

def timing(path,t0,speed,w,shift=(0,0),n=384):
    l=path[2]
    d=np.r_[np.linspace(0,l,n+1),l+np.linspace(0,path[5],3*n+1)[1:]]
    x,y,h=locations(path,(d[1:]+d[:-1])/2)
    dt=np.diff(d)/speed
    for i in range(6):
        t=t0+np.cumsum(dt)-dt/2
        u,v,du,dv=w((t,y,x+360)).T
        u,v=u+shift[0]*du,v+shift[1]*dv
        along=u*np.sin(h)+v*np.cos(h)
        cross=u*np.cos(h)-v*np.sin(h)
        new=np.diff(d)/(np.sqrt(speed**2-cross**2)+along)
        err=max(abs(np.cumsum(new-dt)))
        dt=new
    assert err<1e-8
    return d,60*(t0+np.r_[0,np.cumsum(dt)])

def loss(r):
    # R97 proxy, no extrapolation below 20 NM
    return np.interp(r,[20,60,100,150,200,250],[0,11,18,25,31,37])

def run():
    data=model()
    with open('bends.csv','w',newline='') as fp:
        out=writer(fp)
        out.writerow('row bend ft de dn n nearH timeH nearB timeB arrival extra p r1912 r1928 r1930 r2013 r2016 az1928 ratio loss'.split())
        for name,s,t,v,b,p in ROWS:
            for bend in [0,b]:
                path=route(s,bend)
                dh,rh=near(path,H)
                db,rb=near(path,B)
                for ft in (1000,3000,8000):
                    w=fields(data,ft)
                    for angle in [None,*np.arange(32)*np.pi/16]:
                        shift=(0.,0.) if angle is None else (np.cos(angle),np.sin(angle))
                        for n in ([32,384,1536] if angle is None else [384]):
                            d,tm=timing(path,t,v,w,shift,n)
                            tt=[1152,1168,1170,1213,1216]
                            r,az=radial(path,np.interp(tt,tm,d))
                            row=[name,bend,ft,*shift,n,rh,np.interp(dh,d,tm),rb,
                                 np.interp(db,d,tm),tm[-1],path[2]+path[5]-path[-1],p,
                                 *r,az[1],r[1]/r[3],loss(r[3])-loss(r[1])]
                            out.writerow(row)
                            if angle is None and ft==1000 and n==384:
                                print(name,np.round(row[1:],4))
if __name__=='__main__':run()
