"""Try to beat the two-call exclusion using explicit geodesic paths.
A feasible example only. Also test speed thresholds in the projection method.
"""
import numpy as np
from pair_gate import gate,u
from tide_gate import tide,wind_model,model,G,H,geo,chart,norm
from reach import SCALE
from scipy.optimize import minimize
import csv

def endpoints(p,bearing,left,frac):
    # Scale P along the chosen chart ray. Solve for WGS84 radii.
    x=np.asarray(H)+p*u(left)/SCALE
    for _ in range(4):
        d=geo.inv(*H,*x)[2]/1852
        x=np.asarray(H)+(x-H)*(p/d)
    y=geo.fwd(*H,bearing,p*1852/frac)[:2]
    return np.array([x,y,G])

def speeds(w,xy,end,start=1095,last=1213,num=64):
    # Constant ground speed within each leg. Each follows its geodesic.
    # Return the largest required true airspeed at samples including ends.
    x,y=xy.T
    azi,_,length=geo.inv(x[:-1],y[:-1],x[1:],y[1:])
    s=np.linspace(0.,1.,num+1)[None,:]
    t=np.array([start,last,end])[:,None]
    d=length[:,None]*s
    a,b,c=geo.fwd(*(np.broadcast_to(q[:,None],d.shape) for q in (x[:-1],y[:-1],azi)),d)
    h=np.radians(c+180)
    gust=w(((t[:-1]+np.diff(t,axis=0)*s)/60,b,a%360))[...,:2]
    ground=length[:,None]/1852*60/np.diff(t,axis=0)
    return np.hypot(ground*np.sin(h)-gust[...,0],ground*np.cos(h)-gust[...,1]).max(axis=1)
def fit(w,end,left,frac):
    def feasible(x):
        p,b,v=x
        xy=endpoints(p,b,left,frac)
        return v-speeds(w,xy,end)
    opt=minimize(lambda x:x[2],[233,169,160],constraints=[dict(type='ineq',fun=feasible)],
        bounds=[(80,300),(130,200),(90,220)],method='SLSQP',options={'ftol':1e-8,'maxiter':200})
    assert min(feasible(opt.x))>-1e-4,opt
    p,b,v=opt.x
    xy=endpoints(p,b,left,frac)
    assert abs(geo.inv(*H,*xy[0])[2]/1852-p)<1e-6
    assert abs(geo.inv(*H,*xy[1])[2]/1852-p/frac)<1e-6
    return [p,b,v,*speeds(w,xy,end,num=8192),*xy[:2].ravel()]

def threshold(f,end,left,frac,dt=1):
    lo,hi=90.,220.
    for _ in range(14):
        v=(lo+hi)/2
        if gate(f,end,v,step=dt,left=left,fraction=frac)<0:lo=v
        else:hi=v
    return lo

if __name__=='__main__':
    t,z=tide()
    data=model()
    with open('pair_checks.csv','w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('ft level left frac excluded p bearing coarse v1 v2 lonP latP lonQ latQ'.split())
        for ft in (1000,3000,8000):
            f=wind_model(data,ft)
            for level,left,frac in [(-160,240,1),(-160,235,1),(-160,240,.9),(-140,240,1),(-100,240,1),(20,240,1)]:
                end=np.interp(level,z,t)
                lo=threshold(f,end,left,frac)
                out=fit(f[0],end,left+.001,frac+.0001)
                assert lo<max(out[3:5])
                row=[ft,level,left,frac,lo,*out]
                wr.writerow(row)
                print(np.round(row[:9],5),flush=True)
                fp.flush()


