"""Fit explicit three-leg paths in 20CRv3 weather. No claim of global optimality.
Inputs and interpretation in WIND.md. Run with --help for options.
"""
import argparse,csv,time
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import RegularGridInterpolator
from weather import H,G,geo,model,wind
from cone import L,AZ

def xy(a,r):
    return r*np.exp(1j*np.radians(a)) # north real, east imaginary

def arc_path(r,a,q,b,avoid,t):
    """From r at azimuth a to q>=r at azimuth b. Use the short way."""
    da=(b-a+180)%360-180
    turn=np.sign(da)*max(0,abs(da)-np.degrees(np.arccos(min(1,r/q)))) if avoid else 0.
    w=xy(a+turn,r)
    z=xy(b,q)
    s=abs(np.radians(turn))*r
    d=abs(w-z)
    dist=(s+d)*t
    return np.where(dist<s, xy(a+np.sign(turn)*np.degrees(dist/r),r),
                    w+(z-w)*np.maximum(0,dist-s)/max(d,1e-12))

def shape(params,k,mode,n):
    # q, u, p/q, early, middle, late, peak TAS
    q,u,h,c,a,b,_=params
    r=u*q
    t=np.linspace(0,1,n+1)
    leg1=arc_path(r,a,h*q,c,mode=='both',1-t)
    leg2=arc_path(r,a,q,b,mode!='sampled',t)
    leg3=xy(b,q)*(1-t)+xy(AZ,L)*t
    return np.array([leg1,leg2,leg3])

def fields(m,ft):
    """Pressure interpolation once for the whole experiment."""
    t,y,x=m.grid[0],m.grid[2],m.grid[3]
    vals=wind(m,t[:,None,None],x[None,None,:],y[None,:,None],ft)
    return RegularGridInterpolator((t,y,x),vals)

def segments(z):
    az=np.angle(z,deg=True)
    x,y,_=geo.fwd(np.full(z.shape,H[0]),np.full(z.shape,H[1]),az,1852*abs(z))
    f,b,d=geo.inv(x[:,:-1],y[:,:-1],x[:,1:],y[:,1:])
    bearing=np.radians(f+.5*((b-f)%360-180))
    return (x[:,:-1]+x[:,1:])/2+360,(y[:,:-1]+y[:,1:])/2,d/1852,np.sin(bearing),np.cos(bearing)

def solve(z,w,times,shift=(0.,0.),iterations=6,detail=False):
    """Iterate segment times and a constant true airspeed on each leg."""
    x,y,d,E,N=segments(z)
    duration=np.diff(times)[:,None]/60
    dt=np.ones_like(d)*duration/d.shape[-1]
    v=d.sum(axis=1,keepdims=True)/duration
    for _ in range(iterations):
        tm=np.asarray(times[:-1])[:,None]/60+dt.cumsum(axis=1)-.5*dt
        east,north,se,sn=np.moveaxis(w((tm,y,x)),-1,0)
        east=east+se*shift[0]
        north=north+sn*shift[1]
        along=E*east+N*north
        cross=N*east-E*north
        if np.any(v<abs(cross)+1): # initialize short legs conservatively
            v=np.maximum(v,np.max(abs(cross),axis=1,keepdims=True)+30)
        proj=np.sqrt(v*v-cross*cross)
        ground=np.maximum(5,proj+along)
        elapsed=d/ground
        total=elapsed.sum(axis=1,keepdims=True)
        dt=elapsed*duration/np.maximum(total,1e-10)
        deriv=(elapsed*v/(ground*proj)).sum(axis=1,keepdims=True)
        v=v+np.clip((total-duration)/np.maximum(deriv,1e-10),-40,40)
    if detail:
        assert np.max(abs(total-duration))*3600<.001, (total,duration)
        return v[:,0],d,dt,tm,east,north
    return v[:,0]

def fit(w,k,mode,half=30,times=(1095,1168,1213,1314),shift=(0.,0.),
        n=24,seed=0,first=1.):
    """Minimize the largest of three per-leg speeds with SLSQP.
    Parameter bounds restrict the route family. The last azimuth constraint
    makes the final chart segment radially nondecreasing.
    """
    low=[50,k,first,-90-half,0,90,80]
    high=[175,1.,1.5,-90+half,90,AZ+10,240]
    def inequality(p):
        z=shape(p,k,mode,n)
        return np.r_[p[-1]-solve(z,w,times,shift), L*np.cos(np.radians(AZ-p[5]))-p[0]]
    seeds=[[96.,k,first,-90+half,75,150,175],
           [112.,max(k,.68),max(first,1.05),-90+half*.8,87,145,195],
           [88.,1.,first,-90,45,135,200]]
    answer=minimize(lambda p:p[-1],seeds[seed],method='SLSQP',bounds=list(zip(low,high)),
        constraints=dict(type='ineq',fun=inequality),options=dict(ftol=1.e-7,maxiter=100,eps=1.e-5))
    p=answer.x
    z=shape(p,k,mode,512)
    v=solve(z,w,times,shift,iterations=12,detail=True)[0]
    return [*p,*v,float(max(v)),int(answer.success),answer.nit]

def run():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=24)
    ap.add_argument('--suite',choices=['quick','base','stress','clocks'],default='quick')
    ap.add_argument('--out',default='fits.csv')
    ap.add_argument('--seeds',type=int,default=1,choices=[1,2,3])
    args=ap.parse_args()
    data=model()
    with open(args.out,'w',newline='') as out:
        wr=csv.writer(out)
        wr.writerow('ft mode half k first early middle last end east north n seed q u h c a b coarse v1 v2 v3 peak success nit'.split())
        for ft in ([1000,3000,8000] if args.suite=='stress' else [1000]):
            w=fields(data,ft)
            for half in ([0,15,30,45,60] if args.suite=='base' else [30]):
                for mode in ['both','sampled']:
                    for k in ([1.,.9,.75,.5,.25] if args.suite=='base' else [1.,.75,.5]):
                        shifts=[(0.,0.)]
                        if args.suite=='stress':
                            shifts.extend([(np.cos(t),np.sin(t)) for t in np.arange(16)*np.pi/8])
                        clocks=[(1095,1168,1213,1314)]
                        if args.suite=='clocks':
                            clocks+=[(a,b,c,d) for a in [1095,1096] for b in [1163,1168,1170]
                                     for c in [1213,1216] for d in [1304,1314,1324] if (a,b,c,d)!=clocks[0]]
                        for times in clocks:
                            for shift in shifts:
                                for first in ([1.,1.1,1.25] if args.suite=='base' else [1.]):
                                    for seed in range(args.seeds):
                                        res=fit(w,k,mode,half,times,shift,args.n,seed,first)
                                        wr.writerow([ft,mode,half,k,first,*times,*shift,args.n,seed,*res])
                                        out.flush()
                                        if args.suite=='quick':
                                            print(mode,k,np.round(res,4),flush=True)
if __name__=='__main__':run()
