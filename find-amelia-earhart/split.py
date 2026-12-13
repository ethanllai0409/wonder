"""Upper bound on closest range divided by last-call range. See CLEARANCE.md."""
import numpy as np
from clearance import limits_for_path, model, fields, norm, W, P
import argparse,csv,time

def angle(a,b):
    return np.abs(np.arctan2(a[...,0]*b[...,1]-a[...,1]*b[...,0],(a*b).sum(axis=-1)))

def feasible(data,k):
    """Necessary tests for ratio >= k in each surviving cell."""
    c,h,theta,L,q,dc=data.T
    r=np.maximum(0,k*q*.998-dc-1e-6)
    ok=r<=np.minimum(c,h)
    if np.any(ok):
        x,y,p,b,m=c[ok],h[ok],theta[ok],L[ok],r[ok]
        arc=p-np.arccos(np.clip(m/x,0,1))-np.arccos(np.clip(m/y,0,1))
        around=np.sqrt(np.maximum(0,x*x-m*m))+np.sqrt(np.maximum(0,y*y-m*m))+arc*m
        # The chord condition was imposed when the cells were built.
        ok[ok]=(arc<=0)|(around<=b+1e-6)
    return ok

def sectors(a,dc,drift,e,v,t,E,U,north,dq,seed):
    """Rows are starting intervals; columns are possible radii at 20:13."""
    c=a.copy()
    d=norm(E)
    assert np.all(d>U)
    if north:
        assert np.all(E[:,1]+U<0)
        c[:,1]=abs(c[:,1])
    # Cover the complete annulus. Cull only using necessary conditions.
    lower=d-U-1e-6
    upper=np.minimum(d+U+1e-6,norm(a+drift*t)+(v+e)*t+dc+1.e-6)
    i,j=np.nonzero(np.arange(1+int(np.max(np.maximum(0,upper-lower))/dq))[None,:]*dq
                   <=(upper-lower)[:,None]+1e-6)
    l=lower[i]+dq*j
    q=np.minimum(l/1.006,300.)
    keep=norm(c)[i]+dc+1e-6>=.998*q*seed
    i,l,q=i[keep],l[keep],q[keep]
    h=l+dq
    r=np.clip(np.sqrt(d[i]**2-U[i]**2),l,h)
    beta=np.arccos(np.clip((r*r+d[i]**2-U[i]**2)/(2*r*d[i]),-1,1))+1e-7
    theta=np.maximum(0,angle(c,E)[i]-beta)
    cos=np.cos(np.maximum(0,angle(drift,E)[i]-beta))
    dot=norm(drift)[i]*(np.where(cos>0,h,l)*cos+dc)-(a*drift).sum(axis=-1)[i]
    sq=t*t*((v+e[i])**2-norm(drift)[i]**2)+2*t*dot
    L=np.sqrt(np.maximum(0,sq))+dc+dq+1.e-5
    x=norm(c)[i]
    ok=x*x+h*h-2*x*h*np.cos(theta)<=L*L+1.e-5
    return i[ok],np.stack([x[ok],h[ok],theta[ok],L[ok],q[ok],np.full(ok.sum(),dc)],axis=1)

def test(w,h,v=150,early=1122,end=1314.385,width=.25,sd=0,aim=0,north=True,dq=.25):
    s,a,b,dc,dg,ok,drift,e,_=limits_for_path(w,h,v,early,end,width,sd,aim)
    t=(1213-early)/60
    tau=(end-1213)/60
    E=b-drift*tau
    U=(v+e)*tau+dg+1e-6
    # Visit larger positive offsets first to get a pruning threshold.
    order=np.flatnonzero(ok)[::-1]
    best=0.
    result=None
    for j in range(0,len(order),64):
        ix=order[j:j+64]
        i,data=sectors(a[ix],dc,drift[ix],e[ix],v,t,E[ix],U[ix],north,dq,best)
        live=feasible(data,best)
        if not live.any():continue
        lo=best
        hi=max(2.,float(np.max((data[:,0]+dc+.001)/(.998*data[:,4]))))
        i,data=i[live],data[live]
        for _ in range(26):
            k=(lo+hi)/2
            live=feasible(data,k)
            if live.any():
                lo=k
                i,data=i[live],data[live]
            else:hi=k
        best=hi
        result=(best,s[ix[i[0]]],data[0,1]-dq)
    return result or ('empty',)*3

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--suite',choices=['quick','fine','stress'],default='quick')
    p.add_argument('--out',default='summary.csv')
    args=p.parse_args()
    data=model()
    cases=[(1000,150,1122,1314.385,0,0)]
    if args.suite!='quick':
        cases+=[(1000,v,1122,1314.385,0,0) for v in (135,140,145,155,160,165,170)]
        cases+=[(1000,150,t,1314.385,0,0) for t in (1130,1140,1150)]
    if args.suite=='stress':
        cases+=[(ft,150,1122,end,sd,aim) for ft in (1000,3000,8000)
            for end,sd,aim in [(1304,0,0),(1324,0,0),(1314.385,1,0),(1314.385,0,10),
                               (1314.385,1,10),(1314.385,0,0)] if (ft,end,sd,aim)!=(1000,1314.385,0,0)]
    with open(args.out,'w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('chart north ft v early end sd aim width upper s q_bin'.split())
        for ft,v,early,end,sd,aim in cases:
            w=fields(data,ft)
            for name,h in [('Williams',W),('Pink',P)]:
                for north in (True,False):
                    for width in ([1,.25,.0625] if args.suite!='stress' else [.125]):
                        t=time.monotonic()
                        out=test(w,h,v,early,end,width,sd,aim,north,width)
                        pre=[name,north,ft,v,early,end,sd,aim,width]
                        wr.writerow([*pre,*out])
                        print(pre,out,round(time.monotonic()-t,3),flush=True)
                        f.flush()

