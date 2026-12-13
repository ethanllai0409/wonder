"""Outer bounds over a CONTINUUM of crossing positions and times.
The modeled domain and geometric allowances are in CORRIDOR.md.
"""
import csv,argparse,time
import numpy as np
from reach import bound,chart,fields,model,norm
from weather import geo
from bends import W
P=(-176.6167,.8067)
def sweep(w,h,early,v,sd,end,width,dt,low=-60.,high=150.,aim=0):
    edges=np.linspace(low,high,round((high-low)/width)+1)
    offset=.5*(edges[:-1]+edges[1:])
    x,y,_=geo.fwd(np.full_like(offset,h[0]),np.full_like(offset,h[1]),
                  np.full_like(offset,337.),1852*offset)
    points=chart(np.stack([x,y],axis=1))
    z=w.values
    maxwind=norm(abs(z[:,:,:,:2])+sd*z[:,:,:,2:]).max()
    assert maxwind<v
    # Dilation of chart velocities for trajectories confined to |lat|<=6.
    pad=.006*(v+maxwind)
    for s,C in zip(offset,points):
        out=bound(w,('sweep',s,early/60,v,0,0),end,dt,pad,sd,6,aim*1.006,
                  origin=C,cell=1.006*width/2,north=True)
        if out is None: continue
        upper,lower,err=out
        r=upper[1]/.998
        q=min(lower[3]/1.006,300.)
        yield s,r,q,r/q if q>0 else np.inf,err

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--width',type=float,default=2.)
    ap.add_argument('--dt',type=float,default=2.)
    ap.add_argument('--out',default='corridor.csv')
    ap.add_argument('--suite',choices=['test','base','times','weather'],default='test')
    args=ap.parse_args()
    assert abs(210/args.width-round(210/args.width))<1e-6
    data=model()
    cases=[(1122,150,0,1314.385,0,1000)]
    if args.suite=='base':
        cases=[(1122,v,0,1314.385,0,1000) for v in [135,140,145,150,155,160,165,170]]
    if args.suite=='times':
        cases=[(t,150,0,end,0,1000) for t in [1122,1130,1140,1150] for end in [1304,1314.385,1324]]
    if args.suite=='weather':
        cases=[(1122,150,sd,1314.385,aim,ft) for sd in (0,1) for aim in (0,10) for ft in (1000,3000,8000)]
    with open(args.out,'w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('chart early speed sd end aim ft width dt s upper lower ratio err'.split())
        for t,v,sd,end,aim,ft in cases:
            w=fields(data,ft)
            for name,h in [('Williams',W),('Pink',P)]:
                prefix=[name,t,v,sd,end,aim,ft,args.width,args.dt]
                begin=time.monotonic()
                rows=list(sweep(w,h,t,v,sd,end,args.width,args.dt,aim=aim))
                for r in rows:wr.writerow([*prefix,*r])
                if not rows:wr.writerow([*prefix,*['empty']*5])
                fp.flush()
                best=max(rows,key=lambda r:r[3]) if rows else []
                print(prefix,len(rows),np.round(best,4),round(time.monotonic()-begin,2),flush=True)
