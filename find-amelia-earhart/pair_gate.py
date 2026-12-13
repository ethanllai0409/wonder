"""Two-time support inequality. See TIDE_GATE.md."""
import numpy as np
from tide_gate import wind_model,model,clip,chart,norm,windbox,tide,G
import csv
def u(a):return np.array([np.sin(np.radians(a)),np.cos(np.radians(a))])
def gate(f,end,v=150,aim=0.,step=1.,start=1095,last=1213,ang=292,m=169,
         left=240,right=300,fraction=1.,passes=7,receiver=0):
    """Upper bound on n.P-k*m.Q plus allowance.
    P,Q chart vectors, n,m fixed unit vectors.
    """
    w,sd=f
    assert left<=ang<=right and max(ang-left,right-ang)<90
    assert start<last<end
    n=u(ang)
    co=min(n@u(left),n@u(right))
    k=co*.998/1.006*fraction
    r=n-k*u(m)
    # n.P - k*m.Q >= -slack by the triangle inequality
    slack=co*.998*receiver*(1+fraction)
    def grid(t,h):return np.linspace(t,h,1+int(np.ceil((h-t)/step)))
    g=grid(start,last)
    split=len(g)-1
    t=np.r_[g,grid(last,end)[1:]]
    dt=np.diff(t)/60
    D=chart(G)
    z=w.values
    a=np.tile((z[...,:2]-sd*z[...,2:]).min(axis=(0,1,2)),(len(dt),1))
    b=np.tile((z[...,:2]+sd*z[...,2:]).max(axis=(0,1,2)),(len(dt),1))
    vmax=norm(np.maximum(abs(a),abs(b))).max()
    assert vmax<v
    speed=v+.006*(v+vmax)
    target=aim*1.006+1e-5
    def integrate(x):return np.cumsum(x[::-1],axis=0)[::-1]
    def gain(n):return dt*(speed*norm(n)-(np.where(n>0,a,b)@n))
    bounds=[]
    for _ in range(passes+1):
        first=gain(n)[:split]
        second=gain(r)[split:]
        high=r@D+target*norm(r)+first.sum()+second.sum()+slack+1e-5
        bounds.append(high)
        if high<0 or len(bounds)>passes:break
        mid=(a+b)/2
        C=D-integrate(mid*dt[:,None])
        radius=target+integrate((speed+norm(b-a)/2)*dt)
        # Before Q, use n.P >= k*norm(Q)-slack and the last backward disc.
        # After Q, r.Q >= -slack-first.sum().
        q=max(0.,norm(C[split])-radius[split])
        threshold=k*q-slack-np.cumsum(first)
        late=(-slack-first.sum()-np.cumsum(second))/norm(r)
        lo,hi=clip(C[:split],radius[:split],n,threshold)
        l,h=clip(C[split:],radius[split:],r/norm(r),late)
        a,b=windbox(w,np.vstack([lo,l]),np.vstack([hi,h]),t[:-1],t[1:],sd)
    return min(bounds)
if __name__=='__main__':
    t,z=tide()
    data=model()
    with open('pair.csv','w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('ft sd speed aim level step left start fraction receiver upper'.split())
        for ft,sd in [(1000,0),(3000,0),(8000,0),(0,0),(1000,1),(0,1)]:
            f=wind_model(data,ft,sd)
            for v in [140,145,150,155,160]:
                variants=[(0,-160,1,240,1095,1,0)]
                if v==150:
                    variants+=[(0,-160,h,240,1095,1,0) for h in (2.,.5,.125)]
                    variants+=[(0,-160,1,a,1095,1,0) for a in (235,245,250,255)]
                    variants+=[(2,-160,1,240,1095,1,d) for d in (0,2,5)]
                    variants+=[(0,-160,1,240,1096,1,0),(0,-160,1,240,1095,.9,0)]
                    variants+=[(0,y,1,240,1095,1,0) for y in (-140,-120,-100,20)]
                for aim,y,step,left,start,fraction,receiver in variants:
                    end=np.interp(y,z,t)
                    out=gate(f,end,v,aim,step,start,left=left,fraction=fraction,receiver=receiver)
                    row=[ft,sd,v,aim,y,step,left,start,fraction,receiver,out]
                    wr.writerow(row)
                    if v==150:print(np.round(row,4),flush=True)
                    fp.flush()

