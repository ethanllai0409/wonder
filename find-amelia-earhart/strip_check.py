"""Independent check on R213 via mandatory overlaps, no track sampling."""
import numpy as np
from pathlib import Path
import hashlib,subprocess
src=Path('atoll_z.npy')
if not src.exists():
    subprocess.run(['curl','-fsSL','--max-time','90','--max-filesize','8000000',
        'https://raw.githubusercontent.com/byrohan/wonder/6d0cb5211f2c8c3bc7f6f31076452cb9889599e5/find-amelia-earhart-olive/out/atoll_z.npy','-o',str(src)],check=True)
assert hashlib.sha256(src.read_bytes()).hexdigest()=='c4588a5bf3372a968d42a60ecec400eb1aa8dc41fc03f572b6ddbbeaaff03a50'
import math
z=np.rint(np.load('atoll_z.npy',allow_pickle=False)[70:240,95:165]*100)
L=200
W=5
def must(p,a,d,h):
    # Offsets p= coordinates of each bad pixel center relative to nominal runway center.
    # a from +x axis, h radians heading uncertainty. d = max error in x and y.
    x,y=p[...,0],p[...,1]
    c,s=np.cos(a),np.sin(a)
    A,B=np.abs(c),np.abs(s)
    D=np.hypot(x,y)
    slack=1.e-7
    return ((abs(x)+d+(L+W)*h+slack < 5+L*A+W*B)&
            (abs(y)+d+(L+W)*h+slack < 5+L*B+W*A)&
            (abs(c*x+s*y)+math.sqrt(2)*d+(D+5*math.sqrt(2))*h+slack < L+5*(A+B))&
            (abs(c*y-s*x)+math.sqrt(2)*d+(D+5*math.sqrt(2))*h+slack < W+5*(A+B)))
def sweep(level):
    good=z>=level
    h=math.pi/180
    d=5.
    offset=np.moveaxis(np.indices((55,55)),0,2)*10.-270
    rows=[]
    pts=np.argwhere(good)
    # All centers in the crop must be in some good cell. Check all neighbors
    # for guaranteed overlap. Using the array axes as (x,y) is a rotation/reflection.
    for i in range(90):
        a=(2*i+1)*h
        mask=must(offset,a,d,h)
        # Direct check for each required neighbor, padding crop with failures.
        live=pts.copy()
        for u,v in np.argwhere(mask)-27:
            p,q=(live+[u,v]).T
            live=live[(p>=0)&(q>=0)&(p<len(z))&(q<z.shape[1])&good[p%len(z),q%z.shape[1]]]
            if len(live)==0:break
        if len(live):rows.append(np.c_[live*10.,np.full(len(live),a)])
    if not rows:return
    cases=np.vstack(rows)
    bad=(np.argwhere(~np.pad(good,30))-30)*10.
    print(level,'0',len(cases),flush=True)
    unit=np.indices((2,2,2)).reshape(3,-1).T*2-1
    for step in range(1,16):
        h/=2
        d/=2
        cases=(cases[:,None,:]+unit*np.array([d,d,h])).reshape(-1,3)
        keep=[]
        for x,y,a in cases:
            p=bad-[x,y]
            p=p[(abs(p[:,0])<270)&(abs(p[:,1])<270)]
            if not must(p,a,d,h).any():keep.append((x,y,a))
        print(level,step,len(keep),flush=True)
        if not keep:return
        if len(keep)>5000:raise ValueError("inconclusive")
        for x,y,a in keep:
            p=bad-[x,y]
            if not must(p,a,0,0).any():
                witness(y+955,x+705,-np.degrees(a))
                return
        cases=np.array(keep)
    raise ValueError("inconclusive")
def witness(cx,cy,deg):
    x,y=np.indices(z.shape)
    p=np.stack([y*10+955-cx, x*10+705-cy],axis=-1)
    cells=must(p,np.deg2rad(deg-90),0,0)
    print(cx,cy,deg,cells.sum(),np.nanmin(z[cells]),np.isnan(z[cells]).sum(),flush=True)
if __name__=='__main__':
    witness(1260,1810,7.1875)
    witness(1336.25,1531.25,10.625)
    for L,level in [(150,-8),(150,-10),(200,-14),(200,-16),(250,-24),(250,-26)]:
        print("length",2*L,"height",level)
        sweep(level)




