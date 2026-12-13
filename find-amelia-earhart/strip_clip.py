import numpy as np
def clip(poly,j,x,sign):
    new=[]
    for a,b in zip(poly,poly[1:]+poly[:1]):
        ok=sign*(a[j]-x)>=0
        if ok:new.append(a)
        if ok!=(sign*(b[j]-x)>=0):new.append(a+(b-a)*(x-a[j])/(b[j]-a[j]))
    return new
def check(X,Y,d,L):
    a=np.deg2rad(d)
    c,s=np.cos(a),np.sin(a)
    poly=[np.array([X+i*s+j*c,Y-i*c+j*s]) for i,j in [(-L,-5),(L,-5),(L,5),(-L,5)]]
    z=np.load('atoll_z.npy',allow_pickle=False)
    areas=[]
    for i in range(70,240):
        for j in range(95,165):
            P=poly
            for k,x in enumerate([10*j,10*i]):
                P=clip(clip(P,k,x,1),k,x+10,-1)
            val=abs(sum(b[0]*e[1]-b[1]*e[0] for b,e in zip(P,P[1:]+P[:1])))/2
            if val>1e-7:areas.append((val,z[i,j]))
    arr=np.array(areas)
    print(len(areas),arr[:,0].sum(),arr[:,0].min(),np.nanmin(arr[:,1]),np.isnan(arr[:,1]).sum())
    assert abs(arr[:,0].sum()-20*L)<1.e-4
for a in [(1368.75,1358.75,10.25,150),(1261.25,1808.75,7.75,200),(1246.5625,1847.8125,7.1875,250),(1260,1810,7.1875,200),(1336.25,1531.25,10.625,200)]:check(*a)

