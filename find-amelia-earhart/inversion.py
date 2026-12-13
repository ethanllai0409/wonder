"""R229 and R231. Negative residual excludes a route by that deadline."""
from tide_gate import *
from bends import timing

t,z=tide()
f=wind_model(model())
print("Radius, excluded level mm, residual, arrival and level at two resolutions")
for r,e in zip((0,10,25,50,75,100,125,150),
               (1309.896,1308.139,1305.697,1302.182,1299.35,1297.299,1296.029,1295.541)):
    a=np.arctan((155-r)/326)
    n=np.array([-np.sin(a),np.cos(a)])
    delta=span(f,1168,e,150,n,0)+1.006*r*np.sin(a)
    assert delta<0
    x=geo.fwd(*H,89.9,r*1852)[:2]
    assert x[1]>=H[1]-1e-8
    b,_,d=geo.inv(*x,*G)
    i,j,k=geo.fwd(*x,b,d/2)
    path=(x,b,d/3704,(i,j),k+180,d/3704,d/1852)
    out=[]
    for count in (256,2048):
        end=timing(path,1168/60,150,f[0],n=count)[1][-1]
        out.extend([end,np.interp(end,t,z)])
    print(r,round(np.interp(e,t,z),4),round(delta,5),np.round(out,5))
    assert abs(out[1]-out[3])<.001


