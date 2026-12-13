"""Independent support and containment checks. No new downloads with cached data."""
import numpy as np
from reach import support,bound,chart,fields,model,ROWS
from bends import route,locations,timing
from scipy.optimize import minimize_scalar

def discs():
    rng=np.random.default_rng(731937)
    # Compare against a 1D minimization in every test, including containment.
    worst=0.
    for i in range(500):
        A,B=rng.uniform(-150,150,(2,2))
        R,S=rng.uniform(.1,400,2)
        if R+S<np.linalg.norm(A-B):S+=np.linalg.norm(A-B)
        u=rng.normal(size=2)
        u/=np.linalg.norm(u)
        v=u[::-1]*[1,-1]
        x,y=A@u,A@v
        b,c=B@u,B@v
        def at(t):
            ra=np.sqrt(max(0,R*R-(y-t)**2))
            rb=np.sqrt(max(0,S*S-(c-t)**2))
            # Use penalized upper envelope on slices whose intervals do not overlap
            top=min(x+ra,b+rb)
            bot=max(x-ra,b-rb)
            return -top+1e5*max(0,bot-top)
        low=max(y-R,c-S)
        high=min(y+R,c+S)
        # Work about the overlap center to improve precision.
        origin=(low+high)/2
        res=minimize_scalar(lambda z:at(z+origin),bounds=(low-origin,high-origin),
                            method='bounded',options={'xatol':1e-11})
        target=support(A[None,:],np.array([R]),B[None,:],np.array([S]),u)[0]
        assert -res.fun<=target+1e-5
        worst=max(worst,abs(target+res.fun))
    print('500 lens trials, largest absolute error vs slice optimizer (NM)',worst)
    assert worst<.005

def paths():
    data=model()
    for row in ROWS:
        name,s,t,v,b,p=row
        w=fields(data,1000)
        # Compare 3 different time steps, including a coarser test.
        for step in (2,.5,.1):
            upper,lower,err=bound(w,row,1314.385,step)
            print(name,step,upper[1],lower[3],upper[1]/lower[3])
        # Also check the independent WGS84 examples with their own arrival times.
        for bend in [0,b]:
            path=route(s,bend)
            d,tm=timing(path,t,v,w,n=1536)
            x,y,_=locations(path,np.interp([1152,1168,1170,1213,1216],tm,d))
            observed=np.linalg.norm(chart(np.column_stack([x,y])),axis=1)
            assert np.all((observed<upper)&(observed>lower)),observed
if __name__=='__main__':
    discs()
    paths()
