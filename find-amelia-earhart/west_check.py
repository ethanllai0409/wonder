"""Validate west.py witnesses and measure sensitivity to clock, aim and sector."""
import math as m
from west import cap,feasibility,AZ,L,START,LAST

def distance(r,q,angle,outside):
    t=m.radians(abs(angle)%360)
    t=min(t,2*m.pi-t)
    # Direct line distance and minimum radial clearance from first endpoint
    x=q*m.cos(t)-r
    y=q*m.sin(t)
    d=m.hypot(x,y)
    if not outside or x>=0:return d
    return m.sqrt(q*q-r*r)+r*(t-m.acos(r/q))

def witness(v,pt,half,k,mode,early=1095,start=START,last=LAST,end=1314,aim=0):
    q,u,a=pt
    assert k<=u<=1 and -90<=a<=90
    # Select the closest early western point and the closest admissible
    # azimuth of the last call to a. Compute distance on all legs.
    p=max(-90-half,min(-90+half,a))
    center=AZ-360 if a<AZ-180 else AZ
    T=v*(end-last)/60+aim
    bmax=m.degrees(m.acos(min(1,(L*L+q*q-T*T)/(2*L*q))))
    b=max(center-bmax,min(center+bmax,a))
    r=u*q
    d1=distance(r,q,a-p,mode=='both')
    d2=distance(r,q,b-a,mode!='sampled')
    d3=distance(q,L,b-center,False)-aim
    assert q<=L*m.cos(m.radians(b-center))+1.e-6
    speeds=[d1*60/(start-early),d2*60/(last-start),d3*60/(end-last)]
    assert max(speeds)<v+1.e-5,(pt,speeds)
    return (q,r,p,a,b,*speeds)

if __name__=='__main__':
    import csv
    with open('witnesses.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['mode','half_deg','k','early','start','last','end','aim_nm',
                    'lower','upper','q','r','early_az','start_az','last_az','v1','v2','v3'])
        for mode in ('sampled','after','both'):
            for half in (0,15,30,45,60,90):
                for k in (1.,.9,.75,.5,.25,.1):
                    cases=[{}]
                    if half==30 and k in (1.,.75,.5):
                        cases.extend([dict(early=1096),dict(start=1163),dict(start=1170),
                                      dict(last=1216),dict(aim=10),dict(end=1304),dict(end=1324)])
                    for edits in cases:
                        kw=dict(early=1095,start=1168,last=1213,end=1314,aim=0)
                        kw.update(edits)
                        lo,hi,pt=cap(k,half=half,continuous=mode!='sampled',both=mode=='both',**kw)
                        path=witness(hi,pt,half,k,mode,**kw)
                        assert hi-lo<.0005
                        w.writerow([mode,half,k,*kw.values(),*map(lambda x:round(x,6),(lo,hi,*path))])
                        print(mode,half,k,edits,round(hi,3),flush=True)
