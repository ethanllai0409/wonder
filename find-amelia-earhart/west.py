"""Flat-chart reachability through three calls. See WEST.md.
No assumption about the route before 1815 GMT or a crossing of a line.
"""
from math import acos, sqrt, degrees
from cone import AZ, L, START, LAST

def chord(x,u):
    """Angle from a unit circle to radius u with chord at most x, or -inf."""
    if x<1-u-1.e-12: return -float('inf')
    return degrees(acos(max(-1,min(1,(1+u*u-x*x)/(2*u)))))

def feasibility(v,k,half=45,end=1314,continuous=False,early=1095,
                start=START,last=LAST,both=False,aim=0.,limit=1e-7):
    """Return True and a witness, False and None, or None if unresolved.
    Early position in sector 270 +/- half degrees. Its radius must be
    >= q. Set both=True with continuous=True to enforce a closest pass.
    """
    F=v*(start-early)/60
    S=v*(last-start)/60
    T=v*(end-last)/60+aim
    assert 0<T<L and F>0 and S>0 and 0<k<=1 and 0<=half<=90
    # At fixed starting radius u<=1, increasing the outer radius z>=1
    # never decreases the distance (chord or arc plus tangent).
    # Thus p=q is the favorable limit for a stable early range ordering.
    def inbound(x,u):
        return outbound(x,u) if both else chord(x,u)
    def outbound(x,u):
        if x<1-u-1e-12:return -float('inf')
        if continuous and x>=sqrt(1-u*u):
            return min(180.,degrees(acos(u)+(x-sqrt(1-u*u))/u))
        return chord(x,u)
    def final(q):
        return degrees(acos(max(-1,min(1,(q*q+L*L-T*T)/(2*L*q)))))
    # Northern directions -90..90, west sector -90-half..-90+half.
    # G's forward edge can be reached from either side of the compass.
    def meet(c,d):
        if c<0 or d<0:return None
        if d>=270-AZ:return -90.
        lo=max(-90.,AZ-d)
        hi=min(90.,-90+half+c)
        if lo<=hi:return lo
        return None
    # Upper angles for cells. Both travel budgets /q peak at qlo.
    # Maximize each angular allowance separately over the cell.
    stack=[(L-T,sqrt(L*L-T*T),k,1.)]
    unknown=False
    while stack:
        q0,q1,u0,u1=stack.pop()
        x=F/q0
        u=max(u0,min(u1,sqrt(max(0,1-x*x))))
        c=inbound(x,u)
        y=S/q0
        w=max(u0,min(u1,sqrt(max(0,1-y*y))))
        d=outbound(y,w)+final(q1)
        if meet(c+1e-10,d+1e-10) is None:continue
        q=(q0+q1)/2
        for qi in (q,q0,q1):
            for ui in (u0,u1,(u0+u1)/2,u,w):
                theta=meet(inbound(F/qi,ui),outbound(S/qi,ui)+final(qi))
                if theta is not None:
                    return True,(qi,ui,theta)
        if max(q1-q0,(u1-u0)*q1)<limit:
            unknown=True
            continue
        if q1-q0>(u1-u0)*q1:
            stack.extend([(q,q1,u0,u1),(q0,q,u0,u1)])
        else:
            m=(u0+u1)/2
            stack.extend([(q0,q1,m,u1),(q0,q1,u0,m)])
    return (None if unknown else False),None

def cap(k,**kw):
    lo,hi=100.,min(195.,.999*60*(L-kw.get('aim',0))/(kw.get('end',1314)-kw.get('last',LAST)))
    assert feasibility(lo,k,**kw)[0] is False
    assert feasibility(hi,k,**kw)[0] is True
    for _ in range(18):
        v=(lo+hi)/2
        ok,pt=feasibility(v,k,**kw)
        if ok is None: raise ValueError((v,k,kw))
        if ok:hi=v
        else:lo=v
    return lo,hi,feasibility(hi,k,**kw)[1]

if __name__=='__main__':
    for mode in ("sampled","after","both"):
        for half in (0,15,30,45,60,90):
            for k in (1.,.9,.75,.5,.25,.1):
                a,b,w=cap(k,half=half,continuous=mode!="sampled",both=mode=="both")
                print(mode,half,k,round(a,5),
                      round(b,5),[round(x,4) for x in w])



