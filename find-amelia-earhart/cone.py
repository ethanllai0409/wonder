"""Conditional 1928 GMT bearing envelope. Python 3, no dependencies.
All times in minutes after 0000 GMT July 2, all distances nautical miles.
Use an azimuthal equidistant chart about Howland, with WGS84 polar data.
"""
from math import acos, asin, cos, sin, sqrt, radians, degrees, pi, hypot, log10
import heapq
L = 349.33509392664826
AZ = 159.1392994523227
START = 19*60+28
LAST = 20*60+13

def swing(x,k,continuous=True):
    """Maximum angular sweep between calls. x = available distance / last radius.
    Pick r/q in [k,1]. Continuous means stay outside the first radius r.
    Return angle in radians and a maximizing r/q.
    """
    if not 0 < k <= 1: raise ValueError('k must be in (0,1]')
    tangent = sqrt(max(0,1-k*k))
    if x < tangent:
        return asin(x),sqrt(1-x*x)
    if continuous:
        return min(pi, acos(k)+(x-tangent)/k),k
    return acos(max(-1,min(1,(1+k*k-x*x)/(2*k)))),k

def cone(speed,end,k=1.,continuous=True,start=START,last=LAST,
         eps=1e-7,L=L,extra=0.):
    """Bracket largest possible angular separation in degrees.
    extra permits an endpoint anywhere within a disc about Gardner.
    """
    S=speed*(last-start)/60
    T=speed*(end-last)/60 + extra
    if not (S>0 and 0<T<L): raise ValueError('check times and cap')
    def a(q): return swing(S/q,k,continuous)[0]
    def b(q): return acos(min(1,max(-1,(q*q+L*L-T*T)/(2*q*L))))
    # Beyond the tangent q both terms are nonincreasing. Below it
    # a is nonincreasing and b is nondecreasing. Endpoints bound each cell.
    low,high=L-T,sqrt(L*L-T*T)
    heap=[]
    best,qbest=-1,None
    def add(l,h):
        nonlocal best,qbest
        upper=min(pi,a(l)+b(h))
        for q in [l,h]:
            test=min(pi,a(q)+b(q))
            if test>best: best,qbest=test,q
        heapq.heappush(heap,(-upper,l,h))
    add(low,high)
    while -heap[0][0]-best>radians(eps):
        _,l,h=heapq.heappop(heap)
        m=(l+h)/2
        add(l,m)
        add(m,h)
    q=qbest
    r=swing(S/q,k,continuous)[1]*q
    return dict(lower=degrees(best),upper=degrees(-heap[0][0]),r=r,q=q,
                first=degrees(a(q)),second=degrees(b(q)))

def threshold(angle,end,k=1.,continuous=True,**kw):
    """Bracket minimum cap to 0.001 kt, allowing float roundoff."""
    lo=0
    hi=60*(L-kw.get('extra',0))/(end-kw.get('last',LAST))*(1-1e-9)
    for _ in range(22):
        v=(lo+hi)/2
        test=cone(v,end,k,continuous,eps=1e-5,**kw)
        if test['upper'] < angle: lo=v
        elif test['lower'] >= angle: hi=v
        else: # widen the bracket by a small velocity tolerance and verify
            if (cone(v-.0004,end,k,continuous,**kw)['upper'] < angle
                and cone(v+.0004,end,k,continuous,**kw)['lower'] >= angle):
                return v-.0004,v+.0004
            raise ArithmeticError('tighten angular tolerance')
    return lo,hi

if __name__=='__main__':
    for end in [1270,1290,1314]:
        for k in (1,.9,.75,.5,.25):
            print('deadline %02d%02d  min ratio %4.2f' % (end//60,end%60,k))
            for cont in [True,False]:
                p=cone(150,end,k,cont,eps=.00001)
                caps=[threshold(angle,end,k,cont)[1] for angle in [AZ-90,AZ,337-AZ]]
                print('outside' if cont else 'sampled', 'angle %.3f, r %.2f q %.2f'%
                      (p['upper'],p['r'],p['q']), 'E N 337 caps',*(round(x,3) for x in caps))
