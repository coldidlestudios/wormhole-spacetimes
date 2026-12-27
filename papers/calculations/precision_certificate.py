"""A reproducible rational enclosure for the one-pilot minimax threshold.
No NumPy or transcendental evaluations. P is the stated decimal input.
"""
from fractions import Fraction as Q
from functools import lru_cache


N=115
P=Q("0.020329134083259325")
r=1-P
target=Q(1,2)
g=P/(2-P)*(1-r**(2*N))
a2=P**2*r
unit=10**21
stop=Q(4,10**6)


def gram():
    # B_ij = r^|i-j| g_(N-max(i,j)), tabulated with downward rounding.
    powers=[int(unit*r**k) for k in range(N)]
    diag=[int(unit*P/(2-P)*(1-r**(2*(N-i)))) for i in range(N)]
    return [[diag[max(i,j)]*powers[abs(i-j)]//unit for j in range(N)] for i in range(N)]


B=gram()


@lru_cache(None)
def level(x):
    """Lower and upper bounds on Lambda at x=sin^2(d/2)."""
    assert 0<=x<=stop
    c=1-2*x
    poly=[Q(1),c]
    for _ in range(2,N):
        poly.append(2*c*poly[-1]-poly[-2])
    cosines=[int(unit*t) for t in poly]
    assert min(cosines)>0
    C=[[bij*cosines[abs(i-j)]//unit for j,bij in enumerate(row)] for i,row in enumerate(B)]
    # Each true entry times unit is between C_ij and C_ij+5.
    # Three floors for B cost less than 3 ticks. Two more for C cost less
    # than 2. All factors are in [0,1].
    v=[(N-i)*unit for i in range(N)]
    for _ in range(34):
        y=[sum(z*w for z,w in zip(row,v)) for row in C]
        mx=max(y)
        v=[(z*unit)//mx for z in y]
    assert min(v)>0
    y=[sum(z*w for z,w in zip(row,v)) for row in C]
    extra=5*sum(v)
    lo=min(Q(z,unit*w) for z,w in zip(y,v))
    hi=max(Q(z+extra,unit*w) for z,w in zip(y,v))
    assert hi-lo<Q(1,10**11) and lo>g
    return lo,hi


def eta(b):
    return (b-target)/(b-g)


def upper(l,h):
    # Lambda is convex in x throughout this arc, so the chord through upper
    # endpoint bounds majorises it. The fraction eta is concave and increasing.
    # Take its tangent at the mid-chord level and bound 1-x by 1-l.
    lo,hi=level(l)[1],level(h)[1]
    if max(lo,hi)<=target:
        return Q(0)
    assert hi<lo
    mid=(lo+hi)/2
    slope=(target-g)/(mid-g)**2*(hi-lo)/(h-l)
    intercept=eta(mid)-slope*(l+h)/2
    x=max(l,min(h,-intercept/(2*slope)))
    return max(Q(0),a2*4*x*(1-l)*(intercept+x*slope))


def run():
    assert level(stop)[1]<target
    # Equal time-support and launch assumptions as Appendix G. The
    # lower bound supplies a concrete energy split and angle tolerance.
    chosen=Q("0.00000183139")
    lower_eta=eta(level(chosen)[0])
    floor=a2*4*chosen*(1-chosen)*lower_eta
    assert Q("0.00000291298")**2<floor
    goal=Q("0.00000291300")**2
    work=[(Q(0),stop)]
    cells=0
    ceil=Q(0)
    while work:
        l,h=work.pop()
        u=upper(l,h)
        if u<goal:
            cells+=1
            ceil=max(u,ceil)
        else:
            assert h-l>Q(1,10**13)
            work.extend(((l,(l+h)/2),((l+h)/2,h)))
    assert floor<=ceil<goal
    print("Exact P",P,"x chosen",chosen,"pilot fraction for lower test",float(lower_eta))
    print("Whole arc covered in",cells,"cells with",level.cache_info().currsize,"levels")
    print("Verified 2.91298e-6 < largest matched complex error < 2.91300e-6")
    print("Rounded displays only",float(floor)**.5,float(ceil)**.5)


if __name__=="__main__":
    run()
