"""A fixed-point enclosure of the n=4, k=3/10 transmission in Paper III.

Standard library only. No floating point enters a bound or assertion. Intervals
in the integration are (centre, radius) in integer multiples of 1/S. Use
Taylor series on short cells in the oscillatory and forbidden regions.
For the infinite tail use a slowly varying quadratic form.
"""
from fractions import Fraction as Q
from math import isqrt

S = 10**34
ORDER = 38
K = Q(3,10)
K2 = K*K
ONE, ZERO = (S,0),(0,0)


def ceil_ratio(n,d):
    return -(-n//d)


def potential(j):
    """floor(S * 2/(1+x^2)^(1/4)) for x=j/8."""
    return isqrt(isqrt(16*S**4*64//(64+j*j)))


def coefficients(j,h,n):
    """Taylor coefficients of V(j/8 + (h/8)t) - 9/100."""
    v, rad = [potential(j)],[1]
    for i in range(n):
        a = (4*i+1)*j*h
        b = (2*i-1)*h*h if i else 0
        den = 2*(64+j*j)*(i+1)
        val = -a*v[i]-b*v[i-1]
        err = a*rad[i]+b*rad[i-1]
        v.append(val//den)
        rad.append(1+ceil_ratio(err,den))
    v[0] -= 9*S//100
    return v,rad


def matrix(j,h,order=ORDER):
    """Enclose the two independent local step columns for (u,u')."""
    # |t|<=4 corresponds to a disk of physical radius 1/2 or 4.
    # The distance to each branch point is >=1/2 everywhere in the disk.
    assert (h==1 and j>=0) or (h==8 and j>=64)
    V,R = coefficients(j,h,order-2)
    # Cauchy remainder for both components, worse of degrees n and n-1.
    rem = ceil_ratio(S*3**12,3*4**(order-1))

    def column(a,b):
        u = [a*S,b*h*S//8]
        err = [0,0]
        for n in range(order-1):
            m = radius = 0
            for i in range(n+1):
                q,r,z,e = V[i],R[i],u[n-i],err[n-i]
                m += q*z
                radius += abs(q)*e + r*(abs(z)+e)
            den = 64*S*(n+1)*(n+2)
            u.append(h*h*m//den)
            err.append(1+ceil_ratio(h*h*radius,den))
        val = sum(u)
        rad = sum(err)+rem
        der = sum(i*q for i,q in enumerate(u))*(8//h)
        dr = sum(i*q for i,q in enumerate(err))*(8//h)+rem
        return (val,rad),(der,dr)
    return column(1,0),column(0,1)


def apply(mat,state):
    def row(i):
        m = radius = 0
        for col,(x,dx) in zip(mat,state):
            a,da = col[i]
            m += a*x
            radius += abs(a)*dx+da*(abs(x)+dx)
        return m//S,1+ceil_ratio(radius,S)
    return row(0),row(1)


def box(ball):
    m,e = ball
    return Q(m-e,S),Q(m+e,S)


def product(a,b):
    vals = [x*y for x in a for y in b]
    return min(vals),max(vals)


def extent(v):
    a,b = v
    return (Q(0) if a<=0<=b else min(a*a,b*b)),max(a*a,b*b)


def root_bounds(x):
    z = isqrt((x*S*S).__floor__())
    return Q(z,S),Q(z+1,S)


def unit(v):
    return v,v


def plus(a,b):
    return a[0]+b[0],a[1]+b[1]


def quotient(a,b):
    assert b[0]>0
    return product(a,(1/b[1],1/b[0]))


def energy(state):
    y,v = map(box,state)
    return plus(extent(y),quotient(extent(v),unit(K2)))


def bounds_at(j,states):
    """Returns a bracket on T with plane waves imposed at X=j/8."""
    return quotient(unit(Q(1)),product(energy(states[0]),energy(states[1])))


def tail(j,states):
    x = Q(j,8)
    assert x>=500
    # q=h'/(2 k h^(3/2)), h=1-V/k^2, on the allowed exterior.
    pot = box((potential(j),1))
    h = 1-pot[1]/K2,1-pot[0]/K2
    assert h[0]>Q(1,256)
    sq = root_bounds(h[0])[0],root_bounds(h[1])[1]
    hp = product(pot,unit(x/(2*K2*(1+x*x))))
    q = quotient(hp,product(unit(2*K),product(h,sq)))
    assert 0<q[0]<=q[1]<2
    decay = 1-q[1]/2

    def terminal(state):
        u,v = map(box,state)
        p = quotient(v,unit(K))
        J = quotient(plus(extent(p),product(h,extent(u))),sq)
        I = plus(J,product(q,product(u,p)))
        assert I[0]>0
        return I[0]*decay,I[1]/decay
    return quotient(unit(Q(1)),product(terminal(states[0]),terminal(states[1])))


def entire(last=4000,order=ORDER):
    cols = [(ONE,ZERO),(ZERO,(3*S//10,0))]
    j = 0
    while j<500*8:
        h = 1 if j<64 else 8
        mat = matrix(j,h,order)
        cols = [apply(mat,x) for x in cols]
        j += h
        if j==280*8:
            first = bounds_at(j,cols)
            print("T(280) times 10^162, display only",*[float(x*10**162) for x in first])
            assert first[1]<Q(205,10**164)
            energies = list(map(energy,cols))
        if j==300*8:
            # Derivative alone at 300 dominates the whole energy at 280.
            assert potential(j)>9*S//100
            for col,old in zip(cols,energies):
                assert extent(box(col[1]))[0]/K2>old[1]

    # Oscillatory exterior. In the exact flow, W^2=u^2+v^2/(k^2 h)
    # is nonincreasing for h>0 increasing. Accumulate the local defects
    # in W, removing interval wrapping after each step.
    assert 1-Q(potential(j)+1,S)/K2>Q(1,256)
    errors = [0,0]
    while j<=last*8:
        for i,((u,du),(v,dv)) in enumerate(cols):
            errors[i] += du+64*dv
            cols[i] = (u,0),(v,0)
        if j in (1000*8,2000*8,4000*8,last*8):
            enclosed = [((a[0],e),(b[0],e)) for (a,b),e in zip(cols,errors)]
            finite = bounds_at(j,enclosed)
            bracket = tail(j,enclosed)
            print(f"X={j//8} cut, limiting bracket, all times 10^202 (rounded display)")
            print(*(float(x*10**202) for x in finite+bracket), flush=True)
        if j==last*8:
            break
        mat = matrix(j,8,order)
        cols = [apply(mat,x) for x in cols]
        j += 8
    return bracket


if __name__=="__main__":
    lo,hi = entire()
    assert Q(9647,10**205)<lo<hi<Q(9651,10**205)
    print("Verified 9.647e-202 < T_infinity < 9.651e-202")

