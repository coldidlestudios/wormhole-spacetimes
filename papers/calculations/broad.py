"""Slowly decaying dipole barrier, Paper III, Sec. III.

The first test is exact rational arithmetic. The remaining checks are
floating-point diagnostics with an analytic *tail* bracket only. The bracket
does not include integrator error. Power T, not field amplitude.
"""
from fractions import Fraction as Q
from math import cos, sin, log, sqrt, pi, log10, atan2, cosh, sinh, exp
from scipy.integrate import solve_ivp
import numpy as np


def upper():
    """Prove |t| < 1e-64 for any plane-wave endpoint X>=280 at k=0.3, n=4.
    Columns of the half-transfer matrix act on (u, u'/k). In each forbidden
    strip bound derivatives from below by a positive constant-coefficient
    solution. Beyond the last strip, positive columns grow until the turning
    point. Thereafter h*u^2 + (u'/k)^2 is nondecreasing for h=1-V/k^2.
    """
    k = Q(3,10)
    left = 0
    p1, p2 = Q(0), Q(1)
    for right, num in [(10,73),(40,47),(100,33),(180,24),(280,17)]:
        decay = Q(num,100)
        assert (k*k+decay*decay)**4*(1+right**2) < 16
        arg = (right-left)*decay
        # Only positive terms. Discard the rest in a lower bound.
        c,s,term = Q(1), Q(0), Q(1)
        for j in range(1,85):
            term *= arg/j
            if j%2:
                s += term
            else:
                c += term
        p1 = p1*c if left else decay*s/k
        p2 *= c
        left = right
    print(f"5-step rational certificate. p1*p2 exceeds 10^64? {p1*p2 > 10**64}")
    assert p1*p2 > 10**64
    return 1/(p1*p2)**2


def shooting(k,n,endpoints,tol,*,tail=False):
    """Real polar propagation. No exponentially large state vector."""
    def ode(x,u):
        a,z,b,w = u
        v = 2*(1+x*x)**(-1/n)/k
        return (v*cos(a)**2-k,v*sin(a)*cos(a),v*cos(b)**2-k,v*sin(b)*cos(b))
    sol = solve_ivp(ode,(0,max(endpoints)),(0.,0.,pi/2,0.),method="DOP853",
                    t_eval=endpoints,rtol=tol,atol=.01*tol,max_step=.8/k)
    if not sol.success:
        raise ArithmeticError(sol.message)
    for x,(a,z,b,w) in zip(endpoints,sol.y.T):
        ln = -2*(z+w)/log(10)
        h = 1-2*(1+x*x)**(-1/n)/k**2
        if h<=0:
            yield x,ln,None
        else:
            hi = ln-log10((1-(1-h)*cos(a)**2)*(1-(1-h)*cos(b)**2))
            if tail:
                # J=(p^2+h u^2)/sqrt(h), J'=-q (u p)'.
                # For decreasing q=h'/(2 k h^1.5), I=J+q*u*p varies slowly.
                hp = (1-h)*2*x/(n*(1+x*x))
                q = hp/(2*k*h**1.5)
                assert 0<q<2 and x>1
                def I(t):
                    return (sin(t)**2+h*cos(t)**2)/sqrt(h)+q*sin(t)*cos(t)
                middle = ln-log10(I(a)*I(b))
                bound = -2*log10(1-q/2)
                yield x,ln,(middle-bound,middle+bound)
            else:
                yield x,ln,(hi+2*log10(h),hi)


def piecewise(k,n,end,count):
    """Independent midpoint transfer, normalising both columns each step."""
    step = end/count
    a,b,c,d = 1.,0.,0.,1.
    scale = 0.
    for i in range(count):
        x = step*(i+.5)
        z = 2*(1+x*x)**(-1/n)-k*k
        p = sqrt(abs(z))
        f = (cosh if z>0 else cos)(step*p)
        s = (sinh if z>0 else sin)(step*p)/p if p else step
        a,b,c,d = f*a+k*s*c,f*b+k*s*d,f*c+z*s*a/k,f*d+z*s*b/k
        c1,c2 = sqrt(a*a+c*c),sqrt(b*b+d*d)
        scale += log(c1*c2)
        a,b,c,d = a/c1,b/c2,c/c1,d/c2
    return -2*scale/log(10)


def run():
    limit = upper()
    print("Power upper bound for X>=280 (rounded for display)", float(limit))
    k,n = .3,4
    turn = sqrt((2/k**2)**n-1)
    end = 4*turn
    cuts = [50,75,100,150,200,280,turn,2*turn,end]
    rows = list(shooting(k,n,cuts,1e-11))
    print("k=.3 n=4  endpoint and log10(T), plus tail-only log10 bounds if allowed")
    for x,t,pair in rows:
        print(f"{x:.8f} {t:.8f}", "" if pair is None else f"[{pair[0]:.6f}, {pair[1]:.6f}]")
        if x>=280:
            assert t<log10(float(limit))
    fine = list(shooting(k,n,cuts,2e-13))
    assert max(abs(r[1]-f[1]) for r,f in zip(rows,fine))<2e-6
    for count in (60000,120000):
        diff = piecewise(k,n,end,count)-rows[-1][1]
        print("Layer check, steps and log10 difference",count,diff)
        assert abs(diff)<1e-3
    for x,t,(lo,hi) in shooting(.3,4,[1000,2000,4000],2e-12,tail=True):
        print("Asymptotic invariant at",x,"brackets T_infty",10**lo,10**hi)
    print("n k powers at X=50 and X=100 (finite plane-wave cuts)")
    for n in (1,2,4):
        for k in (.1,.3,.5,1.):
            pair = [10**r[1] for r in shooting(k,n,[50,100],1e-12)]
            print("%d %.1f %.8g %.8g"%(n,k,*pair))
            if (n,k)==(4,.3):
                assert abs(pair[0]/2.098e-54-1)<.001 and pair[1]/pair[0]<1e-32
    print("n k turning point, estimated log10 limiting power bracket at 4 turning distances")
    for n in (2,4):
        for k in (.1,.3,.5,1.):
            turn = sqrt((2/k**2)**n-1)
            x,t,(lo,hi) = next(shooting(k,n,[4*turn],2e-10))
            print(f"{n} {k:.1f} {turn:.5f}   [{lo:.4f}, {hi:.4f}]")


if __name__=="__main__":
    run()
