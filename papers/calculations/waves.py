"""Partial-wave power through two different static throats. Dimensionless k=omega*r0/c.
No source, receiver, polarisation mixing or time-dependent throat in this calculation.
"""
from math import atan, asinh, sqrt, sinh, pi, exp, isfinite
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def _outgoing(k, radius, L, axial, delta, order):
    """Factor out exp(i*k*s). Match a series in 1/r with D^2+2ikD-V, D=d/ds.
    EB uses signed proper distance for r here. DS uses areal radius.
    """
    u = 1/radius
    if delta is None:
        h2 = [1., 0., 0.]
        v = [0.]*(order+2)
        for n in range(2, len(v), 2):
            j = n//2 - 1
            v[n] = (-1)**j*(L+3*j*axial)
    else:
        h2 = [1., delta-2, 1-delta]
        v = [0.,0.,L,L*(delta-1)]+[0.]*order
    h = [1.]
    for n in range(1, order+1):
        h.append(((h2[n] if n<=2 else 0)-sum(h[j]*h[n-j] for j in range(1,n)))/2)
    a = [1.+0j]
    for n in range(1, order+1):
        # At u^(n+1), derivative of a[n] first enters via -2ik*n*a[n].
        c = 0j
        for j in range(n):
            t = n-1-j
            c += a[j]*((h2[t]*j*(j+1+t/2) if t<=2 else 0)-2j*k*j*h[t+1]-v[t+2])
        a.append(c/(2j*k*n))
    w = sum(z*u**n for n,z in enumerate(a))
    dw = -sum(n*z*u**(n+1) for n,z in enumerate(a))
    return w, 1j*k*w+sqrt(1+h2[1]*u+h2[2]*u**2)*dw


def scatter(k, ell=1, axial=False, lam=None, far=42., order=8, tol=3e-11, *, amplitude=False):
    """Outgoing Jost wave on the right. Return (T, signed resonance function, current error)."""
    if not (isfinite(k) and k>0 and isinstance(ell,int) and ell >= 1+int(axial)):
        raise ValueError("Use positive frequency and a radiative multipole")
    L = ell*(ell+1)
    radius = max(20.,far/k)
    if lam is None:
        d = None
        end = radius
        def equation(x, y):
            z = 1/(1+x*x)
            return y[1], ((L-3*axial*z)*z-k*k)*y[0]
    else:
        if axial or not (0<lam<1):
            raise ValueError("DS here is Maxwell only, with 0 < lambda < 1")
        d = lam**2/(1+lam**2)
        end = asinh(sqrt((radius-1)/d))
        def equation(x, y):
            t = d*sinh(x)**2
            r = 1+t
            return 2*r*y[1], 2*r*((t+d)*L/r**3-k*k)*y[0]
    y = _outgoing(k,radius,L,axial,d,order)
    j = (np.conj(y[0])*y[1]).imag
    sol = solve_ivp(equation,(end,0.),y,method="DOP853",rtol=tol,atol=tol*0.05)
    if not sol.success:
        raise ArithmeticError(sol.message)
    f, fp = sol.y[:,-1]
    z = f.conjugate()*fp
    # Use launch flux in the numerator. Subtracting near-equal waves loses small T.
    if amplitude:
        # Express t at the two fixed areal reference radii for DS.
        if d is None:
            outer=radius
        else:
            ref=asinh(sqrt(.5/d))
            outer=(2-d)*(end-ref)+sqrt((radius-1)*(radius-1+d))-sqrt(.5*(.5+d))
        return 1j*j*np.exp(-2j*k*outer)/(f*fp)
    return (j/abs(z))**2, z.real/j, abs(z.imag/j-1)


def numerov(k,ell=1,axial=False,far=80,step=.005):
    """Independent EB full-line recurrence with exact l=1,2 centrifugal-tail data.
    Obtain a Wronskian from adjacent points, avoiding a derivative stencil.
    """
    if ell not in (1,2):
        raise ValueError("control only for l=1,2")
    L = ell*(ell+1)
    n = int(np.ceil(far/(k*step)))
    x = np.arange(-n,n+1)*step
    inv = 1/(1+x*x)
    q = (k*k-(L-3*axial*inv)*inv)*(step**2/12)
    def plane(t):
        p = k*t
        return np.exp(1j*p)*(1+1j/p if ell==1 else 1+3j/p-3/p**2)
    u,v = init = plane(n*step),plane((n-1)*step)
    # propagate Y_i=(1+q_i)*psi_i, symmetric recurrence
    u *= 1+q[0]
    v *= 1+q[1]
    for b in (2-12*q[1:-1]/(1+q[1:-1])).tolist():
        u,v = v,b*v-u
    a,b = init
    return abs((a.conjugate()*b-b.conjugate()*a)/(a*u/(1+q[-2])-b*v/(1+q[-1])))**2


def resonance(k, lo, hi, **kwargs):
    """Tune a nonzero lapse to transparency at fixed angular frequency."""
    return exp(brentq(lambda z: scatter(k,lam=exp(z),**kwargs)[1],lo,hi,xtol=1e-13))


def static_source(distance, radius=1., mass=1., bias=0.):
    """Shell monopole at +d, left infinity at 0 and right infinity at bias, G=c=1.
    Return signed flux coefficients left and right, and potential at -d.
    """
    if radius<=0 or distance<=0:
        raise ValueError("positive lengths required")
    b=atan(radius/distance)
    left=(radius*bias-mass*b)/pi
    return left,left+mass,left*b/radius


if __name__=='__main__':
    for k in (.0005,.001,.01,.1,.3,.5,.7,1.,sqrt(2),1.5,sqrt(3),2.,sqrt(6),3.):
        t=scatter(k)[0]
        print(f"k={k:.7g} EM1={t:.9g} T/k^6={t/k**6:.8g}",end="")
        if k>=.1:
            print(f" EM2={scatter(k,2)[0]:.8g} GW2={scatter(k,2,True)[0]:.8g}",end="")
        print()
    for k in (.1,.5,1.,2.):
        for l,g in ((1,False),(2,False),(2,True)):
            t=scatter(k,l,g)[0]
            print("full-line check",k,l,g,numerov(k,l,g)/t-1)
    for i in range(1,15):
        print(-i,scatter(.3,lam=exp(-i))[:2])
