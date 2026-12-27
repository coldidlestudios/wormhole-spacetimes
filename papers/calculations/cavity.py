"""Lossless Maxwell scattering from the Damour-Solodukhin family.
Units c = r0 = 1. A time at infinity is normalised to proper time there.
"""
from math import asinh, sqrt, sinh, log, exp, pi
from cmath import exp as cexp, phase
from scipy.integrate import solve_ivp
from waves import _outgoing, scatter


def half_length(lam, at=1.5):
    """Optical distance from the centre to a fixed areal radius."""
    d=lam**2/(1+lam**2)
    y=asinh(sqrt((at-1)/d))
    return (2-d)*y+sqrt((at-1)*(at-1+d))


def barrier(k,ell=1,lam=0.,far=60,order=10,tol=1e-11,*,amplitudes=False):
    """Launch from the right, split into plane waves on the inner side.
    lam=0 means the single exterior with its horizon at infinite optical distance.
    rho and tau are referred to r=1.5, not to the cut.
    amplitudes=True also returns the transmission amplitude tau.
    """
    if not (k>0 and ell>=1 and int(ell)==ell and 0<=lam<1):
        raise ValueError("positive radiative k,l and 0 <= lambda < 1 required")
    L=ell*(ell+1)
    delta=lam**2/(1+lam**2)
    R=max(20,far/k)
    if lam==0:
        # z=ln(r-1); x=r+z - 1.5 - ln(.5)
        start=log(R-1)
        outer=R+start-1.5-log(.5)
        stop=-38.
        x=1+exp(stop)+stop-1.5-log(.5)
        def ode(z,v):
            r=1+exp(z)
            return r*v[1],r*(L*exp(z)/r**3-k**2)*v[0]
    else:
        # Coordinate y>=0; x=s(y)-b.
        start=asinh(sqrt((R-1)/delta))
        stop=0.
        x=-half_length(lam)
        outer=half_length(lam,at=R)+x
        def ode(y,v):
            a=delta*sinh(y)**2
            r=1+a
            return 2*r*v[1],2*r*(L*(a+delta)/r**3-k*k)*v[0]
    f0,g0=_outgoing(k,R,L,False,delta,order)
    j0=(f0.conjugate()*g0).imag
    result=solve_ivp(ode,(start,stop),(f0,g0),method='DOP853',rtol=tol,atol=.02*tol)
    if not result.success:
        raise ArithmeticError(result.message)
    f,g=result.y[:,-1]
    rho=(1j*k*f-g)/(1j*k*f+g)*cexp(2j*k*x)
    p=4*k*j0/abs(1j*k*f+g)**2
    if abs(1-p-abs(rho)**2)>1e-8:
        raise ArithmeticError('flux mismatch')
    if amplitudes:
        # The Jost initial data have the asymptotic phase divided out.
        tau=2j*sqrt(k*j0)*cexp(1j*k*(x-outer))/(1j*k*f+g)
        return float(p),complex(rho),complex(tau)
    return float(p),complex(rho)


def law(k,lam,limit=False,ell=1,**kwargs):
    """Return P, T, minimum, phase average, and phase modulo 2*pi."""
    p,r=barrier(k,ell,0 if limit else lam,**kwargs)
    psi=2*phase(r)+4*k*half_length(lam)
    return p,p*p/abs(1-r*r*cexp(4j*k*half_length(lam)))**2,(p/(2-p))**2,p/(2-p),psi%(2*pi)


if __name__=='__main__':
    for k in (.1,.3,.5,.8):
        p,r=barrier(k)
        fine,fr=barrier(k,far=110,tol=3e-13,order=12)
        print(f'k={k} P={p:.11g} first={p*p:.10g} min={(p/(2-p))**2:.10g} mean={p/(2-p):.10g} phase={phase(r):.9g}')
        assert abs(fine-p)<1e-9 and abs(fr-r)<1e-9
        for lam in (.05,.003,2e-5,3e-8):
            exact=law(k,lam)
            asym=law(k,lam,True)
            direct=scatter(k,lam=lam)[0]
            assert abs(exact[1]/direct-1)<1e-7
            print(f'  {lam:.3g} b={half_length(lam):.8f} direct={direct:.10g} limit formula={asym[1]:.10g}')
