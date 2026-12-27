"""Impulse response of one ideal harmonic separation coordinate.
J=J_rest*(1+z), z''+w^2*z=-K*(1+z), initial z=z'=0 at the incoming
edge of the layer, unitless w=angular natural frequency times a/c.
Report residual free oscillation speed, not stress or biological response.
"""
from math import asinh,cosh,sinh,cos,exp,pi,sqrt
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
from tides import local,domain


def shape(chi):
    """Integrate the normalized limiting tidal spike in scaled proper time.
    F(chi) = integral_0^inf sech(y)^2 cos[chi*(y+sinh(y)cosh(y))] dy.
    """
    if chi==0:
        return 1.
    def density(t):
        y=brentq(lambda z:z+sinh(z)*cosh(z)-t,0,asinh(t)+1)
        return .5/cosh(y)**4
    return quad(density,0,np.inf,weight="cos",wvar=chi,epsabs=2e-11,
                limit=250,limlst=300)[0]


def contour(chi):
    """Shift t=2y by i*pi/2 in the full even integral (chi>0)."""
    if chi==0:
        return 1.
    b=chi/2
    def f(t):
        return b*cosh(t)*exp(-b*(cosh(t)+pi/2))*cos(b*t)
    return quad(f,0,asinh(52/b)+1,epsabs=5e-14,epsrel=5e-13)[0]


def oscillator(lam,E,chi,tol=1.e-10):
    """Integrate the actual changing Jacobi term inside an ideal spring.
    Even after the displacement settles near zero, the relative velocity
    may be nonzero. The returned norm includes both quadratures.
    """
    d,span=domain(lam,E,1+lam)
    w=chi*E/d
    def rhs(y,u):
        dt,_,_,kr,kt=local(y,d,E)
        z,v,q,h=u
        return dt*np.array([v,-w*w*z-kr*(1+z),h,-w*w*q-kt*(1+q)])
    sol=solve_ivp(rhs,(-span,span),np.zeros(4),method='DOP853',rtol=tol,
                  atol=tol*min(.01,1/(1+w)),max_step=.1)
    if not sol.success:
        raise ArithmeticError(sol.message)
    z,v,q,h=sol.y[:,-1]
    return np.array([E*sqrt(v*v+(w*z)**2),sqrt(h*h+(w*q)**2)/(2*E)])


def run():
    print("chi, residual speed / ideal kick, independent contour value, difference")
    for chi in [0,.01,.1,.25,.5,1.,2.,4.,8.]:
        a,b=shape(chi),contour(chi)
        print(chi,a,b,a-b)
        assert abs(a-b)<1.e-9
    print("chi at half residual speed",brentq(lambda z:shape(z)-.5,.1,3.))
    for chi in (0.,.1,1.,2.):
        print("chi",chi,"limiting response",contour(chi))
        for lam in (.03,.01,.003):
            value=oscillator(lam,1.,chi)
            print("lambda, radial, lateral normalized speed",lam,*value)
        fine=oscillator(lam,1.,chi,2e-12)
        assert max(abs(fine-value))<1.e-7
        assert max(abs(fine-contour(chi)))<.025
    print("Impulse scales for two example radii, lambda=0.006299889, xi=2m, E=1")
    c=299792458.
    xi=2.
    lam=.00629988895756
    d=lam**2/(1+lam**2)
    for a in (300000.,c/lam*sqrt(xi/(2*9.80665))):
        print("a (m), width (s), length a*delta (m), lateral, radial (m/s)",
              a,4*lam*lam*a/c,a*d,2*c*xi/a,-c*xi/a)
        for hz in (1,10,100,1000):
            chi=2*pi*hz*a/c*d
            print("Hz, chi, limiting shape factor",hz,chi,contour(chi))
    print("Elastic response checks passed.")


if __name__=="__main__":
    run()

