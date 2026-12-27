"""Geodesic deviation through a smooth Damour-Solodukhin throat.

Radii in units of throat radius a. Proper time in a/c. Matrices act on
(displacement, proper-time derivative) for infinitesimally close test masses.
Each example starts and ends at the same areal radius on opposite sides.
"""
from math import asinh, sinh, sqrt, cosh
import numpy as np
from scipy.integrate import quad, solve_ivp


def profile(r, d, E):
    """Use for moderate radii, r>=1. Use y coordinates for narrow peaks."""
    t = r-1+d
    return (-(1-d)*(r-1)/(r**3*t)+d*(1-d)/(4*r*r*t*t),
            (1-E*E*d*(r/t)**2)/(2*r**3))


def domain(lam, E, R):
    if not (0<lam<1 and 1<R and E>0):
        raise ValueError("0<lambda<1, positive E, R>1")
    d = lam**2/(1+lam**2)
    if E**2 <= (R-1+d)/R:
        raise ValueError("turning point at or before the station")
    return d, asinh(sqrt((R-1)/d))


def local(y,d,E):
    """Use r-1=d sinh^2 y to resolve the narrow core without subtraction."""
    z = d*sinh(y)**2
    t = d*cosh(y)**2
    r = 1+z
    q = sqrt(E*E-t/r)
    rate = 2*t/q                         # d sigma / d y
    radial = -(1-d)*z/(r**3*t)+d*(1-d)/(4*r*r*t*t)
    transverse = (1-E*E*d*(r/t)**2)/(2*r**3)
    return rate, r, q, radial, transverse


def matrices(lam, E=1., R=1.5):
    """Exact Jacobi basis and quadrature. Integral is over centre to station."""
    d,ymax = domain(lam,E,R)
    return _basis(d,E,R,lambda fun: quad(lambda y: _weighted(fun,y,d,E),
                     0,ymax,epsabs=2e-13,epsrel=2e-13)[0])


def _weighted(fun,y,d,E):
    dt,r,q,_,_ = local(y,d,E)
    return dt*fun(r,q)


def limiting(E=1., R=1.5):
    if not (R>1 and E>sqrt(1-1/R)):
        raise ValueError("station must be strictly accessible")
    def integrate(fun):
        def f(r):
            q = sqrt(E*E-1+1/r)
            return fun(r,q)/q
        return quad(f,1,R,epsabs=2e-13,epsrel=2e-13)[0]
    return _basis(0.,E,R,integrate)


def _basis(d,E,R,integrate):
    time = 2*integrate(lambda r,q: 1.)
    A = (R-1+d)/R
    q = sqrt(E**2-A)
    speed = sqrt((R-1)/(R-1+d))*q
    both = []
    for J,deriv,integrand in [
         (q,-(1-d)*speed/(2*q*R**2),lambda r,q: q**-2),
         (R,speed,lambda r,q: r**-2)]:
        I = integrate(integrand)
        plus = np.array([[J,J*I],[deriv,1/J+deriv*I]])
        minus = np.array([[J,-J*I],[-deriv,1/J+deriv*I]])
        both.append(plus@np.linalg.inv(minus))
    return time, np.array(both)


def ode(lam, E=1., R=1.5):
    """Propagate the two deviation equations, without using Jacobi fields."""
    d,ymax = domain(lam,E,R)

    def rhs(y,u):
        dt,_,_,kr,kt = local(y,d,E)
        a,b,c,e,f,g,h,i = u
        return dt*np.array([c,e,-kr*a,-kr*b,h,i,-kt*f,-kt*g])
    result = solve_ivp(rhs,(-ymax,ymax),[1.,0.,0.,1.]*2,method="DOP853",
                       rtol=2e-12,atol=2e-14,max_step=.17)
    if not result.success:
        raise ArithmeticError(result.message)
    return result.y[:,-1].reshape(2,2,2)


def spike(lam, E=1.):
    """Integrate across |r-1|<=lambda, wider than the inner O(lambda^2) layer."""
    d,ymax = domain(lam,E,1+lam)
    def f(y,idx):
        terms = local(y,d,E)
        return 2*terms[0]*terms[idx]
    return np.array([quad(f,0,ymax,args=(idx,),epsabs=1e-12,epsrel=1e-12)[0] for idx in (3,4)])


def run():
    np.set_printoptions(precision=9)
    c, g, xi = 299792458., 9.80665, 2.
    print("E=1 throat constraint for 2 m and g0. Radius in metres, one direct light time r=1.5 to 1.5 in seconds.")
    from cavity import half_length
    for lam in (.0777164023063, .00629988895756, .000460162701346, 3.35687793676e-5, 2.44881110517e-6):
        a = c/lam*sqrt(xi/(2*g))
        print(f"{lam:.10g} {a:.8g} {2*half_length(lam)*a/c:.7g}")
    for E in (.8,1.,1.6):
        duration, target = limiting(E)
        print(f"E={E} R=1.5. Limiting proper duration={duration:.9f}")
        print("Radial, transverse limiting matrices\n",target)
        print("lambda     integrated K_r, K_t       largest error vs limit, ODE vs basis")
        for lam in (.1,.01,.001,.0001,1e-6,1e-8):
            time, exact = matrices(lam,E)
            err = np.max(abs(ode(lam,E)-exact))
            residual = np.max(abs(exact-target))
            area = spike(lam,E)
            print(f"{lam:9.2g} {area[0]:.8f} {area[1]:.8f} {residual:.4g} {err:.4g}")
            assert err < 1e-9 and np.max(abs(np.linalg.det(exact)-1))<1e-12
        assert np.max(abs(area-[1/E,-2*E]))<1e-6
        assert residual < 1e-10 and abs(time-duration)<1e-10
    for R in (1.04,1.5,5.,20.):
        time, mats = limiting(1.,R)
        assert abs(time-4/3*(R**1.5-1))<1e-11
        assert abs(mats[0,0,1]-.8*(R**2.5-1)/R)<1e-11
        assert abs(mats[1,0,1]-4*R*R*(1-1/sqrt(R)))<1e-11


if __name__=="__main__":
    run()
