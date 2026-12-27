"""Sharp energy delivery bound in the long-delay, fixed-envelope limit.

Unit of time is one round trip. Count the outgoing signal from its direct
arrival. No incident or stored signal before time zero. A time bin need not be
a top-hat: each fractional part of time has the same lower triangular map.
"""
from math import pi, sin, cos, asin, acos, atan2, ceil, sqrt
import cmath
import numpy as np
from scipy.optimize import brentq
from cavity import barrier, half_length
from waves import scatter


def optimum(p, n):
    """Return the largest fraction collected by the end of interval n."""
    if not (0 < p <= 1 and isinstance(n, int) and n > 0):
        raise ValueError("choose 0 < p <= 1 and a positive integer window")
    if n == 1:
        return p*p, acos((1-p)/2)
    if p == 1:
        return p*p, pi/(n+1)
    r = 1-p
    # Solves sin((n+1) theta) = r sin(n theta), first positive root.
    f = lambda x: n*x + atan2(sin(x), cos(x)-r) - pi
    angle = brentq(f, 0, pi/(n+1)*1.01, xtol=1e-16)
    return p*p/(p*p+4*r*sin(angle/2)**2), angle


def needed(p, target):
    """Smallest number of whole echo intervals with bound >= target."""
    if not 0 < p <= 1 or not 0 < target < 1:
        raise ValueError("check target and power")
    if target <= p*p:
        return 1
    r = 1-p
    angle = 2*asin(.5*p*sqrt((1-target)/(target*r)))
    return ceil((pi-atan2(sin(angle), cos(angle)-r))/angle)


def optimal_train(p, n, phase=0.):
    """Weights on repetitions of any common, normalised one-interval pulse."""
    _, theta = optimum(p, n)
    j = np.arange(n)
    # A = P (I - r S)^(-1) has A^T = J A J for reversal J (zero phase).
    a = np.sin((j+1)*theta)
    return a[::-1]*np.exp(1j*j*phase)/np.linalg.norm(a)


def pass_train(p, x, phase=0.):
    q = (1-p)*cmath.exp(1j*phase)
    out = np.empty(len(x), dtype=complex)
    last = 0j
    for j, value in enumerate(x):
        last = out[j] = p*value+q*last
    return out


def flat(p, n):
    return np.mean((1-(1-p)**np.arange(1,n+1))**2)


def direct_matrix(p, n, phase=0.):
    """Only for checks. No use of the inverse or of the angle condition."""
    i = np.arange(n)
    steps = i[:, None]-i
    return p*np.tril(((1-p)*np.exp(1j*phase))**np.maximum(steps, 0))


def robust(p, n):
    """Maximise worst-case collection against a single unknown fixed phase."""
    return p/(2-p)*(1-(1-p)**(2*n))


def lossy(p, n, survival):
    """Optional passive modification. Each one-way trip retains survival of power."""
    if not 0<=survival<=1:
        raise ValueError("choose 0 <= survival <= 1")
    p_eff = (1-survival)+p*survival
    ceiling = survival*(p/p_eff)**2
    return ceiling,ceiling*optimum(p_eff,n)[0]


def main():
    p, rho, tau = barrier(.3, amplitudes=True)
    print(f"P={p:.12g}  rho={rho}  tau={tau}")
    print("N  best by N   flat tuned by N   later total of same optimal train")
    for n in (1, 2, 5, 10, 20, 50, 100, 114, 115, 116, 200, 400, 1000):
        e, _ = optimum(p, n)
        train = optimal_train(p,n)
        y = pass_train(p,train)
        eventual = e+abs(y[-1])**2*(1-p)**2/(p*(2-p))
        assert abs(np.linalg.norm(y)**2-e)<5e-13
        assert flat(p,n)<=e+1e-13 and e<=eventual<=1+1e-13
        print(f"{n:4} {e:.10f}  {flat(p,n):.10f}  {eventual:.10f}")
    for target in (.01,.10,.25,.50,.90,.95,.99):
        n = needed(p, target)
        assert optimum(p,n-1)[0] < target <= optimum(p,n)[0]
        print(f"target {target:.2f} N={n} bounds {optimum(p,n-1)[0]:.10f}, {optimum(p,n)[0]:.10f}")

    # Uniform phase averaging cancels all Fourier orders 1..N-1 exactly
    # on N roots of unity. A first-bin signal achieves its upper bound.
    print("N, unknown constant phase guarantee")
    for n in (1,10,50,114,115,412):
        target = robust(p,n)
        print(n,target)
        pilot = np.zeros(n)
        pilot[0] = 1
        v = optimal_train(p,n)
        avg = []
        for phase in 2*pi*np.arange(n)/n:
            assert abs(np.linalg.norm(pass_train(p,pilot,phase))**2-target)<1e-13
            avg.append(np.linalg.norm(pass_train(p,v,phase))**2)
        assert np.mean(avg)<=target+1e-12 and min(avg)<=target+1e-12
    for survival in (1.,.999,.99,0.):
        peak,value = lossy(p,115,survival)
        test = direct_matrix(1-survival*(1-p),115)*sqrt(peak)
        assert abs(np.linalg.svd(test,compute_uv=False)[0]**2-value)<1e-12
        print("Added one-way survival, ceiling, best by 115",survival,peak,value)

    errors = []
    for single in (.001, p, .15, .5, .997, 1.):
        for n in (1,2,3,10,50,114,115,200):
            for phase in (0.,1.47,pi):
                mat = direct_matrix(single,n,phase)
                e, angle = optimum(single,n)
                assert abs(sin((n+1)*angle)-(1-single)*sin(n*angle)) < 2e-13
                errors.append(abs(np.linalg.svd(mat, compute_uv=False)[0]**2-e))
                x = optimal_train(single,n,phase)
                assert abs(np.linalg.norm(mat@x)**2-e)<1e-12
                assert np.max(abs(mat@x-pass_train(single,x,phase)))<1e-12
    print(f"{len(errors)} complex SVD comparisons, maximum absolute error {max(errors):.4g}")
    assert max(errors)<1e-12

    errors = []
    for lam in (.08, .00629988895756, 1e-6):
        for k in (.1, .3, .5, .8):
            single, r, t = barrier(k,lam=lam,amplitudes=True)
            b = half_length(lam)
            A = t*t*cmath.exp(2j*k*b)/(1-r*r*cmath.exp(4j*k*b))
            errors.append(abs(A/scatter(k,lam=lam,amplitude=True)-1))
            assert abs(abs(t)**2-single)<1e-12
    print(f"{len(errors)} complex transmission checks, maximum relative error {max(errors):.4g}")
    assert max(errors)<1e-7


if __name__ == "__main__":
    main()
