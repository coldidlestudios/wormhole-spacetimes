"""Finite DS train check. Integrate the frequency-dependent *complex* response.

The same optimising weights multiply a smooth subpulse in each time bin. At
finite b that is a trial signal, not an optimiser. The spectral cut and finite
period are numerical quadratures only. Print omitted incident energy as a
guard against attributing more digits than are resolved.
"""
from math import pi, sqrt, exp, log
import cmath
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.optimize import brentq
from waves import scatter
from cavity import barrier, half_length
from deadline import optimal_train, optimum

K = .3
CAP = .21


def interpolate(lam, order):
    """Interpolate only smooth one-side amplitudes, not the sharp peaks."""
    z = ch.chebpts1(order+1)
    vals = np.array([barrier(K+CAP*x, lam=lam, amplitudes=True,
                             far=48, tol=1e-11)[1:] for x in z])
    co = ch.chebfit(z, vals, order)

    def response(dk):
        return ch.chebval(dk/CAP, co)
    return response


def transfer(dk, delay, model):
    """Referenced to direct arrival. dp is physical dimensionless detuning."""
    rho, tau = model(dk)
    return tau**2/(1-rho**2*np.exp(1j*delay*(K+dk)))


def window(model, delay, p, phase, n, periods, samples, limit):
    # Fourier convention F(s) = integral f(t) exp(i s t) dt.
    w = 2*pi*np.fft.fftfreq(periods*samples, d=1/samples)
    keep = abs(w) < min(limit, CAP*delay)
    x = w[keep]
    weights = optimal_train(p,n,phase)
    poly = np.fft.ifft(weights, n=periods)*periods
    # Transform of a unit pulse h = sqrt(8/3) sin^2(pi t), 0 <= t <= 1.
    def rect(y):
        return np.sinc(y/(2*pi))*np.exp(.5j*y)
    h = sqrt(8/3)*(.5*rect(x)-.25*(rect(x-2*pi)+rect(x+2*pi)))
    spectrum = h*poly[np.flatnonzero(keep) % periods]
    incident = np.sum(abs(spectrum)**2)/periods
    resp = transfer(x/delay,delay,model)
    total = np.sum(abs(spectrum*resp)**2)/periods

    def collected(t):
        grid = np.zeros(len(w),dtype=complex)
        grid[keep] = spectrum*t*np.exp(-.5j*x/samples)
        y = np.fft.fft(grid)[:n*samples]/periods
        return np.sum(abs(y)**2)/samples

    check = collected(p/(1-(1-p)*np.exp(1j*(phase+x))))
    return np.array([collected(resp),total,1-incident,check-optimum(p,n)[0]])


def evaluate():
    p, r = barrier(K)
    for m in (6, 20, 60, 100):
        # Choose a nearly transparent lambda from the single-barrier phase.
        b = (2*pi*m-2*cmath.phase(r))/(4*K)
        lam = exp(brentq(lambda s: half_length(exp(s))-b, -300, -3))
        delay = 4*half_length(lam)
        _, rho = barrier(K,lam=lam)
        phase = (2*cmath.phase(rho)+K*delay+pi)%(2*pi)-pi
        model = interpolate(lam,40)
        errors = []
        for j in (-.974,-.7,-.489,-.348,-.01,0,.002,.38,.5,.772,.99):
            dk = CAP*j
            t = scatter(K+dk,lam=lam,amplitude=True,tol=3e-12,far=65,order=10)
            errors.append(abs(t*np.exp(-.5j*delay*(K+dk))-transfer(dk,delay,model)))
        print(f"lambda={lam:.10g} b={b:.8f} phase={phase:.3g} complex residual={max(errors):.3g}", flush=True)
        assert max(errors)<2e-6
        print("  N    energy by N    received ever    omitted in    frozen error   grid change")
        for n in (10, 114, 115):
            a = window(model,delay,p,phase,n,2048,48,120)
            b2 = window(model,delay,p,phase,n,4096,96,180)
            print(f"{n:3d} {b2[0]:.10f}   {b2[1]:.10f}   {b2[2]:.3g}    {b2[3]:.3g}      {a[0]-b2[0]:.3g}")
            assert abs(b2[3])<2e-4 and b2[2]<5e-5 and 0<b2[0]<=b2[1]<=1
            assert abs(a[0]-b2[0]) < 5e-5


if __name__ == "__main__":
    evaluate()
