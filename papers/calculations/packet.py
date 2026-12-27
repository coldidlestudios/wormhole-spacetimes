"""Narrow-band limiting law and controls. Width is the RMS width of spectral ENERGY."""
from math import cos, sin, pi, exp, sqrt, log, asin
from scipy.integrate import quad
from cavity import barrier,half_length
from waves import scatter

def gaussian(p,phase,w):
    """w=4*b*sigma fixed as b increases and sigma decreases."""
    if not (0<p<=1 and w>=0):
        raise ValueError("need positive transmission and non-negative width")
    if w==0:
        return p*p/(p*p+4*(1-p)*sin(phase/2)**2)
    if p==1:
        return 1.
    total=1.
    n=1
    while True:
        term=2*exp(n*log(1-p)-.5*(n*w)**2)
        if term<1e-14*p:
            return total*p/(2-p)
        total+=term*cos(n*phase)
        n+=1

def direct(p,phase,w):
    def f(z):
        return exp(-.5*z*z)/sqrt(2*pi)*p*p/(p*p+4*(1-p)*sin((phase+w*z)/2)**2)
    peaks=[(2*pi*n-phase)/w for n in range(-30,31)]
    return quad(f,-10,10,points=[x for x in peaks if abs(x)<10],epsabs=1e-12,limit=800)[0]

if __name__=='__main__':
    p=barrier(.3)[0]
    print('phase FWHM, predicted successive lambda ratio',
          4*asin(p/(2*sqrt(1-p))),exp(-pi/1.2))
    for w in (.001,.01,.02,.1,.5,1.,2.,4.):
        print(w,*[gaussian(p,z,w) for z in (0,pi)])
        for z in (0,.8,pi):
            assert abs(gaussian(p,z,w)-direct(p,z,w))<1e-10
    # Direct positive-frequency quadrature about two resonances.
    # Show the discrepancy at finite b instead of asserting the limit at finite length.
    from numpy.polynomial.legendre import leggauss
    for lam in (.00629988895756,2.44881110517e-6):
        w=.02
        b=half_length(lam)
        sigma=w/(4*b)
        def integrate(n):
            nodes,weights=leggauss(n)
            return 6*sum(v*exp(-18*x*x)/sqrt(2*pi)*scatter(.3+6*sigma*x,lam=lam,
                    tol=1e-10)[0] for x,v in zip(nodes,weights))
        a,c=integrate(48),integrate(96)
        print("lambda, b, sigma, finite 48 and 96, limiting",lam,b,sigma,a,c,gaussian(p,0,w))
        assert abs(c-a)<1e-5
