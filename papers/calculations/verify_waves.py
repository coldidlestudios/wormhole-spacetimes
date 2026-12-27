"""Controls use independent propagation schemes, different endpoints and analytic limits."""
from math import pi, atan, exp, factorial, sqrt, cos, sin, cosh, sinh, asinh, prod
from scipy.optimize import brentq
from waves import scatter, numerov, resonance, static_source


def threshold(l, axial=False):
    if l < 1+axial:
        raise ValueError("outside radiative sector")
    df = prod(range(1,2*l,2))
    b = 1+int(axial)
    return 4*(factorial(l-b)*factorial(l+b))**2/(pi**2*(df**2*(2*l+1))**4)


def layers(k,lam,n,far=300):
    """Independent DS check. March from far left to far right with a constant
    potential per layer and free waves outside. Keep the exact optical thickness.
    The boundary here is plane-wave, so residual endpoint oscillations are expected.
    """
    d=lam**2/(1+lam**2)
    h=asinh(sqrt((far/k-1)/d))/n
    f,g=1+0j,-1j*k
    prev=-(2-d)*n*h-d*sinh(2*n*h)/2
    for j in range(-n,n):
        y=h*(j+.5)
        w=h*(j+1)
        pos=(2-d)*w+d*sinh(2*w)/2
        length=pos-prev
        prev=pos
        t=d*sinh(y)**2
        p=k*k-2*(t+d)/(1+t)**3
        z=sqrt(abs(p))
        c=(cos if p>0 else cosh)(z*length)
        s=(sin if p>0 else sinh)(z*length)/z if z else length
        f,g=c*f+s*g,c*g-p*s*f
    inc=(f-g/(1j*k))/2
    refl=(f+g/(1j*k))/2
    return 1/abs(inc)**2,abs(refl/inc)**2


def run():
    print("Ellis power fractions. k, EM1, EM2, axial2, axial2/EM2")
    for k in (.1,.3,.5,.7,1.,sqrt(2),1.5,sqrt(3),2.,sqrt(6),3.):
        a,b,c=[scatter(k,l,g)[0] for l,g in [(1,False),(2,False),(2,True)]]
        print(f"{k:.7f} {a:.9g} {b:.9g} {c:.9g} {c/b:.7g}")
    print("Independent full-line Numerov relative error")
    errors=[]
    for k in (.1,.5,1.,2.):
        for l,g in ((1,False),(2,False),(2,True)):
            t=scatter(k,l,g)[0]
            errors.append(abs(numerov(k,l,g)/t-1))
    print(len(errors), "comparisons, max",max(errors))
    assert max(errors)<3e-7
    print("Guvendi et al. Table I: differences vs 1 - reflected power")
    for k,ref in zip((.5,1.,2.,3.),(.999459662095,.912427355366,.0117487429277,.0000517292536)):
        err=scatter(k,far=100,order=12,tol=2e-13)[0]-(1-ref)
        print(k,err)
        assert abs(err)<1e-9
    print("Threshold coefficients and fractional residual at k=0.001, slope over [0.0005,0.001]")
    for l in range(1,7):
        for g in range(min(2,l)):
            k=.001
            c=threshold(l,g)
            t=scatter(k,l,g,far=80,tol=1e-12)[0]
            u=scatter(k/2,l,g,far=80,tol=1e-12)[0]
            err=t/k**(4*l+2)/c-1
            from math import log2
            print(l,g,f"{c:.9g} {err:.5g} {log2(t/u):.7g}")
            assert abs(err)<2e-5 and abs(log2(t/u)-(4*l+2))<4e-5
            if g: assert abs(c/threshold(l)-((l+2)/(l-1))**2)<1e-12
    for d in (10.,100.):
        left,right,p=static_source(d)
        assert abs(right-left-1)<1e-14
        assert abs(left*(pi-atan(1/d))+right*atan(1/d))<1e-14
        print("Monopole d/r0, fraction left, equal-end ratio, prescribed unit flux ratio",
              d,-left,-d*p,d*atan(1/d))
    print("DS lambda resonance, T refined, T at lambda x 1.1, T layers at both, FWHM in k")
    k=.3
    for i in (3,6,8,11,13):
        lam=resonance(k,-i,1-i)
        t,_,drift=scatter(k,lam=lam,far=90,order=11,tol=4e-13)
        off=scatter(k,lam=lam*1.1)[0]
        check,ref=layers(k,lam,24000)
        check_off,ref_off=layers(k,lam*1.1,24000)
        assert max(abs(check+ref-1),abs(check_off+ref_off-1))<2e-10
        assert abs(t-1)<1e-8 and drift<1e-8 and abs(check-t)<1e-5
        assert abs(off-check_off)<2e-6 and off<.01
        def half(x):
            return scatter(x,lam=lam)[0]-.5
        width=brentq(half,k,k+.006)-brentq(half,k-.006,k)
        print(f"{lam:.12g} {t:.10f} {off:.8g} {check:.10f} {check_off:.8g} {width:.8g}")
    print("Wave controls passed")


if __name__=='__main__':
    run()
