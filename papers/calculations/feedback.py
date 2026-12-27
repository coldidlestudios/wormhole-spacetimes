"""Open-loop vs coherent self-observation in the ideal delay model.

Fractions of the unit interval are independent. Put a tiny pilot in an
early subinterval of slot 0, then the first data waveform later in slot 0.
Allow the pilot echo one time slot, plus e<1 of additional delay. The first
data waveform does not depend on phase. Its repetition in slot 1 starts
after the phase estimate. The two waveforms have disjoint fractional times.
"""
import cmath
from math import pi, sqrt, asin, cos, sin
import numpy as np
from scipy.optimize import brentq
from cavity import barrier
from deadline import pass_train,optimal_train,optimum,robust


def protocol(p,n,eta,phase,error=0.):
    # Echo to prompt complex ratio is -p*exp(i*phase). Apply phase error.
    measured=-p*cmath.exp(1j*(phase+error))
    inferred=cmath.phase(-measured)
    data=sqrt(1-eta)*optimal_train(p,n,inferred)
    # First data slot has no phase dependence.
    assert abs(data[0]-sqrt(1-eta)*optimal_train(p,n,0.)[0])<1.e-13
    pilot=np.zeros(n,complex)
    pilot[0]=sqrt(eta)
    return sum(np.vdot(y,y).real for y in
               (pass_train(p,pilot,phase),pass_train(p,data,phase)))


def run():
    # Check the observed echo phase from the reciprocal scattering matrix.
    rng=np.random.default_rng(1729)
    errors=[]
    for k in (.19,.3,.46):
        for lam in (.00629988895756,.1,.5):
            p,r,t=barrier(k,lam=lam,amplitudes=True,tol=5e-13,order=11)
            outer=-t*r.conjugate()/t.conjugate()
            S=np.array([[outer,t],[t,r]])
            assert np.max(abs(S@S.conjugate().T-np.eye(2)))<1e-9
            for angle in rng.uniform(-pi,pi,13):
                echo=t*t*r*cmath.exp(1j*angle)
                exact=-p*cmath.exp(1j*(angle+2*cmath.phase(r)))
                errors.append(abs(echo/outer-exact))
    print("117 reciprocal echo ratio controls, max amplitude residual",max(errors))
    assert max(errors)<1.e-12
    p=.020329134083259325
    n=115
    base=robust(p,n)
    print("No observation",base)
    print("Silent initial slots and achievable energies")
    for j in [2,1,0]:
        print(j,optimum(p,n-j)[0])
    top=optimum(p,n)[0]
    print("Pilot budget at 50% cutoff, exact observation",(top-.5)/(top-base))
    print("Pilot fraction, coherent guarantee, phase error for 50%, cycles, allowed complex error / echo")
    for eta in [.0001,.001,.005,.01]:
        predicted=eta*base+(1-eta)*top
        for phase in np.linspace(-pi,pi,31):
            assert abs(protocol(p,n,eta,phase)-predicted)<1.e-13
        if predicted>.5:
            # Each cross term has positive coefficient and cos(j*error)
            # decreases out to pi/(N-1). Thus this is the first half-power loss.
            threshold=brentq(lambda z:protocol(p,n,eta,.85,z)-.5,0,pi/(n-1))
            print(eta,predicted,threshold,threshold/(2*pi),sin(threshold))
        else:
            print(eta,predicted,"misses target")
    lo=brentq(lambda z:optimum(z,n)[0]-.5,.01,.03)
    hi=brentq(lambda z:optimum(z,n-1)[0]-.5,.01,.03)
    print("P giving first integer 115, lower inclusive, upper exclusive",lo,hi)
    print("relative offsets",lo/p-1,hi/p-1)


if __name__=="__main__":
    run()

