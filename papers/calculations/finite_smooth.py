"""A smooth finite-length trial plus group-delay diagnostic.

Compare an almost continuous sine envelope with the repeated sin^2 pulses.
Use the same geometric deadline and the full complex response for both.
f(u) proportional to sin(theta*(N-u)) with sin^2 turn-on/off over h slots.
Time is measured in geometric round trips, k=0.30. A second implementation
of the truncated spectrum is compared with numerical time integration.
"""
import cmath
from math import pi,sin,exp,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from cavity import barrier,half_length
from deadline import optimum
from finite_train import K,CAP,interpolate,transfer,window
from waves import scatter


def shape(n,theta,h):
    # Exact interval Fourier integrals. Time sign is exp(+i*x*u).
    def rect(x,a,b):
        length=b-a
        return length*np.sinc(x*length/(2*pi))*np.exp(.5j*x*(b+a))
    def taper(x,a,b,left):
        f=pi/h
        # Taper from zero to one, or one to zero.
        sign=-1 if left else 1
        return .5*rect(x,a,b)+.25*sign*(np.exp(-1j*f*a)*rect(x+f,a,b)+
                                         np.exp(1j*f*a)*rect(x-f,a,b))
    def base(x):
        return (taper(x,0.,h,True)+rect(x,h,n-h)+taper(x,n-h,n,False)
                if h else rect(x,0.,n))
    def time(t):
        v=sin(theta*(n-t))
        if h>0 and min(t,n-t)<h:
            v*=sin(pi*min(t,n-t)/(2*h))**2
        return v
    norm=sqrt(quad(lambda u:time(u)**2,0,n,points=[h,n-h],epsabs=1.e-12,epsrel=2.e-13)[0])
    z=np.exp(1j*n*theta)
    def transform(x):
        return (base(x-theta)*z-base(x+theta)*z.conjugate())/(2j*norm)
    return transform,lambda t:time(t)/norm


def diagnostic(lam):
    # derivative of the round-trip phase 4kb+2arg(rho), not the lifetime.
    def phase(h):
        p,b=barrier(K+h,lam=lam,order=11,far=65,tol=6e-13)
        return cmath.phase(b)
    e=2.e-5
    a=(phase(e)-phase(-e))/e
    b=2*(phase(e/2)-phase(-e/2))/e
    assert abs(a-b)<2.e-6
    return (4*b-a)/3


def frequency_mesh(delay,model,periods,samples,cap):
    freq=2*pi*np.fft.fftfreq(periods*samples,d=1/samples)
    keep=abs(freq)<min(samples*2.5,cap*delay,160)
    x=freq[keep]
    mult=transfer(x/delay,delay,model)
    return x,mult,keep,periods,samples


def measure(n,func,mesh):
    x,t,keep,periods,samples=mesh
    spec=func(x)
    signal=np.zeros(len(keep),complex)
    signal[keep]=spec*t*np.exp(-.5j*x/samples)
    out=np.fft.fft(signal)[:n*samples]/periods
    energy=np.sum(abs(out)**2)/samples
    alltime=np.sum(abs(spec*t)**2)/periods
    outside=max(0.,1-np.sum(abs(spec)**2)/periods)
    return energy,alltime,outside


def settings():
    yield .00629988895756
    _,rho=barrier(K)
    for m in (6,20,60,100):
        b=(2*pi*m-2*cmath.phase(rho))/(4*K)
        yield exp(brentq(lambda s:half_length(exp(s))-b,-300,-3))


def run():
    p=barrier(K)[0]
    n=115
    theta=optimum(p,n)[1]
    widths=[0.,1.,2.,3.,4.]
    transforms=[]
    for h in widths:
        tr,y=shape(n,theta,h)
        for x in [.05,.4,1.,3.4,10.]:
            direct=quad(y,0,n,weight='cos',wvar=x,limit=350,epsabs=1.e-10,epsrel=1.e-10)[0]+1j*quad(
                y,0,n,weight='sin',wvar=x,limit=350,epsabs=1.e-10,epsrel=1.e-10)[0]
            assert abs(tr(x)-direct)<1.e-8
        transforms.append(tr)
    print("N=115, limiting train sine angle",theta,flush=True)
    for lam in settings():
        b=half_length(lam)
        delay=4*b
        pl,r=barrier(K,lam=lam,tol=4e-13,far=85)
        phase=(2*cmath.phase(r)+delay*K+pi)%(2*pi)-pi
        drift=diagnostic(lam)
        model=interpolate(lam,40)
        err=[]
        for v in (-.95,-.7,-.15,-.008,0.,.007,.3,.5,.91):
            k=K+v*CAP
            t=scatter(k,lam=lam,amplitude=True,tol=3e-12,far=65,order=10)
            err.append(abs(t*np.exp(-.5j*delay*k)-transfer(k-K,delay,model)))
        print(f"lambda={lam:.11g}, b={b:.8f}, dpsi/dk - 4b={drift:.8f}, P_lambda={pl:.10g}, phase={phase:.3g}, max check={max(err):.3g}",flush=True)
        assert max(err)<3.e-7
        trial=window(model,delay,p,phase,n,4096,96,180)
        print("repeated sin^2 pulses, within band only. by N, ever, omitted input",trial[:3],flush=True)
        vals=[]
        for period,samples,cap in [(2048,48,.202),(4096,96,CAP)]:
            mesh=frequency_mesh(delay,model,period,samples,cap)
            vals.append(np.array([measure(n,tr,mesh) for tr in transforms]))
            del mesh
        print("h     by N        all returns   omitted input   grid & cut change")
        for h,a,coarse in zip(widths,vals[-1],vals[0]):
            print(f"{h:.1f} {a[0]:.9f}    {a[1]:.9f}    {a[2]:.3g}  {a[0]-coarse[0]:.3g}")
            assert a[0]<a[1]<1.
            if h>=2:
                assert abs(a[0]-coarse[0])<5.e-6 and a[2]<5.e-7
        print(flush=True)


if __name__=="__main__":
    run()

