"""Point values quoted in Paper IV. SI except where specified."""
from math import exp, sqrt, pi, atan, sin, cos, log, expm1
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gamma as gamma_fn
import numpy as np

C = 299792458
YEAR = 365.25*86400
LY = C*YEAR
AU = 149597870700

def human():
    a=1.5e7
    R5=50e-6
    d=.5*LY
    L=4/pi*a*a/R5*sqrt(log(a/R5))
    print("Humanly traversable: lengths in light years",L/LY,pi*L/LY)
    print("Omega L at 0.5 ly",2*sqrt(a/d**3)*L)
    print("d for Omega L=1,0.1,0.01 in ly",[(4*a*(L/z)**2)**(1/3)/LY for z in (1,.1,.01)])
    print("dipole local and integrated timescale in years",3*d**3/(32*a*a*LY),d**3/(32*a*a*LY))
    print("Pgw/Pdip",12/5*4*a/d)

def echo():
    k=1/(256*pi)
    S0=(4*pi*k/(-expm1(-4*pi*k)))**2
    S1=S0*(1+4*k*k)**2
    for kind,x in [('scalar 0',4*k*k*S0),('scalar 1',4/9*k**6*S1),('gauge 1',16/9*k**6*S1)]:
        print(kind,"one, first, all, trapping seconds at 1.5e9",x,x*x,x/(2-x),1.5e9/x)
    for x in (0.003,0.025,0.05):
        # Scalar, phase randomisation. Algebraic identity independent of the validity of matching.
        y=4*x**4
        amp=(1-x**4)**2
        f=lambda z:y/(y+amp*sin(z)**2)
        avg=2*quad(f,0,pi/2,points=[2*x*x,20*x*x],epsabs=1e-13)[0]/pi
        assert abs(avg/(2*x*x/(1+x**4))-1)<1e-8
        print("scalar k, first (leading), phase average, peak",x,16*x**4,avg,f(0))
    # Eq 102 against the deterministic threshold + exponential arrival model.
    ratio=lambda x:(1-exp(-x))*(1+1/x)
    m=minimize_scalar(lambda x:-ratio(x),bounds=(.01,20),method='bounded')
    print("lifetime Eq 102 max ratio",m.x,-m.fun)

def lu():
    # Gamma integral U(3,1,2/T) and transformed Eq C11, delta=1.
    def early(t):
        T=exp(t)/1e6
        U=quad(lambda v:exp(-2*v/T)*v*v/(1+v)**3,0,np.inf,epsabs=1e-14)[0]/2
        return 8*pi*100/T**2*U-2*pi
    def late(t):
        x=exp(t)/(16*(250000)**2)
        j=quad(lambda y:sqrt(x/y)*(1+x/(2*y))**(-2.5)*(1+y/2)**(-3),0,np.inf,epsabs=1e-13)[0]
        return sqrt(2*pi)*100*gamma_fn(2.5)/4*j-2*pi
    for f,b in [(early,(9,18)),(late,(20,32))]:
        t=minimize_scalar(lambda t:-f(t),bounds=b,method='bounded').x
        print("Fig 4 left root, peak t, height, right root",brentq(f,b[0],t),t,f(t),brentq(f,t,b[1]))
    for d in (-3,-1,0,1,3):
        for size in (1,2,4):
            got=max(min(d,s)-min(s+d,0) for s in range(size+1))
            assert got==min(size,max(d,0))

def cataldo():
    a=1e8
    def f(x):return (x-1)*(3*x+1)/(3*x*x)
    def dp(x):return 1/(x*(3*x+1))
    def hover(x):return C*C/a*sqrt(f(x))*dp(x)
    S=brentq(lambda x:hover(x)-9.8,2,1e6)
    def tides(x):
        P=dp(x)
        pp=-(6*x+1)*P*P
        df=2*(x+1)/(3*x**3)
        gam=S*(3*x+1)/((3*S+1)*x)
        r=f(x)*(pp+P*P)+df*P/2
        v=-(gam*gam-1)*df/(2*x)
        return r,v+gam*gam*f(x)*P/x,v
    print("Cataldo S, AU, angular tide at 2 and its velocity term in c^2/r0^2",S,S*a/AU,tides(2)[1:])
    print("static x=2 transverse",f(2)*dp(2)/2)
    def tau(y,station):
        x=1+(S-1)*sin(y)**2
        gam=1+(S-1)*cos(y)**2/((3*S+1)*x)
        return 2*a/C*x*sqrt(3*x*(3*S+1)/((3*x+1)*(gam+1)))*(gam**2 if station else 1)
    print("clocks in days",[2*quad(tau,0,pi/2,args=(i,),epsrel=1e-11)[0]/86400 for i in (0,1)])
    scale=2*C*C/(a*a*9.8)
    grid=np.geomspace(1,S,10001)
    values=np.array([tides(x) for x in grid])
    print("sampled maxima g, locations",np.max(abs(values),axis=0)*scale,grid[np.argmax(abs(values),axis=0)])
    print("tidal sign change x",brentq(lambda x:tides(x)[1],1,S))

if __name__=='__main__':
    for run in (human,echo,lu,cataldo):
        run()
