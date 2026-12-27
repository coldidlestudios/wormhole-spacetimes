"""Independent check of massless EB polar scattering, throat radius a=1.
Integrate the first-order system in metric and scalar components, Eqs. (4)
and (5) of Paper II. Do not propagate
the proposed decoupled solution inside the numerical scattering interval.
The phantom has negative energy. All amplitudes below are signed-wave
coefficients for a real positive frequency, not detector power.
"""
from math import sqrt,pi,exp
from cmath import exp as cexp
import numpy as np
from scipy.integrate import solve_ivp,quad
from waves import scatter


def basis(x,k,L,side,order):
    """Map physical two-channel (G,S) into (H,K,P,u) at a large signed x.
    side=+1 is right-going. Use the asymptotic wave system, including
    the inhomogeneous source, for the series at each end only.
    """
    j=side*1j*k
    d=x*x+1
    r=sqrt(d)
    m=sqrt(L*(L-2))
    # Y and Z at infinity for unit physical incident channels (a=1).
    G=4*k*k/m
    coeff=[np.array([[-side*1j*G/(2*k),1.],[G,0]],complex)]
    V=[0.]*(order+2)
    Q=[0.]*(order+2)
    for i in range(2,len(V),2):
        p=i//2-1
        V[i]=(-1)**p*(L+3*p)
    for i in range(5,len(Q),2):
        p=(i-5)//2
        Q[i]=12*(-1)**p*(p+2)*(p+1)
    for n in range(1,order+1):
        term=(n-1)*n*coeff[-1]
        for i in range(2,n+2):
            tab=coeff[n+1-i]
            term-=V[i]*tab
            term[1]-=Q[i]*tab[0]
        coeff.append(term/(2*n*j))
    phase=cexp(j*x)
    Y,Z=phase*sum(v*x**(-n) for n,v in enumerate(coeff))
    Y1,Z1=phase*sum((j-n/x)*v*x**(-n) for n,v in enumerate(coeff))
    u=Y/r
    F=r*Z
    P=-(x*Z/r+r*Z1+4*Y/r**3)/k**2
    K=(x*P-((L-2)*F+4*(Y1/r+x*Y/r**3))/(2*k**2))/d
    return np.array((K+F,K,P,u))


def direct(k,ell,X=40,order=16,tol=1.e-12):
    L=ell*(ell+1)
    def ode(x,vec):
        H,K,P,u=vec.reshape(4,2)
        d=1+x*x
        b=(L*P/2+x*(H-K))/d
        return np.array((b-k*k*P-2*u/d,b+2*u/d,H+K,
                         -(L-2)*(H-K)/4-k*k*(d*K-x*P)/2-2*x*u/d)).flatten()
    out=basis(X,k,L,1,order)
    solution=solve_ivp(ode,(X,-X),out.flatten(),method="DOP853",rtol=tol,atol=.03*tol)
    if not solution.success:
        raise ArithmeticError(solution.message)
    ends=np.hstack([basis(-X,k,L,d,order) for d in [1,-1]])
    ab=np.linalg.solve(ends,solution.y[:,-1].reshape(4,2))
    t=np.linalg.inv(ab[:2])
    return t,ab[2:]@t


def reflection_zero(ell):
    L=ell*(ell+1)
    return sqrt(L*(L-2))/2


def special(ell):
    L=ell*(ell+1)
    k=reflection_zero(ell)
    # With a unit scalar master incident (Y=1) the reflected Z coefficient is M.
    M=-pi*L*(L-1+2*k)*exp(-2*k)
    # For a rightgoing incident G, Yin=-i G; for S, Yin=S. Leftgoing
    # radiation obeys Gr=Zr/(2k), Sr=-i Gr. The flux difference vanishes.
    return -np.eye(2),M/(2*k)*np.array([[-1j,1],[-1,-1j]])


def analytic(k,ell):
    L=ell*(ell+1)
    m=sqrt(L*(L-2))
    if k==m/2:
        return special(ell)
    args=dict(far=85.,order=12,tol=3e-13)
    t=scatter(k,ell,True,amplitude=True,**args)
    r=1j*t*scatter(k,ell,True,**args)[1]
    x=2*k
    boost=np.array([[-(x*x+m*m),-2j*x*m],[2j*x*m,-(x*x+m*m)]])/(x*x-m*m)
    return t*np.eye(2),r*boost


def integral(ell):
    k=reflection_zero(ell)
    L=ell*(ell+1)
    b=L/(2*k)
    # Odd/even parts of 24 x (x+i b)^2 exp(2ikx)/(1+x^2)^4.
    def term(f,weight):
        return quad(f,0.,np.inf,weight=weight,wvar=2*k,epsabs=1.e-12,limit=200)[0]
    return (term(lambda x:24*x*(x*x-b*b)/(1+x*x)**4,'sin')+
            term(lambda x:48*b*x*x/(1+x*x)**4,'cos'))/k


def run():
    j=np.diag([1,-1])
    print("Raw first-order metric integration vs analytic scattering. a=1, unit incoming G.")
    print("ell    k     X   max amplitude error   signed flux error    TG     RG      |RS|")
    for ell,ks in [(2,[.7,1.,1.5,2.,reflection_zero(2),2.8,3.]),
                   (3,[1.6,2.7,reflection_zero(3)]),(4,[3.8,reflection_zero(4)])]:
        for k in ks:
            te,re=analytic(k,ell)
            for X,order in [(32,14),(56,18)]:
                t,r=direct(k,ell,X,order)
                err=max(np.max(abs(t-te)),np.max(abs(r-re)))
                balance=np.max(abs(t.conj().T@j@t+r.conj().T@j@r-j))
                print(ell,"%10.7f %d   %.3g   %.3g   %.10g %.10g %.10g"%
                    (k,X,err,balance,abs(t[0,0])**2,abs(r[0,0])**2,abs(r[1,0])**2))
                if k==reflection_zero(ell) and X==56:
                    print("At axial zero, analytic RG and absolute power discrepancy",
                          abs(re[0,0])**2,abs(abs(r[0,0])**2-abs(re[0,0])**2))
                assert err<4.e-6 and balance<4.e-6
    for ell in range(2,5):
        k=reflection_zero(ell)
        M=special(ell)[1][0,1]*2*k
        integral_m=integral(ell)
        print("ell",ell,"direct Green integral, exact residue",integral_m,M.real)
        assert abs(integral_m-M)<2.e-11
        assert abs(scatter(k,ell,True,amplitude=True)+1)<1.e-8
        def axial_r(w):
            controls=dict(far=60.,order=11,tol=3.e-13)
            t=scatter(w,ell,True,amplitude=True,**controls)
            return 1j*t*scatter(w,ell,True,**controls)[1]
        h=.0005
        slope=(axial_r(k-2*h)-8*axial_r(k-h)+8*axial_r(k+h)-axial_r(k+2*h))/(12*h)
        target=2j*M/(2*k)**2
        print("axial reflection slope, measured and predicted",slope,target)
        assert abs(slope-target)<5e-9
    print("Special quadrupole amplitude at k=sqrt(6)")
    print(special(2)[1])
    print("Special quadrupole reflected gravitational fraction",abs(special(2)[1][0,0])**2)
    print("Polar scattering checks passed.")


if __name__=="__main__":
    run()
