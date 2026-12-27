"""Zero energy on Ellis. Closed-form connection and static Green function.
Use the decaying right solution, not an even, growing initial condition
as a point-source solution. Units a=1, flux jump +1 at x=d.
"""
from mpmath import mp


def branch(l,nu,x):
    x=mp.mpf(x)
    R=mp.sqrt(1+x*x)
    return R**(-l)*mp.hyp2f1(l+1+nu,l+1-nu,l+mp.mpf("1.5"),(1-x/R)/2)


def growing(l,nu):
    return (2**(2*l+1)*mp.gamma(l+mp.mpf("1.5"))*mp.gamma(l+mp.mpf(".5"))/
            (mp.gamma(l+1+nu)*mp.gamma(l+1-nu)))


def even_coeff(l):
    return mp.sqrt(mp.pi)*mp.gamma(l+mp.mpf(".5"))/mp.gamma(mp.mpf(l+1)/2)**2


def potential(l,x):
    return branch(l,0,x)/mp.sqrt(1+x*x)


def run():
    mp.dps=42
    for l in range(7):
        for nu in range(min(2,l)+1):
            # nu=0 static after rescaling by R, nu=1 EM, nu=2 axial.
            def h(x):
                return branch(l,nu,x)
            B=growing(l,nu)
            W=2*h(0)*mp.diff(h,0)
            assert abs(W/((2*l+1)*B)+1)<mp.mpf('1e-32')
            for x in map(mp.mpf,(-6,-1,0,2,7)):
                d=1+x*x
                V=l*(l+1)/d+(1-nu**2)/d**2
                assert abs(mp.diff(h,x,2)-V*h(x))<mp.mpf('1e-30')
            if nu>0:
                df=mp.fac2(2*l-1)
                power=4/(df**4*W**2)
                other=4*(mp.factorial(l-nu)*mp.factorial(l+nu))**2/(
                    mp.pi**2*(df*mp.fac2(2*l+1))**4)
                assert abs(power/other-1)<mp.mpf('1e-35')
            if l:
                r=mp.mpf(10)**6
                assert abs(h(-r)/r**(l+1)/B-1)<mp.mpf('2e-11')

    print("ell, even growing coefficient, right-to-left B, Phi(-10)/Phi(+10), leading ratio")
    for l in range(5):
        C=even_coeff(l)
        B=growing(l,0)
        d=mp.mpf(10)
        ratio=potential(l,d)/potential(l,-d)
        left=potential(l,d)/(-(2*l+1)*B)
        right=potential(l,-d)/(-(2*l+1)*B)
        # Continuity, flux jump and equality of the two ways of evaluating the Green function
        flux=(1+d*d)*(right*mp.diff(lambda x:potential(l,x),d)+
                         left*mp.diff(lambda x:potential(l,x),-d))
        assert abs(flux-1)<mp.mpf('1e-32')
        assert abs(left*potential(l,-d)-right*potential(l,d))<mp.mpf('1e-32')
        assert abs(2*potential(l,0)*C/B-1)<mp.mpf('1e-32')
        if l==0:
            assert abs(left*potential(l,d)+mp.atan(1/d)**2/mp.pi)<mp.mpf('1e-32')
        print(l,*[mp.nstr(t,11) for t in (C,B,ratio,1/(B*d**(2*l+1)))])
    print("Static and threshold cross-checks passed.")


if __name__=="__main__":
    run()

