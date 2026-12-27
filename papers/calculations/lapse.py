"""Tests for the *static* lapse on a two-ended manifold.

First expand the general static equation. Then distinguish the choice
with fixed spatial geometry and fixed stress combination from a full
metric perturbation, by a radial relabelling and by varying a vacuum mass.
Finally integrate the DS fixed-geometry boundary-value problem.
"""
import sympy as s


def ident(label, value):
    if s.simplify(value)!=0:
        raise ArithmeticError(label)
    print("OK",label)


def run():
    x, eps = s.symbols('x eps')
    R,N,P,H,D,S,U,w = [s.Function(name)(x) for name in
                        ('R','N','Phi','H','D','S','U','w')]
    radius, lapse, h = R+eps*D, N*(1+eps*P),1+eps*H
    eq = s.diff(radius**2/h*s.diff(lapse,x),x)-4*s.pi*h*radius**2*lapse*(S+eps*U)
    base = eq.subs(eps,0)
    linear = s.diff(eq,eps).subs(eps,0)
    flux = R**2*N**2*s.diff(P,x)
    p = 2*D/R-H
    res = s.diff(flux,x)-4*s.pi*R**2*N**2*(U+2*H*S)+R**2*N*N.diff(x)*p.diff(x)
    ident("general first variation", N*(linear-(P+p)*base)-res)
    gauge = {P:w*N.diff(x)/N, D:w*R.diff(x), H:w.diff(x), U:w*S.diff(x)}
    ident("radial relabelling of the entire equation",
          linear.subs(gauge,simultaneous=True).doit()-s.diff(w*base,x))
    invariant = P-D*N.diff(x)/(N*R.diff(x))
    ident("fixed-areal-radius combination",invariant.subs(gauge,simultaneous=True))
    z = {P:w*N.diff(x)/N,N:1+x**2,R:1+x**2}
    pure = flux.subs(P,z[P]).subs({N:z[N],R:z[R],w:x}).doit()
    print("Relabel x by x+eps*x locally. Apparent flux derivative at x=1:",pure.diff(x).subs(x,1))
    assert pure.diff(x).subs(x,1)!=0

    r,M,m = s.symbols("r M m",positive=True)
    F = 1-2*M/r
    N0 = s.sqrt(F)
    Phi = -m/(r-2*M)
    d = lambda f: N0*f.diff(r)
    f = r*r*F*d(Phi)
    ident("vacuum mass variation, apparent flux",f-m/N0)
    ident("spatial term restores vacuum equation",d(f)+r*r*N0*d(N0)*d(Phi))

    v,u = s.symbols("lambda u",positive=True)
    delta = v**2/(1+v**2)
    J = 2*(1+v**2)/v*s.atan(u/v)
    ident("DS half resistance integrand",J.diff(u)-2/(delta+(1-delta)*u**2))
    g = 1/(2*J.subs(u,1))
    ident("unit drop flux asymptotic",s.limit(g/v,v,0,dir='+')-1/(2*s.pi))
    portion = (J.subs(u,1)-J)*g
    ident("far source fraction asymptotic",s.limit(portion/v,v,0,dir='+')-(1/u-1)/s.pi)
    print("lambda, flux for unit drop, fraction reaching opposite end for source r=1.5 with equal end values")
    for a in (s.Rational(1,10),s.Rational(1,100),s.Rational(1,10000)):
        print(float(a),float(g.subs(v,a)),float(portion.subs({v:a,u:1/s.sqrt(3)})))


if __name__=="__main__":
    run()
