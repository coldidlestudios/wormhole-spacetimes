"""Four-index sign checks from the signed, regular throat chart, SymPy."""
import sympy as s


def check(name, expr):
    if s.factor(expr) != 0:
        raise ArithmeticError(f"{name}: {s.factor(expr)}")
    print("OK", name)


def run():
    y, t, theta, phi = s.symbols("y t theta phi", real=True)
    d, E, M, lam, R = s.symbols("d E M lambda R", positive=True)
    # Use r=1+y^2 so the metric in the longitudinal chart is analytic for d>0.
    r = 1+y*y
    A = (y*y+d)/r
    g = [-A, 4*r, r*r, r*r*s.sin(theta)**2]
    x = [t,y,theta,phi]
    from functools import cache

    @cache
    def Gamma(i,j,k):
        return ((s.diff(g[i],x[k]) if i==j else 0)
                +(s.diff(g[i],x[j]) if i==k else 0)
                -(s.diff(g[j],x[i]) if j==k else 0))/(2*g[i])

    def lower(i,j,k,l):
        mixed = s.diff(Gamma(i,j,l),x[k])-s.diff(Gamma(i,j,k),x[l])
        mixed += sum(Gamma(i,m,k)*Gamma(m,j,l)-Gamma(i,m,l)*Gamma(m,j,k)
                     for m in range(4))
        return s.factor(g[i]*mixed)

    radial = lower(0,1,0,1)/(A*g[1])
    lateral = ((E**2/A)*lower(0,2,0,2)/A +
               (E**2/A-1)*lower(1,2,1,2)/g[1])/g[2]
    check("boost cross term",lower(0,2,1,2))
    check("radial profile",radial+(1-d)*(r-1)/(r**3*(r-1+d))
          -d*(1-d)/(4*r**2*(r-1+d)**2))
    check("transverse profile",lateral-(1-E**2*d/A**2)/(2*r**3))
    check("radial throat",radial.subs(y,0)-(1-d)/(4*d))
    check("transverse throat",lateral.subs(y,0)-(1-E**2/d)/2)
    check("Schwarzschild radial at y != 0",radial.subs(d,0)+r**-3)
    check("Schwarzschild lateral at y != 0",lateral.subs(d,0)-r**-3/2)

    # Given geodesic dy/dsigma > 0, D^2 J = speed^2 J_yy + (speed^2)_y J_y / 2.
    speed2 = (E**2/A-1)/g[1]
    for label, J, K in (("transverse",r,lateral), ("radial",s.sqrt(E**2-A),radial)):
        check("Jacobi solution "+label, speed2*J.diff(y,2)+speed2.diff(y)*J.diff(y)/2+K*J)


if __name__=="__main__":
    run()
