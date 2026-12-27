"""Exact peak coefficient checks for the radial release in Paper IV, Sec. V.

The analytic estimates use 0 <= z <= 1 and s >= 4. They bound the actual
physical segment 1/s <= z <= 1. This script checks the algebra. Lengths and
gamma are dimensionless here. See checks.py for release times and units.
"""
from sympy import symbols, diff, Rational as Q, factor, solve

x,z,s,h=symbols("x z s h",positive=True)
F=(x-1)*(3*x+1)/(3*x**2)
P=1/(x*(3*x+1))
A=s/(3*s+1)
gamma=A*(3*x+1)/x
kr=F*(diff(P,x)+P**2)+diff(F,x)*P/2
kt=gamma**2*F*P/x-(gamma**2-1)*diff(F,x)/(2*x)
f=z**3*(z**2+7*z-6)/(3*(3+z))
B=1+z-2*z*h**2*(3+z)**2
g=z**3*B/3

def agree(label,diff):
    assert factor(diff)==0,(label,factor(diff))
    print("Verified",label)

agree("radial reduction",kr.subs(x,1/z)-f)
agree("transverse reduction",kt.subs(x,1/z)-g.subs(h,A))
agree("radial upper factorization",6*(3+z)*(Q(1,6)-f)-
      (1-z)*(2*z**4+16*z**3+4*z**2+4*z+3))
a=2*z**3*(6-7*z)
agree("radial lower remainder",6*(3+z)*(Q(1,6)+f)-(3+z+2*z**5-a))
assert solve(diff(a,z),z)==[Q(9,14)]
assert a.subs(z,Q(9,14))==3*Q(9,14)**3<3
agree("transverse slope",diff(B,z)-(1-6*h**2*(3+z)*(1+z)))
agree("scale monotonicity",diff(A,s)-1/(3*s+1)**2)
assert A.subs(s,4)==Q(4,13)
assert 1-18*Q(4,13)**2<0
assert B.subs(z,1).subs(h,Q(4,13))<-1
agree("transverse initial sign",B.subs(h,A).subs(z,1/s)-(1-1/s))
agree("radial at throat",f.subs(z,1)-Q(1,6))
agree("transverse at throat",g.subs(z,1)-(2-32*h**2)/3)
assert (F*P/x).subs(x,2)==Q(1,48)
print("Peak checks passed. Maximal absolute coefficients occur at the throat for s>=4.")
