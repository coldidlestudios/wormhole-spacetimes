"""Exact symbolic checks of the exterior operators in Paper IV. Run with sympy 1.14.
The two mouths studied here are operators, not actual traversable devices.
"""
from sympy import Matrix, diag, symbols, diff, sqrt, log, factor, eye, simplify, zeros

r, a, M, mu, m, q, eta, C, alpha = symbols("r a M mu m q eta C alpha", positive=True)
L = mu**2 + 2
root = sqrt(L)
sigma = diag(mu, 1, root*m)
F = 1-2*M/r+a**2/r**2
w = r**2-7*a*r+7*a**2

def check(label, expr):
    entries = list(expr) if isinstance(expr, Matrix) else [expr]
    for item in entries:
        err = factor(item)
        if err != 0 and simplify(err) != 0:
            raise ArithmeticError(f"{label}: {err}")
    print("PASS", label)

def outer(row):
    z = Matrix(row)
    return z*z.T

def deform(S, f):
    return f*diff(S,r)-S*S

# Eqs. 7.18 and 7.19 in original variables, before symmetrisation.
V = Matrix([[L*r-6*M+4*a**2/r, -2*a, 0],
            [-2*a*mu**2, L*r+4*a**2/r, L*m**2*r],
            [0, r, m**2*r]])
dV = Matrix([[0,0,L*m**2*a], [0,0,-2*L*m**2*a**2/r],
             [a*mu**2,-2*a**2/r,L*m**2*a**2/(q*r)]])/q
S = diag(F/r,0,0)
U = sigma*(V+dV)*sigma.inv()
P = outer([mu,-2*a/r,root*m*a/(q*r)]) + outer([0,root,m])
Z = sigma*Matrix([-(2+L/q)*a*m**2/(mu**2*r), -m**2, 1])
check("7.25 plus coupling symmetric", U-U.T)
check("7.26 determinant, without", V.det()-8*m**2*a**2/r*(r*r-3*M*r+2*a*a))
check("7.26 determinant, with", (V+dV).det()-(1+L/(2*q))**2*V.det())
check("three channels, exact finite q", F/r**3*U+deform(S,F)-F/r**2*P)
check("9.2 original differential equation", -F*diff(F*diff(Z,r),r)+F/r**3*U*Z)
check("9.2 zeroes both squares", (F*diff(Z,r)+S*Z).col_join(P*Z))

# In tortoise distance the gradient energy is the ordinary integral
# of F |du_0/dr|^2. At extremality only the C/r entry contributes.
from sympy import integrate, oo, Rational
radial_coefficient = -(2+L/q)*a*m**2/mu
gradient = F.subs(M,a) * diff(Z,r).dot(diff(Z,r))
exact = integrate(gradient,(r,a,oo))
check("integrated gradient on the extremal exterior",
      exact-radial_coefficient**2/(30*a**3))
example = exact.subs({a:1, m:1, q:1, mu:2})
check("scaled potential trial energy", -example/20+Rational(2,75))
print("Unnormalized trial at L=6, a=m=q=1. Gradient",example,
      "extra potential at 5 percent",-example/20)

# Eq. 7.29 is in a different two-component basis.
light = Matrix([[V[0,0],2*a],[2*a*mu**2,4*a*a/r]])
B = diag(mu,1)
check("7.29 independent light limit", F/r**3*B*light*B.inv()+
      deform(diag(F/r,0),F)-F/r**2*outer([mu,2*a/r]))

# Eqs. 10.2-4 and 10.11-14. No ha-phi coupling here.
e = 1-eta/2+2*eta*log(r/a)
h = e+C*eta
A = 1-2*M/r+(a/r)**2*(1+2*eta*(1+log(r/a)))
dd = (e/h*L*r + (4*e+3*eta)*a*a/r +
      eta/e*(r-4*M+17*eta*a*a/(2*r)) +
      3*eta**2/e**2*(r-2*M+5*eta*a*a/(2*r)))
H = Matrix([[L*r-6*M+a*a/r*(4+eta*(6+8*log(r/a))), -2*a*sqrt(e), 0],
            [-2*a*mu**2*sqrt(e), dd, sqrt(e)/h*L*m*m*r],
            [0,sqrt(e)/h*r,m*m*r/h]])
SH = diag(A/r,A*diff(e,r)/(2*e),0)
PH = outer([mu,-2*a*sqrt(e)/r,0])+outer([0,root*sqrt(e),m])/h
UH = sigma*H*sigma.inv()
ZH = sigma*Matrix([-2*a*m*m/(mu**2*r), -m*m/sqrt(e), 1])
check("10.11 exact unexpanded one-loop form", A/r**3*UH+deform(SH,A)-A/r**2*PH)
check("10.14 zeroes both squares", (A*diff(ZH,r)+SH*ZH).col_join(PH*ZH))
check("10.14 independently in differential equation", -A*diff(A*diff(ZH,r),r)+A/r**3*UH*ZH)
check("turn off loop and coupling", H.subs(eta,0)-V)

# Eqs. 7.2-4, 7.20-21, Appendix C. Match through first order at fixed r>a.
# Derivative multiplier f = e^(alpha Phi1) N. Potential multiplier A = e^(2 alpha Phi1) N.
N1 = a*a/(3*r**2)-4*a**3/(3*r**3)+8*a**4/(9*r**4)
Phi = -2*(log(1-a/r)+a/r+a*a/(2*r*r))/3
F0 = F.subs(M,a)
N = F0+alpha*(N1+a/(9*r))
f = (1+alpha*Phi)*N
A1 = (1+2*alpha*Phi)*N
T = (r-a)/(3*r**8)*Matrix([
    [2*a*a*(r-a)**2*(2*r-7*a),0,0],
    [-2*a*mu**2*r*(r-a)*w,(L*r*r+4*a*a)*(r-a)*w,
     L*m*m*r*r*(r-a)*w - 2*L*m*m*a*a*(r-a)*w/q],
    [0,0,0]])
k = w/(3*r*r)
j = 2*a*(r-a)/(3*r*r)
D = diag(0,1,0)
friction = -7*a*(r-2*a)*(r-a)**2/(3*r**5)
check("7.20 drift integrating factor", friction+F0*diff(k,r))
check("7.21 frequency weight", (r-a)/(3*r**8)*(-2*r**6*a)+j)
weight = eye(3)-alpha*k*D
Vs = (A1/r**3*U.subs(M,a*(1-alpha/18)) + alpha*sigma*T*sigma.inv())
residual = weight*Vs + deform(diag(f/r,0,0),f)-A1/r**2*P
check("alpha zeroth coefficient", residual.subs(alpha,0))
check("alpha first coefficient including App C", diff(residual,alpha).subs(alpha,0))

# Negative controls. A sign swap or a missing transport term must register.
for label, err in [
    ("wrong S sign", F/r**3*U+deform(-S,F)-F/r**2*P),
    ("omit dielectric derivative", A/r**3*UH+deform(diag(A/r,0,0),A)-A/r**2*PH),
    ("drop drift weight", diff(Vs+deform(diag(f/r,0,0),f)-A1/r**2*P,alpha).subs(alpha,0))]:
    if not any(factor(x) != 0 for x in err):
        raise ArithmeticError(label+" was not detected")
    print("REJECT",label)
