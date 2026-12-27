"""Odd-parity metric check for Polar-waves.pdf, independent of the polar map.
An axisymmetric harmonic suffices on this spherically symmetric background.
Use h_tA=b0 X_A and h_xA=b1 X_A, X_phi=sin(theta) d_theta Y.
"""
import sympy as s
I=s.I
x,a,w,L=s.symbols("x a w L",real=True)
t,theta,phi=s.symbols('t theta phi',real=True)
b0,b1=s.symbols("b0 b1",cls=s.Function)
b0,b1=b0(x),b1(x)
Y=s.Function("Y")(theta)
Q=s.exp(-I*w*t)
D=a*a+x*x
T=[t,x,theta,phi]
g=[-s.S.One,s.S.One,D,D*s.sin(theta)**2]
X0=s.sin(theta)*Y.diff(theta)
h=s.zeros(4,4)
h[0,3]=h[3,0]=b0*X0*Q
h[1,3]=h[3,1]=b1*X0*Q
def df(expr,i):
    return expr.diff(T[i])
R=range(4)
B,C={},{}
for i in R:
    for j in R:
        for k in R:
            B[i,j,k]=s.cancel(((df(g[i],j) if i==k else 0)+(df(g[i],k) if i==j else 0)-(df(g[j],i) if j==k else 0))/(2*g[i]))
for i in R:
    for j in R:
        for k in R:
            C[i,j,k]=(df(h[i,k],j)+df(h[i,j],k)-df(h[j,k],i)-2*sum(h[i,m]*B[m,j,k] for m in R))/(2*g[i])
eqs={}
for j,k in [(0,3),(1,3),(2,3)]:
    rhs=0
    v=sum(df(C[i,j,k],i)-df(C[i,j,i],k)+sum(
       C[i,i,m]*B[m,j,k]+B[i,i,m]*C[m,j,k]-C[i,k,m]*B[m,j,i]-B[i,k,m]*C[m,j,i] for m in R) for i in R)-rhs
    odeY=-L*Y-s.cos(theta)/s.sin(theta)*Y.diff(theta)
    v=v.subs(Y.diff(theta,3),odeY.diff(theta)).subs(Y.diff(theta,2),odeY)
    v=s.trigsimp(s.cancel(v/(Q*X0)))
    eqs[j,k]=s.factor(v)


def zero(label,expr):
    if s.simplify(s.cancel(expr))!=0:
        raise ArithmeticError(label)
    print("ok",label)

zero("angular constraint",eqs[2,3].subs(b0,I*b1.diff(x)/w))
bsol=I*b1.diff(x)/w
R0=s.sqrt(D)
z=s.Function("z")(x)
q=w*w-L/D+3*a*a/D**2
def apply(expr):
    return s.factor(expr.subs(b0,bsol).doit().subs(b1,R0*z).doit())
zero("axial x-angle residual",apply(eqs[1,3])+R0*(z.diff(x,2)+q*z)/2)
zero("axial time-angle residual",apply(eqs[0,3]).subs(z.diff(x,3),(-q*z).diff(x)).subs(z.diff(x,2),-q*z))
# Synchronous gauge via covariant angular shift V X_A.
V=-b1.diff(x)/w**2
zero("synchronous t-angle",bsol+I*w*V)
zero("radial component subleading",apply(b1-V.diff(x)+2*x*V/D).subs(
      z.diff(x,2),-q*z)-(L-2)*z/(w*w*R0))
zero("angular strain coefficient",apply(-2*V/D)-2*(z.diff(x)+x*z/D)/(w**2*R0))
# Cross-check from differentiation at the exceptional frequency.
# m=2a*w, L=1+sqrt(1+m^2). b=aL/m.
m=2*a*w
l=1+s.sqrt(1+m**2)
b=a*l/m
M=-s.pi*l*(l-1+m)*s.exp(-m)/a**2
rprime=-I*s.pi*(a+b)**2/a*s.exp(-m)
zero("reflection slope and residue agree",rprime-2*I*a**3*M/m**2)
print("Axial checks passed.")

