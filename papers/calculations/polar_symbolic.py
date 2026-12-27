"""Independently linearize the massless Einstein/phantom-scalar equations.
See Polar-waves.pdf. Coordinate x is signed proper distance. We keep a explicit,
w is angular frequency with c=1, L is ell*(ell+1) and D=a^2+x^2.
The output is a symbolic identity check, not a computation of complex spectra.
"""
import sympy as s
I=s.I
x,a,w,L=s.symbols("x a w L",real=True)
t,theta,phi=s.symbols('t theta phi',real=True)
H,K,P,u=s.symbols('H K P u',cls=s.Function)
H,K,P,u=[f(x) for f in (H,K,P,u)]
Y=s.Function("Y")(theta)
Q=s.exp(-I*w*t)
D=a*a+x*x
T=[t,x,theta,phi]
g=[-s.S.One,s.S.One,D,D*s.sin(theta)**2]
J=s.Function("J")(x)
h=s.diag(H,H+J,D*K,D*K*s.sin(theta)**2)
h[0,1]=h[1,0]=-I*w*P
h*=Q*Y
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
for j,k in [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2),(3,3)]:
    rhs=-2*a/D*((df(u*Y*Q,k) if j==1 else 0)+(df(u*Y*Q,j) if k==1 else 0))
    v=sum(df(C[i,j,k],i)-df(C[i,j,i],k)+sum(
       C[i,i,m]*B[m,j,k]+B[i,i,m]*C[m,j,k]-C[i,k,m]*B[m,j,i]-B[i,k,m]*C[m,j,i] for m in R) for i in R)-rhs
    v=v.subs(Y.diff(theta,2),-L*Y-s.cos(theta)/s.sin(theta)*Y.diff(theta))
    v=v/(Q*(Y.diff(theta) if j<2 and k==2 else Y))
    v=v/(s.sin(theta)**2 if j==3 else 1)
    eqs[j,k]=s.factor(v)

def zero(name,value):
    result=s.factor(s.cancel(value))
    if result!=0 and s.simplify(result)!=0:
        raise ArithmeticError((name,result))
    print("ok",name)

# Angular trace-free part for ell >=2 gives H_rr=H_tt.
zero('tensor harmonic constraint',
     (eqs[2,2]-eqs[3,3])*Y-J*(L*Y/2+s.cos(theta)/s.sin(theta)*Y.diff(theta)))
eqs={key:v.subs(J,0).doit() for key,v in eqs.items()}

# H_tx = -i w P. The last row here replaces the printed Eq. (47).
A={P.diff(x):H+K,
   K.diff(x):(L*P/2+x*(H-K)+2*a*u)/D,
   H.diff(x):((L/2-w*w*D)*P+x*(H-K)-2*a*u)/D,
   u.diff(x):(-(L-2)*(H-K)-2*w**2*(D*K-x*P))/(4*a)-2*x*u/D}
A2={f.diff(x):g.diff(x).subs(A,simultaneous=True) for f,g in A.items()}
def along(expr):
    return expr.subs(A2,simultaneous=True).subs(A,simultaneous=True)
for loc,v in eqs.items():
    zero("Einstein "+str(loc),along(v))
# Variation of div(sqrt(-g) g^mn grad_n phi), divided by sqrt(-g).
# The background solves the scalar equation, phi'=a/D.
flux=sum(df(D*s.sin(theta)*(df(Q*Y*u,i)/g[i]+a/D*(
    (sum(h[m,m]/g[m] for m in R)/2 if i==1 else 0)-h[i,1]/g[i])),i)
    for i in R)/(D*s.sin(theta)*Q*Y)
flux=flux.subs(Y.diff(theta,2),-L*Y-s.cos(theta)/s.sin(theta)*Y.diff(theta))
zero("scalar divergence",along(flux.subs(J,0).doit()))

r=s.sqrt(D)
Y0=r*u
Z0=(H-K)/r
q=w*w-L/D+3*a*a/D**2
source=24*a*x/D**3
def wave(f):
    return f.diff(x,2)+q*f
zero("decoupled scalar wave",along(wave(Y0)))
zero("sourced metric wave",along(wave(Z0)-source*Y0))

# The inverse from arbitrary master waves also satisfies the first-order system.
y,z=s.Function('y')(x),s.Function('z')(x)
waves={y.diff(x,2):-q*y,z.diff(x,2):-q*z+source*y}
waves3={f.diff(x):g.diff(x) for f,g in waves.items()}
def reduce(expr):
    return expr.subs(waves3,simultaneous=True).subs(waves,simultaneous=True)
F=r*z
Pinv=-(F.diff(x)+4*a*y/(D*r))/w**2
inverse={P:Pinv,H:(Pinv.diff(x)+F)/2,K:(Pinv.diff(x)-F)/2,u:y/r}
for f,g in A.items():
    zero("inverse "+str(f),reduce((f-g).subs(inverse,simultaneous=True).doit()))

# Elemental particular solution, valid away from a single positive real frequency.
B=L*(L-2)
den=4*a*a*w*w-B
c=4*a*(2*w*w+L/D)/den
part=c*y.diff(x)-c.diff(x)*y/2
zero("intertwining operator",reduce(wave(part)-source*y))

# Synchronous gauge, read the radiation at infinity with the scalar shift included.
Tt=-H/(2*I*w)
X=P+H.diff(x)/(2*w**2)
beta=H/(2*w**2*D)
zero("synchronous tt",H+2*I*w*Tt)
zero("synchronous tx",-I*w*P-Tt.diff(x)+I*w*X)
zero("synchronous tA",-Tt+I*w*D*beta)
zero("zero spatial trace",along(H-2*X.diff(x)+2*K-4*x*X/D+2*L*beta))
zero("radial angular term",along(-X-D*beta.diff(x)-(-L*P/2+x*K+2*a*u)/(w**2*D)))
zero("longitudinal term",along(H-2*X.diff(x)-(
      -L*K-2*a*a*(H-K)/D+4*a*u.diff(x)+4*a*x*u/D+x*L*P/D)/(w**2*D)))

# A single explicit total-transmission mode and reflected scalar-to-metric amplitude.
# Take b=(sqrt(1+4a^2 w^2)+1)/(2w) such that b^2-a^2=b/w and L=2 b w.
b=(s.sqrt(1+4*a*a*w*w)+1)/(2*w)
def special(expr):
    return expr.subs(L,2*b*w)
f=-(x+I*b)*s.exp(I*w*x)/r
zero("reflectionless axial solution",special(wave(f))/s.exp(I*w*x)*D**s.Rational(5,2))
residue=(24*a*x*(x+I*b)**2*s.exp(2*I*w*x)/(x+I*a)**4).diff(x,3).subs(x,I*a)/6
response=-s.pi*L*(L-1+2*a*w)*s.exp(-2*a*w)/a**2
zero("outgoing Green function at reflection zero",s.pi*residue/w-special(response))
j=2*a*w
b0=s.symbols('b0',real=True)
boost=s.Matrix([[-(j*j+b0*b0),-2*I*j*b0],[2*I*j*b0,-(j*j+b0*b0)]])/(j*j-b0*b0)
Jm=s.diag(1,-1)
zero("signed reflected flux",sum(s.cancel(z) for z in boost.conjugate().T*Jm*boost-Jm))
for z in boost.conjugate().T*Jm*boost-Jm:
    assert s.simplify(z)==0
print('All massless polar identities passed.')

