"""Four-dimensional metric controls and exact local checks. SymPy 1.14."""
import sympy as s

t,r,b,p = s.symbols('t r theta phi',positive=True)
X=(t,r,b,p)
F,Y=[s.Function(k)(t,r) for k in ('F','Y')]
metric=(s.Integer(-1),F**2,Y**2,Y**2*s.sin(b)**2)
D=s.diff
N=range(4)
# Diagonal-metric Christoffels, then contraction before specifying either function.
def christ(i,j,k):
    return ((D(metric[i],X[j]) if i==k else 0)+(D(metric[i],X[k]) if i==j else 0)
            -(D(metric[j],X[i]) if j==k else 0))/(2*metric[i])

G={(i,j,k):christ(i,j,k) for i in N for j in N for k in N}

def ric(i,j):
    return s.simplify(sum(D(G[k,i,j],X[k])-D(G[k,i,k],X[j])+
            sum(G[k,i,j]*G[l,k,l]-G[k,i,l]*G[l,j,k] for l in N) for k in N))

R=s.simplify(sum(ric(i,i)/metric[i] for i in N))
GY=s.simplify(ric(0,0)+R/2)
flux=ric(0,1)
BoxY=(-D(Y,t,2)-D(F,t)*D(Y,t)/F+D(Y,r,2)/F**2-D(F,r)*D(Y,r)/F**3)
assert s.simplify(R-2*D(F,t,2)/F-2*(1+D(Y,t)**2-D(Y,r)**2/F**2)/Y**2+4*BoxY/Y)==0
print("PASS Ricci contraction versus warped sphere")
A,a=s.Function("A")(t,r),s.Function("a")(t)
def use(x,f,y):
    return s.factor(x.subs({F:f,Y:y}).doit())
E=use(GY,a/s.sqrt(A),a*r)
H=D(a,t)/a
assert s.simplify(E-(3*H*H+(1-A-r*D(A,r))/(a*r)**2-H*D(A,t)/A))==0
assert s.simplify(use(flux,a/s.sqrt(A),a*r)+D(A,t)/(r*A))==0
print("PASS source and flux including time derivative of A")
x=s.symbols("x",positive=True)
# Exact n=1, r0=1, local time law a=exp(t), gamma=1, t=0. The
# dimensionless example exaggerates rates but is within Eq. 8.
f=s.exp(t)/s.sqrt(1-s.exp(t)/r**2)
y=s.exp(t)*r
for name,expr,scale,target in [('scalar',R,2,s.Rational(3,8)),('energy',GY,1,s.Rational(1,2)),
                              ('mixed',flux,1,s.Rational(1,2))]:
    value=s.limit(x**scale*use(expr,f,y).subs({t:0,r:1+x}),x,0,dir='+')
    print("moving root",name,value)
    assert value==target
# Alternative r is signed proper distance now. Contract first, evaluate at 0.
h=s.Function("h")(t)
reg=use(R,s.Integer(1),s.sqrt(r**2+h**2)).subs(r,0)
assert s.simplify(reg-(-2+2*D(h,t)**2+4*h*D(h,t,2))/h**2)==0
print("PASS regular moving minimum",reg)
