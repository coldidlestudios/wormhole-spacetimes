"""Independent single-barrier control at k=0.3.
Start at the horizon with a Frobenius series, march OUTWARD along the
areal radius by Taylor series, and use a Wronskian at the far end.
No functions from the main double-precision scattering solver are used.
These are high-precision convergence checks, not rigorous error enclosures.
"""
from mpmath import mp


def run(digits,order,radii,far_order,step):
    with mp.workdps(digits):
        k=mp.mpf(3)/10
        L=mp.mpf(2)
        j=1j*k
        # u = r-1, D^2 f + [k^2 - L(r-1)/r^3] f=0
        # r u^2 f'' + u f' + [k^2 r^3 - L u] f=0, primes d/dr
        u=mp.mpf(1)/4
        f=[mp.mpc(1)]
        for n in range(1,order+1):
            b=n-1-j
            rhs=(b*(b-1)+3*k*k-L)*f[-1]
            if n>1:
                rhs+=3*k*k*f[-2]
            if n>2:
                rhs+=k*k*f[-3]
            f.append(-rhs/(n*(n-2*j)))
        value=sum(v*u**(n-j) for n,v in enumerate(f))
        deriv=sum((n-j)*v*u**(n-j-1) for n,v in enumerate(f))

        # The large-r outgoing wave is e^(ik r_*) sum w_n/r^n.
        w=[mp.mpc(1)]
        for n in range(1,far_order+1):
            w.append(((n*(n-1)-L)*w[-1]-(n*(n-2)*w[-2] if n>=2 else 0))/(2*j*n))

        out=[]
        for radius in radii:
            while u+1<radius:
                h=min(u/3,mp.mpf(step),radius-1-u)
                r=1+u
                a0,a1,a2=r*u*u,2*u+3*u*u,1+3*u
                q0,q1,q2,q3=k*k*r**3-L*u,3*k*k*r**2-L,3*k*k*r,k*k
                f=[value,deriv]
                for n in range(order-1):
                    term=(n+1)*(a1*n+u)*f[-1]+(a2*n*(n-1)+n+q0)*f[-2]
                    if n>=1:
                        term+=((n-1)*(n-2)+q1)*f[-3]
                    if n>=2:
                        term+=q2*f[-4]
                    if n>=3:
                        term+=q3*f[-5]
                    f.append(-term/((n+1)*(n+2)*a0))
                value=deriv=mp.mpc(0)
                for z in reversed(f):
                    deriv=deriv*h+value
                    value=value*h+z
                u+=h
            r=1+u
            outwave=sum(v/r**n for n,v in enumerate(w))
            slope=j*outwave-u/r*sum(n*v/r**(n+1) for n,v in enumerate(w))
            W=value*slope-(u/r)*deriv*outwave
            power=4*k*k/abs(W)**2
            current=mp.im(mp.conj(value)*deriv*u/r)
            print("dps, order, R, P, inner current error",
                  digits,order,radius,mp.nstr(power,26),mp.nstr(abs(current+k),4),flush=True)
            out.append(power)
        return out


if __name__=="__main__":
    p=run(34,58,[90,135,200],23,5)
    q=run(45,78,[100,160,240],32,6)
    assert max(abs(v-q[-1]) for v in p+q)<1e-17
    print("Independent limiting exterior power",mp.nstr(q[-1],23))

