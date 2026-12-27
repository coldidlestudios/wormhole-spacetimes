"""Sharp small-arc phase guarantees, a noisy single pilot and passive loss.

A matched complex echo is measured in units of square root of total incident
energy. Its absolute error is bounded. The prompt phase is an exact reference.
No other observations. Pilot and data occupy disjoint fibres of one launch.
"""
from math import pi,sin,cos,sqrt,asin
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh
from deadline import optimum,robust,lossy,optimal_train

P=.020329134083259325
N=115


class Robust:
    def __init__(self,n=N,p=P,survival=1.):
        if not (0<p<1 and 0<survival<=1 and type(n) is int and n>=2):
            raise ValueError("invalid parameters")
        self.n=n
        self.r=(1-p)*survival
        self.direct=p*sqrt(survival)
        self.echo=p*sqrt(1-p)*survival
        j=np.arange(n)
        self.lag=abs(j[:,None]-j)
        left=n-np.maximum(j[:,None],j)
        self.B=(self.direct**2*self.r**self.lag*
                (-np.expm1(2*left*np.log(self.r)))/(1-self.r**2))
        self.g=self.B[0,0]
        self.max_angle=pi/(2*(n-1))

    def gram(self,d):
        if not 0<=d<=self.max_angle+1e-14:
            raise ValueError("outside small-arc proof")
        return self.B*np.cos(d*self.lag)

    def best(self,d):
        # Equal mixture of extreme constant phase errors.
        return float(eigh(self.gram(d),subset_by_index=[self.n-1]*2,
                          eigvals_only=True,check_finite=False)[0])

    def train(self,d):
        _,v=eigh(self.gram(d),subset_by_index=[self.n-1]*2,
                 check_finite=False)
        return abs(v[:,0])

    def delivery(self,x,increments):
        # Recurrence, independent of the Gram formula.
        last=0j
        energy=0.
        for j,v in enumerate(x):
            if j:
                last*=self.r*np.exp(1j*increments[j-1])
            last+=self.direct*v
            energy+=abs(last)**2
        return energy

    def phase_tolerance(self,eta=0.,target=.5):
        aim=(target-eta*self.g)/(1-eta)
        return brentq(lambda d:self.best(d)-aim,0,self.max_angle,xtol=1e-15)

    def allowed_pilot(self,d,target=.5):
        b=self.best(d)
        return max(0.,(b-target)/(b-self.g))

    def best_noise(self,target=.5):
        # Optimise over angle instead of pilot fraction. Also bound the maximum
        # numerically by the product of two monotone endpoint evaluations.
        d0=self.phase_tolerance(0.,target)
        def noise(d):
            return self.echo*sin(d)*sqrt(self.allowed_pilot(d,target))
        opt=minimize_scalar(lambda d:-noise(d),bounds=(0,d0),
                            method="bounded",options=dict(xatol=1e-14))
        d=opt.x
        low=noise(d)
        # For a tighter upper check use convexity of cos(n*delta) in
        # x=sin^2(delta/2) on this arc. The maximum over nonnegative
        # vectors preserves convexity. Replace lambda by its chord and
        # majorise eta=(lambda-T)/(lambda-g) by its tangent at the
        # midpoint value. Then maximise 4x(1-a)*(intercept+slope*x).
        mx=0.
        grid=np.linspace(0.,sin(d0/2)**2,401)
        levels=[self.best(2*asin(sqrt(x))) for x in grid]
        for a,b,lo,hi in zip(grid[:-1],grid[1:],levels[:-1],levels[1:]):
            mid=(lo+hi)/2
            slope=(hi-lo)/(b-a)*(target-self.g)/(mid-self.g)**2
            intercept=(mid-target)/(mid-self.g)-slope*(a+b)/2
            x=max(a,min(b,-intercept/(2*slope)))
            up=self.echo*sqrt(max(0.,4*x*(1-a)*(intercept+x*slope)))
            mx=max(mx,up)
        assert low<=mx*(1+5.e-13) and mx/low<1.000002
        return low,d,self.allowed_pilot(d,target),mx

    def guarantee(self,eta,error):
        if not 0<eta<1 or error<0:
            raise ValueError("choose a positive energy split and a nonnegative error")
        rel=error/(sqrt(eta)*self.echo)
        if rel>sin(self.max_angle):
            raise ValueError("angle beyond the small-arc theorem")
        return eta*self.g+(1-eta)*self.best(asin(rel))


def validate():
    from itertools import product
    rng=np.random.default_rng(880)
    tests=hits=0
    for n in (2,3,6,8,31,115):
        for p in (.003,P,.25,.87):
            for s in (1.,.9):
                model=Robust(n,p,s)
                assert abs(model.best(0.)-lossy(p,n,s)[1])<3e-14
                for d in (.23*model.max_angle,.77*model.max_angle):
                    v=model.train(d)
                    val=model.best(d)
                    assert abs(np.linalg.norm(v)-1)<1e-13
                    assert np.linalg.norm(model.gram(d)@v-val*v)<1.e-12
                    theta=np.full(n-1,d)
                    assert abs(model.delivery(v,theta)-val)<3e-14
                    assert abs(model.delivery(v,-theta)-val)<3e-14
                    if n<=8:
                        for signs in product((-1,1),repeat=n-1):
                            assert model.delivery(v,d*np.array(signs))>val-3e-14
                            hits+=1
                    for j in range(12):
                        phases=rng.uniform(-d,d,n-1)
                        assert model.delivery(v,phases)>val-3e-14
                        arbitrary=rng.normal(size=n)+1j*rng.normal(size=n)
                        arbitrary/=np.linalg.norm(arbitrary)
                        avg=sum(model.delivery(arbitrary,f*theta) for f in (1,-1))/2
                        assert avg<=val+1e-13
                        assert abs(avg-np.vdot(arbitrary,model.gram(d)@arbitrary))<1e-13
                        tests+=1
    print("Endpoint sign strings",hits,"random phase histories and complex controls",tests)


def run():
    validate()
    a=Robust()
    assert abs(a.g-robust(P,N))<1e-14
    print("unobserved, ideal, echo amplitude per pilot amplitude",a.g,a.best(0),a.echo)
    d0=a.phase_tolerance()
    print("phase half-width without pilot, robust choice",d0,d0*180/pi)
    print("eta, optimised angle / rad, nominal angle / rad, absolute matched error allowed")
    nominal=optimal_train(P,N).real
    for eta in (0.,.0001,.001,.002,.003,.004,.005):
        d=a.phase_tolerance(eta)
        angle=brentq(lambda d:eta*a.g+(1-eta)*(nominal @ a.gram(d) @ nominal)-.5,
                     0,a.max_angle,xtol=1e-15)
        print(eta,d,angle,a.echo*sqrt(eta)*sin(d))
    bound=brentq(lambda s:lossy(P,N,s)[1]-.5,.99,1.,xtol=1e-15)
    print("largest one-way power loss for known phase",1-bound)
    print("loss, max absolute error, angle, pilot energy, upper check, error / echo, dB energy ratio")
    for loss in (0.,.000025,.00005,.000075,.00009):
        a=Robust(survival=1-loss)
        low,d,eta,upper=a.best_noise()
        print(loss,low,d,eta,upper,sin(d),20*np.log10(low),flush=True)
        assert abs(a.guarantee(eta,low)-.5)<1e-13
        pilot=a.echo*sqrt(eta)
        v=a.train(d)
        # Indistinguishable opposite endpoints. Receiver sees different fields.
        measurement=pilot*cos(d)
        for sign in (1,-1):
            z=pilot*np.exp(1j*sign*d)
            assert abs(abs(measurement-z)-low)<1e-15
            actual=a.delivery(v,np.full(N-1,sign*d))
            assert abs(eta*a.g+(1-eta)*actual-.5)<2e-13
        for alpha in np.linspace(-pi,pi,59):
            z=pilot+low*np.exp(1j*alpha)
            phi=np.angle(z)
            assert abs(phi)<=d+1e-12
            assert a.delivery(v,np.full(N-1,phi))>=a.best(d)-1.e-13
    print("All single-pilot threshold checks passed.")


if __name__=="__main__":
    run()
