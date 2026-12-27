"""Generate print figures for the five articles from the calculation modules."""
from pathlib import Path
import math
import argparse
import matplotlib as mpl
mpl.use("svg")
from matplotlib import pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter
import numpy as np

OUTPUT=Path(__file__).resolve().parent.parent/"figures"
mpl.rcParams.update({
    "font.family":"STIXGeneral","font.size":9.3,"mathtext.fontset":"stix",
    "xtick.labelsize":8.25,"ytick.labelsize":8.25,"axes.labelpad":2,
    "axes.linewidth":.64,"axes.grid":False,"xtick.direction":"in","ytick.direction":"in",
    "xtick.top":True,"ytick.right":True,"legend.frameon":False,
    "legend.fontsize":8.2,"legend.labelspacing":.25,"legend.borderpad":.25,
    "legend.handlelength":2,"legend.handletextpad":.5,"lines.linewidth":1.2,
    "axes.axisbelow":True,"svg.hashsalt":"wormholes-print-1",
    "savefig.transparent":True,"axes.formatter.useoffset":False,
    "mathtext.default":"it",
})
ink="0.05"
gray="0.35"
pale="0.90"

def panel(height=2.1,left=.167,right=.967,bottom=.192,top=.944):
    fig,ax=plt.subplots(figsize=(3.435,height))
    fig.subplots_adjust(left=left,right=right,bottom=bottom,top=top)
    return ax

def save(ax,name):
    OUTPUT.mkdir(exist_ok=True)
    fig=ax.get_figure()
    fig.savefig(OUTPUT/(name+".svg"),metadata={"Date":None})
    plt.close(fig)

def zero(ax):
    ax.axhline(0,c=gray,lw=.62,zorder=0.8)

def polarplots():
    from scipy.integrate import solve_ivp
    from polar_scattering import special,reflection_zero
    from waves import _outgoing
    ell=2
    m=2*reflection_zero(ell)
    k=np.sort(np.r_[np.linspace(.55,3,517),1.5,m/2])
    x0=95.
    a,b=_outgoing(k,x0,6,True,None,12)
    current=(a.conjugate()*b).imag
    def rhs(x,v):
        f,p=v.reshape(2,-1)
        return np.concatenate((p,(6/(1+x*x)-3/(1+x*x)**2-k*k)*f))
    sol=solve_ivp(rhs,(x0,0),np.concatenate((a,b)),rtol=2.e-12,atol=1.e-13,method="DOP853")
    assert sol.success
    f,p=sol.y[:,-1].reshape(2,-1)
    w=(f.conjugate()*p).real/current
    t=1/(1+w*w)
    r=w*w*t
    mask=k!=m/2
    s=np.zeros_like(k)
    s[mask]=r[mask]*(4*k[mask]*m/(4*k[mask]**2-m**2))**2
    s[~mask]=abs(special(ell)[1][0,0])**2
    for x,v in [(1.5,4.45401911-1+.07974811775),(m/2,.080606922005)]:
        assert abs(np.interp(x,k,s)-v)<.003
    assert np.max(np.abs(t+r-1))<1e-14
    ax=panel(2.31,left=.138,bottom=.18)
    zero(ax)
    ax.axvline(m/2,color=".46",lw=.64,ls=":")
    ax.plot(k,s+r,c=ink)
    ax.plot(k,t,ls="--",c=gray)
    ax.plot(k,-s,ls="-.",c=ink)
    ax.set(ylim=(-4.35,5.15),xlim=(.55,3.05),ylabel="Signed flux / incident flux",
           xlabel=r"Dimensionless frequency $k=\omega a$",yticks=[-4,-2,0,1,3,5])
    ax.text(2.07,3.83,r"$R_g$",fontsize=10.2)
    ax.text(2.70,1.48,r"$T$",fontsize=10.2)
    ax.text(2.09,-2.84,r"$R_s$",fontsize=10.2)
    save(ax,"flux")
    ax=panel(2.07,left=.176,bottom=.21)
    ax.axvline(m/2,c=".5",lw=.68,ls=":")
    ax.plot(k,s+r,label="Polar",c=ink)
    ax.plot(k,r,label="Axial",ls="--",c=gray)
    ax.plot([m/2],[s[~mask][0]],marker="o",ms=4.6,c=ink)
    ax.plot([m/2],[0],marker="s",ms=4.4,c=gray)
    ax.set(ylim=(-.012,.233),xlim=(2.26,2.71),ylabel="Reflected gravitational fraction",
           xlabel=r"Dimensionless frequency $k=\omega a$",xticks=[2.3,2.4,2.5,2.6,2.7])
    ax.text(2.465,.088,"0.08061",fontsize=8.4)
    ax.legend(loc="upper right")
    save(ax,"polar-zero")

def fieldplots():
    from waves import scatter
    from broad import shooting
    from verify_waves import threshold
    k=np.geomspace(.001,.32,43)
    ax=panel(2.02,left=.199,bottom=.215)
    ax.semilogx(k,[scatter(v)[0]/v**6 for v in k],color=ink)
    ax.axhline(threshold(1),color=gray,ls="--",lw=.86)
    ax.text(.00155,.0249,r"$16/(81\pi^2)$",fontsize=9)
    ax.set(xlabel=r"Dimensionless frequency $k$",ylabel=r"Dipole power $T/k^6$",
           ylim=(.019,.0268),xlim=(.001,.32),yticks=[.02,.022,.024,.026])
    save(ax,"threshold")
    ax=panel(2.17,left=.168,bottom=.196)
    cut=np.linspace(0,580,1161)
    logt=[v for _,v,_ in shooting(.3,4,cut,1e-11)]
    turn=np.sqrt((2/.09)**4-1)
    ax.plot(cut,logt,c=ink)
    ax.axvline(turn,c=gray,ls="--",lw=.8)
    ax.set(xlim=(0,580),ylim=(-221,8),xlabel=r"Truncation radius $X$",
           ylabel=r"$\log_{10} T(X)$",yticks=[0,-50,-100,-150,-200])
    for v in (50,100,280):
        h=np.interp(v,cut,logt)
        ax.plot(v,h,marker="o",ms=4.3,c=ink,mec="white",mew=.5)
        ax.annotate(str(v),(v,h),(v+20,h+5),fontsize=8)
    ax.text(473,-21,r"$x_{\mathrm{t}}$",ha="right",fontsize=9)
    save(ax,"cut")
    ax=panel(2.07,left=.16,right=.946,bottom=.21)
    x=np.geomspace(1,1e3,180)
    al=np.arctan(1/x)
    ax.loglog(x,x*al,c=ink)
    ax.loglog(x,x*al**2/math.pi,c=gray,ls="--")
    ax.text(6,.364,r"$C_-=-M$",fontsize=8.55)
    ax.text(13,.0062,r"$U=0$",fontsize=8.55)
    ax.set(xlim=(1,1000),ylim=(.00013,2),xlabel=r"Source distance $d/a$",
           ylabel=r"Relative potential $d|\Phi(-d)|/M$")
    save(ax,"monopole")

def companionplots():
    from scipy.optimize import brentq
    r=np.linspace(1.,3.4,721)
    L=6
    mu,m,q=2.,1.,10.
    vals=[]
    for x in r:
        F=(1-1/x)**2
        b=np.array([mu,-2/x,np.sqrt(L)*m/(q*x)])
        d=np.array([0.,np.sqrt(L),m])
        shift=F/x**3*(-2*x+6-4/x)
        U=F/x**2*(np.outer(b,b)+np.outer(d,d))
        V=U-np.diag([shift,0,0])
        assert abs(np.linalg.eigvalsh(U)[0])<1e-14
        vals.append(np.linalg.eigvalsh(V)[0])
    vals=np.array(vals)
    assert np.all(vals[(r>1)&(r<2)]<0) and np.all(vals[r>2]>0)
    a=panel(2.12,left=.16,bottom=.205,right=.955)
    zero(a)
    a.axvspan(1,2,facecolor=pale,zorder=0)
    a.plot(r,1e3*vals,c=ink)
    a.plot([2],[0],marker="o",ms=3.35,c=ink)
    a.set(xlim=(1,3.4),xlabel=r"Radius $r/a$",
          ylabel=r"$10^3 a^2\,\lambda_{\min}(V)$",xticks=[1,1.5,2,2.5,3,3.4])
    save(a,"exterior")
    def F(x):
        return (x-1)*(3*x+1)/(3*x**2)
    def p(x):
        return 1/(x*(3*x+1))
    S=brentq(lambda x:299792458**2/1.e8*np.sqrt(F(x))*p(x)-9.8,2,1e6)
    def terms(x):
        gamma=S*(3*x+1)/(x*(3*S+1))
        speed=-(gamma**2-1)*(x+1)/(3*x**4)
        return speed+gamma**2*F(x)*p(x)/x,speed
    root=brentq(lambda x:terms(x)[0],1,3)
    assert abs(root-1.80605)<1e-6 and abs(terms(2)[0]-.005793875)<1e-8
    x=np.linspace(1.5,3.5,450)
    a=panel(2.1,left=.175,bottom=.206)
    zero(a)
    for curve,style,color,label in zip(terms(x),["-","--"],[ink,gray],
                                       ["Full coefficient","Velocity term"]):
        a.plot(x,curve*1e3,c=color,ls=style,label=label)
    a.plot([root],[0],marker="o",ms=3.7,c=ink)
    a.annotate("1.80605",(root,0),(1.62,16),fontsize=8.15,
               arrowprops=dict(arrowstyle="-",color=gray,lw=.6))
    a.set(xlim=(1.5,3.5),ylim=(-94,28),xticks=[1.5,2,2.5,3,3.5],
          xlabel=r"Radius $r/r_0$",ylabel=r"$10^3 K_{\perp}$")
    a.legend(loc="lower right")
    save(a,"transverse")

def signalplots():
    from deadline import optimum,optimal_train,pass_train,flat
    from packet import gaussian
    from tides import domain,local
    from precision import Robust
    from elastic import contour
    from waves import scatter
    from scipy.integrate import solve_ivp

    p=.020329134083259325
    n=115
    a=panel(2.14,left=.157,right=.968,bottom=.202)
    for lam,style,color in ((.00629988895756,"-",ink),(.0777164023063,"--",gray)):
        d=lam**2/(1+lam**2)
        y0=np.arcsinh(np.sqrt(24/d))
        y=np.linspace(-y0,y0,3201)
        z=d*np.sinh(y)**2
        a.plot((2-d)*y+d*np.sinh(2*y)/2,2*(d+z)/(1+z)**3,ls=style,c=color,
               label=r"$\lambda=$"+f"{lam:.5f}")
    a.axhline(.09,c=gray,lw=.9,ls=":")
    a.text(0,.103,r"$k^2=0.09$",ha="center",fontsize=8.6)
    a.set(xlim=(-22,22),xticks=[-20,-10,0,10,20],ylim=(0,.327),yticks=[0,.1,.2,.3],
          xlabel=r"Optical distance $s$",ylabel=r"Dipole potential $V$")
    a.set(ylim=(0,.382))
    a.legend(loc="upper center",ncol=2,borderaxespad=.10,handlelength=1.7,
             columnspacing=1.75,fontsize=8.25)
    save(a,"dipole")

    a=panel(2.12,left=.154,right=.965,bottom=.206)
    dk=np.linspace(-2,2,181)
    for lam,style,color,b in ((.00629988895756,"-",ink,"11.33"),
                               (2.44881110517e-6,"--",gray,"27.03")):
        power=[scatter(.30+1.e-3*v,lam=lam,tol=2.e-10)[0] for v in dk]
        assert abs(power[len(dk)//2]-1)<1.e-8
        a.plot(dk,power,ls=style,c=color,label=r"$b=$"+b)
    a.axhline(.5,c=gray,ls=":",lw=.7)
    a.set(xlim=(-2,2),xticks=range(-2,3),ylim=(0,1.04),yticks=[0,.25,.5,.75,1],
          xlabel=r"Frequency offset $10^3(k-0.30)$",ylabel=r"Transmitted power fraction $T$")
    a.legend(loc="upper left")
    save(a,"linewidth")

    a=panel(2.18,left=.178,right=.967,bottom=.218)
    x=np.geomspace(.001,8,180)
    for phi,style,color in [(0,"-",ink),(math.pi,"--",gray)]:
        a.loglog(x,[gaussian(p,phi,i) for i in x],ls=style,c=color)
    a.axhline(p/(2-p),c=gray,lw=.85,ls=":")
    a.scatter([.02],[gaussian(p,0,.02)],s=15,c=ink,zorder=3)
    a.text(.00155,.24,r"$\psi_0=0$")
    a.text(.00155,.00021,r"$\psi_0=\pi$")
    a.text(.00155,.0166,r"$P/(2-P)$",fontsize=8.6)
    a.set(xlim=(.001,8),ylim=(6.e-5,1.55),yticks=[1e-4,1e-3,.01,.1,1],
          xlabel=r"Scaled spectral width $D\sigma_k$",ylabel="All-time received energy fraction")
    save(a,"bandwidth")

    a=panel(2.08,left=.157,bottom=.218)
    count=np.unique(np.rint(np.geomspace(1,2000,330)).astype(int)).tolist()
    a.semilogx(count,[optimum(p,j)[0] for j in count],c=ink,label="Optimal weights")
    a.semilogx(count,[flat(p,j) for j in count],c=gray,ls="--",label="Equal weights")
    h=optimum(p,n)[0]
    a.plot([1,n,n],[.5,.5,0],ls=":",c=gray,lw=.85)
    a.plot(n,h,"o",c=ink,ms=3.7)
    a.annotate("115",(n,h),(18,.598),fontsize=8.4,ha="center",
               arrowprops=dict(arrowstyle="-",color=ink,lw=.6))
    a.set(xlim=(1,2000),ylim=(0,1.04),yticks=[0,.25,.5,.75,1],
          xlabel=r"Number of round trips $N$",ylabel="Received energy fraction")
    a.legend(loc="upper left",fontsize=8)
    save(a,"deadline")

    a=panel(2.16,left=.166,right=.959,bottom=.20)
    j=np.arange(161)
    f=optimal_train(p,n)
    y=pass_train(p,np.pad(f,(0,len(j)-n)))
    assert abs(sum(abs(y[:n])**2)-h)<1.e-12
    a.axvspan(n,160,color=pale,lw=0)
    a.axvline(n,c=gray,lw=.7,ls=":")
    a.plot(j[:n],abs(f),c=ink,label="Incident")
    a.plot(j,abs(y),c=gray,ls="--",label="Received")
    a.text(137.5,.12,"Late",ha="center",fontsize=8.35)
    a.set(xlim=(0,160),xticks=[0,40,80,115,160],ylim=(0,.142),yticks=[0,.04,.08,.12],
          xlabel=r"Interval index $j$",ylabel="Amplitude magnitude")
    a.legend(loc="lower center",bbox_to_anchor=(.414,.005),borderaxespad=0.,fontsize=8.2)
    save(a,"train")

    a=panel(2.16,left=.156,right=.965,bottom=.21)
    for loss,color,style in [(0.,ink,"-"),(5.e-5,gray,"--")]:
        model=Robust(survival=1.-loss)
        best,d,eta,_=model.best_noise()
        xx=np.linspace(0,model.phase_tolerance(),121)
        pilots=np.array([model.allowed_pilot(t) for t in xx])
        y=model.echo*np.sqrt(pilots)*np.sin(xx)
        a.plot(100*pilots,1e6*y,color=color,ls=style,label=f"{int(loss*1e6)} ppm")
        a.scatter(100*eta,1e6*best,color=color,s=12)
    a.set(xlim=(0,.6),xticks=[0,.1,.2,.3,.4,.5,.6],ylim=(0,3.35),yticks=[0,1,2,3],
          xlabel=r"Pilot energy share $100\eta$ (%)",ylabel=r"Error limit $10^6\epsilon$")
    a.legend(loc="lower right",bbox_to_anchor=(.92,.045),handlelength=1.65)
    save(a,"pilot")

    a=panel(2.27,left=.151,right=.962,bottom=.195)
    a.axvline(0,c=gray,lw=.75,ls=":")
    for lam,style,color in [(.1,"--",gray),(.004,"-",ink)]:
        d,ymax=domain(lam,1.,1.5)
        y=np.linspace(-ymax,ymax,3601)
        def rhs(u,x):
            elapsed,_,_,kr,kt=local(u,d,1.)
            return elapsed*np.array([x[1],-kr*x[0],x[3],-kt*x[2],1.])
        sol=solve_ivp(rhs,(-ymax,ymax),[1.,0.,1.,0.,0.],t_eval=y,
                      atol=1.e-12,rtol=1.e-11,method="DOP853")
        assert sol.success
        clock=sol.y[-1]-sol.y[-1,-1]/2
        a.plot(clock,sol.y[0],ls=style,c=color,label=r"$\lambda=$"+str(lam))
        a.plot(clock,sol.y[2],ls=style,c=color)
    a.text(.37,.746,"Radial",ha="center",fontsize=8.25)
    a.text(.265,1.71,"Transverse",ha="center",fontsize=8.25)
    a.set(xlim=(-.64,.64),xticks=[-.6,-.3,0,.3,.6],ylim=(.65,2.1),yticks=[.8,1,1.3,1.6,1.9],
          xlabel=r"Proper time from the throat $\sigma$",ylabel=r"Relative separation $J/J_{\rm in}$")
    a.legend(loc="upper left",fontsize=8.1)
    save(a,"jacobi")

    a=panel(2.08,left=.16,bottom=.217)
    chi=np.linspace(0.,4.,181)
    a.plot(chi,[abs(contour(c)) for c in chi],c=ink)
    a.plot([1],[abs(contour(1.))],"o",c=ink,ms=3.8)
    a.annotate(r"$\mathcal{F}(1)=0.28334$",(1,abs(contour(1.))),(1.48,.47),fontsize=8.6,
               arrowprops=dict(arrowstyle="-",color=gray,lw=.65))
    a.set(xlim=(0,4),xticks=[0,1,2,3,4],ylim=(0,1.05),yticks=[0,.25,.5,.75,1],
          xlabel=r"Scaled natural frequency $\chi=\nu\delta/E$",
          ylabel=r"Residual speed fraction $\mathcal{F}$")
    save(a,"oscillator")

GROUPS={"I":signalplots,"II":polarplots,"III":fieldplots,"IV":companionplots}
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("papers",nargs="*")
    for group in parser.parse_args().papers or GROUPS:
        GROUPS[group]()
