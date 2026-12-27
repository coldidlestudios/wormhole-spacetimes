// Independent radio pulse verification. No ODE library, spectral table,
// asymptotic wave expansion, transfer function, FFT or delay approximation.
// C++17. Input arguments: lambda, slots, steps_per_roundtrip, exterior,
// spatial_correction (0 or 1), rise_slots (-1 for the repeated train). An exterior of 0 tests free space.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>

struct Wave {
    double x=0.,y=0.;
    double e() const { return x*x+y*y; }
};

int main(int argc,char** argv) {
    if(argc!=7) return 2;
    const double lam=std::atof(argv[1]), exterior=std::atof(argv[4]), rise=std::atof(argv[6]);
    const int N=std::atoi(argv[2]), nt=std::atoi(argv[3]), correction=std::atoi(argv[5]);
    if(!(lam>1.e-60 && lam<.3 && N>=1 && N<=500 && nt>10 && nt<=8192 &&
         exterior>=0 && exterior<=1200 && (rise>=0 || rise==-1) && rise<N/2.)) return 3;
    const double pi=std::acos(-1.), k=.3, d=lam*lam/(1+lam*lam);
    auto optical=[d](double y) {return (2-d)*y+d*std::sinh(2*y)/2;};
    const double b=optical(std::asinh(std::sqrt(.5/d))), delay=4*b;
    const double h=delay/nt;
    if(h>.85) return 4;
    const int m=int(std::ceil((b+exterior)/h)), count=2*m+1;
    if(count>1000000) return 5;
    std::vector<Wave> a(count+2),u(count+2),c(count+2),aa(count+2),cc(count+2);
    std::vector<double> weight(count+2),g(count+2);
    for(int j=0;j<=m;++j) {
        double x=j*h, lo=0.,hi=std::asinh(std::sqrt((x+1.)/d));
        for(int it=0;it<80;++it) {
            double mid=(lo+hi)/2;
            if(optical(mid)>x) hi=mid;
            else lo=mid;
        }
        double z=d*std::pow(std::sinh((lo+hi)*.5),2);
        double V=2*(z+d)/std::pow(1+z,3);
        // Smoothly remove the far tail over the outer half of each exterior.
        if(!exterior) V=0.;
        else if(x>b+exterior/2)
            V*=std::pow(std::sin(pi*std::max(0.,(b+exterior-x)/exterior)),2);
        // Optional leading spatial-error cancellation at carrier k.
        if(correction) V*=1.+h*h*(V+k*k)/12.;
        double w=V*h;
        weight[m+1+j]=weight[m+1-j]=w;
        g[m+1+j]=g[m+1-j]=.5*w/(1.+w*h/4.);
    }
    double lo=0.,hi=pi/(N+1),q=1.-.020329134083259325;
    for(int i=0;i<70;i++) {
        double mid=(lo+hi)*.5;
        if(std::sin((N+1)*mid)>q*std::sin(N*mid)) lo=mid;
        else hi=mid;
    }
    const double angle=(lo+hi)*.5;
    double incident=0.,out=0.,before=0.,reflected=0.;
    for(int it=0;it<N*nt+count-1;++it) {
        double t=(it+.5)/nt;
        Wave pulse;
        if(it<N*nt) {
            double v=std::sin(angle*(N-t));
            if(rise==-1)
                v=std::sin(angle*(N-std::floor(t)))*std::pow(std::sin(pi*t),2);
            if(rise>0 && std::min(t,N-t)<rise)
                v*=std::pow(std::sin(pi*std::min(t,N-t)/(2*rise)),2);
            pulse={v*std::cos(k*delay*t),-v*std::sin(k*delay*t)};
        }
        a[1]=pulse;
        c[count]={};
        incident+=pulse.e();
        // Waves travel exactly one cell on each link. At a point scatterer
        // U_t = a+c-w U/2. Use midpoint U for both the jump and the update.
        for(int j=1;j<=count;++j) {
            const double f=a[j].x+c[j].x, r=a[j].y+c[j].y;
            const double p=g[j]*(u[j].x+.5*h*f), s=g[j]*(u[j].y+.5*h*r);
            aa[j+1]={a[j].x-p,a[j].y-s};
            cc[j-1]={c[j].x-p,c[j].y-s};
            u[j].x+=h*(f-p);
            u[j].y+=h*(r-s);
        }
        if(it<count-1) before+=aa[count+1].e();
        else out+=aa[count+1].e();
        reflected+=cc[0].e();
        a.swap(aa);
        c.swap(cc);
    }
    double stored=0.;
    for(int j=1;j<=count;++j){
        stored+=weight[j]*u[j].e()/(2*h);
        if(j>1)stored+=a[j].e();
        if(j<count)stored+=c[j].e();
    }
    double balance=(out+reflected+stored+before)/incident-1.;
    std::printf("b %.9f h %.9f X %.0f correction %d rise %.2f time_fraction %.12f balance %.3g pre %.2g\n",
        b,h,exterior,correction,rise,out/incident,balance,before/incident);
    if(before!=0. || !(std::abs(balance)<2.e-9) || (!exterior && std::abs(1.-out/incident)>1.e-10))return 6;
    return 0;
}
