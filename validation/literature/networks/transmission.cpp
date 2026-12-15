// Periodic linearized 1D comparison driver. SI units, exp(+i omega t).
#include <eoncardio1d/TerminalLoad.hpp>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
#include <stdexcept>

namespace {
using C=std::complex<double>;
using eon::cardio1d::TerminalLoad;
constexpr double pi=std::numbers::pi;
struct Tube {
    double length,r0,r1,h0,h1,e0,e1,k0,k1,mu;
    // e: tangent of the effective hoop stress with the current-area
    // prefactor differentiated. k: viscous modulus. Both in SI.
    void write(double rho,C s,int divisions) const {
        C a=1,b=0,c=0,d=1;
        for(int j=0;j<divisions;++j) {
            double f=(j+.5)/divisions,dx=length/divisions;
            double r=std::lerp(r0,r1,f),h=std::lerp(h0,h1,f),area=pi*r*r;
            const C E=std::lerp(e0,e1,f)+s*std::lerp(k0,k1,f);
            const C z=(8*mu/(r*r)+rho*s)/area;
            const C y=s*2.*area*r/(h*E);
            const C arg=dx*std::sqrt(z*y);
            const C m=std::cosh(arg),w=std::abs(arg)<1e-7?1.+arg*arg/6.:std::sinh(arg)/arg;
            const C u=dx*z*w,v=dx*y*w;
            // [Pup,Qup] = M [Pdown,Qdown]; cascade from the proximal end.
            C aa=a*m+b*v,bb=a*u+b*m,cc=c*m+d*v,dd=c*u+d*m;
            a=aa;b=bb;c=cc;d=dd;
        }
        if(s==C{}) {
            // Exact Poiseuille resistance for a linearly tapered segment.
            b=8*mu*length*(r0*r0+r0*r1+r1*r1)/(3*pi*std::pow(r0*r1,3));
        }
        // Symmetric nodal admittance using det(M)=1, avoiding cancellation.
        for(C v:{d/b,-1./b,a/b}) {
            if(!std::isfinite(std::abs(v)))throw std::runtime_error("nonfinite two-port");
            std::cout<<v.real()<<' '<<v.imag()<<' ';
        }
        std::cout<<'\n';
    }
};
}
int main() try {
    int n,m,h,div;
    double rho,period;
    if(!(std::cin>>n>>m>>h>>div>>rho>>period) || n<1 || n>10000 ||
       m<1 || m>n || h<1 || h>256 || div<1 || div>128 || !(rho>0 && period>0))
        throw std::invalid_argument("transmission controls");
    std::vector<Tube> tubes(n);
    std::vector<TerminalLoad> loads(m);
    for(auto& x:tubes) {
        if(!(std::cin>>x.length>>x.r0>>x.r1>>x.h0>>x.h1>>x.e0>>x.e1>>x.k0>>x.k1>>x.mu)
           || !(x.length>0 && x.r0>0 && x.r1>0 && x.h0>0 && x.h1>0 && x.e0>0 &&
                x.e1>0 && x.mu>0 && x.k0>=0 && x.k1>=0))
            throw std::invalid_argument("tube");
    }
    for(auto& l:loads) {
        if(!(std::cin>>l.rp>>l.rd>>l.compliance))throw std::invalid_argument("load");
        l.reservoir=0;
        l.validate();
    }
    std::cout<<std::setprecision(17);
    for(int k=0;k<=h;++k) {
        const C s{0.,2*pi*k/period};
        for(const auto& t:tubes)t.write(rho,s,div);
        for(const auto& l:loads) {
            const C y=1./(l.rp+l.rd/(1.+s*l.rd*l.compliance));
            std::cout<<y.real()<<' '<<y.imag()<<" 0 0 0 0\n";
        }
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 1;
}
