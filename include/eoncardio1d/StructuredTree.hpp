#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d::micro {
using Complex = std::complex<double>;
constexpr double pi = std::numbers::pi;
inline bool positive(double x) { return std::isfinite(x) && x > 0.; }

// Symmetric reciprocal two-port [aa av; av vv]. Both flows enter the bed.
template<class T> struct Y {
    T aa{}, av{}, vv{};
    Y operator+(const Y& b) const { return {aa+b.aa,av+b.av,vv+b.vv}; }
};
inline Y<Complex> series(Y<Complex> l,Y<Complex> r) {
    // Eliminate the common pressure with zero net flow at the junction.
    const auto d=l.vv+r.aa;
    return {l.aa-l.av*l.av/d,-l.av*r.av/d,r.vv-r.av*r.av/d};
}

struct Geometry {
    // SI units. Default paired pulmonary bed, Qureshi et al. (2014).
    double root=.002, cutoff=50e-6, exponent=2.76, asymmetry=.41;
    double rho=1060., mu=.004, arterialEhR=26000., venousEhR=26000.;
    bool strictMinimum=false; // require both daughters to fit before splitting
    // Single-ended Olufsen law only.
    double lengthRatio=50., k1=1.89e6, k2=-1834., k3=3.53e5, leafR=0.;
};

class Tree {
    struct Node { double radius; int left=-1,right=-1; };
    Geometry g;
    double arterialScale; // functional lumen change; anatomical lengths and topology stay fixed
    std::vector<Node> nodes; // postorder DAG indexed by powers of alpha,beta
    int build(int i,int j,double alpha,double beta,std::map<std::pair<int,int>,int>& index) {
        if(auto it=index.find({i,j});it!=index.end()) return it->second;
        if(i+j>512 || nodes.size()>=100000) throw std::invalid_argument("excessive tree size");
        Node n{g.root*std::pow(alpha,i)*std::pow(beta,j)};
        if(n.radius>g.cutoff && (!g.strictMinimum || n.radius*beta>=g.cutoff)) {
            n.left=build(i+1,j,alpha,beta,index);
            n.right=build(i,j+1,alpha,beta,index);
        }
        nodes.push_back(n);
        return index[{i,j}]=int(nodes.size()-1);
    }

    // Womersley series impedance per length, x^2=s*rho*r^2/mu.
    // s*rho/A * I0(x)/I2(x). Evaluate x I3/I2 by backward recurrence
    // to avoid subtracting nearly equal numbers at DC or overflowing I0.
    Complex longitudinal(double r,Complex s) const {
        const Complex x2=s*(g.rho*r*r/g.mu);
        const double x=std::sqrt(std::abs(x2));
        if(!std::isfinite(x)||x>1e6||s.real()<0.) throw std::invalid_argument("invalid Laplace frequency");
        Complex ratio{};
        for(int k=32+int(10*std::sqrt(x));k>=3;--k) ratio=x2/(2.*k+ratio);
        return (x2+8.+2.*ratio)*(g.mu/(pi*r*r*r*r));
    }
    static Y<Complex> tube(double r,double L,double stiffness,Complex z,Complex s) {
        if(!positive(stiffness)||!positive(L)) throw std::invalid_argument("invalid tube");
        const auto u=L*std::sqrt(z*s*(1.5*pi*r*r/stiffness));
        const auto conductance=1./(z*L);
        if(std::abs(u)<1e-4) {
            const auto v=u*u;
            const auto d=conductance*(1.+v/3.-v*v/45.);
            return {d,-conductance*(1.-v/6.+7.*v*v/360.),d};
        }
        const auto e=std::exp(-u), scale=conductance*u/(1.-e*e);
        const auto d=scale*(1.+e*e);
        return {d,-2.*scale*e,d};
    }
public:
    explicit Tree(Geometry geometry,double radiusRatio=1.):g(geometry),arterialScale(radiusRatio) {
        for(double v:{g.root,g.cutoff,g.exponent,g.asymmetry,g.rho,g.mu,g.lengthRatio,
                      g.arterialEhR,g.venousEhR,arterialScale})
            if(!positive(v)) throw std::invalid_argument("invalid microvascular parameters");
        if(g.asymmetry>1.||g.cutoff>g.root||!std::isfinite(g.leafR)||g.leafR<0.)
            throw std::invalid_argument("invalid branching or terminal resistance");
        const double a=std::pow(1.+std::pow(g.asymmetry,g.exponent/2.),-1./g.exponent);
        std::map<std::pair<int,int>,int> index;
        build(0,0,a,a*std::sqrt(g.asymmetry),index);
    }
    // s = i*2*pi*f for a spectrum, physical seconds throughout.
    Complex impedance(Complex s) const {
        std::vector<Complex> z;
        z.reserve(nodes.size());
        for(auto n:nodes) {
            const double r=n.radius*arterialScale;
            const auto y=tube(r,n.radius*g.lengthRatio,g.k1*std::exp(g.k2*r)+g.k3,longitudinal(r,s),s);
            Complex load=g.leafR;
            if(n.left>=0) load=1./(1./z[n.left]+1./z[n.right]);
            z.push_back(1./(y.aa-y.av*y.av*load/(1.+y.vv*load)));
        }
        return z.back();
    }
    static double arterialLength(double r) {
        const double cm=100.*r;
        return .01*(cm>=.005?15.75*std::pow(cm,1.10):1.79*std::pow(cm,.47));
    }
    // Equal pressure at both ports, dV/dP of all vessels with multiplicity.
    double compliance() const {
        std::vector<double> c;
        for(auto n:nodes) {
            const double r=n.radius;
            const double local=1.5*pi*r*r*(arterialScale*arterialScale*arterialLength(r)/g.arterialEhR+14.54*r/g.venousEhR);
            c.push_back(local+(n.left<0?0.:c[n.left]+c[n.right]));
        }
        return c.back();
    }
    Y<Complex> paired(Complex s) const {
        if(g.leafR!=0.) throw std::invalid_argument("paired leaves connect directly");
        std::vector<Y<Complex>> y;
        y.reserve(nodes.size());
        for(auto n:nodes) {
            const double r=n.radius,la=arterialLength(r),ra=r*arterialScale;
            const auto z=longitudinal(r,s);
            auto a=tube(ra,la,g.arterialEhR,arterialScale==1.?z:longitudinal(ra,s),s);
            const auto v=tube(r,14.54*r,g.venousEhR,z,s);
            if(n.left>=0) a=series(a,y[n.left]+y[n.right]);
            y.push_back(series(a,v));
        }
        return y.back();
    }
};

// Backward Euler convolution quadrature. Recover causal coefficients of
// Y((1-z)/h), never wrap the pressure history around a cardiac period.
inline std::vector<Y<double>> sampleWeights(const Tree& tree,bool paired,double h,std::size_t steps,
                                            std::size_t m,double radius) {
    if(!positive(h)||!positive(radius)||radius>1.||!steps||steps>m||m<4||(m&(m-1))||m>(1u<<26))
        throw std::invalid_argument("invalid CQ sampling grid");
    std::array<std::vector<Complex>,3> data;
    for(auto& x:data) x.resize(m);
    for(std::size_t k=0;k<=m/2;++k) {
        const auto s=(1.-std::polar(radius,2*pi*k/m))/h;
        const auto y=paired?tree.paired(s):Y<Complex>{1./tree.impedance(s),0.,0.};
        data[0][k]=y.aa; data[1][k]=y.av; data[2][k]=y.vv;
        if(k && k<m/2) for(auto& x:data) x[m-k]=std::conj(x[k]);
    }
    for(auto& x:data) {
        for(std::size_t i=1,j=0;i<m;++i) {
            std::size_t bit=m/2;
            for(;j&bit;bit>>=1) j^=bit;
            j^=bit;
            if(i<j) std::swap(x[i],x[j]);
        }
        for(std::size_t n=2;n<=m;n*=2) for(std::size_t j=0;j<n/2;++j) {
            const auto w=std::polar(1.,-2*pi*j/n);
            for(std::size_t i=j;i<m;i+=n) {
                const auto t=w*x[i+n/2];
                x[i+n/2]=x[i]-t;
                x[i]+=t;
            }
        }
    }
    std::vector<Y<double>> result(steps);
    for(std::size_t i=0;i<steps;++i) {
        const double d=m*std::pow(radius,double(i));
        result[i]={data[0][i].real()/d,data[1][i].real()/d,data[2][i].real()/d};
        for(auto v:{result[i].aa,result[i].av,result[i].vv})
            if(!std::isfinite(v)) throw std::runtime_error("nonfinite CQ weight");
    }
    return result;
}

inline std::vector<Y<double>> weights(const Tree& tree,bool paired,double h,std::size_t steps) {
    if(!positive(h)||!steps||steps>1u<<24) throw std::invalid_argument("invalid CQ grid");
    std::size_t m=4;
    while(m<4*steps) m*=2;
    return sampleWeights(tree,paired,h,steps,m,std::pow(1.e-12,1./m));
}

// A long simulation need not sample the entire horizon at every radius change.
// Resolve the decaying BE kernel on successively larger FFT grids. Check the
// absolute tail and the independently known first coefficient to detect wrap.
// Pressure history is retained, even if a later kernel requires more lags.
inline std::vector<Y<double>> regulatedWeights(const Tree& tree,bool paired,double h,std::size_t steps) {
    if(!positive(h)||!steps||steps>1u<<24) throw std::invalid_argument("invalid CQ grid");
    if(steps<=4096) return weights(tree,paired,h,steps);
    auto norm=[](const Y<double>& y){return std::max({std::abs(y.aa),std::abs(y.av),std::abs(y.vv)});};
    auto exact=[&](double s){
        if(!paired) return Y<double>{1./tree.impedance(s).real(),0.,0.};
        const auto y=tree.paired(s);
        return Y<double>{y.aa.real(),y.av.real(),y.vv.real()};
    };
    const auto dc=exact(0.),first=exact(1./h);
    const auto tolerance=1.e-10*norm(dc);
    for(std::size_t m=1024;m<4*steps;m*=2) {
        auto w=sampleWeights(tree,paired,h,m,m,1.);
        if(norm({w[0].aa-first.aa,w[0].av-first.av,w[0].vv-first.vv})>tolerance) continue;
        double tail=0.;
        while(w.size()>1 && tail+norm(w.back())<=tolerance) {
            tail+=norm(w.back());
            w.pop_back();
        }
        if(w.size()>m/2) continue;
        Y<double> sum{};
        for(auto y:w) sum=sum+y;
        if(norm({sum.aa-dc.aa,sum.av-dc.av,sum.vv-dc.vv})>2.*tolerance) continue;
        if(w.size()>steps) w.resize(steps);
        return w;
    }
    return weights(tree,paired,h,steps);
}
} // namespace eon::cardio1d::micro
