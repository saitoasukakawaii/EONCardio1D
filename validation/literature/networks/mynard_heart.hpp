#pragma once
// Independent validation model, cgs except for pressure in mmHg.
// Mynard & Smolich (2015) T5–T15, corrected by doi:10.1007/s10439-016-1564-z.
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace mynard396 {
using Vec=std::vector<double>;
using Four=std::array<double,4>;
inline constexpr double conv=1333.22368,rho=1.06;

enum class AtrialMode { erratum, table, net };

inline AtrialMode atrialMode(std::string_view name) {
    if(name=="erratum" || name=="text")return AtrialMode::erratum;
    if(name=="table")return AtrialMode::table;
    if(name=="net")return AtrialMode::net;
    throw std::invalid_argument("unknown piston mode");
}

inline const char* modeName(AtrialMode mode) {
    if(mode==AtrialMode::table)return "table";
    return mode==AtrialMode::net ? "net" : "erratum";
}

inline double coefficient(AtrialMode mode,int atrium) {
    if(atrium<0 || atrium>1)throw std::invalid_argument("atrium index");
    // The original table transposed the atrial coefficients.
    if(mode==AtrialMode::table)return atrium==0 ? .033 : .050;
    return atrium==0 ? .050 : .033;
}

struct Edge{
    int a,b,kind,ab,ba;
    double r=0,pref=0;
    int layer=0,part=0;
    double q=0,g=0,source=0,velocityTerm=0,integral=0;
};

struct Layer{int a,b,region;double depth,v1,v2,weight,im=0;};

struct Heart{
    // RA, LA, LV, RV. The outflow port is at the ventricular tract inlet.
    Four initial{67,71,136,172},rest{7,3,10,40},ks{.0005,.00025,.0005,.001};
    Four z{},E{},sept{},scale{};
    double pc=0;
    AtrialMode mode=AtrialMode::erratum;
    std::array<int,4> valve{},exit{};
    static double shape(double t,bool atrial){
        double u=std::pow(t/(atrial?.042:.215),atrial?1.99:1.32);
        double v=std::pow(t/(atrial?.138:.362),atrial?11.2:21.9);
        return u/((1+u)*(1+v));
    }
    Heart(){
        Four lo{.045,.09,.07,.035},hi{.09,.13,2.8,.45};
        for(int j=0;j<4;j++){
            double peak=0;
            for(int k=0;k<8000;++k)peak=std::max(peak,shape(.0001*k,j<2));
            scale[j]=(hi[j]-lo[j])/peak;
        }
    }
    void update(double t,const Vec& volume,const std::vector<Edge>& links){
        Four fw{.045,.09,.07,.035};
        pc=.5*std::exp((std::accumulate(volume.begin(),volume.begin()+4,0.)+222.-641.)/40.);
        for(int j=0;j<4;j++){
            double phase=t-(j<2?.65:0.);
            phase-=.8*std::floor(phase/.8);
            fw[j]+=scale[j]*shape(phase,j<2);
        }
        for(int j=0;j<4;j++){
            sept[j]=(fw[j]+fw[j^1])*(j<2?2.:6.);
            E[j]=fw[j]*sept[j]/(fw[j]+sept[j]);
            if(j<2){
                // T6. j=0 is RA, paired with RV (3), and j=1 is LA,
                // paired with LV (2). Positive qV denotes ejection.
                double qv=links[exit[3-j]].q;
                if(mode==AtrialMode::net)qv-=links[valve[j]].q;
                E[j]-=coefficient(mode,j)*qv/conv;
            }
            if(!(E[j]>0) || !std::isfinite(E[j]))throw std::runtime_error("nonpositive chamber elastance");
        }
    }
    double external(const Layer& l,const Vec& p,const Vec& v)const{
        int k=l.region==1?3:2;
        double outer=l.region==2?p[3]:pc;
        return outer+l.depth*(p[k]-outer)+8.2*p[k]/(v[k]-rest[k]);
    }
    void advanceGates(double h,const Vec& p,std::vector<Edge>& edges){
        const Four area{6,5.1,4.9,5.7},length{2,2,1,1.5};
        for(int j=0;j<4;j++){
            auto& f=edges[valve[j]];
            double dp=(p[f.a]-p[f.b])*conv;
            double k=dp>0?(j==0?.03:.02):(j<2?.04:.02);
            z[j]+=((dp>0?1.:0.)-z[j])*(-std::expm1(-k*h*std::abs(dp)));
            double a=z[j]*area[j];
            f.g=f.source=0;
            if(a>1.e-8){
                double m=rho*length[j]/(a*h*conv);
                double r=rho*std::abs(f.q)/(2*a*a*conv);
                f.g=1/(m+r);f.source=f.g*m*f.q;
            }
        }
    }
};
} // namespace mynard396
