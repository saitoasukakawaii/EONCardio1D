// Autonomous hemodynamic experiment for PMR 86-Tapered-ADV and 218. SI throughout.
// The config may contain one initial snapshot. No forcing trace is read.
#include <eoncardio1d/LoadedNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
using namespace eon::cardio1d;
using Four=std::array<double,4>;
struct Bed { TerminalLoad load; int group; double u=0; };
double valve(double dp,double b,double k) {
    return dp>0 ? 2*dp/(b+std::sqrt(b*b+4*dp/(k*k))) : 0.;
}
int main(int argc,char** argv) try {
    if(argc!=3 || std::filesystem::exists(argv[2])) throw std::invalid_argument("need CONFIG.json NEW.csv");
    auto cfg=YAML::LoadFile(argv[1]);
    auto core=cfg["core"];
    const int beats=cfg["cycles"].as<int>();
    const auto mode=cfg["mode"].as<std::string>();
    const bool serial=mode=="serial";
    if((!serial && mode!="source") || beats<2 || beats>100 || cfg["solver"]["Period"].as<double>()!=1.)
        throw std::invalid_argument("experiment controls");
    const bool dyn=bool(core["dynamic"]);
    // Optional ADV C0: retain both original half capacitors and the
    // series RL branch. C2 sees C0.u but empties C0.u_C_d in the source.
    const bool hybrid=bool(cfg["C0"]);
    if(hybrid&&(dyn||serial||cfg["initial"]))throw std::invalid_argument("C0 controls");
    const auto [R0,I0,C0]=hybrid?cfg["C0"].as<std::array<double,3>>():std::array<double,3>{0.,1.,1.};
    double up0=0,down0=0,flux0=0;
    const auto K=dyn?Four{}:core["valves"].as<Four>();
    using Valves=std::array<std::array<double,6>,4>;
    auto dynamic=dyn?core["dynamic"].as<Valves>():Valves{};
    auto advanceValve=[&](int j,double dp,double h){
        auto& [z,flow,ko,kc,area,len]=dynamic[j];
        // Exact leaflet update over the frozen pressure drop, semi-implicit
        // signed quadratic drag. The 218 model permits reverse flow.
        const double target=dp>=0?1.:0.;
        z+=(target-z)*(-std::expm1(-h*std::abs(dp)*(dp>=0?ko:kc)));
        const double a=z*area,L=1050.*len/(a+1.e-14),B=1050./(2*a*a+1.e-14);
        const double x=flow+h*dp/L;
        flow=2*x/(1+std::sqrt(1+4*h*B/L*std::abs(x)));
        if(!std::isfinite(flow)||z< -1e-9||z>1.+1e-9)throw std::runtime_error("valve state");
        return flow;
    };
    const auto onset=dyn?0.:core["onset"].as<double>();
    const auto heart=core["chambers"].as<std::array<std::array<double,8>,4>>();
    const auto chain=core["vessels"].as<std::array<Four,11>>();
    Four V{},E{},P{};
    std::array<double,11> p{},q{};
    for(int i=0;i<4;++i)V[i]=heart[i][0];
    for(int i=0;i<11;++i)p[i]=chain[i][0];
    auto update=[&](double t){
        for(int j=0;j<4;++j){
            auto [init,v0,lo,hi,t1,t2,m1,m2]=heart[j];
            auto H=[&](double s){
                double x=std::pow(s/t1,m1);
                return x/((1+x)*(1+std::pow(s/t2,m2)));
            };
            if(dyn){
                // Dynamic config stores onset and starting phase in slots 6,7.
                double phase=t+m2-m1;
                phase-=std::floor(phase);
                const double pi=std::acos(-1.);
                double act=phase<t1?.5*(1-std::cos(pi*phase/t1)):
                    phase<t1+t2?.5*(1+std::cos(pi*(phase-t1)/t2)):0.;
                E[j]=lo+hi*act;
                P[j]=E[j]*(V[j]-v0);
                continue;
            }
            double x=t-(j%2==0 ? onset : 0.);
            E[j]=lo+(hi-lo)*H(x-std::floor(x))/H(.5*(t1+t2));
            P[j]=E[j]*(V[j]-v0);
        }
    };
    CoupledNetwork net(cfg);
    auto& ports=net.ports();
    std::map<std::size_t,Bed> byNode;
    for(const auto& x:cfg["loads"]){
        Bed b{{x[1].as<double>(),x[2].as<double>(),x[3].as<double>(),0.},x[4].as<int>()};
        b.load.validate();
        if((b.group!=0&&b.group!=1)||!byNode.emplace(x[0].as<std::size_t>(),b).second)
            throw std::invalid_argument("bed");
    }
    std::size_t root=ports.size();
    std::vector<Bed> beds(ports.size());
    std::vector<PortCommand> cmds;
    for(std::size_t i=0;i<ports.size();++i){
        auto& f=ports[i];
        if(f.end==End::inlet)root=i;
        else {beds[i]=byNode.at(f.node);byNode.erase(f.node);}
        cmds.push_back({f.node,Control::impedance,0.,0.});
    }
    if(root==ports.size()||ports.size()!=(dyn?96:44)||!byNode.empty()||cfg["loads"].size()!=(dyn?95:43))
        throw std::invalid_argument("port count");
    if(auto start=cfg["initial"]){
        q=start["q"].as<std::array<double,11>>();
        for(std::size_t i=0;i<ports.size();++i)if(i!=root)
            beds[i].u=start["u"][std::to_string(ports[i].node)].as<double>();
    }
    auto storage=[&](bool full){
        double v=net.volume()+.5*C0*(up0+down0)+std::accumulate(V.begin(),V.end(),0.);
        for(int i=0;i<(full?11:5);++i)v+=p[i]*chain[i][1];
        if(full)for(std::size_t i=0;i<beds.size();++i)if(i!=root)v+=beds[i].load.compliance*beds[i].u;
        return v;
    };
    const double active=storage(serial),all=storage(true);
    double drift=0,fullDrift=0,res=0,vr=0,Q=0,pr=0,sv=0;
    for(auto v:cfg["network"])if(v["inlet"])pr=v["Pinit"].as<double>();
    if(dyn)Q=dynamic[3][1];
    long steps=0,trials=0;
    std::ofstream out(argv[2]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(16)<<"t_s,root_P_Pa,AV_Q_m3_s,LV_P_Pa,RA_m3,RV_m3,LA_m3,LV_m3,svl_Pa,ivl_Pa,ejected_m3,active_error_m3,all_change_m3,zeta_AV\n";
    for(int n=0;n<=1000*beats;++n){
        const double target=n*.001;
        while(target-net.time()>1e-13){
            double h=std::min(target-net.time(),.75*net.maxDt());
            if(!(h>0)||++steps>50000000)throw std::runtime_error("step");
            update(net.time()+h*.5);
            double tr=dyn?advanceValve(0,P[0]-P[1],h):valve(P[0]-P[1],h*(E[0]+E[1]),K[0]);
            double pu=dyn?advanceValve(1,P[1]-p[0],h):valve(P[1]-p[0],h*(E[1]+1/chain[0][1]),K[1]);
            double mi=dyn?advanceValve(2,P[2]-P[3],h):valve(P[2]-P[3],h*(E[2]+E[3]),K[2]);
            const double beta=.5*h*E[3],lv=P[3]+beta*mi,kk=K[3]*K[3];
            for(std::size_t i=0;i<ports.size();++i)if(i!=root){
                auto& b=beds[i];auto& l=b.load;
                l.reservoir=p[b.group?8:5];
                auto a=trialLoad(l,b.u+l.reservoir,0.,h);
                cmds[i].value=a.pressure;cmds[i].impedance=a.dPressureDFlow;
            }
            // For dynamic valves, use the last accepted root pressure.
            if(dyn)Q=advanceValve(3,P[3]-pr,h);
            double prox=0;
            if(hybrid){
                Q=valve(lv-up0+h*flux0/C0,beta+h/C0,K[3]);
                prox=up0+(.02+h)*(Q-flux0)/C0;
            }
            bool open=!dyn&&!hybrid&&Q>0;
            double guess=Q,in[2]={};
            for(int iter=0;;++iter){
                if(iter>10)throw std::runtime_error("valve iteration");
                // Newton tangent of the one-sided quadratic valve drop.
                cmds[root]={ports[root].node,open?Control::impedance:Control::outflow,
                            open?lv+guess*guess/kk:0.,open?beta+2*guess/kk:0.};
                if(dyn)cmds[root].value=-Q;
                if(hybrid)cmds[root]={ports[root].node,Control::pressure,prox,0.};
                ++trials;
                auto s=net.trialStep(h,cmds);
                auto& f=s.ports.at(root);
                double av=-f.outwardVolume/h;
                pr=f.meanPressure;
                double err=hybrid?std::abs(lv-beta*Q-up0-h*(Q-flux0)/C0-Q*Q/(K[3]*K[3])):dyn?0.:open?std::abs(pr-lv+beta*av+av*av/kk):std::max(lv-pr,0.);
                if(hybrid&&Q==0.)err=0.;
                if((open&&av<0)||err>1e-3){
                    net.rollback();
                    open=!open||av>=0;guess=std::max(av,0.);
                    continue;
                }
                if(!std::isfinite(pr+av)||(!dyn&&!hybrid&&av< -1e-14)||(dyn&&std::abs(av-Q)>1e-13)||s.substeps!=1)throw std::runtime_error("root");
                vr=std::max(vr,err);
                if(hybrid){
                    if(std::abs(pr-prox)>1.e-5)throw std::runtime_error("C0 interface");
                    double distal=down0+(.02+h)*(flux0-av)/C0;
                    up0+=2*h*(Q-flux0)/C0;
                    down0+=2*h*(flux0-av)/C0;
                    flux0=(I0*flux0+h*(prox-distal))/(I0+h*R0);
                    pr=up0;
                } else Q=av;
                sv+=h*Q;
                for(std::size_t i=0;i<ports.size();++i)if(i!=root){
                    auto& b=beds[i];auto& l=b.load;
                    auto& v=s.ports[i];
                    auto a=trialLoad(l,l.reservoir+b.u,v.fluxState.outflow,h);
                    res=std::max(res,std::abs(a.pressure-v.meanPressure));
                    b.u=a.nextPc-l.reservoir;
                    in[b.group]+=(serial?a.distalVolume:v.outwardVolume)/h;
                }
                net.commit();break;
            }
            // Resolve small inertances implicitly. Every accepted flux is
            // used on both sides of its interface in the serial experiment.
            for(int j=0;j<11;++j){
                auto [initial,c,r,L]=chain[j];
                double down=j==4?P[2]:(j==7||j==10?P[0]:p[j+1]);
                q[j]=(L*q[j]+h*(p[j]-down))/(L+h*r);
                double up=j==0?pu:(j==5?in[0]:(j==8?in[1]:q[j-1]));
                p[j]+=h*(up-q[j])/c;
            }
            V[0]+=h*((serial?q[7]+q[10]:in[0]+in[1])-tr);
            V[1]+=h*(tr-pu);V[2]+=h*(q[4]-mi);V[3]+=h*(mi-Q);
            if(!std::isfinite(storage(true))||*std::min_element(V.begin(),V.end())<=0)
                throw std::runtime_error("invalid state");
            drift=std::max(drift,std::abs(storage(serial)-active));
            fullDrift=std::max(fullDrift,std::abs(storage(true)-all));
        }
        update(target);
        out<<target<<','<<pr<<','<<Q<<','<<P[3];
        for(double v:V)out<<','<<v;
        out<<','<<p[5]<<','<<p[8]<<','<<sv<<','<<storage(serial)-active<<','<<storage(true)-all<<','<<(dyn?dynamic[3][0]:double(Q>0))<<'\n';
        if(n%1000==0){out.flush();std::cout<<n/1000<<" s, ejected_m3="<<sv<<std::endl;}
    }
    out.close();
    std::cout<<std::setprecision(16)<<"steps="<<steps<<" trials="<<trials<<" active_max_m3="<<drift
        <<" full_max_m3="<<fullDrift<<" rcr_max_pa="<<res<<" valve_max_pa="<<vr<<'\n';
    if(drift>1e-12||res>1e-5||vr>1e-3)throw std::runtime_error("conservation or coupling");
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
