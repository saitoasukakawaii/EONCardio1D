// Partitioned ADAVN diagnostic. All native 0D units mmHg, mL and seconds.
#include <eoncardio0d/cardio.hpp>
#include <yaml-cpp/yaml.h>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <numeric>

using namespace eon::cardio;
constexpr double mm=1333.22368;
Config model(const YAML::Node& doc) {
    Config cfg;
    cfg.rk4=true;
    cfg.hr=75.;
    const auto a=doc["S1_cardiac_chambers_cgs"], b=doc["S2_pericardium_cgs"];
    const auto c=doc["S3_valves_cgs"], d=doc["S4_pulmonary_cgs"];
    const auto T=a["T_s"].as<double>();
    if (T!=.8) throw std::invalid_argument("expected 0.8 s");
    for(int i=0;i<4;++i) {
        const auto val=[&](const char* key){return a[key][i].as<double>();};
        Node u;
        u.name=a["order"][i].as<std::string>();
        u.activation=Activation::mynard;
        u.ep=val("Efw_min_dyn_per_cm5")/mm;
        u.ea=val("Efw_max_dyn_per_cm5")/mm-u.ep;
        u.v0=val("V0_cm3"); u.vinit=val("V_initial_cm3");
        u.start=T*val("t_onset_over_T");
        u.tau1=T*val("tau1_over_T"); u.tau2=T*val("tau2_over_T");
        u.m1=val("m1"); u.m2=val("m2");
        u.ks=val("KS_s_per_cm3"); u.kappa=val("KC");
        // Optional CGS atrial coefficients from the separate 2016 erratum.
        // S1 dimensionless coefficients cannot be copied into this field.
        u.mu_av=0.;
        if(doc["mynard2016_atrial_cgs"] && (i==0 || i==2))
            u.mu_av=doc["mynard2016_atrial_cgs"][u.name].as<double>();
        cfg.nodes.push_back(u);
    }
    cfg.hearts.push_back({"heart","LA","LV","RA","RV",b["Kpc_dyn_per_cm2"].as<double>()/mm,
        b["V0pc_cm3"].as<double>(),b["Phi_pc_cm3"].as<double>(),
        b["Vmio_cm3"].as<double>()+b["Vpcf_cm3"].as<double>()});
    const std::string from[]{"RA","RV","LA","LV"}, to[]{"RV","pua","LV","SA"};
    for(int i=0;i<4;++i) {
        const auto val=[&](const char* key){return c[key][i].as<double>();};
        Branch e;
        e.name=c["order"][i].as<std::string>(); e.from=from[i]; e.to=to[i];
        e.dynamic_valve=MynardValve{val("Aeff_max_cm2"),val("Aeff_min_cm2"),
            val("l_eff_cm"),val("Kvo_cm2_per_dyn"),val("Kvc_cm2_per_dyn"),1.04,0.};
        cfg.branches.push_back(e);
    }
    for(int i=0;i<3;++i) {
        const auto val=[&](const char* key){return d[key][i].as<double>();};
        Node u;
        u.name=d["order"][i].as<std::string>();
        // Tangent of Eq 24 at initial pressure. No viscous pulmonary wall.
        u.ep=val("p_initial_dyn_per_cm2")/(mm*val("V0_cm3"));
        u.vinit=val("V0_cm3");
        cfg.nodes.push_back(u);
        Branch e;
        e.name="q"+u.name; e.from=u.name;
        e.to=i==2?"LA":d["order"][i+1].as<std::string>();
        e.r=val("R_dyn_s_per_cm5")/mm; e.l=val("L_dyn_s2_per_cm5")/mm;
        cfg.branches.push_back(e);
    }
    for(const auto name : {"SA","SV"}) {
        Node u;u.name=name;u.activation=Activation::pressure;cfg.nodes.push_back(u);
    }
    Branch e;e.name="return";e.from="SV";e.to="RA";e.r=.01;
    cfg.branches.push_back(e);
    return cfg;
}
int main(int argc,char** argv) try {
    const bool pulmonary=argc==3 && std::string(argv[2])=="--pulmonary";
    if(argc!=2 && !pulmonary)
        throw std::invalid_argument("usage: literature-heart model.json [--pulmonary]");
    const auto doc=YAML::LoadFile(argv[1]);
    auto cfg=model(doc);
    const auto lung=doc["S4_pulmonary_cgs"];
    double equilibrium[3], reference[3], damping[3];
    for(int i=0;i<3;++i) {
        const auto val=[&](const char* key){return lung[key][i].as<double>();};
        reference[i]=val("V0_cm3");
        equilibrium[i]=val("E0_dyn_per_cm5")*reference[i]/mm;
        damping[i]=val("Omega_g_per_s_cm4")/mm;
        if(pulmonary) {
            // Eq. 24, initialize at the S4 pressure with zero volume rate.
            auto& node=cfg.nodes[4+i];
            node.vinit=reference[i]*std::log(val("p_initial_dyn_per_cm2")/mm/equilibrium[i]);
        }
    }
    std::cout<<std::setprecision(17);
    double pa,pv;
    int count;
    if(!(std::cin>>count) || count<400 || count>100000)
        throw std::invalid_argument("invalid macro steps/beat");
    const int sub=static_cast<int>(std::ceil(40000./count));
    const double h=.8/(sub*count);
    State s;
    long long index=0;
    while(std::cin>>pa>>pv) {
        cfg.nodes.at(7).pext=pa;cfg.nodes.at(8).pext=pv;
        if(pulmonary) {
            // Update the exponential tangent every macro step. Viscous
            // pressure uses the accepted end flows of the previous step.
            for(int i=0;i<3;++i) {
                auto& node=cfg.nodes[4+i];
                const double v=index?s.v[4+i]:node.vinit;
                const double rate=index?s.q[i==0?1:3+i]-s.q[4+i]:0.;
                node.ep=equilibrium[i]*std::exp(v/reference[i])/reference[i];
                node.v0=v;
                node.pext=node.ep*reference[i]+damping[i]*rate;
            }
        }
        Network net(cfg);
        if(!index) s=net.initial();
        double qa=0.,qv=0.;
        const double v0=std::accumulate(s.v.begin(),s.v.begin()+7,0.);
        for(int j=0;j<sub;++j) {
            s=net.step((++index)*h,h,s);
            qa+=s.qmean[3]/sub;
            qv+=s.qmean[7]/sub;
        }
        const double volume=std::accumulate(s.v.begin(),s.v.begin()+7,0.);
        if(std::abs(volume-v0-(qv-qa)*h*sub)>1e-8)
            throw std::runtime_error("heart exchange balance");
        std::cout<<qa<<' '<<qv<<' '<<s.p[0]<<' '<<s.p[3]<<' '<<s.p[4]<<' '<<s.v[3]
                 <<' '<<volume<<' '<<v0<<std::endl;
    }
} catch(const std::exception &e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
