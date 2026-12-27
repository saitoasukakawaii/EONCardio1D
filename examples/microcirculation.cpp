#include "eoncardio1d/Microcirculation.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace eon::cardio1d;
// Export physical spectral samples from exactly the same tree as the FV driver.
// An additional positive-real sample checks the first BE time-step coefficient.
int spectrum(char** argv) {
    const auto cfg=YAML::LoadFile(argv[2]);
    const auto m=cfg["microcirculation"];
    const auto b=m["beds"][std::stoul(argv[3])];
    const auto type=b["type"].as<std::string>();
    const bool pair=type=="pairedTree";
    if(!pair&&type!="singleTree") throw std::invalid_argument("expected a tree bed");
    const double high=std::stod(argv[4]),dt=m["dt"].as<double>();
    const int bins=std::stoi(argv[5]);
    if(!micro::positive(high)||!micro::positive(dt)||bins<1) throw std::invalid_argument("invalid frequency grid");
    const micro::Tree tree(micro::geometry(cfg,b));
    std::ofstream out(argv[6]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(17)<<"s_real,s_imag,Ctotal,aa_re,aa_im,av_re,av_im,vv_re,vv_im\n";
    const double c=pair?tree.compliance():0.;
    constexpr int extra=24;
    for(int i=0;i<=bins+extra+1;++i) {
        micro::Complex s(0.,2*micro::pi*high*i/bins);
        if(i>bins) s=(1.-std::polar(1.,micro::pi*(i-bins)/extra))/dt;
        if(i==bins+extra+1) s=1./dt;
        const auto y=pair?tree.paired(s):micro::Y<micro::Complex>{tree.impedance(s),0.,0.};
        out<<s.real()<<','<<s.imag()<<','<<c;
        for(auto z:{y.aa,y.av,y.vv}) out<<','<<z.real()<<','<<z.imag();
        out<<'\n';
    }
    out.close();
    return 0;
}
int main(int argc,char** argv) try {
    if(argc==7 && std::string(argv[1])=="--spectrum") return spectrum(argv);
    constexpr auto usage="usage: eon-micro input.yaml trace.csv [--benchmark] [--regulation on|off]";
    if(argc<3) throw std::invalid_argument(usage);
    bool benchmark=false;
    auto cfg=YAML::LoadFile(argv[1]);
    for(int i=3;i<argc;++i) {
        const std::string option=argv[i];
        if(option=="--benchmark") benchmark=true;
        else if(option=="--regulation" && i+1<argc) regulation::overrideSwitch(cfg,argv[++i]);
        else throw std::invalid_argument(usage);
    }
    const auto m=cfg["microcirculation"];
    const auto steps=m["steps"].as<std::size_t>();
    const auto stride=configValue(m,"outputEvery",std::size_t{1},"microcirculation");
    const double period=cfg["solver"]["Period"].as<double>();
    if(!steps||!stride||!micro::positive(period)) throw std::invalid_argument("invalid duration or outputEvery");
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    micro::Network model(cfg);
    const auto ready=Clock::now();
    std::vector<PortCommand> commands;
    std::vector<std::pair<double,double>> signal;
    for(const auto& p:m["drivers"]) {
        const auto type=p["control"].as<std::string>();
        if(type!="outflow"&&type!="pressure") throw std::invalid_argument("unknown driver");
        commands.push_back({p["node"].as<std::size_t>(),type=="outflow"?Control::outflow:Control::pressure,0.});
        signal.emplace_back(p["mean"].as<double>(),p["amplitude"].as<double>(0.));
    }
    std::ofstream feedback;
    if(!model.regulationStates().empty()) {
        auto path=std::filesystem::path(argv[2]);
        path.replace_extension(".regulation.csv");
        feedback.exceptions(std::ios::badbit|std::ios::failbit);
        feedback.open(path);
        regulation::writeHeader(feedback);
        for(const auto& c:model.regulationStates())
            regulation::describe(std::cout,c.node,c.controller,steps*model.dt());
    }
    std::ofstream out(argv[2]);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(17)<<"time_s,volume1D_m3,residual1D_m3";
    for(const auto& p:model.network().ports()) out<<",P"<<p.node<<"_Pa,Q"<<p.node<<"_out_m3s";
    out<<'\n';
    const auto width=3+2*model.network().ports().size();
    const auto rows=1+(steps-1)/stride;
    if(rows>std::vector<double>().max_size()/width) throw std::length_error("trace size");
    std::vector<double> buffer(benchmark?rows*width:width);
    auto writeRow=[&](const double* row) {
        out<<row[0];
        for(std::size_t j=1;j<width;++j) out<<','<<row[j];
        out<<'\n';
    };
    const auto begin=Clock::now();
    for(std::size_t i=0;i<steps;++i) {
        const double wave=std::sin(2.*micro::pi*(i+.5)*model.dt()/period);
        for(std::size_t j=0;j<commands.size();++j) commands[j].value=signal[j].first+wave*signal[j].second;
        const auto r=model.trial(commands);
        model.commit();
        for(const auto& c:model.regulationStates()) if(c.beatComplete)
            regulation::writeBeat(feedback,c.node,c.controller,model.resistance(c),c.initialResistance);
        if((i+1)%stride && i+1<steps) continue;
        double* row=buffer.data()+(benchmark?(i/stride)*width:0);
        row[0]=r.endTime; row[1]=r.volumeAfter; row[2]=r.volumeResidual;
        std::size_t col=3;
        for(const auto& p:r.ports) {
            row[col++]=p.fluxState.pressure;
            row[col++]=p.fluxState.outflow;
        }
        if(!benchmark) writeRow(row);
    }
    if(benchmark) {
        const auto end=Clock::now();
        for(std::size_t i=0;i<rows;++i) writeRow(buffer.data()+i*width);
        using Seconds=std::chrono::duration<double>;
        std::cout<<std::setprecision(12)<<"EON_SECONDS "<<Seconds(ready-start).count()
                 <<' '<<Seconds(end-begin).count()<<'\n';
    }
    if(feedback.is_open()) feedback.close();
    out.close();
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
