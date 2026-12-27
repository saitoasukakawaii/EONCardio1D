#include "eoncardio1d/Dissection.hpp"
#include "DissectionInput.hpp"
#include "DissectionEnergy.hpp"
#include "eoncardio1d/DissectionFriction.hpp"
#include <optional>
#include "main.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace eon::cardio1d::dissection {
namespace {
using namespace input;

struct Model {
    Segment seg;
    std::vector<State> u;
    std::array<Signal,2> inlet{}, outlet{};
    std::set<double> phases{};
    std::optional<ZielkeFriction> friction{};
    Ends boundaries(double phase) const {
        return {{inlet[0].at(phase),inlet[1].at(phase)},{outlet[0].at(phase),outlet[1].at(phase)}};
    }
};

Model parse(const YAML::Node& cfg, const TimeInfo& clock) {
    keys(cfg,{"solver","blood","network","dissection","project_name","outputDir"});
    const auto solver = cfg["solver"], blood = cfg["blood"], def = cfg["dissection"];
    keys(solver,{"scheme","Ccfl","Period","cycles","outputCycles","outputSamples","OUTPUTNSTEP","wall_friction","reconstruction","energy_audit","dt","nsteps","order"});
    keys(blood,{"rho","mu","sigma"});
    keys(def,{"trueLumen","falseLumen","wall","flapCompliance","kappa","tears","periodic"});
    const auto network = cfg["network"];
    require(network.IsSequence() && network.size()==2,"expected one pair of lumens");
    const auto name = def["trueLumen"].as<std::string>();
    const auto other = def["falseLumen"].as<std::string>();
    validateLabel(name);
    validateLabel(other);
    const int tl = network[0]["label"].as<std::string>()==name ? 0 : 1;
    const std::array<YAML::Node,2> v{network[tl],network[1-tl]};
    require(name!=other && v[0]["label"].as<std::string>()==name &&
            v[1]["label"].as<std::string>()==other,"unknown or duplicated lumen label");
    std::set<int> nodes;
    for (const auto& vessel : v) {
        keys(vessel,{"label","sn","tn","L","M","xLists","RLists","hLists","A0","R0","beta","E","h0","hR","Pd","Pext",
                     "Pinit","Qinit","gamma_profile","wall_kernel","inlet","outlet"});
        for (const auto key : {"sn","tn"}) {
            const int id=vessel[key].as<int>();
            require(id>0,"paired endpoint IDs must be positive");
            require(nodes.insert(id).second,
                    "paired endpoints must be distinct, connect lumens only through tears");
        }
    }
    const auto xf = faces(v[1]);
    Grid grid(faces(v[0]),xf);
    const auto n = grid.size();
    const double rho = finite(blood["rho"]), mu = finite(blood["mu"]);
    const double sigma = configValue(blood,"sigma",.5,"blood");
    require(rho>0. && mu>=0. && std::abs(sigma)<1.,"invalid blood or wall properties");
    Model model{{std::move(grid),std::vector<Material>(n),rho,{}},std::vector<State>(n)};
    auto& seg = model.seg;
    model.phases.insert(clock.Period);
    seg.periodic = configValue(def,"periodic",false,"dissection");
    const int order = configValue(solver,"order",2,"solver");
    require(order==1 || order==2,"spatial order must be 1 or 2");
    seg.secondOrder = order==2;
    seg.totalHead = useTotalHead(solver);
    seg.energyAudit = configValue(solver,"energy_audit",false,"solver");
    const auto law = configValue(def,"wall",std::string("sqrt"),"dissection");
    require(law=="sqrt" || law=="linear","wall must be sqrt or linear");
    std::vector<Trace> initial(n);
    for (int i=0; i<2; ++i) {
        const auto& x = v[i];
        if (seg.periodic) require(!x["inlet"] && !x["outlet"],"periodic segment cannot specify end data");
        else {
            model.inlet[i] = signal(x["inlet"],clock.Period,model.phases);
            model.outlet[i] = signal(x["outlet"],clock.Period,model.phases);
        }
        readLumen(x,i,mu,sigma,law=="linear" ? Wall::linear : Wall::squareRoot,seg,initial);
    }
    readFlap(def,seg);
    for (std::size_t j=0; j<n; ++j) model.u[j] = state(seg.material[j],initial[j]);
    const bool unsteady=useZielke(solver,mu);
    const auto kernels=wallKernels(v,n,2,unsteady);
    if (unsteady) {
        seg.drag={};
        seg.cellDrag={};
        model.friction.emplace(seg,model.u,mu,2,kernels);
    }
    evaluate(seg,model.u,model.boundaries(0.));
    return model;
}

struct Output {
    std::ofstream paired, balance, tears, energy;
    Pair initial, net{};
    std::vector<Pair> exchanged;
    double peak = 0.;

    Output(const std::filesystem::path& dir, const Model& model) :
        initial(volume(model.seg.grid,model.u)),exchanged(model.seg.tears.size()) {
        require(!dir.empty(),"empty output directory");
        std::filesystem::create_directories(dir);
        auto open = [&](std::ofstream& out, const std::string& name) {
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(dir/name);
            out << std::setprecision(17);
        };
        for (const auto* name : {"paired.csv","balance.csv","tears.csv","energy.csv"})
            require(!std::filesystem::exists(dir/name),"output exists, select a new outputDir");
        open(paired,"paired.csv");
        open(balance,"balance.csv");
        open(tears,"tears.csv");
        if (model.seg.energyAudit) {
            open(energy,"energy.csv");
            energy << detail::energyHeader << '\n';
        }
        paired << "step,time_s,cell,x_left_m,x_m,x_right_m,A_T_m2,Q_T_m3_s,p_T_Pa,A_F_m2,Q_F_m3_s,p_F_Pa,"
                  "delta_p_Pa,flap_area_m2,C_flap_m2_Pa";
        if (model.friction) paired << ",WSS_T_Pa,WSS_F_Pa";
        paired << '\n';
        balance << "step,time_s,dt_s,TL_m3,FL_m3,TL_in_m3,TL_out_m3,FL_in_m3,FL_out_m3,"
                   "TL_to_FL_m3,TL_defect_m3,FL_defect_m3,total_defect_m3\n";
        tears << "step,time_s,id,cell,x_m,delta_p_Pa,Q_TF_m3_s,step_TF_m3,forward_m3,reverse_m3\n";
    }

    void snapshot(const Model& model, std::uint64_t step, double t) {
        const auto& g = model.seg.grid;
        for (std::size_t j=0; j<g.size(); ++j) {
            const auto& u = model.u[j];
            const auto& m = model.seg.material[j];
            const auto r = response(m,u.a);
            paired << step << ',' << t << ',' << j << ',' << g.face(j) << ',' << g.center(j) << ',' << g.face(j+1);
            for (int i=0; i<2; ++i) paired << ',' << u.a[i] << ',' << u.q[i] << ',' << r.p[i];
            paired << ',' << r.p[0]-r.p[1] << ',' << r.shift << ',' << m.compliance;
            if (model.friction)
                for (int i=0; i<2; ++i) paired << ',' << model.friction->wallShear(j,i,u);
            paired << '\n';
        }
    }

    void record(const Model& model, std::uint64_t step, double t, const Step& data) {
        const auto& g = model.seg.grid;
        if (data.energy) detail::writeEnergy(energy,step,t,data.dt,*data.energy);
        double transfer = 0.;
        for (std::size_t k=0; k<model.seg.tears.size(); ++k) {
            const auto& tear = model.seg.tears[k];
            const auto j = tear.cell;
            const auto r = response(model.seg.material[j],model.u[j].a);
            const double gap = r.p[0]-r.p[1], dv = data.transferVolume[k];
            transfer += dv;
            for (int i=0; i<2; ++i) exchanged[k][i] += data.directionalVolume[k][i];
            tears << step << ',' << t << ',' << tear.id << ',' << j << ',' << g.center(j)
                  << ',' << gap << ',' << tear.flow(gap) << ',' << dv
                  << ',' << exchanged[k][0] << ',' << exchanged[k][1] << '\n';
        }
        const auto v = volume(g,model.u);
        Pair defect{};
        balance << step << ',' << t << ',' << data.dt << ',' << v[0] << ',' << v[1];
        for (int i=0; i<2; ++i) {
            balance << ',' << data.inletVolume[i] << ',' << data.outletVolume[i];
            net[i] += data.inletVolume[i]-data.outletVolume[i]+(i==0 ? -transfer : transfer);
            defect[i] = v[i]-initial[i]-net[i];
            peak = std::max(peak,std::abs(defect[i]));
        }
        balance << ',' << transfer << ',' << defect[0] << ',' << defect[1] << ',' << defect[0]+defect[1] << '\n';
    }
};
} // namespace

int run(const YAML::Node& cfg, const TimeInfo& clock) {
    const auto solver = cfg["solver"];
    const double cfl = configValue(solver,"Ccfl",.4,"solver");
    require(cfl>0. && cfl<=.5,"Ccfl must be in (0,0.5]");
    const double cap = stepCap(solver,clock.Period);
    const auto samples = outputGrid(solver,clock.Period,clock.cycles);
    auto model = parse(cfg,clock);
    Output writer(configValue(cfg,"outputDir",std::string("results-dissection"),"case"),model);
    std::uint64_t step = 0;
    writer.snapshot(model,0,0.);
    for (int cycle=0; cycle<clock.cycles; ++cycle) {
        const double start = cycle*clock.Period;
        const BoundarySampler sample = [&](double t) { return model.boundaries(t-start); };
        double t = start;
        for (double phase : model.phases) {
            const double knot = phase==clock.Period ? (cycle+1)*clock.Period : start+phase;
            while (t<knot) {
                const double output = samples.next(cycle,clock.Period,t);
                const double target = std::min(knot,output);
                const auto data = advance(model.seg,model.u,t,std::min(target-t,cap),cfl,sample,
                                          model.friction ? &*model.friction : nullptr);
                t = data.dt==target-t ? target : t+data.dt;
                ++step;
                writer.record(model,step,t,data);
                const bool atOutput = samples.count ? t==output :
                                      step%clock.outputNstep==0 || t==(cycle+1)*clock.Period;
                if (cycle>=clock.outputCycles && atOutput)
                    writer.snapshot(model,step,t);
            }
        }
    }
    writer.paired.close();
    writer.balance.close();
    writer.tears.close();
    if (writer.energy.is_open()) writer.energy.close();
    std::cout << "dissection steps=" << step << " paired_cells=" << model.seg.grid.size()
              << " max_lumen_volume_defect_m3=" << std::setprecision(12) << writer.peak << '\n';
    return 0;
}
} // namespace eon::cardio1d::dissection
