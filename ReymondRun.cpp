#include "eoncardio1d/Reymond.hpp"
#include "PressureRun.hpp"
#include "ReymondNodal.hpp"
#include "RunOutput.h"
#include <iostream>
#include <sstream>

namespace eon::cardio1d::reymond {
namespace {
using std::size_t;
using detail::output;
const detail::PressureInput input{"Reymond"};

Profile profile(const YAML::Node& solver, const char* name) {
    const auto x=configValue<std::string>(solver,name,"womersley","solver");
    if (x=="parabolic") return Profile::parabolic;
    if (x=="womersley") return Profile::womersley;
    throw std::invalid_argument(std::string("invalid Reymond ")+name+" profile");
}

std::vector<Vessel> readNetwork(const YAML::Node& list) {
    if (!list.IsSequence() || !list.size() || list.size()>100000)
        throw std::invalid_argument("Reymond expected network sequence");
    std::vector<Vessel> result;
    for (const auto& v : list) {
        input.keys(v,"network",{"label","sn","tn","L","Rp","Rd","D","creep","M","external_pressure",
                                 "wk3","compression"});
        const auto label=v["label"].as<std::string>();
        if (label.empty() || label.size()>128 ||
            label.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")
            !=std::string::npos)
            throw std::invalid_argument("Reymond expected a simple label");
        Vessel vessel{label,v["sn"].as<int>(),v["tn"].as<int>(),v["L"].as<double>(),
                      v["Rp"].as<double>(),v["Rd"].as<double>(),v["D"].as<double>(),
                      v["creep"].as<double>(),size_t(input.count(v,"M",0,100000)),
                      configValue<double>(v,"external_pressure",0.,"network")};
        if (const auto wk=v["wk3"]) {
            input.keys(wk,"wk3",{"Z","R","C"});
            vessel.load=Load{wk["Z"].as<double>(),wk["R"].as<double>(),wk["C"].as<double>()};
        }
        if (const auto m=v["compression"]) {
            input.keys(m,"compression",{"epsilon","alpha","beta","follow_Z"});
            vessel.compression=Compression{m["epsilon"].as<double>(),m["alpha"].as<double>(),
                                           m["beta"].as<double>(),m["follow_Z"].as<bool>()};
        }
        result.push_back(std::move(vessel));
    }
    return result;
}

struct Drive {
    std::optional<Heart> heart;
    std::vector<double> values;
    Drive(const YAML::Node& r, int steps) {
        if (bool(r["inflow"])==bool(r["heart"]))
            throw std::invalid_argument("Reymond requires exactly one of inflow or heart");
        if (const auto h=r["heart"]) {
            input.keys(h,"heart",{"elastance","dead_volume","initial_volume","filling_pressure",
                                  "filling_resistance","kappa","maximum_elastance"});
            Heart v;
            v.deadVolume=configValue<double>(h,"dead_volume",v.deadVolume,"heart");
            v.initialVolume=configValue<double>(h,"initial_volume",v.initialVolume,"heart");
            v.fillingPressure=configValue<double>(h,"filling_pressure",v.fillingPressure,"heart");
            v.fillingResistance=configValue<double>(h,"filling_resistance",v.fillingResistance,"heart");
            v.kappa=configValue<double>(h,"kappa",v.kappa,"heart");
            v.maximumElastance=configValue<double>(h,"maximum_elastance",v.maximumElastance,"heart");
            values=input.periodic(h["elastance"],steps);
            for (const auto& pair : h["elastance"]) {
                const double e=pair[1].as<double>();
                if (!(e>0. && e<=v.maximumElastance))
                    throw std::invalid_argument("Reymond invalid elastance knot");
            }
            heart=v;
        } else values=input.periodic(r["inflow"],steps);
    }
};

struct RelativePeak {
    double change=0., peak=0.;
    void compare(double old, double current) {
        change=std::max(change,std::abs(current-old));
        peak=std::max(peak,std::abs(old));
    }
    double ratio() const {
        return change==0. ? 0. : peak>0. ? change/peak : std::numeric_limits<double>::infinity();
    }
};

struct Norm : detail::CycleNorm, RelativePeak {
    double point=0.;
    void observe(double old, double current) {
        add(old,current);
        compare(old,current);
        const double delta=std::abs(current-old);
        if (delta>0.)
            point=std::max(point,old==0. ? std::numeric_limits<double>::infinity() : delta/std::abs(old));
    }
};

// P and Q can be nearly periodic while the slow Womersley modes at
// large radii still retain startup history. Compare entire output fields
// at every station, independently of the waveform selection.
struct Fields {
    RelativePeak area, stress, flux;
    void observe(const Sample& a, const Sample& b) {
        area.compare(a.area,b.area);
        stress.compare(a.wallStress,b.wallStress);
        flux.compare(a.momentumFlux,b.momentumFlux);
    }
};

struct FieldMax {
    double area=0., stress=0., flux=0.;
    void merge(const Fields& other) {
        area=std::max(area,other.area.ratio());
        stress=std::max(stress,other.stress.ratio());
        flux=std::max(flux,other.flux.ratio());
    }
    double maximum() const { return std::max({area,stress,flux}); }
};

struct Peak {
    double rms=0., ratio=0., point=0.;
    size_t station=0;
    explicit Peak(const std::vector<Norm>& norms) {
        for (size_t j=0; j<norms.size(); ++j) {
            rms=std::max(rms,norms[j].value());
            point=std::max(point,norms[j].point);
            if (ratio<norms[j].ratio()) {
                ratio=norms[j].ratio();
                station=j;
            }
        }
    }
};

struct Segment {
    size_t begin, end;
    Spatial spatial;
    double previous=0., current=0., start=0., input=0., output=0.;
    double volume(const std::span<const Sample> s, double length) const {
        double sum=0.;
        for (size_t j=begin; j<=end; ++j) {
            const double w=spatial==Spatial::nodal ? nodal::weight(j-begin,end-begin)
                                                   : j==begin || j==end ? .5 : 1.;
            sum+=w*s[j].area;
        }
        return length*sum/(end-begin);
    }
    void advance(std::span<const Sample> s, double length, double dt) {
        previous=current;
        current=volume(s,length);
        input+=dt*s[begin].q;
        output+=dt*s[end].q;
    }
    double effective() const { return current+.5*(current-previous); }
};

struct Budget {
    double volume, input, distal, error;
    Chamber heart;
};

struct Summary {
    double junction=0., segment=0., load=0., chamber=0., momentum=0., head=0., rate=0.,
           inlet=0., distal=0., minArea=1., defect=0.;
    int most=0;
    long long iterations=0;
    void record(Audit a, double dt) {
        junction=std::max(junction,a.junction);
        segment=std::max(segment,a.mass);
        load=std::max(load,a.load);
        chamber=std::max(chamber,a.heart);
        momentum=std::max(momentum,a.momentum);
        head=std::max(head,a.head);
        rate=std::max(rate,std::abs(a.inventoryRate));
        inlet+=a.inletFlow*dt;
        distal+=a.distalFlow*dt;
        minArea=std::min(minArea,a.minAreaRatio);
        defect+=a.inventoryRate*dt;
        most=std::max(most,a.iterations);
        iterations+=a.iterations;
    }
};
} // namespace

int run(const YAML::Node& config) {
    input.keys(config,"case",{"project_name","outputDir","solver","blood","reymond","network"});
    const auto solver=config["solver"], blood=config["blood"], r=config["reymond"];
    input.keys(solver,"solver",{"scheme","Period","steps_per_cycle","max_cycles","min_cycles",
                               "cycle_tolerance","field_tolerance","creep","shear","convection","junction","flow_history","spatial",
                               "parabolic_area","friction_rule","observe","write_interior"});
    input.keys(blood,"blood",{"rho","mu"});
    input.keys(r,"reymond",{"inlet_node","inflow","heart","initial_pressure","initial_flow",
                             "venous_pressure"});
    const int steps=input.count(solver,"steps_per_cycle",800,1000000);
    const int limit=input.count(solver,"max_cycles",20,100000);
    const int minimum=input.count(solver,"min_cycles",1,limit);
    const double tolerance=configValue<double>(solver,"cycle_tolerance",0.,"solver");
    const double fieldTolerance=configValue<double>(solver,"field_tolerance",0.,"solver");
    if (fieldTolerance<0. || !std::isfinite(fieldTolerance))
        throw std::invalid_argument("Reymond invalid field_tolerance");
    const bool fields=fieldTolerance>0.;
    if (steps<2 || tolerance<0. || !std::isfinite(tolerance) || (limit<3 && tolerance!=0.))
        throw std::invalid_argument("Reymond invalid resolution, cycle tolerance or too few cycles");
    Settings s;
    s.rho=blood["rho"].as<double>();
    s.viscosity=blood["mu"].as<double>();
    s.dt=solver["Period"].as<double>()/steps;
    s.creep=configValue<bool>(solver,"creep",true,"solver");
    s.shear=profile(solver,"shear");
    s.convection=profile(solver,"convection");
    const auto junction=configValue<std::string>(solver,"junction","pressure","solver");
    if (junction=="total_head") s.junction=Junction::totalHead;
    else if (junction!="pressure") throw std::invalid_argument("invalid Reymond junction");
    const auto order=configValue<std::string>(solver,"flow_history","quadratic","solver");
    if (order=="linear") s.history=HistoryOrder::linear;
    else if (order!="quadratic") throw std::invalid_argument("invalid Reymond flow_history");
    const auto area=configValue<std::string>(solver,"parabolic_area","reference","solver");
    if (area=="instantaneous") s.instantaneousParabolic=true;
    else if (area!="reference") throw std::invalid_argument("invalid Reymond parabolic_area");
    const auto rule=configValue<std::string>(solver,"friction_rule","trapezoid","solver");
    if (rule=="conical") s.conicalFriction=true;
    else if (rule!="trapezoid") throw std::invalid_argument("invalid Reymond friction_rule");
    const auto spatial=configValue<std::string>(solver,"spatial","element","solver");
    if (spatial=="nodal") s.spatial=Spatial::nodal;
    else if (spatial!="element") throw std::invalid_argument("invalid Reymond spatial scheme");
    s.initialPressure=r["initial_pressure"].as<double>();
    s.initialFlow=configValue<double>(r,"initial_flow",0.,"reymond");
    s.venousPressure=configValue<double>(r,"venous_pressure",0.,"reymond");
    const Drive drive(r,steps);
    const auto vessels=readNetwork(config["network"]);
    Network graph(s,vessels,r["inlet_node"].as<int>(),drive.heart);
    const auto x=graph.stations();
    const size_t n=x.size(), nc=graph.capacitors().size();
    if (size_t(steps+1)>12000000/n)
        throw std::length_error("Reymond cycle history exceeds 12 million station samples");
    const bool interior=configValue<bool>(solver,"write_interior",false,"solver");
    std::set<std::string> labels;
    if (const auto selected=solver["observe"]) {
        if (!selected.IsSequence() || !selected.size())
            throw std::invalid_argument("Reymond observe expects a nonempty list of vessel labels");
        for (auto label : selected) if (!labels.insert(label.as<std::string>()).second)
            throw std::invalid_argument("Reymond duplicate observation label");
    } else for (const auto& v : vessels) labels.insert(v.label);
    std::vector<size_t> printed;
    std::vector<Segment> segments;
    double volume=graph.chamber().value_or(Chamber{}).volume;
    for (const auto& c : graph.capacitors()) volume+=c.storage;
    for (size_t i=0,j=0; i<vessels.size(); ++i) {
        const auto& v=vessels[i];
        Segment seg{j,j+v.elements,s.spatial};
        seg.previous=seg.current=seg.volume(graph.samples(),v.length);
        volume+=seg.current;
        segments.push_back(seg);
        if (labels.erase(v.label))
            for (size_t u=0; u<=v.elements; ++u)
                if (interior || !u || u==v.elements || u==v.elements/2 || u==(v.elements+1)/2)
                    printed.push_back(j+u);
        j+=v.elements+1;
    }
    if (!labels.empty()) throw std::invalid_argument("unknown Reymond observation "+*labels.begin());
    std::vector<Sample> cycle((steps+1)*n);
    std::vector<Capacitor> cap((steps+1)*nc);
    std::vector<Budget> ledger(steps+1);
    double before=volume, prior=volume;
    RunFiles files;
    const auto dir=files.stage(configValue<std::string>(config,"outputDir","results-reymond","case"));
    auto history=output(dir,"cycles.csv");
    history<<"cycle,p_rel_l2,q_rel_l2,p_peak_change,q_peak_change,p_station,q_station,"
              "p_point_change,q_point_change,junction_m3_s,mass_m3_s,wk3_m3_s,heart_m3_s,"
              "momentum_Pa,head_Pa,inventory_m3_s,inventory_integral_m3,inlet_m3,distal_m3,"
              "min_area_ratio,max_iterations,mean_iterations";
    if (fields) history<<",area_peak_change,stress_peak_change,flux_peak_change";
    history<<'\n';
    std::cout<<"Reymond "<<vessels.size()<<" vessels, "<<graph.nodeCount()
             <<" pressure nodes, "<<nc<<" WK3s, dt="<<s.dt<<" s\n";
    int consecutive=0;
    for (int c=1; c<=limit; ++c) {
        std::vector<Norm> pNorm(n),qNorm(n);
        std::vector<Fields> fieldNorm(fields ? n : 0);
        Summary sums;
        for (auto& segment : segments) {
            segment.start=segment.effective();
            segment.input=segment.output=0.;
        }
        before=prior;
        for (int j=0; j<=steps; ++j) {
            Audit a;
            if (j) {
                try {
                    a=drive.heart ? graph.advanceHeart(drive.values[j]) : graph.advanceInflow(drive.values[j]);
                } catch (const std::exception& ex) {
                    throw std::runtime_error("Reymond cycle "+std::to_string(c)+" step "+
                                             std::to_string(j)+": "+ex.what());
                }
                sums.record(a,s.dt);
                for (size_t i=0; i<vessels.size(); ++i)
                    segments[i].advance(graph.samples(),vessels[i].length,s.dt);
                prior=volume;
                volume=a.totalVolume;
            }
            const auto u=graph.samples();
            for (size_t i=0; i<n; ++i) {
                auto& stored=cycle[j*n+i];
                if (c>1) {
                    pNorm[i].observe(stored.p,u[i].p);
                    qNorm[i].observe(stored.q,u[i].q);
                    if (fields) fieldNorm[i].observe(stored,u[i]);
                }
                stored=u[i];
            }
            const auto z=graph.capacitors();
            std::copy(z.begin(),z.end(),cap.begin()+j*nc);
            ledger[j]={volume,a.inletFlow,a.distalFlow,a.inventoryRate,graph.chamber().value_or(Chamber{})};
            if (!j && c==1 && drive.heart) {
                auto& h=ledger[j].heart;
                h.isovolumicPressure=drive.values.front()*(h.volume-drive.heart->deadVolume);
            }
        }
        const Peak p(pNorm),q(qNorm);
        FieldMax worst;
        for (const auto& f : fieldNorm) worst.merge(f);
        history<<c<<',';
        if (c>1) history<<p.rms<<','<<q.rms<<','<<p.ratio<<','<<q.ratio<<','<<p.station<<','
                        <<q.station<<','<<p.point<<','<<q.point;
        else history<<",,,,,,,";
        history<<','<<sums.junction<<','<<sums.segment<<','<<sums.load<<','<<sums.chamber<<','
               <<sums.momentum<<','<<sums.head<<','<<sums.rate<<','<<sums.defect<<','<<sums.inlet<<','<<sums.distal
               <<','<<sums.minArea<<','<<sums.most<<','<<double(sums.iterations)/steps;
        if (fields) {
            if (c==1) history<<",,,";
            else history<<','<<worst.area<<','<<worst.stress<<','<<worst.flux;
        }
        history<<'\n';
        if (c>1 && std::max(p.ratio,q.ratio)<tolerance &&
            (!fields || worst.maximum()<fieldTolerance)) ++consecutive;
        else consecutive=0;
        if (c>=minimum && consecutive>=2) {
            std::cout<<"Stopped at cycle "<<c<<", p="<<p.ratio<<", q="<<q.ratio<<'\n';
            break;
        }
        if (c==limit && tolerance>0.) {
            std::ostringstream err;
            err<<"Reymond tolerance not reached twice, p="<<p.ratio<<", q="<<q.ratio
               <<" at "<<vessels[x[q.station].vessel].label<<" x="<<x[q.station].distance;
            if (fields) err<<", worst field change="<<worst.maximum();
            throw std::runtime_error(err.str());
        }
    }
    history.close();
    auto layout=output(dir,"stations.csv");
    layout<<"station,label,x_m\n";
    for (size_t j=0; j<n; ++j) layout<<j<<','<<vessels[x[j].vessel].label<<','<<x[j].distance<<'\n';
    layout.close();
    auto totals=output(dir,"segments.csv");
    totals<<"label,inlet_m3,outlet_m3,initial_bdf_m3,final_bdf_m3,final_volume_m3\n";
    for (size_t i=0; i<segments.size(); ++i) {
        const auto& g=segments[i];
        totals<<vessels[i].label<<','<<g.input<<','<<g.output<<','<<g.start<<','<<g.effective()
              <<','<<g.current<<'\n';
    }
    totals.close();
    auto waves=output(dir,"waveforms.csv"), distal=output(dir,"capacitors.csv");
    auto budget=output(dir,"ledger.csv");
    waves<<"step,station,p_Pa,q_m3_s,area_m2,elastic_m2,tau_Pa,momentum_m4_s2\n";
    distal<<"step,label,pc_Pa,storage_m3,distal_m3_s\n";
    budget<<"step,t_s,volume_m3,previous_m3,inlet_m3_s,distal_m3_s,error_m3_s";
    if (drive.heart) budget<<",E_star_Pa_m3,lv_m3,p_star_Pa,mitral_m3_s,aortic_m3_s";
    budget<<'\n';
    for (int j=0; j<=steps; ++j) {
        for (const auto v : printed) {
            const auto& m=cycle[j*n+v];
            waves<<j<<','<<v<<','<<m.p<<','<<m.q<<','<<m.area<<','<<m.elasticArea<<','
                 <<m.wallStress<<','<<m.momentumFlux<<'\n';
        }
        for (size_t t=0; t<nc; ++t) {
            const auto& z=cap[j*nc+t];
            distal<<j<<','<<vessels[z.vessel].label<<','<<z.pressure<<','<<z.storage<<','
                  <<z.outflow<<'\n';
        }
        const auto& z=ledger[j];
        budget<<j<<','<<j*s.dt<<','<<z.volume<<','<<(j ? ledger[j-1].volume : before)<<',';
        if (j) budget<<z.input<<','<<z.distal<<','<<z.error;
        else budget<<",,";
        if (drive.heart) {
            const auto& h=z.heart;
            budget<<','<<drive.values[j]<<','<<h.volume<<','<<h.isovolumicPressure<<','
                  <<h.filling<<','<<h.ejection;
        }
        budget<<'\n';
    }
    waves.close();
    distal.close();
    budget.close();
    files.publish();
    return 0;
}

} // namespace eon::cardio1d::reymond
