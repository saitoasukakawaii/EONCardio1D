#pragma once
#include "Artery.h"
#include "ConfigValue.h"
#include "CuffWindow.hpp"
#include <numeric>

namespace eon::cardio1d {

// One bladder may cover several internal segments. Split the native mesh
// at both cuff edges so changes in external pressure enter junction heads.
class CuffDriver {
    struct Segment {
        Artery* vessel;
        std::size_t id;
        std::vector<double> transfer;
        double reference_ml;
        double initial_ml = 0, net_ml = 0;
        double volume() const {
            return 1.e6*vessel->dx*std::accumulate(vessel->Aold.begin(),vessel->Aold.end(),0.);
        }
        double weightedVolume() const {
            return 1.e6*vessel->dx*std::inner_product(transfer.begin(),transfer.end(),
                                                      vessel->Aold.begin(),0.);
        }
    };
    std::vector<Segment> segments_;
    cuff::Protocol protocol_{};
    bool monitor_=false;

public:
    CuffDriver(const YAML::Node& cfg, const std::vector<Artery*>& vessels) {
        const auto p = cfg["Cuff"];
        monitor_=configValue(cfg["solver"],"cuffMonitor",false,"solver");
        if (!p) {
            if (monitor_) throw std::invalid_argument("solver.cuffMonitor requires Cuff");
            return;
        }
        if (!p.IsMap()) throw std::invalid_argument("Cuff must be a map");
        const std::set<std::string> keys{"start_s","inflate_s","hold_s","deflate_s","peak_mmhg","air_ml"};
        for (const auto& it : p)
            if (!keys.count(it.first.as<std::string>()))
                throw std::invalid_argument("Unknown Cuff parameter");
        protocol_ = {p["start_s"].as<double>(),p["inflate_s"].as<double>(),
                     p["hold_s"].as<double>(),p["deflate_s"].as<double>(),
                     p["peak_mmhg"].as<double>(),configValue(p,"air_ml",0.,"Cuff")};
        protocol_.validate();
        if (cfg["network"].size() != vessels.size()) throw std::invalid_argument("Cuff network size mismatch");
        for (std::size_t i=0; i<vessels.size(); ++i) {
            auto* v = vessels[i];
            if (!v->isCuff()) continue;
            const double edge = configValue(cfg["network"][i],"edge_fraction",0.,v->name);
            if (!(edge >= 0 && edge <= 0.5) || (edge > 0 && (v->M-1)*edge < 2))
                throw std::invalid_argument("Cuff edge must span at least two cell intervals and at most half the segment");
            Segment s{v,i+1,{},0.};
            for (int j=0; j<v->M; ++j) {
                const double distance = std::min(j,v->M-1-j);
                const double x = edge == 0 ? 1. : std::min(1.,distance/((v->M-1)*edge));
                s.transfer.push_back(v->cuff.wall.transmission*x*x*(3.-2.*x));
            }
            s.reference_ml = s.weightedVolume();
            s.initial_ml = s.volume();
            segments_.push_back(std::move(s));
        }
        if (segments_.empty()) throw std::invalid_argument("Cuff needs at least one vesselType: cuff");
    }

    bool enabled() const { return !segments_.empty(); }
    const cuff::Protocol& protocol() const { return protocol_; }
    bool monitored() const { return monitor_; }
    void beginWindow(CuffWindow& window) const {
        window.nodes.clear();
        window.segments.clear();
        for (const auto& s : segments_) {
            const auto& v=*s.vessel;
            const auto k=std::size_t(v.M/2);
            window.segments.push_back({s.id,k,v.Aold[k]});
        }
    }
    void sampleWindow(CuffWindow& window,double end,double dt) const {
        for (std::size_t j=0;j<segments_.size();++j) {
            const auto& v=*segments_[j].vessel;
            auto& sample=window.segments.at(j);
            const auto k=sample.cell;
            sample.sample(end,dt,v.Aold[k],v.A0[k],v.cuff.wall.pressure(v.Aold[k]/v.A0[k]),v.Qold[k]);
        }
    }
    double displacement() const {
        double ml = 0;
        for (const auto& s : segments_)
            ml += s.weightedVolume()-s.reference_ml;
        return ml;
    }

    // Check the physical inventory of each vessel separately. The weighted
    // displacement used by the bladder is not a conserved blood volume.
    double recordBalance(double dt) {
        double worst = 0;
        for (auto& s : segments_) {
            s.net_ml += 1.e6*dt*(s.vessel->Q0Star-s.vessel->QMStar);
            const double residual = s.volume()-s.initial_ml-s.net_ml;
            if (!std::isfinite(residual)) throw std::runtime_error("Nonfinite cuff volume balance");
            worst = std::max(worst,std::abs(residual));
        }
        return worst;
    }

    // Use accepted volumes only. Re-evaluate after advancing to synchronize
    // derived pressure output with the new state without changing A or Q.
    double apply(double time) const {
        const double p = protocol_.pressure(time,displacement());
        for (const auto& s : segments_) {
            auto& v = *s.vessel;
            for (int j=0; j<v.M; ++j)
                v.Pext[j] = v.Pext0 + cuff::pa_per_mmhg*s.transfer[j]*p;
        }
        return p;
    }
};

} // namespace eon::cardio1d
