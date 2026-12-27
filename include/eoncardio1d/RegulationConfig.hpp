#pragma once
#include "PeripheralRegulation.hpp"
#include "ConfigValue.h"
#include <iomanip>
#include <ostream>

namespace eon::cardio1d::regulation {

// The top-level switch is a master switch. A bed can opt out or override
// numerical parameters, but cannot silently start feedback in a disabled run.
inline Parameters settings(const YAML::Node& node, Parameters p = {}, bool local = false) {
    if (!node || (local && !p.enabled)) return p;
    if (!node.IsMap()) throw std::invalid_argument("regulation must be a mapping with enabled: true/false");
    p.enabled = configValue(node, "enabled", p.enabled, "regulation");
    for (const auto& entry : node) {
        const auto key = entry.first.as<std::string>();
        if (key != "enabled" && key != "tau" && key != "updateCycles" && key != "gain" &&
            key != "referenceFlow" && key != "pulsatility" && key != "radiusTolerance")
            throw std::invalid_argument("unknown regulation parameter: " + key);
    }
    if (!p.enabled) return p;
    p.tau = configValue(node, "tau", p.tau, "regulation");
    p.updateCycles = configValue(node, "updateCycles", p.updateCycles, "regulation");
    p.gain = configValue(node, "gain", p.gain, "regulation");
    p.referenceFlow = configValue(node, "referenceFlow", p.referenceFlow, "regulation");
    p.pulsatility = configValue(node, "pulsatility", p.pulsatility, "regulation");
    p.radiusTolerance = configValue(node, "radiusTolerance", p.radiusTolerance, "regulation");
    return p;
}

inline void overrideSwitch(YAML::Node& cfg, const std::string& value) {
    if (value != "on" && value != "off") throw std::invalid_argument("--regulation expects on or off");
    cfg["regulation"]["enabled"] = value == "on";
}

inline void describe(std::ostream& out, std::size_t node, const Controller& c, double duration) {
    const auto interval = c.interval() * c.period();
    out << "Regulation node=" << node << " tau=" << c.parameters().tau << " s, T=" << c.period()
        << " s, updateCycles=" << c.interval() << " (" << interval << " s)";
    if (duration <= interval * (1. + 8. * std::numeric_limits<double>::epsilon()))
        out << " | no subsequent step with refreshed impedance in this run";
    if (interval > c.parameters().tau) out << " | update interval exceeds tau";
    out << '\n';
}

inline void writeHeader(std::ostream& out) {
    out << std::setprecision(17)
        << "time_s,node,cycle,period_s,tau_s,update_cycles,mean_abs_flow_m3_s,reference_flow_m3_s,"
           "rpsi_per_s,shear_ratio,target_radius_ratio,radius_ratio,applied_radius_ratio,"
           "resistance_Pa_s_m3,updated,updates,initial_resistance_Pa_s_m3\n";
}

inline void writeBeat(std::ostream& out, std::size_t node, const Controller& c, double resistance,
                      double initialResistance) {
    const auto& b = c.beat();
    out << b.cycle*c.period() << ',' << node << ',' << b.cycle << ',' << c.period() << ','
        << c.parameters().tau << ',' << c.interval() << ',' << b.meanAbsFlow << ','
        << c.parameters().referenceFlow << ',' << b.rpsi << ',' << b.shearRatio << ','
        << b.target << ',' << b.radius << ',' << b.applied << ',' << resistance << ','
        << int(b.updated) << ',' << b.updates << ',' << initialResistance << '\n';
}
} // namespace eon::cardio1d::regulation
