#pragma once
#include "ShockPredictor.hpp"
#include "ShockBalance.hpp"
#include "Artery.h"
#include <functional>
#include <optional>
namespace eon::cardio1d::shockfv {
std::optional<Options> options(const YAML::Node &config);
std::optional<jrs::Solution> causalSplit(std::span<const jrs::Ray> rays);
std::optional<jrs::Solution> lossySplit(std::span<const jrs::Ray> rays);
void initialize(const YAML::Node &config, const std::vector<Artery *> &vessels, NetworkStorage &storage,
                const Options &opt);
struct Retry : std::runtime_error {
    double limit;
    Retry(const std::string &msg, double cap) : std::runtime_error(msg), limit(cap) {}
};
// Called at both time nodes after every vessel's traces are available.
// Boundary ledgers are trial-local; no vessel mean is written until both pass.
using Boundaries = std::function<void(int stage, double fraction, double weight)>;
// Endpoint means after the full trial. A rejected event must leave all
// accepted vessel, terminal, tracer and entropy states untouched.
using TrialCheck = std::function<void(Artery *, U, U)>;
void publish(Artery &v,std::span<const U> cells);
struct Tracer {
    struct Segment {
        std::size_t start, end;
        std::vector<double> amount; // A times concentration
        double inflow, backflow;
    };
    std::vector<Segment> segments;
    std::size_t nodes = 0;
    double outward = 0.;
    Tracer(const YAML::Node &config, const std::vector<Artery *> &vessels, std::size_t n);
    double inventory(const std::vector<Artery *> &vessels) const;
};
void advance(const std::vector<Artery *> &vessels, const Options &opt, double dt,
             const Boundaries &boundaries, Tracer *tracer = nullptr, EntropyAudit *audit = nullptr,
             const TrialCheck &beforePublish = {});
int run(const YAML::Node &config, TimeInfo clock, const Options &opt);
} // namespace eon::cardio1d::shockfv
