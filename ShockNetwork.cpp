#include "eoncardio1d/ShockNetwork.hpp"
#include "eoncardio1d/ShockEquilibrium.hpp"
#include "eoncardio1d/NetworkEntropy.hpp"
#include "eoncardio1d/CellEntropy.hpp"
#include "eoncardio1d/SmoothFV.hpp"
#include <set>

namespace eon::cardio1d::shockfv {
// All ray velocities point away from the node. A single supercritical
// inflow fixes both traces on that ray. Distribute its flux by reference
// area and its total pressure without loss. A backward wave in ANY daughter
// invalidates this closure, so solve the original coupled JRS instead.
static std::optional<jrs::Solution> splitImpl(std::span<const jrs::Ray> rays, bool losses) {
    if (rays.size() < 3 || rays.size() > 4)
        return {};
    std::size_t parent = rays.size();
    double area = 0.;
    for (std::size_t i = 0; i < rays.size(); ++i) {
        const auto &r = rays[i];
        if (r.tube.law == jrs::Law::cuff || r.tube.rho != rays[0].tube.rho ||
            (!losses && (r.loss != 0. || r.inflowLoss != 0. || r.resistance != 0.)))
            return {};
        if (r.velocity < -r.tube.c(r.area)) {
            if (parent != rays.size())
                return {};
            parent = i;
        } else
            area += r.tube.a0;
    }
    if (parent == rays.size())
        return {};
    const auto &p = rays[parent];
    if (p.splitWeight > 0.)
        return {}; // reverse flow uses the coupled wave curves
    jrs::Solution out;
    out.head = p.tube.pressure(p.area) + .5 * p.tube.rho * p.velocity * p.velocity;
    const double q = p.area * p.velocity;
    auto drop = [](const jrs::Ray &r, double flow) {
        const double k = r.loss + (flow < 0. ? r.inflowLoss : 0.);
        return flow * (r.resistance + .5 * r.tube.rho * k * std::abs(flow) / (r.area * r.area));
    };
    if (losses) {
        out.head += drop(p, q);
        out.dissipatedPower = drop(p, q) * q;
    }
    out.imbalance = q;
    out.face[parent] = {p.area, p.velocity, p.tube.c(p.area), out.head, q, 0., 0., jrs::Wave::incident};
    for (std::size_t j = 0; j < rays.size(); ++j)
        if (j != parent) {
            const auto &r = rays[j];
            const auto &t = r.tube;
            Law m{t.a0, t.beta, t.offset, t.rho, t.law == jrs::Law::vein};
            try {
                const double part = r.splitWeight > 0. ? -q * r.splitWeight : -q * t.a0 / area;
                const double dp = losses ? drop(r, part) : 0.;
                auto z = equilibrium(m, part, (out.head - dp) / t.rho, true);
                double edge = 0.;
                homogeneous(z, {r.area, r.velocity * r.area}, m, &edge);
                if (!(edge > 0. && z.u() > m.c(z.a)))
                    return {};
                out.dissipatedPower += dp * part;
                out.face[j] = {z.a, z.u(), m.c(z.a), t.rho * m.head(z) + dp,
                               z.q, 0.,    edge,     jrs::Wave::transmitted};
                out.imbalance += z.q;
            } catch (const std::domain_error &) {
                return {};
            }
        }
    return out;
}
std::optional<jrs::Solution> causalSplit(std::span<const jrs::Ray> rays) {
    return splitImpl(rays, false);
}
std::optional<jrs::Solution> lossySplit(std::span<const jrs::Ray> rays) {
    return splitImpl(rays, true);
}

std::optional<Options> options(const YAML::Node &cfg) {
    const auto s = cfg["solver"];
    const auto name = s["scheme"].as<std::string>("legacy");
    if (name == "legacy" && s["frontTracking"])
        throw std::invalid_argument("frontTracking needs a shock scheme");
    if (s["implicitLedger"] && s["shockTime"].as<std::string>("") != "implicit_midpoint" &&
        s["shockTime"].as<std::string>("") != "implicit_gauss4")
        throw std::invalid_argument("implicitLedger requires implicit_midpoint or implicit_gauss4");
    if (name == "legacy") {
        if (s["shockSpace"] || s["shockTime"] || s["materialInterface"] || s["shockTracer"] ||
            s["shockJunction"] || cfg["circulation"] || s["cellLedger"] || s["trackInterval"] || s["lossFit"])
            throw std::invalid_argument("shock controls require an explicit solver.scheme");
        for (const auto &v : cfg["network"])
            if (v["shockRegions"] || v["shockInitial"] || v["frictionEquilibrium"] || v["trackShock"] ||
                v["outletType"].as<std::string>("") == "wk3_implicit" ||
                v["outletType"].as<std::string>("") == "wk3_sdirk2")
                throw std::invalid_argument("shock initial data require an explicit solver.scheme");
        return {};
    }
#if defined(USE_TRANSPORT) || defined(USE_ADIOS2)
    throw std::invalid_argument("shock schemes require USE_TRANSPORT=OFF and USE_ADIOS2=OFF");
#endif
    Options o;
    const auto junction = s["shockJunction"].as<std::string>("jrs");
    if (junction != "jrs" && junction != "causal_split" && junction != "lossy_split" &&
        junction != "geometry_split" && junction != "flow_split" && junction != "calibrated_split" &&
        junction != "asymmetric_split")
        throw std::invalid_argument("unknown shockJunction");
    const bool fitted = junction == "calibrated_split" || junction == "asymmetric_split";
    if (fitted != s["lossFit"].IsDefined())
        throw std::invalid_argument("lossFit requires calibrated_split or asymmetric_split");
    if (s["lossVelocity"] && junction != "flow_split" && !fitted)
        throw std::invalid_argument("lossVelocity requires flow_split");
    o.causalSplit = junction == "causal_split";
    o.lossy = junction == "lossy_split" || junction == "geometry_split" || junction == "flow_split" || fitted;
    o.adaptive = name == "cell_entropy_adaptive";
    o.stageDrag = name == "cell_entropy_drag4" || o.adaptive;
    o.fourth = name == "cell_entropy_rk4" || o.stageDrag;
    o.smoothEntropy = name == "cell_entropy_smooth" || o.fourth;
    o.patchEntropy = name == "cell_entropy_patch" || o.smoothEntropy;
    o.cellEntropy = name == "cell_entropy" || o.patchEntropy;
    o.cellLedger = s["cellLedger"].as<bool>(false);
    if (o.cellLedger && !o.cellEntropy)
        throw std::invalid_argument("cellLedger requires cell_entropy");
    o.networkEntropy = name == "network_entropy";
    o.transcritical = name == "friction_transcritical";
    o.entropyBlend = name == "entropy_fct";
    o.frictionBalance = name == "friction_ghr";
    if (name == "godunov_piecewise" || o.networkEntropy || o.transcritical || o.cellEntropy)
        o.flux = Flux::godunov;
    else if (name == "ghr_hll" || o.frictionBalance)
        o.flux = Flux::ghrHll;
    else if (name == "dot")
        o.flux = Flux::dot;
    else if (name == "entropy_llf" || name == "muscl_llf" || o.entropyBlend)
        o.flux = Flux::entropy;
    else
        throw std::invalid_argument("unknown solver.scheme: " + name);
    o.cfl = s["Ccfl"].as<double>(.45);
    if (!(o.cfl > 0 && o.cfl <= .5))
        throw std::invalid_argument("shock schemes need 0 < Ccfl <= 0.5");
    const auto time = s["shockTime"].as<std::string>(o.fourth ? "rk4" : "ssprk2");
    if (o.fourth) {
        if (time != "rk4" || cfg["circulation"] || s["shockSpace"])
            throw std::invalid_argument("cell_entropy_rk4 requires native RK4 space and static terminals");
    } else if (time == "ader3")
        o.ader = true;
    else if (time == "implicit_midpoint" || time == "implicit_gauss4")
        o.midpoint = true;
    else if (time != "ssprk2")
        throw std::invalid_argument("invalid shockTime");
    const auto space = s["shockSpace"].as<std::string>(
        name == "entropy_llf" || o.frictionBalance || o.transcritical || o.midpoint ? "constant"
        : o.cellEntropy                                                             ? "hybrid_weno5"
        : o.ader || o.entropyBlend || o.networkEntropy                              ? "weno5"
                                                                                    : "characteristic");
    o.cubicPort = space == "fv4_port" && o.midpoint;
    o.gauss = time == "implicit_gauss4";
    if (o.gauss && !o.cubicPort)
        throw std::invalid_argument("implicit_gauss4 requires fv4_port");
    if ((space == "fv4" && o.midpoint) || o.cubicPort)
        o.implicitFV = true;
    else if (space == "constant")
        o.space = Space::constant;
    else if (space == "weno5")
        o.space = Space::weno5;
    else if (space == "hybrid_weno5")
        o.space = Space::hybridWeno5;
    else if (space != "characteristic")
        throw std::invalid_argument("invalid shockSpace");
    if (o.ader && !usesWeno(o.space))
        throw std::invalid_argument("ader3 requires weno5 or hybrid_weno5");
    if (s["shockTracer"].as<bool>(false) && (o.flux != Flux::dot || o.ader))
        throw std::invalid_argument("shockTracer requires dot and ssprk2");
    if (name == "entropy_llf" && (o.space != Space::constant || o.ader))
        throw std::invalid_argument("entropy_llf requires constant + ssprk2");
    if (name == "muscl_llf" && (o.space != Space::characteristic || o.ader))
        throw std::invalid_argument("muscl_llf requires characteristic + ssprk2");
    if (o.entropyBlend && (o.space == Space::constant || o.ader))
        throw std::invalid_argument("entropy_fct needs high order space and ssprk2");
    if (o.networkEntropy && (o.space == Space::constant || o.ader))
        throw std::invalid_argument("network_entropy requires high order space and ssprk2");
    if (o.midpoint &&
        (name != "godunov_piecewise" || (!o.implicitFV && o.space != Space::constant) || !cfg["circulation"]))
        throw std::invalid_argument("implicit_midpoint or implicit_gauss4 requires godunov_piecewise and "
                                    "circulation (fv4_port also supported)");
    if (o.cellEntropy && (o.space == Space::constant || (o.ader && !o.smoothEntropy)))
        throw std::invalid_argument("cell_entropy requires high order space and ssprk2");
    if (o.transcritical && (o.space != Space::constant || o.ader))
        throw std::invalid_argument("friction_transcritical requires constant + ssprk2");
    if (o.frictionBalance && (o.space != Space::constant || o.ader))
        throw std::invalid_argument("friction_ghr needs constant + ssprk2");
    if (s["materialInterface"] &&
        (name != "godunov_piecewise" || s["materialInterface"].as<std::string>() != "lossless_subcritical"))
        throw std::invalid_argument("unsupported materialInterface");
    o.subcriticalInterface = s["materialInterface"].IsDefined();
    if (cfg["Cuff"] || cfg["Pressurization"] || cfg["tuneWindKessel"] || cfg["venousValves"] ||
        s["trackC0D"].as<bool>(false) || !s["junctionRiemann"].as<bool>(true))
        throw std::invalid_argument("shock stepping needs elastic vessels, JRS and static pressure data");
    const auto test = cfg["testCase"].as<std::string>("default");
    if (test != "default" && (test != "test1" || cfg["network"].size() != 1))
        throw std::invalid_argument("use explicit shockRegions for Riemann tests");
    for (const auto &v : cfg["network"]) {
        if (v["viscoelastic_boundary"])
            throw std::invalid_argument("viscoelastic_boundary requires the Kelvin-Voigt solver");
        if (v["tree_convolution"])
            throw std::invalid_argument("tree_convolution requires an ordinary structured-tree outlet");
        if (v["inlet_sampling"])
            throw std::invalid_argument("inlet_sampling requires the ordinary file inlet solver");
        if (v["viscoelastic"].as<bool>(false) || v["phi_visco"] || v["viscoelastic_model"] ||
            v["stenosis"].as<bool>(false) ||
            v["pressurization"].as<bool>(false) || v["vesselType"].as<std::string>("artery") == "cuff" ||
            v["reconstruction"] || v["sn"].as<int>() == v["tn"].as<int>())
            throw std::invalid_argument(
                "shock schemes require ordinary elastic vessels and solver.shockSpace");
    }
    return o;
}

namespace {
Law material(const Artery &v, int i) {
    return {v.A0[i], v.beta[i], v.Pext[i] + v.Pdiastole, v.rho, v.isVein()};
}
void require(U u, const Law &m) {
    if (!valid(u) || !std::isfinite(m.radius(u)) || !(m.c(u.a) > 0) || !std::isfinite(m.p(u.a)) ||
        !std::isfinite(m.flux(u).q))
        throw std::domain_error("nonpositive or nonfinite hydraulic state");
}
} // namespace
void publish(Artery &v, std::span<const U> cells) {
    v.maxCharacteristicSpeed = 0;
    v.badCell = -1;
    for (int i = 0; i < v.M; ++i) {
        auto b = cells[i];
        auto m = material(v, i);
        v.Aold[i] = b.a;
        v.Qold[i] = b.q;
        v.U[i] = b.u();
        v.c[i] = m.c(b.a);
        v.P[i] = m.p(b.a);
        v.maxCharacteristicSpeed = std::max(v.maxCharacteristicSpeed, m.radius(b));
    }
}
namespace {
U initial(const YAML::Node &r, const Law &m, U base) {
    int count = 0;
    for (auto k : {"A", "Pinit", "headPa", "ratio"})
        count += r[k].IsDefined();
    if (count > 1 || (r["u"] && (r["Q"] || r["headPa"])))
        throw std::invalid_argument("ambiguous shock initial data");
    double q = r["Q"].as<double>(0.);
    if (r["headPa"])
        return equilibrium(m, q, r["headPa"].as<double>() / m.rho, r["supercritical"].as<bool>(false));
    double a = r["A"]       ? r["A"].as<double>()
               : r["ratio"] ? r["ratio"].as<double>() * m.a0
               : r["Pinit"] ? inverse(m, r["Pinit"].as<double>())
                            : base.a;
    return {a, r["u"] ? a * r["u"].as<double>() : q};
}
struct Work {
    SmoothFV fv;
    LocalEntropy local;
    std::vector<double> g;
    EntropyGuard guard;
    NetworkGuard network;
    std::vector<Pair> steadyFaces;
    std::vector<U> start, mid, out;
    std::vector<Law> m;
    std::vector<Pair> faces;
    std::vector<double> tracerMid, tracerOut;
    explicit Work(int n) : start(n), mid(n), out(n), m(n), faces(n + 1) {}
};
// One scalar for the entire graph, with the actual numerical power at
// every port. Passive internal node powers therefore cancel or dissipate.
void limitGraph(std::vector<Work> &w, const std::vector<Artery *> &vessels, int stage, double dt,
                EntropyAudit &audit) {
    double theta = 1.;
    long double supply = 0., scale = 0.;
    for (std::size_t k = 0; k < w.size(); ++k) {
        auto &z = w[k];
        auto &high = stage ? z.out : z.mid;
        theta = std::min(theta, EntropyGuard::areaWeight(z.network.low, high));
        supply += z.network.supply;
        if (stage)
            for (std::size_t i = 0; i < z.m.size(); ++i) {
                auto m = z.m[i];
                scale +=
                    vessels[k]->dx * (std::abs(mechanical(z.start[i], m)) + (m.k + std::abs(m.pe)) * m.a0);
            }
    }
    auto excess = [&](double t) {
        long double e = -supply;
        for (std::size_t k = 0; k < w.size(); ++k) {
            auto &z = w[k];
            for (std::size_t i = 0; i < z.m.size(); ++i) {
                auto u = EntropyGuard::blend(z.network.low[i], z.out[i], t);
                const auto &m = z.m[i];
                e += vessels[k]->dx * (mechanical(u, m) - mechanical(z.start[i], m));
            }
        }
        if (!std::isfinite(e))
            throw std::domain_error("invalid graph energy");
        return e;
    };
    if (stage) {
        const auto tolerance = 256. * std::numeric_limits<double>::epsilon() * (scale + std::abs(supply));
        if (excess(theta) > tolerance) {
            if (excess(0.) > tolerance)
                throw std::domain_error("network entropy budget has no admissible reference");
            double lo = 0., hi = theta;
            for (int it = 0; it < 46; ++it) {
                double x = .5 * (lo + hi);
                if (excess(x) <= 0.)
                    lo = x;
                else
                    hi = x;
            }
            theta = lo;
        }
        audit.networkDefect = std::max(0., double(excess(theta)));
        audit.networkSupply = double(supply);
    }
    audit.limited += theta < 1.;
    audit.minTheta = std::min(audit.minTheta, theta);
    for (std::size_t k = 0; k < w.size(); ++k) {
        auto &z = w[k];
        auto &high = stage ? z.out : z.mid;
        const auto &v = *vessels[k];
        for (std::size_t i = 0; i < high.size(); ++i) {
            U &cell = high[i];
            cell = EntropyGuard::blend(z.network.low[i], cell, theta);
            require(cell, z.m[i]);
            if (stage) {
                double old = cell.q;
                cell.q *= std::exp(.5 * dt * v.Cf / cell.a);
                audit.frictionLoss += .5 * v.rho * v.dx *
                                      ((old * old - cell.q * cell.q) / cell.a +
                                       (v.Qold[i] * v.Qold[i] - z.start[i].q * z.start[i].q) / z.start[i].a);
                require(cell, z.m[i]);
            }
        }
    }
}
} // namespace

void initialize(const YAML::Node &cfg, const std::vector<Artery *> &vessels, NetworkStorage &storage,
                const Options &opt) {
    for (std::size_t k = 0; k < vessels.size(); ++k) {
        Artery &v = *vessels[k];
        const auto node = cfg["network"][k];
        using Cell = NetworkStorage::Cell;
        using Face = NetworkStorage::Face;
        const auto regions = node["shockRegions"], init = node["shockInitial"];
        const auto steady = node["frictionEquilibrium"];
        if (opt.transcritical && !steady)
            throw std::invalid_argument("friction_transcritical requires frictionEquilibrium");
        if (steady && ((!opt.frictionBalance && !opt.transcritical) || !steady.IsMap() || init ||
                       cfg["testCase"].as<std::string>("default") != "default"))
            throw std::invalid_argument("frictionEquilibrium needs friction_ghr and material-only regions");
        if ((regions && (!regions.IsSequence() || !regions.size())) || (init && !init.IsMap()) ||
            (init && regions))
            throw std::invalid_argument("use one shockInitial map or a nonempty shockRegions list");
        if (cfg["testCase"].as<std::string>("default") == "test1" &&
            (regions || init || v.M % 2 || std::abs(v.Length - .2) > 1e-12))
            throw std::invalid_argument("test1 requires L=0.2, even M and no other initial data");
        if (usesWeno(opt.space) && v.M < 5)
            throw std::invalid_argument("weno5 needs M >= 5");
        std::vector<U> values(v.M);
        for (int i = 0; i < v.M; ++i)
            values[i] = {v.Aold[i], v.Qold[i]};
        int prev = -1;
        for (std::size_t j = 0; j < (regions ? regions.size() : init ? 1u : 0u); ++j) {
            const YAML::Node r = regions ? regions[j] : init;
            if (!r.IsMap())
                throw std::invalid_argument("expected initial state map");
            for (auto it : r) {
                const auto key = it.first.as<std::string>();
                if (steady && key != "from" && key != "A0" && key != "Pext" && key != "beta")
                    throw std::invalid_argument("frictionEquilibrium needs material-only regions");
                static const std::set<std::string> allowed{
                    "from", "A0", "beta",   "Pext",  "Pinit",         "A",
                    "Q",    "u",  "headPa", "ratio", "supercritical", "phi"};
                if (!allowed.count(key))
                    throw std::invalid_argument("unknown shock initial field " + key);
                if (key == "phi" && !cfg["solver"]["shockTracer"].as<bool>(false))
                    throw std::invalid_argument("phi requires shockTracer");
            }
            const int first = regions ? r["from"].as<int>() : 0;
            const int end = regions && j + 1 < regions.size() ? regions[j + 1]["from"].as<int>() : v.M;
            if ((j == 0 && first != 0) || first <= prev || end <= first || end > v.M ||
                (!regions && r["from"]))
                throw std::invalid_argument("shockRegions must start at cell 0 and increase strictly");
            prev = first;
            for (int i = first; i < end; ++i) {
                storage.field(k, Cell::A0)[i] = r["A0"].as<double>(v.A0[i]);
                storage.field(k, Cell::beta)[i] = r["beta"].as<double>(v.beta[i]);
                v.Pext[i] = r["Pext"].as<double>(v.Pext[i]);
                const auto m = material(v, i);
                if (!(m.a0 > 0 && m.k > 0 && std::isfinite(m.k + m.a0 + m.pe)))
                    throw std::invalid_argument("invalid shock material");
                values[i] = initial(r, m, r["A0"] || r["beta"] || r["Pext"] ? U{m.a0, 0} : values[i]);
            }
        }
        if (opt.transcritical) {
            transcriticalReference(v, steady, values);
        } else if (steady) {
            const double q = steady["Q"].as<double>();
            double h = steady["headPa"].as<double>() / v.rho;
            if (!std::isfinite(q + h))
                throw std::invalid_argument("invalid friction equilibrium");
            for (int i = 0; i < v.M; ++i) {
                auto law = material(v, i);
                auto l = equilibrium(law, q, h);
                values[i] = frictionTrace(l, law, .5 * v.dx * v.Cf);
                h = law.head(frictionTrace(values[i], law, .5 * v.dx * v.Cf));
            }
        }
        for (int i = 0; i < v.M; ++i) {
            require(values[i], material(v, i));
            if (opt.frictionBalance && std::abs(values[i].u()) >= material(v, i).c(values[i].a))
                throw std::invalid_argument("friction_ghr requires subcritical data");
            if (opt.flux == Flux::entropy && material(v, i) != material(v, 0))
                throw std::invalid_argument(
                    "LLF needs homogeneous vessels; split the vessel at material jumps");
        }
        // Each endpoint uses its adjacent piecewise-constant cell's material.
        for (int f : {0, v.M}) {
            int i = f ? f - 1 : 0;
            storage.field(k, Face::A0Interface)[f] = v.A0[i];
            storage.field(k, Face::betaInterface)[f] = v.beta[i];
            storage.field(k, Face::c0Interface)[f] = material(v, i).c(v.A0[i]);
        }
        publish(v, values);
        v.A0Star = v.Aold[0];
        v.AMStar = v.Aold.back();
        v.Q0Star = v.Qold[0];
        v.QMStar = v.Qold.back();
    }
}

Tracer::Tracer(const YAML::Node &cfg, const std::vector<Artery *> &vessels, std::size_t n) : nodes(n) {
    for (std::size_t k = 0; k < vessels.size(); ++k) {
        auto &v = *vessels[k];
        const auto def = cfg["network"][k], rs = def["shockRegions"], init = def["shockInitial"];
        Segment s{def["sn"].as<std::size_t>() - 1,
                  def["tn"].as<std::size_t>() - 1,
                  {},
                  def["inletPhi"].as<double>(0.),
                  def["backflowPhi"].as<double>(0.)};
        if (s.start >= n || s.end >= n ||
            !(s.inflow >= 0 && s.backflow >= 0 && std::isfinite(s.inflow + s.backflow)))
            throw std::invalid_argument("invalid tracer boundary");
        std::size_t j = 0;
        for (int i = 0; i < v.M; ++i) {
            if (rs && j + 1 < rs.size() && rs[j + 1]["from"].as<int>() == i)
                ++j;
            const auto r = rs ? rs[j] : init;
            const double phi = r ? r["phi"].as<double>(0.) : 0.;
            if (!(phi >= 0 && std::isfinite(phi * v.Aold[i])))
                throw std::invalid_argument("invalid tracer state");
            s.amount.push_back(phi * v.Aold[i]);
        }
        segments.push_back(std::move(s));
    }
}
double Tracer::inventory(const std::vector<Artery *> &vessels) const {
    long double value = 0;
    for (std::size_t i = 0; i < segments.size(); ++i)
        for (double a : segments[i].amount)
            value += a * vessels[i]->dx;
    return static_cast<double>(value);
}

namespace {
// Upwind the passive scalar with the SAME mass flux. Mix incoming streams
// at a massless node; only terminal crossings contribute to the ledger.
double tracerStage(const Tracer &tr, const std::vector<Artery *> &vessels, std::vector<Work> &w, int stage,
                   double dt) {
    struct Mix {
        int degree = 0;
        double incoming = 0, outgoing = 0;
    };
    std::vector<Mix> mix(tr.nodes);
    auto phi = [&](std::size_t k, int i) {
        return stage ? w[k].tracerMid[i] / w[k].mid[i].a : tr.segments[k].amount[i] / w[k].start[i].a;
    };
    auto collect = [&](std::size_t id, double q, double c) {
        auto &node = mix[id];
        ++node.degree;
        if (q < 0)
            node.incoming -= q * c;
        else
            node.outgoing += q;
    };
    for (std::size_t k = 0; k < w.size(); ++k) {
        auto &z = w[k];
        const auto &s = tr.segments[k];
        collect(s.start, z.faces.front().l.a, phi(k, 0));
        collect(s.end, -z.faces.back().l.a, phi(k, int(z.m.size()) - 1));
    }
    double net = 0;
    auto endpoint = [&](std::size_t id, double q, double c, double exterior) {
        const auto &node = mix[id];
        double f = q * c;
        if (q > 0)
            f = node.degree == 1 ? q * exterior : q / node.outgoing * node.incoming;
        if (node.degree == 1)
            net -= .5 * dt * f;
        return f;
    };
    for (std::size_t k = 0; k < w.size(); ++k) {
        auto &z = w[k];
        const auto &s = tr.segments[k];
        const int n = int(z.m.size());
        auto &dest = stage ? z.tracerOut : z.tracerMid;
        dest.resize(n);
        double left = endpoint(s.start, z.faces.front().l.a, phi(k, 0), s.inflow);
        for (int j = 0; j < n; ++j) {
            const double q = z.faces[j + 1].l.a;
            double right =
                j == n - 1 ? -endpoint(s.end, -q, phi(k, j), s.backflow) : q * phi(k, q >= 0 ? j : j + 1);
            double y = (stage ? z.tracerMid[j] : s.amount[j]) + dt / vessels[k]->dx * (left - right);
            if (!(y >= 0 && std::isfinite(y)))
                throw std::domain_error("tracer lost positivity");
            dest[j] = stage ? .5 * (s.amount[j] + y) : y;
            left = right;
        }
    }
    return net;
}
} // namespace
void EntropyGuard::apply(int stage, const Law &m, std::span<const U> start, std::span<U> high,
                         const Pair &left, const Pair &right, double dt, double dx, double cfl,
                         EntropyAudit &audit) {
    const std::span<const U> v = stage ? std::span<const U>(mid) : start;
    std::vector<U> low(v.size());
    U prev = left.r;
    double speed = std::max(left.speed, right.speed);
    for (std::size_t i = 0; i < v.size(); ++i) {
        const auto f = i + 1 == v.size() ? right : entropyLF(v[i], v[i + 1], m);
        speed = std::max({speed, f.speed, m.radius(v[i])});
        low[i] = v[i] + (dt / dx) * (prev - f.l);
        prev = f.r;
    }
    // At a terminal choose bar states giving exactly the imposed flux.
    // Their entropy increment is the discrete boundary supply. It vanishes
    // for matching traces apart from the usual physical entropy flux.
    U l = v.front(), r = v.back(), dl = left.r - m.flux(l), dr = m.flux(r) - right.l;
    speed = std::max({speed, -2. * dl.a / l.a, -2. * dr.a / r.a});
    const double cap = cfl * dx / speed;
    if (dt > cap * (1. + 1.e-12))
        throw Retry("LLF reference CFL", cap);
    auto bl = l + (1. / speed) * dl, br = r + (1. / speed) * dr;
    if (!valid(bl) || !valid(br))
        throw std::domain_error("invalid boundary bar");
    supply += .5 * dt *
              (entropyFlux(l, m) - entropyFlux(r, m) +
               speed * ((energy(bl, m) - energy(l, m)) + (energy(br, m) - energy(r, m))));
    if (!std::isfinite(supply))
        throw std::domain_error("invalid entropy supply");
    double t;
    if (!stage) {
        t = areaWeight(low, high);
    } else {
        long double e0 = 0., eLow = 0.;
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (!valid(low[i]))
                throw std::domain_error("invalid reference stage");
            low[i] = .5 * (low[i] + start[i]);
            e0 += energy(start[i], m);
            eLow += energy(low[i], m);
        }
        const long double bound = e0 + supply / dx;
        const double tol = 512. * std::numeric_limits<double>::epsilon() *
                           (e0 + std::abs(supply / dx) + v.size() * m.a0 * m.k / m.rho);
        // Only absorb roundoff if the low-order reference itself needs it.
        if (!std::isfinite(bound) || !std::isfinite(eLow) || eLow > bound + tol)
            throw std::domain_error("invalid LLF entropy reference");
        t = weight(low, high, m, std::max(bound, eLow));
        long double e1 = 0.;
        for (std::size_t i = 0; i < v.size(); ++i)
            e1 += energy(blend(low[i], high[i], t), m);
        audit.maxDefect = std::max(audit.maxDefect, double(dx * (e1 - bound)));
        audit.supply += supply;
    }
    for (std::size_t i = 0; i < high.size(); ++i)
        high[i] = blend(low[i], high[i], t);
    if (!stage)
        mid.swap(low);
    audit.minTheta = std::min(audit.minTheta, t);
    audit.limited += t < 1.;
}

void advance(const std::vector<Artery *> &vessels, const Options &opt, double dt,
             const Boundaries &boundaries, Tracer *tracer, EntropyAudit *audit,
             const TrialCheck &beforePublish) {
    if (!(dt > 0 && std::isfinite(dt)))
        throw std::invalid_argument("invalid shock dt");
    std::vector<Work> w;
    EntropyAudit stepAudit;
    w.reserve(vessels.size());
    for (auto *v : vessels) {
        auto &z = w.emplace_back(v->M);
        for (int i = 0; i < v->M; ++i) {
            z.m[i] = material(*v, i);
            z.start[i] = {v->Aold[i],
                          (opt.frictionBalance || opt.transcritical || (opt.stageDrag && opt.fourth))
                              ? v->Qold[i]
                              : v->Qold[i] * std::exp(.5 * dt * v->Cf / v->Aold[i])};
            require(z.start[i], z.m[i]);
        }
        if (opt.transcritical) {
            if (v->steadyArea.size() != z.start.size())
                throw std::logic_error("missing transcritical reference");
            auto base = [&](int i) { return U{v->steadyArea[i], v->steadyFlow}; };
            auto &b = z.steadyFaces;
            b.resize(v->M + 1);
            b.front() = constant(base(0), z.m.front());
            b.back() = constant(base(v->M - 1), z.m.back());
            for (int i = 1; i < v->M; ++i)
                b[i] = perturbationFace(base(i - 1), base(i), z.m[i - 1], z.m[i]);
        }
    }
    double tracerExchange = 0;
    if (tracer && (tracer->segments.size() != w.size() || opt.ader || opt.flux != Flux::dot))
        throw std::invalid_argument("invalid tracer integrator");
    // Use the same time quadrature on both sides of every junction.
    const bool ader =
        opt.ader && (!opt.smoothEntropy || std::all_of(w.begin(), w.end(), [](const Work &z) {
            return smoothBound(z.start, z.m) > 0. &&
                   std::all_of(z.m.begin(), z.m.end(), [&](const Law &m) { return m == z.m.front(); });
        }));
    const bool rk4 = opt.fourth && std::all_of(w.begin(), w.end(), [&](const Work &z) {
                         if (opt.adaptive) {
                             if (z.m.size() < 5)
                                 throw std::invalid_argument("cell_entropy_adaptive requires M >= 5");
                             return true;
                         }
                         if (z.m.size() < 5 || smoothBound(z.start, z.m) <= 0.)
                             return false;
                         for (size_t i = 0; i < z.m.size(); i++)
                             if (std::abs(z.start[i].u()) >= .9 * z.m[i].c(z.start[i].a))
                                 return false;
                         return true;
                     });
    if (!rk4 && opt.fourth && opt.stageDrag) {
        // The two-stage fallback needs its first half of the Strang split.
        for (size_t k = 0; k < w.size(); k++)
            for (auto &u : w[k].start)
                u.q *= std::exp(.5 * dt * vessels[k]->Cf / u.a);
    }
    if (rk4) {
        // All legs must expose traces at the same RK stage before a node solve.
        constexpr double abscissa[] = {0., .5, .5, 1.}, weight[] = {1. / 6, 1. / 3, 1. / 3, 1. / 6};
        for (auto &z : w) {
            z.mid = z.start;
            if (opt.adaptive)
                z.fv.low = SmoothFV::sensor(z.start, z.m);
            z.local.high.resize(z.m.size() + 1);
        }
        for (int stage = 0; stage < 4; stage++) {
            for (size_t k = 0; k < w.size(); k++)
                w[k].fv.reconstruct(*vessels[k], w[k].mid, w[k].m);
            boundaries(stage, abscissa[stage], dt * weight[stage]);
            for (size_t k = 0; k < w.size(); k++) {
                auto &z = w[k];
                auto &v = *vessels[k];
                auto &h = z.local.high;
                const double cap = opt.cfl * v.dx / z.fv.fluxes(v, z.m);
                if (opt.stageDrag) {
                    for (const auto &u : z.mid)
                        if (-dt * v.Cf > 1.5 * u.a)
                            throw std::domain_error("stiff drag requires split update");
                    z.fv.addDrag(v, dt * weight[stage]);
                }
                if (dt > cap * (1. + 1.e-12))
                    throw Retry("RK4 face CFL", cap);
                for (size_t j = 0; j < h.size(); j++) {
                    auto &f = z.fv.faces[j];
                    h[j].l = h[j].l + weight[stage] * f.l;
                    h[j].r = h[j].r + weight[stage] * f.r;
                    h[j].g += weight[stage] * z.fv.g[j];
                }
                if (stage < 3) {
                    for (int j = 0; j < v.M; j++) {
                        z.mid[j] = z.start[j] + (abscissa[stage + 1] * dt / v.dx) *
                                                    (z.fv.faces[j].r - z.fv.faces[j + 1].l);
                        require(z.mid[j], z.m[j]);
                    }
                } else {
                    SmoothFV::finish(z.start, z.m, z.out, h, dt, v, k, stepAudit, opt.cellLedger, z.fv.drag,
                                     z.fv.low);
                    for (int i = 0; i < v.M; i++)
                        require(z.out[i], z.m[i]);
                }
            }
        }
    } else
        for (int stage = 0; stage < 2; ++stage) {
            const double tau = ader ? .5 + (stage ? 1. : -1.) * .288675134594812882 : double(stage);
            for (std::size_t k = 0; k < w.size(); ++k) {
                auto &v = *vessels[k];
                auto &z = w[k];
                const auto &u = stage && !ader ? z.mid : z.start;
                for (int i = 0; i < v.M; ++i) {
                    auto trace = [&](int sign) {
                        if (opt.cellEntropy && !ader) {
                            if (i < 2 || i + 2 >= v.M || z.m[i - 1] != z.m[i] || z.m[i + 1] != z.m[i]) {
                                if (i < 2 || i + 2 >= v.M)
                                    return u[i];
                                for (int j : {i - 1, i + 1})
                                    if (std::abs(z.m[j].k - z.m[i].k) > .1 * z.m[i].k ||
                                        std::abs(z.m[j].a0 - z.m[i].a0) > .1 * z.m[i].a0)
                                        return u[i];
                            }
                            return headTrace(u, z.m, i, sign, opt.space);
                        }
                        if (opt.networkEntropy)
                            return headTrace(u, z.m, i, sign, opt.space);
                        if (opt.frictionBalance)
                            return frictionTrace(u[i], z.m[i], sign * .5 * v.dx * v.Cf);
                        auto j = reconstruct(u, z.m, i, sign, opt.space);
                        U f = predict(j, z.m[i], ader ? tau * dt / v.dx : 0.);
                        require(f, z.m[i]);
                        return f;
                    };
                    auto l = trace(-1), r = trace(1);
                    v.cellAl_hat[i] = l.a;
                    v.cellQl_hat[i] = l.q;
                    v.cellAr_hat[i] = r.a;
                    v.cellQr_hat[i] = r.q;
                }
            }
            boundaries(stage, tau, .5 * dt);
            for (std::size_t k = 0; k < w.size(); ++k) {
                auto &v = *vessels[k];
                auto &z = w[k];
                const auto &u = stage && !ader ? z.mid : z.start;
                auto &f = z.faces;
                U left{v.A0Star, v.Q0Star}, right{v.AMStar, v.QMStar};
                require(left, z.m.front());
                require(right, z.m.back());
                f[0] = constant(left, z.m.front());
                f[v.M] = constant(right, z.m.back());
                if (opt.cellEntropy)
                    z.g.resize(v.M + 1);
                for (int i = 1; i < v.M; ++i) {
                    U l{v.cellAr_hat[i - 1], v.cellQr_hat[i - 1]}, r{v.cellAl_hat[i], v.cellQl_hat[i]};
                    f[i] = opt.cellEntropy            ? entropyFace(l, r, z.m[i - 1], z.m[i], z.g[i])
                           : opt.transcritical        ? perturbationFace(l, r, z.m[i - 1], z.m[i])
                           : opt.subcriticalInterface ? face(l, r, z.m[i - 1], z.m[i])
                                                      : numerical(l, r, z.m[i - 1], z.m[i], opt.flux);
                }
                double vmax = 0;
                if (opt.cellEntropy)
                    vmax = z.local.prepare(stage, z.start, z.m, f, z.g, left, right, dt / v.dx);
                if (opt.networkEntropy)
                    vmax = z.network.prepare(stage, z.start, z.m, f.front(), f.back(), left, right, dt, v.dx);
                for (const auto &x : f) {
                    if (!(x.speed > 0 && std::isfinite(x.speed) && std::isfinite(x.l.a) &&
                          std::isfinite(x.l.q) && std::isfinite(x.r.q)))
                        throw std::domain_error("invalid interface flux");
                    vmax = std::max(vmax, x.speed);
                }
                for (int i = 0; i < v.M; ++i)
                    vmax = std::max(vmax, z.m[i].radius(u[i]));
                double limit = opt.cfl * v.dx / vmax;
                if (dt > limit * (1 + 1e-12))
                    throw Retry(v.name + ": shock face CFL", limit);
                for (int i = 0; i < v.M; ++i) {
                    U diff = (dt / v.dx) * (f[i].r - f[i + 1].l);
                    if (opt.frictionBalance) {
                        U l{v.cellAl_hat[i], v.cellQl_hat[i]}, r{v.cellAr_hat[i], v.cellQr_hat[i]};
                        // Flux differences from the local steady state include
                        // the friction integral. Do not split Cf a second time.
                        diff = (dt / v.dx) * ((f[i].r - z.m[i].flux(l)) - (f[i + 1].l - z.m[i].flux(r)));
                    }
                    if (opt.transcritical) {
                        auto &b = z.steadyFaces;
                        diff = (dt / v.dx) * ((f[i].r - b[i].r) - (f[i + 1].l - b[i + 1].l));
                        diff.q += dt * v.Cf * (u[i].u() - v.steadyFlow / v.steadyArea[i]);
                    }
                    if (opt.entropyBlend || opt.networkEntropy || opt.cellEntropy) {
                        if (stage)
                            z.out[i] = .5 * (z.start[i] + (u[i] + diff));
                        else
                            z.mid[i] = u[i] + diff;
                        continue;
                    }
                    if (stage == 0) {
                        z.mid[i] = opt.ader ? diff : u[i] + diff;
                        if (!opt.ader)
                            require(z.mid[i], z.m[i]);
                    } else {
                        if (opt.ader)
                            z.out[i] = u[i] + .5 * (z.mid[i] + diff);
                        else {
                            U candidate = u[i] + diff;
                            require(candidate, z.m[i]);
                            z.out[i] = .5 * z.start[i] + .5 * candidate;
                        }
                        require(z.out[i], z.m[i]);
                        if (!opt.frictionBalance && !opt.transcritical)
                            z.out[i].q *= std::exp(.5 * dt * v.Cf / z.out[i].a);
                        require(z.out[i], z.m[i]);
                    }
                }
                if (opt.cellEntropy) {
                    if (!stage) {
                        z.local.positivePredictor(z.mid, dt / v.dx);
                        for (int i = 0; i < v.M; ++i) {
                            require(z.mid[i], z.m[i]);
                        }
                    } else {
                        z.local.finish(z.start, z.m, z.out, dt, v.dx, v.Cf, v.Qold, k, stepAudit,
                                       opt.cellLedger, opt.patchEntropy, opt.smoothEntropy);
                        for (int i = 0; i < v.M; ++i)
                            require(z.out[i], z.m[i]);
                    }
                }
                if (opt.entropyBlend) {
                    auto &dest = stage ? z.out : z.mid;
                    z.guard.apply(stage, z.m.front(), z.start, dest, f.front(), f.back(), dt, v.dx, opt.cfl,
                                  stepAudit);
                    for (auto &cell : dest) {
                        require(cell, z.m.front());
                        if (stage)
                            cell.q *= std::exp(.5 * dt * v.Cf / cell.a);
                        require(cell, z.m.front());
                    }
                }
            }
            if (opt.networkEntropy)
                limitGraph(w, vessels, stage, dt, stepAudit);
            if (tracer)
                tracerExchange += tracerStage(*tracer, vessels, w, stage, dt);
        }
    if (beforePublish)
        for (std::size_t k = 0; k < w.size(); ++k)
            beforePublish(vessels[k], w[k].out.front(), w[k].out.back());
    for (std::size_t k = 0; k < w.size(); ++k) {
        publish(*vessels[k], w[k].out);
        if (tracer)
            tracer->segments[k].amount.swap(w[k].tracerOut);
    }
    if (tracer)
        tracer->outward += tracerExchange;
    if (audit) {
        audit->cellDefect = std::max(audit->cellDefect, stepAudit.cellDefect);
        audit->checks += stepAudit.checks;
        if (opt.cellLedger)
            audit->ledger.swap(stepAudit.ledger);
        audit->networkSupply += stepAudit.networkSupply;
        audit->networkDefect = std::max(audit->networkDefect, stepAudit.networkDefect);
        audit->frictionLoss += stepAudit.frictionLoss;
        audit->supply += stepAudit.supply;
        audit->maxDefect = std::max(audit->maxDefect, stepAudit.maxDefect);
        audit->minTheta = std::min(audit->minTheta, stepAudit.minTheta);
        audit->limited += stepAudit.limited;
    }
}
} // namespace eon::cardio1d::shockfv
