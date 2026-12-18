#include "eoncardio1d/ShockNetwork.hpp"
#include <set>

namespace eon::cardio1d::shockfv {
std::optional<Options> options(const YAML::Node &cfg) {
    const auto s = cfg["solver"];
    const auto name = s["scheme"].as<std::string>("legacy");
    if (name == "legacy") {
        if (s["shockSpace"] || s["shockTime"] || s["materialInterface"] || s["shockTracer"])
            throw std::invalid_argument("shock controls require an explicit solver.scheme");
        for (const auto &v : cfg["network"])
            if (v["shockRegions"] || v["shockInitial"])
                throw std::invalid_argument("shock initial data require an explicit solver.scheme");
        return {};
    }
#if defined(USE_TRANSPORT) || defined(USE_ADIOS2)
    throw std::invalid_argument("shock schemes require USE_TRANSPORT=OFF and USE_ADIOS2=OFF");
#endif
    Options o;
    if (name == "godunov_piecewise")
        o.flux = Flux::godunov;
    else if (name == "ghr_hll")
        o.flux = Flux::ghrHll;
    else if (name == "dot")
        o.flux = Flux::dot;
    else if (name == "entropy_llf" || name == "muscl_llf")
        o.flux = Flux::entropy;
    else
        throw std::invalid_argument("unknown solver.scheme: " + name);
    o.cfl = s["Ccfl"].as<double>(.45);
    if (!(o.cfl > 0 && o.cfl <= .5))
        throw std::invalid_argument("shock schemes need 0 < Ccfl <= 0.5");
    const auto time = s["shockTime"].as<std::string>("ssprk2");
    if (time == "ader3")
        o.ader = true;
    else if (time != "ssprk2")
        throw std::invalid_argument("invalid shockTime");
    const auto space = s["shockSpace"].as<std::string>(name == "entropy_llf" ? "constant"
                                                       : o.ader              ? "weno5"
                                                                             : "characteristic");
    if (space == "constant")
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
    if (s["materialInterface"] &&
        (o.flux != Flux::godunov || s["materialInterface"].as<std::string>() != "lossless_subcritical"))
        throw std::invalid_argument("unsupported materialInterface");
    o.subcriticalInterface = s["materialInterface"].IsDefined();
    if (cfg["Cuff"] || cfg["Pressurization"] || cfg["tuneWindKessel"] || cfg["venousValves"] ||
        s["trackC0D"].as<bool>(false) || !s["junctionRiemann"].as<bool>(true))
        throw std::invalid_argument("shock stepping needs elastic vessels, JRS and static pressure data");
    const auto test = cfg["testCase"].as<std::string>("default");
    if (test != "default" && (test != "test1" || cfg["network"].size() != 1))
        throw std::invalid_argument("use explicit shockRegions for Riemann tests");
    for (const auto &v : cfg["network"]) {
        if (v["viscoelastic"].as<bool>(false) || v["phi_visco"] || v["stenosis"].as<bool>(false) ||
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
    std::vector<U> start, mid, out;
    std::vector<Law> m;
    std::vector<Pair> faces;
    std::vector<double> tracerMid, tracerOut;
    explicit Work(int n) : start(n), mid(n), out(n), m(n), faces(n + 1) {}
};
} // namespace

void initialize(const YAML::Node &cfg, const std::vector<Artery *> &vessels, NetworkStorage &storage,
                const Options &opt) {
    for (std::size_t k = 0; k < vessels.size(); ++k) {
        Artery &v = *vessels[k];
        const auto node = cfg["network"][k];
        using Cell = NetworkStorage::Cell;
        using Face = NetworkStorage::Face;
        const auto regions = node["shockRegions"], init = node["shockInitial"];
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
        for (int i = 0; i < v.M; ++i) {
            require(values[i], material(v, i));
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
void advance(const std::vector<Artery *> &vessels, const Options &opt, double dt,
             const Boundaries &boundaries, Tracer *tracer) {
    if (!(dt > 0 && std::isfinite(dt)))
        throw std::invalid_argument("invalid shock dt");
    std::vector<Work> w;
    w.reserve(vessels.size());
    for (auto *v : vessels) {
        auto &z = w.emplace_back(v->M);
        for (int i = 0; i < v->M; ++i) {
            z.m[i] = material(*v, i);
            z.start[i] = {v->Aold[i], v->Qold[i] * std::exp(.5 * dt * v->Cf / v->Aold[i])};
            require(z.start[i], z.m[i]);
        }
    }
    double tracerExchange = 0;
    if (tracer && (tracer->segments.size() != w.size() || opt.ader || opt.flux != Flux::dot))
        throw std::invalid_argument("invalid tracer integrator");
    for (int stage = 0; stage < 2; ++stage) {
        const double tau = opt.ader ? .5 + (stage ? 1. : -1.) * .288675134594812882 : double(stage);
        for (std::size_t k = 0; k < w.size(); ++k) {
            auto &v = *vessels[k];
            auto &z = w[k];
            const auto &u = stage && !opt.ader ? z.mid : z.start;
            for (int i = 0; i < v.M; ++i) {
                auto trace = [&](int sign) {
                    auto j = reconstruct(u, z.m, i, sign, opt.space);
                    U f = predict(j, z.m[i], opt.ader ? tau * dt / v.dx : 0.);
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
            const auto &u = stage && !opt.ader ? z.mid : z.start;
            auto &f = z.faces;
            U left{v.A0Star, v.Q0Star}, right{v.AMStar, v.QMStar};
            require(left, z.m.front());
            require(right, z.m.back());
            f[0] = constant(left, z.m.front());
            f[v.M] = constant(right, z.m.back());
            for (int i = 1; i < v.M; ++i) {
                U l{v.cellAr_hat[i - 1], v.cellQr_hat[i - 1]}, r{v.cellAl_hat[i], v.cellQl_hat[i]};
                f[i] = opt.subcriticalInterface ? face(l, r, z.m[i - 1], z.m[i])
                                                : numerical(l, r, z.m[i - 1], z.m[i], opt.flux);
            }
            double vmax = 0;
            for (const auto &x : f) {
                if (!(x.speed > 0 && std::isfinite(x.speed) && std::isfinite(x.l.a) && std::isfinite(x.l.q) &&
                      std::isfinite(x.r.q)))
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
                    z.out[i].q *= std::exp(.5 * dt * v.Cf / z.out[i].a);
                    require(z.out[i], z.m[i]);
                }
            }
        }
        if (tracer)
            tracerExchange += tracerStage(*tracer, vessels, w, stage, dt);
    }
    for (std::size_t k = 0; k < w.size(); ++k) {
        publish(*vessels[k], w[k].out);
        if (tracer)
            tracer->segments[k].amount.swap(w[k].tracerOut);
    }
    if (tracer)
        tracer->outward += tracerExchange;
}
} // namespace eon::cardio1d::shockfv
