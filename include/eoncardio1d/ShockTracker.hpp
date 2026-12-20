#pragma once
#include "ShockNetwork.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>

namespace eon::cardio1d::shockfv {
// One independently seeded front per vessel. All positions are measured
// from the proximal end, including shocks moving toward that end.
class ShockTracker {
    struct Track {
        Artery *v;
        size_t id;
        double x, threshold;
        int width;
        bool active = false;
        double speed = 0., last = 0.;
    };
    std::vector<Track> tracks;
    std::ofstream log, path;
    double interval = 0.;
    void observe(Track &tr, size_t step, double time) {
        const auto &v = *tr.v;
        const int w = tr.width;
        const double dt = time - tr.last;
        double predicted = tr.x + (tr.active ? dt * tr.speed : 0.);
        auto state = [&](int i) { return U{v.Aold[i], v.Qold[i]}; };
        auto law = [&](int i) { return Law{v.A0[i], v.beta[i], v.Pext[i] + v.Pdiastole, v.rho, v.isVein()}; };
        const int center = int(std::clamp(predicted / v.dx, 0., double(v.M)) + .5);
        int front = -1;
        double best = 0.;
        for (int j = std::max(w, center - w / 2); j <= std::min(v.M - w, center + w / 2); j++) {
            const auto l = state(j - 1), r = state(j);
            if (law(j) != law(j - 1))
                continue;
            const double score =
                (l.u() - r.u()) / (law(j).c(r.a) * (1. + std::abs(j - predicted / v.dx) / w));
            if (score > best) {
                best = score;
                front = j;
            }
        }
        bool found = false;
        double x = 0., speed = 0., defect = 0., measured = 0.;
        U left{}, right{};
        if (front >= w) {
            const Law m = law(front);
            // A trailing wave may reach the outer plateau. Compare several
            // nested windows and keep the best momentum jump balance.
            for (int width = w; width >= std::max(5, w / 2); --width) {
                const int lo = front - width, hi = front + width;
                long double area = 0, discharge = 0;
                U l{}, r{};
                bool uniform = true;
                for (int i = lo; i < hi; i++) {
                    uniform &= law(i) == m;
                    area += state(i).a;
                    discharge += state(i).q;
                    if (i < lo + 3)
                        l = l + (1. / 3) * state(i);
                    if (i >= hi - 3)
                        r = r + (1. / 3) * state(i);
                }
                double da = l.a - r.a, dq = l.q - r.q;
                if (uniform && std::abs(da) >= tr.threshold * std::max(l.a, r.a) && l.u() > r.u()) {
                    double s = dq / da;
                    double c = m.c(l.a) + m.c(r.a);
                    double err = std::abs(m.flux(l).q - m.flux(r).q - s * dq) / (.25 * c * c * std::abs(da));
                    double family = da > 0 ? 1. : -1.;
                    // Equal integral of Q-lambda*A suppresses the other family
                    // to first order. Use the compressed side's eigenvalue.
                    U behind = da > 0 ? l : r;
                    double lambda = behind.u() - family * m.c(behind.a);
                    if (std::abs(s - lambda) < .01 * c)
                        continue;
                    double pos =
                        v.dx *
                        (lo + double((discharge - (hi - lo) * r.q - lambda * (area - (hi - lo) * r.a)) /
                                     (dq - lambda * da)));
                    if (std::isfinite(pos + s + err) && err < (found ? defect : .2) &&
                        l.u() + family * m.c(l.a) > s && s > r.u() + family * m.c(r.a) &&
                        pos >= (lo + 3) * v.dx && pos <= (hi - 3) * v.dx &&
                        std::abs(pos - predicted) <= v.dx * (tr.active ? 2. : w * .5)) {
                        x = pos;
                        speed = s;
                        defect = err;
                        left = l;
                        right = r;
                        found = true;
                    }
                }
            }
        }
        if (found) {
            if (tr.active) {
                measured = (x - tr.x) / dt;
                if (interval > 0.) {
                    auto tick = [&](double t) {
                        double z = t / interval;
                        return size_t(std::floor(z + 8 * std::numeric_limits<double>::epsilon() * z));
                    };
                    for (size_t k = tick(tr.last) + 1; k <= tick(time); k++) {
                        double out = std::min(time, k * interval);
                        path << tr.id << ',' << out << ',' << std::lerp(tr.x, x, (out - tr.last) / dt)
                             << '\n';
                    }
                }
            } else if (interval > 0. && step == 0)
                path << tr.id << ",0," << x << '\n';
            tr.x = x;
            tr.speed = speed;
            tr.last = time;
        }
        log << step << ',' << time << ',' << tr.id << ',' << found << ',' << (found ? x : 0.) << ','
            << (found ? speed : 0.) << ',' << (found && tr.active) << ',' << measured << ','
            << (found ? defect : 0.) << ',' << left.a << ',' << left.q << ',' << right.a << ',' << right.q
            << '\n';
        tr.active = found;
    }

  public:
    ShockTracker(const YAML::Node &cfg, const std::vector<Artery *> &vessels,
                 const std::filesystem::path &dir) {
        for (size_t k = 0; k < vessels.size(); k++) {
            auto s = cfg["network"][k]["trackShock"];
            if (!s)
                continue;
            auto v = vessels[k];
            int w = s["halfWidth"].as<int>(12);
            double x = s["x0"].as<double>(), h = s["minJump"].as<double>(.05);
            if (!(w >= 5 && w <= v->M / 2 && x >= w * v->dx && x <= (v->M - w) * v->dx && h > 0 && h < 1))
                throw std::invalid_argument("invalid trackShock window or jump");
            tracks.push_back({v, k, x, h, w});
        }
        if (cfg["solver"]["trackInterval"]) {
            interval = cfg["solver"]["trackInterval"].as<double>();
            if (!(interval > 0. && std::isfinite(interval) && !tracks.empty() &&
                  cfg["solver"]["Period"].as<double>() * cfg["solver"]["cycles"].as<int>(1) / interval <=
                      1.e7))
                throw std::invalid_argument("invalid trackInterval or missing trackShock");
            path.exceptions(std::ios::badbit | std::ios::failbit);
            path.open(dir / "shock_path.csv");
            path << std::setprecision(17) << "vessel,time,x_m\n";
        }
        if (tracks.empty())
            return;
        log.exceptions(std::ios::badbit | std::ios::failbit);
        log.open(dir / "shock_tracks.csv");
        log << std::setprecision(17)
            << "step,time,vessel,active,x_m,s_RH,continuous,s_observed,momentum_error,A_L,Q_L,A_R,Q_R\n";
        sample(0, 0.);
    }
    void sample(size_t step, double time) {
        for (auto &tr : tracks)
            observe(tr, step, time);
    }
    void close() {
        if (log.is_open())
            log.close();
        if (path.is_open())
            path.close();
    }
};
} // namespace eon::cardio1d::shockfv
