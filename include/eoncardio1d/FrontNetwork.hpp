#pragma once
#include "ShockNetwork.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <set>

namespace eon::cardio1d::shockfv {
// Online, observation-driven front lineage. All coordinates increase from
// sn to tn. A link requires a detected front on each side of the node.
class FrontNetwork {
    struct Tube {
        Artery *v;
        int sn, tn;
        double length;
    };
    struct Front {
        size_t vessel;
        double x, s, err, jump;
        int family;
    };
    struct Track {
        Front f;
        size_t id;
        double t;
        int missed = 0;
    };
    struct Arrival {
        size_t id, vessel;
        int node;
        double t, uncertainty, expire;
        std::set<size_t> sent;
    };
    std::vector<Tube> tubes;
    std::vector<Track> live;
    std::vector<Arrival> arrivals;
    size_t next = 1;
    int width = 10;
    double threshold = .08;
    std::ofstream history, links, segments;

    void peaks(size_t k, std::vector<Front> &result) const {
        const auto &v = *tubes[k].v;
        auto state = [&](int j) { return U{v.Aold[j], v.Qold[j]}; };
        auto wall = [&](int j) {
            return Law{v.A0[j], v.beta[j], v.Pext[j] + v.Pdiastole, v.rho, v.isVein()};
        };
        std::vector<double> jump(v.M + 1);
        for (int j = 1; j < v.M; j++)
            if (wall(j - 1) == wall(j))
                jump[j] = (state(j - 1).u() - state(j).u()) / v.c[j];
        std::vector<int> p;
        for (int j = 2; j <= v.M - 2; j++) {
            if (jump[j] < threshold * .06 || jump[j] < jump[j - 1] || jump[j] <= jump[j + 1])
                continue;
            if (!p.empty() && j - p.back() <= 3) {
                if (jump[j] > jump[p.back()])
                    p.back() = j;
            } else
                p.push_back(j);
        }
        for (size_t i = 0; i < p.size(); i++) {
            int j = p[i], lo = std::max(0, j - width), hi = std::min(v.M, j + width);
            if (i)
                lo = std::max(lo, (p[i - 1] + j) / 2);
            if (i + 1 < p.size())
                hi = std::min(hi, (p[i + 1] + j + 1) / 2);
            Law m = wall(j);
            while (lo < j && wall(lo) != m)
                lo++;
            while (hi > j && wall(hi - 1) != m)
                hi--;
            if (j - lo < 2 || hi - j < 2)
                continue;
            U l = .5 * (state(lo) + state(lo + 1)), r = .5 * (state(hi - 1) + state(hi - 2));
            double da = l.a - r.a, dq = l.q - r.q;
            if (std::abs(da) < threshold * std::max(l.a, r.a) || l.u() <= r.u())
                continue;
            double s = dq / da;
            int family = da > 0 ? 1 : -1;
            if (!(l.u() + family * m.c(l.a) > s && s > r.u() + family * m.c(r.a)))
                continue;
            double c = .5 * (m.c(l.a) + m.c(r.a));
            double error = std::abs(m.flux(l).q - m.flux(r).q - s * dq) / (c * c * std::abs(da));
            if (!(error < .24))
                continue;
            U compressed = da > 0 ? l : r;
            double lambda = compressed.u() - family * m.c(compressed.a);
            if (std::abs(s - lambda) < .01 * c)
                continue;
            long double amount = 0.;
            bool same = true;
            for (int a = lo; a < hi; a++) {
                same &= wall(a) == m;
                U z = state(a) - r;
                amount += z.q - lambda * z.a;
            }
            double pos = lo + double(amount / (dq - lambda * da));
            if (same && std::abs(pos - j) < 2.5 && pos > lo && pos < hi)
                result.push_back({k, pos * v.dx, s, error, std::abs(da), family});
        }
    }
    void edge(const Track &a, const Front &f, double time, size_t child, const char *type, int node = 0) {
        segments << a.id << ',' << child << ',' << a.f.vessel << ',' << a.t << ',' << time << ',' << a.f.x
                 << ',' << f.x << ',' << type << ',' << node << '\n';
    }
    void emit(const Track &a, size_t step) {
        auto &f = a.f;
        history << step << ',' << a.t << ',' << a.id << ',' << f.vessel << ',' << f.x << ',' << f.s << ','
                << f.err << ',' << f.jump << ',' << f.family << '\n';
    }
    size_t born(const Front &f, double time) {
        const auto &v = tubes[f.vessel];
        const size_t id = next++;
        int node = f.s > 0 ? v.sn : v.tn;
        double x = f.s > 0 ? 0. : v.length, dist = std::abs(x - f.x);
        if (dist <= (width + 2) * v.v->dx && std::abs(f.s) > 1.e-12) {
            double back = time - dist / std::abs(f.s);
            Arrival *best = nullptr;
            for (auto &p : arrivals)
                if (p.node == node && p.vessel != f.vessel && !p.sent.count(f.vessel) && p.t <= time &&
                    time <= p.expire && std::abs(back - p.t) <= p.uncertainty + 3 * v.v->dx / std::abs(f.s) &&
                    (!best || std::abs(back - p.t) < std::abs(back - best->t)))
                    best = &p;
            if (best) {
                best->sent.insert(f.vessel);
                const double at = best->t;
                links << "transmit," << at << ',' << best->id << ",0," << id << ',' << node << ',' << f.vessel
                      << ',' << x << ',' << time << '\n';
                Front start = f;
                start.x = x;
                edge({start, id, at}, f, time, id, "node_out", node);
                return id;
            }
        }
        links << "birth," << time << ",0,0," << id << ",0," << f.vessel << ',' << f.x << ',' << time << '\n';
        return id;
    }

  public:
    FrontNetwork(const YAML::Node &cfg, const std::vector<Artery *> &vessels,
                 const std::filesystem::path &dir) {
        auto conf = cfg["solver"]["frontTracking"];
        if (!conf)
            return;
        if (!conf.IsMap())
            throw std::invalid_argument("frontTracking requires a map");
        width = conf["halfWidth"].as<int>(10);
        threshold = conf["minJump"].as<double>(.08);
        if (!(width >= 5 && width <= 128 && threshold > 0 && threshold < 1))
            throw std::invalid_argument("invalid frontTracking window");
        for (size_t i = 0; i < vessels.size(); i++) {
            auto v = vessels[i];
            auto data = cfg["network"][i];
            tubes.push_back({v, data["sn"].as<int>(), data["tn"].as<int>(), v->dx * v->M});
        }
        auto open = [&](auto &file, const char *name, const char *header) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(dir / name);
            file << std::setprecision(17) << header << '\n';
        };
        open(history, "shock_fronts.csv", "step,time,id,vessel,x_m,s_RH,momentum_error,jump_A,family");
        open(links, "shock_lineage.csv", "kind,time,parent,other,child,node,vessel,x_m,observed_at");
        open(segments, "shock_segments.csv", "id,next_id,vessel,t0,t1,x0,x1,kind,node");
        sample(0, 0.);
    }
    void sample(size_t step, double t) {
        if (tubes.empty())
            return;
        std::vector<Front> obs;
        for (size_t i = 0; i < tubes.size(); i++)
            peaks(i, obs);
        std::vector<Track> fresh;
        std::vector<bool> used(live.size());
        std::erase_if(arrivals, [&](const Arrival &a) { return a.expire < t; });
        auto predict = [&](const Track &a) { return a.f.x + a.f.s * (t - a.t); };
        // Associate each old observation with its closest new peak.
        std::vector<std::vector<size_t>> neighbors(obs.size());
        for (size_t j = 0; j < live.size(); j++) {
            auto &a = live[j];
            auto &v = tubes[a.f.vessel];
            double best = 6. * v.v->dx;
            size_t target = obs.size();
            for (size_t k = 0; k < obs.size(); k++) {
                auto &f = obs[k];
                if (f.vessel != a.f.vessel || f.family != a.f.family)
                    continue;
                double d = std::abs(predict(a) - f.x);
                if (d < best) {
                    best = d;
                    target = k;
                }
            }
            if (target < obs.size())
                neighbors[target].push_back(j);
            // Reserve an arriving track for every observed outgoing branch.
            double x = a.f.s > 0 ? v.length : 0., distance = std::abs(x - a.f.x);
            if (target == obs.size() && !a.missed && distance <= (width + 1) * v.v->dx &&
                std::abs(a.f.s) > 1.e-12) {
                int node = a.f.s > 0 ? v.tn : v.sn;
                double dt = v.v->dx / std::abs(a.f.s), at = a.t + distance / std::abs(a.f.s);
                arrivals.push_back({a.id, a.f.vessel, node, at, 4 * dt, at + 4 * width * dt, {}});
                Front end = a.f;
                end.x = x;
                edge(a, end, at, a.id, "node_in", node);
                links << "arrival," << at << ',' << a.id << ",0,0," << node << ',' << end.vessel << ',' << x
                      << ',' << t << '\n';
                used[j] = true;
            }
        }
        for (size_t k = 0; k < obs.size(); k++) {
            const auto &f = obs[k];
            auto &near = neighbors[k];
            std::sort(near.begin(), near.end(), [&](size_t a, size_t b) {
                return std::abs(predict(live[a]) - f.x) < std::abs(predict(live[b]) - f.x);
            });
            size_t id = 0;
            if (near.size() >= 2) {
                auto &a = live[near[0]];
                auto &b = live[near[1]];
                if ((a.f.x - b.f.x) * (a.f.s - b.f.s) < 0. && f.jump > 1.08 * std::max(a.f.jump, b.f.jump)) {
                    id = next++;
                    used[near[0]] = used[near[1]] = true;
                    links << "merge," << t << ',' << a.id << ',' << b.id << ',' << id << ",0," << f.vessel
                          << ',' << f.x << ',' << t << '\n';
                    edge(a, f, t, id, "merge");
                    edge(b, f, t, id, "merge");
                }
            }
            if (!id && !near.empty()) {
                auto &a = live[near.front()];
                if (std::abs(predict(a) - f.x) < (2. + .5 * a.missed) * tubes[f.vessel].v->dx) {
                    id = a.id;
                    used[near.front()] = true;
                    edge(a, f, t, id, a.missed ? "gap" : "observed");
                }
            }
            if (!id)
                id = born(f, t);
            fresh.push_back({f, id, t});
            emit(fresh.back(), step);
        }
        for (size_t i = 0; i < live.size(); i++)
            if (!used[i]) {
                auto &a = live[i];
                if (++a.missed <= 12)
                    fresh.push_back(a);
                else
                    links << "lost," << a.t << ',' << a.id << ",0,0,0," << a.f.vessel << ',' << a.f.x << ','
                          << t << '\n';
            }
        live.swap(fresh);
    }
    void close() {
        if (!tubes.empty()) {
            history.close();
            links.close();
            segments.close();
        }
    }
};
} // namespace eon::cardio1d::shockfv
