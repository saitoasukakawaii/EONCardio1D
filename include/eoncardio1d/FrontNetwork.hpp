#pragma once
#include "ShockNetwork.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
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
        double fitted = 0;
    };
    std::vector<Tube> tubes;
    std::vector<Track> live;
    std::vector<Arrival> arrivals;
    size_t next = 1;
    int width = 10;
    double threshold = .08;
    std::ofstream history, links, segments;
    // Keep the raw detector streams unchanged. Only use isolated RH samples
    // to estimate events after the two numerical shock profiles overlap.
    struct Knot {
        double t = 0, x = 0, s = 0, acceleration = 0;
        double position(double h) const { return x + h * (s + .5 * h * acceleration); }
    };
    struct Curve {
        Knot last;
        std::vector<Knot> clean;
        Knot project(double t, bool accelerated) const {
            std::vector<double> x, s;
            auto median = [](auto &v) {
                auto m = v.begin() + v.size() / 2;
                std::nth_element(v.begin(), m, v.end());
                return *m;
            };
            double acc = 0.;
            if (accelerated && clean.size() >= 7) {
                // Median long-baseline differences reject isolated RH spikes.
                std::vector<double> slope;
                for (size_t i = 0; i < clean.size() / 2; i++)
                    for (size_t j = i + clean.size() / 2; j < clean.size(); j++)
                        slope.push_back((clean[j].s - clean[i].s) / (clean[j].t - clean[i].t));
                acc = median(slope);
                if (std::abs(acc * (t - clean.front().t)) > .3 * std::abs(clean.back().s))
                    acc = 0.;
            }
            for (auto &a : clean) {
                double h = t - a.t;
                x.push_back(a.x + h * (a.s + .5 * acc * h));
                s.push_back(a.s + acc * h);
            }
            return {t, median(x), median(s), acc};
        }
    };
    bool refine = false;
    bool accelerated = false;
    static double crossing(double distance, double speed, double acceleration) {
        double discriminant = speed * speed + 2 * acceleration * distance;
        if (acceleration == 0.)
            return distance / speed;
        if (!(discriminant > 0))
            return std::numeric_limits<double>::quiet_NaN();
        return 2 * distance / (speed + std::copysign(std::sqrt(discriminant), speed));
    }
    std::map<size_t, Curve> curves;
    std::ofstream events, paths;

    void line(size_t id, size_t nextId, size_t vessel, Knot b, const char *kind) {
        auto &a = curves.at(id).last;
        if (b.t < a.t)
            throw std::logic_error("backward fitted front");
        if (b.t > a.t)
            paths << id << ',' << nextId << ',' << vessel << ',' << a.t << ',' << b.t << ',' << a.x << ','
                  << b.x << ',' << kind << '\n';
        a = b;
    }
    void isolated(const Track &a, const std::vector<Front> &obs) {
        auto &f = a.f;
        auto &tube = tubes[f.vessel];
        double w = width * tube.v->dx;
        auto &curve = curves.at(a.id);
        const double upstream = f.s > 0 ? f.x : tube.length - f.x;
        if (a.t < curve.last.t || upstream < 2 * w || std::min(f.x, tube.length - f.x) < w || f.err > .03)
            return;
        for (const auto &b : obs)
            if (b.vessel == f.vessel && b.x != f.x && std::abs(b.x - f.x) < 2 * w)
                return;
        Knot p{a.t, f.x, f.s};
        if (!curve.clean.empty() &&
            (curve.clean.back().s * f.s <= 0 || std::abs(f.s) * (a.t - curve.clean.back().t) > w))
            curve.clean.clear();
        // Match the first isolated outgoing speed at the far end of the
        // unresolved node interval. Keep both endpoints and monotonicity.
        const Knot origin = curve.last;
        if (accelerated && curve.clean.empty() && (origin.x == 0. || origin.x == tube.length) &&
            p.t > origin.t) {
            const double dt = p.t - origin.t, avg = (p.x - origin.x) / dt;
            if (std::abs(p.s - avg) < .3 * std::abs(avg)) {
                for (int k = 1; k < 2 * width; ++k) {
                    double u = double(k) / (2 * width);
                    double x = std::lerp(origin.x, p.x, u) + dt * (p.s - avg) * u * (u - 1.);
                    line(a.id, a.id, f.vessel, {origin.t + dt * u, x}, "node_fit");
                }
            }
        }
        line(a.id, a.id, f.vessel, p, "sample");
        if (curve.clean.size() == (accelerated ? 81u : 31u))
            curve.clean.erase(curve.clean.begin());
        curve.clean.push_back(p);
    }
    double endpoint(const Track &a, double x, double raw) {
        if (!refine)
            return raw;
        auto &c = curves.at(a.id);
        double at = raw;
        const double dx = tubes[a.f.vessel].v->dx;
        if (c.clean.size() >= 7) {
            auto z = c.project(raw, accelerated);
            double dt = crossing(x - z.x, z.s, z.acceleration);
            if (z.s * a.f.s > 0 && raw + dt >= a.t && std::abs(dt * a.f.s) < 3 * dx &&
                (raw - c.last.t) * std::abs(z.s) < 2 * width * dx)
                at += dt;
        }
        at = std::max(at, c.last.t);
        events << "arrival," << a.id << ",0,0," << a.f.vessel << ',' << raw << ',' << at << ',' << x << ','
               << c.clean.size() << '\n';
        line(a.id, a.id, a.f.vessel, {at, x}, "arrival");
        curves.erase(a.id);
        return at;
    }
    void intersection(const Track &a, const Track &b, const Front &f, double t, size_t id) {
        auto &u = curves.at(a.id);
        auto &v = curves.at(b.id);
        const auto &tube = tubes[f.vessel];
        const double w = width * tube.v->dx;
        Knot hit{std::max({t, u.last.t, v.last.t}), f.x};
        auto count = std::min(u.clean.size(), v.clean.size());
        if (count >= 7 && hit.t == t) {
            auto l = u.project(t, accelerated), r = v.project(t, accelerated);
            double ds = l.s - r.s;
            if (std::abs(ds) > .01 * std::max(std::abs(l.s), std::abs(r.s))) {
                double dt = crossing(r.x - l.x, ds, l.acceleration - r.acceleration), x = l.position(dt);
                if (x > 0 && x < tube.length && std::abs(x - f.x) < 2 * w && std::abs(ds * dt) < w &&
                    t + dt > std::max(u.last.t, v.last.t) && (t - u.last.t) * std::abs(l.s) < 6 * w &&
                    (t - v.last.t) * std::abs(r.s) < 6 * w)
                    hit = {t + dt, x};
            }
        }
        events << "merge," << a.id << ',' << b.id << ',' << id << ',' << f.vessel << ',' << t << ',' << hit.t
               << ',' << hit.x << ',' << count << '\n';
        line(a.id, id, f.vessel, hit, "merge");
        line(b.id, id, f.vessel, hit, "merge");
        curves.erase(a.id);
        curves.erase(b.id);
        curves[id].last = hit;
    }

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
            if (accelerated && same && j - lo >= 8 && hi - j >= 8) {
                // Remove slow variation of both plateaux from the integrated
                // characteristic jump. Integrate two straight backgrounds up
                // to their common subcell cut, then evaluate RH at that cut.
                auto w = [&](U a) { return a.q - lambda * a.a; };
                U sl = .25 * ((state(lo + 2) + state(lo + 3)) - (state(lo) + state(lo + 1)));
                U sr = .25 * ((state(hi - 1) + state(hi - 2)) - (state(hi - 3) + state(hi - 4)));
                double cut = pos;
                for (int it = 0; it < 3; it++) {
                    double a = cut - lo, b = hi - cut;
                    double excess =
                        a * w(l - r) + a * (.5 * a - 1) * w(sl) + b * (1 - .5 * b) * w(sr) - double(amount);
                    double tangent = w(l - r) + (a - 1) * w(sl) + (b - 1) * w(sr);
                    if (std::abs(tangent) < .5 * std::abs(w(l - r)))
                        break;
                    cut -= excess / tangent;
                }
                U left = l + (cut - lo - 1) * sl, right = r + (cut - hi + 1) * sr;
                if (std::abs(cut - pos) < .75 && valid(left) && valid(right) &&
                    (left.a - right.a) * da > .7 * da * da) {
                    double speed = (left.q - right.q) / (left.a - right.a);
                    double err = std::abs(m.flux(left).q - m.flux(right).q - speed * (left.q - right.q)) /
                                 (c * c * std::abs(left.a - right.a));
                    if (err < .02 && err <= error + .0005 && std::abs(speed - s) < .05 * c &&
                        left.u() + family * m.c(left.a) > speed &&
                        speed > right.u() + family * m.c(right.a)) {
                        pos = cut;
                        s = speed;
                        error = err;
                    }
                }
            }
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
                if (p.node == node && (accelerated || p.vessel != f.vessel) && !p.sent.count(f.vessel) &&
                    p.t <= time && time <= p.expire &&
                    std::abs(back - p.t) <= p.uncertainty + 3 * v.v->dx / std::abs(f.s) &&
                    (!best || std::abs(back - p.t) < std::abs(back - best->t)))
                    best = &p;
            if (best) {
                best->sent.insert(f.vessel);
                const double at = best->t;
                const char *kind = best->vessel == f.vessel ? "reflect" : "transmit";
                if (refine) {
                    curves[id].last = {best->fitted, x};
                    events << kind << ',' << best->id << ",0," << id << ',' << f.vessel << ',' << at << ','
                           << best->fitted << ',' << x << ",0\n";
                }
                links << kind << ',' << at << ',' << best->id << ",0," << id << ',' << node << ',' << f.vessel
                      << ',' << x << ',' << time << '\n';
                Front start = f;
                start.x = x;
                edge({start, id, at}, f, time, id, "node_out", node);
                return id;
            }
        }
        if (refine)
            curves[id].last = {time, f.x};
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
        refine = conf["refine"].as<bool>(false);
        accelerated = conf["accelerated"].as<bool>(false);
        if (accelerated && !refine)
            throw std::invalid_argument("accelerated requires refine");
        if (refine) {
            open(events, "shock_fitted_events.csv",
                 "kind,parent,other,child,vessel,raw_time,time,x_m,samples");
            open(paths, "shock_fitted_paths.csv", "id,next_id,vessel,t0,t1,x0,x1,kind");
        }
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
                arrivals.back().fitted = endpoint(a, x, at);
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
                    if (refine)
                        intersection(a, b, f, t, id);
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
            // A smeared outgoing profile can be detectable slightly before
            // the centre of its parent reaches the junction. Wait for the
            // causal timestamp, never append a segment backwards in time.
            if (!id && accelerated) {
                auto &v = tubes[f.vessel];
                // During the overlap interval one of the two old peaks may
                // briefly resolve again. Do not count it as a second merger.
                auto duplicate = [&](const Track &a) {
                    auto it = curves.find(a.id);
                    return it != curves.end() && it->second.last.t > t && a.f.vessel == f.vessel &&
                           a.f.family == f.family && std::abs(predict(a) - f.x) < width * v.v->dx;
                };
                if (std::any_of(live.begin(), live.end(), duplicate) ||
                    std::any_of(fresh.begin(), fresh.end(), duplicate))
                    continue;
                double dist = f.s > 0 ? f.x : v.length - f.x;
                if (dist < (width + 2) * v.v->dx &&
                    std::any_of(arrivals.begin(), arrivals.end(), [&](const Arrival &a) {
                        return a.node == (f.s > 0 ? v.sn : v.tn) && t < std::max(a.t, a.fitted) &&
                               std::max(a.t, a.fitted) - t < a.uncertainty && !a.sent.count(f.vessel);
                    }))
                    continue;
            }
            if (!id)
                id = born(f, t);
            fresh.push_back({f, id, t});
            if (refine)
                isolated(fresh.back(), obs);
            emit(fresh.back(), step);
        }
        for (size_t i = 0; i < live.size(); i++)
            if (!used[i]) {
                auto &a = live[i];
                if (++a.missed <= 12)
                    fresh.push_back(a);
                else {
                    curves.erase(a.id);
                    links << "lost," << a.t << ',' << a.id << ",0,0,0," << a.f.vessel << ',' << a.f.x << ','
                          << t << '\n';
                }
            }
        live.swap(fresh);
    }
    void close() {
        if (refine) {
            for (auto &a : live)
                if (a.t > curves.at(a.id).last.t)
                    line(a.id, a.id, a.f.vessel, {a.t, a.f.x}, "last");
            events.close();
            paths.close();
        }
        if (!tubes.empty()) {
            history.close();
            links.close();
            segments.close();
        }
    }
};
} // namespace eon::cardio1d::shockfv
