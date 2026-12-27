#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eon::cardio1d::detail {
using std::size_t;

// Symmetric sparsity, generally nonsymmetric values. Build the minimum-degree
// elimination order, fill and destination slots once. Tree branches disappear
// before the denser anastomoses. The numeric solve uses no map lookups.
class PressureAssembly {
    struct Adjacent { size_t i, ik, ki; };
    struct Pivot { size_t k, begin, end; };
    std::vector<Adjacent> neighbours;
    std::vector<Pivot> pivots;
    std::vector<size_t> fill;
    std::vector<double> a;

public:
    struct Slots { size_t ll, lr, rl, rr; };
    struct Link { size_t left, right; Slots slots; };
    std::vector<double> rhs;  // overwritten by the solution

    void prepare(size_t n, std::vector<Link>& links) {
        neighbours.clear();
        pivots.clear();
        fill.clear();
        std::vector<std::map<size_t,size_t>> graph(n);
        size_t nnz=n;  // first n entries are diagonal
        auto connect=[&](size_t i, size_t j) {
            if (graph[i].emplace(j,nnz).second) {
                graph[j].emplace(i,nnz+1);
                nnz+=2;
            }
        };
        for (auto& edge : links) {
            const auto i=edge.left, j=edge.right;
            if (i==j || i>=n || j>=n) throw std::invalid_argument("invalid pressure link");
            connect(i,j);
            edge.slots={i,graph[i].at(j),graph[j].at(i),j};
        }
        using Entry=std::pair<size_t,size_t>;
        std::set<Entry> degree;
        for (size_t i=0; i<n; ++i) degree.emplace(graph[i].size(),i);
        while (!degree.empty()) {
            const auto [count,k]=*degree.begin();
            degree.erase(degree.begin());
            if (count>2048 || fill.size()+count*count>16000000)
                throw std::length_error("network too dense for sparse elimination");
            const auto begin=neighbours.size();
            for (auto [i,ki] : graph[k]) {
                degree.erase({graph[i].size(),i});
                neighbours.push_back({i,graph[i].at(k),ki});
                graph[i].erase(k);
            }
            for (auto [i,ki] : graph[k]) {
                for (auto [j,kj] : graph[k]) {
                    if (i!=j) connect(i,j);
                    fill.push_back(i==j ? i : graph[i].at(j));
                }
                degree.emplace(graph[i].size(),i);
            }
            pivots.push_back({k,begin,neighbours.size()});
            graph[k].clear();
        }
        a.resize(nnz);
        rhs.resize(n);
    }
    void clear() {
        std::fill(a.begin(),a.end(),0.);
        std::fill(rhs.begin(),rhs.end(),0.);
    }
    void add(const Slots& s, double ll, double lr, double rl, double rr) {
        a[s.ll]+=ll;
        a[s.lr]+=lr;
        a[s.rl]+=rl;
        a[s.rr]+=rr;
    }
    void diagonal(size_t i, double v) { a[i]+=v; }

    void solve() {
        size_t position=0;
        for (const auto [k,begin,end] : pivots) {
            const double pivot=a[k];
            if (!(pivot>0.) || !std::isfinite(pivot)) throw std::runtime_error("invalid pressure pivot");
            for (size_t u=begin; u<end; ++u) {
                const auto& e=neighbours[u];
                const double factor=a[e.ik]/pivot;
                rhs[e.i]-=factor*rhs[k];
                for (size_t v=begin; v<end; ++v)
                    a[fill[position++]]-=factor*a[neighbours[v].ki];
            }
        }
        for (auto it=pivots.rbegin(); it!=pivots.rend(); ++it) {
            const auto [k,begin,end]=*it;
            double b=rhs[k];
            for (size_t u=begin; u<end; ++u)
                b-=a[neighbours[u].ki]*rhs[neighbours[u].i];
            rhs[k]=b/a[k];
            if (!std::isfinite(rhs[k])) throw std::runtime_error("nonfinite pressure increment");
        }
    }
};

} // namespace eon::cardio1d::detail
