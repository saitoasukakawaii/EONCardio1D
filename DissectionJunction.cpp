#include "eoncardio1d/DissectionNetwork.hpp"
#include "eoncardio1d/SparseEndpointLU.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace eon::cardio1d::dissection {
namespace {
constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
constexpr double flowTolerance = 2.e-17;     // m^3/s
constexpr double pressureTolerance = 2.e-9; // Pa
// Scale each opening discharge to pressure units in the mixed Newton system.
constexpr double flowScale = flowTolerance/pressureTolerance;
bool positive(double x) { return x>0. && std::isfinite(x); }

struct ScalarWall {
    double a, b, c;
};

ScalarWall wall(const Material& m, int i, double p, double rho) {
    const double z = (p-m.reference[i])/m.beta[i];
    const bool linear = m.wall==Wall::linear;
    const double a = m.a0[i]*(linear ? 1.+2.*z : (1.+z)*(1.+z));
    const double b = 2.*m.a0[i]/m.beta[i]*(linear ? 1. : 1.+z);
    if (!positive(a) || !positive(b) || !positive(m.beta[i]) || !positive(m.a0[i]))
        throw std::domain_error("junction: invalid free-wall state");
    const double c = std::sqrt(a/(rho*b));
    return {a,b,c};
}

struct Local {
    Pair area{};
    Matrix compliance{}, y{};
};

// dQ/dp on the incoming subspace, oriented in the vessel's own coordinates.
Local properties(const Face& f, Trace v, double rho) {
    Local local;
    const double c = f.paired ? f.material.compliance : 0.;
    for (int i=0; i<f.size(); ++i) {
        auto b = wall(f.material,i,v.p[i],rho);
        local.area[i] = b.a;
        local.compliance[i][i] = b.b+c;
        if (c==0.) {
            const double u = v.q[i]/b.a;
            if (!(std::abs(u)<b.c)) throw std::domain_error("junction: non-subcritical artery");
            local.y[i][i] = (u+f.sign()*b.c)*b.b;
        }
    }
    if (c!=0.) {
        local.area = state(f.material,v).a;
        local.compliance[0][1] = local.compliance[1][0] = -c;
        local.y = incomingAdmittance(f.material,v,rho,f.left);
    }
    return local;
}

Pair product(const Matrix& y, Pair x) {
    return {y[0][0]*x[0]+y[0][1]*x[1], y[1][0]*x[0]+y[1][1]*x[1]};
}
Pair add(Pair a, Pair b, double h) { return {a[0]+h*b[0],a[1]+h*b[1]}; }

Matrix invert(Matrix m, int n) {
    if (n==1) m[1][1]=1.;
    const double d = m[0][0]*m[1][1]-m[0][1]*m[1][0];
    const double scale = std::hypot(m[0][0],m[0][1])*std::hypot(m[1][0],m[1][1]);
    if (!positive(scale) || !(std::abs(d)>64.*std::numeric_limits<double>::epsilon()*scale))
        throw std::domain_error("junction: singular end block");
    return {{{m[1][1]/d,-m[0][1]/d},{-m[1][0]/d,m[0][0]/d}}};
}

// For small loads (including a prescribed head) solve in pressure units.
// For large loads use the flow residual to avoid amplifying roundoff in H.
bool pressureRow(const Boundary& bc) {
    return bc.kind!=Kind::flow && bc.resistance<=pressureTolerance/flowTolerance;
}

// Each hydraulic node has its own head and mass equation. An incident
// coupled face contributes a 2x2 block connecting two DIFFERENT node rows.
struct Topology {
    std::vector<std::array<std::size_t,2>> id;
    std::vector<NodeCheck> nodes;
    std::vector<Pair> quadratic;
    struct Opening {
        std::size_t t, f;
        double r,k;
        // q = q0 + gain*y. Use the INCREMENT as the unknown for an
        // inertial opening, so 2L/dt never multiplies a rounded q1-q0.
        double q0=0., gain=flowScale, inertia=0., drive=0.;
        bool fixed=false;
        double residual(double drop, double q, double y) const {
            if (fixed) return y;
            return (r+k*std::abs(q))*q-drop+inertia*y-drive;
        }
    };
    std::vector<Opening> links;
    std::map<std::size_t,Boundary> external;
    Topology(std::span<const Face> faces, double rho, std::span<const NodeTear> tears,
             std::span<const NodeBoundary> boundaries, OpeningStep step) :
        id(faces.size(),{none,none}),quadratic(faces.size()) {
        struct Group { std::size_t count=0, index=none; int lane=-1; bool open=false; };
        std::map<int,Group> group;
        std::set<std::pair<int,int>> sections;
        if (faces.empty() || !positive(rho)) throw std::invalid_argument("junction: missing faces or invalid density");
        for (const auto& f : faces) {
            if (!tears.empty() && f.paired) sections.emplace(f.ports[0].node,f.ports[1].node);
            for (int i=0; i<f.size(); ++i) {
                const auto& port = f.ports[i];
                if (port.node<=0 || port.resistance<0. || port.loss<0. ||
                    !std::isfinite(port.resistance) || !std::isfinite(port.loss))
                    throw std::invalid_argument("junction: invalid node or passive loss");
                auto& g = group[port.node];
                if (f.paired) {
                    if (g.lane!=-1 && g.lane!=i)
                        throw std::invalid_argument("junction: true and false lumens share hydraulic node "+
                                                    std::to_string(port.node));
                    g.lane=i;
                }
                ++g.count;
            }
        }
        if (!std::isfinite(step.dt) || step.dt<0. ||
            (!step.initial.empty() && step.initial.size()!=tears.size()))
            throw std::invalid_argument("junction: invalid opening step");
        std::set<std::string> ids;
        for (const auto& tear : tears) {
            if (tear.id.empty() || !ids.insert(tear.id).second ||
                !sections.contains({tear.trueNode,tear.falseNode}))
                throw std::invalid_argument("junction: nodal tear requires a unique id and a paired end");
            tearFlow(0.,tear.resistance,tear.quadratic);
            if (!(tear.inertance>=0. && std::isfinite(tear.inertance)) ||
                (tear.inertance>0. && step.initial.empty()))
                throw std::invalid_argument("junction: invalid inertance or missing opening state");
            group.at(tear.trueNode).open=group.at(tear.falseNode).open=true;
        }
        for (const auto& [node,bc] : boundaries) {
            if (!group.contains(node))
                throw std::invalid_argument("junction: boundary on unknown node "+std::to_string(node));
            if (!std::isfinite(bc.value) ||
                !(bc.kind==Kind::resistance ? positive(bc.resistance) :
                  (bc.kind==Kind::pressure || bc.kind==Kind::flow) && bc.resistance==0.))
                throw std::invalid_argument("junction: invalid node boundary");
            group.at(node).open=true;
        }
        for (auto& [node,g] : group) if (g.count>1 || g.open) {
            g.index = nodes.size();
            nodes.push_back({node,g.count,0.,0.,0.,0.,0.});
        }
        for (const auto& [node,bc] : boundaries)
            if (!external.emplace(group.at(node).index,bc).second)
                throw std::invalid_argument("junction: duplicate boundary on node "+std::to_string(node));
        for (const auto& tear : tears) {
            Opening link{group.at(tear.trueNode).index,group.at(tear.falseNode).index,
                         tear.resistance,tear.quadratic};
            if (tear.inertance>0.) {
                const auto& start=step.initial[links.size()];
                link.q0=start.flow;
                link.fixed=step.dt==0.;
                link.gain=0.;
                if (!link.fixed) {
                    // Trapezoidal rule: 2 L (q1-q0)/dt + F(q1)-H1 = H0-F(q0).
                    // Limit both Jacobian entries even for a very small dt.
                    const double admittance=.5*step.dt/tear.inertance;
                    link.gain=std::min(flowScale,admittance);
                    link.inertia=admittance<=flowScale ? 1. : flowScale/admittance;
                    link.drive=start.deltaHead-tear.loss(link.q0);
                }
                if (!std::isfinite(link.q0) || !std::isfinite(link.drive))
                    throw std::invalid_argument("junction: invalid inertial opening state");
            }
            links.push_back(link);
        }
        for (std::size_t k=0; k<faces.size(); ++k) {
            const auto& f = faces[k];
            const auto initial = properties(f,f.interior,rho);
            for (int i=0; i<f.size(); ++i) {
                const auto& port = f.ports[i];
                const auto& g = group.at(port.node);
                if (port.terminal.has_value()!=(g.index==none))
                    throw std::invalid_argument("junction: terminal data required only at an isolated vessel end, node "+
                                                std::to_string(port.node));
                if (port.terminal) {
                    if (port.loss || port.resistance || !std::isfinite(port.terminal->value) ||
                        port.terminal->resistance<0. || !std::isfinite(port.terminal->resistance) ||
                        (port.terminal->kind!=Kind::resistance && port.terminal->resistance!=0.))
                        throw std::invalid_argument("junction: invalid terminal data or duplicate loss");
                    continue;
                }
                id[k][i]=g.index;
                const double w=f.sign()*f.interior.q[i], a=initial.area[i];
                quadratic[k][i]=.5*rho*port.loss/(a*a);
                nodes[g.index].head += (f.interior.p[i]+.5*rho*(w/a)*(w/a)
                    +(port.resistance+quadratic[k][i]*std::abs(w))*w)/g.count;
            }
        }
    }
};

struct Block {
    Pair residual{};
    Matrix inv{}, flowDerivative{};
};
struct Trial {
    std::vector<Trace> traces;
    std::vector<Block> blocks;
    std::vector<NodeCheck> checks;
    std::vector<NodeTransfer> openings;
    double norm=0.;
};

Trial assemble(const Topology& top, std::span<const Face> faces, double rho,
               const std::vector<Pair>& p, const std::vector<double>& unknowns) {
    Trial trial;
    trial.checks=top.nodes;
    trial.blocks.resize(faces.size());
    trial.traces.resize(faces.size());
    for (std::size_t k=0; k<top.nodes.size(); ++k) trial.checks[k].head=unknowns[k];
    auto error = [&](double value, double tolerance) {
        if (!std::isfinite(value)) throw std::domain_error("junction: non-finite residual");
        trial.norm=std::max(trial.norm,std::abs(value)/tolerance);
    };
    for (std::size_t k=0; k<faces.size(); ++k) {
        const auto& f=faces[k];
        auto& block=trial.blocks[k];
        const auto v=characteristic(f,p[k],rho);
        auto& trace=trial.traces[k];
        trace=v;
        const auto local=properties(f,v,rho);
        Matrix jac{};
        // The end tangent is an exact derivative for a scalar wave curve,
        // a quasi-Newton tangent for a finite coupled path. The line search
        // always re-integrates the actual nonlinear compatibility equations.
        for (int i=0; i<f.size(); ++i) {
            const auto& port=f.ports[i];
            const double a=local.area[i], u=v.q[i]/a, w=f.sign()*v.q[i];
            const auto index=top.id[k][i];
            const double loss=top.quadratic[k][i];
            double& r=block.residual[i];
            for (int j=0; j<f.size(); ++j)
                block.flowDerivative[i][j]=f.sign()*local.y[i][j];
            if (index==none) {
                const auto& bc=*port.terminal;
                // At large R, multiplying the characteristic flow by R
                // amplifies the rounding of p beyond the pressure tolerance.
                // Use the equivalent flow equation and its tangent instead.
                if (bc.kind==Kind::flow || bc.resistance>pressureTolerance/flowTolerance) {
                    const bool fixed=bc.kind==Kind::flow;
                    const double q=fixed ? bc.value : f.sign()*(bc.value-v.p[i])/bc.resistance;
                    r=v.q[i]-q;
                    jac[i]=local.y[i];
                    if (!fixed) {
                        jac[i][i]+=f.sign()/bc.resistance;
                        error(v.p[i]+bc.resistance*f.sign()*q-bc.value,pressureTolerance);
                    }
                    error(r,flowTolerance);
                    // Keep the prescribed or load-derived flux in the FV ledger.
                    trace.q[i]=q;
                } else {
                    r=v.p[i]+bc.resistance*w-bc.value;
                    for (int j=0; j<f.size(); ++j)
                        jac[i][j]=(i==j ? 1. : 0.)+bc.resistance*block.flowDerivative[i][j];
                    error(r,pressureTolerance);
                }
            } else {
                auto& node=trial.checks[index];
                const double kinetic=v.p[i]+.5*rho*u*u;
                const double drop=(port.resistance+loss*std::abs(w))*w;
                r=kinetic+drop-node.head;
                node.imbalance+=w;
                node.headError=std::max(node.headError,std::abs(r));
                node.power+=w*kinetic;
                node.dissipation+=w*drop;
                error(r,pressureTolerance);
                for (int j=0; j<f.size(); ++j) {
                    const double du=(local.y[i][j]-u*local.compliance[i][j])/a;
                    jac[i][j]=(i==j ? 1. : 0.)+rho*u*du+
                              (port.resistance+2.*loss*std::abs(w))*block.flowDerivative[i][j];
                }
            }
        }
        block.inv=invert(jac,f.size());
    }
    for (std::size_t j=0; j<top.links.size(); ++j) {
        const auto& link=top.links[j];
        auto& t=trial.checks[link.t];
        auto& f=trial.checks[link.f];
        const double drop=t.head-f.head;
        const double y=unknowns[top.nodes.size()+j];
        const double q=link.q0+link.gain*y;
        const double residual=link.residual(drop,q,y);
        error(residual,pressureTolerance);
        t.headError=std::max(t.headError,std::abs(residual));
        f.headError=std::max(f.headError,std::abs(residual));
        trial.openings.push_back({drop,q});
        t.transfer+=q;
        f.transfer-=q;
    }
    for (const auto& [index,bc] : top.external) {
        auto& node=trial.checks[index];
        if (bc.kind==Kind::flow) node.injection=bc.value;
        else {
            const double r=bc.resistance;
            node.injection=pressureRow(bc) ? node.imbalance+node.transfer : (bc.value-node.head)/r;
            const double residual=node.head+r*node.injection-bc.value;
            node.headError=std::max(node.headError,std::abs(residual));
            error(residual,pressureTolerance);
        }
    }
    for (auto& node : trial.checks) {
        node.imbalance+=node.transfer;
        node.imbalance-=node.injection;
        error(node.imbalance,flowTolerance);
    }
    return trial;
}

// Eliminate each one- or two-lumen face pressure from the Newton step.
// A branch of arbitrary degree contributes to the same sparse nodal row.
std::vector<double> junctionUpdate(const Topology& top, std::span<const Face> faces,
                                   const Trial& trial, std::span<const double> x) {
    if (trial.checks.empty()) return {};
    const auto n=trial.checks.size()+top.links.size();
    std::vector<std::map<std::size_t,double>> rows(n);
    std::vector<double> rhs(n);
    for (std::size_t j=0; j<trial.checks.size(); ++j) rhs[j]=-trial.checks[j].imbalance;
    for (std::size_t k=0; k<faces.size(); ++k) {
        const auto& b=trial.blocks[k];
        for (int i=0; i<faces[k].size(); ++i) {
            const auto row=top.id[k][i];
            if (row==none) continue;
            for (int j=0; j<faces[k].size(); ++j) {
                const double g=b.flowDerivative[i][0]*b.inv[0][j]+b.flowDerivative[i][1]*b.inv[1][j];
                rhs[row]+=g*b.residual[j];
                const auto col=top.id[k][j];
                if (col!=none) rows[row][col]+=g;
            }
        }
    }
    // Keep Q as an unknown. For broad openings near reversal, subtracting
    // two rounded heads and inverting the loss law can destroy mass balance.
    // The two node rows use the same Q and a third row enforces the drop.
    for (std::size_t j=0; j<top.links.size(); ++j) {
        const auto& link=top.links[j];
        const auto index=trial.checks.size()+j;
        if (link.fixed) {
            rows[index][index]=1.;
            continue;
        }
        const auto [drop,q]=trial.openings[j];
        rows[link.t][index]=link.gain;
        rows[link.f][index]=-link.gain;
        rows[index][link.t]=-1.;
        rows[index][link.f]=1.;
        rows[index][index]=(link.r+2.*link.k*std::abs(q))*link.gain+link.inertia;
        rhs[index]=-link.residual(drop,q,x[index]);
    }
    // Eliminate the external branch only after adding every vessel and
    // opening derivative. For H+R*(sum w+transfer)=value the entire row,
    // including the off-diagonal response of the other lumen, is scaled.
    for (const auto& [index,bc] : top.external) {
        if (bc.kind==Kind::flow) continue;
        if (pressureRow(bc)) {
            const auto& node=trial.checks[index];
            for (auto& entry : rows[index]) entry.second*=bc.resistance;
            rhs[index]=rhs[index]*bc.resistance-(node.head+bc.resistance*node.injection-bc.value);
            rows[index][index]+=1.;
        } else rows[index][index]+=1./bc.resistance;
    }
    std::vector<SchurEntry> entries;
    for (std::size_t i=0; i<n; ++i)
        for (const auto& [j,v] : rows[i]) if (v!=0.) entries.push_back({i,j,v});
    return SparseEndpointLU(n,std::move(entries)).solve(rhs);
}
} // namespace

Trace characteristic(const Face& f, Pair pressure, double rho) {
    if (!positive(rho)) throw std::invalid_argument("junction: invalid density");
    const auto& start=f.interior;
    const auto& m=f.material;
    const double s=f.sign();
    Trace end{pressure,start.q};
    if (!f.paired || m.compliance==0.) {
        for (int i=0; i<f.size(); ++i) {
            const auto l=wall(m,i,start.p[i],rho), r=wall(m,i,pressure[i],rho);
            const double u=start.q[i]/l.a;
            if (!(std::abs(u)<l.c)) throw std::domain_error("junction: invalid interior characteristic");
            // Rationalized difference of 4c (sqrt law) or 2c (linear law).
            // Subtracting the speeds loses accuracy near a resting junction.
            const double du=2.*s*(pressure[i]-start.p[i])/(rho*(r.c+l.c));
            const double v=u+du;
            if (!(std::abs(v)<r.c)) throw std::domain_error("junction: invalid scalar characteristic");
            end.q[i]=start.q[i]+(r.a-l.a)*u+r.a*du;
        }
        return end;
    }
    const Pair dp{pressure[0]-start.p[0],pressure[1]-start.p[1]};
    if (dp[0]==0. && dp[1]==0.) {
        speedBound(m,end,rho);
        return end;
    }
    // No two independent scalar invariants exist for the mobile flap.
    // Integrate the incoming two-dimensional wave space, updating both
    // discharges, both areas and both wave families at every RK stage.
    const auto a=state(m,start).a;
    const auto b=state(m,end).a;
    double scale=0.;
    for (int i=0; i<2; ++i) {
        scale=std::max(scale,std::abs(dp[i])/m.beta[i]);
        scale=std::max(scale,std::abs(std::log(b[i]/a[i])));
    }
    if (!std::isfinite(scale) || scale>8.) throw std::domain_error("junction: unresolved characteristic path");
    const int count=std::max(1,static_cast<int>(std::ceil(scale/.01)));
    const double h=1./count;
    auto increment = [&](double t, Pair q) {
        return product(incomingAdmittance(m,{add(start.p,dp,t),q},rho,f.left),dp);
    };
    for (int j=0; j<count; ++j) {
        const double x=j*h;
        const auto k1=increment(x,end.q);
        const auto k2=increment(x+.5*h,add(end.q,k1,.5*h));
        const auto k3=increment(x+.5*h,add(end.q,k2,.5*h));
        const auto k4=increment(x+h,add(end.q,k3,h));
        for (int i=0; i<2; ++i)
            end.q[i]+=h*(k1[i]+2.*k2[i]+2.*k3[i]+k4[i])/6.;
    }
    speedBound(m,end,rho);
    return end;
}

double NodeTear::loss(double q) const {
    return (resistance+quadratic*std::abs(q))*q;
}

JunctionSolution solveJunctions(std::span<const Face> faces, double rho, std::span<const NodeTear> tears,
                                std::span<const NodeBoundary> boundaries, OpeningStep step) {
    const Topology top(faces,rho,tears,boundaries,step);
    std::vector<Pair> p(faces.size()),dp(faces.size());
    for (std::size_t i=0; i<faces.size(); ++i) p[i]=faces[i].interior.p;
    std::vector<double> x;
    x.reserve(top.nodes.size()+top.links.size());
    for (const auto& node : top.nodes) x.push_back(node.head);
    for (std::size_t j=0; j<top.links.size(); ++j) {
        const auto& link=top.links[j];
        x.push_back(tears[j].inertance>0. ? 0. : tearFlow(x[link.t]-x[link.f],link.r,link.k)/flowScale);
    }
    Trial current=assemble(top,faces,rho,p,x);
    for (int it=0; it<=28; ++it) {
        if (current.norm<=1.) {
            // Even a correction below the flow tolerance must not cross a
            // characteristic speed. Check the actual terminal fluxes.
            for (std::size_t k=0; k<faces.size(); ++k) {
                const auto& f=faces[k];
                if (!f.ports[0].terminal && !(f.paired && f.ports[1].terminal)) continue;
                if (f.paired) speedBound(f.material,current.traces[k],rho);
                else properties(f,current.traces[k],rho);
            }
            return {std::move(current.traces),std::move(current.checks),it,std::move(current.openings)};
        }
        if (it==28) break;
        const auto dx=junctionUpdate(top,faces,current,x);
        for (std::size_t k=0; k<faces.size(); ++k) {
            const auto& block=current.blocks[k];
            Pair b{};
            for (int i=0; i<faces[k].size(); ++i) {
                const auto node=top.id[k][i];
                b[i]=(node==none ? 0. : dx[node])-block.residual[i];
            }
            dp[k]=product(block.inv,b);
        }
        bool accepted=false;
        auto nextP=p;
        auto nextX=x;
        for (double alpha=1.; alpha>=1.e-7; alpha*=.5) {
            for (std::size_t k=0; k<p.size(); ++k) nextP[k]=add(p[k],dp[k],alpha);
            for (std::size_t k=0; k<x.size(); ++k) nextX[k]=x[k]+alpha*dx[k];
            try {
                Trial next=assemble(top,faces,rho,nextP,nextX);
                if (next.norm<current.norm) {
                    current=std::move(next);
                    p.swap(nextP);
                    x.swap(nextX);
                    accepted=true;
                    break;
                }
            } catch (const std::domain_error&) {
                // Try a shorter correction without changing any accepted state.
            }
        }
        if (!accepted) throw std::domain_error("junction: characteristic line search failed, scaled residual "+
                                               std::to_string(current.norm));
    }
    throw std::domain_error("junction: coupled pressure iteration limit");
}
} // namespace eon::cardio1d::dissection
