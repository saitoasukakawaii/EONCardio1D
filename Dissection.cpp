#include "eoncardio1d/Dissection.hpp"
#include "eoncardio1d/DissectionFriction.hpp"
#include "DissectionBalance.hpp"
#include "DissectionClock.hpp"
#include "DissectionEnergy.hpp"
#include <optional>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <utility>

namespace eon::cardio1d::dissection {
namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();
constexpr Pair sign{1., -1.};

bool positive(double x) { return x > 0. && std::isfinite(x); }

void require(bool valid, const char* error) {
    if (!valid) throw std::invalid_argument(error);
}

void check(const Material& m) {
    for (int i=0; i<2; ++i)
        require(positive(m.a0[i]) && positive(m.beta[i]) && std::isfinite(m.reference[i]),
                "invalid dissection free-wall parameters");
    require(m.compliance >= 0. && std::isfinite(m.compliance), "invalid flap compliance");
}

void admissible(Pair a) {
    if (!positive(a[0]) || !positive(a[1]))
        throw std::domain_error("dissection requires two positive, finite lumen areas");
}

double freePressure(const Material& m, int i, double b) {
    // Rationalized sqrt(B/A0)-1 near the reference state.
    const double r = (b-m.a0[i])/m.a0[i];
    return m.reference[i] + m.beta[i]*r /
           (m.wall == Wall::linear ? 2. : 1.+std::sqrt(b/m.a0[i]));
}

double freeStiffness(const Material& m, int i, double b) {
    return .5*m.beta[i]/(m.wall == Wall::linear ? m.a0[i] : std::sqrt(m.a0[i]*b));
}

struct Free {
    double area, derivative, potential; // B(p), dB/dp, integral B dp
};

Free freeLaw(Wall wall, double a0, double invBeta, double dp) {
    const double r = dp*invBeta;
    if (wall == Wall::linear) {
        if (!(1.+2.*r > 0.)) throw std::domain_error("collapsed linear free wall");
        return {a0*(1.+2.*r), 2.*a0*invBeta, a0*dp*(1.+r)};
    }
    const double z = 1.+r;
    if (!positive(z)) throw std::domain_error("pressure below square-root wall branch");
    return {a0*z*z, 2.*a0*invBeta*z, a0*z*z*z/(3.*invBeta)};
}

Free freeLaw(const Material& m, int i, double p) {
    return freeLaw(m.wall,m.a0[i],1./m.beta[i],p-m.reference[i]);
}

Matrix stiffness(double t, double f, double c) {
    // Inverse of diag(1/t,1/f) + c*[1,-1;-1,1]. Avoid subtracting c*c.
    const double d = 1.+c*(t+f);
    const double cross = t*(c*f/d);
    Matrix k{{{t/d+cross,cross},{cross,f/d+cross}}};
    if (!positive(d) || !positive(k[0][0]) || !positive(k[1][1]))
        throw std::domain_error("singular dual-lumen compliance");
    return k;
}

Pair potentials(const Material& m, Pair p) {
    const double gap = p[0]-p[1];
    const double half = .25*m.compliance*gap*gap;
    return {freeLaw(m,0,p[0]).potential+half,freeLaw(m,1,p[1]).potential+half};
}

// H = sqrt(A) K sqrt(A) / rho. Require subcritical inflow/outflow pairs.
// B = H - diag(u^2) > 0 gives a symmetric linearization with two incoming
// and two outgoing modes. Independent single-vessel CFL tests are insufficient.
struct Modes {
    Pair a, u, b;
    double cross, speed;
    Matrix compliance;
};

Modes modes(const Material& m, Trace v, double rho) {
    const auto a = state(m,v).a;
    const double t = freeLaw(m,0,v.p[0]).derivative, f = freeLaw(m,1,v.p[1]).derivative;
    const auto k = stiffness(1./t,1./f,m.compliance);
    const Pair u{v.q[0]/a[0], v.q[1]/a[1]};
    const Pair h{a[0]*k[0][0]/rho, a[1]*k[1][1]/rho};
    const double cross = std::sqrt(a[0]*a[1])*k[0][1]/rho;
    const Pair b{h[0]-u[0]*u[0], h[1]-u[1]*u[1]};
    const double peak = .5*(h[0]+h[1]+std::hypot(h[0]-h[1],2.*cross));
    const double bound = std::max(std::abs(u[0]),std::abs(u[1])) + std::sqrt(peak);
    if (!positive(b[0]) || !positive(b[1]) || !positive(bound) ||
        !(b[0]*b[1] - cross*cross > 64.*eps*peak*peak))
        throw std::domain_error("dissection requires two subcritical wave pairs");
    const double c = m.compliance;
    return {a,u,b,cross,bound,{{{t+c,-c},{-c,f+c}}}};
}
} // namespace

double septalCompliance(Pair a0, Pair beta, Pair kappa) {
    double stiffness = 0.;
    for (int i=0; i<2; ++i) {
        require(positive(a0[i]) && positive(beta[i]) && kappa[i] >= 0. &&
                std::isfinite(kappa[i]), "invalid Mynard free-wall weight");
        stiffness += kappa[i]*beta[i]/(2.*a0[i]);
    }
    require(positive(stiffness) && positive(1./stiffness), "flap stiffness must be positive");
    return 1./stiffness;
}

State state(const Material& m, Trace v) {
    check(m);
    const double shift = m.compliance*(v.p[0]-v.p[1]);
    State s{{freeLaw(m,0,v.p[0]).area+shift,freeLaw(m,1,v.p[1]).area-shift},v.q};
    admissible(s.a);
    if (!std::isfinite(v.q[0]) || !std::isfinite(v.q[1]))
        throw std::domain_error("invalid discharge");
    return s;
}

Response response(const Material& m, Pair area) {
    check(m);
    admissible(area);
    // Unknown shift d solves d=C*(p_T(A_T-d)-p_F(A_F+d)).
    // The residual is strictly increasing and the admissible interval is open.
    const double c = m.compliance;
    double lo = -area[1], hi = area[0], d = 0.;
    const auto residual = [&](double x) {
        return x-c*(freePressure(m,0,area[0]-x)-freePressure(m,1,area[1]+x));
    };
    if (c > 0. && !(residual(lo) < 0. && residual(hi) > 0.))
        throw std::domain_error("no positive free-wall areas for this paired state");
    for (int n=0; n<80; ++n) {
        const Pair b{area[0]-d,area[1]+d};
        admissible(b);
        const Pair p{freePressure(m,0,b[0]),freePressure(m,1,b[1])};
        const double t = freeStiffness(m,0,b[0]), f = freeStiffness(m,1,b[1]);
        const double g = d-c*(p[0]-p[1]), tangent = 1.+c*(t+f);
        if (!std::isfinite(g) || !positive(tangent))
            throw std::domain_error("non-finite dual-lumen wall response");
        if (std::abs(g) <= 16.*eps*(area[0]+area[1]+c*(std::abs(p[0])+std::abs(p[1]))))
            return {p,b,d,stiffness(t,f,c)};
        if (g > 0.) hi = d;
        else lo = d;
        const double trial = d-g/tangent;
        d = trial > lo && trial < hi ? trial : .5*(lo+hi);
    }
    throw std::domain_error("paired free-wall inversion did not converge");
}

Pair momentumFlux(const Material& m, Trace v, double rho) {
    require(positive(rho),"invalid blood density");
    const auto a = state(m,v).a;
    const auto phi = potentials(m,v.p);
    return {v.q[0]*v.q[0]/a[0]+phi[0]/rho,v.q[1]*v.q[1]/a[1]+phi[1]/rho};
}

double speedBound(const Material& m, Trace v, double rho) {
    require(positive(rho),"invalid blood density");
    return modes(m,v,rho).speed;
}

MomentumSplit linearize(const Material& m, State v, double rho, const MaterialGradient& grad) {
    require(positive(rho),"invalid blood density");
    const auto wall = response(m,v.a);
    const auto& k = wall.stiffness;
    const double gap = wall.p[0]-wall.p[1];
    const double d = m.compliance*gap;
    // At fixed p, dA = dB + s_i * gap * dC. Implicit differentiation
    // at fixed A gives p_x|A = -K (A_x|p).
    Pair areaMaterial{}, potentialMaterial{};
    for (int i=0; i<2; ++i) {
        const auto f = freeLaw(m,i,wall.p[i]);
        const double pi = wall.p[i]-m.reference[i];
        const double da = grad.a0[i]/m.a0[i], db = grad.beta[i]/m.beta[i];
        areaMaterial[i] = f.area*da - f.derivative*(grad.reference[i]+pi*db)
                        + sign[i]*gap*grad.compliance;
        // Psi = beta*A0*g((p-Pref)/beta), dPsi/dp = B.
        potentialMaterial[i] = f.potential*da+(f.potential-pi*f.area)*db
                             - f.area*grad.reference[i]+.25*gap*gap*grad.compliance;
        require(std::isfinite(areaMaterial[i]) && std::isfinite(potentialMaterial[i]) &&
                std::isfinite(v.q[i]),"invalid dissection gradient");
    }
    Pair px{};
    for (int i=0; i<2; ++i)
        px[i] = -k[i][0]*areaMaterial[0]-k[i][1]*areaMaterial[1];
    MomentumSplit split;
    for (int i=0; i<2; ++i) {
        const double u = v.q[i]/v.a[i];
        split.fluxFlow[i] = 2.*u;
        for (int j=0; j<2; ++j) {
            split.crossArea[i][j] = .5*sign[i]*d*(k[0][j]+k[1][j])/rho;
            split.fluxArea[i][j] = v.a[i]*k[i][j]/rho-split.crossArea[i][j];
        }
        split.fluxArea[i][i] -= u*u;
        split.source[i] = (potentialMaterial[i]-.5*sign[i]*d*(px[0]+px[1]))/rho;
        split.fluxMaterial[i] = split.source[i]+v.a[i]*px[i]/rho;
    }
    return split;
}

Pair PressurePath::force() const {
    return {balanced[0]+nonconservative[0],balanced[1]+nonconservative[1]};
}

PressurePath pressurePath(const Material& l, Pair pl, const Material& r, Pair pr, double rho) {
    require(positive(rho) && l.wall == r.wall,"incompatible dissection path");
    state(l,{pl,{}});
    state(r,{pr,{}});
    const Pair dp{pr[0]-pl[0],pr[1]-pl[1]};
    PressurePath path;
    // Linear path in p, A0, 1/beta, Pref and C. All integrands are polynomials
    // of degree <= 5 for both supported laws, so Gauss-3 is exact.
    constexpr double offset = .38729833462074168852;
    constexpr double node[]{.5-offset,.5,.5+offset};
    constexpr double weight[]{5./18.,4./9.,5./18.};
    for (int j=0; j<3; ++j) {
        const auto mix = [x=node[j]](double a, double b) { return std::lerp(a,b,x); };
        const double c = mix(l.compliance,r.compliance);
        const double shift = c*mix(pl[0]-pl[1],pr[0]-pr[1]);
        for (int i=0; i<2; ++i) {
            const auto f = freeLaw(l.wall,mix(l.a0[i],r.a0[i]),mix(1./l.beta[i],1./r.beta[i]),
                                   mix(pl[i]-l.reference[i],pr[i]-r.reference[i]));
            if (!positive(f.area+sign[i]*shift))
                throw std::domain_error("collapsed lumen on the material path");
            // dPhi_i - partial_m Phi_i dm, with p held fixed in partial_m.
            path.balanced[i] += weight[j]*(f.area*dp[i]+.5*shift*(dp[0]-dp[1]))/rho;
            path.dynamicArea[i] += weight[j]*(f.derivative*dp[i]+sign[i]*c*(dp[0]-dp[1]));
        }
        path.nonconservative[0] += weight[j]*.5*shift*(dp[0]+dp[1])/rho;
    }
    path.nonconservative[1] = -path.nonconservative[0];
    const auto phiL = potentials(l,pl), phiR = potentials(r,pr);
    for (int i=0; i<2; ++i) {
        path.conservative[i] = (phiR[i]-phiL[i])/rho;
        path.geometry[i] = path.conservative[i]-path.balanced[i];
    }
    return path;
}

Grid::Grid(std::vector<double> tl, std::span<const double> fl) : x_(std::move(tl)) {
    require(x_.size() >= 2 && x_.size() == fl.size(),"lumen face counts must match");
    for (std::size_t j=0; j<x_.size(); ++j) {
        if (!std::isfinite(x_[j]) || x_[j] != fl[j] || (j && !positive(x_[j]-x_[j-1])))
            throw std::invalid_argument("unaligned or reversed lumen grid at face "+std::to_string(j));
    }
}

double Tear::flow(double deltaP) const {
    return tearFlow(deltaP,resistance,quadratic);
}

double tearFlow(double deltaP, double resistance, double quadratic) {
    require(positive(resistance) && quadratic >= 0. && std::isfinite(quadratic)
            && std::isfinite(deltaP),"invalid tear resistance or pressure difference");
    // Cancellation-free root of R q + K |q| q = p_T-p_F.
    const double root = std::hypot(resistance,2.*std::sqrt(quadratic)*std::sqrt(std::abs(deltaP)));
    const double q = deltaP/(.5*resistance+.5*root);
    if (!std::isfinite(q) || !positive(root)) throw std::domain_error("tear flow overflow");
    return q;
}

Matrix incomingAdmittance(const Material& m, Trace interior, double rho, bool left) {
    require(positive(rho),"invalid blood density");
    const auto wave = modes(m,interior,rho);
    const double s = left ? 1. : -1.;
    // For incoming speed s*v, det(v^2 I-2 s v U-B)=0. Dividing the
    // symmetric pencil by v gives two strictly increasing eigenvalues.
    // Bisection also works for repeated speeds, without choosing eigenvectors.
    Pair v{};
    for (int j=0; j<2; ++j) {
        double lo = 0., hi = wave.speed;
        for (int k=0; k<54; ++k) {
            const double z = .5*(lo+hi);
            const double a = z*(z-2.*s*wave.u[0])-wave.b[0];
            const double b = z*(z-2.*s*wave.u[1])-wave.b[1];
            if (a+b+sign[j]*std::hypot(a-b,2.*wave.cross) > 0.) hi = z;
            else lo = z;
        }
        v[j] = .5*(lo+hi);
    }
    // R maps scaled dA to s*dQ for the two incoming modes. Cayley-Hamilton
    // eliminates R^2: (tr(R) I - 2 s U) R = B + det(R) I.
    Matrix y{};
    for (int i=0; i<2; ++i) {
        const double den = v[0]+v[1]-2.*s*wave.u[i];
        if (!positive(den)) throw std::domain_error("singular incoming wave subspace");
        const double diagonal = (wave.b[i]+v[0]*v[1])/den;
        const double cross = wave.cross*std::sqrt(wave.a[i]/wave.a[1-i])/den;
        for (int j=0; j<2; ++j)
            y[i][j] = s*(diagonal*wave.compliance[i][j]+cross*wave.compliance[1-i][j]);
    }
    return y;
}

Trace boundaryTrace(const Material& m, Trace interior, double rho,
                    const std::array<Boundary, 2>& end, bool left) {
    const auto y = incomingAdmittance(m,interior,rho,left);
    const double s = left ? 1. : -1.;
    Matrix matrix{};
    Pair rhs{};
    for (int i=0; i<2; ++i) {
        const auto& bc = end[i];
        require(std::isfinite(bc.value),"non-finite dissection boundary");
        if (bc.kind == Kind::flow) {
            matrix[i] = y[i];
            rhs[i] = bc.value-interior.q[i];
        } else {
            const double r = bc.kind == Kind::pressure ? 0. : bc.resistance;
            require(r >= 0. && std::isfinite(r),"invalid dissection terminal resistance");
            matrix[i][i] = 1.;
            for (int j=0; j<2; ++j) matrix[i][j] += s*r*y[i][j];
            rhs[i] = bc.value-interior.p[i]-s*r*interior.q[i];
        }
    }
    const double det = matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0];
    if (!(std::abs(det)>0.) || !std::isfinite(det))
        throw std::domain_error("singular coupled end data");
    const Pair dp{(rhs[0]*matrix[1][1]-rhs[1]*matrix[0][1])/det,
                  (rhs[1]*matrix[0][0]-rhs[0]*matrix[1][0])/det};
    Trace vEnd = interior;
    for (int i=0; i<2; ++i) {
        vEnd.p[i] = end[i].kind == Kind::pressure ? end[i].value : interior.p[i]+dp[i];
        vEnd.q[i] = end[i].kind == Kind::flow ? end[i].value :
                    interior.q[i]+y[i][0]*dp[0]+y[i][1]*dp[1];
    }
    speedBound(m,vEnd,rho);
    return vEnd;
}

namespace {
struct Side {
    Trace v;
    Pair adv;
    double speed;
};
Side side(const Material& m, Trace v, double rho) {
    const auto w = modes(m,v,rho);
    return {v,{v.q[0]*w.u[0],v.q[1]*w.u[1]},w.speed};
}

struct HeadLine {
    Pair center{}, drop{}; // signed pressure loss across half a cell
    Pair restore{};
    Pair end(bool left) const {
        return {center[0]+(left ? drop[0] : -drop[0]),
                center[1]+(left ? drop[1] : -drop[1])};
    }
};

HeadLine headLine(const Segment& seg, std::size_t j, const State& u, Trace v, int lanes,
                  const ZielkeFriction* wall) {
    HeadLine line;
    for (int i=0;i<lanes;++i) {
        const double speed=v.q[i]/u.a[i];
        line.center[i]=v.p[i]+.5*seg.rho*speed*speed;
        const double drag=wall ? wall->steadyDrag(j,i) : seg.dragAt(j,i);
        line.drop[i]=.5*seg.grid.dx(j)*seg.rho*drag*speed/u.a[i];
        // Balance around the steady wall law. The exact time-averaged
        // impulse applied later includes this local term at both stages.
        if (wall) line.restore[i]=drag*speed;
    }
    return line;
}

// Invert H_i = p_i + rho (Q_i/A_i(p))^2 / 2 on the subcritical branch.
// J = I - diag(rho u_i^2/A_i) D. The two diagonal minors and determinant
// keep Newton on the same two-incoming-wave branch as modes(). With one
// active lane the second row is the identity and no flap is present.
Trace fromHead(const Material& m, Pair h, Pair q, Pair guess, double rho, int lanes) {
    struct Trial {
        Pair p{}, r{};
        Matrix jac{{{1.,0.},{0.,1.}}};
        double norm=0., det=1.;
    };
    auto attempt=[&](Pair p, Trial& trial) {
        const double c=lanes==2 ? m.compliance : 0.;
        const double shift=c*(p[0]-p[1]);
        trial=Trial{};
        trial.p=p;
        for (int i=0;i<lanes;++i) {
            const double z=(p[i]-m.reference[i])/m.beta[i];
            if (!(z>(m.wall==Wall::linear ? -.5 : -1.))) return false;
            const auto b=freeLaw(m,i,p[i]);
            const double area=b.area+sign[i]*shift;
            if (!positive(area)) return false;
            const double speed=q[i]/area;
            const double k=rho*speed*speed;
            const double r=(p[i]-h[i])+.5*k;
            if (!std::isfinite(r)) return false;
            trial.r[i]=r;
            trial.norm=std::max(trial.norm,std::abs(r)/std::max({1.,std::abs(h[i]),std::abs(p[i])}));
            trial.jac[i][i]=1.-k/area*(b.derivative+c);
            trial.jac[i][1-i]=k/area*c;
            if (!positive(trial.jac[i][i])) return false;
        }
        const auto& a=trial.jac;
        trial.det=a[0][0]*a[1][1]-a[0][1]*a[1][0];
        return trial.det>64.*eps;
    };
    Trial t;
    if (!attempt(guess,t) && !attempt(h,t))
        throw std::domain_error("dissection: no subcritical total-head starting state");
    for (int k=0;k<32;++k) {
        if (t.norm<=8.*eps) return {t.p,q};
        const auto& a=t.jac;
        const Pair dp{(a[0][1]*t.r[1]-a[1][1]*t.r[0])/t.det,
                      (a[1][0]*t.r[0]-a[0][0]*t.r[1])/t.det};
        bool improved=false;
        for (double scale=1.;scale>=1.e-8;scale*=.5) {
            Trial next;
            if (attempt({t.p[0]+scale*dp[0],t.p[1]+scale*dp[1]},next) && next.norm<t.norm) {
                t=next;
                improved=true;
                break;
            }
        }
        if (!improved) break;
    }
    throw std::domain_error("dissection: total-head continuation failed on the subcritical branch");
}

Trace steadyTrace(const Material& m, const HeadLine& h, const Trace& v, double rho, bool left, int lanes) {
    if (h.drop==Pair{}) return v;
    return fromHead(m,h.end(left),v.q,v.p,rho,lanes);
}

Pair totalHead(const Material& m, Trace v, double rho) {
    const auto a=state(m,v).a;
    for (int i=0;i<2;++i) {
        const double u=v.q[i]/a[i];
        v.p[i]+=.5*rho*u*u;
    }
    return v.p;
}

struct Jump {
    Pair mass, momentum;
    double speed;
};

Jump homogeneousJump(const Material& m, const Side& l, const Side& r, double rho) {
    const auto path=pressurePath(m,l.v.p,m,r.v.p,rho);
    auto flux=path.force();
    for (int i=0;i<2;++i) flux[i]+=r.adv[i]-l.adv[i];
    return {path.dynamicArea,flux,std::max(l.speed,r.speed)};
}

// The two stationary continuations have zero fluctuation (dQ=dH=0).
// Symmetrize the resulting constant-material paths instead of assigning
// the material jump to just one of the two cells.
Jump headJump(const Material& ml, const Side& l, const Material& mr, const Side& r, double rho) {
    if (ml.a0==mr.a0 && ml.reference==mr.reference && ml.beta==mr.beta &&
        ml.compliance==mr.compliance && ml.wall==mr.wall) return homogeneousJump(ml,l,r,rho);
    const auto rl=side(ml,fromHead(ml,totalHead(mr,r.v,rho),r.v.q,l.v.p,rho,2),rho);
    const auto lr=side(mr,fromHead(mr,totalHead(ml,l.v,rho),l.v.q,r.v.p,rho,2),rho);
    auto a=homogeneousJump(ml,l,rl,rho);
    const auto b=homogeneousJump(mr,lr,r,rho);
    for (int i=0;i<2;++i) {
        a.mass[i]=.5*(a.mass[i]+b.mass[i]);
        a.momentum[i]=.5*(a.momentum[i]+b.momentum[i]);
    }
    a.speed=std::max(a.speed,b.speed);
    return a;
}

struct Cell {
    Side left, right;
    double maxSpeed, sink;
};

double slope(double l, double x, double r, double dl, double dx, double dr) {
    const double a = (x-l)/dl, b = (r-x)/dr;
    if (!((a>0. && b>0.) || (a<0. && b<0.))) return 0.;
    // On a nonuniform mesh neither trace may go past a neighboring mean.
    const double centered = (dr*a+dl*b)/(dl+dr);
    return std::copysign(std::min({std::abs(x-l),std::abs(r-x),.5*dx*std::abs(centered)}),a);
}

void validate(const Segment& seg, std::span<const State> u) {
    require(seg.grid.size()==seg.material.size() && seg.grid.size()==u.size(),
            "one state and one material required per paired cell");
    require(positive(seg.rho),"invalid blood density");
    for (double d : seg.drag) require(d >= 0. && std::isfinite(d),"invalid wall friction");
    for (const auto& field : seg.cellDrag) {
        require(field.empty() || field.size()==u.size(),"one drag coefficient per cell required");
        for (double d : field) require(d>=0. && std::isfinite(d),"invalid local wall friction");
    }
    std::set<std::string> ids;
    for (const auto& tear : seg.tears) {
        require(!tear.id.empty() && ids.insert(tear.id).second && tear.cell<u.size(),
                "invalid dissection tear id or paired cell");
        tear.flow(0.);
    }
}
} // namespace

Trace detail::steadyEnd(const Segment& seg, std::size_t j, const State& u, Trace v, bool left, int lanes,
                         const ZielkeFriction* wall) {
    return steadyTrace(seg.material[j],headLine(seg,j,u,v,lanes,wall),v,seg.rho,left,lanes);
}

std::vector<detail::HeadCell> detail::reconstructHead(const Segment& seg, std::span<const State> u,
                                                       std::span<const Trace> mean, int lanes,
                                                       const ZielkeFriction* wall) {
    const auto& grid=seg.grid;
    const auto n=grid.size();
    std::vector<HeadLine> line(n);
    std::vector<HeadCell> result(n);
    for (std::size_t j=0;j<n;++j) line[j]=headLine(seg,j,u[j],mean[j],lanes,wall);
    for (std::size_t j=0;j<n;++j) {
        const auto& m=seg.material[j];
        const auto& h=line[j];
        const auto& v=mean[j];
        auto& cell=result[j];
        cell.restore=h.restore;
        cell.left=cell.steadyL=steadyTrace(m,h,v,seg.rho,true,lanes);
        cell.right=cell.steadyR=steadyTrace(m,h,v,seg.rho,false,lanes);
        if (!seg.secondOrder || n<=2 || (!seg.periodic && (!j || j+1==n))) continue;
        const auto prev=j ? j-1 : n-1, next=j+1<n ? j+1 : 0;
        const double dx=grid.dx(j), dl=.5*(grid.dx(prev)+dx), dr=.5*(dx+grid.dx(next));
        Pair hl=h.end(true), hr=h.end(false), ql=v.q, qr=v.q;
        for (int i=0;i<lanes;++i) {
            // Limit the perturbations around the two local steady traces.
            // The neighboring half-cell head losses disappear at equilibrium.
            const double dh=slope(line[prev].end(false)[i]-hl[i],0.,
                                  line[next].end(true)[i]-hr[i],dl,dx,dr);
            const double dq=slope(mean[prev].q[i],v.q[i],mean[next].q[i],dl,dx,dr);
            hl[i]-=dh;
            hr[i]+=dh;
            ql[i]-=dq;
            qr[i]+=dq;
        }
        try {
            cell.left=fromHead(m,hl,ql,cell.steadyL.p,seg.rho,lanes);
            cell.right=fromHead(m,hr,qr,cell.steadyR.p,seg.rho,lanes);
        } catch (const std::domain_error&) {
            cell.left=cell.steadyL;
            cell.right=cell.steadyR;
        }
    }
    return result;
}

Rates detail::spatialRates(const Segment& seg, std::span<const State> u, const Ends& ends,
                           const std::array<Trace,2>* solved, const ZielkeFriction* wall) {
    require(!solved || !seg.periodic,"periodic pair cannot also have junction traces");
    validate(seg,u);
    const auto& g = seg.grid;
    const auto& m = seg.material;
    const auto n = g.size();
    const double rho = seg.rho;
    Rates out;
    out.rhs.resize(n);
    out.transfer.resize(seg.tears.size());
    out.stepLimit = std::numeric_limits<double>::infinity();
    std::vector<Trace> mean(n);
    std::vector<Cell> cell(n);
    for (std::size_t j=0; j<n; ++j) {
        mean[j] = {response(m[j],u[j].a).p,u[j].q};
        cell[j].maxSpeed = speedBound(m[j],mean[j],rho);
        cell[j].sink = std::max(seg.dragAt(j,0)/u[j].a[0],seg.dragAt(j,1)/u[j].a[1]);
    }

    std::vector<detail::HeadCell> reconstructed;
    if (seg.totalHead) reconstructed=detail::reconstructHead(seg,u,mean,2,wall);
    for (std::size_t j=0; j<n; ++j) {
        auto& w = cell[j];
        const double dx = g.dx(j);
        Trace l = mean[j], r = mean[j];
        if (seg.totalHead) {
            l=reconstructed[j].left;
            r=reconstructed[j].right;
        } else if (seg.secondOrder && n>2 && (seg.periodic || (j && j+1<n))) {
            const auto prev = j ? j-1 : n-1, next = j+1<n ? j+1 : 0;
            const double dl = .5*(g.dx(prev)+dx), dr = .5*(g.dx(next)+dx);
            for (int i=0; i<2; ++i) {
                const double dp = slope(mean[prev].p[i],l.p[i],mean[next].p[i],dl,dx,dr);
                const double dq = slope(mean[prev].q[i],l.q[i],mean[next].q[i],dl,dx,dr);
                l.p[i] -= dp;
                r.p[i] += dp;
                l.q[i] -= dq;
                r.q[i] += dq;
            }
        }
        try {
            w.left = side(m[j],l,rho);
            w.right = side(m[j],r,rho);
        } catch (const std::domain_error&) {
            // Fall back as a pair. Never clip one lumen independently.
            if (seg.totalHead) {
                w.left=side(m[j],reconstructed[j].steadyL,rho);
                w.right=side(m[j],reconstructed[j].steadyR,rho);
            } else w.left = w.right = side(m[j],mean[j],rho);
        }
        w.maxSpeed = std::max({w.maxSpeed,w.left.speed,w.right.speed});
        // Include the in-cell path for MUSCL. Face jumps alone vanish for a
        // smooth linear reconstruction, even when the pressure gradient is large.
        const auto inner=homogeneousJump(m[j],w.left,w.right,rho).momentum;
        if (seg.totalHead) {
            // Integrate the source by the momentum change in the local
            // steady continuation. Do not add the pointwise drag again.
            const auto& v=reconstructed[j];
            Pair source{};
            if (v.steadyL.p!=v.steadyR.p) {
                const auto ref=homogeneousJump(m[j],side(m[j],v.steadyL,rho),side(m[j],v.steadyR,rho),rho);
                source=ref.momentum;
                w.maxSpeed=std::max(w.maxSpeed,ref.speed);
            }
            for (int i=0;i<2;++i) out.rhs[j].q[i]=(source[i]-inner[i])/dx+v.restore[i];
        } else {
            for (int i=0; i<2; ++i)
                out.rhs[j].q[i] = -inner[i]/dx-seg.dragAt(j,i)*u[j].q[i]/u[j].a[i];
        }
    }

    auto interface = [&](std::size_t jl, std::size_t jr) {
        const auto& l = cell[jl].right;
        const auto& r = cell[jr].left;
        Jump change;
        if (seg.totalHead) change=headJump(m[jl],l,m[jr],r,rho);
        else {
            const auto path=pressurePath(m[jl],l.v.p,m[jr],r.v.p,rho);
            change={path.dynamicArea,path.force(),std::max(l.speed,r.speed)};
            for (int i=0;i<2;++i) change.momentum[i]+=r.adv[i]-l.adv[i];
        }
        const double a = change.speed;
        cell[jl].maxSpeed = std::max(cell[jl].maxSpeed,a);
        cell[jr].maxSpeed = std::max(cell[jr].maxSpeed,a);
        Pair mass{};
        for (int i=0; i<2; ++i) {
            // One mass flux at each face, two path-conservative fluctuations
            // for momentum. Material steps at constant p and Q=0 are stationary.
            mass[i] = .5*(l.v.q[i]+r.v.q[i]-a*change.mass[i]);
            const double jump = change.momentum[i];
            const double diss = a*(r.v.q[i]-l.v.q[i]);
            out.rhs[jl].a[i] -= mass[i]/g.dx(jl);
            out.rhs[jr].a[i] += mass[i]/g.dx(jr);
            out.rhs[jl].q[i] -= .5*(jump-diss)/g.dx(jl);
            out.rhs[jr].q[i] -= .5*(jump+diss)/g.dx(jr);
        }
        return mass;
    };
    for (std::size_t j=1; j<n; ++j) interface(j-1,j);
    if (seg.periodic) {
        out.inlet = out.outlet = interface(n-1,0);
    } else {
        for (bool left : {true,false}) {
            const auto j = left ? 0 : n-1;
            const auto& inside = left ? cell[j].left : cell[j].right;
            const Trace trace = solved ? (*solved)[left ? 0 : 1] :
                boundaryTrace(m[j],inside.v,rho,left ? ends.left : ends.right,left);
            const auto face = side(m[j],trace,rho);
            cell[j].maxSpeed = std::max(cell[j].maxSpeed,face.speed);
            const auto force = pressurePath(m[j],inside.v.p,m[j],trace.p,rho).force();
            const double direction = (left ? 1. : -1.)/g.dx(j);
            for (int i=0; i<2; ++i) {
                out.rhs[j].a[i] += direction*trace.q[i];
                out.rhs[j].q[i] += direction*(face.adv[i]-inside.adv[i]+force[i]);
            }
            (left ? out.inlet : out.outlet) = trace.q;
            if (seg.energyAudit && !solved) {
                const Pair head=totalHead(m[j],trace,rho);
                for (int i=0; i<2; ++i)
                    out.boundaryPower+=(left ? 1. : -1.)*head[i]*trace.q[i];
            }
        }
    }

    for (std::size_t k=0; k<seg.tears.size(); ++k) {
        const auto& tear = seg.tears[k];
        const auto j = tear.cell;
        const auto& p = mean[j].p;
        const double flow = out.transfer[k] = tear.flow(p[0]-p[1]);
        const int donor = flow >= 0. ? 0 : 1;
        const double rate = flow/g.dx(j);
        const double axial = rate*u[j].q[donor]/u[j].a[donor];
        out.rhs[j].a[0] -= rate;
        out.rhs[j].a[1] += rate;
        out.rhs[j].q[0] -= axial;
        out.rhs[j].q[1] += axial;
        const auto h = response(m[j],u[j].a).stiffness;
        const double mobility = 1./(tear.resistance+2.*tear.quadratic*std::abs(flow));
        cell[j].sink += (h[0][0]+h[1][1]-2.*h[0][1])*mobility/g.dx(j)
                      + std::abs(rate)/u[j].a[donor];
    }
    for (std::size_t j=0; j<n; ++j) {
        const double maxDt = 1./(cell[j].maxSpeed/g.dx(j)+cell[j].sink);
        if (!positive(maxDt)) throw std::domain_error("invalid coupled step limit");
        out.stepLimit = std::min(out.stepLimit,maxDt);
    }
    return out;
}

Rates evaluate(const Segment& seg, std::span<const State> u, const Ends& ends) {
    return detail::spatialRates(seg,u,ends,nullptr,nullptr);
}

Rates evaluateTraces(const Segment& seg, std::span<const State> u, Trace left, Trace right) {
    const std::array<Trace,2> solved{left,right};
    return detail::spatialRates(seg,u,{},&solved,nullptr);
}

ZielkeFriction::ZielkeFriction(const Segment& seg, std::span<const State> u, double mu, int lanes,
                               std::span<const womersley::WallSpectrum> spectra) :
    lanes_(lanes),mu_(mu),rho_(seg.rho) {
    require((lanes==1 || lanes==2) && positive(mu) && positive(rho_) && positive(mu/rho_),
            "invalid Zielke lanes or viscosity");
    if (!spectra.empty()) {
        require(spectra.size()==u.size()*lanes,"expected one wall kernel per cell and lane");
        spectra_=std::make_shared<const std::vector<womersley::WallSpectrum>>(spectra.begin(),spectra.end());
    }
    history_.resize(u.size()*lanes);
    stepLimit(seg,u,lanes);
    for (std::size_t j=0; j<u.size(); ++j)
        for (int i=0; i<lanes_; ++i) {
            const double velocity=u[j].q[i]/u[j].a[i];
            require(std::isfinite(velocity),"invalid initial Zielke velocity");
            history_[j*lanes_+i].velocity.fill(velocity);
        }
}

double ZielkeFriction::stepLimit(const Segment& seg, std::span<const State> u, int lanes) const {
    require(lanes_==lanes && seg.rho==rho_ && seg.grid.size()==u.size() &&
            seg.material.size()==u.size() && u.size()*lanes_==history_.size(),
            "incompatible Zielke state");
    require(seg.drag[0]==0. && seg.cellDrag[0].empty() &&
            (lanes_==1 || (seg.drag[1]==0. && seg.cellDrag[1].empty())),
            "Zielke friction already includes steady drag");
    double smallest=std::numeric_limits<double>::infinity();
    for (std::size_t j=0; j<u.size(); ++j) {
        for (int i=0; i<lanes_; ++i) {
            if (!positive(u[j].a[i])) throw std::domain_error("nonpositive area in Zielke step");
            smallest=std::min(smallest,u[j].a[i]/wall(j*lanes_+i).steady());
        }
    }
    return smallest/(2.*std::numbers::pi*(mu_/rho_));
}

void ZielkeFriction::apply(const Segment& seg, std::span<const State> old, std::span<State> trial,
                          double dt, ZielkeFriction& next) const {
    require(this!=&next && old.data()!=trial.data() && old.size()==trial.size() && positive(dt)
            && lanes_==next.lanes_ && rho_==next.rho_ && mu_==next.mu_
            && spectra_==next.spectra_ && history_.size()==next.history_.size(),"invalid Zielke trial storage");
    if (dt>stepLimit(seg,old,lanes_)*(1.+1.e-12))
        throw std::domain_error("Zielke damping limit exceeded");
    const double impulse=dt*(2.*std::numbers::pi*(mu_/rho_));
    for (std::size_t j=0; j<old.size(); ++j) {
        for (int i=0; i<lanes_; ++i) {
            const std::size_t index=j*lanes_+i;
            const double a=trial[j].a[i], a0=seg.material[j].a0[i];
            const double ao=old[j].a[i], qo=old[j].q[i];
            const auto& spectrum=wall(index);
            if (!positive(a) || !positive(a0) || spectrum.steady()*impulse>a*(1.+1.e-12))
                throw std::domain_error("invalid area or damping in Zielke trial");
            const womersley::WallStep step(history_[index],qo/ao,a,a-ao,trial[j].q[i]-qo,
                                            .5*impulse/a0,impulse,spectrum);
            trial[j].q[i]-=impulse*step.meanShearVelocity;
            next.history_[index]=step.next;
        }
    }
}

double ZielkeFriction::steadyDrag(std::size_t j, int i) const {
    require(i>=0 && i<lanes_ && j<history_.size()/lanes_,"invalid Zielke section");
    return (2.*std::numbers::pi*(mu_/rho_))*wall(j*lanes_+i).steady();
}

double ZielkeFriction::wallShear(std::size_t j, int i, const State& v) const {
    require(i>=0 && i<lanes_ && j<history_.size()/lanes_ && positive(v.a[i]),
            "invalid Zielke sampling location");
    const auto& h=history_[j*lanes_+i];
    const auto& spectrum=wall(j*lanes_+i);
    return mu_*h.shearVelocity(v.q[i]/v.a[i],spectrum)/
           (spectrum.perimeterRatio()*std::sqrt(v.a[i]/std::numbers::pi));
}

Step advance(const Segment& seg, std::vector<State>& u, double t, double cap, double cfl,
             const BoundarySampler& sampler, ZielkeFriction* friction) {
    require(std::isfinite(t) && positive(cap) && positive(cfl) && cfl <= .5,
            "invalid dissection time or CFL (require 0 < Ccfl <= 0.5)");
    const auto ends = [&](double time) { return sampler ? sampler(time) : Ends{}; };
    const auto first = detail::spatialRates(seg,u,ends(t),nullptr,friction);
    double dt = std::min(cap,cfl*first.stepLimit);
    std::optional<ZielkeFriction> wallTrial;
    if (friction) {
        wallTrial=*friction;
        dt=std::min(dt,cfl*friction->stepLimit(seg,u));
    }
    std::vector<State> trial(u.size());
    for (int retry=0; retry<30 && t+dt>t; ++retry) {
        dt=detail::clockStep(t,dt);
        for (std::size_t j=0; j<u.size(); ++j) {
            for (int i=0; i<2; ++i) {
                trial[j].a[i] = u[j].a[i]+dt*first.rhs[j].a[i];
                trial[j].q[i] = u[j].q[i]+dt*first.rhs[j].q[i];
            }
        }
        try {
            if (friction) friction->apply(seg,u,trial,dt,*wallTrial);
            auto next = detail::spatialRates(seg,trial,ends(t+dt),nullptr,friction);
            if (friction) next.stepLimit=std::min(next.stepLimit,friction->stepLimit(seg,trial));
            if (dt > (1.+16.*eps)*cfl*next.stepLimit) {
                dt = std::min(.99*dt,.99*cfl*next.stepLimit);
                continue;
            }
            Step ledger;
            if (seg.energyAudit) {
                auto& energy=ledger.energy.emplace();
                detail::stageEnergy(energy,seg,u,first,2,.5*dt);
                detail::stageEnergy(energy,seg,trial,next,2,.5*dt);
            }
            for (std::size_t j=0; j<u.size(); ++j) {
                for (int i=0; i<2; ++i) {
                    trial[j].a[i] = u[j].a[i]+.5*dt*(first.rhs[j].a[i]+next.rhs[j].a[i]);
                    trial[j].q[i] = u[j].q[i]+.5*dt*(first.rhs[j].q[i]+next.rhs[j].q[i]);
                }
            }
            if (friction) friction->apply(seg,u,trial,dt,*wallTrial);
            for (std::size_t j=0; j<u.size(); ++j) {
                const auto& m = seg.material[j];
                speedBound(m,{response(m,trial[j].a).p,trial[j].q},seg.rho);
            }
            if (ledger.energy) {
                auto& energy=*ledger.energy;
                detail::storageEnergy(energy,seg,u,trial,2);
                if (friction) friction->addEnergy(energy,seg,u,trial,dt,*wallTrial);
                detail::validateEnergy(energy);
            }
            ledger.dt = dt;
            for (int i=0; i<2; ++i) {
                ledger.inletVolume[i] = .5*dt*(first.inlet[i]+next.inlet[i]);
                ledger.outletVolume[i] = .5*dt*(first.outlet[i]+next.outlet[i]);
            }
            for (std::size_t k=0; k<seg.tears.size(); ++k) {
                // Keep both contributions at a reversal inside one accepted step.
                const double a = .5*dt*first.transfer[k], b = .5*dt*next.transfer[k];
                ledger.transferVolume.push_back(a+b);
                ledger.directionalVolume.push_back({std::max(a,0.)+std::max(b,0.),
                                                     std::max(-a,0.)+std::max(-b,0.)});
            }
            if (friction) *friction=std::move(*wallTrial);
            u.swap(trial);
            return ledger;
        } catch (const std::domain_error&) {
            if (retry == 29) throw;
            dt *= .5;
        }
    }
    throw std::runtime_error("no admissible common time step for both lumens");
}

Pair volume(const Grid& g, std::span<const State> u) {
    require(u.size()==g.size(),"grid and paired state sizes differ");
    std::array<long double,2> sum{};
    for (std::size_t j=0; j<u.size(); ++j)
        for (int i=0; i<2; ++i) sum[i] += g.dx(j)*u[j].a[i];
    return {static_cast<double>(sum[0]),static_cast<double>(sum[1])};
}
} // namespace eon::cardio1d::dissection
