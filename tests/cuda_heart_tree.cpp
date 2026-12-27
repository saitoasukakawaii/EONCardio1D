#include "VesselPlan.h"
#include <cuda_runtime_api.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Errors {
    std::string firstFailure;
    double area{}, flow{}, velocity{}, speed{}, pressure{}, shear{};
    double time{}, heart{}, mass{}, head{}, boundary{}, terminal{}, wavePressure{};
    std::uint64_t observations{}, samples{};
    void compare(double& worst, double ref, double actual, double tolerance, const char* label) {
        const double error = std::abs(ref-actual);
        if (!(error<=tolerance) && firstFailure.empty()) {
            std::cerr << label << " CPU=" << std::setprecision(17) << ref << " GPU=" << actual
                      << " error=" << error << " tolerance=" << tolerance << '\n';
            firstFailure = label;
        }
        worst = std::max(worst,error);
    }
    void checkHeart(double ref, double actual) {
        const double scale = std::max(1.,std::abs(ref));
        compare(heart,ref/scale,actual/scale,2.e-9,"scaled heart state");
    }
    // For a travelling wave delta P = (rho*c/A) delta Q. Apply the same
    // pressure budget to Q across vessel sizes, including near zero flow.
    // The 55-vessel acceptance test also enforces an absolute Q bound.
    void checkFlow(Artery& a, int j, double ref, double actual, double& worst) {
        const double z = a.rho*a.c[j]/a.Aold[j];
        require(z>0. && std::isfinite(z),"invalid characteristic impedance");
        wavePressure = std::max(wavePressure,z*std::abs(actual-ref));
        compare(worst,ref,actual,1.e-5/z,"flow in pressure units");
    }
    void checkCell(Artery& a, Artery& b, int j, double dt) {
        ++observations;
        compare(area,a.Aold[j],b.Aold[j],1.e-13,"area");
        checkFlow(a,j,a.Qold[j],b.Qold[j],flow);
        compare(velocity,a.U[j],b.U[j],2.e-9,"velocity");
        compare(speed,a.c[j],b.c[j],2.e-9,"wave speed");
        compare(pressure,a.pressureAt(j,dt),b.pressureAt(j,dt),1.e-5,"pressure");
        compare(shear,a.get_WSS(a.Qold[j],a.Aold[j]),b.get_WSS(b.Qold[j],b.Aold[j]),2.e-8,"WSS");
    }
    void summary(const TimeInfo& t) const {
        std::cout << std::setprecision(12) << "Heart tree: steps=" << t.step << " t=" << t.tstart
                  << " samples=" << samples << " cell observations=" << observations
                  << "\nMax errors: A=" << area << " Q=" << flow << " U=" << velocity << " C=" << speed
                  << " P=" << pressure << " WSS=" << shear << " clock=" << time
                  << " scaled heart=" << heart << " endpoint=" << boundary << " Pc=" << terminal
                  << " Z*dQ=" << wavePressure
                  << "\nFinal junction residuals: mass=" << mass << " m3/s, head=" << head << " m2/s2\n";
    }
};

double totalHead(Artery& v, bool right) {
    const int j = right ? v.M : 0;
    const double a = right ? v.AMStar : v.A0Star;
    const double u = (right ? v.QMStar : v.Q0Star)/a;
    return v.getPressure(a,v.A0Interface[j],v.betaInterface[j],
                         v.Pext[right ? v.M-1 : 0],v.Pdiastole)/v.rho+.5*u*u;
}

void checkFinal(Errors& errors, VesselPlan& cpu, VesselPlan& gpu,
                const std::vector<NetNode>& nodes, double dt, bool sampledAll) {
    for (std::size_t k=0; k<cpu.view().size(); ++k) {
        auto& a = *cpu.view()[k];
        auto& b = *gpu.view()[k];
        for (int j=0; j<a.M; ++j) {
            if (!sampledAll) errors.checkCell(a,b,j,dt);
            errors.compare(errors.boundary,a.cellAl_hat[j],b.cellAl_hat[j],1.e-13,"left trace A");
            errors.checkFlow(a,j,a.cellQl_hat[j],b.cellQl_hat[j],errors.boundary);
            errors.compare(errors.boundary,a.cellAr_hat[j],b.cellAr_hat[j],1.e-13,"right trace A");
            errors.checkFlow(a,j,a.cellQr_hat[j],b.cellQr_hat[j],errors.boundary);
        }
        errors.compare(errors.boundary,a.A0Star,b.A0Star,1.e-13,"inlet A");
        errors.compare(errors.boundary,a.Q0Star,b.Q0Star,1.e-13,"inlet Q");
        errors.compare(errors.boundary,a.AMStar,b.AMStar,1.e-13,"outlet A");
        errors.compare(errors.boundary,a.QMStar,b.QMStar,1.e-13,"outlet Q");
        errors.compare(errors.speed,a.maxCharacteristicSpeed,b.maxCharacteristicSpeed,2.e-9,"CFL speed");
    }
    for (const auto& n : nodes) {
        if (n.boundaryType==NodeBase::WINDKESSEL) {
            const int k = n.fatherArteries.at(0);
            errors.compare(errors.terminal,cpu.data()[k]->Pc,gpu.data()[k]->Pc,1.e-5,"WK3 pressure");
        }
        if (n.nodeType!=NodeBase::BIFURCATIONS) continue;
        auto& p = *gpu.data()[n.fatherArteries.at(0)];
        auto& a = *gpu.data()[n.daughterArteries.at(0)];
        auto& b = *gpu.data()[n.daughterArteries.at(1)];
        errors.compare(errors.mass,p.QMStar,a.Q0Star+b.Q0Star,2.e-15,"junction mass conservation");
        errors.compare(errors.head,totalHead(p,true),totalHead(a,false),2.e-10,"first head");
        errors.compare(errors.head,totalHead(p,true),totalHead(b,false),2.e-10,"second head");
    }
}

// Run the original CPU clock and node solvers one step at a time during
// replay. No text formatting or interpolation enters these comparisons.
void verify(YAML::Node cfg, int cycles, double period, int fixedSteps, int stride,
            int outputCycles, bool allCells) {
    auto solver = cfg["solver"];
    solver["Period"] = period;
    solver["cycles"] = cycles;
    if (fixedSteps) solver["nsteps"] = fixedSteps;
    TimeInfo clock{};
    clock.Period = period;
    clock.cycles = cycles;
    clock.FinalTime = period*cycles;
    clock.CFL = solver["Ccfl"].as<double>(.9);
    clock.tmstps = fixedSteps ? fixedSteps : static_cast<int>(period/1.e-5);
    clock.dt = period/clock.tmstps;
    clock.outputNstep = stride;
    clock.outputCycles = outputCycles;
    auto ref = clock;
    std::vector<NetNode> nodes;
    Options options{};
    options.fixDt = fixedSteps!=0;
    makeTopology(cfg["network"],nodes);
    setInletOutletType(cfg["network"],nodes,options);
    setJunctionsType(cfg,nodes);
    require(options.parameterModel,"missing heart");
    solver["backend"] = "cpu";
    VesselPlan cpu(cfg);
    solver["backend"] = "cuda";
    VesselPlan gpu(cfg);
    initialOutlet(cfg["network"],cpu.data(),nodes,ref);
    initialOutlet(cfg["network"],gpu.data(),nodes,clock);
    if (allCells)
        for (auto* v : gpu.view()) for (int j=0; j<v->M; ++j) v->outputIndex.insert(j);
    Heart a(cfg,period), b(cfg,period);
    Errors errors;
    gpu.beginDeviceWindow(options.fixDt,clock.CFL);
    auto replay = [&](bool sample) {
        cpu.advanceClock(ref,options.fixDt);
        cpu.advanceOneStep(ref.dt,[&] {
            cpu.solveBoundaryNodes(nodes,ref);
            solveHeartModel(cpu.data(),nodes,&a,ref);
        });
        cpu.validateState(ref);
        require(ref.step==clock.step && ref.cycle==clock.cycle,"step or cycle mismatch");
        errors.compare(errors.time,ref.tstart,clock.tstart,1.e-11,"clock");
        errors.compare(errors.time,ref.dt,clock.dt,1.e-11,"dt");
        for (int j=0; j<Heart::numSol; ++j) errors.checkHeart(a.yRK4[j],b.yRK4[j]);
        errors.checkHeart(a.p_lv_current,b.p_lv_current);
        errors.checkHeart(a.p_lv_avg,b.p_lv_avg);
        require(sample==(ref.cycle>=outputCycles && ref.step%stride==0),"wrong sampling step");
        if (!sample) return;
        ++errors.samples;
        for (std::size_t k=0; k<cpu.view().size(); ++k) {
            auto& v = *gpu.view()[k];
            if (allCells) {
                for (int j=0; j<v.M; ++j) errors.checkCell(*cpu.view()[k],v,j,ref.dt);
            } else {
                for (int j : v.outputIndex) errors.checkCell(*cpu.view()[k],v,j,ref.dt);
            }
        }
    };
    require(gpu.runDeviceHeart(nodes,b,clock,options.fixDt,replay),"expected a resident graph");
    require(clock.cycle==cycles && clock.tstart==clock.FinalTime && a.counter==b.counter,
            "incomplete graph");
    require(ref.step==clock.step && (!fixedSteps || clock.step==std::uint64_t(cycles)*fixedSteps),
            "incomplete heart history");
    errors.checkHeart(a.P0,b.P0);
    errors.checkHeart(a.Q0,b.Q0);
    for (int j=0; j<Heart::numSol; ++j) {
        errors.checkHeart(a.dydt[j],b.dydt[j]);
        errors.checkHeart(a.kRK4[j],b.kRK4[j]);
    }
    const bool sampledAll = allCells && clock.step%stride==0;
    checkFinal(errors,cpu,gpu,nodes,clock.dt,sampledAll);
    errors.summary(clock);
    if (!errors.firstFailure.empty()) throw std::runtime_error(errors.firstFailure);
    if (allCells && outputCycles==0) {
        std::uint64_t cells = 0;
        for (const auto* v : cpu.view()) cells += v->M;
        require(errors.samples==clock.step/stride &&
                errors.observations==(errors.samples+!sampledAll)*cells,"incomplete grid history");
    }
    if (cpu.view().size()==55)
        require(errors.flow<=1.e-13 && errors.boundary<=1.e-13,"heart55 absolute flow or trace error");
    gpu.endDeviceWindow();
}

// Failure must not publish a partial batch or corrupt a following upload.
void checkFailures(YAML::Node cfg) {
    cfg["solver"]["backend"] = "cuda";
    TimeInfo clock{};
    clock.Period = .004;
    clock.CFL = .9;
    clock.tmstps = 131;
    clock.dt = clock.Period/clock.tmstps;
    clock.cycles = 2;
    clock.outputNstep = 3;
    clock.outputCycles = 1;
    Options options{};
    options.fixDt = true;
    std::vector<NetNode> nodes;
    makeTopology(cfg["network"],nodes);
    setInletOutletType(cfg["network"],nodes,options);
    setJunctionsType(cfg,nodes);
    VesselPlan plan(cfg);
    initialOutlet(cfg["network"],plan.data(),nodes,clock);
    Heart heart(cfg,clock.Period);
    auto& w = *plan.data()[1];
    int writes = 0;
    auto replay = [&](bool) { ++writes; };
    plan.beginDeviceWindow(true,clock.CFL);
    auto invalid = nodes;
    invalid[1].boundaryType = NodeBase::JUNCTIONRESISTANCE;
    require(!plan.runDeviceHeart(invalid,heart,clock,true,replay),"unsupported junction accepted");
    invalid = nodes;
    invalid[1].daughterArteries[1] = invalid[1].daughterArteries[0];
    bool rejected = false;
    try { plan.runDeviceHeart(invalid,heart,clock,true,replay); }
    catch (const std::invalid_argument& e) {
        rejected = std::string(e.what()).find("Duplicate CUDA heart endpoint")!=std::string::npos;
    }
    require(rejected,"two graph writers for the same endpoint");
    const double pc = w.Pc;
    w.Pc = std::numeric_limits<double>::quiet_NaN();
    rejected = false;
    try { plan.runDeviceHeart(nodes,heart,clock,true,replay); }
    catch (const std::runtime_error& e) {
        rejected = std::string(e.what()).find("WK3 solve failed")!=std::string::npos;
    }
    require(rejected && writes==0 && clock.step==0 && heart.counter==0,"invalid WK3 result published");
    w.Pc = pc;
    plan.beginDeviceWindow(true,clock.CFL);
    // Throw on the first record while the next pinned buffer is in flight.
    rejected = false;
    try {
        plan.runDeviceHeart(nodes,heart,clock,true,[](bool) {
            throw std::runtime_error("output interrupted");
        });
    } catch (const std::runtime_error& e) {
        rejected = std::string(e.what())=="output interrupted";
    }
    require(rejected && clock.step==1,"output error was ignored");
    plan.discardDeviceWindow();
    clock.step = 0;
    clock.tstart = 0.;
    Heart fresh(cfg,clock.Period);
    plan.beginDeviceWindow(true,clock.CFL);
    require(plan.runDeviceHeart(nodes,fresh,clock,true,replay) && writes==262,
            "graph recovery after interrupted output");
    plan.endDeviceWindow();
}

void smallCases() {
    // The first daughter appears before its parent. Include a single-cell
    // vessel, MC reconstruction, different output schedules and empty probes.
    auto cfg = YAML::Load(R"(
blood: {rho: 1055, mu: 0.004}
solver: {Ccfl: 0.8}
network:
  - {label: d1, sn: 2, tn: 3, L: 0.083, M: 37, Rp: 0.011, Rd: 0.010, Pext: 7332.71,
     reconstruction: mc, outletType: wk3, R_TOT: 260000000, Cc: 4.e-9}
  - {label: p, sn: 1, tn: 2, L: 0.05, M: 23, R0: 0.015, Pext: 7332.71, inlet: heart}
  - {label: d2, sn: 2, tn: 4, L: 0.044, M: 1, R0: 0.008, Pext: 7332.71,
     outletType: wk3, R_TOT: 450000000, Cc: 3.e-9}
)");
    verify(YAML::Clone(cfg),3,.002,67,1,1,true);
    verify(YAML::Clone(cfg),2,.009,0,7,0,false);
    auto solo = YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver: {Ccfl: 0.9}
network:
  - {label: aorta, sn: 1, tn: 2, L: 0.08, M: 33, R0: 0.015, Pext: 7332.71, inlet: heart,
     outputIndex: [], outletType: wk3, R_TOT: 150000000, Cc: 9.e-9}
)");
    verify(solo,2,.002,64,1,0,false);

    // The same near-rest, uniform-wall case exercised by the CLI check,
    // sampled in every cell before decimal rounding.
    auto uniform = YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver:
  Period: 0.004
  cycles: 2
  nsteps: 131
  outputCycles: 1
  OUTPUTNSTEP: 3
write_results: [P, A, Q, U, C, WSS]
network:
  - {label: root, sn: 1, tn: 2, L: 0.04, M: 33, R0: 0.015, Pext: 7332.71, inlet: heart}
  - {label: one, sn: 2, tn: 3, L: 0.08, M: 74, R0: 0.011, Pext: 7332.71,
     outletType: wk3, R_TOT: 260000000, Cc: 4.e-9}
  - {label: two, sn: 2, tn: 4, L: 0.05, M: 45, R0: 0.008, Pext: 7332.71,
     outletType: wk3, R_TOT: 450000000, Cc: 3.e-9}
)");
    checkFailures(YAML::Clone(uniform));
    verify(uniform,2,.004,131,3,1,true);
}
} // namespace

int main(int argc, char** argv) try {
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status==cudaErrorNoDevice || status==cudaErrorInsufficientDriver || (status==cudaSuccess && !count))
        return 77;
    require(status==cudaSuccess,cudaGetErrorString(status));
    require(argc>=2 && argc<=4,"usage: cuda-heart-check heart55.yaml [cycles [sampleStride]]");
    smallCases();
    const int cycles = argc>=3 ? std::stoi(argv[2]) : 1;
    const int stride = argc>=4 ? std::stoi(argv[3]) : 51;
    require(cycles>0 && stride>0,"cycles and sampleStride must be positive");
    verify(YAML::LoadFile(argv[1]),cycles,1.,0,stride,0,true);
    std::cout << "CUDA heart tree checks passed\n";
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
