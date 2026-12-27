#include "VesselPlan.h"
#include "eoncardio1d/CoupledNetwork.hpp"
#include <cuda_runtime_api.h>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace eon::cardio1d;
namespace {
void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void close(double ref, double got, double absTol, const char* what) {
    if (!std::isfinite(ref) || !std::isfinite(got) ||
        std::abs(ref-got) > absTol + 2.e-9*std::abs(ref)) {
        std::cerr << what << " cpu=" << std::setprecision(17) << ref << " cuda=" << got << '\n';
        throw std::runtime_error(what);
    }
}

void compare(Artery& a, Artery& b, double dt, bool traces, bool probesOnly = false) {
    close(a.maxCharacteristicSpeed,b.maxCharacteristicSpeed,1.e-10,"wave-speed reduction");
    close(a.C0D,b.C0D,1.e-18,"compliance");
    for (int j = 0; j < a.M; ++j) {
        if (probesOnly && !a.outputIndex.contains(j)) continue;
        close(a.Aold[j],b.Aold[j],1.e-16,"area");
        close(a.Qold[j],b.Qold[j],2.e-15,"flow");
        close(a.U[j],b.U[j],2.e-10,"velocity");
        close(a.c[j],b.c[j],1.e-10,"wave speed");
        close(a.pressureAt(j,dt),b.pressureAt(j,dt),2.e-6,"pressure");
        if (a.visco) close(a.visco->previousArea[j],b.visco->previousArea[j],1.e-16,"previous area");
        if (!traces) continue;
        close(a.cellAl_hat[j],b.cellAl_hat[j],1.e-16,"left area");
        close(a.cellAr_hat[j],b.cellAr_hat[j],1.e-16,"right area");
        close(a.cellQl_hat[j],b.cellQl_hat[j],2.e-15,"left flow");
        close(a.cellQr_hat[j],b.cellQr_hat[j],2.e-15,"right flow");
        close(a.deltaA[j],b.deltaA[j],a.isVein()||a.wellBalancedArtery?2.e-6:1.e-11,"area/pressure slope");
        close(a.deltaQ[j],b.deltaQ[j],2.e-10,"flow slope");
    }
}

void fields() {
    auto cfg = YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver: {trackC0D: true}
network:
  - {label: one, L: 0.1, M: 1, R0: 0.004, E: 600000, hR: 0.1}
  - {label: taper, L: 0.1, M: 257, Rp: 0.005, Rd: 0.003, E: 600000, h0: 0.0004, outputIndex: []}
  - {label: small, L: 0.1, M: 2, R0: 0.003, E: 700000, hR: 0.1, viscoelastic: true}
  - {label: balanced, L: 0.1, M: 63, Rp: 0.004, Rd: 0.003, E: 600000, h0: 0.0004, wellBalancedArtery: true, reconstruction: mc}
  - {label: visco, L: 0.1, M: 129, R0: 0.003, E: 700000, h0: 0.0003, phi_visco: 1000, reconstruction: mc}
  - {label: vein, L: 0.1, M: 37, vesselType: vein, Rp: 0.003, Rd: 0.004, E: 300000, h0: 0.0003, Pext: 66.661, Pinit: 60}
  - {label: many, L: 0.5, M: 4097, R0: 0.004, E: 600000, hR: 0.1, reconstruction: mc}
)");
    VesselPlan cpu(cfg);
    cfg["solver"]["backend"] = "cuda";
    VesselPlan gpu(cfg);
    require(!cpu.accelerator() && gpu.accelerator(),"backend selection");
    std::cout << gpu.accelerator()->description() << '\n';
    for (auto* plan : {&cpu,&gpu}) for (auto* v : plan->view()) {
        for (int j = 0; j < v->M; ++j) {
            v->Aold[j] *= 1.+.002*std::sin(.081*j);
            v->Qold[j] = v->Aold[j]*.01*std::cos(.11*j);
        }
    }
    constexpr double dt = 2.e-6;
    auto step = [&](VesselPlan& plan, int n) {
        plan.advanceOneStepSerial(dt, [&] {
            for (auto* v : plan.view()) {
                v->A0Star = v->cellAl_hat.front();
                v->AMStar = v->cellAr_hat.back();
                v->Q0Star = 2.e-8*std::sin(.16*n);
                v->QMStar = 1.e-8*std::cos(.16*n);
            }
        });
        TimeInfo t{};
        t.step = n+1;
        plan.validateState(t);
    };
    // Check both the ordinary one-step API and a resident interval spanning
    // several sample points with no host refresh in between them.
    for (int n = 0; n < 65; ++n) {
        if (n == 1) gpu.beginDeviceWindow();
        step(cpu,n);
        step(gpu,n);
        if (n == 64) gpu.endDeviceWindow();
        if (n%16) continue;
        gpu.sampleOutput();
        for (std::size_t k = 0; k < cpu.view().size(); ++k)
            compare(*cpu.view()[k],*gpu.view()[k],dt,false,true);
        gpu.sampleDevice();
        for (std::size_t k = 0; k < cpu.view().size(); ++k)
            compare(*cpu.view()[k],*gpu.view()[k],dt,n == 0 || n == 64);
    }
    auto& v = *gpu.view().back();
    v.Qold[210] = std::numeric_limits<double>::quiet_NaN();
    bool rejected = false;
    try { step(gpu,65); }
    catch (const std::runtime_error& e) {
        rejected = std::string(e.what()).find("many: invalid reconstructed state") != std::string::npos;
    }
    require(rejected,"nonfinite interior predictor was not rejected");
    v.Qold[210] = 0.;
    gpu.advanceOneStepSerial(dt,[&] { v.QMStar = 1.; });
    require(v.badCell == v.M-1,"last invalid cell was not reported");
}

void periodic(bool fixed) {
    auto cfg = YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver: {Ccfl: 0.48}
network:
  - {label: pair, L: 0.11, M: 47, R0: 0.004, E: 600000, hR: 0.1}
  - {label: large, L: 0.18, M: 513, R0: 0.004, E: 700000, hR: 0.1}
)");
    VesselPlan cpu(cfg);
    cfg["solver"]["backend"] = "cuda";
    VesselPlan gpu(cfg);
    TimeInfo ref{};
    ref.CFL = .48;
    ref.Period = .00123;
    ref.tmstps = 80;
    ref.dt = ref.Period/ref.tmstps;
    TimeInfo clock = ref;
    gpu.beginDeviceWindow(fixed,clock.CFL);
    // Check startup, changing wave speeds and clipping to a period endpoint.
    while (ref.cycle < 2) {
        const bool end = cpu.advanceClock(ref,fixed);
        require(gpu.advanceClock(clock,fixed)==end,"different cycle endpoint");
        close(ref.dt,clock.dt,1.e-15,"periodic time step");
        auto step = [](VesselPlan& plan,const TimeInfo& t) {
            plan.advanceOneStep(t.dt, [&] {
                for (auto* v : plan.view()) {
                    v->A0Star = v->cellAl_hat.front();
                    v->AMStar = v->cellAr_hat.back();
                    v->Q0Star = 1.e-6*std::sin(5300*t.tstart);
                    v->QMStar = 0.;
                }
            });
            plan.validateState(t);
        };
        step(cpu,ref);
        step(gpu,clock);
        if (end || ref.step%17==0) {
            gpu.sampleOutput();
            for (std::size_t k = 0; k < cpu.view().size(); ++k)
                compare(*cpu.view()[k],*gpu.view()[k],clock.dt,false,true);
            gpu.sampleDevice();
            for (std::size_t k = 0; k < cpu.view().size(); ++k)
                compare(*cpu.view()[k],*gpu.view()[k],clock.dt,false);
        }
    }
    require(clock.tstart==2.*ref.Period,"periodic clock");
    // A prepared predictor must not mask a bad final update or carry
    // its trace errors into a new, independent window.
    auto& v = *gpu.view().back();
    gpu.advanceOneStep(clock.dt,[&] { v.QMStar = 1.; });
    require(v.badCell==v.M-1,"invalid final update escaped detection");
    gpu.discardDeviceWindow();
    gpu.beginDeviceWindow();
    gpu.advanceOneStep(ref.dt,[&] { v.QMStar = 0.; });
    gpu.validateState(ref);
    gpu.endDeviceWindow();
}

void transaction(bool vein) {
    auto cfg = YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver: {Ccfl: 0.5, couplingConservativeJunctions: true, couplingParallel: true}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.1, M: 41, R0: 0.004, E: 700000, hR: 0.1, Pd: 10000, inlet: external}
  - {label: left, sn: 2, tn: 3, L: 0.1, M: 15, R0: 0.003, E: 700000, hR: 0.1, Pd: 10000, outletType: external, reconstruction: mc}
  - {label: right, sn: 2, tn: 4, L: 0.1, M: 23, R0: 0.003, E: 700000, hR: 0.1, Pd: 10000, outletType: external}
)");
    if (vein) {
        for (std::size_t k = 0; k < cfg["network"].size(); ++k) {
            auto v = cfg["network"][k];
            v["vesselType"] = "vein";
            v["Pd"] = 0.;
            v["Pext"] = 66.661;
            v["Pinit"] = 60.;
        }
    }
    CoupledNetwork cpu(cfg);
    cfg["solver"]["backend"] = "cuda";
    CoupledNetwork gpu(cfg);
    require(!gpu.supportsLocalTime() && !gpu.supportsCellResidual(),"unsupported CUDA operators");
    const double p = vein ? 60. : 10000.;
    const double dp = vein ? .5 : 80.;
    const std::array loads{PortCommand{1,Control::pressure,p+dp},
                           PortCommand{3,Control::pressure,p},
                           PortCommand{4,Control::pressure,p}};
    const auto initial = gpu.checkpointCommitted();
    const double dt = .37*cpu.maxDt();
    bool failed = false;
    try { gpu.trialWindow(4.*dt,loads,.5,1); }
    catch (const std::runtime_error&) { failed = true; }
    require(failed && !gpu.hasTrial() && gpu.checkpointCommitted()==initial,"failed window rollback");
    const auto discarded = gpu.trialStep(dt,loads);
    gpu.rollback();
    require(gpu.checkpointCommitted()==initial,"explicit rollback");
    const auto repeated = gpu.trialStep(dt,loads);
    require(discarded.volumeAfter==repeated.volumeAfter,"trial replay");
    gpu.rollback();

    const PressureWaveform waveform{{p+.5*dp,p,p},{.5*dp,0.,0.}};
    for (int w = 0; w < 6; ++w) {
        const auto ref = cpu.trialPressureWaveform(32*dt,waveform,32);
        const auto result = gpu.trialPressureWaveform(32*dt,waveform,32);
        require(result.substeps==32 && std::abs(result.volumeResidual)<1.e-17,"window volume conservation");
        close(ref.volumeAfter,result.volumeAfter,1.e-18,"volume");
        for (std::size_t k = 0; k < ref.ports.size(); ++k) {
            close(ref.ports[k].outwardVolume,result.ports[k].outwardVolume,1.e-17,"port volume");
            close(ref.ports[k].outwardPressureWork,result.ports[k].outwardPressureWork,1.e-13,"port work");
        }
        const auto a = cpu.trialFields(), b = gpu.trialFields();
        for (std::size_t k = 0; k < a.size(); ++k) for (std::size_t j = 0; j < a[k].area.size(); ++j) {
            close(a[k].area[j],b[k].area[j],1.e-16,"trial area");
            close(a[k].flow[j],b[k].flow[j],1.e-15,"trial flow");
        }
        cpu.commit();
        gpu.commit();
        close(cpu.maxDt(),gpu.maxDt(),1.e-16,"trial CFL");
    }
    const auto checkpoint = gpu.checkpointCommitted();
    auto clone = gpu.cloneCommitted();
    gpu.trialStep(dt,loads);
    gpu.commit();
    const auto next = gpu.checkpointCommitted();
    gpu.restoreCommitted(checkpoint);
    for (auto* network : {&gpu,clone.get()}) {
        network->trialStep(dt,loads);
        network->commit();
        require(network->checkpointCommitted()==next,"checkpoint/clone continuation");
    }
}
} // namespace

int main() try {
    int count = 0;
    const auto status = cudaGetDeviceCount(&count);
    if (status==cudaErrorNoDevice || status==cudaErrorInsufficientDriver || (status==cudaSuccess && !count)) {
        std::cout << "No CUDA device available\n";
        return 77;
    }
    require(status==cudaSuccess,cudaGetErrorString(status));
    fields();
    periodic(false);
    periodic(true);
    transaction(false);
    transaction(true);
    std::cout << "CUDA finite-volume and transactional checks passed\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
