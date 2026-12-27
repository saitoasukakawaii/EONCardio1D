#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

class Artery;
class Heart;
struct NetNode;
struct TimeInfo;
class NetworkStorage;

namespace eon::cardio1d {

// A device window can span many steps. By default the host owns node history
// and exchanges endpoint traces and CFL diagnostics with the device.
class DeviceStepper {
public:
    virtual ~DeviceStepper() = default;
    virtual std::string description() const = 0;
    // A periodic run may prepare the next predictor in the same stream as
    // the current update. Arbitrary external trials cannot assume a clock.
    virtual void upload(bool fixed = false, double cfl = 0.) = 0;
    virtual void predict(double dt, bool allTraces) = 0;
    virtual void correct(double dt) = 0;
    // Only the text output probes are guaranteed current after this call.
    virtual void downloadOutput() = 0;
    virtual void download(bool includeTraces) = 0;
    // Optional whole-run path for a fresh periodic heart simulation. On
    // success replay every step in order, refreshing probes on sample steps.
    // Unsupported networks return false without touching the simulation.
    virtual bool runHeartTree(const std::vector<NetNode>&, Heart&, TimeInfo&, bool,
                              const std::function<void(bool)>&) { return false; }
};

#ifdef EONCARDIO1D_HAS_CUDA
std::unique_ptr<DeviceStepper> makeCudaStepper(const std::vector<Artery*>& vessels, NetworkStorage& storage);
#endif

} // namespace eon::cardio1d
