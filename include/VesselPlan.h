#pragma once
#include "ArteryNode.h"
#include "DeviceStepper.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <memory>
#include <limits>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

class VesselPlan {
    // Owners are destroyed before the field buffers their spans reference.
    std::unique_ptr<NetworkStorage> storage;
    std::vector<std::unique_ptr<Artery>> owners;
    std::vector<Artery*> vessels;
    int count;
    int groups = 1;
    std::vector<std::vector<int>> bins;
    std::vector<Workspace> workspaces;
    NodePlan nodePlan;
    std::unique_ptr<eon::cardio1d::DeviceStepper> device;
    bool resident = false;

    void partition(std::span<const VesselMesh> meshes, bool cpuWorkspace = true);
    template<class Boundaries>
    void deviceStep(double dt, Boundaries& solveBoundaries) {
        if (!resident) device->upload();
        device->predict(dt, !resident);
        solveBoundaries();
        device->correct(dt);
        if (!resident) device->download(true);
    }

public:
    explicit VesselPlan(const YAML::Node& config);
    VesselPlan(Artery** existing, int n);
    const std::vector<Artery*>& view() const { return vessels; }
    Artery** data() { return vessels.data(); }
    const auto* accelerator() const { return device.get(); }

    // Outside a window the ordinary single-step API mirrors all fields.
    // A new window always starts from the host, including after rollback.
    void beginDeviceWindow(bool fixed = false, double cfl = 0.) {
        if (device) {
            device->upload(fixed, cfl);
            resident = true;
        }
    }
    void sampleDevice() {
        if (resident) device->download(false);
    }
    void sampleOutput() {
        if (resident) device->downloadOutput();
    }
    void endDeviceWindow() {
        if (resident) device->download(true);
        resident = false;
    }
    void discardDeviceWindow() noexcept { resident = false; }

    bool runDeviceHeart(const std::vector<NetNode>& nodes, Heart& heart, TimeInfo& clock,
                        bool fixed, const std::function<void(bool)>& writeStep) {
        return resident && device->runHeartTree(nodes, heart, clock, fixed, writeStep);
    }

    // The main run and WK calibration share the CFL rule and startup ramp.
    double timeStep(const TimeInfo& clock, bool fixed) const {
        const double limit = getMinDtGlobal(vessels.data(), count);
        if (!std::isfinite(limit) || limit <= 0.0)
            throw std::runtime_error("Invalid CFL limit");
        if (fixed) {
            if (clock.dt > limit)
                throw std::runtime_error("Fixed dt violates CFL. Reduce dt or increase nsteps");
            return clock.dt;
        }
        return (clock.step < 10 ? 0.2 : clock.CFL) * limit;
    }

    // cycle counts completed periods. Fixed-step history is indexed by step.
    bool advanceClock(TimeInfo& clock, bool fixed) const {
        const double dt = timeStep(clock, fixed);
        const double end = (clock.cycle + 1.0) * clock.Period;
        ++clock.step;
        const double next = fixed ? clock.step * dt : clock.tstart + dt;
        const double roundoff = 8.0 * std::numeric_limits<double>::epsilon() * end;
        const bool complete = fixed ? clock.step % clock.tmstps == 0 : next >= end - roundoff;
        const double t = complete ? end : next;
        if (!std::isfinite(t) || t <= clock.tstart)
            throw std::runtime_error("Time failed to advance");
        clock.dt = !fixed && complete ? end - clock.tstart : dt;
        clock.tstart = t;
        if (complete) ++clock.cycle;
        return complete;
    }

private:
    void reconstruct(int g, double dt) {
        for (int i : bins[g]) {
            auto &v = *vessels[i];
            v.dataToOld();
            v.reconstructCellBoundaryValue(v.Qold, v.Aold,
#ifdef USE_TRANSPORT
                                           v.Psi,
#endif
                                           dt, workspaces[g].reconstruction);
        }
    }
    void advance(int g, double dt) {
        for (int i : bins[g]) vessels[i]->solverEuler(dt, workspaces[g].euler);
    }

public:
    // Throw only after leaving the team, including on the very last step.
    void validateState(const TimeInfo& clock) const {
        for (int i = 0; i < count; ++i) {
            const auto& v = *vessels[i];
            if (v.badCell >= 0)
                throw std::runtime_error(v.name + ": invalid state at cell " +
                    std::to_string(v.badCell) + ", step " + std::to_string(clock.step));
        }
    }

    void solveBoundaryNodes(std::vector<NetNode>& nodes, const TimeInfo& clock) {
        // The device stream is driven from the caller thread. Keep node
        // failures on that thread, including for custom and heart boundaries.
        if (device) return solveNodesInTeam(vessels.data(), nodes, clock, {}, true);
        solveNode(vessels.data(), nodes, clock, nodePlan.prepare(nodes, clock, bins));
    }

    // One team, with a barrier at the end of each work-sharing loop.
    void advanceOneStep(const TimeInfo& clock, std::vector<NetNode>& nodes) {
        if (device) {
            auto boundaries = [&] { solveBoundaryNodes(nodes, clock); };
            deviceStep(clock.dt, boundaries);
            validateState(clock);
            return;
        }
        const auto nodeBins = nodePlan.prepare(nodes, clock, bins);
#ifdef _OPENMP
#pragma omp parallel num_threads(groups) if(groups > 1)
#endif
        {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (int g = 0; g < groups; ++g) reconstruct(g, clock.dt);
            solveNodesInTeam(vessels.data(), nodes, clock, nodeBins);
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
            for (int g = 0; g < groups; ++g) advance(g, clock.dt);
        }
        validateState(clock);
    }

    // Transactional coupling path: no OpenMP team may swallow an exception.
    template<class Boundaries>
    void advanceOneStepSerial(double dt, Boundaries solveBoundaries) {
        if (device) return deviceStep(dt, solveBoundaries);
        for (int g = 0; g < groups; ++g) reconstruct(g, dt);
        solveBoundaries();
        for (int g = 0; g < groups; ++g) advance(g, dt);
    }

    // Optional parallel trial stages. Capture errors per bin and rethrow on
    // the caller thread, outside OpenMP. Boundary and junction solves remain serial.
    template<class Boundaries>
    void advanceOneStepChecked(double dt, Boundaries solveBoundaries) {
        if (device) return deviceStep(dt, solveBoundaries);
        std::vector<std::exception_ptr> errors(groups);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(groups) if(groups > 1)
#endif
        for(int g=0;g<groups;++g) {
            try { reconstruct(g,dt); } catch (...) { errors[g]=std::current_exception(); }
        }
        for (auto& e:errors) if(e) std::rethrow_exception(e);
        solveBoundaries();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(groups) if(groups > 1)
#endif
        for(int g=0;g<groups;++g) {
            try { advance(g,dt); } catch (...) { errors[g]=std::current_exception(); }
        }
        for (auto& e:errors) if(e) std::rethrow_exception(e);
    }

    // Custom boundary and heart solvers run once, outside the parallel loops.
    template<class Boundaries>
    void advanceOneStep(double dt, Boundaries solveBoundaries) {
        if (device) return deviceStep(dt, solveBoundaries);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(groups) if(groups > 1)
#endif
        for (int g = 0; g < groups; ++g) reconstruct(g, dt);
        solveBoundaries();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(groups) if(groups > 1)
#endif
        for (int g = 0; g < groups; ++g) advance(g, dt);
    }
};
