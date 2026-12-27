#pragma once
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>
#include "Artery.h"
#include "eoncardio1d/CuffWindow.hpp"
#include <fstream>

// Stage in each destination filesystem so individual renames stay local.
class RunFiles {
    std::vector<std::filesystem::path> stages;
    bool keepBackups = false;
public:
    RunFiles() = default;
    RunFiles(const RunFiles&) = delete;
    RunFiles& operator=(const RunFiles&) = delete;
    ~RunFiles();
    std::filesystem::path stage(const std::filesystem::path& directory);
    void publish();
};

#ifndef USE_ADIOS2
class VesselOutput {
    enum class Field { U, Q, P, Pext, Ptm, A, C, WSS, Psi, UVar, M2, FQ, Friction, Pface, Qface, Aface };
    struct Channel {
        Field field;
        std::filesystem::path path;
        std::string buffer;
        bool firstRow = true;
        Channel(Field f, const std::filesystem::path& p);
        void flush();
        void sample(Artery& v, std::string_view time, double dt, bool roundTrip);
    };
    std::vector<std::vector<Channel>> channels;
    std::size_t blockBytes = 16*1024;
    template<class Action> void forEachChannel(Action action);
    bool roundTrip, warnedTime=false, faceOutput=false;
    std::string previousTime;
public:
    VesselOutput(const YAML::Node& config, const std::vector<Artery*>& vessels,
                 const std::filesystem::path& directory, bool roundTrip=false);
    // CUDA heart graph replay supplies cell probes but no intermediate faces.
    bool needsFaces() const { return faceOutput; }
    void sample(const std::vector<Artery*>& vessels, const TimeInfo& clock);
    void finish();
};
#endif

// Full-resolution, step-weighted diagnostics for the native forward run.
// Face states are the same ones that supply the finite-volume fluxes.
class CycleOutput {
    struct Face {
        double low=0., high=0.;
        long double pressure=0., volume=0.;
        void add(double p, double q, double dt, bool first);
    };
    struct Entry {
        Face left, right;
        long double initial;
        double pc;
        explicit Entry(const Artery& v);
    };
    std::vector<Entry> entries;
    std::ofstream stream;
    long double duration=0.;
    std::size_t steps=0;
public:
    CycleOutput(const std::vector<Artery*>& vessels, const std::filesystem::path& directory);
    void add(const std::vector<Artery*>& vessels, const TimeInfo& clock, bool complete);
    void finish();
};

class CuffOutput {
    std::ofstream nodes, segments;
    double start=0.;
public:
    void open(const std::filesystem::path& directory);
    void write(const eon::cardio1d::CuffWindow& window,double end,double pressureMmHg);
    void finish();
};
