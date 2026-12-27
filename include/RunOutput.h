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
    enum class Field { U, Q, P, A, C, WSS, Psi };
    struct Channel {
        Field field;
        std::filesystem::path path;
        std::string buffer;
        bool firstRow = true;
        Channel(Field f, const std::filesystem::path& p);
        void flush();
        void sample(Artery& v, std::string_view time, double dt);
    };
    std::vector<std::vector<Channel>> channels;
    std::size_t blockBytes = 16*1024;
    template<class Action> void forEachChannel(Action action);
public:
    VesselOutput(const YAML::Node& config, const std::vector<Artery*>& vessels,
                 const std::filesystem::path& directory);
    void sample(const std::vector<Artery*>& vessels, const TimeInfo& clock);
    void finish();
};
#endif

class CuffOutput {
    std::ofstream nodes, segments;
    double start=0.;
public:
    void open(const std::filesystem::path& directory);
    void write(const eon::cardio1d::CuffWindow& window,double end,double pressureMmHg);
    void finish();
};
