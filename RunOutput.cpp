#include "RunOutput.h"
#include <charconv>
#include <exception>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>

namespace fs = std::filesystem;

fs::path RunFiles::stage(const fs::path& directory) {
    if (directory.empty()) throw std::invalid_argument("Empty outputDir");
    fs::create_directories(directory);
    const auto parent = fs::canonical(directory);
    for (const auto& path : stages)
        if (path.parent_path() == parent) return path;
    std::random_device seed;
    for (int i = 0; i < 16; ++i) {
        const auto path = parent / (".artery-run-" + std::to_string(seed()));
        if (fs::create_directory(path)) {
            stages.push_back(path);
            return path;
        }
    }
    throw std::runtime_error("Cannot create a private run directory in " + parent.string());
}

RunFiles::~RunFiles() {
    if (keepBackups) return;
    for (const auto& path : stages) {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
}

void RunFiles::publish() {
    struct Change {
        fs::path src, dst, backup;
        bool saved = false, installed = false;
    };
    std::vector<Change> files;
    for (const auto& dir : stages) {
        for (const auto& entry : fs::directory_iterator(dir)) {
            const auto name = entry.path().filename();
            const auto dest = dir.parent_path() / name;
            const auto type = fs::symlink_status(dest);
            if (fs::exists(type) && !fs::is_regular_file(type))
                throw std::runtime_error("Refusing to replace non-file " + dest.string());
            files.push_back({entry.path(), dest, dir / ".previous" / name});
        }
        fs::create_directory(dir / ".previous");
    }
    try {
        for (auto& f : files) {
            if (fs::exists(f.dst)) {
                fs::rename(f.dst, f.backup);
                f.saved = true;
            }
            fs::rename(f.src, f.dst);
            f.installed = true;
        }
    } catch (...) {
        for (auto i = files.rbegin(); i != files.rend(); ++i) {
            std::error_code ec;
            if (i->installed) fs::remove(i->dst, ec);
            if (i->saved) fs::rename(i->backup, i->dst, ec);
            if (ec) {
                keepBackups = true;
                std::cerr << "Failed to restore " << i->dst << ", check " << i->backup << '\n';
            }
        }
        throw;
    }
}

#ifndef USE_ADIOS2
namespace {
// Sign, integral digits, decimal point and the same ten places as the legacy files.
constexpr int precision = 10;
constexpr std::size_t blockBytes = 16 * 1024;
void appendFixed(std::string& dst, double value) {
    char digits[std::numeric_limits<double>::max_exponent10 + 4 + precision];
    const auto result = std::to_chars(digits, digits + sizeof(digits), value,
                                      std::chars_format::fixed, precision);
    if (result.ec != std::errc{}) throw std::runtime_error("Failed to format result");
    dst.append(digits, result.ptr);
}
} // namespace

VesselOutput::Channel::Channel(Field f, const fs::path& p) : field(f), path(p) {}

void VesselOutput::Channel::flush() {
    if (buffer.empty()) return;
    // Open only for a block write. Large networks need no permanent stream per field.
    std::ofstream out(path, std::ios::app);
    out.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    out.close();
    if (!out) throw std::runtime_error("Failed to write " + path.string());
    buffer.clear();
}

void VesselOutput::Channel::sample(Artery& v, std::string_view time, double dt) {
    for (int i : v.outputIndex) {
        double value;
        switch (field) {
        case Field::U: value = v.U[i]; break;
        case Field::Q: value = v.Qold[i]; break;
        case Field::A: value = v.Aold[i]; break;
        case Field::C: value = v.c[i]; break;
        case Field::P: value = v.pressureAt(i, dt); break;
        case Field::WSS: value = v.get_WSS(v.Qold[i], v.Aold[i]); break;
#ifdef USE_TRANSPORT
        case Field::Psi: value = v.Psi[i]; break;
#endif
        default: throw std::logic_error("Unsupported output field");
        }
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite output in " + path.string());
        if (firstRow) {
            // std::setw(15) applied to the first timestamp only, even across flushes.
            if (time.size() < 15) buffer.append(15 - time.size(), ' ');
            firstRow = false;
        }
        buffer.append(time);
        buffer.push_back(' ');
        appendFixed(buffer, v.x0[i]);
        buffer.push_back(' ');
        appendFixed(buffer, value);
        buffer.push_back('\n');
    }
    if (buffer.size() >= blockBytes) flush();
}

VesselOutput::VesselOutput(const YAML::Node& config, const std::vector<Artery*>& vessels,
                           const fs::path& directory) : channels(vessels.size()) {
    const std::map<std::string, Field> available = {
        {"U",Field::U}, {"Q",Field::Q}, {"P",Field::P},
        {"A",Field::A}, {"C",Field::C}, {"WSS",Field::WSS},
#ifdef USE_TRANSPORT
        {"Psi",Field::Psi},
#endif
    };
    std::set<std::string> fields;
    const auto selected = config["write_results"];
    if (selected) {
        if (!selected.IsSequence()) throw std::invalid_argument("write_results must be a list");
        for (const auto& key : selected) {
            auto name = key.as<std::string>();
            if (name == "u") name = "U";
            if (!available.count(name)) throw std::invalid_argument("Unknown write_results field " + name);
            fields.insert(name);
        }
    } else {
        for (const auto& item : available) fields.insert(item.first);
    }
#ifdef USE_TRANSPORT
    fields.insert("Psi");
#endif
    for (size_t i = 0; i < vessels.size(); ++i) {
        channels[i].reserve(fields.size());
        for (const auto& name : fields)
            channels[i].emplace_back(available.at(name), directory / (vessels[i]->name + "_" + name + ".dat"));
    }
}

void VesselOutput::sample(const std::vector<Artery*>& vessels, const TimeInfo& clock) {
    if (channels.empty() || channels.front().empty()) return;
    std::string time;
    appendFixed(time, clock.tstart);
    std::exception_ptr failure;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(channels.size() > 1)
#endif
    for (size_t i = 0; i < channels.size(); ++i) {
        try {
            for (auto& field : channels[i]) field.sample(*vessels[i], time, clock.dt);
        } catch (...) {
#ifdef _OPENMP
#pragma omp critical(artery_output_error)
#endif
            {
                if (!failure) failure = std::current_exception();
            }
        }
    }
    if (failure) std::rethrow_exception(failure);
}

void VesselOutput::finish() {
    for (auto& vessel : channels)
        for (auto& field : vessel) field.flush();
}
#endif

void CuffOutput::open(const fs::path& directory) {
    for (auto* stream : {&nodes,&segments}) {
        stream->exceptions(std::ios::badbit | std::ios::failbit);
        stream->precision(std::numeric_limits<double>::max_digits10);
    }
    nodes.open(directory/"cuff_nodes.csv");
    nodes << "start_s,end_s,node,degree,solves,shocks,fans,sonic,incident,supercritical,"
             "two_incoming,two_outgoing,max_index,max_mass_error_m3_s,loss_J,constraint_J,"
             "last_mid_s,last_head_Pa,peak_jump_Pa,peak_s,peak_vessel,peak_at_start,peak_speed_m_s\n";
    segments.open(directory/"cuff_segments.csv");
    segments << "start_s,end_s,vessel,cell,cuff_mmhg,area_m2,area_ratio,ptm_mmhg,flow_m3_s,"
                "compressed_s,peak_radial_velocity_m_s,peak_s\n";
}

void CuffOutput::write(const eon::cardio1d::CuffWindow& window,double end,double pressureMmHg) {
    for (const auto& n : window.nodes) {
        const auto& d=n.stats;
        nodes << start << ',' << end << ',' << n.id << ',' << n.degree << ',' << d.solves
              << ',' << d.shocks << ',' << d.fans << ',' << d.sonic << ',' << d.incident
              << ',' << d.supercritical << ',' << d.twoIncoming << ',' << d.twoOutgoing
              << ',' << d.maxIndex << ',' << d.maxImbalance << ',' << d.dissipatedWork
              << ',' << d.constraintWork << ',' << n.lastMidpoint << ',' << n.lastHeadPa
              << ',' << n.peakPa << ',' << n.peakTime << ',' << n.peakVessel
              << ',' << n.peakAtStart << ',' << n.peakSpeed << '\n';
    }
    for (const auto& s : window.segments)
        segments << start << ',' << end << ',' << s.vessel << ',' << s.cell << ',' << pressureMmHg
                 << ',' << s.area << ',' << s.ratio << ',' << s.ptmMmHg << ',' << s.flow
                 << ',' << s.compressedSeconds << ',' << s.peakRadialVelocity << ',' << s.peakTime << '\n';
    start=end;
}

void CuffOutput::finish() {
    nodes.close();
    segments.close();
}
