#include "RunOutput.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <exception>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <stdexcept>

namespace fs = std::filesystem;

fs::path RunFiles::stage(const fs::path& directory) {
    if (directory.empty()) throw std::invalid_argument("Empty outputDir");
    fs::create_directories(directory);
    const auto parent = fs::canonical(directory);
    // Keep canonical paths for publication and cleanup. Preserve the caller's
    // spelling for writers: with a relative outputDir, narrow file streams on
    // Windows should not have to encode the absolute working directory.
    for (const auto& path : stages)
        if (path.parent_path() == parent) return directory / path.filename();
    std::random_device seed;
    for (int i = 0; i < 16; ++i) {
        const auto path = parent / (".artery-run-" + std::to_string(seed()));
        if (fs::create_directory(path)) {
            stages.push_back(path);
            return directory / path.filename();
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

namespace {
// Elastic pressure on an accepted boundary face using the external pressure
// of its adjoining cell. Matches tuneWK, including on viscoelastic segments.
double facePressure(const Artery& v, bool distal) {
    const int j=distal ? v.M : 0;
    return v.getPressure(distal ? v.AMStar : v.A0Star,v.A0Interface[j],v.betaInterface[j],
                         v.Pext[distal ? v.M-1 : 0],v.Pdiastole);
}
}

#ifndef USE_ADIOS2
namespace {
// Sign, integral digits, decimal point and the same ten places as the legacy files.
constexpr int precision = 10;
void appendFixed(std::string& dst, double value) {
    char digits[std::numeric_limits<double>::max_exponent10 + 4 + precision];
    const auto result = std::to_chars(digits, digits + sizeof(digits), value,
                                      std::chars_format::fixed, precision);
    if (result.ec != std::errc{}) throw std::runtime_error("Failed to format result");
    dst.append(digits, result.ptr);
}
// Velocity moments can be smaller than the last decimal place of the
// original six channels, especially as the mean flow crosses zero.
void appendGeneral(std::string& dst, double value) {
    char digits[64];
    const auto result = std::to_chars(digits, digits+sizeof(digits), value, std::chars_format::general);
    if (result.ec != std::errc{}) throw std::runtime_error("Failed to format full-precision output");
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

void VesselOutput::Channel::sample(Artery& v, std::string_view time, double dt, bool roundTrip) {
    const bool face=field==Field::Pface || field==Field::Qface || field==Field::Aface;
    auto cell=v.outputIndex.begin();
    const size_t count=face ? 2 : v.outputIndex.size();
    for (size_t n=0;n<count;++n) {
        const int i=face ? (n==0 ? 0 : v.M) : *cell++;
        double value;
        switch (field) {
        case Field::Pface: value = facePressure(v,n==1); break;
        case Field::Qface: value = n==0 ? v.Q0Star : v.QMStar; break;
        case Field::Aface: value = n==0 ? v.A0Star : v.AMStar; break;
        case Field::U: value = v.U[i]; break;
        case Field::Q: value = v.Qold[i]; break;
        case Field::A: value = v.Aold[i]; break;
        case Field::C: value = v.c[i]; break;
        case Field::P: value = v.pressureAt(i, dt); break;
        case Field::Pext: value = v.Pext[i]; break;
        case Field::Ptm: value = v.pressureAt(i,dt,true); break;
        case Field::WSS: value = v.wallShearAt(i); break;
        case Field::Friction: value = v.wallFrictionAt(i); break;
        case Field::UVar: value = v.cellVariance(i); break;
        case Field::M2:
            value = Artery::convectiveMomentum(v.Qold[i],v.Aold[i],v.cellVariance(i));
            break;
        case Field::FQ:
            value = v.getFluxMomentum(v.Qold[i],v.Aold[i],v.A0[i],v.beta[i],v.rho,v.cellVariance(i));
            break;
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
        (roundTrip ? appendGeneral : appendFixed)(buffer, face ? v.xInterface[i] : v.x0[i]);
        buffer.push_back(' ');
        if (roundTrip || field == Field::UVar || field == Field::M2 ||
            field == Field::FQ || field == Field::Friction)
            appendGeneral(buffer, value);
        else
            appendFixed(buffer, value);
        buffer.push_back('\n');
    }
}

VesselOutput::VesselOutput(const YAML::Node& config, const std::vector<Artery*>& vessels,
                           const fs::path& directory, bool fullPrecision)
    : channels(vessels.size()), roundTrip(fullPrecision) {
    const std::map<std::string, Field> available = {
        {"U",Field::U}, {"Q",Field::Q}, {"P",Field::P},
        {"Pext",Field::Pext}, {"Ptm",Field::Ptm},
        {"Pface",Field::Pface}, {"Qface",Field::Qface}, {"Aface",Field::Aface},
        {"A",Field::A}, {"C",Field::C}, {"WSS",Field::WSS},
        {"UVar",Field::UVar}, {"M2",Field::M2}, {"FQ",Field::FQ}, {"Friction",Field::Friction},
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
        fields = {"U","Q","P","A","C","WSS"};
    }
#ifdef USE_TRANSPORT
    fields.insert("Psi");
#endif
    faceOutput = fields.count("Pface") || fields.count("Qface") || fields.count("Aface");
    if (faceOutput && config["testCase"].as<std::string>("default")!="default")
        throw std::invalid_argument("Boundary face output requires default testCase");
    // Reduce repeated opens for short traces. Share a 32 MiB target across
    // the selected channels, retaining the former 16 KiB block on large
    // networks. Strings still allocate lazily on the first actual sample.
    if (!fields.empty() && !vessels.empty())
        blockBytes = std::clamp<std::size_t>((32u<<20)/vessels.size()/fields.size(),
                                             16u<<10,128u<<10);
    for (size_t i = 0; i < vessels.size(); ++i) {
        channels[i].reserve(fields.size());
        for (const auto& name : fields)
            channels[i].emplace_back(available.at(name), directory / (vessels[i]->name + "_" + name + ".dat"));
    }
}

template<class Action>
void VesselOutput::forEachChannel(Action action) {
    if (channels.empty() || channels.front().empty()) return;
    std::exception_ptr failure;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(channels.size() > 1)
#endif
    for (int i = 0; i < static_cast<int>(channels.size()); ++i) {
        try {
            for (auto& field : channels[i]) action(i,field);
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

void VesselOutput::sample(const std::vector<Artery*>& vessels, const TimeInfo& clock) {
    if (channels.empty() || channels.front().empty()) return;
    std::string time;
    (roundTrip ? appendGeneral : appendFixed)(time, clock.tstart);
    if (!roundTrip && !warnedTime && (time==previousTime || time=="0.0000000000")) {
        std::cerr << "Warning: time stamps lose resolution. Set solver.output_precision to roundtrip.\n";
        warnedTime = true;
    }
    previousTime = time;
    forEachChannel([&](int i, Channel& field) {
        field.sample(*vessels[i],time,clock.dt,roundTrip);
        if (field.buffer.size() >= blockBytes) field.flush();
    });
}

void VesselOutput::finish() {
    if (!channels.empty() && !channels.front().empty() && previousTime.empty())
        std::cerr << "Warning: no ordinary vessel samples. Existing files are unchanged. "
                  << "Reduce OUTPUTNSTEP or enable solver.output_cycle_end.\n";
    forEachChannel([](int, Channel& field) { field.flush(); });
}
#endif

namespace {
long double vesselVolume(const Artery& v) {
    long double volume=0.;
    for (double a:v.Aold) volume+=static_cast<long double>(a)*v.dx;
    if (!(volume>0.) || !std::isfinite(volume))
        throw std::runtime_error("Invalid volume for cycle diagnostics on "+v.name);
    return volume;
}
}

void CycleOutput::Face::add(double p, double q, double dt, bool first) {
    if (!std::isfinite(p) || !std::isfinite(q))
        throw std::runtime_error("Non-finite face state in cycle diagnostics");
    low=first ? p : std::min(low,p);
    high=first ? p : std::max(high,p);
    pressure+=static_cast<long double>(dt)*p;
    volume+=static_cast<long double>(dt)*q;
}

CycleOutput::Entry::Entry(const Artery& v):initial(vesselVolume(v)),pc(v.Pc) {}

CycleOutput::CycleOutput(const std::vector<Artery*>& vessels, const fs::path& directory) {
    entries.reserve(vessels.size());
    for (const auto* v:vessels) entries.emplace_back(*v);
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.open(directory/"cycle_diagnostics.csv");
    stream << std::setprecision(17)
           << "cycle,vessel,steps,T,Pmin_in,Pmax_in,Pmean_in,Qmean_in,"
              "Pmin_out,Pmax_out,Pmean_out,Qmean_out,V_start,V_end,volume_residual,"
              "Pc_start,Pc_end\n";
}

void CycleOutput::add(const std::vector<Artery*>& vessels, const TimeInfo& clock, bool complete) {
    const double dt=clock.dt;
    duration+=dt;
    for (size_t i=0;i<vessels.size();++i) {
        const auto& v=*vessels[i];
        auto& e=entries.at(i);
        e.left.add(facePressure(v,false),v.Q0Star,dt,steps==0);
        e.right.add(facePressure(v,true),v.QMStar,dt,steps==0);
        if (!complete) continue;
        const long double volume=vesselVolume(v);
        stream << clock.cycle << ',' << i << ',' << steps+1 << ',' << duration;
        for (const auto& face:{e.left,e.right})
            stream << ',' << face.low << ',' << face.high << ','
                   << face.pressure/duration << ',' << face.volume/duration;
        stream << ',' << e.initial << ',' << volume << ','
               << volume-e.initial-e.left.volume+e.right.volume << ',';
        if (v.Cc>0. && v.R2>0.) stream << e.pc << ',' << v.Pc;
        else stream << ',';
        stream << '\n';
        e.left=e.right=Face{};
        e.initial=volume;
        e.pc=v.Pc;
    }
    ++steps;
    if (complete) {
        duration=0.;
        steps=0;
    }
}

void CycleOutput::finish() {
    if (steps) throw std::runtime_error("Incomplete period in cycle diagnostics");
    stream.close();
}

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
