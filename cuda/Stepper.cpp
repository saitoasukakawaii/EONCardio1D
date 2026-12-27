#include "DeviceStepper.h"
#include "Artery.h"
#include "ArteryNode.h"
#include "HeartTree.h"
#include <algorithm>
#include <bit>
#include <climits>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d {
namespace {
using namespace gpu;
using Cell = NetworkStorage::Cell;
using Face = NetworkStorage::Face;

void check(cudaError_t status, const char* where) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string("CUDA ") + where + ": " + cudaGetErrorString(status));
}

class Stream {
public:
    cudaStream_t handle{};
    Stream() { check(cudaStreamCreateWithFlags(&handle, cudaStreamNonBlocking), "create stream"); }
    Stream(const Stream&) = delete;
    ~Stream() { cudaStreamDestroy(handle); }
    void wait() const { check(cudaStreamSynchronize(handle), "synchronize"); }
    template<class T>
    void send(T* dst, const T* src, std::size_t n) const {
        check(cudaMemcpyAsync(dst, src, n*sizeof(T), cudaMemcpyHostToDevice, handle), "upload");
    }
    template<class T>
    void read(T* dst, const T* src, std::size_t n) const {
        check(cudaMemcpyAsync(dst, src, n*sizeof(T), cudaMemcpyDeviceToHost, handle), "download");
    }
};

template<class T, bool host = false>
class Buffer {
    T* data_ = nullptr;
public:
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    ~Buffer() {
        if (data_) {
            if constexpr (host) cudaFreeHost(data_);
            else cudaFree(data_);
        }
    }
    T* allocate(std::size_t n) {
        if (!n || data_ || n > std::numeric_limits<std::size_t>::max()/sizeof(T))
            throw std::length_error("Invalid CUDA buffer size");
        void* ptr = nullptr;
        if constexpr (host) check(cudaMallocHost(&ptr, n*sizeof(T)), "allocate pinned memory");
        else check(cudaMalloc(&ptr, n*sizeof(T)), "allocate device memory");
        data_ = static_cast<T*>(ptr);
        return data_;
    }
    T* copy(const std::vector<T>& data, const Stream& stream) {
        stream.send(allocate(data.size()), data.data(), data.size());
        return data_;
    }
    T* get() const { return data_; }
};

class Graph {
    cudaGraph_t graph{};
    cudaGraphExec_t executable{};
    cudaStream_t pending{};
public:
    Graph() = default;
    Graph(const Graph&) = delete;
    ~Graph() {
        // The output callback can throw with an asynchronous copy pending.
        if (pending) cudaStreamSynchronize(pending);
        if (executable) cudaGraphExecDestroy(executable);
        if (graph) cudaGraphDestroy(graph);
    }
    void capture(Mesh mesh, Fields fields, tree::Tree run, const Stream& stream) {
        check(cudaStreamBeginCapture(stream.handle,cudaStreamCaptureModeThreadLocal), "begin heart graph");
        tree::enqueue(mesh,fields,run,stream.handle);
        check(cudaStreamEndCapture(stream.handle,&graph), "end heart graph");
        check(cudaGetLastError(), "capture heart kernels");
#if CUDART_VERSION >= 12000
        check(cudaGraphInstantiate(&executable,graph,0), "instantiate heart graph");
#else
        check(cudaGraphInstantiate(&executable,graph,nullptr,nullptr,0), "instantiate heart graph");
#endif
    }
    void launch(const Stream& stream) {
        pending = stream.handle;
        check(cudaGraphLaunch(executable,stream.handle), "launch heart graph");
    }
};

class CudaStepper final : public DeviceStepper {
    // Copy the logical order. VesselPlan can move, its Artery objects and
    // NetworkStorage remain at stable addresses.
    std::vector<Artery*> vessels;
    NetworkStorage& storage;
    std::string label;
    Stream stream;
    Mesh mesh{};
    Fields f{};
    Buffer<int> ids;
    Buffer<Segment> segments;
    Buffer<Material> cells, faces;
    Buffer<double> fields, external, previous, cv;
    Buffer<Flux> flux;
    Buffer<Row> rows;
    Buffer<Report> reports;
    Buffer<Ends> boundary;
    Buffer<Report, true> hostReports;
    Buffer<Ends, true> hostBoundary;
    struct Probe { Artery* vessel; int cell; };
    std::vector<Probe> probes;
    Buffer<int> probeIds;
    Buffer<Sample> samples;
    Buffer<Sample, true> hostSamples;
    std::vector<Segment> layout;
    std::vector<std::size_t> cuffs, visco;
    bool fixedStep = false, stepped = false;
    double nextCfl = 0., preparedDt = 0.;

    void clearReports() {
        check(cudaMemsetAsync(f.reports, 0, vessels.size()*sizeof(Report), stream.handle), "clear reports");
    }

    void readField(Cell field, const double* ptr) {
        stream.read(storage.field(field).data(), ptr, mesh.size);
    }
    void readTraces() {
        readField(Cell::cellAl_hat, f.al);
        readField(Cell::cellQl_hat, f.ql);
        readField(Cell::cellAr_hat, f.ar);
        readField(Cell::cellQr_hat, f.qr);
        readField(Cell::deltaA, f.da);
        readField(Cell::deltaQ, f.dq);
    }
    void readPrevious() {
        for (auto k : visco)
            stream.read(vessels[k]->visco->previousArea.data(), f.previous + layout[k].first, layout[k].count);
    }
#ifndef USE_ADIOS2
    std::size_t probeCount() const {
        std::size_t count = 0;
        for (auto* v : vessels) count += v->outputIndex.size();
        return count;
    }
    std::vector<int> indexProbes(std::vector<Probe>& output) const {
        const auto count = probeCount();
        output.clear();
        output.reserve(count);
        std::vector<int> indices;
        indices.reserve(count);
        for (std::size_t k=0; k<vessels.size(); ++k) {
            auto* v = vessels[k];
            for (int j : v->outputIndex) {
                output.push_back({v,j});
                indices.push_back(layout[k].first+j);
            }
        }
        return indices;
    }
    static void unpack(const std::vector<Probe>& output, const Sample* values) {
        for (std::size_t k=0; k<output.size(); ++k) {
            const auto [v,j] = output[k];
            const auto& s = values[k];
            v->Aold[j] = s.a;
            v->Qold[j] = s.q;
            v->U[j] = s.u;
            v->c[j] = s.c;
            if (v->visco) v->visco->previousArea[j] = s.previous;
        }
    }
#endif

public:
    CudaStepper(const std::vector<Artery*>& view, NetworkStorage& network)
        : vessels(view), storage(network) {
        int device;
        cudaDeviceProp prop{};
        check(cudaGetDevice(&device), "get device");
        check(cudaGetDeviceProperties(&prop, device), "query device");
        const auto n = storage.field(Cell::Aold).size();
        const auto nf = storage.field(Face::A0Interface).size();
        if (nf > INT_MAX || n > INT_MAX || nf != n + vessels.size())
            throw std::length_error("Network exceeds CUDA indexing range");
        label = std::string(prop.name) + ", FP64, " + std::to_string(vessels.size())
            + " vessels, " + std::to_string(n) + " cells";
        mesh.size = static_cast<int>(n);
        mesh.vessels = static_cast<int>(vessels.size());
        std::vector<int> owner(n);
        std::vector<Material> cell(n), face(nf);
        std::vector<double> viscosity;
        for (std::size_t k = 0; k < vessels.size(); ++k) {
            const auto& v = *vessels[k];
            const int start = static_cast<int>(v.Aold.data()-storage.field(Cell::Aold).data());
            const int left = static_cast<int>(v.A0Interface.data()-storage.field(Face::A0Interface).data());
            const Law law = v.isCuff() ? Law::cuff : v.isVein() ? Law::vein :
                            v.wellBalancedArtery ? Law::balanced : Law::artery;
            layout.push_back({start, left, v.M, v.dx, v.rho, v.Cf, law,
                              v.mcReconstruction, bool(v.visco), v.cuff, 1./v.dx, 1./v.rho});
            auto kWave = [&](double a0, double beta) {
                return law == Law::artery ? beta/(2.*v.rho*std::sqrt(a0)) : 0.;
            };
            if (v.isCuff()) cuffs.push_back(k);
            if (v.visco) {
                if (viscosity.empty()) viscosity.resize(n);
                visco.push_back(k);
                mesh.longestVisco = std::max(mesh.longestVisco, v.M);
                std::copy(v.visco->Cv.begin(), v.visco->Cv.end(), viscosity.begin()+start);
            }
            for (int j = 0; j < v.M; ++j) {
                owner[start+j] = static_cast<int>(k);
                cell[start+j] = {v.A0[j], v.beta[j], v.dbetadx[j], v.dbetaDivideSqrtA0dx[j],
                                 kWave(v.A0[j],v.beta[j])};
            }
            for (int j = 0; j <= v.M; ++j)
                face[left+j] = {v.A0Interface[j], v.betaInterface[j], v.dbetadxInterface[j],
                                v.dbetaDivideSqrtA0dxInterface[j],
                                kWave(v.A0Interface[j],v.betaInterface[j])};
        }
        mesh.owner = ids.copy(owner, stream);
        mesh.segments = segments.copy(layout, stream);
        mesh.cells = cells.copy(cell, stream);
        mesh.faces = faces.copy(face, stream);
        if (!visco.empty()) {
            mesh.cv = cv.copy(viscosity, stream);
            f.previous = previous.allocate(n);
            f.rows = rows.allocate(2*n);
            f.scratch = f.rows+n;
        }
        if (!cuffs.empty()) f.external = external.allocate(n);
        double* ptr = fields.allocate(10*n);
        f.a = ptr; f.q = ptr+n; f.u = ptr+2*n; f.c = ptr+3*n;
        f.da = ptr+4*n; f.dq = ptr+5*n;
        f.al = ptr+6*n; f.ql = ptr+7*n; f.ar = ptr+8*n; f.qr = ptr+9*n;
        f.flux = flux.allocate(nf);
        f.reports = reports.allocate(vessels.size());
        f.boundary = boundary.allocate(vessels.size());
        hostReports.allocate(vessels.size());
        hostBoundary.allocate(vessels.size());
        stream.wait();
    }

    std::string description() const override { return label; }

    bool runHeartTree(const std::vector<NetNode>& nodes, Heart& heart, TimeInfo& clock,
                      bool fixed, const std::function<void(bool)>& writeStep) override;

    void upload(bool fixed, double cfl) override {
        // A cuff needs the next midpoint load. Viscoelastic sampling still
        // needs previousArea until after output for this step.
        const bool prepare = cuffs.empty() && visco.empty();
        fixedStep = prepare && fixed;
        nextCfl = prepare && !fixed ? cfl : 0.;
        preparedDt = 0.;
        stepped = false;
        stream.send(f.a, storage.field(Cell::Aold).data(), mesh.size);
        stream.send(f.q, storage.field(Cell::Qold).data(), mesh.size);
        stream.wait();
    }

    void predict(double dt, bool allTraces) override {
        if (!std::isfinite(dt) || !(dt > 0.)) throw std::invalid_argument("Invalid CUDA time step");
        if (dt != preparedDt || allTraces) {
            for (auto k : cuffs)
                stream.send(f.external + layout[k].first, vessels[k]->Pext.data(), layout[k].count);
            clearReports();
            gpu::predict(mesh, f, dt, stream.handle);
            check(cudaGetLastError(), "predict");
            stream.read(hostReports.get(), f.reports, vessels.size());
            if (allTraces) {
                readTraces();
                readPrevious();
            }
            stream.wait();
        }
        preparedDt = 0.;
        for (std::size_t k = 0; k < vessels.size(); ++k) {
            auto& v = *vessels[k];
            const auto& r = hostReports.get()[k];
            if (r.traceError)
                throw std::runtime_error(v.name + ": invalid reconstructed state at cell " +
                                         std::to_string(v.M-r.traceError));
            v.cellAl_hat.front() = r.predicted.al;
            v.cellQl_hat.front() = r.predicted.ql;
            v.cellAr_hat.back() = r.predicted.ar;
            v.cellQr_hat.back() = r.predicted.qr;
        }
    }

    void correct(double dt) override {
        for (std::size_t k = 0; k < vessels.size(); ++k) {
            const auto& v = *vessels[k];
            hostBoundary.get()[k] = {v.A0Star, v.Q0Star, v.AMStar, v.QMStar};
        }
        stream.send(f.boundary, hostBoundary.get(), vessels.size());
        if (fixedStep || nextCfl > 0.) clearReports();
        gpu::correct(mesh, f, dt, stream.handle);
        check(cudaGetLastError(), "correct");
        if (fixedStep) gpu::predict(mesh, f, dt, stream.handle);
        else if (nextCfl > 0.) gpu::predictNext(mesh, f, nextCfl, stream.handle);
        check(cudaGetLastError(), "prepare next predictor");
        stream.read(hostReports.get(), f.reports, vessels.size());
        // The bladder and explicit collapse time scale need current cuff
        // cells. The remaining vessels stay on the device until output.
        for (auto k : cuffs) {
            const auto& s = layout[k];
            stream.read(vessels[k]->Aold.data(), f.a+s.first, s.count);
            stream.read(vessels[k]->Qold.data(), f.q+s.first, s.count);
        }
        if (vessels.front()->trackC0D) {
            readField(Cell::Aold, f.a);
            readField(Cell::c, f.c);
        }
        stream.wait();
        stepped = true;
        if (fixedStep) preparedDt = dt;
        else if (nextCfl > 0.) preparedDt = hostReports.get()[0].nextDt;
        for (std::size_t k = 0; k < vessels.size(); ++k) {
            auto& v = *vessels[k];
            const auto& r = hostReports.get()[k];
            v.badCell = r.error ? v.M-r.error : -1;
            v.maxCharacteristicSpeed = std::bit_cast<double>(r.maxSpeedBits);
            if (v.trackC0D && !r.error) {
                const double old = v.C0D;
                v.updateC0D();
                v.C0D = std::min(old, v.C0D);
            }
        }
    }

    void downloadOutput() override {
        if (!stepped) return;
#ifdef USE_ADIOS2
        download(false);
#else
        // The output grid is fixed by the input. Allocate on first sample
        // so coupled trials and calibration require no extra device memory.
        if (!probeIds.get()) {
            const auto n = probeCount();
            if (!n) return;
            if (2*n >= static_cast<std::size_t>(mesh.size)) return download(false);
            const auto indices = indexProbes(probes);
            samples.allocate(n);
            hostSamples.allocate(n);
            probeIds.copy(indices,stream);
            stream.wait();
        }
        gpu::gather(mesh,f,probeIds.get(),samples.get(),static_cast<int>(probes.size()),stream.handle);
        check(cudaGetLastError(), "gather output");
        stream.read(hostSamples.get(),samples.get(),probes.size());
        stream.wait();
        unpack(probes,hostSamples.get());
#endif
    }

    void download(bool includeTraces) override {
        if (!stepped) return;
        readField(Cell::Aold, f.a);
        readField(Cell::Qold, f.q);
        readField(Cell::U, f.u);
        readField(Cell::c, f.c);
        readPrevious();
        if (includeTraces) readTraces();
        stream.wait();
    }
};

void checkBatch(const tree::Batch& b, const std::vector<Artery*>& vessels, const TimeInfo& clock) {
    using namespace tree;
    if (b.failure == ok) {
        if (b.count <= 0 || b.count > capacity)
            throw std::runtime_error("CUDA heart graph did not advance");
        return;
    }
    const auto node = std::to_string(b.location);
    const auto step = std::to_string(clock.step+b.count);
    switch (b.failure) {
    case invalidCfl: throw std::runtime_error("Invalid CFL limit");
    case fixedCfl: throw std::runtime_error("Fixed dt violates CFL. Reduce dt or increase nsteps");
    case clockError: throw std::runtime_error("Time failed to advance");
    case trace:
    case cell: throw std::runtime_error(vessels.at(b.location)->name +
        (b.failure == trace ? ": invalid reconstructed state at cell " : ": invalid state at cell ") +
        std::to_string(b.badCell) + ", step " + step);
    case forkRoot: throw std::runtime_error("Root not found: invalid junction solution at node " +
                                            node + ", step " + step);
    case wkRoot: throw std::runtime_error("WK3 solve failed at node " + node + ", step " + step);
    default: throw std::runtime_error("Heart inlet solve failed at node " + node + ", step " + step);
    }
}

bool CudaStepper::runHeartTree(const std::vector<NetNode>& nodes, Heart& heart, TimeInfo& clock,
                              bool fixed, const std::function<void(bool)>& writeStep) {
#ifdef USE_ADIOS2
    return false;
#else
    using namespace tree;
    if (clock.step || clock.cycle || clock.tstart != 0. || stepped) return false;
    if (clock.outputNstep<=0 || clock.outputCycles<0 || clock.outputCycles>=clock.cycles ||
        !(clock.Period>0.) || !std::isfinite(clock.Period) || clock.Period!=heart.Tper ||
        !(clock.CFL>0. && clock.CFL<=1.) ||
        (fixed && (clock.tmstps<=0 || !(clock.dt>0.) || !std::isfinite(clock.dt))))
        throw std::invalid_argument("Invalid CUDA heart clock");
    for (std::size_t k=0; k<vessels.size(); ++k)
        if (layout[k].law != Law::artery || layout[k].visco || vessels[k]->trackC0D) return false;

    // Kernel writers must be disjoint even if a library caller supplies a
    // topology other than the one produced by makeTopology.
    std::vector<unsigned char> covered(vessels.size());
    auto end = [&](int k, bool right) -> End {
        const auto& v = *vessels.at(k);
        const unsigned char side = right ? 2 : 1;
        if (covered[k]&side) throw std::invalid_argument("Duplicate CUDA heart endpoint");
        covered[k] |= side;
        const int j = right ? v.M : 0;
        return {k,layout[k].face+j,v.A0Interface[j],v.betaInterface[j],v.c0Interface[j],v.rho,
                v.Pext[right ? v.M-1 : 0]+v.Pdiastole};
    };
    HeartInput root{};
    std::vector<Branch> branches;
    std::vector<Terminal> outlets;
    int index = 0;
    for (const auto& n : nodes) {
        ++index;
        if (n.nodeType == NodeBase::INLET && n.boundaryType == NodeBase::HEART && !root.node) {
            root.node = index;
            root.end = end(n.daughterArteries.at(0),false);
        } else if (n.nodeType == NodeBase::BIFURCATIONS && n.boundaryType == NodeBase::NONE) {
            branches.push_back({index,end(n.fatherArteries.at(0),true),
                end(n.daughterArteries.at(0),false),end(n.daughterArteries.at(1),false)});
        } else if (n.nodeType == NodeBase::OUTLET && n.boundaryType == NodeBase::WINDKESSEL) {
            const int k = n.fatherArteries.at(0);
            const auto& v = *vessels.at(k);
            // The graph advances Pc by forward Euler. Leave mean-pressure
            // integration (including zero proximal resistance) to the host.
            if (v.wk3Integration != Artery::WK3Integration::explicitEuler) return false;
            outlets.push_back({index,end(k,true),v.R1,v.R2,v.Cc,v.Pout,v.Pc});
        } else return false;
    }
    if (!root.node || outlets.size()!=branches.size()+1 ||
        branches.size()+outlets.size()!=vessels.size()) return false;
    for (auto ends : covered) if (ends!=3) return false;

    // Dense requests may have many probes. Keep each pinned staging buffer
    // bounded, falling back to the streaming backend before changing state.
    const auto count = probeCount();
    const std::size_t slots = 1+(capacity-1)/clock.outputNstep;
    if (count > (32u<<20)/sizeof(Sample)/slots) return false;
    std::vector<Probe> output;
    const auto indices = indexProbes(output);
    for (std::size_t k=0; k<vessels.size(); ++k) {
        auto* v = vessels[k];
        if (!(v->maxCharacteristicSpeed>0.) || !std::isfinite(v->maxCharacteristicSpeed))
            throw std::runtime_error(v->name+": invalid local CFL limit");
        hostReports.get()[k] = {};
        hostReports.get()[k].maxSpeedBits =
            std::bit_cast<unsigned long long>(v->maxCharacteristicSpeed);
    }

    static_assert(rk4N == 5 && Heart::numSol == 5);
    root.liang2014 = heart.usesLiang2014();
    root.rho = heart.densityCGS();
    root.contraction = heart.Tvcp;
    root.relaxation = heart.Tvrp;
    root.tau = heart.tau_au;
    root.tail = std::exp(-(heart.Tper-heart.Tvcp)/heart.tau_au);
    std::copy_n(rk4a,rk4N,root.a);
    std::copy_n(rk4b,rk4N,root.b);
    std::copy_n(rk4c,rk4N,root.c);

    Buffer<HeartInput> inlet;
    Buffer<Branch> forks;
    Buffer<Terminal> terminals;
    Buffer<State> deviceState;
    Buffer<Batch> deviceBatch;
    Buffer<Batch,true> history;
    Buffer<int> idsForOutput;
    Buffer<Sample> values;
    Buffer<Sample,true> result;
    State state{};
    state.dt = clock.dt;
    std::copy_n(heart.yRK4,Heart::numSol,state.y);
    Tree run{};
    run.controls = {clock.Period,clock.CFL,clock.cycles,fixed ? clock.tmstps : 0,
                    clock.outputCycles,clock.outputNstep};
    stream.send(inlet.allocate(1),&root,1);
    run.heart = inlet.get();
    run.forks = static_cast<int>(branches.size());
    run.outlets = static_cast<int>(outlets.size());
    if (run.forks) run.branches = forks.copy(branches,stream);
    run.terminals = terminals.copy(outlets,stream);
    run.state = deviceState.allocate(1);
    run.batch = deviceBatch.allocate(1);
    history.allocate(2);
    if (count) {
        run.indices = idsForOutput.copy(indices,stream);
        run.probes = static_cast<int>(count);
        run.samples = values.allocate(count*slots);
        result.allocate(2*count*slots);
        check(cudaMemsetAsync(run.samples,0,count*slots*sizeof(Sample),stream.handle), "clear probes");
    }
    stream.send(run.state,&state,1);
    stream.send(f.u,storage.field(Cell::U).data(),mesh.size);
    stream.send(f.c,storage.field(Cell::c).data(),mesh.size);
    stream.send(f.reports,hostReports.get(),vessels.size());
    check(cudaMemsetAsync(run.batch,0,sizeof(Batch),stream.handle), "clear history");
    check(cudaMemsetAsync(f.boundary,0,vessels.size()*sizeof(Ends),stream.handle), "clear endpoints");
    tree::initialize(mesh,f,run,stream.handle);
    check(cudaGetLastError(), "initialize heart graph");
    stream.wait();
    Graph graph;
    graph.capture(mesh,f,run,stream);
    std::cout << "CUDA heart path: resident, " << run.forks << " bifurcations, "
              << run.outlets << " WK3, " << capacity << " steps per graph\n";

    // Double-buffer pinned copies. Replay and format this batch while the
    // next one advances, without submitting a graph beyond the final period.
    auto submit = [&](int slot) {
        graph.launch(stream);
        stream.read(history.get()+slot,run.batch,1);
        if (count) stream.read(result.get()+slot*count*slots,run.samples,count*slots);
#ifdef _WIN32
        // Flush a deferred WDDM submission before formatting the other slot.
        const auto status = cudaStreamQuery(stream.handle);
        if (status!=cudaErrorNotReady) check(status,"submit heart graph");
#endif
    };
    submit(0);
    for (int slot=0; clock.cycle<clock.cycles; slot^=1) {
        stream.wait();
        const auto& batch = history.get()[slot];
        checkBatch(batch,vessels,clock);
        if (batch.frames[batch.count-1].cycle < clock.cycles) submit(slot^1);
        for (int j=0; j<batch.count; ++j) {
            const auto& frame = batch.frames[j];
            ++clock.step;
            clock.tstart = frame.time;
            clock.dt = frame.dt;
            clock.cycle = frame.cycle;
            ++heart.counter;
            std::copy_n(frame.y,Heart::numSol,heart.yRK4);
            heart.Q0 = frame.y[4];
            heart.p_lv_current = frame.pressure;
            const double t = frame.time-frame.dt;
            heart.p_lv_avg = (heart.p_lv_avg*t+.5*frame.dt*(frame.pressure+heart.p_lv_pre))/(t+frame.dt);
            heart.p_lv_pre = frame.pressure;
            if (frame.sample>=0 && count) {
                if (static_cast<std::size_t>(frame.sample)>=slots)
                    throw std::runtime_error("Invalid CUDA sample index");
                unpack(output,result.get()+(slot*slots+frame.sample)*count);
            }
            writeStep(frame.sample>=0);
        }
    }
    // Leave the public vessel and heart state ready for inspection.
    stream.read(&state,run.state,1);
    stream.read(outlets.data(),run.terminals,outlets.size());
    stream.read(hostReports.get(),f.reports,vessels.size());
    stream.read(hostBoundary.get(),f.boundary,vessels.size());
    stepped = true;
    download(true);
    for (std::size_t k=0; k<vessels.size(); ++k) {
        auto& v = *vessels[k];
        const auto& b = hostBoundary.get()[k];
        v.A0Star = b.al; v.Q0Star = b.ql; v.AMStar = b.ar; v.QMStar = b.qr;
        v.maxCharacteristicSpeed = std::bit_cast<double>(hostReports.get()[k].maxSpeedBits);
    }
    for (const auto& w : outlets) vessels[w.end.vessel]->Pc = w.pc;
    heart.P0 = state.p0;
    std::copy_n(state.k,Heart::numSol,heart.kRK4);
    std::copy_n(state.derivative,Heart::numSol,heart.dydt);
    return true;
#endif
}
} // namespace

std::unique_ptr<DeviceStepper> makeCudaStepper(const std::vector<Artery*>& vessels, NetworkStorage& storage) {
    return std::make_unique<CudaStepper>(vessels, storage);
}
} // namespace eon::cardio1d
