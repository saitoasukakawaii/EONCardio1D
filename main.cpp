/****************************************************************************/
/*                                                                          */
/*  Program: HEART-TFBLAB                                                   */
/*  Version: 1.0                                                            */
/*  Date: 2025.07.18                                                        */
/*                                                                          */
/*  Primary Authors: Ying He                                                */
/*  Email: heying@dlut.edu.cn                                               */
/*  Key Contributers: Huimin Chen                                           */
/*  Email: hkchm1997@gmail.com                                              */
/*  Institute: Dalian University of Technology,                             */
/*             Dalian City, Liaoning Province, P.R.C.                       */
/*                                                                          */
/*  The program read configuration from yaml file and predict the flow and  */
/*  pressure in arteries by finite volume method.                           */
/*  support:                                                                */
/*           1. 0D heart model and physiological profile impose on inlet;   */
/*           2. windkessel, reflection, resistance and small structure tree */
/*              impose on outlet.                                           */
/*                                                                          */
/****************************************************************************/
#include <algorithm>
#include <chrono>
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <cmdline.h>
#include <yaml-cpp/yaml.h>
#include <ArteryNode.h>
#include <checkInfo.h>
#include <main.h>
#include <heartModel.h>
#include <tuneWK.h>
#include "VesselPlan.h"
#include "eoncardio1d/ShockNetwork.hpp"
#include "eoncardio1d/Dissection.hpp"
#include "eoncardio1d/Kroon.hpp"
#include "eoncardio1d/Reymond.hpp"
#include "eoncardio1d/DissectionNetwork.hpp"
#include "eoncardio1d/CuffDriver.hpp"
#include "eoncardio1d/OutletDriver.hpp"
#include "eoncardio1d/JunctionDriver.hpp"
#include "ConfigValue.h"
#include "RunOutput.h"
#include <set>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
TimeInfo readDuration(const YAML::Node& solver) {
    TimeInfo time{};
    time.Period = configValue(solver, "Period", 1.0, "solver");
    time.CFL = configValue(solver, "Ccfl", 0.9, "solver");
    time.cycles = configValue(solver, "cycles", 4, "solver");
    if (time.cycles < 1 || !std::isfinite(time.Period) || time.Period <= 0.0 ||
        !std::isfinite(time.CFL) || time.CFL <= 0.0 || time.CFL > 1.0)
        throw std::invalid_argument("Check solver Period, cycles and Ccfl");

    time.outputCycles = configValue(solver, "outputCycles", time.cycles - 1, "solver");
    time.outputNstep = configValue(solver, "OUTPUTNSTEP", 1000, "solver");
    time.FinalTime = time.cycles * time.Period;
    if (!std::isfinite(time.FinalTime) || time.outputNstep <= 0 ||
        time.outputCycles < 0 || time.outputCycles >= time.cycles)
        throw std::invalid_argument("Check duration, outputCycles and OUTPUTNSTEP");

    return time;
}

void setFixedStep(TimeInfo& time, double cap) {
    if (!(cap>0.) || !std::isfinite(cap)) throw std::invalid_argument("dt must be positive and finite");
    // A decimal ratio such as 0.0003/0.0001 may be one ulp below 3.
    // Keep exact period closure and never enlarge a requested step to
    // reach the endpoint in fewer steps (apart from roundoff at integers).
    const double ratio=time.Period/cap;
    if (!std::isfinite(ratio)) throw std::invalid_argument("Invalid Period / dt");
    const double nearest=std::round(ratio);
    const double tolerance=8.*std::numeric_limits<double>::epsilon()*ratio;
    const double count=std::max(1.,std::abs(ratio-nearest)<=tolerance?nearest:std::ceil(ratio));
    if (count>INT_MAX) throw std::invalid_argument("Invalid Period / dt");
    time.tmstps=static_cast<int>(count);
    time.dt=time.Period/count;
    if (!(time.dt>0.)) throw std::invalid_argument("Invalid time step");
}

TimeInfo readTimeInfo(const YAML::Node& solver) {
    auto time = readDuration(solver);
    if (solver["nsteps"] && solver["dt"])
        throw std::invalid_argument("choose dt or nsteps");
    if (solver["dt"]) {
        setFixedStep(time,configValue(solver,"dt",0.,"solver"));
    } else {
        // With no prescribed step the CFL controller supplies the first
        // actual dt. No implicit fixed grid is needed for adaptive runs.
        time.tmstps=configValue(solver,"nsteps",1,"solver");
        if (time.tmstps<=0) throw std::invalid_argument("nsteps must be positive");
        time.dt=time.Period/time.tmstps;
        if (!(time.dt>0.)) throw std::invalid_argument("Invalid time step");
    }
    return time;
}

int validateNetwork(const YAML::Node& network) {
    if (!network.IsSequence() || network.size() == 0 || network.size() > INT_MAX / 2)
        throw std::invalid_argument("Expected a nonempty vessel network");
    const int count = static_cast<int>(network.size());
    std::set<std::string> labels;
    for (const auto& entry : network) {
        const auto label = entry["label"].as<std::string>();
        if (label.empty() || label.find_first_of("/\\") != std::string::npos ||
            label.find('\0') != std::string::npos || !labels.insert(label).second)
            throw std::invalid_argument("Invalid or duplicate vessel label: " + label);
        for (const char* key : {"sn", "tn"}) {
            const int id = entry[key].as<int>();
            if (id < 1 || id > 2 * count)
                throw std::invalid_argument("Invalid node ID in " + entry["label"].as<std::string>());
        }
    }
    return count;
}

void configureThreads(const YAML::Node& config, int vesselCount) {
    const auto solverThreads = config["solver"]["OMP_NUM_THREADS"];
    const auto setting = solverThreads ? solverThreads : config["OMP_NUM_THREADS"];
    const int requested = setting ? setting.as<int>(0) : 0;
    if (setting && requested <= 0)
        throw std::invalid_argument("OMP_NUM_THREADS must be a positive integer");

#ifdef _OPENMP
    const int threads = setting ? requested : omp_get_max_threads();
    int limit = std::min(threads, vesselCount);
#if _OPENMP >= 200805
    limit = std::min(limit, omp_get_thread_limit());
#else
    // MSVC's OpenMP 2 runtime has no omp_get_thread_limit().
    if (const char* value = std::getenv("OMP_THREAD_LIMIT")) {
        int bound = 0;
        const auto end = value + std::strlen(value);
        const auto parsed = std::from_chars(value, end, bound);
        if (parsed.ec == std::errc{} && parsed.ptr == end && bound > 0)
            limit = std::min(limit, bound);
    }
#endif
    if (setting) omp_set_dynamic(0);
    omp_set_num_threads(limit);
    std::cout << "OpenMP threads: requested=" << threads
              << ", max=" << omp_get_max_threads()
              << ", source=" << (solverThreads ? "solver.OMP_NUM_THREADS" :
                                  setting ? "OMP_NUM_THREADS" : "runtime") << '\n';
#else
    if (requested > 1)
        std::cerr << "OpenMP disabled: OMP_NUM_THREADS=" << requested
                  << " requested, running with one thread\n";
#endif
}
} // namespace

int main(int argc, char *argv[]) try {
    // Start timer
    auto start = std::chrono::steady_clock::now();

    // create a cmd parser
    cmdline::parser cmdlineParser;
    cmdlineParser.add<std::string>("input", 'i', "configuration file for input", false, "input/cca.yaml");
    cmdlineParser.add<std::string>("regulation", 0, "override peripheral regulation (on or off)", false, "off");
    cmdlineParser.add<std::string>("backend", 0, "override solver.backend (cpu or cuda)", false, "cpu");

    cmdlineParser.add("verbose", '\0', "verbose to print more log");
    cmdlineParser.add("help", 0, "print this message");
    cmdlineParser.add("gen", 'g', "generate template configuration file: input/template.yaml");

    // read cmd args
    bool cmdok= cmdlineParser.parse(argc, argv);
    cmdlineParser.parse_check(argc, argv);
    if ( argc==1 || cmdlineParser.exist("help") ){
        std::cout << cmdlineParser.usage();
        return 0;
    }

    if ( !cmdok ){
        std::cerr << cmdlineParser.error() << "\n" << cmdlineParser.usage();
        return EXIT_FAILURE;
    }

    if ( cmdlineParser.exist("gen") ){
        std::string templateName = "template.yaml";
        genTemplateYaml(templateName);
        return 0;
    }


    // use flag values
    std::cout << "The input file is: " << cmdlineParser.get<std::string>("input") << std::endl;
    std::cout << "Whether verbose? " << cmdlineParser.exist("verbose") << std::endl;

    YAML::Node config = YAML::LoadFile(cmdlineParser.get<std::string>("input"));
    if (cmdlineParser.exist("regulation"))
        eon::cardio1d::regulation::overrideSwitch(config, cmdlineParser.get<std::string>("regulation"));

    std::string projectName;
    projectName = config["project_name"].as<std::string>("default");
    std::cout << "This project name is: '" << projectName << "'." << std::endl;

    std::string testCase;
    testCase = config["testCase"].as<std::string>("default");

    const auto solverConfig = config["solver"];
    const auto network = config["network"];
    if (!solverConfig.IsMap()) throw std::invalid_argument("Expected solver mapping");
    if (cmdlineParser.exist("backend"))
        config["solver"]["backend"] = cmdlineParser.get<std::string>("backend");
    const auto scheme = solverConfig["scheme"].as<std::string>("legacy");
    const auto backend = configValue(solverConfig, "backend", std::string("cpu"), "solver");
    if (backend != "cpu" && backend != "cuda")
        throw std::invalid_argument("solver.backend must be cpu or cuda");
    if (backend == "cuda" && scheme != "legacy")
        throw std::invalid_argument("CUDA requires solver.scheme: legacy");
    const bool cycleDiagnostics=configValue(solverConfig,"cycle_diagnostics",false,"solver");
    if (cycleDiagnostics && (scheme!="legacy" || testCase!="default"))
        throw std::invalid_argument("solver.cycle_diagnostics requires the default legacy run");
    if ((solverConfig["momentum_profile"] || (solverConfig["wall_friction"] && scheme!="dissection")) &&
        scheme!="legacy")
        throw std::invalid_argument("solver.momentum_profile and wall_friction require the legacy arterial solver"
                                    " except for dissection wall_friction");
    if (scheme=="reymond") return eon::cardio1d::reymond::run(config);
    if (config["reymond"]) throw std::invalid_argument("reymond requires solver.scheme: reymond");
    if (scheme=="kroon") return eon::cardio1d::kroon::run(config);
    if (config["kroon"]) throw std::invalid_argument("kroon requires solver.scheme: kroon");
    if (scheme=="dissection") {
        const auto definition=config["dissection"];
        if (network.size()!=2 || (definition && (definition["pairs"] || definition["taps"]))) {
            const auto source=std::filesystem::path(cmdlineParser.get<std::string>("input"));
            eon::cardio1d::dissection::Network graph(config,source.parent_path());
            graph.run(configValue(config,"outputDir",std::string("results-dissection"),"case"));
            return 0;
        }
        // Paired segments use an adaptive step cap and distinct positive
        // endpoint IDs. Neither the fixed-step nor dense node layout applies.
        return eon::cardio1d::dissection::run(config,readDuration(solverConfig));
    }
    if (solverConfig["outputSamples"])
        throw std::invalid_argument("solver.outputSamples requires solver.scheme: dissection");
    TimeInfo timeInfo = readTimeInfo(solverConfig);
    const int lenNetWork = validateNetwork(network);
    if (config["dissection"])
        throw std::invalid_argument("dissection requires solver.scheme: dissection");
    if (config["venousValves"]) throw std::invalid_argument("venousValves require the CoupledNetwork library driver");
    for (const auto& entry : network) {
        if (entry["inlet"].as<std::string>("") == "external" ||
            entry["outletType"].as<std::string>("") == "external")
            throw std::invalid_argument("external ports require the CoupledNetwork library driver");
    }
    configureThreads(config, lenNetWork);
    if(auto method=eon::cardio1d::shockfv::options(config))
        return eon::cardio1d::shockfv::run(config,timeInfo,*method);

    const auto precision = configValue(solverConfig,"output_precision",std::string("fixed10"),"solver");
    if (precision!="fixed10" && precision!="roundtrip")
        throw std::invalid_argument("solver.output_precision must be fixed10 or roundtrip");
    const bool roundTrip = precision=="roundtrip";
#ifdef USE_ADIOS2
    if (roundTrip) throw std::invalid_argument("solver.output_precision requires ordinary text output");
#endif
    const bool sampleCycleEnd = configValue(solverConfig,"output_cycle_end",false,"solver");

    Options option{};
    option.tuneWK = config["tuneWindKessel"].IsDefined();
    option.fixDt = solverConfig["nsteps"] || solverConfig["dt"];
    PressurizationOptions pressurizationOption{};
    initialPressurization(config, option, pressurizationOption);
    if (option.tuneWK) {
#ifdef USE_TRANSPORT
        throw std::invalid_argument("Disable USE_TRANSPORT for Windkessel tuning");
#endif
        if (option.Pressurization || testCase != "default")
            throw std::invalid_argument("tuneWK requires a standard run without Pressurization");
    }

    const auto dirName = config["outputDir"].as<std::string>("results/");
    if (option.tuneWK && (projectName.empty() || projectName.find_first_of("/\\") != std::string::npos ||
                          projectName.find('\0') != std::string::npos))
        throw std::invalid_argument("Invalid project_name for tuned YAML");

    std::vector<NetNode> NetNodeLists;
    makeTopology(network, NetNodeLists);
    setInletOutletType(network, NetNodeLists, option, /*hasOutletDriver=*/true);
    // Both periodic ST and the singleTree convolution require a fixed
    // lattice. Preserve the historical 10 us target for unspecified steps.
    if (option.fixDt && !solverConfig["nsteps"] && !solverConfig["dt"])
        setFixedStep(timeInfo,1.e-5);
    setJunctionsType(config, NetNodeLists);
    for (const auto& node : NetNodeLists) {
        if (node.profileData.empty() || node.profileData[0].size() < 2) continue;
        const auto& t = node.profileData[0];
        if (t.front() != 0.0 || *std::min_element(t.begin(), t.end()) < 0.0 ||
            *std::max_element(t.begin(), t.end()) > timeInfo.Period * (1.0 + 1.e-12))
            throw std::invalid_argument("Inlet times must start at zero and lie within solver.Period");
    }
    RunFiles files;
    const auto logs = files.stage(".");
    if (!checkVessels(config, NetNodeLists, (logs / "vesselInfo.log").string()))
        throw std::invalid_argument("Invalid vessel configuration");

    VesselPlan plan(config);
    if (plan.accelerator())
        std::cout << "Backend: cuda (" << plan.accelerator()->description() << ")\n";
    else
        std::cout << "Backend: cpu\n";
    const auto& view = plan.view();
    auto** artery = plan.data();
    eon::cardio1d::CuffDriver cuff(config,view);
    if (cuff.enabled() && (option.parameterModel || option.useSST ||
                           timeInfo.FinalTime < cuff.protocol().end()))
        throw std::invalid_argument("Cuff needs an ordinary run through release without heart or ST boundaries");
    for (const auto& node : NetNodeLists) {
        // Check every profile knot before any OpenMP boundary solve, even
        // when a time step would skip the invalid part of the waveform.
        if (node.boundaryType == NodeBase::PRESSURE || node.boundaryType == NodeBase::AREA) {
            auto& v = *artery[node.daughterArteries.front()];
            for (double value : node.profileData[1]) {
                const double area = node.boundaryType == NodeBase::AREA ? value :
                    v.getAfromP(value, v.A0Interface.front(), v.betaInterface.front(),
                                v.Pext.front(), v.Pdiastole);
                if (!(area > 0.) || !std::isfinite(area))
                    throw std::invalid_argument(v.name + ": invalid inlet area or pressure outside tube-law branch");
            }
        }
        if (node.boundaryType == NodeBase::STENOSIS &&
            (artery[node.fatherArteries[0]]->isVein() || artery[node.daughterArteries[0]]->isVein()))
            throw std::invalid_argument("The stenosis model requires arterial segments on both sides");
    }
    initialOutlet(network, artery, NetNodeLists, timeInfo);
    eon::cardio1d::jrs::Driver junctions(config,view,NetNodeLists);
    if (junctions.enabled() && view.front()->womersley)
        throw std::invalid_argument("Womersley momentum requires characteristic junctions without JRS");
    eon::cardio1d::jrs::Diagnostics jrs;
    if (junctions.enabled() && (option.parameterModel || option.tuneWK || testCase!="default"))
        throw std::invalid_argument("JRS requires ordinary network stepping");
#ifndef USE_ADIOS2
    const auto results = files.stage(dirName);
    VesselOutput output(config, view, results, roundTrip);
    for (auto* v : view) v->dirName = results.string() + "/";
#else
    const std::filesystem::path results(dirName);
#endif
    plan.beginDeviceWindow(option.fixDt, timeInfo.CFL);
    if (option.tuneWK)
        tuneWK(config, artery, NetNodeLists, timeInfo, plan, logs);

#ifdef USE_ADIOS2
    std::filesystem::create_directories(results);
    for (auto* v : view) v->openAdios();
#endif
    eon::cardio1d::OutletDriver outlets(config, NetNodeLists, view, timeInfo, results);
    if ((testCase=="test1" || testCase=="test2" || testCase=="test3") &&
        (outlets.hasNative() || eon::cardio1d::regulation::settings(config["regulation"]).enabled))
        throw std::invalid_argument("test1/2/3 override outlet fluxes and cannot run peripheral regulation");
    CuffOutput cuffOutput;
    eon::cardio1d::CuffWindow cuffWindow;
    auto* monitor=cuff.monitored()?&cuffWindow:nullptr;
    if (monitor) {
        cuffOutput.open(results);
        cuff.beginWindow(*monitor);
    }
    std::ofstream cuffLog;
    double maxCuffResidual = 0;
    if (cuff.enabled()) {
        cuffLog.exceptions(std::ios::badbit | std::ios::failbit);
        cuffLog.open(results / "cuff.csv");
        cuffLog << "time_s,command_mmhg,cuff_mmhg,displacement_ml,max_volume_residual_ml\n" << std::setprecision(17);
    }
    std::vector<int> stOutlets;
    if (option.useSST) {
        initialSTOutputAll(artery, NetNodeLists, roundTrip);
        for (const auto& node : NetNodeLists)
            if (node.boundaryType == NodeBase::STRUCTURETREE)
                stOutlets.push_back(node.fatherArteries[0]);
    }
    std::unique_ptr<Heart> heart0D;
    if (option.parameterModel) {
        heart0D = std::make_unique<Heart>(config, timeInfo.Period);
        heart0D->dirName = results.string() + "/";
        heart0D->initialOutput();
    }

#ifndef USE_ADIOS2
    if (heart0D && plan.accelerator()) {
        const bool eligible = testCase == "default" && !option.Pressurization &&
            !outlets.requiresHostStep() && !option.useSST && !option.tuneWK && !cuff.enabled() && !junctions.enabled() &&
            !cycleDiagnostics && !sampleCycleEnd && !output.needsFaces() &&
            configValue(solverConfig, "cudaHeartTree", true, "solver");
        const bool finished = eligible && plan.runDeviceHeart(NetNodeLists, *heart0D, timeInfo,
            option.fixDt, [&](bool sample) {
                if ((timeInfo.step-1) % 1000 == 0)
                    std::cout << "current dt is: " << timeInfo.dt << ", time: " << timeInfo.tstart << "\n";
                if (sample) output.sample(view, timeInfo);
                heart0D->printHeart(timeInfo.tstart);
            });
        if (!finished) std::cout << "CUDA heart path: hybrid\n";
    }
#endif
    std::unique_ptr<CycleOutput> cycleOutput;
    if (cycleDiagnostics) {
        if (option.tuneWK) plan.sampleDevice();
        cycleOutput = std::make_unique<CycleOutput>(view,files.stage(dirName));
    }
    const bool ordinary = !option.parameterModel && testCase == "default";
    while (timeInfo.cycle < timeInfo.cycles) {
        const bool complete = plan.advanceClock(timeInfo, option.fixDt);
        if ((timeInfo.step-1) % 1000 == 0)
            std::cout << "current dt is: " << timeInfo.dt << ", time: " << timeInfo.tstart << "\n";

        if (option.Pressurization && timeInfo.tstart > pressurizationOption.Tpstart)
            pressurizationSolver(artery, lenNetWork, pressurizationOption, timeInfo.tstart);

        if (junctions.enabled()) {
            if (cuff.enabled()) cuff.apply(timeInfo.tstart - 0.5*timeInfo.dt);
            plan.advanceOneStepChecked(timeInfo.dt, [&] {
                solveNodesInTeam(artery,NetNodeLists,timeInfo,{},true);
                outlets.solve(timeInfo.dt);
                junctions.advance(timeInfo.dt,jrs,timeInfo.tstart-.5*timeInfo.dt,monitor);
            });
            plan.validateState(timeInfo);
            if (cuff.enabled()) maxCuffResidual = std::max(maxCuffResidual,cuff.recordBalance(timeInfo.dt));
        } else if (ordinary && !outlets.hasNative()) {
            plan.advanceOneStep(timeInfo, NetNodeLists);
        } else {
            plan.advanceOneStep(timeInfo.dt, [&] {
                if (testCase == "test1") {
                    const double A0_ref = 3.1353e-4;
                    artery[0]->A0Star = 1.0228 * 2 * A0_ref;
                    artery[0]->Q0Star = 0.0;
                    artery[0]->AMStar = 0.9977 * A0_ref;
                    artery[0]->QMStar = 0.0;
                } else if (testCase != "test2" && testCase != "test3") {
                    plan.solveBoundaryNodes(NetNodeLists, timeInfo);
                    outlets.solve(timeInfo.dt);
                }
                if (option.parameterModel)
                    solveHeartModel(artery, NetNodeLists, heart0D.get(), timeInfo);
            });
            plan.validateState(timeInfo);
        }

        outlets.accept(timeInfo);
        const bool fullSample = cycleOutput && complete;
        if (fullSample) plan.sampleDevice();
        if (cycleOutput) cycleOutput->add(view,timeInfo,complete);
        const double cuffPressure = cuff.enabled() ? cuff.apply(timeInfo.tstart) : 0.;
        if (monitor) {
            cuff.sampleWindow(*monitor,timeInfo.tstart,timeInfo.dt);
            // Cover the entire transient, including any incomplete final interval.
            if (timeInfo.step%timeInfo.outputNstep==0 || timeInfo.cycle==timeInfo.cycles) {
                cuffOutput.write(*monitor,timeInfo.tstart,cuffPressure);
                cuff.beginWindow(*monitor);
            }
        }
        // In endpoint mode, a completed step belongs to the preceding cycle.
        const int sampledCycle = timeInfo.cycle - int(complete && sampleCycleEnd);
        const bool sample = sampledCycle >= timeInfo.outputCycles &&
            (timeInfo.step % timeInfo.outputNstep == 0 || (sampleCycleEnd && complete));
        if (sample && !fullSample) plan.sampleOutput();
        if (complete && timeInfo.cycle < timeInfo.cycles && view.front()->trackC0D)
            for (auto* v : view) v->updateC0D();
        if (sample) {
            if (cuff.enabled())
                cuffLog << timeInfo.tstart << ',' << cuff.protocol().command(timeInfo.tstart)
                        << ',' << cuffPressure << ',' << cuff.displacement() << ',' << maxCuffResidual << '\n';
#ifndef USE_ADIOS2
            output.sample(view, timeInfo);
#else
            for (auto* v : view) {
                v->sampleDerived(timeInfo.dt);
                v->printResults(timeInfo.tstart);
            }
#endif
        }
        for (int i : stOutlets) artery[i]->writeST(timeInfo);
        if (heart0D) heart0D->printHeart(timeInfo.tstart);
    }

    for (int i : stOutlets) {
        auto& file = artery[i]->tree->output;
        file.close();
        if (!file) throw std::runtime_error("Failed to write structure tree results");
    }
    if (heart0D) {
        heart0D->outfile.close();
        if (!heart0D->outfile) throw std::runtime_error("Failed to write heart results");
    }
#ifndef USE_ADIOS2
    output.finish();
#endif
    if (cycleOutput) cycleOutput->finish();
    if (cuff.enabled()) cuffLog.close();
    outlets.finish();
    if (monitor) cuffOutput.finish();
    if (junctions.enabled()) {
        std::ofstream report;
        report.exceptions(std::ios::badbit | std::ios::failbit);
        report.open(results / "junctions.csv");
        report << "solves,shocks,fans,sonic,incident,supercritical,max_index,max_mass_error_m3_s,loss_J,constraint_J,two_incoming,two_outgoing\n"
               << std::setprecision(17) << jrs.solves << ',' << jrs.shocks << ',' << jrs.fans
               << ',' << jrs.sonic << ',' << jrs.incident << ',' << jrs.supercritical
               << ',' << jrs.maxIndex << ',' << jrs.maxImbalance << ',' << jrs.dissipatedWork
               << ',' << jrs.constraintWork << ',' << jrs.twoIncoming << ',' << jrs.twoOutgoing << '\n';
        report.close();
    }
    files.publish();
    std::cout << "Completed " << timeInfo.step << " steps at t=" << std::setprecision(17)
              << timeInfo.tstart << '\n';
    // Stop timer
    auto end = std::chrono::steady_clock::now();

    // Calculate duration
    std::chrono::duration<double> duration = end - start;
    std::cout << "The program execution time: " << duration.count() << " seconds" << std::endl;


    std::cout << "program ok!" << std::endl;
    return 0;
} catch (const std::exception& e) {
    std::cerr << "Simulation failed: " << e.what() << '\n';
    return EXIT_FAILURE;
}
