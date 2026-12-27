//
// Copyright (c) Ying He, Huimin Chen, TFBLAB group, 
//               Dalian University of Technology.
//
// All Rights Reserved.
//
//
//
//--------------------------------------------------------------------
//
//     Header for artery class.
//     
//     
//--------------------------------------------------------------------


#include <cassert>
#include <climits>
#include <limits>
#include "ConfigValue.h"
#include "KelvinVoigt.h"
#include "eoncardio1d/CharacteristicReconstruction.hpp"
#include "LegacyTree.h"
#include <mutex>
#ifndef EON_NO_LEGACY_SST
extern "C" void impedance_init_driver_(int*, int*);
extern "C" void impedance_close_driver_();
extern "C" void impedance_spectrum_driver_(int* n, double* period, double* alpha, double* beta,
    double* f1, double* f2, double* f3, double* rho, double* mu, double* root, double* cutoff,
    double* y, double* lr, double* fr2, double* q, double* g, double* terminal, double* spectrum);
#endif
#include <Artery.h>
#if defined(HREATS_HLL_ALGEBRA) || defined(HREATS_HLL_SIMD)
#include "HllFlux.h"
#endif
namespace wm = eon::cardio1d::womersley;


VesselMesh Artery::readMesh(const YAML::Node& node) {
    const auto invalid = [&](const char *what) {
        throw std::invalid_argument(node["label"].as<std::string>("unnamed") + ": " + what);
    };
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.0; };
    const auto checkCells = [&](int cells) {
        int minimum = (node["viscoelastic"].as<bool>(false) || node["phi_visco"]) ? 2 : 1;
#ifdef USE_TRANSPORT
        minimum = 2;
#endif
        if (cells < minimum || cells >= INT_MAX) invalid("invalid M for enabled model");
    };

    int M;
    double Length, dx;
    if ( node["xLists"] && node["RLists"] )
    {
        YAML::Node xListsNode = node["xLists"];
        YAML::Node RListsNode = node["RLists"];
        if (xListsNode.size() != RListsNode.size()) invalid("xLists and RLists must have the same length");
        if (!xListsNode.IsSequence() || !RListsNode.IsSequence() ||
            xListsNode.size() < 2 || xListsNode.size() > INT_MAX)
            invalid("invalid xLists/RLists length");
        M = static_cast<int>(xListsNode.size()) - 1;
        checkCells(M);
        for (int j = 0; j <= M; ++j) {
            const double x = xListsNode[j].as<double>();
            if (!std::isfinite(x) || !positive(RListsNode[j].as<double>()) ||
                (j > 0 && x <= xListsNode[j-1].as<double>()))
                invalid("invalid geometry");
        }

        const double start = xListsNode[0].as<double>();
        Length = xListsNode[M].as<double>() - start;
        dx = Length / M;
        if (!positive(Length) || !positive(dx)) invalid("invalid mesh extent");
        const auto consistent = [](double a, double b) {
            return std::isfinite(a) && std::abs(a-b) <= 1.e-9*b;
        };
        if ((node["M"] && node["M"].as<int>() != M) ||
            (node["L"] && !consistent(node["L"].as<double>(), Length)) ||
            (node["dx"] && !consistent(node["dx"].as<double>(), dx)))
            invalid("M, L or dx conflicts with xLists");
        for (int j = 0; j < M; ++j) {
            if (!consistent(xListsNode[j+1].as<double>() - xListsNode[j].as<double>(), dx))
                invalid("nonuniform xLists unsupported by the uniform-grid solver");
        }
    } else if (!node["xLists"] && !node["RLists"]) {
        Length = node["L"].as<double>();
        if (!positive(Length)) invalid("invalid L");
        if (node["M"]) {
            M = node["M"].as<int>();
            checkCells(M);
            dx = Length / M;
            if (!positive(dx)) invalid("invalid cell length");
        } else {
            const double target = configValue(node, "dx", 0.001, node["label"].as<std::string>());
            if (!positive(target)) invalid("invalid dx");
            const double n = Length / target;
            if (!positive(n) || n >= INT_MAX) invalid("invalid L/dx");
            // A decimal ratio such as 0.14/0.001 may be just above an integer.
            const double nearest = std::round(n);
            const double tol = 16 * std::numeric_limits<double>::epsilon() * n;
            M = static_cast<int>(std::abs(n-nearest) <= tol ? nearest : std::ceil(n));
            checkCells(M);
            dx = Length / M;
            if (!positive(dx)) invalid("invalid cell length");
        }
    } else {
        throw std::invalid_argument(node["label"].as<std::string>("unnamed") +
                                    ": xLists and RLists must be given together");
    }
    return {M, Length, dx};
}

Artery::Artery(const YAML::Node& config, const YAML::Node& node,
               NetworkStorage& storage, std::size_t id, GeometryWorkspace& geometry) {
    const auto& mesh = storage.mesh(id);
    M = mesh.M;
    Length = mesh.length;
    dx = mesh.dx;
    using Cell = NetworkStorage::Cell;
    using Face = NetworkStorage::Face;
    Pext = storage.field(id, Cell::Pext);
    Aold = storage.field(id, Cell::Aold);
    Qold = storage.field(id, Cell::Qold);
    U = storage.field(id, Cell::U);
    P = storage.field(id, Cell::P);
    c = storage.field(id, Cell::c);
    WSS = storage.field(id, Cell::WSS);
    deltaA = storage.field(id, Cell::deltaA);
    deltaQ = storage.field(id, Cell::deltaQ);
    cellAl_hat = storage.field(id, Cell::cellAl_hat);
    cellAr_hat = storage.field(id, Cell::cellAr_hat);
    cellQl_hat = storage.field(id, Cell::cellQl_hat);
    cellQr_hat = storage.field(id, Cell::cellQr_hat);

    // Keep write access to geometry local to initialization.
    const auto initialize = [&](std::span<const double>& view, auto field) {
        auto values = storage.field(id, field);
        view = values;
        return values;
    };
    auto initX0 = initialize(x0, Cell::x0);
    auto R0 = std::span(geometry.radius).first(M);
    auto radius_slope = std::span(geometry.slope).first(M);
    auto h0 = std::span(geometry.thickness).first(M);
    auto dh0dx = std::span(geometry.thicknessDx).first(M);
    auto initA0 = initialize(A0, Cell::A0);
    auto initBeta = initialize(beta, Cell::beta);
    auto initDbetadx = initialize(dbetadx, Cell::dbetadx);
    auto initDbetaDivideSqrtA0dx = initialize(dbetaDivideSqrtA0dx, Cell::dbetaDivideSqrtA0dx);
    auto initXInterface = initialize(xInterface, Face::xInterface);
    auto R0Interface = std::span(geometry.faceRadius).first(M + 1);
    auto radius_slopeInterface = std::span(geometry.faceSlope).first(M + 1);
    auto h0Interface = std::span(geometry.faceThickness).first(M + 1);
    auto dh0Interfacedx = std::span(geometry.faceThicknessDx).first(M + 1);
    auto initA0Interface = initialize(A0Interface, Face::A0Interface);
    auto AinitInterface = std::span(geometry.faceArea).first(M + 1);
    auto initC0Interface = initialize(c0Interface, Face::c0Interface);
    auto initBetaInterface = initialize(betaInterface, Face::betaInterface);
    auto initDbetadxInterface = initialize(dbetadxInterface, Face::dbetadxInterface);
    auto initDbetaDivideSqrtA0dxInterface = initialize(dbetaDivideSqrtA0dxInterface, Face::dbetaDivideSqrtA0dxInterface);

    const YAML::Node &bloodMaterial = config["blood"];
    const YAML::Node &solverConfig = config["solver"];
    const auto invalid = [&](const char *what) {
        throw std::invalid_argument(node["label"].as<std::string>("unnamed") + ": " + what);
    };
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.0; };
    rho = bloodMaterial["rho"] ? bloodMaterial["rho"].as<double>() : 1060.;
    mu = bloodMaterial["mu"] ? bloodMaterial["mu"].as<double>() : 4.0e-3;
    sigma = bloodMaterial["sigma"] ? bloodMaterial["sigma"].as<double>() : 0.5;
    double gamma_profile = node["gamma_profile"] ? node["gamma_profile"].as<double>() : 9.;
    if (!positive(rho) || !std::isfinite(mu) || mu < 0.0 || !std::isfinite(sigma) ||
        std::abs(sigma) >= 1.0) invalid("invalid blood or wall parameters");
    Cf = -2*(gamma_profile+2)*M_PI*mu/rho;
    WSS_Coef = (gamma_profile+2)*mu;

    if (!node["radiusType"])
    {
        rType = radiusType::LINEAR;
    }else
    {
        std::string rTypeStr = node["radiusType"].as<std::string>();
        if (rTypeStr=="LINEAR" || rTypeStr=="linear")
        {
            rType = radiusType::LINEAR;
        }
        else if (rTypeStr=="LINEAR_AREA" || rTypeStr=="linear_area")
        {
            if (node["xLists"]) invalid("linear_area requires analytic geometry, not xLists/RLists");
            rType = radiusType::LINEAR_AREA;
        }
        else if (rTypeStr=="EXP" || rTypeStr=="exp" ||
                 rTypeStr=="EXPONENTIAL" || rTypeStr=="exponential")
        {
            rType = radiusType::EXPONENTIAL;
        }
        else invalid("unknown radiusType");
    }
    const auto kind = configValue(node, "vesselType", std::string("artery"),
                                  node["label"].as<std::string>());
    const auto referenceSpeed=node["reference_wave_speed"];
    if (referenceSpeed) {
        if ((kind!="artery" && kind!="ARTERY") || !referenceSpeed.IsMap() ||
            node["K"] || node["E"] || node["ff1"] || node["ff2"] || node["ff3"] ||
            node["k_tissue"] || node["h0"] || node["hR"] || node["hLists"] ||
            node["phi_visco"] || node["viscoelastic"].as<bool>(false))
            invalid("reference_wave_speed requires an elastic artery without a second stiffness or thickness law");
        for (const auto& field:referenceSpeed) {
            const auto key=field.first.as<std::string>();
            if (key!="speed" && key!="radius" && key!="exponent")
                invalid("unknown field in reference_wave_speed");
        }
        EType=StiffnessType::REFERENCE_SPEED;
    } else if (kind == "cuff") {
        EType = CUFF;
        if (!config["Cuff"] || !node["Pinit"] || node["inlet"] || node["outletType"] ||
            node["pressurization"] || node["wellBalancedArtery"] || node["stenosis"] ||
            node["viscoelastic"] || node["phi_visco"] || node["E"] || node["K"] ||
            node["ff1"] || node["ff2"] || node["ff3"] || node["k_tissue"] ||
            node["Pd"].as<double>(0.) != 0. || config["Pressurization"] ||
            config["tuneWindKessel"] || config["testCase"].as<std::string>("default")!="default")
            invalid("cuff requires an internal elastic segment with Cuff, Pinit and no other wall model");
#ifdef USE_TRANSPORT
        invalid("cuff does not support transport");
#endif
        cuff.wall = {node["a"].as<double>(), node["b"].as<double>(), node["transmission"].as<double>()};
        cuff.wall.validate();
    } else if (kind == "vein" || kind == "VEIN") {
        EType = StiffnessType::VENOUS;
        if (node["K"] && node["E"]) invalid("vein requires either K or E, not both");
        if (node["h0"] && node["hR"]) invalid("specify only one of h0 and hR");
        if (node["phi_visco"] && !node["h0"] && !node["hR"])
            invalid("venous phi_visco requires an explicit h0 or hR");
        if (!node["K"]) {
            if (!node["E"] || (!node["h0"] && !node["hR"]))
                invalid("vein requires K or E with h0 or hR");
            E = node["E"].as<double>();
            if (!positive(E)) invalid("invalid E");
        }
        if (node["ff1"] || node["ff2"] || node["ff3"] || node["k_tissue"])
            invalid("arterial stiffness parameters cannot be used for a vein");
        const auto test = config["testCase"].as<std::string>("default");
        if (test == "test1" || test == "test2" || test == "test3")
            invalid("legacy testCase overrides are incompatible with a vein");
    } else if (kind != "artery" && kind != "ARTERY") {
        invalid("vesselType must be artery, vein or cuff");
    } else if (node["K"]) {
        invalid("K requires vesselType: vein");
    } else if (!node["E"])
    {
        EType = StiffnessType::OLUFSEN;
        // Preserve the historical Olufsen default while respecting explicit geometry.
        if (!node["radiusType"]) rType = radiusType::EXPONENTIAL;
    }else
    {
        EType = StiffnessType::DEFAULT;
        E= node["E"].as<double>();
        if (!positive(E)) invalid("invalid E");
    }


    // The asymmetric legacy slopes skew the flat crest of small venous
    // pulses. Use a single limited slope for both faces of a venous cell.
    const auto reconstruction=node["reconstruction"].as<std::string>("legacy");
    mcReconstruction=reconstruction=="mc";
    cslReconstruction=reconstruction=="characteristic_csl";
    if (reconstruction!="legacy" && !mcReconstruction && !cslReconstruction)
        invalid("reconstruction must be legacy, mc or characteristic_csl");
#ifdef USE_TRANSPORT
    if (mcReconstruction || cslReconstruction) invalid("transport requires legacy reconstruction");
#else
    if (isVein() && !node["reconstruction"]) mcReconstruction=true;
#endif

    if (node["xLists"]) {
        const auto xListsNode = node["xLists"];
        const auto RListsNode = node["RLists"];
        for (int j = 0; j <= M; ++j) {
            initXInterface[j] = xListsNode[j].as<double>();
            R0Interface[j] = RListsNode[j].as<double>();
        }
        Rp = R0Interface.front();
        Rd = R0Interface.back();
        for (std::size_t i=0;i<M;++i) {
            initX0[i] = 0.5*(xInterface[i]+xInterface[i+1]);
            R0[i] = 0.5*(R0Interface[i]+R0Interface[i+1]);
            radius_slope[i] = (R0Interface[i+1]-R0Interface[i])/(xInterface[i+1]-xInterface[i]);
        }
        for (std::size_t i=1;i<M;++i) {
            radius_slopeInterface[i] = 0.5*(radius_slope[i-1]+radius_slope[i]);
        }
        radius_slopeInterface[0] = M == 1 ? radius_slope[0] : radius_slopeInterface[1];
        radius_slopeInterface[M] = radius_slopeInterface[M-1];
    } else {
        if (node["R0"]){
            Rp= node["R0"].as<double>();
            Rd= node["R0"].as<double>();

        }else{
            Rp= node["Rp"].as<double>();
            Rd= node["Rd"].as<double>();
        }
        if (!positive(Rp) || !positive(Rd)) invalid("invalid radius");
        for(size_t i=0;i<M;++i)
        {
            initX0[i] = 0.5*dx+dx*i;
        }
        for(size_t i=0;i<M+1;++i)
        {
            initXInterface[i] = (i == M) ? Length : dx*i;
        }

        // radius type to get dRdx and R
        switch (rType)
        {
        case radiusType::EXPONENTIAL:
            {
                for(size_t i=0;i<M;++i)
                {
                    R0[i] = getExpRadius(x0[i], Rp, Rd, Length);
                    radius_slope[i] = dR0ExpDx(x0[i], Rp, Rd, Length);
                }
                for(size_t i=0;i<M+1;++i)
                {

                    R0Interface[i] = getExpRadius(xInterface[i], Rp, Rd, Length);
                    radius_slopeInterface[i] = dR0ExpDx(xInterface[i], Rp, Rd, Length);
                }
                break;
            }
        case radiusType::LINEAR_AREA:
            {
                // STARFiSh cone geometry interpolates reference area. Sample the
                // same analytic profile and its derivative on both staggered grids.
                const double slope = (Rd-Rp)*(Rd+Rp)/(2.*Length);
                const auto sample = [&](double x, double& r, double& dr) {
                    r = std::sqrt(std::lerp(Rp*Rp, Rd*Rd, x/Length));
                    dr = slope/r;
                    if (!positive(r) || !std::isfinite(dr)) invalid("invalid linear_area geometry");
                };
                for (int i=0;i<M;++i) sample(x0[i], R0[i], radius_slope[i]);
                for (int i=0;i<=M;++i) sample(xInterface[i], R0Interface[i], radius_slopeInterface[i]);
                break;
            }
        default: // radiusType::LINEAR
            {
                double radius_slope_tmp = (Rd-Rp)/Length; // need be change
                for(size_t i=0;i<M;++i)
                {
                    R0[i] = getLinearRadius(x0[i], Rp, radius_slope_tmp);
                    radius_slope[i] = radius_slope_tmp;
                }
                for(size_t i=0;i<M+1;++i)
                {
                    R0Interface[i] = getLinearRadius(xInterface[i], Rp, radius_slope_tmp);
                    radius_slopeInterface[i] = radius_slope_tmp;
                }
                break;
            }
        }// end radius type to get dRdx and R
    }

    Pdiastole = configValue(node, "Pd", 0.0, node["label"].as<std::string>());
    Pext0 = configValue(node, "Pext", 0.0, node["label"].as<std::string>());
    const double initialP = configValue(node, "Pinit", Pext0, node["label"].as<std::string>());
    if (isVein() && Pdiastole != 0.0) invalid("vein requires Pd=0, use Pext and Pinit in Pa");
    if (!std::isfinite(Pext0) || !std::isfinite(initialP) || !std::isfinite(Pdiastole))
        invalid("invalid Pext, Pinit or Pd");
    for (size_t i=0;i<M;++i) {
        Pext[i] = Pext0;
    }
    pressurization = configValue(node, "pressurization", false, name);
    const auto profile = configValue(solverConfig, "momentum_profile", std::string("plug"), "solver");
    if (profile != "plug" && profile != "womersley")
        invalid("solver.momentum_profile must be plug or womersley");
    const auto friction = configValue(solverConfig, "wall_friction",
        std::string(profile == "womersley" ? "womersley" : "quasi_steady"), "solver");
    if (friction != "quasi_steady" && friction != "womersley")
        invalid("solver.wall_friction must be quasi_steady or womersley");
    if (friction == "womersley" && profile != "womersley")
        invalid("Womersley wall_friction requires momentum_profile: womersley");
    if (profile == "womersley") {
        if (friction == "womersley") {
            // Poiseuille limit of the unsteady law, independent of gamma_profile.
            // Cf supplies a damping time scale only. WallStep includes the DC drag.
            Cf = -4.*wallDragScale();
            WSS_Coef = 4.*mu;
        }
        const auto inlet = node["inlet"].as<std::string>("");
        if (isCuff() || isVein() || !(mu > 0.) || !std::isfinite(Cf) || Cf > 0. ||
            node["stenosis"].as<bool>(false) || config["tuneWindKessel"] ||
            inlet == "external" || inlet == "heart" || inlet == "HEART" ||
            node["outletType"].as<std::string>("") == "external" ||
            solverConfig["scheme"].as<std::string>("legacy") != "legacy")
            invalid("womersley requires a viscous elastic arterial network without external ports, heart, stenosis or tuning");
        womersley = std::make_unique<wm::Profile>(M, friction == "womersley");
    }
    name = node["label"].as<std::string>();
    const auto wallModel = configValue(node, "viscoelastic_model", std::string("legacy"), name);
    if (wallModel!="legacy" && wallModel!="kelvin_voigt")
        invalid("viscoelastic_model must be legacy or kelvin_voigt");
    const bool kv = wallModel=="kelvin_voigt";
    const auto ends = configValue(node,"viscoelastic_boundary",std::string("zero_gradient"),name);
    if (node["viscoelastic_boundary"] &&
        (!kv || (ends!="zero_gradient" && ends!="interior_gradient")))
        invalid("viscoelastic_boundary requires kelvin_voigt with zero_gradient or interior_gradient");
    const bool enabled = configValue(node, "viscoelastic", false, name);
    const bool viscousWall = enabled || node["phi_visco"];
    if (cslReconstruction && (isCuff() || womersley || viscousWall ||
        pressurization || config["Pressurization"] ||
        solverConfig["scheme"].as<std::string>("legacy")!="legacy"))
        invalid("characteristic_csl requires the elastic Hancock solver with static external pressure");
    if (kv) {
        if (!node["phi_visco"] || (node["viscoelastic"] && !enabled))
            invalid("kelvin_voigt requires phi_visco and cannot disable viscoelasticity");
        if (womersley || EType!=StiffnessType::DEFAULT || sigma!=.5 ||
            (bool(node["h0"])+bool(node["hR"])+bool(node["hLists"])!=1) ||
            node["k_tissue"] || node["stenosis"].as<bool>(false))
            invalid("kelvin_voigt requires an artery with E, sigma=0.5, one wall thickness and no Womersley, tissue or stenosis model");
    }
    wellBalancedArtery = womersley || configValue(node, "wellBalancedArtery", kv || bool(referenceSpeed), name);
    if (kv && !wellBalancedArtery) invalid("kelvin_voigt requires wellBalancedArtery");
    if (wellBalancedArtery) {
        if (isVein() || pressurization || (viscousWall && !kv) ||
            config["Pressurization"] || config["testCase"].as<std::string>("default")!="default")
            invalid("wellBalancedArtery requires an elastic or kelvin_voigt artery with static external pressure");
#ifdef USE_TRANSPORT
        invalid("wellBalancedArtery is not qualified with transport");
#endif
    }
    if (node["hLists"] && (!wellBalancedArtery || EType!=StiffnessType::DEFAULT || !node["xLists"] || node["h0"] || node["hR"]))
        invalid("hLists requires wellBalancedArtery, E, xLists/RLists and no h0/hR");

    for(size_t i=0;i<M;++i){
        initA0[i] = M_PI*R0[i]*R0[i];
        Aold[i] = A0[i];
        Qold[i] = 0.;
    }
    Q0Star =  Qold[0];
    QMStar =  Qold[M-1];
    A0Star =  Aold[0];
    AMStar =  Aold[M-1];
    for(size_t i=0;i<M+1;++i)
    {
        initA0Interface[i] = M_PI*R0Interface[i]*R0Interface[i];
    }

    if (node["hLists"]) {
        const auto thickness = node["hLists"];
        if (!thickness.IsSequence() || thickness.size()!=static_cast<std::size_t>(M+1))
            invalid("hLists must match all M+1 face radii");
        for (int i=0;i<=M;++i) {
            h0Interface[i]=thickness[i].as<double>();
            if (!positive(h0Interface[i])) invalid("positive finite hLists required");
        }
        for (int i=0;i<M;++i) {
            h0[i]=0.5*(h0Interface[i]+h0Interface[i+1]);
            dh0dx[i]=(h0Interface[i+1]-h0Interface[i])/dx;
        }
        for (int i=0;i<=M;++i)
            dh0Interfacedx[i]=i==0?dh0dx[0]:i==M?dh0dx[M-1]:0.5*(dh0dx[i-1]+dh0dx[i]);
    } else if(node["h0"])
    {
        double h0tmp = node["h0"].as<double>();
        if (!positive(h0tmp)) invalid("invalid h0");
        for(size_t i=0;i<M;++i)
        {
            h0[i] = h0tmp;
            dh0dx[i] = 0.;
        }
        for(size_t i=0;i<M+1;++i)
        {
            h0Interface[i] = h0tmp;
            dh0Interfacedx[i] = 0.;
        }
    }else if (!referenceSpeed) {
        if (node["hR"]) {
            double hR = node["hR"].as<double>();
            if (!positive(hR)) invalid("invalid hR");
            for(size_t i=0;i<M;++i)
            {
                h0[i] = R0[i]*hR;
                dh0dx[i] = radius_slope[i]*hR;
            }
            for(size_t i=0;i<M+1;++i)
            {
                h0Interface[i] = R0Interface[i]*hR;
                dh0Interfacedx[i] = radius_slopeInterface[i]*hR;
            }
        }
        else{
            for(size_t i=0;i<M;++i)
            {
                // A directly specified venous K does not use an arterial thickness fit.
                h0[i] = isVein() ? 0.0 : computeThickness(R0[i]);
                dh0dx[i] = isVein() ? 0.0 : thicknessDx(R0[i], radius_slope[i]);
            }
            for(size_t i=0;i<M+1;++i)
            {
                h0Interface[i] = isVein() ? 0.0 : computeThickness(R0Interface[i]);
                dh0Interfacedx[i] = isVein() ? 0.0 : thicknessDx(R0Interface[i], radius_slopeInterface[i]);
            }
        }
    }



    // radius type to get dRdx and R
    switch (EType)
    {
    case StiffnessType::REFERENCE_SPEED: {
        // At A=Ad, c_d^2=beta/(2 rho). The power law acts on the
        // reference radius only. The dynamic wave speed still varies as A^1/4.
        const double speed=configValue(referenceSpeed,"speed",0.,name+".reference_wave_speed");
        const double radius=configValue(referenceSpeed,"radius",0.,name+".reference_wave_speed");
        const double exponent=configValue(referenceSpeed,"exponent",0.,name+".reference_wave_speed");
        if (!positive(speed) || !positive(radius) || !std::isfinite(exponent) ||
            !referenceSpeed["exponent"])
            invalid("reference_wave_speed requires positive speed and radius and a finite exponent");
        const auto wall=[&](double r,double dr,double& b,double& db) {
            const double cd=speed*std::pow(radius/r,exponent);
            b=2.*rho*cd*cd;
            db=-2.*exponent*b*(dr/r);
            if (!positive(cd) || !positive(b) || !std::isfinite(db) || !(Pdiastole<b))
                invalid("invalid pressure scale or gradient from reference_wave_speed");
        };
        for (int i=0;i<M;++i)
            wall(R0[i],radius_slope[i],initBeta[i],initDbetadx[i]);
        for (int i=0;i<=M;++i)
            wall(R0Interface[i],radius_slopeInterface[i],initBetaInterface[i],initDbetadxInterface[i]);
        break;
    }
    case StiffnessType::CUFF: {
        // Store the reference pressure scale. The actual law uses both exponents.
        const double scale = eon::cuff::pa_per_mmhg/cuff.wall.a;
        if (!positive(scale) || !std::isfinite(initialP) || !std::isfinite(Pext0) || Pdiastole != 0)
            invalid("invalid cuff reference state");
        for (int i=0; i<M; ++i) {
            initBeta[i] = scale;
            initDbetadx[i] = 0.;
            Aold[i] = cuff.area(initialP-Pext0, A0[i]);
        }
        for (int i=0; i<=M; ++i) {
            initBetaInterface[i] = scale;
            initDbetadxInterface[i] = 0.;
        }
        A0Star = cuff.area(initialP-Pext0,A0Interface.front());
        AMStar = cuff.area(initialP-Pext0,A0Interface.back());
        break;
    }
    case StiffnessType::VENOUS: {
        const double K = node["K"] ? node["K"].as<double>() : 0.0;
        if (node["K"] && !positive(K)) invalid("invalid venous K");
        const auto wall = [&](double r, double h, double dr, double dh, double& k, double& dk) {
            k = K > 0.0 ? K : vein::stiffness(E, sigma, h/r);
            dk = K > 0.0 ? 0.0 : 3.0*k*(dh/h - dr/r);
            if (!positive(k) || !std::isfinite(dk)) invalid("invalid venous stiffness");
        };
        for (int i=0; i<M; ++i) {
            wall(R0[i], h0[i], radius_slope[i], dh0dx[i], initBeta[i], initDbetadx[i]);
            Aold[i] = getAfromP(initialP, A0[i], beta[i], Pext[i], 0.0);
        }
        for (int i=0; i<=M; ++i)
            wall(R0Interface[i], h0Interface[i], radius_slopeInterface[i], dh0Interfacedx[i],
                 initBetaInterface[i], initDbetadxInterface[i]);
        A0Star = getAfromP(initialP, A0Interface[0], betaInterface[0], Pext0, 0.0);
        AMStar = getAfromP(initialP, A0Interface[M], betaInterface[M], Pext0, 0.0);
        break;
    }
    case StiffnessType::OLUFSEN:
        {
            double ff1 = node["ff1"] ? node["ff1"].as<double>() : 1.99925e+06;  // kg s^-2 m^-1
            double ff2 = node["ff2"] ? node["ff2"].as<double>() : -2252.67;     // m^1
            double ff3 = node["ff3"] ? node["ff3"].as<double>() : 86525.1;  // kg s^-2 m^-1
            for(size_t i=0;i<M;++i)
            {
                initBeta[i] = getStiffnessCoefficientOlufsen(sigma, R0[i], ff1, ff2, ff3);
                initDbetadx[i] = StiffnessDxOlufsen(sigma, R0[i], radius_slope[i], ff1, ff2, ff3);
            }
            for(size_t i=0;i<M+1;++i){
                initBetaInterface[i] = getStiffnessCoefficientOlufsen(sigma, R0Interface[i], ff1, ff2, ff3);
                initDbetadxInterface[i] = StiffnessDxOlufsen(sigma, R0Interface[i], radius_slopeInterface[i], ff1, ff2, ff3);
            }
            break;
        }
    default:
        {
            for(size_t i=0;i<M;++i)
            {
                initBeta[i] = getStiffnessCoefficient(E,  sigma, R0[i], h0[i]);
                initDbetadx[i] = StiffnessDx(E, sigma, A0[i], h0[i], dh0dx[i], R0[i], radius_slope[i]);
            }
            for(size_t i=0;i<M+1;++i)
            {
                initBetaInterface[i] = getStiffnessCoefficient(E,  sigma, R0Interface[i], h0Interface[i]);
                initDbetadxInterface[i] = StiffnessDx(E, sigma, A0Interface[i], h0Interface[i], dh0Interfacedx[i], R0Interface[i], radius_slopeInterface[i]);
            }
            break;
        }
    }// end radius type to get dRdx and R

    if (node["k_tissue"]) {
        double k_tissue = node["k_tissue"].as<double>(0.0);
        for(size_t i=0;i<M;++i)
        {
            initBeta[i] = beta[i] + k_tissue*R0[i];
            initDbetadx[i] = dbetadx[i] + k_tissue*radius_slope[i];
        }
        for(size_t i=0;i<M+1;++i)
        {
            initBetaInterface[i] = betaInterface[i] + k_tissue*R0Interface[i];
            initDbetadxInterface[i] = dbetadxInterface[i] + k_tissue*radius_slopeInterface[i];
        }
    }

    // Opt-in arterial initial gauge pressure, distinct from the reference
    // diastolic area. Preserve the historical Aold=A0 default when absent.
    if (!isVein() && !isCuff() && node["Pinit"]) {
        if (config["testCase"].as<std::string>("default")!="default")
            invalid("invalid arterial Pinit or incompatible legacy testCase");
        auto initialArea = [&](double a, double b, double external) {
            const double ratio=1.+(initialP-external-Pdiastole)/b;
            const double area=a*ratio*ratio;
            if(!positive(b)||!positive(ratio)||!positive(area))invalid("arterial Pinit outside positive tube-law branch");
            return area;
        };
        for(int j=0;j<M;++j) Aold[j]=initialArea(A0[j],beta[j],Pext[j]);
        A0Star=initialArea(A0Interface.front(),betaInterface.front(),Pext.front());
        AMStar=initialArea(A0Interface.back(),betaInterface.back(),Pext.back());
    }
    std::string testCase;
    testCase = config["testCase"].as<std::string>("default");
    if (testCase=="test1") {
        const double A0_ref = 3.1353e-4;
        const double beta_ref = 58725;
        for (size_t i=0;i<M;++i) {
            if (x0[i]<0.1) {
                initA0[i] = 2*A0_ref;
                initBeta[i] = beta_ref;
                Pext[i] = 9999.15;
                Aold[i] = 1.0228*2*A0_ref;
                Qold[i] = 0;
            }else {
                initA0[i] = A0_ref;
                initBeta[i] = 10*beta_ref;
                Pext[i] = 11332.37;
                Aold[i] = 0.9977*A0_ref;
                Qold[i] = 0;
            }
        }
        for (size_t i=0;i<M+1;++i) {
            if (xInterface[i]<0.1) {
                initA0Interface[i] = 2*A0_ref;
                initBetaInterface[i] = beta_ref;
            }else {
                initA0Interface[i] = A0_ref;
                initBetaInterface[i] = 10*beta_ref;
            }
        }

    }else
    if (testCase=="test2") {

    }
    else
    if (testCase=="test3") {

    }
    for(size_t i=0;i<M+1;++i)
    {
        AinitInterface[i] = isVein() ? A0Interface[i]
                                     : A0Interface[i]*std::pow(1-Pdiastole/betaInterface[i], 2);
    }

    maxCharacteristicSpeed = -1000.;
    for(size_t i=0;i<M;++i){
        P[i] = getPressure(Aold[i], A0[i], beta[i], Pext[i], Pdiastole);
        U[i] = Qold[i]/Aold[i];
        c[i] = getWaveSpeed(Aold[i], A0[i], beta[i],rho);
        initDbetaDivideSqrtA0dx[i] = dbetadx[i]/(R0[i]*sqrt(M_PI))
                        -beta[i]*radius_slope[i]/(sqrt(M_PI)*R0[i]*R0[i]);


        if (womersley) {
            womersley->history[i].velocity.fill(U[i]);
            womersley->left[i] = womersley->right[i] = womersley->variance[i] =
                womersley->history[i].variance();
        }
        const double speed = std::abs(U[i]) + (womersley ? wm::speed(c[i],womersley->variance[i]) : c[i]);
        if (!positive(Aold[i]) || !positive(speed)) invalid("invalid initial state");
        maxCharacteristicSpeed = std::max(maxCharacteristicSpeed, speed);
    }
    // center base node
    for(size_t i=0;i<M+1;++i){
        initC0Interface[i] = getWaveSpeed(AinitInterface[i], A0Interface[i], betaInterface[i],rho);
        if (womersley && (!positive(initC0Interface[i]) || Pdiastole >= betaInterface[i]))
            invalid("womersley requires a positive reference wave speed on the elastic branch");
        initDbetaDivideSqrtA0dxInterface[i] = dbetadxInterface[i]/(R0Interface[i]*sqrt(M_PI))
                                  - betaInterface[i]*radius_slopeInterface[i]/(R0Interface[i]*R0Interface[i]*sqrt(M_PI));
    }


    C0D = 0.0;
    for (size_t i=0;i<M;++i) {
        C0D += ( A0Interface[i  ]/rho/std::pow(c0Interface[i  ], 2)
                +A0Interface[i+1]/rho/std::pow(c0Interface[i+1], 2) )*0.5*dx;
    }
    assert( C0D>0 && "C0D should be greater than 0." );
    Rc_in  = rho*c0Interface[0]/A0Interface[0];
    Rc_out = rho*c0Interface[M]/A0Interface[M];


    // The Euler integrator only evaluates RHS stage 0.
    TimeOrder = solverConfig["TimeOrder"].as<int>(3);
    if (TimeOrder < 1) throw std::invalid_argument("TimeOrder must be positive");

    #ifdef USE_TRANSPORT

        if (node["diffusion coef"]){
            diffusionPsiFlag = true;  
            double diffusionD = node["diffusion coef"].as<double>(); 
            D_coef = 1.0/2.0/(gamma_profile+2.0)/(gamma_profile+4.0)/diffusionD;
        }else{
            diffusionPsiFlag = false;
        }


        APsi.resize(M); APsiold.resize(M);
        Psi.resize(M); Psiold.resize(M);
        dPsi.resize(M+1);
        deltaPsideltaXl.resize(M);
        deltaPsideltaXr.resize(M);
        deltaPsi.resize(M);
        cellPsil.resize(M); cellPsir.resize(M);
        cellPsil_hat.resize(M); cellPsir_hat.resize(M);
        interfacePsil.resize(M+1); interfacePsir.resize(M+1);
        rPsi.resize(M); phirPsi.resize(M);
        fluxPsi.resize(M+1);
        for(size_t i=0;i<M;++i){
            APsi[i] = 0.;
            APsiold[i] = 0.;
            Psi[i] = 0.;
            Psiold[i] = 0.;
        }

        Psi0Star = 0.;
        PsiMStar = 0.;

        RHSPSI.resize(TimeOrder);
        for(size_t ii=0;ii<TimeOrder;++ii){
            RHSPSI[ii].resize(M);
        }
        for(size_t ii=0;ii<TimeOrder;++ii){
            for(size_t jj=0;jj<M;++jj){
                RHSPSI[ii][jj] = 0.;
            }
        }  
    #endif

    if (viscousWall) {
        visco = std::make_unique<ViscoelasticState>(Aold, kv);
        visco->gradientEnds = ends=="interior_gradient";
        auto& Cv = visco->Cv;
        if (node["phi_visco"]) {
            const double phi_visco = configValue(node, "phi_visco", 0., name);
            if (!(std::isfinite(phi_visco) && phi_visco>=0.) || (kv && phi_visco==0.))
                invalid("phi_visco must be finite, nonnegative and positive for kelvin_voigt");
            for(size_t i=0;i<M;++i){
                Cv[i]=2.0*phi_visco*h0[i]/rho/R0[i]/3.0;
            }
        }else {
            for(size_t i=0;i<M;++i){
                double gammaTmp=0.00150*0.5/R0[i] + 0.6;   // gamma = 2/3 \sqrt{\pi} \phi h_0
                Cv[i]=gammaTmp/(rho*sqrt(A0[i]));
            }
        }
        for(double cv:Cv)
            if (!std::isfinite(cv) || cv<0. || (kv && !(cv>0.)))
                invalid("invalid viscoelastic diffusion coefficient");
    }

    R_proximal = configValue(node, "R_proximal", 0., name);
    R_distal = configValue(node, "R_distal", 0., name);
    if (!std::isfinite(R_proximal) || !std::isfinite(R_distal) || R_proximal<0 || R_distal<0)
        invalid("R_proximal and R_distal must be finite and nonnegative");


    trackC0D = configValue(solverConfig, "trackC0D", false, "solver");
    std::cout << "construct " << name << (isVein() ? " vein!" : " artery!") << std::endl;

    dirName = config["outputDir"].as<std::string>("results/");
    if (!dirName.empty() && dirName.back() != '/') {
        dirName += '/';
    }

    #ifndef USE_ADIOS2
        YAML::Node outputIndexNode;
        if (!node["outputIndex"])
        {
            outputIndexNode.push_back(0);
            outputIndexNode.push_back(0.25);
            outputIndexNode.push_back(0.5);
            outputIndexNode.push_back(0.75);
            outputIndexNode.push_back(1);
        }else
        {
            outputIndexNode = node["outputIndex"];
        }
        if (!outputIndexNode.IsSequence()) invalid("outputIndex must be a sequence");
        for (std::size_t i=0;i<outputIndexNode.size();++i) {
            double indexRatio = outputIndexNode[i].as<double>();
            if (!std::isfinite(indexRatio) || indexRatio < 0.0 || indexRatio > 1.0)
                invalid("outputIndex must be in [0,1]");
            const int indexInt = std::min(M - 1, static_cast<int>(indexRatio * M));
            outputIndex.insert(indexInt);
        }
    #endif
}

#ifdef USE_ADIOS2
void Artery::openAdios() {
    const std::string resultsFile = name + "_Results";
    const std::size_t cells = static_cast<std::size_t>(M);
    adios_io = adios.DeclareIO(resultsFile);
    adios_io.SetParameter("CompressionMethod", "zlib");  // 设置压缩方法
    adios_io.SetParameter("CompressionLevel", "5");
    varX = adios_io.DefineVariable<double>("x axis", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "m", "x axis");
    varU = adios_io.DefineVariable<double>("velocity", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "m/s", "velocity");
    varC = adios_io.DefineVariable<double>("waveSpeed", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "m/s", "waveSpeed");
    varA = adios_io.DefineVariable<double>("Area", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "m^2", "Area");
    varQ = adios_io.DefineVariable<double>("flow rate", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "m^3/s", "flow rate");
    varP = adios_io.DefineVariable<double>("pressure", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "Pa", "pressure");
    varWSS = adios_io.DefineVariable<double>("wall shear stress", {cells}, {0}, {cells});
    adios_io.DefineAttribute<std::string>("unit", "Pa", "wall shear stress");
    #ifdef USE_TRANSPORT
    varPsi = adios_io.DefineVariable<double>("concentration", {M}, {0}, {M});
    #endif
    varTime = adios_io.DefineVariable<double>("time");
    adios_io.DefineAttribute<std::string>("unit", "s", "time");

    adios_writer = adios_io.Open(dirName+resultsFile+".bp", adios2::Mode::Write);
}
#endif

Artery::~Artery() {
#ifdef USE_ADIOS2
    if (adios_writer) adios_writer.Close();
#endif
}

void Artery::initialReflection(const YAML::Node &node)
{
    if (!node["RT"]) throw std::invalid_argument(name + ": reflection requires RT");
    RT = node["RT"].as<double>();
    if (!std::isfinite(RT) || RT > 1. || RT < 0.)
        throw std::invalid_argument(name + ": RT must be finite and in [0,1]");
    std::cout << "Reflection with given RT: " << RT << ".\n";
}

void Artery::initialResistance(const YAML::Node &node)
{
    // use for Resistance
    R_TOT=0.;
    Pout = configValue(node, "Pout", 0., name);
    if (node["R1"] && node["R_TOT"])
        throw std::invalid_argument(name + ": specify only one of R1 and R_TOT");
    if (node["R1"]) {
        R1 = node["R1"].as<double>();
        R_TOT = R1;
        std::cout << "Resistance with given R1: "
                  << R1 << "."<< std::endl;
    }else if (node["R_TOT"]) {
        R_TOT = node["R_TOT"].as<double>();
        std::cout << "Resistance with given R_TOT: " << R_TOT
                  << "."<< std::endl;
    }else {
        throw std::invalid_argument(name + ": resistance requires R1 or R_TOT");
    }
    if (!std::isfinite(R_TOT) || R_TOT <= 0. || !std::isfinite(Pout))
        throw std::invalid_argument(name + ": resistance requires finite R > 0 and Pout");
}

void Artery::initialWK3(const YAML::Node &node)
{
    const auto method = configValue(node, "wk3_integration", std::string("explicit_euler"), name);
    if (method == "explicit_euler") wk3Integration = WK3Integration::explicitEuler;
    else if (method == "exponential_mean") wk3Integration = WK3Integration::exponentialMean;
    else throw std::invalid_argument(name + ": wk3_integration must be explicit_euler or exponential_mean");
    if (node["R_TOT"] && (node["R1"] || node["R2"]))
        throw std::invalid_argument(name + ": specify either R_TOT or the WK3 resistances");
    // P = Pc + R1 Q. At rest an explicit tube pressure also sets Pc.
    // Preserve the legacy zero start for arteries without Pinit.
    const double initialPc = (isVein() || node["Pinit"]) ? P.back() : 0.;
    Pc = configValue(node, "PcInit", initialPc, name);
    R_TOT=0.; R1=0.; R2=0.; Cc=0.;
    Pout = configValue(node, "Pout", 0., name);
    if (node["R1"] && node["R2"] && node["Cc"]) {
        R1 = node["R1"].as<double>();
        R2 = node["R2"].as<double>();
        Cc = node["Cc"].as<double>();
        R_TOT = R1+R2;
        std::cout << "wk3 with given R1: "
                  << R1 << ", R2: " << R2 << ", C: " << Cc << "."<< std::endl;
    }else if (node["R1"] && !node["R2"] && node["Cc"]) {
        R_TOT = node["R1"].as<double>();
        R1 = Rc_out;
        if ( R1>0.9*R_TOT ) {
            R1 = 0.9*R_TOT;
        }
        R2 = R_TOT-R1;
        Cc = node["Cc"].as<double>();
        std::cout << "wk3 with given R_TOT: " << R_TOT
                  << ", Calculate R1: "<< R1
                    << ", Calculate R2: " << R2 << ", C: " << Cc << "."<< std::endl;
    }else if (node["R_TOT"] && !node["R2"] && node["Cc"]) {
        R_TOT = node["R_TOT"].as<double>();
        R1 = Rc_out;
        if ( R1>0.9*R_TOT ) {
            R1 = 0.9*R_TOT;
        }
        R2 = R_TOT-R1;
        Cc = node["Cc"].as<double>();
        std::cout << "wk3 with given R1: " << R_TOT
                  << ", Calculate R1: "<< R1
                    << ", Calculate R2: " << R2 << ", C: " << Cc << "."<< std::endl;
    }else {
        throw std::invalid_argument(name + ": WK3 requires Cc and either R1 or R_TOT");
    }
    // Check fixed RCR values before any OpenMP boundary loop.
    if (!std::isfinite(R1) || R1 < 0.0 || (R1 == 0. && wk3Integration == WK3Integration::explicitEuler) ||
        !std::isfinite(R_TOT) || !std::isfinite(R2) || R2 <= 0.0 ||
        !std::isfinite(Cc) || Cc <= 0.0 || !std::isfinite(Pout) || !std::isfinite(Pc))
        throw std::invalid_argument(name + ": invalid WK3 parameters");
}

void Artery::initialSST(const YAML::Node& node, int n, double period, LegacyTreeCache* cache) try {
#ifdef EON_NO_LEGACY_SST
    throw std::runtime_error("Legacy SST requires EON_LEGACY_SST=ON");
#else
    double scaledPeriod = period*q_cgs/Lr3_cgs;
    if (n <= 0 || !(scaledPeriod > 0.) || !std::isfinite(scaledPeriod) ||
        !(mu > 0. && rho > 0.) || !std::isfinite(mu*10.) || !std::isfinite(rho))
        throw std::invalid_argument("invalid structured-tree grid or blood parameters");
    LegacyTreeParameters p(node, Rd, name);
    const auto mode = configValue(node, "tree_convolution", std::string("auto"), name);
    if (mode != "direct" && mode != "partitioned" && mode != "auto")
        throw std::invalid_argument("tree_convolution must be auto, direct or partitioned");
    // The Fortran routine uses cm, g and seconds. Only trmrst is
    // already in cgs for compatibility with existing input decks.
    double fa1 = p.fa1*10., fa2 = p.fa2/100., fa3 = p.fa3*10.;
    double density = rho/1000., viscosity = mu*10.;
    double root = Rd*100., cutoff = p.rmin*100.;
    double length = Lr_cgs, froude = Fr2_cgs, flow = q_cgs, gravity = g_cgs;
    auto state = std::make_unique<StructureTreeState>();
    state->pL.assign(n, 0.);
    const auto install = [&] {
        if (mode == "partitioned" || (mode == "auto" && n>=4096))
            state->tail = eon::cardio1d::legacy::makeTreeHistory(state->yy);
        Pout = p.pout;
        tree = std::move(state);
    };
    const LegacyTreeCache::Key key{double(n), period, rho, mu, Rd, p.rmin,
                                   p.alpha, p.beta, p.fa1, p.fa2, p.fa3, p.trmrst};
    if (cache) {
        const auto it = cache->kernels.find(key);
        if (it != cache->kernels.end()) {
            state->yy = it->second.yy;
            state->spectrum = it->second.spectrum;
            install();
            return;
        }
    }
    state->yy.resize(n);
    state->spectrum.resize(3*state->yy.size());
    {
        // The Fortran module and FFTW planner are process-wide. Only
        // kernel construction needs serialization, never time stepping.
        const std::lock_guard lock(eon::cardio1d::legacy::plannerMutex());
        int levels = p.generations+1; // roundoff at the exact cutoff
        impedance_init_driver_(&n, &levels);
        impedance_spectrum_driver_(&n, &scaledPeriod, &p.alpha, &p.beta, &fa1, &fa2, &fa3,
                          &density, &viscosity, &root, &cutoff, state->yy.data(),
                          &length, &froude, &flow, &gravity, &p.trmrst, state->spectrum.data());
        impedance_close_driver_();
    }
    const auto finite = [](double y){ return std::isfinite(y); };
    if (!(state->yy.front() > 0.) || !std::all_of(state->yy.begin(), state->yy.end(), finite) ||
        !std::all_of(state->spectrum.begin(), state->spectrum.end(), finite))
        throw std::runtime_error("invalid structured-tree admittance spectrum");
    if (cache) cache->kernels.emplace(key, LegacyTreeCache::Kernel{state->yy, state->spectrum});
    install();
#endif
} catch (const std::exception& e) {
    throw std::runtime_error(name + " SST: " + e.what());
}
void Artery::initialSTOutput(bool roundTrip)
{
    // Avoid collisions between outlets with the same radius, and leave
    // existing results untouched if a later time step fails.
    const auto prefix = dirName+name;
    std::ofstream z, y;
    z.exceptions(std::ios::badbit | std::ios::failbit);
    y.exceptions(std::ios::badbit | std::ios::failbit);
    z.open(prefix+"_Zhat.dat");
    y.open(prefix+"_Y.dat");
    z << std::setprecision(std::numeric_limits<double>::max_digits10);
    y << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto& s = tree->spectrum;
    for (std::size_t k=0; k<tree->yy.size(); ++k) {
        z << s.at(3*k) << ' ' << s.at(3*k+1) << ' ' << s.at(3*k+2) << '\n';
        y << tree->yy[k] << '\n';
    }
    z.close();
    y.close();
    std::vector<double>().swap(tree->spectrum);
    std::string STFileName = prefix + "_pL.dat";
    auto& STFile = tree->output;
    STFile.open(STFileName, std::ios::out | std::ios::trunc);
    if (STFile.is_open()) {
        if (roundTrip) STFile << std::setprecision(std::numeric_limits<double>::max_digits10);
        else STFile << std::fixed << std::setw(15) << std::setprecision(10);
    } else {
        throw std::runtime_error("Error opening " + STFileName + " for writing");
    }
}

void Artery::writeST(const TimeInfo &timeInfo)
{
    tree->output << timeInfo.tstart << " " << tree->pL[timeInfo.stSlot()] << "\n";
}
double Artery::areaFromProfileInvariant(double value, int face) const {
    // Newton in log(c/c_ref) stays on the positive branch. The derivative
    // with respect to this coordinate is 4*sqrt(c^2 + D).
    const double ref = c0Interface[face], d = endVariance(face);
    double y = 0.;
    for (int n = 0; n < 32; ++n) {
        const double wave = ref*std::exp(y);
        const double residual = wm::invariant(wave,ref,d) - value;
        if (std::abs(residual) <= 1.e-13*ref)
            return arterialAreaFromSpeed(wave,A0Interface[face],betaInterface[face],rho);
        y -= residual/(4.*wm::speed(wave,d));
    }
    throw std::domain_error(name + ": cannot invert Womersley boundary characteristic");
}

static void reconstructVariance(wm::Profile& profile, const std::vector<double>& d) {
    for (std::size_t i=0; i<d.size(); ++i) {
        const double half = i == 0 || i+1 == d.size() ? 0. :
            0.5*mcIncrement(d[i]-d[i-1],d[i+1]-d[i]);
        profile.left[i] = d[i]-half;
        profile.right[i] = d[i]+half;
    }
}

// muscl-hancock

void Artery::reconstructCellBoundaryValue(std::span<const double> Q,
    std::span<const double> A,
    #ifdef USE_TRANSPORT
    std::vector<double> &Psi, 
    #endif
    double dt, Workspace::Reconstruction& work)
{
    // All vectors in the bin have room for its longest vessel. Loops below
    // write only M cells or M + 1 faces, including the two end differences.
    auto &dA = work.dA, &dQ = work.dQ;
    auto &rA = work.rA, &rQ = work.rQ;
    auto &phirA = work.phirA, &phirQ = work.phirQ;
    auto &deltaAdeltaXl = work.deltaAdeltaXl, &deltaAdeltaXr = work.deltaAdeltaXr;
    auto &deltaQdeltaXl = work.deltaQdeltaXl, &deltaQdeltaXr = work.deltaQdeltaXr;
    auto &cellAl = work.cellAl, &cellAr = work.cellAr;
    auto &cellQl = work.cellQl, &cellQr = work.cellQr;
    assert(rA.size() >= A.size() && dA.size() > A.size());

    // Limit pressure, not physical area, on the pressure-balanced paths.
    // Ordinary segments have a constant offset. Under a cuff reconstruct
    // full pressure so a spatially varying external load can balance at rest.
    std::span<const double> limitedField = A;
    if (isVein() || isCuff() || wellBalancedArtery) {
        for (int i = 0; i < M; ++i)
            cellAl[i] = isCuff() ? Pext[i]+cuff.pressure(A[i],A0[i]) : isVein() ? vein::pressure(A[i], A0[i], beta[i])
                : beta[i]*(std::sqrt(A[i]/A0[i])-1.0);
        limitedField = std::span<const double>(cellAl).first(M);
    }

    dA[0] = 0; dA[M] = 0; dQ[0] = 0; dQ[M] = 0;
    #ifdef USE_TRANSPORT
        dPsi[0] = 0; dPsi[M] = 0;
    #endif
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
    for(size_t i=0;i<M-1;++i){
        dA[i+1] = limitedField[i+1] - limitedField[i];
        dQ[i+1] = Q[i+1] - Q[i];
        #ifdef USE_TRANSPORT
        dPsi[i+1] = Psi[i+1] - Psi[i];
        #endif
    }
    if (cslReconstruction) {
        const double h = dt/dx;
        // At a fixed material dA/dP=A/(rho*c^2) for either elastic law.
        // Always reconstruct pressure on a vein, including in collapse.
        const bool pressureField = isVein() || wellBalancedArtery;
        for (int i=0; i<M; ++i) {
            const double wave = getWaveSpeed(A[i],A0[i],beta[i],rho);
            const double velocity = Q[i]/A[i];
            if (!(std::abs(velocity)<wave && h>=0. && h*(std::abs(velocity)+wave)<=1.+1.e-12))
                throw std::domain_error(name + ": characteristic_csl requires subcritical flow and CFL <= 1");
            const double scale = pressureField ? A[i]/(rho*wave*wave) : 1.;
            const auto s = eon::cardio1d::characteristic::project(i,M,velocity,wave,scale,h,
                [&](std::size_t j){ return eon::cardio1d::characteristic::Increments<double>{dA[j],dQ[j]}; });
            if (!std::isfinite(s.field) || !std::isfinite(s.flow))
                throw std::domain_error(name + ": non-finite characteristic increment");
            // For area reconstruction reject a singular state before the
            // nonlinear flux, including the half-step source denominator.
            // Pressure reconstruction checks the face law in faceArea below.
            if (!pressureField) {
                const double minimum = A[i]-.5*std::abs(s.field);
                if (!(minimum>0. && minimum-.5*h*s.flow>0.))
                    throw std::domain_error(name + ": non-positive characteristic predictor area");
            }
            deltaA[i]=deltaAdeltaXl[i]=deltaAdeltaXr[i]=s.field/dx;
            deltaQ[i]=deltaQdeltaXl[i]=deltaQdeltaXr[i]=s.flow/dx;
        }
    } else if (mcReconstruction) {
        // One symmetric slope at both faces, including pressure-limited veins.
        for (int i=0; i<M; ++i) {
            deltaA[i]=deltaAdeltaXl[i]=deltaAdeltaXr[i]=mcIncrement(dA[i],dA[i+1])/dx;
            deltaQ[i]=deltaQdeltaXl[i]=deltaQdeltaXr[i]=mcIncrement(dQ[i],dQ[i+1])/dx;
        }
    } else {
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for(size_t i=0;i<M;++i){
            rA[i] = (fabs(dA[i+1]) < 1e-22) ?
                 1.0 * (dA[i] > 0 ? INT_MAX : -INT_MAX) :
                 dA[i] / dA[i+1];
            rQ[i] = (fabs(dQ[i+1]) < 1e-22) ?
                 1.0 * (dQ[i] > 0 ? INT_MAX : -INT_MAX) :
                 dQ[i] / dQ[i+1];
            #ifdef USE_TRANSPORT
            rPsi[i] = (fabs(dPsi[i+1]) < 1e-22) ?
                 1.0 * (dPsi[i] > 0 ? INT_MAX : -INT_MAX) :
                 dPsi[i] / dPsi[i+1];
            #endif
        }
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for(size_t i=0;i<M;++i){
            phirA[i] = superbee(rA[i]);
            phirQ[i] = superbee(rQ[i]);
            #ifdef USE_TRANSPORT
            phirPsi[i] = superbee(rPsi[i]);
            #endif
        }
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for(size_t i=0;i<M;++i){
            deltaAdeltaXl[i] = ( 0.5*phirA[i  ]*((1.+kappaMUSCL)*dA[i  ]+(1.-kappaMUSCL)*dA[i+1]) ) / dx;
            deltaAdeltaXr[i] = ( 0.5*phirA[i  ]*((1.-kappaMUSCL)*dA[i  ]+(1.+kappaMUSCL)*dA[i+1]) ) / dx;
            deltaQdeltaXl[i] = ( 0.5*phirQ[i  ]*((1.+kappaMUSCL)*dQ[i  ]+(1.-kappaMUSCL)*dQ[i+1]) ) / dx;
            deltaQdeltaXr[i] = ( 0.5*phirQ[i  ]*((1.-kappaMUSCL)*dQ[i  ]+(1.+kappaMUSCL)*dQ[i+1]) ) / dx;
            deltaA[i] = ( 0.5*phirA[i  ]*( dA[i  ]+dA[i+1]) ) / dx;
            deltaQ[i] = ( 0.5*phirQ[i  ]*( dQ[i  ]+dQ[i+1]) ) / dx;
            #ifdef USE_TRANSPORT
            deltaPsideltaXl[i] = ( 0.5*phirPsi[i  ]*((1.+kappaMUSCL)*dPsi[i  ]+(1.-kappaMUSCL)*dPsi[i+1]) ) / dx;
            deltaPsideltaXr[i] = ( 0.5*phirPsi[i  ]*((1.-kappaMUSCL)*dPsi[i  ]+(1.+kappaMUSCL)*dPsi[i+1]) ) / dx;
            deltaPsi[i] = ( 0.5*phirPsi[i  ]*( dPsi[i  ]+dPsi[i+1]) ) / dx;
            #endif
        }
    }
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
    for(size_t i=0;i<M;++i){
        const double center = limitedField[i];
        cellAl[i] = center - 0.5*dx*deltaAdeltaXl[i];
        cellAr[i] = center + 0.5*dx*deltaAdeltaXr[i];
        cellQl[i] = Q[i  ] - 0.5*dx*deltaQdeltaXl[i];
        cellQr[i] = Q[i  ] + 0.5*dx*deltaQdeltaXr[i];
        #ifdef USE_TRANSPORT
        cellPsil[i] = Psi[i] - 0.5*dx*deltaPsideltaXl[i];
        cellPsir[i] = Psi[i] + 0.5*dx*deltaPsideltaXr[i];
        #endif
    }
    if (isVein() || isCuff() || wellBalancedArtery) {
        // Hancock predictor in (A,Q), using A/rho * dp/dx directly.
        // Both reconstructions at a common face use its own reference law.
        const auto faceArea = [&](double pressure,int j) {
            if (isCuff()) return cuff.area(pressure-cuffFacePressure(j),A0Interface[j]);
            if (isVein()) return A0Interface[j]*vein::ratioFromPressure(pressure/betaInterface[j]);
            const double radiusRatio=1.0+pressure/betaInterface[j];
            if (!std::isfinite(radiusRatio) || radiusRatio<=0)
                throw std::runtime_error("arterial pressure left invertible wall-law branch");
            return A0Interface[j]*radiusRatio*radiusRatio;
        };
        const double halfStep = 0.5*dt/dx;
        if (womersley) {
            if (!(dt > 0. && dt <= getMinDtLocal()*(1.+1.e-12)))
                throw std::domain_error(name + ": Womersley cell CFL or friction limit exceeded");
            reconstructVariance(*womersley,womersley->variance);
        }
        for (int i = 0; i < M; ++i) {
            const double dp = cellAr[i]-cellAl[i];
            const double al = faceArea(cellAl[i],i);
            const double ar = faceArea(cellAr[i],i+1);
            const double ql = cellQl[i], qr = cellQr[i];
            const double da = -halfStep*(qr-ql);
            if (womersley && !(al > 0. && ar > 0. && al+da > 0. && ar+da > 0. && A[i]+da > 0.))
                throw std::domain_error(name + ": non-positive Womersley predictor area");
            const double ml = convectiveMomentum(ql,al,womersley ? womersley->left[i] : 0.);
            const double mr = convectiveMomentum(qr,ar,womersley ? womersley->right[i] : 0.);
            double dq = -halfStep*(mr-ml + A[i]/rho*dp);
            if (unsteadyWall()) {
                // The predicted profile is disposable. Both stages start from t_n.
                const auto wall=wallStep(i,0.5*dt,Q[i],A[i],da,dq);
                dq -= 0.5*dt*wallDragScale()*wall.meanShearVelocity;
                womersley->midpoint[i] = wall.next.variance();
            } else {
                dq += 0.5*dt*Cf*Q[i]/A[i];
                if (womersley)
                    womersley->midpoint[i] = womersley->history[i].advanced(
                        Q[i]/A[i], (Q[i]+dq)/(A[i]+da), 0.5*dt*M_PI*mu/(rho*A0[i])).variance();
            }
            if (al+da > 0.0 && ar+da > 0.0 && A[i]+da > 0.0 &&
                (!isCuff() || (al+da < cuff.wall.limit()*A0Interface[i] &&
                               ar+da < cuff.wall.limit()*A0Interface[i+1]))) {
                cellAl[i] = al;
                cellAr[i] = ar;
                cellAl_hat[i] = al+da;
                cellAr_hat[i] = ar+da;
                cellQl_hat[i] = ql+dq;
                cellQr_hat[i] = qr+dq;
            } else {
                // Fall back locally to a constant pressure/flow reconstruction.
                const double psi = isCuff() ? Pext[i]+cuff.pressure(A[i],A0[i]) : isVein() ? vein::pressure(A[i], A0[i], beta[i])
                    : beta[i]*(std::sqrt(A[i]/A0[i])-1.0);
                cellAl[i] = cellAl_hat[i] = faceArea(psi,i);
                cellAr[i] = cellAr_hat[i] = faceArea(psi,i+1);
                cellQl[i] = cellQr[i] = cellQl_hat[i] = cellQr_hat[i] = Q[i];
            }
        }
        if (womersley) {
            reconstructVariance(*womersley,womersley->midpoint);
            checkedProfileSpeed(cellAl_hat[0],cellQl_hat[0],A0Interface[0],betaInterface[0],endVariance(0),dt);
            checkedProfileSpeed(cellAr_hat[M-1],cellQr_hat[M-1],A0Interface[M],betaInterface[M],endVariance(M),dt);
        }
    } else {
        // MUSCL-hancock reconstruct
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for(size_t i=0;i<M;++i){
            double dtBydx = dt / dx;
            double FluxA = cellQr[i]-cellQl[i];
            cellAl_hat[i] = cellAl[i] - 0.5*dtBydx*FluxA;
            cellAr_hat[i] = cellAr[i] - 0.5*dtBydx*FluxA;

            double FluxQ = ( getFluxMomentum(cellQr[i  ], cellAr[i  ], A0Interface[i+1], betaInterface[i+1], rho)
                                      -getFluxMomentum(cellQl[i  ], cellAl[i  ], A0Interface[i], betaInterface[i], rho));
            cellQl_hat[i] = cellQl[i]
                         - 0.5*dtBydx*FluxQ
                         + 0.5*dt*( Cf*cellQl[i ]/cellAl[i ]
                                     + cellAl[i ]/rho * ( dbetadxInterface[i]
                                                          -2./3. * std::sqrt(cellAl[i  ])*dbetaDivideSqrtA0dxInterface[i] ) );
                                //   + cellAl[i  ]/rho*( dbetaSqrtA0dxInterface[i]
                                //                     - 2./3. * std::sqrt(cellAl[i  ])*dbetadxInterface[i] ) );
            cellQr_hat[i] = cellQr[i]
                            - 0.5*dtBydx*FluxQ
                            + 0.5*dt*( Cf*cellQr[i ]/cellAr[i ]
                                        + cellAr[i ]/rho*( dbetadxInterface[i+1]
                                                            - 2./3. * std::sqrt(cellAr[i  ])*dbetaDivideSqrtA0dxInterface[i+1] ) );
                                    //  + cellAr[i  ]/rho*( dbetaSqrtA0dxInterface[i+1]
                                    //                    - 2./3. * std::sqrt(cellAr[i  ])*dbetadxInterface[i+1] ) );
        }
    }
    #ifdef USE_TRANSPORT
    for (int i = 0; i < M; ++i) {
        const double dtBydx = dt / dx;
        double FluxPsi = cellQr[i]*cellPsir[i] - cellQl[i]*cellPsil[i];
        cellPsil_hat[i] = (cellPsil[i] * cellAl[i] - 0.5*dtBydx*FluxPsi)/cellAl_hat[i];
        cellPsir_hat[i] = (cellPsir[i] * cellAr[i] - 0.5*dtBydx*FluxPsi)/cellAr_hat[i];
    }
    #endif
}

double Artery::checkedProfileSpeed(double a, double q, double a0, double b,
                                   double d, double dt) const {
    if (!(a > 0. && d >= 0.) || !std::isfinite(a) || !std::isfinite(d))
        throw std::domain_error(name + ": invalid Womersley area or variance");
    const double wave = wm::speed(arterialWaveSpeed(a,a0,b,rho),d);
    const double velocity = std::abs(q/a);
    if (!(velocity < wave))
        throw std::domain_error(name + ": Womersley requires subcritical flow");
    if (!std::isfinite(wave) || (velocity+wave)*dt > dx*(1.+1.e-12))
        throw std::domain_error(name + ": Womersley characteristic CFL exceeded");
    return wave;
}

void Artery::RHS(std::span<const double> Q,
    std::span<const double> A,
    #ifdef USE_TRANSPORT
    std::vector<double> &Psi, 
    #endif
    double dt, 
    int rungeKuttaStep, Workspace::Euler& work,
    const eon::cardio1d::BoundaryFluxAverage* integrated)
{
    auto &Asource = work.Asource, &Qsource = work.Qsource;
    auto &fluxA = work.fluxA, &fluxQ = work.fluxQ;
    auto &RHSA = work.RHSA, &RHSQ = work.RHSQ;
    assert(RHSA.size() >= A.size() && fluxA.size() > A.size());
    if (rungeKuttaStep != 0)
        throw std::logic_error("Only Euler stage 0 is allocated");

    // Select the material once per segment and keep the arterial SIMD loop
    // free of per-face law dispatch, including in the shock speed estimate.
    const auto interior = [&]<bool venous, bool cuffed>() {
        const auto momentum = [&](double q, double a, double a0, double k, double density) {
            if constexpr (cuffed) return q*q/a + cuff.phi(a,a0,density);
            else if constexpr (venous) return q*q/a + vein::phi(a, a0, k, density);
            else return q*q/a + arterialPhi(a, a0, k, density);
        };
#if defined(_OPENMP) && _OPENMP >= 201307 && defined(HREATS_HLL_SIMD) && !defined(USE_TRANSPORT)
#pragma omp simd
#endif
        for (int i = 1; i < M; ++i) {
            const double al = cellAr_hat[i - 1], ar = cellAl_hat[i];
            const double ql = cellQr_hat[i - 1], qr = cellQl_hat[i];
#if defined(HREATS_HLL_ALGEBRA) && !defined(USE_TRANSPORT)
            if constexpr (!venous && !cuffed) {
                const auto flux = hll::evaluate(al, ql, ar, qr, A0Interface[i], betaInterface[i], rho);
                fluxA[i] = flux.area;
                fluxQ[i] = flux.momentum;
                continue;
            }
#endif
            const double a0 = A0Interface[i], b = betaInterface[i];
            const double ul = ql / al, ur = qr / ar;
            double sl, sr;
            if constexpr (venous || cuffed) {
                // Two-sided HLL bounds. The arterial c-star estimate requires
                // a monotone c(A), which does not hold for a collapsible tube.
                const double cl = cuffed ? cuff.speed(al,a0,rho) : vein::speed(al, a0, b, rho);
                const double cr = cuffed ? cuff.speed(ar,a0,rho) : vein::speed(ar, a0, b, rho);
                sl = std::min(ul-cl, ur-cr);
                sr = std::max(ul+cl, ur+cr);
            } else {
                const double cl = arterialWaveSpeed(al, a0, b, rho);
                const double cr = arterialWaveSpeed(ar, a0, b, rho);
                const double ch = 0.5 * (cr + cl) - 0.125 * (ur - ul);
                const double ah = arterialAreaFromSpeed(ch, a0, b, rho);
#if defined(HREATS_HLL_SIMD)
                // The SIMD loop can evaluate both branches in every lane.
                // Factor the shock speed so its limit at ah == a is c,
                // without a 0/0 or cancellation of nearly equal potentials.
                sl = ul - (ah > al ? hll::shockSpeed(ch*ch, cl*cl) : cl);
                sr = ur + (ah > ar ? hll::shockSpeed(ch*ch, cr*cr) : cr);
#else
                sl = ul - cl;
                sr = ur + cr;
                if (ah > al) {
                    const double ml = std::sqrt(ah * al / (ah - al)
                        * (arterialPhi(ah, a0, b, rho) - arterialPhi(al, a0, b, rho)));
                    sl = ul - ml / al;
                }
                if (ah > ar) {
                    const double mr = std::sqrt(ah * ar / (ah - ar)
                        * (arterialPhi(ah, a0, b, rho) - arterialPhi(ar, a0, b, rho)));
                    sr = ur + mr / ar;
                }
#endif
            }
#ifndef USE_TRANSPORT
            if (sl >= 0.0) {
                fluxA[i] = ql;
                fluxQ[i] = momentum(ql, al, a0, b, rho);
            } else if (sr >= 0.0) {
                fluxA[i] = (sr * ql - sl * qr + sl * sr * (ar - al)) / (sr - sl);
                fluxQ[i] = (sr * momentum(ql, al, a0, b, rho)
                          - sl * momentum(qr, ar, a0, b, rho)
                          + sl * sr * (qr - ql)) / (sr - sl);
            } else {
                fluxA[i] = qr;
                fluxQ[i] = momentum(qr, ar, a0, b, rho);
            }
#else
            const double pl = cellPsir_hat[i - 1], pr = cellPsil_hat[i];
            const double ss = (sl * ar * (ur - sr) - sr * al * (ul - sl))
                            / (ar * (ur - sr) - al * (ul - sl));
            const double as = ar * (ur - sr) / (ss - sr);
            if (sl >= 0.0) {
                fluxA[i] = ql;
                fluxQ[i] = momentum(ql, al, a0, b, rho);
                fluxPsi[i] = ql * pl;
            } else if (ss >= 0.0) {
                fluxA[i] = ql + sl * (as - al);
                fluxQ[i] = momentum(ql, al, a0, b, rho) + sl * (as * ss - ql);
                fluxPsi[i] = ql * pl + sl * (as * pl - al * pl);
            } else if (sr >= 0.0) {
                fluxA[i] = qr + sr * (as - ar);
                fluxQ[i] = momentum(qr, ar, a0, b, rho) + sr * (as * ss - qr);
                fluxPsi[i] = qr * pr + sr * (as * pr - ar * pr);
            } else {
                fluxA[i] = qr;
                fluxQ[i] = momentum(qr, ar, a0, b, rho);
                fluxPsi[i] = qr * pr;
            }
#endif
        }
    };
    if (womersley) {
        if (integrated)
            throw std::logic_error("Womersley momentum requires synchronous boundary fluxes");
        // Subcritical HLL, with a common conservative flux and two independent
        // local histories. The history itself has no advective flux.
        for (int i=1; i<M; ++i) {
            const double al=cellAr_hat[i-1], ar=cellAl_hat[i];
            const double ql=cellQr_hat[i-1], qr=cellQl_hat[i];
            const double dl=womersley->right[i-1], dr=womersley->left[i];
            const double a0=A0Interface[i], b=betaInterface[i];
            const double cl=checkedProfileSpeed(al,ql,a0,b,dl,dt);
            const double cr=checkedProfileSpeed(ar,qr,a0,b,dr,dt);
            const double sl=std::min(ql/al-cl,qr/ar-cr);
            const double sr=std::max(ql/al+cl,qr/ar+cr);
            const double fl=getFluxMomentum(ql,al,a0,b,rho,dl);
            const double fr=getFluxMomentum(qr,ar,a0,b,rho,dr);
            fluxA[i]=(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl);
            fluxQ[i]=(sr*fl-sl*fr+sl*sr*(qr-ql))/(sr-sl);
        }
        checkedProfileSpeed(A0Star,Q0Star,A0Interface[0],betaInterface[0],endVariance(0),dt);
        checkedProfileSpeed(AMStar,QMStar,A0Interface[M],betaInterface[M],endVariance(M),dt);
    }
    else if (isCuff()) interior.operator()<false,true>();
    else if (isVein()) interior.operator()<true,false>();
    else interior.operator()<false,false>();


    //
    fluxA[0] = Q0Star;
    fluxQ[0] = getFluxMomentum(Q0Star, A0Star, A0Interface[0], betaInterface[0], rho, endVariance(0));
    fluxA[M] = QMStar;
    fluxQ[M] = getFluxMomentum(QMStar, AMStar, A0Interface[M], betaInterface[M], rho, endVariance(M));
    if(integrated) {
#ifdef USE_TRANSPORT
        throw std::logic_error("local time flux override does not support transport");
#endif
        fluxA[0]=integrated->leftA;fluxA[M]=integrated->rightA;
        fluxQ[0]=integrated->leftQ;fluxQ[M]=integrated->rightQ;
    }

    #ifdef USE_TRANSPORT
    fluxPsi[0] = Q0Star * Psi0Star;
    fluxPsi[M] = QMStar * PsiMStar;
    #endif


    if (isVein() || isCuff() || wellBalancedArtery) {
        const auto facePressure = [&](double a,int j) {
            if (isCuff()) return cuffFacePressure(j)+cuff.pressure(a,A0Interface[j]);
            return isVein() ? vein::pressure(a,A0Interface[j],betaInterface[j])
                : betaInterface[j]*(std::sqrt(a/A0Interface[j])-1.0);
        };
        for (int i = 0; i < M; ++i) {
            const double am = 0.5*(cellAl_hat[i]+cellAr_hat[i]);
            const double qm = 0.5*(cellQl_hat[i]+cellQr_hat[i]);
            double geometry = 0.0;
            if (A0Interface[i] != A0Interface[i+1] || betaInterface[i] != betaInterface[i+1] ||
                (isCuff() && cuffFacePressure(i) != cuffFacePressure(i+1))) {
                // Integrate dPhi/dx at constant mid-step pressure. This
                // cancels the pressure flux at rest, including in tapers.
                const double pm = 0.5*(facePressure(cellAl_hat[i],i)
                                     + facePressure(cellAr_hat[i],i+1));
                const auto equilibrium = [&](int j) {
                    if (isCuff()) return cuff.phi(cuff.area(pm-cuffFacePressure(j),A0Interface[j]),A0Interface[j],rho);
                    if (isVein()) {
                        const double a=A0Interface[j]*vein::ratioFromPressure(pm/betaInterface[j]);
                        return vein::phi(a,A0Interface[j],betaInterface[j],rho);
                    }
                    const double ratio=1.0+pm/betaInterface[j];
                    if (!std::isfinite(ratio) || ratio<=0)
                        throw std::runtime_error("arterial equilibrium pressure outside wall-law branch");
                    return arterialPhi(A0Interface[j]*ratio*ratio,A0Interface[j],betaInterface[j],rho);
                };
                geometry = equilibrium(i+1) - equilibrium(i);
            }
            RHSA[i] = -(fluxA[i+1]-fluxA[i])/dx;
            const double freeRate=(geometry - (fluxQ[i+1]-fluxQ[i]))/dx;
            if (unsteadyWall()) {
                const auto wall=wallStep(i,dt,Q[i],A[i],dt*RHSA[i],dt*freeRate);
                RHSQ[i] = freeRate-wallDragScale()*wall.meanShearVelocity;
                womersley->trial[i]=wall.next;
            } else {
                RHSQ[i] = freeRate + Cf*qm/am;
            }
#ifdef USE_TRANSPORT
            RHSPSI[rungeKuttaStep][i] = -(fluxPsi[i+1]-fluxPsi[i])/dx;
#endif
        }
        return;
    }

    // source term
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
 for(size_t i=0;i<M;++i){
    Asource[i] = A[i]-0.5*dt*deltaQ[i];
    double ctmp = getWaveSpeed(A[i],A0[i],beta[i],rho);
    double utmp = Q[i]/A[i];
    Qsource[i] = Q[i]+0.5*dt*( -(-utmp*utmp+ctmp*ctmp)*deltaA[i]-2*utmp*deltaQ[i]
                                +Cf*utmp
                       + A[i]/rho*( dbetadx[i] - std::sqrt(A[i])*dbetaDivideSqrtA0dx[i]) );         
                //  + A[i]/rho*( dbetaSqrtA0dx[i] - std::sqrt(A[i])*dbetadx[i]) );
    #ifdef USE_TRANSPORT
    // Psisource[i] = 0.0; // psi to calculate source term
    #endif 
}

#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
 for(size_t i=0;i<M;++i){
     RHSA[i] = - (fluxA[i+1]-fluxA[i])/dx;
     RHSQ[i] = - (fluxQ[i+1]-fluxQ[i])/dx+Cf*Qsource[i]/Asource[i]
  + Asource[i]/rho*( dbetadx[i] - 2./3. * std::sqrt(Asource[i])*dbetaDivideSqrtA0dx[i] );
    //  + Asource[i]/rho*( dbetaSqrtA0dx[i] - 2./3. * std::sqrt(Asource[i])*dbetadx[i] );

#ifdef USE_TRANSPORT
    RHSPSI[rungeKuttaStep][i] = - (fluxPsi[i+1]-fluxPsi[i])/dx;  // need source term future 20250806
#endif
 }
    // for(size_t i=0;i<M+1;++i) {
    //     std::cout << fluxA[i] << " ";
    // }
    // std::cout << std::endl;
    // for(size_t i=0;i<M+1;++i) {
    //     std::cout << fluxQ[i] << " ";
    // }
    // std::cout << std::endl;
}


// // MUSCL-hancock local lax-friedrichs flux
// void Artery::RHS(std::vector<double> &Q, std::vector<double> &A, double dt, int rungeKuttaStep){

//     // double AHatStar, CHatStar, SStar, AStar;
//     // double SL, SR, ML, MR;
//     double localmaxU;
//     double interfaceUl, interfaceUr;
//     double interfaceCl, interfaceCr;
// #if defined(_OPENMP)
// #pragma omp simd
// #endif
//     for(size_t i=1;i<M;++i)
//     {
//         interfaceAl[i  ] = cellAr_hat[i-1];
//         interfaceAr[i  ] = cellAl_hat[i  ];
//         interfaceQl[i  ] = cellQr_hat[i-1];
//         interfaceQr[i  ] = cellQl_hat[i  ];
//     }

//     for(size_t i=1;i<M;++i){
//     // for(size_t i=0;i<M+1;++i){

//         interfaceUl = interfaceQl[i  ]/interfaceAl[i  ];
//         interfaceUr = interfaceQr[i  ]/interfaceAr[i  ];
//         interfaceCl = getWaveSpeed(interfaceAl[i  ], A0Interface[i], betaInterface[i], rho);
//         interfaceCr = getWaveSpeed(interfaceAr[i  ], A0Interface[i], betaInterface[i], rho);
//         localmaxU = std::max( std::fabs(interfaceUl) + interfaceCl,
//                               std::fabs(interfaceUr) + interfaceCr );

//         fluxA[i] = (interfaceQl[i  ] + interfaceQr[i  ])*0.5
//                     - 0.5*localmaxU*(interfaceAr[i  ]-interfaceAl[i  ]);
//         fluxQ[i] = (getFluxMomentum(interfaceQl[i  ], interfaceAl[i  ], A0Interface[i], betaInterface[i], rho) +
//                     getFluxMomentum(interfaceQr[i  ], interfaceAr[i  ], A0Interface[i], betaInterface[i], rho))*0.5
//                     - 0.5*localmaxU*(interfaceQr[i  ]-interfaceQl[i  ]);
//     }

//     //
//     fluxA[0] = Q0Star;
//     fluxQ[0] = getFluxMomentum(Q0Star, A0Star, A0Interface[0], betaInterface[0], rho);
//     fluxA[M] = QMStar;
//     fluxQ[M] = getFluxMomentum(QMStar, AMStar, A0Interface[M], betaInterface[M], rho);



//     // source term
// #if defined(_OPENMP)
// #pragma omp simd
// #endif
//  for(size_t i=0;i<M;++i){
//     Asource[i] = A[i]-0.5*dt*deltaQ[i];
//     double ctmp = getWaveSpeed(A[i],A0[i],beta[i],rho);
//     double utmp = Q[i]/A[i];
//     Qsource[i] = Q[i]+0.5*dt*( -(-utmp*utmp+ctmp*ctmp)*deltaA[i]-2*utmp*deltaQ[i]
//                                 +Cf*utmp
//                        + A[i]/rho*( dbetadx[i] - std::sqrt(A[i])*dbetaDivideSqrtA0dx[i]) );         
//                 //  + A[i]/rho*( dbetaSqrtA0dx[i] - std::sqrt(A[i])*dbetadx[i]) );
// }

// #if defined(_OPENMP)
// #pragma omp simd
// #endif
//  for(size_t i=0;i<M;++i){
//      RHSA[rungeKuttaStep][i] = - (fluxA[i+1]-fluxA[i])/dx;
//      RHSQ[rungeKuttaStep][i] = - (fluxQ[i+1]-fluxQ[i])/dx+Cf*Qsource[i]/Asource[i]
//   + Asource[i]/rho*( dbetadx[i] - 2./3. * std::sqrt(Asource[i])*dbetaDivideSqrtA0dx[i] );
//     //  + Asource[i]/rho*( dbetaSqrtA0dx[i] - 2./3. * std::sqrt(Asource[i])*dbetadx[i] );
//  }

// }

void Artery::updateC0D() {
    C0D = 0.0;
    for (size_t i=0;i<M;++i) {
        C0D += ( Aold[i  ]/rho/std::pow(c[i  ], 2) )*dx;
    }
}

// at start of solv
void Artery::dataToOld()
{
    // Previous area is required by the viscoelastic model.
    if (visco)
        std::copy(Aold.begin(), Aold.end(), visco->previousArea.begin());

#ifdef USE_TRANSPORT
    std::copy(
        Psi.begin(),
        Psi.end(),
        Psiold.begin()
    );

    std::copy(
        APsi.begin(),
        APsi.end(),
        APsiold.begin()
    );
#endif
}



// use one step euler
void Artery::solverEuler(double dt, Workspace::Euler& work,
    const eon::cardio1d::BoundaryFluxAverage* integrated){

    RHS(this->Qold, 
        this->Aold, 
        #ifdef USE_TRANSPORT
        this->Psi,
        #endif
        dt, 0, work, integrated);
    // Freeze the same pre-step end tractions used in the pressure solves
    // before overwriting either field. No additional history on rollback.
    const double leftStress = endViscousPressure(false), rightStress = endViscousPressure(true);
    // Reject the entire trial before evaluating a singular wall law. Never
    // repair a negative cell by adding volume behind the flux register.
    if (womersley) {
        for (int i=0; i<M; ++i) {
            const double a=Aold[i]+dt*work.RHSA[i], q=Qold[i]+dt*work.RHSQ[i];
            if (!(a>0.)) throw std::domain_error(name + ": non-positive Womersley update area");
            auto& next = womersley->trial[i];
            if (!unsteadyWall())
                next = womersley->history[i].advanced(
                    Qold[i]/Aold[i],q/a,dt*M_PI*mu/(rho*A0[i]));
            const double d=next.variance();
            checkedProfileSpeed(a,q,A0[i],beta[i],d,dt);
            womersley->midpoint[i]=d;
        }
        womersley->history.swap(womersley->trial);
        womersley->variance.swap(womersley->midpoint);
        womersley->left.front()=womersley->variance.front();
        womersley->right.back()=womersley->variance.back();
    }
    if (cslReconstruction) for (int i=0; i<M; ++i) {
        const double area=Aold[i]+dt*work.RHSA[i], flow=Qold[i]+dt*work.RHSQ[i];
        if (!(area>0. && std::isfinite(area) &&
              std::abs(flow/area)<getWaveSpeed(area,A0[i],beta[i],rho)))
            throw std::domain_error(name + ": invalid or supercritical characteristic update");
    }
    if (isCuff()) for(int i=0;i<M;++i) {
        const double a=Aold[i]+dt*work.RHSA[i];
        if (!(a>0. && a/A0[i]<cuff.wall.limit()))
            throw std::domain_error(name+": cuff area outside wall domain at cell "+std::to_string(i));
    }
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
    for(size_t i=0;i<M;++i){
        Aold[i] = Aold[i] + dt*work.RHSA[i];
        Qold[i] = Qold[i] + dt*work.RHSQ[i];
        #ifdef USE_TRANSPORT
        APsi[i] = APsi[i] + dt*RHSPSI[0][i];
        Psi[i] = APsi[i]/Aold[i];
        #endif
    }

    if (visco) {
        solveVisco(dt, work, leftStress, rightStress);
    }
    #ifdef USE_TRANSPORT
    // solve diffusion of Psi
    // if(diffusionPsiFlag){
    // }
    #endif
    double maxSpeed = 0.0;
    int firstBad = M;
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd reduction(max:maxSpeed) reduction(min:firstBad)
#endif
    for (int i = 0; i < M; ++i) {
        U[i] = Qold[i]/Aold[i];
        c[i] = getWaveSpeed(Aold[i], A0[i], beta[i],rho);
        const double speed = std::abs(U[i]) + c[i];
        if (!(Aold[i] > 0.0) || !(speed > 0.0) || !std::isfinite(speed))
            firstBad = std::min(firstBad, i);
        maxSpeed = std::max(maxSpeed, speed);
    }
    badCell = firstBad == M ? -1 : firstBad;
    if (womersley) {
        for (int i=0; i<M; ++i)
            maxSpeed = std::max(maxSpeed,std::abs(U[i])+wm::speed(c[i],womersley->variance[i]));
    }
    maxCharacteristicSpeed = maxSpeed;
    if (trackC0D) {
        const double previous = C0D;
        updateC0D();
        C0D = std::min(previous, C0D);
    }
}

// Sample before the next dataToOld(), while previousArea is still the previous step.
void Artery::sampleDerived(double dt) {
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
    for (int i = 0; i < M; ++i) {
        P[i] = pressureAt(i, dt);
        WSS[i] = wallShearAt(i);
    }
}

double Artery::endViscousPressure(bool right) const {
    if (!visco || !visco->gradientEnds) return 0.;
    return eon::cardio1d::kelvin_voigt::gradientPressure<double>(
        Aold,Qold,A0,visco->Cv,dx,rho,right,[](double x){return std::sqrt(x);});
}

void Artery::solveVisco(double dt, Workspace::Euler& work, double left, double right) {
    if (visco->kelvinVoigt) {
        if (visco->gradientEnds)
            eon::cardio1d::kelvin_voigt::applyEndPressure<double>(Aold,Qold,dx,rho,dt,left,right);
        eon::cardio1d::kelvin_voigt::diffuse<double>(
            Aold, Qold, A0, visco->Cv, dx, dt, work.Asource,
            [](double x) { return std::sqrt(x); });
        return;
    }
    // The Euler update, including any transported scalar, has consumed both
    // sources and both RHS arrays. Thomas overwrites all M entries before use.
    auto& aaa = work.Asource;
    auto& bbb = work.Qsource;
    auto& ccc = work.RHSA;
    auto& ddd = work.RHSQ;
    const auto& Cv = visco->Cv;
    double coef;
    for(size_t i=1;i<M-1;++i){
        coef = dt*Cv[i]/2/dx/dx;
        aaa[i] = -coef;
        bbb[i] = (1+2*coef);
        ccc[i] = -coef;
        ddd[i] = coef*Qold[i-1]+(1-2*coef)*Qold[i]+coef*Qold[i+1];
    }
    coef = dt*Cv[0]/2/dx/dx;
    aaa[0] = 0.;
    bbb[0] = (1+coef);
    ccc[0] = -coef;
    ddd[0] = (1-coef)*Qold[0]+coef*Qold[1];
    coef = dt*Cv[M-1]/2/dx/dx;
    aaa[M-1] = -coef;
    bbb[M-1] = (1+coef);
    ccc[M-1] = 0.;
    ddd[M-1] = coef*Qold[M-2]+(1-coef)*Qold[M-1];
    thomas(aaa.data(), bbb.data(), ccc.data(), ddd.data(), M);
    for(size_t i=0;i<M;++i){
        Qold[i] = ddd[i];
    }
};


// void Artery::printAxt (std::ofstream &outFile, double t)
// {
//   // for (int i=0; i<M; i++)
//   // {
//   //   outFile << t << " " << x0[i] << " " << Aold[i] << "\n";
//   // }
//     for (int i : outputIndex)
//     {
//         outFile << t << " " << x0[i] << " " << Aold[i] << "\n";
//     }
// }

// void Artery::printQxt (std::ofstream &outFile, double t)
// {
//   // for (int i=0; i<M; i++)
//   // {
//   //   outFile << t << " " << x0[i] << " " << Qold[i] << "\n";
//   // }
//     for (int i : outputIndex)
//     {
//         outFile << t << " " << x0[i] << " " << Qold[i] << "\n";
//     }
// }

// void Artery::printPxt (std::ofstream &outFile, double t)
// {
//   // for (int i=0; i<M; i++)
//   // {
//   //   outFile << t << " " << x0[i] << " " << P[i] << "\n";
//   // }
//     for (int i : outputIndex)
//     {
//         outFile << t << " " << x0[i] << " " << P[i] << "\n";
//     }
// }

// void Artery::printCxt (std::ofstream &outFile, double t)
// {
//   // for (int i=0; i<M; i++)
//   // {
//   //   outFile << t << " " << x0[i] << " " << c[i] << "\n";
//   // }
//     for (int i : outputIndex)
//     {
//         outFile << t << " " << x0[i] << " " << c[i] << "\n";
//     }
// }

// void Artery::printUxt (std::ofstream &outFile, double t)
// {
//   // for (int i=0; i<M; i++)
//   // {
//   //   outFile << t << " " << x0[i] << " " << U[i] << "\n";
//   // }
//     for (int i : outputIndex)
//     {
//         outFile << t << " " << x0[i] << " " << U[i] << "\n";
//     }
// }

double Artery::getMinDtLocal() {
    double dt = dx / maxCharacteristicSpeed;
    // Limit the damping time scale even with the implicit wall update, to
    // resolve decay in narrow vessels. The diffusive poles impose no explicit CFL.
    if ((isCuff() || womersley) && Cf<0.) dt=std::min(dt,*std::min_element(Aold.begin(),Aold.end())/(-Cf));
    if (!(dt > 0.0) || !std::isfinite(dt))
        throw std::runtime_error(name + ": invalid local CFL limit");
    return dt;
}

double getMinDtGlobal(Artery *const artery[], int NumArtery) {
    double minDt = std::numeric_limits<double>::infinity();
    for (int i = 0; i < NumArtery; ++i)
        minDt = std::min(minDt, artery[i]->getMinDtLocal());
    return minDt;
}

