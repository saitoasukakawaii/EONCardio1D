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
#include <Artery.h>
#if defined(HREATS_HLL_ALGEBRA) && !defined(USE_TRANSPORT)
#include "HllFlux.h"
#endif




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
    const auto reconstruction=node["reconstruction"].as<std::string>("legacy");
    if(reconstruction!="legacy"&&reconstruction!="mc")invalid("reconstruction must be legacy or mc");
    mcReconstruction=reconstruction=="mc";
#ifdef USE_TRANSPORT
    if(mcReconstruction)invalid("mc reconstruction is not qualified for transport");
#endif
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
        else if (rTypeStr=="EXP" || rTypeStr=="exp" ||
                 rTypeStr=="EXPONENTIAL" || rTypeStr=="exponential")
        {
            rType = radiusType::EXPONENTIAL;
        }
        else invalid("unknown radiusType");
    }
    const auto kind = configValue(node, "vesselType", std::string("artery"),
                                  node["label"].as<std::string>());
    if (kind == "vein" || kind == "VEIN") {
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
        invalid("vesselType must be artery or vein");
    } else if (node["K"]) {
        invalid("K requires vesselType: vein");
    } else if (!node["E"])
    {
        EType = StiffnessType::OLUFSEN;
        rType = radiusType::EXPONENTIAL;
    }else
    {
        EType = StiffnessType::DEFAULT;
        E= node["E"].as<double>();
        if (!positive(E)) invalid("invalid E");
    }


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
    if (isVein()) {
        if (Pdiastole != 0.0) invalid("vein requires Pd=0, use Pext and Pinit in Pa");
        if (!std::isfinite(Pext0) || !std::isfinite(initialP)) invalid("invalid Pext or Pinit");
    }
    for (size_t i=0;i<M;++i) {
        Pext[i] = Pext0;
    }
    pressurization = node["pressurization"].as<bool>(false);
    wellBalancedArtery = node["wellBalancedArtery"].as<bool>(false);
    if (wellBalancedArtery) {
        if (isVein() || pressurization || node["viscoelastic"].as<bool>(false) || node["phi_visco"] ||
            config["Pressurization"] || config["testCase"].as<std::string>("default")!="default")
            invalid("wellBalancedArtery supports ordinary elastic arterial vessels with static external pressure");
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
    }else {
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
    if (!isVein() && node["Pinit"]) {
        if (!std::isfinite(initialP) || config["testCase"].as<std::string>("default")!="default")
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


        const double speed = std::abs(U[i]) + c[i];
        if (!positive(Aold[i]) || !positive(speed)) invalid("invalid initial state");
        maxCharacteristicSpeed = std::max(maxCharacteristicSpeed, speed);
    }
    // center base node
    for(size_t i=0;i<M+1;++i){
        initC0Interface[i] = getWaveSpeed(AinitInterface[i], A0Interface[i], betaInterface[i],rho);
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

    if (node["viscoelastic"].as<bool>(false) || node["phi_visco"]) {
        visco = std::make_unique<ViscoelasticState>(Aold);
        auto& Cv = visco->Cv;
        if (node["phi_visco"]) {
            const double phi_visco = node["phi_visco"].as<double>();
            for(size_t i=0;i<M;++i){
                Cv[i]=2.0*phi_visco*h0[i]/rho/R0[i]/3.0;
            }
        }else {
            for(size_t i=0;i<M;++i){
                double gammaTmp=0.00150*0.5/R0[i] + 0.6;   // gamma = 2/3 \sqrt{\pi} \phi h_0
                Cv[i]=gammaTmp/(rho*sqrt(A0[i]));
            }
        }

    }


    R_proximal = node["R_proximal"].as<double>(0.0);
    R_distal = node["R_distal"].as<double>(0.0);
    if( R_proximal<0 || R_distal<0 ){
       std::cerr << "node resistance of proximal or distal should be positive!" << std::endl;
       exit(EXIT_FAILURE);
    }


    name = node["label"].as<std::string>();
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
    // use for Reflection
    RT=0.;
    if (node["RT"]) {
        RT = node["RT"].as<double>();
        if (RT>1 || RT<0)
        {
            std::cerr << "RT must be 0<=RT<=1! Rt= " << RT << "\n";
            exit(EXIT_FAILURE);
        }
        std::cout << "Reflection with given RT: "
                  << RT << ".\n";
    }else{
        std::cerr << "set reflection type, but no RT value!\n";
        exit(EXIT_FAILURE);
    }
}

void Artery::initialResistance(const YAML::Node &node)
{
    // use for Resistance
    R_TOT=0.;
    Pout = node["Pout"] ? node["Pout"].as<double>() : 0.;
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
        std::cerr << "set resistance type, but no R1 or R_TOT!\n";
        exit(EXIT_FAILURE);
    }
    if (R_TOT<0.)
    {
        std::cerr << "Resistance must be R>0! R_TOT= " << R_TOT << "\n";
        exit(EXIT_FAILURE);
    }
}

void Artery::initialWK3(const YAML::Node &node)
{
    // use for wk3
    // A venous segment starts with Q=0, hence Pc(0)=P(L,0) across R1.
    Pc = isVein() ? P.back() : 0.0;
    R_TOT=0.; R1=0.; R2=0.; Cc=0.;
    Pout = node["Pout"].as<double>(0.);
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
        std::cerr << "wk3 must give Cc, R1 or R_TOT at least.\n";
        exit(EXIT_FAILURE);
    }
    // Check fixed RCR values before any OpenMP boundary loop.
    if (!std::isfinite(R1) || R1 <= 0.0 || !std::isfinite(R2) || R2 <= 0.0 ||
        !std::isfinite(Cc) || Cc <= 0.0 || !std::isfinite(Pout))
        throw std::invalid_argument(name + ": invalid WK3 parameters");
}

void Artery::initialSST(const YAML::Node &node, int _tmstps, double _Period)
{
    int tmstps = _tmstps;
    double Period_cgs = _Period*q_cgs/Lr3_cgs;

    tree = std::make_unique<StructureTreeState>();
    tree->yy.resize(tmstps);
    tree->pL.assign(tmstps, 0.0);
    double alphaST, betaST;

    if ( node["asym"] && node["expo"] )
    {
        double asym   = node["asym"].as<double>();
        double expo   = node["expo"].as<double>();
        betaST  = std::pow( std::pow(asym, expo/2) + 1.0 , -1/expo);
        alphaST = std::sqrt(asym)*betaST;
    }else if ( node["beta"] && node["alpha"] )
    {
        betaST  = node["beta"].as<double>();
        alphaST = node["alpha"].as<double>();
    }else
    {
        double asym   = 0.4048;
        double expo   = 2.7;
        betaST  = std::pow( std::pow(asym, expo/2) + 1.0 , -1/expo);
        alphaST = std::sqrt(asym)*betaST;
    }
    // fa1  = 1.89e+07,         unit: g s^-2 cm^-1 to kg s^-2 m^-1
    // fa2  = -18.34,           unit: cm^-1 to m^-1
    // fa3  = 3.53e+06,         unit: g s^-2 cm^-1 to kg s^-2 m^-1
    const double fa1 = node["fa1"] ? node["fa1"].as<double>() : 1.89e+06;
    double fa1_cgs = fa1*10; // unit: kg s^-2 m^-1 to g s^-2 cm^-1
    const double fa2 = node["fa2"] ? node["fa2"].as<double>() : -1834;
    double fa2_cgs = fa2/100; // unit: m^-1 to cm^-1
    const double fa3 = node["fa3"] ? node["fa3"].as<double>() : 3.53e+05;
    double fa3_cgs = fa3*10; // unit: kg s^-2 m^-1 to g s^-2 cm^-1

    double rmin = node["rmin"] ? node["rmin"].as<double>() : 0.0003; // unit: m
    if (rmin>=Rd)
    {
        std::cerr << "too large rmin, check value and unit!!!\n"
        << "rmin value is: " << rmin;
        exit(EXIT_FAILURE);
    }

    rmin = rmin*100;    // unit : m to cm
    // double rho_cgs = rho/1000; // unit : kg m^{-3} to g cm^{-3}
    // double mu_cgs = mu*10;      // Pa s^{-1} to g cm^{-1} s^{-2}
    double rho_cgs = 1.055;
    double mu_cgs = 0.049;
    double r_root = Rd*100; // unit : m to cm
    double _Lr = Lr_cgs;
    double _Fr2 = Fr2_cgs;
    double _q = q_cgs;
    double _g = g_cgs;
    double _trmrst = node["trmrst"] ? node["trmrst"].as<double>() : 0; // resistance unit:
    impedance_driver_(&tmstps, &Period_cgs,
                        &alphaST, &betaST,
                        &fa1_cgs, &fa2_cgs, &fa3_cgs,
                        &rho_cgs, &mu_cgs,
                        &r_root, &rmin,
                        tree->yy.data(), &_Lr, &_Fr2, &_q, &_g, &_trmrst);
    Pout = node["Pout"].as<double>(0.);
}
void Artery::initialSTOutput()
{
    std::string STFileName = dirName + name + "_pL.dat";
    auto& STFile = tree->output;
    STFile.open(STFileName, std::ios::out | std::ios::trunc);
    if (STFile.is_open()) {
        STFile << std::fixed << std::setw(15) << std::setprecision(10);
    } else {
        std::cerr << "Error opening " << STFileName << " for writing.\n";
        exit(EXIT_FAILURE);
    }
}

void Artery::writeST(const TimeInfo &timeInfo)
{
    tree->output << timeInfo.tstart << " " << tree->pL[timeInfo.stSlot()] << "\n";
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
    // For an artery use p-Pext-Pd; the offset is constant in each vessel.
    std::span<const double> limitedField = A;
    if (isVein() || wellBalancedArtery) {
        for (int i = 0; i < M; ++i)
            cellAl[i] = isVein() ? vein::pressure(A[i], A0[i], beta[i])
                : beta[i]*(std::sqrt(A[i]/A0[i])-1.0);
        limitedField = std::span<const double>(cellAl).first(M);
    }

    dA[0] = 0; dA[M] = 0; dQ[0] = 0; dQ[M] = 0;
    #ifdef USE_TRANSPORT
        dPsi[0] = 0; dPsi[M] = 0;
    #endif
#if defined(_OPENMP)
#pragma omp simd
#endif
    for(size_t i=0;i<M-1;++i){
        dA[i+1] = limitedField[i+1] - limitedField[i];
        dQ[i+1] = Q[i+1] - Q[i];
        #ifdef USE_TRANSPORT
        dPsi[i+1] = Psi[i+1] - Psi[i];
        #endif
    }
#if defined(_OPENMP)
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
    // for(size_t i=0;i<M;++i){
    //     if(fabs(dA[i+1]) < 1e-8)
    //         rA[i] = 1.0 * (dA[i] > 0 ? INT_MAX : -INT_MAX);
    //     else
    //         rA[i] = dA[i] / dA[i+1];
    //     if(fabs(dQ[i+1]) < 1e-8)
    //         rQ[i] = 1.0 * (dQ[i] > 0 ? INT_MAX : -INT_MAX);
    //     else
    //         rQ[i] = dQ[i] / dQ[i+1];
    // }
#if defined(_OPENMP)
#pragma omp simd
#endif
    for(size_t i=0;i<M;++i){
        phirA[i] = superbee(rA[i]);
        phirQ[i] = superbee(rQ[i]);
        #ifdef USE_TRANSPORT
        phirPsi[i] = superbee(rPsi[i]);
        #endif
    }
    // for(size_t i=0;i<M;++i){
    //     phirA[i] = minmod(rA[i]);
    //     phirQ[i] = minmod(rQ[i]);
    //     #ifdef USE_TRANSPORT
    //     phirPsi[i] = minmod(rPsi[i]);
    //     #endif
    // }
#if defined(_OPENMP)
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
    if(mcReconstruction) {
        // A single symmetric slope at both faces. Keep pressure limiting in
        // veins (limitedField above), and preserve the original Hancock step.
        for(int i=0;i<M;++i) {
            const double a=mcIncrement(dA[i],dA[i+1])/dx;
            const double q=mcIncrement(dQ[i],dQ[i+1])/dx;
            deltaA[i]=deltaAdeltaXl[i]=deltaAdeltaXr[i]=a;
            deltaQ[i]=deltaQdeltaXl[i]=deltaQdeltaXr[i]=q;
        }
    }
#if defined(_OPENMP)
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
    if (isVein() || wellBalancedArtery) {
        // Hancock predictor in (A,Q), using A/rho * dp/dx directly.
        // Both reconstructions at a common face use its own reference law.
        const auto faceArea = [&](double pressure,int j) {
            if (isVein()) return A0Interface[j]*vein::ratioFromPressure(pressure/betaInterface[j]);
            const double radiusRatio=1.0+pressure/betaInterface[j];
            if (!std::isfinite(radiusRatio) || radiusRatio<=0)
                throw std::runtime_error("arterial pressure left invertible wall-law branch");
            return A0Interface[j]*radiusRatio*radiusRatio;
        };
        const double halfStep = 0.5*dt/dx;
        for (int i = 0; i < M; ++i) {
            const double dp = cellAr[i]-cellAl[i];
            const double al = faceArea(cellAl[i],i);
            const double ar = faceArea(cellAr[i],i+1);
            const double ql = cellQl[i], qr = cellQr[i];
            const double da = -halfStep*(qr-ql);
            const double dq = -halfStep*(qr*qr/ar - ql*ql/al + A[i]/rho*dp)
                              + 0.5*dt*Cf*Q[i]/A[i];
            if (al+da > 0.0 && ar+da > 0.0 && A[i]+da > 0.0) {
                cellAl[i] = al;
                cellAr[i] = ar;
                cellAl_hat[i] = al+da;
                cellAr_hat[i] = ar+da;
                cellQl_hat[i] = ql+dq;
                cellQr_hat[i] = qr+dq;
            } else {
                // Fall back locally to a constant pressure/flow reconstruction.
                const double psi = isVein() ? vein::pressure(A[i], A0[i], beta[i])
                    : beta[i]*(std::sqrt(A[i]/A0[i])-1.0);
                cellAl[i] = cellAl_hat[i] = faceArea(psi,i);
                cellAr[i] = cellAr_hat[i] = faceArea(psi,i+1);
                cellQl[i] = cellQr[i] = cellQl_hat[i] = cellQr_hat[i] = Q[i];
            }
        }
    } else {
        // MUSCL-hancock reconstruct
#if defined(_OPENMP)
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

// MUSCL-hancock-HLLC flux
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
    const auto interior = [&]<bool venous>() {
        const auto momentum = [](double q, double a, double a0, double k, double density) {
            if constexpr (venous) return q*q/a + vein::phi(a, a0, k, density);
            else return q*q/a + arterialPhi(a, a0, k, density);
        };
#if defined(_OPENMP) && defined(HREATS_HLL_SIMD) && !defined(USE_TRANSPORT)
#pragma omp simd
#endif
        for (int i = 1; i < M; ++i) {
            const double al = cellAr_hat[i - 1], ar = cellAl_hat[i];
            const double ql = cellQr_hat[i - 1], qr = cellQl_hat[i];
#if defined(HREATS_HLL_ALGEBRA) && !defined(USE_TRANSPORT)
            if constexpr (!venous) {
                const auto flux = hll::evaluate(al, ql, ar, qr, A0Interface[i], betaInterface[i], rho);
                fluxA[i] = flux.area;
                fluxQ[i] = flux.momentum;
                continue;
            }
#endif
            const double a0 = A0Interface[i], b = betaInterface[i];
            const double ul = ql / al, ur = qr / ar;
            double sl, sr;
            if constexpr (venous) {
                // Two-sided HLL bounds. The arterial c-star estimate requires
                // a monotone c(A), which does not hold for a collapsible tube.
                const double cl = vein::speed(al, a0, b, rho);
                const double cr = vein::speed(ar, a0, b, rho);
                sl = std::min(ul-cl, ur-cr);
                sr = std::max(ul+cl, ur+cr);
            } else {
                const double cl = arterialWaveSpeed(al, a0, b, rho);
                const double cr = arterialWaveSpeed(ar, a0, b, rho);
                const double ch = 0.5 * (cr + cl) - 0.125 * (ur - ul);
                const double ah = arterialAreaFromSpeed(ch, a0, b, rho);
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
    if (isVein()) interior.operator()<true>();
    else interior.operator()<false>();


    //
    fluxA[0] = Q0Star;
    fluxQ[0] = getFluxMomentum(Q0Star, A0Star, A0Interface[0], betaInterface[0], rho);
    fluxA[M] = QMStar;
    fluxQ[M] = getFluxMomentum(QMStar, AMStar, A0Interface[M], betaInterface[M], rho);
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


    if (isVein() || wellBalancedArtery) {
        const auto facePressure = [&](double a,int j) {
            return isVein() ? vein::pressure(a,A0Interface[j],betaInterface[j])
                : betaInterface[j]*(std::sqrt(a/A0Interface[j])-1.0);
        };
        for (int i = 0; i < M; ++i) {
            const double am = 0.5*(cellAl_hat[i]+cellAr_hat[i]);
            const double qm = 0.5*(cellQl_hat[i]+cellQr_hat[i]);
            double geometry = 0.0;
            if (A0Interface[i] != A0Interface[i+1] || betaInterface[i] != betaInterface[i+1]) {
                // Integrate dPhi/dx at constant mid-step pressure. This
                // cancels the pressure flux at rest, including in tapers.
                const double pm = 0.5*(facePressure(cellAl_hat[i],i)
                                     + facePressure(cellAr_hat[i],i+1));
                const auto equilibrium = [&](int j) {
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
            RHSQ[i] = (geometry - (fluxQ[i+1]-fluxQ[i]))/dx + Cf*qm/am;
#ifdef USE_TRANSPORT
            RHSPSI[rungeKuttaStep][i] = -(fluxPsi[i+1]-fluxPsi[i])/dx;
#endif
        }
        return;
    }

    // source term
#if defined(_OPENMP)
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

#if defined(_OPENMP)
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
#if defined(_OPENMP)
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
        solveVisco(dt, work);
    }
    #ifdef USE_TRANSPORT
    // solve diffusion of Psi
    // if(diffusionPsiFlag){
    // }
    #endif
    double maxSpeed = 0.0;
    int firstBad = M;
#if defined(_OPENMP)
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
    maxCharacteristicSpeed = maxSpeed;
    if (trackC0D) {
        const double previous = C0D;
        updateC0D();
        C0D = std::min(previous, C0D);
    }
}

// Sample before the next dataToOld(), while previousArea is still the previous step.
void Artery::sampleDerived(double dt) {
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i = 0; i < M; ++i) {
        P[i] = pressureAt(i, dt);
        WSS[i] = get_WSS(Qold[i], Aold[i]);
    }
}

void Artery::solveVisco(double dt, Workspace::Euler& work) {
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
    const double dt = dx / maxCharacteristicSpeed;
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

// dont used
// void Riemann(Eigen::Vector4d &USTAR, double beta, double A0, double Pext, double rho)
// {
// // Left and Right of interface
//     bool ok = false;
//     size_t j=0;
//
//     Eigen::VectorXd U(4);
//     U = USTAR;
//
//     double WM2 = U(0)
//                     + 4*getWaveSpeed(U(2),
//                         beta,
//                         rho);
//     double W01 = U(1)
//                     - 4*getWaveSpeed(U(3),
//                         beta,
//                         rho);
//
//
//
// struct My_Func : Functor<double> {
//
//     double WM2, W01;
//     double beta, A0, rho, Pext;
//         My_Func(double _WM2, double _W01, double _beta, double _A0 , double _rho, double _Pext)
//         : Functor<double> (4,4),
//         WM2(_WM2), W01(_W01),
//         beta(_beta), A0(_A0), rho(_rho), Pext(_Pext){}
//         int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
//             // u1 u2 A1 A2
//             F(0) = U(0)
//                     + 4*getWaveSpeed(U(2), beta, rho)
//                         -WM2;    // parent W2
//
//             F(1) = U(1)
//                     - 4*getWaveSpeed(U(3), beta, rho)
//                               -W01;    // daughter1 W11
//
//             F(2) = U(0)*U(2)-U(1)*U(3);    // flow rate is same
//
//             F(3) = ( getPressure(U(2),
//                                         A0,
//                                         beta,
//                                         Pext,
//                                         Pdiastole)
//                           +0.5*rho*std::pow(U(0),2) )
//                         /rho/gravity/Lr
//                   - ( getPressure(U(3),
//                                   A0,
//                                   beta,
//                                   Pext,
//                                   Pdiastole)
//                      +0.5*rho*std::pow(U(1),2) )
//                         /rho/gravity/Lr;    // total pressure is same, P_p = P_d1
//             return 0;
//         }
//
//         int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
//
//             // u1 u2 A1 A2
//             Jac(0,0) = 1.;      // dF(0)/dU(0)
//             Jac(0,2) =+getWaveSpeed(U(2),
//                                             beta,
//                                             rho)/U(2);      // dF(0)/dU(2)
//
//             Jac(1,1) = 1.;      // dF(1)/dU(1)
//             Jac(1,3) =-getWaveSpeed(U(3),
//                                             beta,
//                                             rho)/U(3);      // dF(1)/dU(3)
//
//             Jac(2,0) =  U(2);                              // dF(2)/dU(0)
//             Jac(2,1) = -U(3);                              // dF(2)/dU(1)
//             Jac(2,2) =  U(0);         // dF(2)/dU(2)
//             Jac(2,3) = -U(1);         // dF(2)/dU(3)
//
//             Jac(3,0) =   U(0)/gravity/Lr;;                // dF(3)/dU(0)
//             Jac(3,1) = - U(1)/gravity/Lr;;               // dF(3)/dU(1)
//             Jac(3,2) = +  0.5 * beta
//                                         /std::pow(U(2),0.5)
//                                         /rho/gravity/Lr; // dF(3)/dU(2)
//             Jac(3,3) = -  0.5 * beta
//                                         /std::pow(U(3),0.5)
//                                         /rho/gravity/Lr;            // dF(3)/dU(3)
//             return 0;
//         }
//     };
//
//     My_Func func(WM2, W01, beta, A0, rho, Pext);
//     Eigen::HybridNonLinearSolver<My_Func> solver(func);
//     solver.parameters.xtol = NREPS;
//     solver.parameters.maxfev = maxIter;
//     solver.parameters.factor = initial_step_bound;
//     int status = solver.solve(U);
//     if (status!=1) {
//         std::cerr << "Root not found in the conjunction, status: " << status <<std::endl;
//     }
//     USTAR = U;
// }
