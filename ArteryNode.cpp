//
// Created by tfblab633 on 2025/11/3.
//
#include "ArteryNode.h"
#include "eoncardio1d/StenosisGeometry.hpp"
using eon::cardio1d::junction::SmallVector;
using eon::cardio1d::junction::SmallMatrix;
using eon::cardio1d::junction::solve;
#include <algorithm>
#include <limits>
#include <sstream>


inline
void NetNode::readProfileData(const std::string &fileName) {
    std::ifstream infile(fileName);

    if (!infile.is_open()) {
        std::cerr << "Error opening file " << fileName << std::endl;
        exit(EXIT_FAILURE);
    }else {
        profileData.assign(2, {});
        increasingProfile = true;
        double time, data;
        std::string line;
        std::cout << "read file: " << fileName << std::endl;
        while (std::getline(infile, line))
        {
            std::istringstream iss(line);
            if (!(iss >> time >> data)) {
                if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
                throw std::invalid_argument("Invalid inlet data in " + fileName);
            }
            if (!std::isfinite(time) || !std::isfinite(data))
                throw std::invalid_argument("Non-finite inlet data in " + fileName);
            if (!profileData[0].empty() && time == profileData[0].back())
                throw std::invalid_argument("Duplicate inlet time in " + fileName);
            if (!profileData[0].empty() && time < profileData[0].back())
                increasingProfile = false;
            profileData[0].push_back(time);
            profileData[1].push_back(data);
        }
        if (profileData[0].empty())
            throw std::invalid_argument("Empty inlet profile: " + fileName);
        if (!increasingProfile)
            std::cerr << "Warning: non-monotone inlet times in " << fileName
                      << ", using the first matching interval\n";
    }
}

inline
double NetNode::getInterpolateValue(double time, double Period) {
    const std::vector<double> &idt = this->profileData[0];
    const std::vector<double> &idData = this->profileData[1];
    double time_tmp = std::fmod(time, Period);
    if (time_tmp >= Period - 8.0*std::numeric_limits<double>::epsilon()*time)
        time_tmp = 0.0;

    if (idt.size() == 1) return idData.front();
    // The ordered case is common and can contain thousands of samples per cycle.
    if (increasingProfile && time_tmp >= idt.front()) {
        const auto right = std::lower_bound(idt.begin()+1, idt.end(), time_tmp);
        if (right == idt.end())
            return idData.back() + (time_tmp-idt.back()) * (idData.front()-idData.back()) / (Period-idt.back());
        const auto j = right - idt.begin();
        return idData[j-1] + (time_tmp-idt[j-1]) * (idData[j]-idData[j-1]) / (idt[j]-idt[j-1]);
    }

    // Preserve the first matching interval for legacy non-monotone profiles.
    int idx = 0;
    for (size_t i=0;i<idt.size();++i) {
        if ( i == idt.size()-1 ) {
            return idData[i] + (time_tmp - idt[i]) * (idData[0] - idData[i]) / (Period - idt[i]);
        }
        if ((time_tmp >= idt[i]) && (time_tmp <= idt[i+1])) {
            idx = i;
            break;
        }
    }
    return idData[idx] + (time_tmp - idt[idx]) * (idData[idx+1] - idData[idx]) / (idt[idx+1] - idt[idx]);
}

// Public member: provide a definition linkable from other translation units.
void NetNode::initialStenosis(const YAML::Node &config, const YAML::Node &node){
    using namespace eon::cardio1d;
    const auto blood=config["blood"];
    const double density=blood["rho"].as<double>(1060.);
    const double viscosity=blood["mu"].as<double>(4.0e-3);
    double radius;
    if(node["xLists"] && node["RLists"]) {
        const auto radii=node["RLists"];
        if(!radii.IsSequence()||radii.size()<2)
            throw std::invalid_argument("stenosis requires valid RLists");
        radius=radii[radii.size()-1].as<double>();
    } else {
        radius=(node["R0"]?node["R0"]:node["Rd"]).as<double>();
    }
    const double a0=stenosisReferenceArea(radius);
    if(bool(node["stenosis rate"])==bool(node["As"]))
        throw std::invalid_argument("stenosis requires exactly one of stenosis rate or As");
    const double area=node["stenosis rate"]?
        stenosisAreaFromReduction(a0,node["stenosis rate"].as<double>()):node["As"].as<double>();
    const auto k=stenosisCoefficients(a0,area,node["Ls"].as<double>(),density,viscosity);
    // Publish the initialized history and model only after all checks pass.
    rho=density;mu=viscosity;coef1=k.linear;coef2=k.quadratic;coef3=k.inertial;
    Qold=0.;boundaryType=NodeBase::STENOSIS;
}


void makeTopology(const YAML::Node &network, std::vector<NetNode> &NetNodeLists){
    size_t lenNetWork = network.size();
    std::cout << "Arteries number is: " << lenNetWork << ".\n";
    std::vector<std::vector<int>> edges(lenNetWork, std::vector<int> (2));
    std::vector<int> edgesForMax(lenNetWork*2);
    {
        int i=0;
        for(auto currentNetwork=network.begin(); currentNetwork != network.end(); ++currentNetwork)
        {
            auto &edge = edges[i];
            edge[0] = (*currentNetwork)["sn"].as<int>();
            edge[1] = (*currentNetwork)["tn"].as<int>();
            edgesForMax[i*2] = edge[0];
            edgesForMax[i*2+1] = edge[1];
            ++i;
        }
    }
    std::cout << "Every node num of arteries is: ";
    std::cout << "[ ";
    for(int i=0; i<lenNetWork; ++i){
        auto &edge = edges[i];
        std::cout << "[" << edge[0] << ", " << edge[1] << "], ";
    }
    std::cout << " ].";


    auto it = std::max_element(std::begin(edgesForMax), std::end(edgesForMax)); // C++11
    std::cout << "Max node number is: " << *it << "." << std::endl;
    NetNodeLists.resize(*it);
    for (size_t i=0;i<lenNetWork;++i)
    {
        NetNodeLists[edges[i][0]-1].addDaughterArtery(i);
        NetNodeLists[edges[i][1]-1].addFatherArtery(i);
    }

    int jjj=0;
    for(auto It=NetNodeLists.begin();It!=NetNodeLists.end();++It)
    {
        if( (It->getDaughterArteriesSize()==2) && (It->getFatherArteriesSize()==1) )
            { It->nodeType=NodeBase::BIFURCATIONS; }
        else
        if( (It->getDaughterArteriesSize()==0) && (It->getFatherArteriesSize()==1) )
            { It->nodeType=NodeBase::OUTLET; }
        else
        if( (It->getDaughterArteriesSize()==1) && (It->getFatherArteriesSize()==0) )
            { It->nodeType=NodeBase::INLET; }
        else
        if( (It->getDaughterArteriesSize()==1) && (It->getFatherArteriesSize()==2) )
            { It->nodeType=NodeBase::ANASTOMOSIS; }
        else
        if( (It->getDaughterArteriesSize()==1) && (It->getFatherArteriesSize()==1) )
            { It->nodeType=NodeBase::CONJUNCTIONS; }
        else
        if( (It->getDaughterArteriesSize()==3) && (It->getFatherArteriesSize()==1) )
            { It->nodeType=NodeBase::TRIFURCATIONS; }
        else if (It->getFatherArteriesSize()>=2 && It->getDaughterArteriesSize()>=1 &&
                 It->getFatherArteriesSize()+It->getDaughterArteriesSize()==4)
            { It->nodeType=NodeBase::CONFLUENCE; }
        else
        {
            std::cerr << "There are not node type at node: " << jjj+1
                    << "\nwith DaughterArteriesSize " << It->getDaughterArteriesSize()
                    << "\nwith FatherArteriesSize " << It->getFatherArteriesSize();
            exit(EXIT_FAILURE);
        }

        jjj++;


    }

    return ;
}


void solveNode(Artery *artery[], std::vector<NetNode> &NetNodeLists, const TimeInfo &timeInfo,
                     NodePlan::Bins bins) {
#ifdef _OPENMP
#pragma omp parallel if(NetNodeLists.size() > 2)
#endif
    {
        solveNodesInTeam(artery, NetNodeLists, timeInfo, bins);
    }
}

void solveNodesInTeam(Artery *artery[], std::vector<NetNode> &NetNodeLists, const TimeInfo &timeInfo,
                     NodePlan::Bins bins, bool serial, std::span<const unsigned char> active) {
    if(!active.empty() && (!serial || active.size()!=NetNodeLists.size()))
        throw std::invalid_argument("node mask requires a matching serial solve");
    const double dt = timeInfo.dt;
    const double currentTime = timeInfo.tstart;
    const double Period = timeInfo.Period;

    const auto solveOne = [&](std::size_t i) {
        if ((!active.empty() && !active[i]) || NetNodeLists[i].boundaryType == NodeBase::COUPLED) return;
        auto currentNodeType = NetNodeLists[i].nodeType;
        switch(currentNodeType){
            case NodeBase::BIFURCATIONS:{
                    // NetNodeLists[i];NetNodeLists[i].fatherArteries
                    // NetNodeLists[i].daughterArteries
                auto currentBoundaryType = NetNodeLists[i].boundaryType;
                switch (currentBoundaryType)
                {
                    case NodeBase::JUNCTIONRESISTANCE:
                        // std::cout << "node " << i+1 << "solve bif with resistance.\n";
                        solveBif_Resistance(*artery[NetNodeLists[i].fatherArteries[0]],
                                *artery[NetNodeLists[i].daughterArteries[0]],
                                *artery[NetNodeLists[i].daughterArteries[1]], dt, i+1);
                        break;
                    default:
                        // std::cout << "node " << i+1 << "with bif conditions.\n";
                        solveBif(*artery[NetNodeLists[i].fatherArteries[0]],
                                *artery[NetNodeLists[i].daughterArteries[0]],
                                *artery[NetNodeLists[i].daughterArteries[1]], dt, i+1);
                        break;
                }
                break;
            }
            case NodeBase::OUTLET:{
                        // NetNodeLists[i].fatherArteries
                        // NetNodeLists[i].daughterArteries
                        // std::cout << "node " << i+1 << "with outlet conditions.\n";
                    if (NetNodeLists[i].boundaryType==NodeBase::WINDKESSEL) {
                        solveOutletWK3(*artery[NetNodeLists[i].fatherArteries[0]],  dt, i+1);
                    }
                    if (NetNodeLists[i].boundaryType==NodeBase::STRUCTURETREE) {
                        solveOutletSST(*artery[NetNodeLists[i].fatherArteries[0]], timeInfo, i+1);
                    }
                    if (NetNodeLists[i].boundaryType==NodeBase::REFLECTION) {
                        solveOutletReflection(*artery[NetNodeLists[i].fatherArteries[0]],  dt, i+1);
                    }
                    if (NetNodeLists[i].boundaryType==NodeBase::RESISTANCE) {
                        solveOutletResistance(*artery[NetNodeLists[i].fatherArteries[0]],  dt, i+1);
                    }
                        break;
            }
            case NodeBase::INLET:{
                // NetNodeLists[i].fatherArteries
                // NetNodeLists[i].daughterArteries
                #ifdef USE_TRANSPORT
                artery[NetNodeLists[i].daughterArteries[0]]->Psi0Star = NetNodeLists[i].get_psi(currentTime);
                #endif
                if (NetNodeLists[i].boundaryType==NodeBase::HEART) { break; }
                // std::cout << "node " << i+1 << "with inlet conditions.\n";
                if (NetNodeLists[i].boundaryType==NodeBase::FLOW) {
                    solveInletQ(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime, i+1);
                }
                if (NetNodeLists[i].boundaryType==NodeBase::PRESSURE) {
                    solveInletP(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime, i+1);
                }
                if (NetNodeLists[i].boundaryType==NodeBase::AREA) {
                    solveInletA(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime, i+1);
                }
                if (NetNodeLists[i].boundaryType==NodeBase::VELOCITY) {
                    solveInletU(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime, i+1);
                }
                break;
            }
            case NodeBase::ANASTOMOSIS:{
                // NetNodeLists[i];NetNodeLists[i].fatherArteries
                // NetNodeLists[i].daughterArteries
                auto currentBoundaryType = NetNodeLists[i].boundaryType;
                switch (currentBoundaryType)
                {
                    case NodeBase::JUNCTIONRESISTANCE:
                        // std::cout << "node " << i+1 << "solve merge with resistance.\n";
                        solveMerge_Resistance( *artery[NetNodeLists[i].fatherArteries[0]],
                                *artery[NetNodeLists[i].fatherArteries[1]],
                                *artery[NetNodeLists[i].daughterArteries[0]], dt, i+1);
                        break;
                    default:
                        // std::cout << "node " << i+1 << "with merge conditions.\n";
                        solveMerge( *artery[NetNodeLists[i].fatherArteries[0]],
                                *artery[NetNodeLists[i].fatherArteries[1]],
                                *artery[NetNodeLists[i].daughterArteries[0]], dt, i+1);
                        break;
                }
                break;
            }
            case NodeBase::TRIFURCATIONS:
            {
                auto currentBoundaryType = NetNodeLists[i].boundaryType;
                switch (currentBoundaryType)
                {
                    case NodeBase::JUNCTIONRESISTANCE:
                        // std::cout << "node " << i+1 << "solve trifurcation with resistance.\n";
                        solveTrif_Resistance(*artery[NetNodeLists[i].fatherArteries[0]],
                            *artery[NetNodeLists[i].daughterArteries[0]],
                            *artery[NetNodeLists[i].daughterArteries[1]],
                            *artery[NetNodeLists[i].daughterArteries[2]], dt, i+1);
                        break;

                    default:
                        // std::cout << "node " << i+1 << "with trifurcation conditions.\n";
                         solveTrif(*artery[NetNodeLists[i].fatherArteries[0]],
                            *artery[NetNodeLists[i].daughterArteries[0]],
                            *artery[NetNodeLists[i].daughterArteries[1]],
                            *artery[NetNodeLists[i].daughterArteries[2]], dt, i+1);
                        break;
                }
                break;
            }
            case NodeBase::CONJUNCTIONS:{
                // NetNodeLists[i];NetNodeLists[i].fatherArteries
                // NetNodeLists[i].daughterArteries
                // std::cout << "node " << i+1 << "with conjunction conditions.\n";
                auto currentBoundaryType = NetNodeLists[i].boundaryType;
                switch (currentBoundaryType)
                {
                    case NodeBase::STENOSIS:
                        // std::cout << "node " << i+1 << "solve Stenosis conditions.\n";
                        solveStenosis(*artery[NetNodeLists[i].fatherArteries[0]],
                                    *artery[NetNodeLists[i].daughterArteries[0]],
                                    NetNodeLists[i], dt, i+1);
                        break;
                    case NodeBase::JUNCTIONRESISTANCE:
                        // std::cout << "node " << i+1 << "solve conjunction with resistance.\n";
                        solveConjunction_Resistance(*artery[NetNodeLists[i].fatherArteries[0]],
                                    *artery[NetNodeLists[i].daughterArteries[0]], dt, i+1);
                        break;
                    default:
                        // std::cout << "node " << i+1 << "solve conjunction conditions.\n";
                        solveConjunction(*artery[NetNodeLists[i].fatherArteries[0]],
                                    *artery[NetNodeLists[i].daughterArteries[0]], dt, i+1);
                        break;
                }

                break;
            }
            default:
            {
                std::cerr << "node type must be sepecified\n";
                exit(EXIT_FAILURE);
                break;
            }
        }//end switch case

    };

    // The transactional adapter executes serially so exceptions propagate to rollback.
    if (serial) {
        for (std::size_t i = 0; i < NetNodeLists.size(); ++i) solveOne(i);
        return;
    }

    // A smaller actual team still visits every bin. Both paths retain the
    // work-sharing barrier before the Euler stage reads the boundary states.
    if (bins.empty()) {
#ifdef _OPENMP
#pragma omp for schedule(static, 1)
#endif
        for (int i = 0; i < static_cast<int>(NetNodeLists.size()); ++i) solveOne(i);
    } else {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int g = 0; g < static_cast<int>(bins.size()); ++g)
            for (auto id : bins[g]) solveOne(id);
    }
}



void setInletOutletType(const YAML::Node &network, std::vector<NetNode> &NetNodeLists, Options & options)
{
    int numOfHearts = 0;
    for(size_t i=0;i<NetNodeLists.size();++i)
    {
        if ( NetNodeLists[i].nodeType==NodeBase::INLET ){
            if (network[NetNodeLists[i].daughterArteries[0]]["inlet"])
            {
            #ifdef USE_TRANSPORT
                std::string psi_func_str = network[NetNodeLists[i].daughterArteries[0]]["PsiIn"].as<std::string>("0.0");
                NetNodeLists[i].p_psi.SetExpr(psi_func_str);
            #endif
                // Read inlet file firstly
                if (network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "heart" ||
                    network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "HEART" )
                {
                    options.parameterModel = true;
                    NetNodeLists[i].boundaryType = NodeBase::HEART;
                    numOfHearts++;
                    continue;
                }
                if( network[NetNodeLists[i].daughterArteries[0]]["inlet file"] ){
                    if (network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "Q") {
                            NetNodeLists[i].boundaryType=NodeBase::FLOW; }
                    else if (network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "u") {
                            NetNodeLists[i].boundaryType=NodeBase::VELOCITY; }
                    else if (network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "P") {
                            NetNodeLists[i].boundaryType=NodeBase::PRESSURE; }
                    else if (network[NetNodeLists[i].daughterArteries[0]]["inlet"].as<std::string>() == "A") {
                            NetNodeLists[i].boundaryType=NodeBase::AREA; }
                    else { std::cerr << "Dont know inlet type at: " << network[NetNodeLists[i].daughterArteries[0]]["label"]; }
                    NetNodeLists[i].readProfileData(network[NetNodeLists[i].daughterArteries[0]]["inlet file"].as<std::string>());
                }
                else{
                    std::cerr << "There are not inlet file at: " << network[NetNodeLists[i].daughterArteries[0]]["label"];
                    exit(EXIT_FAILURE);
                }

            }else{
                std::cerr << "There are not inlet type at: " << network[NetNodeLists[i].daughterArteries[0]]["label"];
                exit(EXIT_FAILURE);
            } // end read INLET

        } // end INLET


        if ( NetNodeLists[i].nodeType == NodeBase::OUTLET )
        {
            int arteryIndex = NetNodeLists[i].fatherArteries[0];
            std::string outlet_type_string = network[arteryIndex]["outletType"].as<std::string>();
            if ( outlet_type_string == std::string("ST") ||
                 outlet_type_string == std::string("st") )
            {
                options.useSST = true;
                options.fixDt = true;
                NetNodeLists[i].boundaryType = NodeBase::STRUCTURETREE;
            }
            if ( outlet_type_string == std::string("wk3") ||
                 outlet_type_string == std::string("WK3") )
            {
                NetNodeLists[i].boundaryType = NodeBase::WINDKESSEL;
            }
            if ( outlet_type_string == std::string("resistance") ||
                 outlet_type_string == std::string("RESISTANCE") )
            {
                NetNodeLists[i].boundaryType = NodeBase::RESISTANCE;
            }
            if ( outlet_type_string == std::string("reflection") ||
                 outlet_type_string == std::string("REFLECTION") )
            {
                NetNodeLists[i].boundaryType = NodeBase::REFLECTION;
            }
        }// end outlet
    }// end for loop
    if( numOfHearts > 1 ){
        std::cerr << "number of heart node larger than 1, not implement now.\n";
        exit(EXIT_FAILURE);
    }
}

void initialOutlet(const YAML::Node &network, Artery *artery[], std::vector<NetNode> &NetNodeLists, const TimeInfo &timeInfo) {
    initialOutlet(network, artery, NetNodeLists, timeInfo.tmstps, timeInfo.Period);
}
void initialOutlet(const YAML::Node &network, Artery *artery[], std::vector<NetNode> &NetNodeLists, int _tmstps, double _Period)
{
    int maxGen = 0;
    int localMaxGen;
    std::vector<int> ArterySTIndex;
    for(size_t i=0;i<NetNodeLists.size();++i)
    {
        if ( NetNodeLists[i].boundaryType == NodeBase::REFLECTION )
        {
            // read RT
            int arteryIndex = NetNodeLists[i].fatherArteries[0];
            const YAML::Node &node = network[arteryIndex];
            artery[arteryIndex]->initialReflection(node);

        }
        if ( NetNodeLists[i].boundaryType == NodeBase::RESISTANCE )
        {
            // read resistance
            int arteryIndex = NetNodeLists[i].fatherArteries[0];
            const YAML::Node &node = network[arteryIndex];
            artery[arteryIndex]->initialResistance(node);
        }
        if ( NetNodeLists[i].boundaryType == NodeBase::WINDKESSEL )
        {
            // read R_TOT, R1, R2, Cc
            int arteryIndex = NetNodeLists[i].fatherArteries[0];
            const YAML::Node &node = network[arteryIndex];
            artery[arteryIndex]->initialWK3(node);
        }
        if ( NetNodeLists[i].boundaryType == NodeBase::STRUCTURETREE )
        {
            int arteryIndex = NetNodeLists[i].fatherArteries[0];
            ArterySTIndex.push_back(arteryIndex);
            const YAML::Node &node = network[arteryIndex];
            double beta, alpha;
            if ( node["asym"] && node["expo"] )
            {
                double asym   = node["asym"].as<double>();
                double expo   = node["expo"].as<double>();
                beta  = std::pow( std::pow(asym, expo/2) + 1.0 , -1/expo);
                alpha = std::sqrt(asym)*beta;
            }else if ( node["beta"] && node["alpha"] )
            {
                beta  = node["beta"].as<double>();
                alpha = node["alpha"].as<double>();
            }else
            {
                double asym   = 0.4048;
                double expo   = 2.7;
                beta  = std::pow( std::pow(asym, expo/2) + 1.0 , -1/expo);
                alpha = std::sqrt(asym)*beta;
            }

            double betaAlpha = std::max(beta, alpha);
            double rmin = node["rmin"].as<double>(0.0003); // 0.03 cm to 0.0003m
            localMaxGen = getMaxGen( artery[arteryIndex]->Rd, rmin, betaAlpha); // Rd rmin: unit m
                if ( localMaxGen > maxGen )
                {
                    maxGen = localMaxGen;
                }
        }
    }
    if (ArterySTIndex.empty()) return;
    maxGen++;
    int tmstps = _tmstps;
#ifdef EON_NO_LEGACY_SST
    throw std::runtime_error("Legacy SST requires EON_LEGACY_SST=ON");
#else
    impedance_init_driver_(&tmstps, &maxGen);
#endif
    for (int j=0;j<ArterySTIndex.size();++j)
    {
        int arteryIndex = ArterySTIndex[j];
        const YAML::Node &node = network[arteryIndex];
        // (const YAML::Node &node, _tmstps, _Period)
        artery[arteryIndex]->initialSST(node, _tmstps, _Period);
    }
}


void initialSTOutputAll(Artery *artery[], std::vector<NetNode> &NetNodeLists)
{
    for(auto & NetNodeList : NetNodeLists)
    {
        if ( NetNodeList.boundaryType == NodeBase::STRUCTURETREE )
        {
            int arteryIndex = NetNodeList.fatherArteries[0];
            artery[arteryIndex]->initialSTOutput();
        }
    }
}

void solveHeartModel(Artery *artery[], std::vector<NetNode> &NetNodeLists, Heart *heart0D, const TimeInfo &timeInfo) {
    solveHeartModel(artery, NetNodeLists, heart0D, timeInfo.dt, timeInfo.tstart);
}

void solveHeartModel(Artery *artery[], std::vector<NetNode> &NetNodeLists, Heart *heart0D,
                double dt, double currentTime)
{
    int ii=0;
    for(auto & NetNodeList : NetNodeLists)
    {
        if (NetNodeList.nodeType==NodeBase::INLET && NetNodeList.boundaryType==NodeBase::HEART)
        {
            int arteryIndex = NetNodeList.daughterArteries[0];
            double P0 = artery[arteryIndex]->getPressure(artery[arteryIndex]->cellAl_hat[0],
                                                        artery[arteryIndex]->A0Interface[0],
                                                        artery[arteryIndex]->betaInterface[0],
                                                        artery[arteryIndex]->Pext[0],
                                                        artery[arteryIndex]->Pdiastole);
            heart0D->P0 = P0*10;  // heart0D CGS unit,
            heart0D->solveRungeKutta(currentTime - dt, dt);
            solveInletQ(*artery[arteryIndex], heart0D->Q0*1e-6, dt, currentTime, ii+1);
        }
        ii++;
    }
}



// 对node循环，然后1to1节点判断父血管是否包含stenosis设置，其他内部节点判断是否接了阻抗
void setJunctionsType(const YAML::Node &config, std::vector<NetNode> &NetNodeLists){
    const YAML::Node& network = config["network"];
    // Validate every marked vessel, including terminal and branching cases
    // that the former conjunction-only loop silently ignored.
    for(std::size_t k=0;k<network.size();++k) {
        const auto up=network[k];
        if(!up["stenosis"].as<bool>(false))continue;
        const int id=up["tn"].as<int>();
        if(id<=0||static_cast<std::size_t>(id)>NetNodeLists.size())
            throw std::invalid_argument("stenosis requires a valid distal junction");
        const auto& n=NetNodeLists[id-1];
        if(n.nodeType!=NodeBase::CONJUNCTIONS||n.fatherArteries.size()!=1||
           n.daughterArteries.size()!=1||n.fatherArteries.front()!=static_cast<int>(k))
            throw std::invalid_argument("stenosis requires a one-parent one-daughter junction");
        const auto down=network[n.daughterArteries.front()];
        auto arterial=[](const YAML::Node& v) {
            const auto kind=v["vesselType"].as<std::string>("artery");
            return kind=="artery"||kind=="ARTERY";
        };
        if(!arterial(up)||!arterial(down))
            throw std::invalid_argument("stenosis requires arterial segments on both sides");
        // Presence, even of zero resistance, selects the other legacy node
        // solver. Reject ambiguity instead of silently dropping stenosis.
        if(up["R_distal"]||down["R_proximal"])
            throw std::invalid_argument("stenosis cannot share a junction with R_distal or R_proximal");
    }
    for(auto & NetNodeList : NetNodeLists)
    {
        // stenosis
        if (NetNodeList.nodeType==NodeBase::CONJUNCTIONS)
        {
            int arteryIndex = NetNodeList.fatherArteries[0];
            const YAML::Node &node = network[arteryIndex];
            bool stenosisFlag = node["stenosis"].as<bool>(false);
            if(stenosisFlag){
                NetNodeList.initialStenosis(config, node);
            }
        }

        if (NetNodeList.nodeType==NodeBase::BIFURCATIONS){
            auto nodeP = network[NetNodeList.fatherArteries[0]];
            auto nodeD1 = network[NetNodeList.daughterArteries[0]];
            auto nodeD2 = network[NetNodeList.daughterArteries[1]];
            if ( nodeP["R_distal"] || nodeD1["R_proximal"] || nodeD2["R_proximal"] ){
                NetNodeList.boundaryType = NodeBase::JUNCTIONRESISTANCE;
            }
        }
        if (NetNodeList.nodeType==NodeBase::TRIFURCATIONS){
            auto nodeP = network[NetNodeList.fatherArteries[0]];
            auto nodeD1 = network[NetNodeList.daughterArteries[0]];
            auto nodeD2 = network[NetNodeList.daughterArteries[1]];
            auto nodeD3 = network[NetNodeList.daughterArteries[2]];
            if ( nodeP["R_distal"] || nodeD1["R_proximal"] || nodeD2["R_proximal"] || nodeD3["R_proximal"] ){
                NetNodeList.boundaryType = NodeBase::JUNCTIONRESISTANCE;
            }
        }
        if (NetNodeList.nodeType==NodeBase::ANASTOMOSIS){
            auto nodeP1 = network[NetNodeList.fatherArteries[0]];
            auto nodeP2 = network[NetNodeList.fatherArteries[1]];
            auto nodeD = network[NetNodeList.daughterArteries[0]];
            if ( nodeP1["R_distal"] || nodeP2["R_distal"] || nodeD["R_proximal"] ){
                NetNodeList.boundaryType = NodeBase::JUNCTIONRESISTANCE;
            }
        }
        if (NetNodeList.nodeType==NodeBase::CONJUNCTIONS){
            auto nodeP = network[NetNodeList.fatherArteries[0]];
            auto nodeD = network[NetNodeList.daughterArteries[0]];
            if ( nodeP["R_distal"] || nodeD["R_proximal"] ){
                NetNodeList.boundaryType = NodeBase::JUNCTIONRESISTANCE;
            }
        }
    }
}




void solveStenosis(Artery &vesselP, Artery &vesselD, NetNode &netNode, double dt, int nodeIndex)
{


    bool ok = false;
    size_t j=0;

    SmallVector U(4);

    int P_INDEX = vesselP.M-1;
    int D_INDEX = 0;

    // Q1 Q2 A1 A2
    U(0) = vesselP.cellQr_hat[P_INDEX];
    U(1) = vesselD.cellQl_hat[D_INDEX];
    U(2) = vesselP.cellAr_hat[P_INDEX];
    U(3) = vesselD.cellAl_hat[D_INDEX];

    double P_WM2 = vesselP.cellQr_hat[P_INDEX]/vesselP.cellAr_hat[P_INDEX]
                    + 4*( vesselP.getWaveSpeed( vesselP.cellAr_hat[P_INDEX],
                                                vesselP.A0Interface[P_INDEX+1],
                                                vesselP.betaInterface[P_INDEX+1],
                                                vesselP.rho)
                        - vesselP.c0Interface[P_INDEX+1] ) ;
    double D_W01 = vesselD.cellQl_hat[D_INDEX]/vesselD.cellAl_hat[D_INDEX]
                    - 4*( vesselD.getWaveSpeed( vesselD.cellAl_hat[D_INDEX],
                                                vesselD.A0Interface[D_INDEX],
                                                vesselD.betaInterface[D_INDEX],
                                                vesselD.rho)
                        - vesselD.c0Interface[D_INDEX] );

struct My_Func {
    Artery &vesselP;
    Artery &vesselD;
    NetNode &netNode;
    double P_WM2, D_W01, dt;
        My_Func(Artery &P,Artery &D, NetNode &ND,
                double _P_WM2, double _D_W01, double _dt)
        : 
        vesselP(P), vesselD(D), netNode(ND),
        P_WM2(_P_WM2), D_W01(_D_W01), dt(_dt){}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;

            // Q1 Q2 A1 A2
            F(0) = U(0)/U(2)+4*( vesselP.getWaveSpeed( U(2),
                                                  vesselP.A0Interface[P_INDEX+1],
                                                  vesselP.betaInterface[P_INDEX+1],
                                                  vesselP.rho)
                                -vesselP.c0Interface[P_INDEX+1] )
                        -P_WM2;    // parent W2

            F(1) = U(1)/U(3)-4*( vesselD.getWaveSpeed( U(3),
                                                  vesselD.A0Interface[D_INDEX],
                                                  vesselD.betaInterface[D_INDEX],
                                                  vesselD.rho)
                                    -vesselD.c0Interface[D_INDEX])
                        -D_W01;    // daughter W11

            F(2) = U(0)-U(1);    // flow rate is same

            F(3) = ( vesselP.getPressure(U(2),
                                        vesselP.A0Interface[P_INDEX+1],
                                        vesselP.betaInterface[P_INDEX+1],
                                        vesselP.Pext[P_INDEX],
                                        vesselP.Pdiastole)
                          +0.5*vesselP.rho*std::pow(U(0)/U(2),2) )
                        /vesselP.rho/gravity/Lr
                  - ( vesselD.getPressure(U(3),
                                  vesselD.A0Interface[D_INDEX],
                                  vesselD.betaInterface[D_INDEX],
                                  vesselD.Pext[D_INDEX],
                                  vesselD.Pdiastole)
                     +0.5*vesselD.rho*std::pow(U(1)/U(3),2)
                    + netNode.coef1*U(0)+netNode.coef2*U(0)*std::abs(U(0))+netNode.coef3*(U(0)-netNode.Qold)/dt
                    )
                        /vesselD.rho/gravity/Lr;    // total pressure is same, P_p = P_d
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;

            // Q1 Q2 A1 A2
            Jac(0,0) = 1./U(2);      // dF(0)/dU(0)
            // dF(0)/dU(2)
            Jac(0,2) = -U(0)/U(2)/U(2)
            +4*vesselP.getDcDA(U(2), vesselP.A0Interface[P_INDEX+1], vesselP.betaInterface[P_INDEX+1], vesselP.rho);

            Jac(1,1) = 1./U(3);      // dF(1)/dU(1)
            // dF(1)/dU(3)
            Jac(1,3) = -U(1)/U(3)/U(3)
            -4*vesselD.getDcDA(U(3), vesselD.A0Interface[D_INDEX], vesselD.betaInterface[D_INDEX], vesselD.rho);

            Jac(2,0) =  1.;
            Jac(2,1) = -1.;
            // Jac(2,0) =  U(2);                               // dF(2)/dU(0)
            // Jac(2,1) = -U(3);                               // dF(2)/dU(1)
            // Jac(2,2) =  U(0);                               // dF(2)/dU(2)
            // Jac(2,3) = -U(1);                               // dF(2)/dU(3)


            // dF(3)/dU(0)
            // Differentiate the configured linear, quadratic and inertial
            // pressure losses, including the zero-flow limit of Q*abs(Q).
            Jac(3,0) = (U(0)/U(2)/U(2) -
                (netNode.coef1+2.*netNode.coef2*std::abs(U(0))+netNode.coef3/dt)/vesselD.rho)/gravity/Lr;
            // dF(3)/dU(1)
            Jac(3,1) = - U(1)/U(3)/U(3)/gravity/Lr;
            // dF(3)/dU(2)
            Jac(3,2) = - U(0)*U(0)/U(2)/U(2)/U(2)/gravity/Lr
            + vesselP.getDPressureDA(U(2), vesselP.A0Interface[P_INDEX+1], vesselP.betaInterface[P_INDEX+1])
                                        /vesselP.rho/gravity/Lr;
            // dF(3)/dU(3)
            Jac(3,3) = + U(1)*U(1)/U(3)/U(3)/U(3)/gravity/Lr
            - vesselD.getDPressureDA(U(3), vesselD.A0Interface[D_INDEX], vesselD.betaInterface[D_INDEX])
                                        /vesselD.rho/gravity/Lr;
            return 0;
        }
    };

    My_Func func(vesselP, vesselD, netNode, P_WM2, D_W01, dt);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// // update conjunction value
    vesselP.QMStar = U(0);
    vesselD.Q0Star = U(1);
    vesselP.AMStar = U(2);
    vesselD.A0Star = U(3);
    netNode.Qold = U(0);
    return;
}


// 最后的需要在checkInfo里加入狭窄、加压、夹层的info check
void initialPressurization(const YAML::Node &config,
                            Options & option,
                            PressurizationOptions & pressurizationOption)
{
    bool PressurizationFlags = false;
    if(config["Pressurization"]){
        PressurizationFlags = true;
        pressurizationOption.Tpstart = config["Pressurization"]["Tpstart"].as<double>(2.);
        pressurizationOption.Tpend = config["Pressurization"]["Tpend"].as<double>(20.);
        pressurizationOption.pRate = config["Pressurization"]["pRate"].as<double>(399.966); // default 3mmHg/s=399.933Pa/s

        if (pressurizationOption.Tpstart<=0.)
        {
            std::cerr << "Pressurization start time must be larger than 0.\n";
            exit(EXIT_FAILURE);
        }
        if (pressurizationOption.Tpstart>=pressurizationOption.Tpend)
        {
            std::cerr << "Pressurization start time must be less than Pressurization end time.\n";
            exit(EXIT_FAILURE);
        }
        if (pressurizationOption.pRate<=0.)
        {
            std::cerr << "Pressurization rate must be larger than 0.\n";
            exit(EXIT_FAILURE);
        }
    }
    const YAML::Node& network = config["network"];
    bool PressurizationInArteryFlags = false;
    for(int i=0; i<network.size(); ++i){
        PressurizationInArteryFlags = network[i]["pressurization"].as<bool>(false);
        if( PressurizationInArteryFlags ) { break; }
    }
    if ( PressurizationFlags && PressurizationInArteryFlags ){
        option.Pressurization = true;
    }
}


void pressurizationSolver( Artery *artery[], int lenNetWork,
                           PressurizationOptions & pressurizationOption,
                           double  currentTime){

    for(int i=0; i<lenNetWork; ++i){
        if (artery[i]->pressurization) {
            double newPext = artery[i]->Pext0 + pressurizationOption.pRate*( currentTime - pressurizationOption.Tpstart );
            std::fill(artery[i]->Pext.begin(), artery[i]->Pext.end(), newPext);
            // artery[i]->Pext = artery[i]->Pext0 + pressurizationOption.pRate*( currentTime - pressurizationOption.Tpstart );
        }
    }
}
