//
// Copyright (c) Ying He, Huimin Chen, TFBLAB group, 
//               Dalian University of Technology.
//
// All Rights Reserved.
//
//
//
//----------------------------------------------------------------------
//
//     artery node class. many situations should be dealed with
//     Then solve the boundary conditions
//     
//----------------------------------------------------------------------

#pragma once
#include <exception>
#include <vector>
#include <yaml-cpp/yaml.h>
#include <Artery.h>
#include "NodePlan.h"
#include "LegacyTree.h"
#include <heartModel.h>
#include <boundaryConditions.h>
#include <solverParameters.h>
#include <main.h>
#ifdef USE_MUPARSER
#include "muParser.h"
#endif

extern "C"  void impedance_init_driver_(int *tmstps, int *Maxgen);


struct NodeBase{
    // using NodeType = std::string;
    using NodeID = size_t;
    enum NodeType {
        INLET,
        OUTLET,
        BIFURCATIONS,
        TRIFURCATIONS,
        ANASTOMOSIS,    // two parent merge to one daughter
        CONJUNCTIONS,
        DEFAULT,
        CONFLUENCE // 2+2 or 3+1, reserved for the junction Riemann solver
    };

    enum BoundaryType{
        NONE,
        HEART,
        STENOSIS,
        JUNCTIONRESISTANCE,
        PRESSURE,
        AREA,
        FLOW,
        VELOCITY,
        WINDKESSEL,
        STRUCTURETREE,
        REFLECTION,
        RESISTANCE,
        COUPLED // externally resolved numerical flux state
    };

    NodeType nodeType;
    BoundaryType boundaryType;
    NodeID id;
    NodeBase() = default;
};

struct NetNode: public NodeBase{
    bool partitionedTree = false;
    std::vector<int> fatherArteries;
    std::vector<int> daughterArteries;
    NetNode(){
    #ifdef USE_TRANSPORT
        p_psi.DefineVar("t", &time_value);
    #endif
        nodeType=DEFAULT;    // std::string("netNode");
        boundaryType=NONE;  // only inlet and outlet set the boundary type
        id=0;
        fatherArteries.clear();
        daughterArteries.clear();
        };
    auto getFatherArteriesSize() const -> decltype(fatherArteries.size()) {
        return fatherArteries.size();
    }
    auto getDaughterArteriesSize() const -> decltype(daughterArteries.size()) {
        return daughterArteries.size();
    }
    void addFatherArtery(int index){fatherArteries.emplace_back(index);}
    void addDaughterArtery(int index){daughterArteries.emplace_back(index);}
    std::vector<std::vector<double> > profileData;
    bool increasingProfile = false;
    enum class InletSampling { automatic, end, midpoint, mean };
    InletSampling inletSampling = InletSampling::automatic;


    void readProfileData(const std::string &fileName);
    double getInterpolateValue(double time, double Period);
    // Average the signed, piecewise-linear Q on (end-dt,end), with periodic wrap.
    double meanInletFlow(double end, double dt, double period) const;

    double rho, mu;
    double coef1, coef2, coef3;
    double Qold;
    void initialStenosis(const YAML::Node &config, const YAML::Node &node);
#ifdef USE_TRANSPORT
    mu::Parser p_psi;
    double get_psi(double time){
        try {
            time_value = time;
            return p_psi.Eval();
        }catch (mu::ParserError& e) {
            std::cerr << "Error: " << e.GetMsg() << std::endl;
            return NAN;  // 如果出错，返回NaN
        }
    }
private:
    double time_value;
#endif

};



void solveStenosis(Artery &vesselP, Artery &vesselD, NetNode &netNode, double dt, int nodeIndex);



// inline
void makeTopology(const YAML::Node &network, std::vector<NetNode> &NetNodeLists);



void solveNode(Artery *artery[], std::vector<NetNode>& nodes, const TimeInfo& clock,
                     NodePlan::Bins bins = {});

// A C++ exception may not escape an OpenMP work-sharing iteration. Only
// inspect an instance after the barrier for its stage. Keep the lowest
// failing index so diagnostics do not depend on the order of the workers.
class TeamFailure {
    std::exception_ptr error;
    std::size_t first = 0;
public:
    template<class Work>
    void attempt(std::size_t index, Work work) noexcept {
        try { work(); }
        catch (...) {
#ifdef _OPENMP
#pragma omp critical(eon_cardio1d_failure)
#endif
            {
                if (!error || index < first) {
                    error = std::current_exception();
                    first = index;
                }
            }
        }
    }
    bool failed() const noexcept { return bool(error); }
    void rethrow() const { if (error) std::rethrow_exception(error); }
};

// All members of a parallel team participate with the same failure slot.
void solveNodesInTeam(Artery *artery[], std::vector<NetNode>& nodes, const TimeInfo& clock,
                     NodePlan::Bins bins = {}, bool serial = false,
                     std::span<const unsigned char> active = {}, TeamFailure* failure = nullptr);



// inline
// void solveByNode(Artery *artery[], std::vector<NetNode> &NetNodeLists,
//         double dt, double currentTime, double Period){
//
//
//     for(size_t i=0;i<NetNodeLists.size();++i)
//     {
//         auto currentNodeType = NetNodeLists[i].nodeType;
//         switch(currentNodeType){
//             case NodeBase::BIFURCATIONS:{
//                     // NetNodeLists[i];NetNodeLists[i].fatherArteries
//                     // NetNodeLists[i].daughterArteries
//                     std::cout << "node " << i+1 << "with bif conditions." << std::endl;
//                     solveBif(*artery[NetNodeLists[i].fatherArteries[0]],
//                              *artery[NetNodeLists[i].daughterArteries[0]],
//                              *artery[NetNodeLists[i].daughterArteries[1]], dt);
//                     if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                     }
//                     if ( ! artery[NetNodeLists[i].daughterArteries[1]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[1]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[1]]->ifSolved = true;
//                     }
//                     break;
//             }
//             case NodeBase::OUTLET:{
//                         // NetNodeLists[i].fatherArteries
//                         // NetNodeLists[i].daughterArteries
//                         std::cout << "node " << i+1 << "with outlet conditions." << std::endl;
//                         solveOutletWK3(*artery[NetNodeLists[i].fatherArteries[0]],  dt);
//                         break;
//             }
//             case NodeBase::INLET:{
//                 // NetNodeLists[i].fatherArteries
//                 // NetNodeLists[i].daughterArteries
//                 std::cout << "node " << i+1 << "with inlet conditions." << std::endl;
//                 if (NetNodeLists[i].boundaryType==NodeBase::FLOW) {
//                     solveInletQ(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime);
//                     if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                     }
//                 }
//                 if (NetNodeLists[i].boundaryType==NodeBase::PRESSURE) {
//                     solveInletP(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime);
//                     if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                     }
//                 }
//                 if (NetNodeLists[i].boundaryType==NodeBase::AREA) {
//                     solveInletA(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime);
//                     if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                     }
//                 }
//                 if (NetNodeLists[i].boundaryType==NodeBase::VELOCITY) {
//                     solveInletU(*artery[NetNodeLists[i].daughterArteries[0]], NetNodeLists[i].getInterpolateValue(currentTime, Period), dt, currentTime);
//                     if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                         artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                         artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                     }
//                 }
//
//                 break;
//             }
//             case NodeBase::ANASTOMOSIS:{
//                 // NetNodeLists[i];NetNodeLists[i].fatherArteries
//                 // NetNodeLists[i].daughterArteries
//                 std::cout << "node " << i+1 << "with merge conditions." << std::endl;
//                 solveMerge( *artery[NetNodeLists[i].fatherArteries[0]],
//                             *artery[NetNodeLists[i].fatherArteries[1]],
//                             *artery[NetNodeLists[i].daughterArteries[0]], dt);
//                 if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                     artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                     artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                 }
//                 break;
//             }
//             case NodeBase::TRIFURCATIONS:
//             {
//                 fprintf (stderr, "not implement now\n");
//                 break;
//             }
//             case NodeBase::CONJUNCTIONS:{
//                 // NetNodeLists[i];NetNodeLists[i].fatherArteries
//                 // NetNodeLists[i].daughterArteries
//                 std::cout << "node " << i+1 << "with conjunction conditions." << std::endl;
//                 solveConjunction(*artery[NetNodeLists[i].fatherArteries[0]],
//                                  *artery[NetNodeLists[i].daughterArteries[0]], dt);
//                 if ( ! artery[NetNodeLists[i].daughterArteries[0]]->ifSolved ) {
//                     artery[NetNodeLists[i].daughterArteries[0]]->solverSSPRK33(dt);
//                     artery[NetNodeLists[i].daughterArteries[0]]->ifSolved = true;
//                 }
//                 break;
//             }
//             default:
//             {
//                 std::cerr << "node type must be sepecified\n";
//                 break;
//             }
//         }
//
//     }
//     return;
// }



// inline
void setInletOutletType(const YAML::Node &network, std::vector<NetNode> &NetNodeLists,
                        Options & options, bool hasOutletDriver = false);



void initialOutlet(const YAML::Node &network, Artery *artery[], std::vector<NetNode> &NetNodeLists, const TimeInfo &timeInfo);
// inline
void initialOutlet(const YAML::Node &network, Artery *artery[], std::vector<NetNode> &NetNodeLists, int _tmstps, double _Period);



// inline
void initialSTOutputAll(Artery *artery[], std::vector<NetNode> &NetNodeLists, bool roundTrip=false);

void solveHeartModel(Artery *artery[], std::vector<NetNode> &NetNodeLists, Heart *heart0D, const TimeInfo &timeInfo);
// inline
void solveHeartModel(Artery *artery[], std::vector<NetNode> &NetNodeLists, Heart *heart0D,
                double dt, double currentTime);

// 对node循环，然后1to1节点判断父血管是否包含stenosis设置，其他内部节点判断是否接了阻抗
// inline
void setJunctionsType(const YAML::Node &config, std::vector<NetNode> &NetNodeLists);


void solveStenosis(Artery &vesselP, Artery &vesselD, NetNode &netNode, double dt, int nodeIndex);


// 最后的需要在checkInfo里加入狭窄、加压、夹层的info check
void initialPressurization(const YAML::Node& config, Options& option, PressurizationOptions& ramp);

void pressurizationSolver(Artery* artery[], int count, const PressurizationOptions& ramp, double t);





