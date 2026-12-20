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

#pragma once
#include "NetworkStorage.h"
#include "VeinLaw.h"
#include "eoncardio1d/CuffLaw.hpp"
#include "Workspace.h"
#include "eoncardio1d/LocalTime.hpp"
#include <yaml-cpp/yaml.h>
#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <memory>
#include <limiters.h>
#include <set>
#include <solverParameters.h>
#include <main.h>
#include <iomanip>
#include <algorithm>
#include <stdexcept>
#if defined(_OPENMP)
   #include <omp.h>
#endif
#ifdef USE_ADIOS2
   #include <adios2.h>
#endif
// some value for small structure tree
extern "C" void impedance_driver_(int *tmstps, double *Period,
                                  double *alpha_b, double *beta_b,
                                  double *ff1, double *ff2, double *ff3,
                                  double *rho, double *mu,
                                  double *r_root, double *rmin,
                                  double *y, double *Lr, double *Fr2, double *q, double *g, double *trmrst);

/*
1D artery equation can be found in 
Wang, Xiaofei, Jose-Maria Fullana, and Pierre-Yves Lagrée. 
"Verification and comparison of four numerical schemes for a 1D viscoelastic blood flow model." 
Computer methods in biomechanics and biomedical engineering 18.15 (2015): 1704-1725.
*/
class Artery{
public:

    static VesselMesh readMesh(const YAML::Node& node);
    Artery(const YAML::Node& config, const YAML::Node& node,
           NetworkStorage& storage, std::size_t id, GeometryWorkspace& geometry);
    
    ~Artery();

    enum StiffnessType
    {
        OLUFSEN,
        VENOUS,
        DEFAULT, CUFF
    };
    StiffnessType EType;
    bool mcReconstruction=false; // opt-in symmetric slope, legacy is default
    eon::cardio1d::CuffLaw cuff;
    // Boundary solvers read the adjacent cell's Pext at either endpoint.
    double cuffFacePressure(int face) const {
        if (face == 0) return Pext.front();
        if (face == M) return Pext.back();
        return 0.5*(Pext[face-1]+Pext[face]);
    }
    bool isCuff() const { return EType == CUFF; }
    bool isVein() const { return EType == VENOUS; }
    // For a vein the beta fields hold K, in pascals.
    double characteristic(double area, int face) const {
        if (isCuff()) return cuff.invariant(area, A0Interface[face], rho);
        if (isVein()) return vein::invariant(area, A0Interface[face], betaInterface[face], rho);
        return 4.0*(getWaveSpeed(area, A0Interface[face], betaInterface[face], rho) - c0Interface[face]);
    }
    double characteristicDerivative(double area, int face) const {
        return getWaveSpeed(area, A0Interface[face], betaInterface[face], rho) / area;
    }

    std::string name;
    std::string dirName;

    double ff1, ff2, ff3;

    enum radiusType
    {
        LINEAR,
        EXPONENTIAL
    };
    radiusType rType;

    double Rp, Rd;
    double Length;
    double dx;

    bool pressurization;
    // Opt-in pressure-balanced elastic arterial reconstruction; legacy default unchanged.
    bool wellBalancedArtery = false;
    double E = 0.0, Pext0, Pdiastole;
    std::span<double> Pext;
    double rho, mu, sigma;
    double Cf, WSS_Coef;

    double Rc_in, Rc_out;
    double C0D;

    double Pc, R_TOT, R1, R2, Cc, Pout; // use for wk3

    double RT; // relection coefficent

    struct StructureTreeState {
        std::vector<double> yy, pL;
        std::ofstream output;
    };
    std::unique_ptr<StructureTreeState> tree;

    static constexpr double Lr_cgs = 1.0;
    static constexpr double Lr2_cgs = Lr_cgs*Lr_cgs;
    static constexpr double Lr3_cgs = Lr_cgs*Lr_cgs*Lr_cgs;
    static constexpr double q_cgs = 10.0*Lr2_cgs;
    static constexpr double g_cgs = 981.0;
    static constexpr double Fr2_cgs = q_cgs*q_cgs/g_cgs/(Lr3_cgs*Lr2_cgs);

    double maxCharacteristicSpeed;

    double R_proximal, R_distal;

    struct ViscoelasticState {
        std::vector<double> previousArea, Cv;
        explicit ViscoelasticState(std::span<const double> area)
            : previousArea(area.begin(), area.end()), Cv(area.size()) {}
    };
    std::unique_ptr<ViscoelasticState> visco;
    // bool ifSolved;

    // 1: minus-, 2: plus+
    // 1:u-4c, 2:u+4c
    double W100, W200;
    double W1M0, W2M0;  // used for reflection boundary condition

    double A0Star,AMStar;
    double Q0Star,QMStar;
    // TimeOrder should be change to any order of runge-kutta
    int M; int TimeOrder;

    // NetworkStorage owns the fields. Geometry is read-only after construction.
    std::span<const double> x0, A0, beta, dbetadx, dbetaDivideSqrtA0dx;
    std::span<const double> xInterface, A0Interface, c0Interface, betaInterface;
    std::span<const double> dbetadxInterface, dbetaDivideSqrtA0dxInterface;

    std::span<double> Aold, Qold, P, U, c, WSS;
    // Immutable discrete reference for the opt-in transcritical balance.
    std::vector<double> steadyArea;
    double steadyFlow = 0.;
    int locatedFace = -1;
    double locatedX = 0., locationResidual = 0.;
    bool locatedJump = false;
    int cutIndex = -1;
    double cutFraction=0., cutUp=0., cutDown=0., cutError=0.;
    // These survive the barrier between reconstruction and the Euler update.
    std::span<double> deltaA, deltaQ;
    std::span<double> cellAl_hat, cellAr_hat, cellQl_hat, cellQr_hat;

    #ifdef USE_TRANSPORT
        bool diffusionPsiFlag;
        double D_coef;
        std::vector<double> APsi, APsiold;
        std::vector<double> Psi, Psiold;
        double PsiIn, PsiOut;
        double Psi0Star, PsiMStar;

        std::vector<double> deltaPsideltaXl, deltaPsideltaXr;
        std::vector<double> cellPsil_hat, cellPsir_hat;
        std::vector<double> cellPsil, cellPsir;
        std::vector<double> deltaPsi;
        std::vector<double> dPsi,rPsi,phirPsi;
        std::vector<double> interfacePsil, interfacePsir;
        std::vector<double> fluxPsi;
        std::vector<std::vector<double>> RHSPSI;
    #endif

    #ifndef USE_ADIOS2
        std::set<int> outputIndex;
    #else
        void openAdios();
        adios2::ADIOS adios;
        adios2::IO adios_io;
        adios2::Variable<double> varX, varU, varC, varQ, varP, varA, varWSS, varTime;
        #ifdef USE_TRANSPORT
            std::ofstream varPsi;
        #endif
        adios2::Engine adios_writer;
    #endif

    bool trackC0D = false;
    int badCell = -1;
    // P and WSS are diagnostic snapshots. The text writer only samples selected cells.
    void sampleDerived(double dt);
    double pressureAt(int i, double dt) {
        double value = getPressure(Aold[i], A0[i], beta[i], Pext[i], Pdiastole);
        if (visco)
            value += rho*visco->Cv[i]/Aold[i]*(Aold[i]-visco->previousArea[i])/dt;
        return value;
    }
    double getMinDtLocal();
    void updateC0D();
    void dataToOld();
    void RHS(std::span<const double> Q,
            std::span<const double> A,
            #ifdef USE_TRANSPORT
            std::vector<double> &Psi, 
            #endif
            double dt, 
            int rungeKuttaStep, Workspace::Euler& work,
            const eon::cardio1d::BoundaryFluxAverage* integrated=nullptr);
    // void solverSSPRK33(double dt);
    void solverEuler(double dt, Workspace::Euler& work,
                     const eon::cardio1d::BoundaryFluxAverage* integrated=nullptr);
    void solveVisco(double dt, Workspace::Euler& work);
    void reconstructCellBoundaryValue(std::span<const double> Q,
            std::span<const double> A,
            #ifdef USE_TRANSPORT
            std::vector<double> &Psi, 
            #endif
            double dt, Workspace::Reconstruction& work);

    void initialReflection(const YAML::Node &node);
    void initialResistance(const YAML::Node &node);
    void initialWK3(const YAML::Node &node);
    void initialSST(const YAML::Node &node, int _tmstps, double _Period);
    void writeST(const TimeInfo &timeInfo);
    void initialSTOutput();

#ifdef USE_ADIOS2
    void printResults(double t) {
        adios_writer.BeginStep();
        adios_writer.Put(varX, x0.data(), adios2::Mode::Sync);
        adios_writer.Put(varU, U.data(), adios2::Mode::Sync);
        adios_writer.Put(varQ, Qold.data(), adios2::Mode::Sync);
        adios_writer.Put(varA, Aold.data(), adios2::Mode::Sync);
        adios_writer.Put(varP, P.data(), adios2::Mode::Sync);
        adios_writer.Put(varC, c.data(), adios2::Mode::Sync);
        adios_writer.Put(varWSS, WSS.data(), adios2::Mode::Sync);
        #ifdef USE_TRANSPORT
        adios_writer.Put(varPsi, Psi.data(), adios2::Mode::Sync);
        #endif
        adios_writer.Put(varTime, &t, adios2::Mode::Sync);
        adios_writer.EndStep();
    }
#endif

double getLinearRadius(double x, double Rp, double slope)
{
    return Rp+slope*x;
}
// olufsen1998
double getExpRadius(double x, double Rp, double Rd, double Length)
{
    return Rp*std::pow(Rd/Rp,x/Length);
}

double dR0ExpDx(double x, double Rp, double Rd, double Length)
{
    return getExpRadius(x, Rp, Rd, Length) * std::log(Rd/Rp) / Length;
}

/*!
 *   \brief wall shear stress
            WSS = \mu \frac{\partial U}{\partial r}|_{r=R}
 *   \param
 */
double get_WSS(double Q, double A){
    return WSS_Coef*Q/A/sqrt(A/M_PI);
}
/*!
 *   \brief Compute wall thickness based on local lumen radius as
            h_{0i} = R_{0i} ( a_h e^{b_h R_{0i}} + c_h e^{d_h R_{0i}} )
            where
            - ah = 0.2802
            - bh = -5.053e2 m^{-1}
            - ch = 0.1324
            - dh = -0.1114e2 m^{-1}
            as reported in

            > Avolio AP. Multi-branched model of the human arterial system. Medical and Biological Engineering and Computing. 1980 Nov 1;18(6):709-18.
 *   \param
 */
double computeThickness(double R0i){
    const double ah = 0.2802;
    const double bh = -5.053e2;
    const double ch = 0.1324;
    const double dh = -0.1114e2;
    return R0i*(ah*exp(bh*R0i) + ch*exp(dh*R0i));
}

double thicknessDx(double R0i, double dR0dx){
    const double ah = 0.2802;
    const double bh = -5.053e2;
    const double ch = 0.1324;
    const double dh = -0.1114e2;
    double tmp1 = dR0dx*(ah*exp(bh*R0i) + ch*exp(dh*R0i));
    double tmp2 = R0i*(ah*exp(bh*R0i)*bh*dR0dx + ch*exp(dh*R0i)*dh*dR0dx);
    return tmp1+tmp2;
}
/*!
 *   \brief Compute pulse wave speed( Moens-Korteweg speed),
            c = \sqrt{\frac{A}{\rho}\frac{\partial P}{\partial A}}
 *   \param
 */
double getWaveSpeed(double A, double A0, double beta, double rho) const {
    if (isCuff()) return cuff.speed(A,A0,rho);
    if (isVein()) return vein::speed(A, A0, beta, rho);
    return arterialWaveSpeed(A, A0, beta, rho);
}
static double arterialWaveSpeed(double A, double A0, double beta, double rho) {
    return sqrt(beta*sqrt(A/A0)/2./rho);
}
double getDcDA(double A, double A0, double beta, double rho){
    if (isCuff()) return cuff.dcda(A,A0,rho);
    if (isVein()) return vein::dcda(A, A0, beta, rho);
    return 0.25*getWaveSpeed(A,A0,beta,rho)/A;
    // return 0.25*sqrt(beta/2/rho) * std::pow(A, -0.75);
}
double getAfromC(double C, double A0, double beta, double rho){
    if (isCuff() || isVein()) throw std::logic_error("Collapsible wave speed does not uniquely determine area");
    return arterialAreaFromSpeed(C, A0, beta, rho);
}
static double arterialAreaFromSpeed(double C, double A0, double beta, double rho) {
    return 4*A0*std::pow(C, 4.) * std::pow(rho/beta, 2.);
    // return 4*std::pow(C, 4.) * std::pow(rho/beta, 2.);             
}
double getStiffnessCoefficient(double E, double sigma, double R0, double h0)
{
    return E * h0 / (1. - sigma*sigma) / R0;
    // return sqrt(M_PI) * E * h0 / (1. - sigma*sigma) / (R0*R0*M_PI);
}
double dArea0dx(double R0, double dR0dx)
{
    return 2*M_PI*R0*dR0dx;
}
double StiffnessDx(double E, double sigma, double A0, double h0, double dh0dx, double R0, double dR0dx)
{
    
    // double dh0dx = thicknessDx(R0, dR0dx);  // if h0=constant, dh0dx = 0，need fix 20250922
    double tmp1 =  E * dh0dx / (1. - sigma*sigma) / R0;
    double tmp2 = -dR0dx * E * h0 / (1. - sigma*sigma) / R0 / R0 ;
    return tmp1+tmp2;
    
    // double dh0dx = thicknessDx(R0, dR0dx);
    // double tmp1 = sqrt(M_PI) * E * dh0dx / (1. - sigma*sigma) / A0;
    // double dA0dx = dArea0dx(R0, dR0dx);
    // double tmp2 = -dA0dx*sqrt(M_PI) * E * h0 / (1. - sigma*sigma) / A0 / A0 ;
    // return tmp1+tmp2;
}
double getPhi(double A, double A0, double beta, double rho){
    if (isCuff()) return cuff.phi(A,A0,rho);
    if (isVein()) return vein::phi(A, A0, beta, rho);
    return arterialPhi(A, A0, beta, rho);
}
static double arterialPhi(double A, double A0, double beta, double rho) {
    return beta * std::pow(A,1.5) / 3. / rho / std::sqrt(A0);
    // return beta * std::pow(A,1.5) / 3. / rho;
}
double getFluxMomentum(double Q, double A, double A0, double beta, double rho){
    return Q * Q / A + getPhi(A,A0,beta,rho);
    // return Q * Q / A + beta*std::pow(A,1.5) / 3 / rho;
}
double getPressure(double A, double A0, double beta, double Pext, double Pdiastole) const {
    if (isCuff()) return Pext + cuff.pressure(A,A0);
    if (isVein()) return Pext + vein::pressure(A, A0, beta);
    return Pext + Pdiastole + beta * (sqrt(A/A0) - 1.0);
    // return Pext + beta * (sqrt(A) - sqrt(A0));
}
double getDPressureDA(double A, double A0, double beta){
    if (isCuff()) return cuff.dpda(A,A0);
    if (isVein()) return vein::dpda(A, A0, beta);
    return beta / 2. / sqrt(A*A0);
    // return beta / 2. / sqrt(A);
}
double getAfromP(double P, double A0, double beta, double Pext, double Pdiastole){
    if (isCuff()) return cuff.area(P-Pext,A0);
    if (isVein()) return A0 * vein::ratioFromPressure((P-Pext)/beta);
    return std::pow( (P-Pext-Pdiastole)/beta+1.0, 2) * A0;
    // return std::pow( (P-Pext-Pdiastole)/beta+std::sqrt(A0), 2);
}
// olufsen1998
double getStiffnessCoefficientOlufsen(double sigma, double R0, double ff1, double ff2, double ff3)
{

    double Eh0_r0 = ff1*std::exp(ff2*R0)+ff3;
    return Eh0_r0 / (1. - sigma*sigma);

    // // Eh0/r0 = ff1*exp(ff2*r0)+ff3; olufsen1998
    // double Eh0_r0 = ff1*std::exp(ff2*R0)+ff3;
    // return Eh0_r0  / R0 / (1. - sigma*sigma) / sqrt(M_PI);
}
// olufsen1998
double StiffnessDxOlufsen(double sigma, double R0, double dR0dx, double ff1, double ff2, double ff3)
{
    
    double dEh0_r0Dr0 = ff1*exp(ff2*R0)*ff2;
    return dR0dx * dEh0_r0Dr0 / (1. - sigma*sigma);
    
    // double dEh0_r0Dr0 = ff1*exp(ff2*R0)*ff2;
    // double Eh0_r0 = ff1*std::exp(ff2*R0)+ff3;
    // return dR0dx*( dEh0_r0Dr0 / R0 - Eh0_r0 / R0 / R0 ) / sqrt(M_PI) / (1. - sigma*sigma);
}

};// end Artery declare


// use CFL to change dt, or assert CFL<1
double getMinDtGlobal(Artery *const artery[], int NumArtery);
