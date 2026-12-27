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
//     Calculate boundary condition for the numerical flux of edge cell.
//     intlet\outlet\bifurcation\trifurcation\merge\conjunction
//     
//----------------------------------------------------------------------



#include <boundaryConditions.h>
#include "eoncardio1d/Port.hpp"
#include "eoncardio1d/TerminalLoad.hpp"


using eon::cardio1d::junction::SmallVector;
using eon::cardio1d::junction::SmallMatrix;
using eon::cardio1d::junction::solve;

/// two type boundary condition should be tested:
///
/// 1: use boundary condition to get AStar, and Qstar,
/// then AStar with A0 or AM to get numerical flux;
///
/// 2: use boundary condition to get AStar, and Qstar,
/// then caulculating numerical flux diractly by AStar.




// start total pressure
void solveBif(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int  P_INDEX = vesselP.M-1;
    int D1_INDEX = 0;
    int D2_INDEX = 0;


    SmallVector U(6);

    // u1 u2 u3 A1 A2 A3
    U(0) =  vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX];
    U(1) = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX];
    U(2) = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX];
    U(3) =  vesselP.cellAr_hat[ P_INDEX];
    U(4) = vesselD1.cellAl_hat[D1_INDEX];
    U(5) = vesselD2.cellAl_hat[D2_INDEX];


    // Outgoing characteristics u +/- integral(c/A dA) use the local wall law.
    double P_WM2   = vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX]
                   + vesselP.characteristic(vesselP.cellAr_hat[ P_INDEX], P_INDEX+1);

    double D1_W01 = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX]
                  - vesselD1.characteristic(vesselD1.cellAl_hat[D1_INDEX], D1_INDEX);

    double D2_W01 = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX]
                  - vesselD2.characteristic(vesselD2.cellAl_hat[D2_INDEX], D2_INDEX);

struct My_Func {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    double P_WM2, D1_W01, D2_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2,
                double _P_WM2, double _D1_W01, double _D2_W01) : 
            vesselP(P), vesselD1(D1), vesselD2(D2) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01)
            {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            F(0) = U(0)
                        +vesselP.characteristic(U(3), P_INDEX+1)
                        - P_WM2;    // parent W2
            F(1) = U(1)
                        -vesselD1.characteristic(U(4), D1_INDEX)
                        -D1_W01;    // daughter1 W11
            F(2) = U(2)
                        -vesselD2.characteristic(U(5), D2_INDEX)
                        -D2_W01;    // daughter2 W1

            F(3) = U(0)*U(3)-U(1)*U(4)-U(2)*U(5);    // flow rate is same


            double totalPressureP = vesselP.getPressure(U(3),
                                                        vesselP.A0Interface[P_INDEX+1],
                                                        vesselP.betaInterface[P_INDEX+1],
                                                        vesselP.boundaryOffset(P_INDEX),
                                                        vesselP.Pdiastole)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(4) = totalPressureP
                  -( vesselD1.getPressure( U(4),
                                           vesselD1.A0Interface[D1_INDEX],
                                           vesselD1.betaInterface[D1_INDEX],
                                           vesselD1.boundaryOffset(D1_INDEX),
                                           vesselD1.Pdiastole)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(5) = totalPressureP
                  -( vesselD2.getPressure( U(5),
                                           vesselD2.A0Interface[D2_INDEX],
                                           vesselD2.betaInterface[D2_INDEX],
                                           vesselD2.boundaryOffset(D2_INDEX),
                                           vesselD2.Pdiastole)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            // std::cout << F << std::endl;
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            // F(0)=u+I(A)
            Jac(0,0) =  1.;      // dF(0)/dU(0)
            // dF(0)/dU(3)
            Jac(0,3) = +vesselP.characteristicDerivative(U(3), P_INDEX+1);

            // F(1)=u-I(A)
            Jac(1,1) =  1.;      // dF(1)/dU(1)
            // dF(1)/dU(4)
            Jac(1,4) = -vesselD1.characteristicDerivative(U(4), D1_INDEX);

            Jac(2,2) =  1.;      // dF(2)/dU(2)
            // dF(2)/dU(5)
            Jac(2,5) = -vesselD2.characteristicDerivative(U(5), D2_INDEX);


            Jac(3,0) =  U(3);                               // dF(3)/dU(0)
            Jac(3,1) = -U(4);                               // dF(3)/dU(1)
            Jac(3,2) = -U(5);                               // dF(3)/dU(2)
            Jac(3,3) =  U(0);                               // dF(3)/dU(3)
            Jac(3,4) = -U(1);                               // dF(3)/dU(4)
            Jac(3,5) = -U(2);                               // dF(3)/dU(5)


            // 0.5*rho*(Q/A)^2+P(A)   P(A)=Pext+\beta*(\sqrt(A)-\sqrt(A_0))
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(4,0) =   U(0)/gravity/Lr;                               // dF(4)/dU(0)
            Jac(4,1) = - U(1)/gravity/Lr;                               // dF(4)/dU(1)
            // dF(4)/dU(3)
            Jac(4,3) = + vesselP.getDPressureDA(U(3), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                                    /vesselP.rho/gravity/Lr;            
            // dF(4)/dU(4)
            Jac(4,4) = - vesselD1.getDPressureDA(U(4), vesselD1.A0Interface[D1_INDEX], vesselD1.betaInterface[D1_INDEX])
                                    /vesselD1.rho/gravity/Lr;           

            Jac(5,0) =   U(0)/gravity/Lr;                               // dF(5)/dU(0)
            Jac(5,2) = - U(2)/gravity/Lr;                               // dF(5)/dU(2)
            // dF(5)/dU(3)
            Jac(5,3) = + vesselP.getDPressureDA(U(3), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                                    /vesselP.rho/gravity/Lr;     
            // dF(5)/dU(5)      
            Jac(5,5) = - vesselD2.getDPressureDA(U(5), vesselD2.A0Interface[D2_INDEX], vesselD2.betaInterface[D2_INDEX])
                                    /vesselD2.rho/gravity/Lr;           
            // std::cout << Jac << std::endl;
            return 0;
        }
    };

    // Native junction solve
    My_Func func(vesselP,vesselD1,vesselD2, P_WM2, D1_W01, D2_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update bifurcation value, 
// used for artery boundary numerical flux calculation 
    vesselP.QMStar  = U(0)*U(3);
    vesselD1.Q0Star = U(1)*U(4);
    vesselD2.Q0Star = U(2)*U(5);

    vesselP.AMStar  = U(3);
    vesselD1.A0Star = U(4);
    vesselD2.A0Star = U(5);

    #ifdef USE_TRANSPORT
    if(vesselP.QMStar>0){// P flow into node
        vesselP.PsiMStar = vesselP.cellPsir_hat[P_INDEX-1];
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star > 0) ){// D1 flow out of node, D2 flow out of node
            vesselD1.Psi0Star = vesselP.PsiMStar;
            vesselD2.Psi0Star = vesselP.PsiMStar;
        }
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star <= 0) ){// D1 flow out of node, D2 flow into node
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD2.Q0Star)+std::abs(vesselP.QMStar);
            vesselD1.Psi0Star = ( std::abs(vesselD2.Q0Star)*vesselD2.Psi0Star 
                                + std::abs(vesselP.QMStar)*vesselP.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star > 0) ){// D1 flow into node, D2 flow out of node
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD1.Q0Star)+std::abs(vesselP.QMStar);
            vesselD2.Psi0Star = ( std::abs(vesselD1.Q0Star)*vesselD1.Psi0Star 
                                + std::abs(vesselP.QMStar)*vesselP.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        // (vesselP.QMStar>0) && (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star <= 0) impossible!
        // P flow into node, D1 flow into node, D2 flow into node impossible

    }else{// vesselP.QMStar<=0, P flow out of node
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star <= 0) ){// D1 flow into node, D2 flow into node
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD1.Q0Star)+std::abs(vesselD2.Q0Star);
            vesselP.PsiMStar = ( std::abs(vesselD1.Q0Star)*vesselD1.Psi0Star
                               + std::abs(vesselD2.Q0Star)*vesselD2.Psi0Star )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star <= 0) ){// D1 flow out of node, D2 flow into node
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            vesselD1.Psi0Star = vesselD2.Psi0Star;
            vesselP.PsiMStar  = vesselD2.Psi0Star;
        }
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star > 0) ){// D1 flow into node, D2 flow out of node
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            vesselD2.Psi0Star = vesselD1.Psi0Star;
            vesselP.PsiMStar  = vesselD1.Psi0Star;
        }
        // (vesselP.QMStar<=0) && (vesselD1.Q0Star > 0) && (vesselD2.Q0Star > 0) impossible!
        // P flow out of node, D1 flow out of node, D2 flow out of node, impossible
    }
    #endif

    return;
}

void solveBif_Resistance(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int  P_INDEX = vesselP.M-1;
    int D1_INDEX = 0;
    int D2_INDEX = 0;


    SmallVector U(6);

    // u1 u2 u3 A1 A2 A3
    U(0) =  vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX];
    U(1) = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX];
    U(2) = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX];
    U(3) =  vesselP.cellAr_hat[ P_INDEX];
    U(4) = vesselD1.cellAl_hat[D1_INDEX];
    U(5) = vesselD2.cellAl_hat[D2_INDEX];


    // Outgoing characteristics u +/- integral(c/A dA) use the local wall law.
    double P_WM2   = vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX]
                   + vesselP.characteristic(vesselP.cellAr_hat[ P_INDEX], P_INDEX+1);

    double D1_W01 = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX]
                  - vesselD1.characteristic(vesselD1.cellAl_hat[D1_INDEX], D1_INDEX);

    double D2_W01 = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX]
                  - vesselD2.characteristic(vesselD2.cellAl_hat[D2_INDEX], D2_INDEX);

struct My_Func {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    double P_WM2, D1_W01, D2_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2,
                double _P_WM2, double _D1_W01, double _D2_W01) : 
            vesselP(P), vesselD1(D1), vesselD2(D2) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01)
            {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            F(0) = U(0)
                        +vesselP.characteristic(U(3), P_INDEX+1)
                        - P_WM2;    // parent W2
            F(1) = U(1)
                        -vesselD1.characteristic(U(4), D1_INDEX)
                        -D1_W01;    // daughter1 W11
            F(2) = U(2)
                        -vesselD2.characteristic(U(5), D2_INDEX)
                        -D2_W01;    // daughter2 W1

            F(3) = U(0)*U(3)-U(1)*U(4)-U(2)*U(5);    // flow rate is same


            double totalPressureP = vesselP.getPressure(U(3),
                                                        vesselP.A0Interface[P_INDEX+1],
                                                        vesselP.betaInterface[P_INDEX+1],
                                                        vesselP.boundaryOffset(P_INDEX),
                                                    vesselP.Pdiastole)
                                   + 0.5*vesselP.rho*std::pow(U(0),2) 
                                   - vesselP.R_distal*U(0)*U(3);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(4) = totalPressureP
                  -( vesselD1.getPressure( U(4),
                                           vesselD1.A0Interface[D1_INDEX],
                                           vesselD1.betaInterface[D1_INDEX],
                                           vesselD1.boundaryOffset(D1_INDEX),
                                        vesselD1.Pdiastole)
                     +vesselD1.R_proximal*U(1)*U(4) 
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(5) = totalPressureP
                  -( vesselD2.getPressure( U(5),
                                           vesselD2.A0Interface[D2_INDEX],
                                           vesselD2.betaInterface[D2_INDEX],
                                           vesselD2.boundaryOffset(D2_INDEX),
                                        vesselD2.Pdiastole)
                    +vesselD2.R_proximal*U(2)*U(5) 
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2

            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            // F(0)=u+I(A)
            Jac(0,0) =  1.;      // dF(0)/dU(0)
            // dF(0)/dU(3)
            Jac(0,3) = +vesselP.characteristicDerivative(U(3), P_INDEX+1);

            // F(1)=u-I(A)
            Jac(1,1) =  1.;      // dF(1)/dU(1)
            // dF(1)/dU(4)
            Jac(1,4) = -vesselD1.characteristicDerivative(U(4), D1_INDEX);

            Jac(2,2) =  1.;      // dF(2)/dU(2)
            // dF(2)/dU(5)
            Jac(2,5) = -vesselD2.characteristicDerivative(U(5), D2_INDEX);


            Jac(3,0) =  U(3);                               // dF(3)/dU(0)
            Jac(3,1) = -U(4);                               // dF(3)/dU(1)
            Jac(3,2) = -U(5);                               // dF(3)/dU(2)
            Jac(3,3) =  U(0);                               // dF(3)/dU(3)
            Jac(3,4) = -U(1);                               // dF(3)/dU(4)
            Jac(3,5) = -U(2);                               // dF(3)/dU(5)


            // 0.5*rho*(Q/A)^2+P(A)   P(A)=Pext+\beta*(\sqrt(A)-\sqrt(A_0))
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(4,0) =   ( vesselP.rho*U(0) - vesselP.R_distal*U(3) )/vesselP.rho/gravity/Lr;                               // dF(4)/dU(0)
            Jac(4,1) = - (vesselD1.rho*U(1) + vesselD1.R_proximal*U(4) )/vesselD1.rho/gravity/Lr;                               // dF(4)/dU(1)
            // dF(4)/dU(3)
            Jac(4,3) = + (vesselP.getDPressureDA(U(3), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                            - vesselP.R_distal*U(0) )/vesselP.rho/gravity/Lr;            
            // dF(4)/dU(4)
            Jac(4,4) = - (vesselD1.getDPressureDA(U(4), vesselD1.A0Interface[D1_INDEX], vesselD1.betaInterface[D1_INDEX])
                            + vesselD1.R_proximal*U(1) )/vesselD1.rho/gravity/Lr;           

            Jac(5,0) =   ( vesselP.rho*U(0) - vesselP.R_distal*U(3) )/vesselP.rho/gravity/Lr;                               // dF(5)/dU(0)
            Jac(5,2) = - (vesselD2.rho*U(2) + vesselD2.R_proximal*U(5) )/vesselD2.rho/gravity/Lr;                               // dF(5)/dU(2)
            // dF(5)/dU(3)
            Jac(5,3) = + (vesselP.getDPressureDA(U(3), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                            - vesselP.R_distal*U(0) )/vesselP.rho/gravity/Lr;      
            // dF(5)/dU(5)      
            Jac(5,5) = - (vesselD2.getDPressureDA(U(5), vesselD2.A0Interface[D2_INDEX], vesselD2.betaInterface[D2_INDEX])
                            + vesselD2.R_proximal*U(2) )/vesselD2.rho/gravity/Lr;           
            return 0;
        }
    };

    // Native junction solve
    My_Func func(vesselP,vesselD1,vesselD2, P_WM2, D1_W01, D2_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update bifurcation value, 
// used for artery boundary numerical flux calculation 
    vesselP.QMStar  = U(0)*U(3);
    vesselD1.Q0Star = U(1)*U(4);
    vesselD2.Q0Star = U(2)*U(5);

    vesselP.AMStar  = U(3);
    vesselD1.A0Star = U(4);
    vesselD2.A0Star = U(5);

#ifdef USE_TRANSPORT
    if(vesselP.QMStar>0){
        vesselP.PsiMStar = vesselP.cellPsir_hat[P_INDEX-1];
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star > 0) ){
            vesselD1.Psi0Star = vesselP.PsiMStar;
            vesselD2.Psi0Star = vesselP.PsiMStar;
        }
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star <= 0) ){
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD2.Q0Star)+std::abs(vesselP.QMStar);
            vesselD1.Psi0Star = ( std::abs(vesselD2.Q0Star)*vesselD2.Psi0Star 
                                + std::abs(vesselP.QMStar)*vesselP.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star > 0) ){
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD1.Q0Star)+std::abs(vesselP.QMStar);
            vesselD2.Psi0Star = ( std::abs(vesselD1.Q0Star)*vesselD1.Psi0Star 
                                + std::abs(vesselP.QMStar)*vesselP.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        // (vesselP.QMStar>0) && (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star <= 0) impossible!

    }else{// vesselP.QMStar<=0
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star <= 0) ){
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            double Q_abs = std::abs(vesselD1.Q0Star)+std::abs(vesselD2.Q0Star);
            vesselP.PsiMStar = ( std::abs(vesselD1.Q0Star)*vesselD1.Psi0Star
                               + std::abs(vesselD2.Q0Star)*vesselD2.Psi0Star )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselD1.Q0Star > 0) && (vesselD2.Q0Star <= 0) ){
            vesselD2.Psi0Star = vesselD2.cellPsil_hat[1];
            vesselD1.Psi0Star = vesselD2.Psi0Star;
            vesselP.PsiMStar  = vesselD2.Psi0Star;
        }
        if ( (vesselD1.Q0Star <= 0) && (vesselD2.Q0Star > 0) ){
            vesselD1.Psi0Star = vesselD1.cellPsil_hat[1];
            vesselD2.Psi0Star = vesselD1.Psi0Star;
            vesselP.PsiMStar  = vesselD1.Psi0Star;
        }
        // (vesselP.QMStar<=0) && (vesselD1.Q0Star > 0) && (vesselD2.Q0Star > 0) impossible!
    }
    #endif

    return;
}

void solveTrif(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int  P_INDEX = vesselP.M-1;
    int D1_INDEX = 0;
    int D2_INDEX = 0;
    int D3_INDEX = 0;

    SmallVector U(8);

    // u1 u2 u3 u4 A1 A2 A3 A4
    U(0) =  vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX];
    U(1) = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX];
    U(2) = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX];
    U(3) = vesselD3.cellQl_hat[D3_INDEX]/ vesselD3.cellAl_hat[D3_INDEX];
    U(4) =  vesselP.cellAr_hat[ P_INDEX];
    U(5) = vesselD1.cellAl_hat[D1_INDEX];
    U(6) = vesselD2.cellAl_hat[D2_INDEX];
    U(7) = vesselD3.cellAl_hat[D3_INDEX];


    double P_WM2   = vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX]
                   + vesselP.characteristic(vesselP.cellAr_hat[ P_INDEX], P_INDEX+1);

    double D1_W01 = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX]
                  - vesselD1.characteristic(vesselD1.cellAl_hat[D1_INDEX], D1_INDEX);
    double D2_W01 = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX]
                  - vesselD2.characteristic(vesselD2.cellAl_hat[D2_INDEX], D2_INDEX);
    double D3_W01 = vesselD3.cellQl_hat[D3_INDEX]/ vesselD3.cellAl_hat[D3_INDEX]
                  - vesselD3.characteristic(vesselD3.cellAl_hat[D3_INDEX], D3_INDEX);


struct My_Func {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    Artery &vesselD3;
    double P_WM2, D1_W01, D2_W01, D3_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2, Artery &D3,
                double _P_WM2, double _D1_W01, double _D2_W01, double _D3_W01) : 
            vesselP(P), vesselD1(D1), vesselD2(D2) , vesselD3(D3) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01), D3_W01(_D3_W01)
            {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;
            int D3_INDEX = 0;

            // u1 u2 u3 u4 A1 A2 A3 A4
            F(0) = U(0)
                        +vesselP.characteristic(U(4), P_INDEX+1)
                        - P_WM2;    // parent W2
            F(1) = U(1)
                        -vesselD1.characteristic(U(5), D1_INDEX)
                        -D1_W01;    // daughter1 W11
            F(2) = U(2)
                        -vesselD2.characteristic(U(6), D2_INDEX)
                        -D2_W01;    // daughter2 W1
            F(3) = U(3)
                        -vesselD3.characteristic(U(7), D3_INDEX)
                        -D3_W01;    // daughter3 W1

            F(4) = U(0)*U(4)-U(1)*U(5)-U(2)*U(6)-U(3)*U(7);    // flow rate is same


            double totalPressureP = vesselP.getPressure(U(4),
                                                vesselP.A0Interface[P_INDEX+1],
                                                vesselP.betaInterface[P_INDEX+1],
                                                vesselP.boundaryOffset(P_INDEX),
                                            vesselP.Pdiastole)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(5) = totalPressureP
                  -( vesselD1.getPressure(U(5),
                                  vesselD1.A0Interface[D1_INDEX],
                                  vesselD1.betaInterface[D1_INDEX],
                                  vesselD1.boundaryOffset(D1_INDEX),
                                vesselD1.Pdiastole)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(6) = totalPressureP
                  -( vesselD2.getPressure(U(6),
                                  vesselD2.A0Interface[D2_INDEX],
                                  vesselD2.betaInterface[D2_INDEX],
                                  vesselD2.boundaryOffset(D2_INDEX),
                                vesselD2.Pdiastole)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            F(7) = totalPressureP
                  -( vesselD3.getPressure(U(7),
                                  vesselD3.A0Interface[D3_INDEX],
                                  vesselD3.betaInterface[D3_INDEX],
                                  vesselD3.boundaryOffset(D3_INDEX),
                                vesselD3.Pdiastole)
                    +0.5*vesselD3.rho*std::pow(U(3),2) ) /vesselD3.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;
            int D3_INDEX = 0;

            // u1 u2 u3 u4 A1 A2 A3 A4
            // u+I(A)
            Jac(0,0) =  1.;      // dF(0)/dU(0)
            // dF(0)/dU(4)
            Jac(0,4) = +vesselP.characteristicDerivative(U(4), P_INDEX+1);

            Jac(1,1) =  1.;      // dF(1)/dU(1)
            // dF(1)/dU(5)
            Jac(1,5) = -vesselD1.characteristicDerivative(U(5), D1_INDEX);

            Jac(2,2) =  1.;      // dF(2)/dU(2)
            // dF(2)/dU(6)
            Jac(2,6) = -vesselD2.characteristicDerivative(U(6), D2_INDEX);
            
            Jac(3,3) =  1.;      // dF(3)/dU(3)
            // dF(3)/dU(7)
            Jac(3,7) = -vesselD3.characteristicDerivative(U(7), D3_INDEX);

            Jac(4,0) =  U(4);                               // dF(4)/dU(0)
            Jac(4,1) = -U(5);                               // dF(4)/dU(1)
            Jac(4,2) = -U(6);                               // dF(4)/dU(2)
            Jac(4,3) = -U(7);                               // dF(4)/dU(3)
            Jac(4,4) =  U(0);                               // dF(4)/dU(4)
            Jac(4,5) = -U(1);                               // dF(4)/dU(5)
            Jac(4,6) = -U(2);                               // dF(4)/dU(6)
            Jac(4,7) = -U(3);                               // dF(4)/dU(7)

            // 0.5*rho*(Q/A)^2+P(A)   P(A)=Pext+\beta*(\sqrt(A)-\sqrt(A_0))
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(5,0) =   U(0)/gravity/Lr;                         // dF(5)/dU(0)
            Jac(5,1) = - U(1)/gravity/Lr;                         // dF(5)/dU(1)
            // dF(5)/dU(4)
            Jac(5,4) = + vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                                    /vesselP.rho/gravity/Lr;            
            // dF(5)/dU(5)
            Jac(5,5) = - vesselD1.getDPressureDA(U(5), vesselD1.A0Interface[D1_INDEX], vesselD1.betaInterface[D1_INDEX])
                                    /vesselD1.rho/gravity/Lr;            

            Jac(6,0) =   U(0)/gravity/Lr;                       // dF(6)/dU(0)
            Jac(6,2) = - U(2)/gravity/Lr;                       // dF(6)/dU(2)
            // dF(6)/dU(4)
            Jac(6,4) = + vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                                    /vesselP.rho/gravity/Lr;    
            // dF(6)/dU(6)
            Jac(6,6) = - vesselD2.getDPressureDA(U(6), vesselD2.A0Interface[D2_INDEX], vesselD2.betaInterface[D2_INDEX])
                                    /vesselD2.rho/gravity/Lr;            

            Jac(7,0) =   U(0)/gravity/Lr;                       // dF(7)/dU(0)
            Jac(7,3) = - U(3)/gravity/Lr;                       // dF(7)/dU(3)
            // dF(7)/dU(4)
            Jac(7,4) = + vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                                    /vesselP.rho/gravity/Lr;    
            // dF(7)/dU(7)
            Jac(7,7) = - vesselD3.getDPressureDA(U(7), vesselD3.A0Interface[D3_INDEX], vesselD3.betaInterface[D3_INDEX])
                                    /vesselD3.rho/gravity/Lr;            
            return 0;
        }
    };

    My_Func func(vesselP,vesselD1,vesselD2,vesselD3, P_WM2, D1_W01, D2_W01, D3_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update trifurcation value
    vesselP.QMStar  = U(0)*U(4);
    vesselD1.Q0Star = U(1)*U(5);
    vesselD2.Q0Star = U(2)*U(6);
    vesselD3.Q0Star = U(3)*U(7);

    vesselP.AMStar  = U(4);
    vesselD1.A0Star = U(5);
    vesselD2.A0Star = U(6);
    vesselD3.A0Star = U(7);

#ifdef USE_TRANSPORT

#endif

    return;
}

void solveTrif_Resistance(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int  P_INDEX = vesselP.M-1;
    int D1_INDEX = 0;
    int D2_INDEX = 0;
    int D3_INDEX = 0;

    SmallVector U(8);

    // u1 u2 u3 u4 A1 A2 A3 A4
    U(0) =  vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX];
    U(1) = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX];
    U(2) = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX];
    U(3) = vesselD3.cellQl_hat[D3_INDEX]/ vesselD3.cellAl_hat[D3_INDEX];
    U(4) =  vesselP.cellAr_hat[ P_INDEX];
    U(5) = vesselD1.cellAl_hat[D1_INDEX];
    U(6) = vesselD2.cellAl_hat[D2_INDEX];
    U(7) = vesselD3.cellAl_hat[D3_INDEX];


    double P_WM2   = vesselP.cellQr_hat[ P_INDEX]/  vesselP.cellAr_hat[ P_INDEX]
                   + vesselP.characteristic(vesselP.cellAr_hat[ P_INDEX], P_INDEX+1);

    double D1_W01 = vesselD1.cellQl_hat[D1_INDEX]/ vesselD1.cellAl_hat[D1_INDEX]
                  - vesselD1.characteristic(vesselD1.cellAl_hat[D1_INDEX], D1_INDEX);
    double D2_W01 = vesselD2.cellQl_hat[D2_INDEX]/ vesselD2.cellAl_hat[D2_INDEX]
                  - vesselD2.characteristic(vesselD2.cellAl_hat[D2_INDEX], D2_INDEX);
    double D3_W01 = vesselD3.cellQl_hat[D3_INDEX]/ vesselD3.cellAl_hat[D3_INDEX]
                  - vesselD3.characteristic(vesselD3.cellAl_hat[D3_INDEX], D3_INDEX);


struct My_Func {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    Artery &vesselD3;
    double P_WM2, D1_W01, D2_W01, D3_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2, Artery &D3,
                double _P_WM2, double _D1_W01, double _D2_W01, double _D3_W01) : 
            vesselP(P), vesselD1(D1), vesselD2(D2) , vesselD3(D3) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01), D3_W01(_D3_W01)
            {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;
            int D3_INDEX = 0;

            // u1 u2 u3 u4 A1 A2 A3 A4
            F(0) = U(0)
                        +vesselP.characteristic(U(4), P_INDEX+1)
                        - P_WM2;    // parent W2
            F(1) = U(1)
                        -vesselD1.characteristic(U(5), D1_INDEX)
                        -D1_W01;    // daughter1 W11
            F(2) = U(2)
                        -vesselD2.characteristic(U(6), D2_INDEX)
                        -D2_W01;    // daughter2 W1
            F(3) = U(3)
                        -vesselD3.characteristic(U(7), D3_INDEX)
                        -D3_W01;    // daughter3 W1

            F(4) = U(0)*U(4)-U(1)*U(5)-U(2)*U(6)-U(3)*U(7);    // flow rate is same


            double totalPressureP = vesselP.getPressure(U(4),
                                                vesselP.A0Interface[P_INDEX+1],
                                                vesselP.betaInterface[P_INDEX+1],
                                                vesselP.boundaryOffset(P_INDEX),
                                            vesselP.Pdiastole)
                                                -vesselP.R_distal*U(0)*U(4)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(5) = totalPressureP
                  -( vesselD1.getPressure(U(5),
                                  vesselD1.A0Interface[D1_INDEX],
                                  vesselD1.betaInterface[D1_INDEX],
                                  vesselD1.boundaryOffset(D1_INDEX),
                                vesselD1.Pdiastole)
                                  +vesselD1.R_proximal*U(1)*U(5)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(6) = totalPressureP
                  -( vesselD2.getPressure(U(6),
                                  vesselD2.A0Interface[D2_INDEX],
                                  vesselD2.betaInterface[D2_INDEX],
                                  vesselD2.boundaryOffset(D2_INDEX),
                                vesselD2.Pdiastole)
                                  +vesselD2.R_proximal*U(2)*U(6)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            F(7) = totalPressureP
                  -( vesselD3.getPressure(U(7),
                                  vesselD3.A0Interface[D3_INDEX],
                                  vesselD3.betaInterface[D3_INDEX],
                                  vesselD3.boundaryOffset(D3_INDEX),
                                vesselD3.Pdiastole)
                                  +vesselD3.R_proximal*U(3)*U(7)
                    +0.5*vesselD3.rho*std::pow(U(3),2) ) /vesselD3.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int  P_INDEX = vesselP.M-1;
            int D1_INDEX = 0;
            int D2_INDEX = 0;
            int D3_INDEX = 0;

            // u1 u2 u3 u4 A1 A2 A3 A4
            // u+I(A)
            Jac(0,0) =  1.;      // dF(0)/dU(0)
            // dF(0)/dU(4)
            Jac(0,4) = +vesselP.characteristicDerivative(U(4), P_INDEX+1);

            Jac(1,1) =  1.;      // dF(1)/dU(1)
            // dF(1)/dU(5)
            Jac(1,5) = -vesselD1.characteristicDerivative(U(5), D1_INDEX);

            Jac(2,2) =  1.;      // dF(2)/dU(2)
            // dF(2)/dU(6)
            Jac(2,6) = -vesselD2.characteristicDerivative(U(6), D2_INDEX);
            
            Jac(3,3) =  1.;      // dF(3)/dU(3)
            // dF(3)/dU(7)
            Jac(3,7) = -vesselD3.characteristicDerivative(U(7), D3_INDEX);

            Jac(4,0) =  U(4);                               // dF(4)/dU(0)
            Jac(4,1) = -U(5);                               // dF(4)/dU(1)
            Jac(4,2) = -U(6);                               // dF(4)/dU(2)
            Jac(4,3) = -U(7);                               // dF(4)/dU(3)
            Jac(4,4) =  U(0);                               // dF(4)/dU(4)
            Jac(4,5) = -U(1);                               // dF(4)/dU(5)
            Jac(4,6) = -U(2);                               // dF(4)/dU(6)
            Jac(4,7) = -U(3);                               // dF(4)/dU(7)

            // 0.5*rho*(Q/A)^2+P(A)   P(A)=Pext+\beta*(\sqrt(A)-\sqrt(A_0))
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(5,0) =   (vesselP.rho*U(0)-vesselP.R_distal*U(4))/vesselP.rho/gravity/Lr;                         // dF(5)/dU(0)
            Jac(5,1) = - (vesselD1.rho*U(1)+vesselD1.R_proximal*U(5))/vesselD1.rho/gravity/Lr;                         // dF(5)/dU(1)
            // dF(5)/dU(4)
            Jac(5,4) = + (vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                            -vesselP.R_distal*U(0) )/vesselP.rho/gravity/Lr;            
            // dF(5)/dU(5)
            Jac(5,5) = - (vesselD1.getDPressureDA(U(5), vesselD1.A0Interface[D1_INDEX], vesselD1.betaInterface[D1_INDEX])
                            +vesselD1.R_proximal*U(1) )/vesselD1.rho/gravity/Lr;            

            Jac(6,0) =   (vesselP.rho*U(0)-vesselP.R_distal*U(4))/vesselP.rho/gravity/Lr;                        // dF(6)/dU(0)
            Jac(6,2) = - (vesselD2.rho*U(2)+vesselD2.R_proximal*U(6))/vesselD2.rho/gravity/Lr;                       // dF(6)/dU(2)
            // dF(6)/dU(4)
            Jac(6,4) = + (vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                            -vesselP.R_distal*U(0) )/vesselP.rho/gravity/Lr;    
            // dF(6)/dU(6)
            Jac(6,6) = - (vesselD2.getDPressureDA(U(6), vesselD2.A0Interface[D2_INDEX], vesselD2.betaInterface[D2_INDEX])
                            +vesselD2.R_proximal*U(2) )/vesselD2.rho/gravity/Lr;            

            Jac(7,0) =   (vesselP.rho*U(0)-vesselP.R_distal*U(4))/vesselP.rho/gravity/Lr;                        // dF(7)/dU(0)
            Jac(7,3) = - (vesselD3.rho*U(3)+vesselD3.R_proximal*U(7))/vesselD3.rho/gravity/Lr;                       // dF(7)/dU(3)
            // dF(7)/dU(4)
            Jac(7,4) = + (vesselP.getDPressureDA(U(4), vesselP.A0Interface[ P_INDEX+1], vesselP.betaInterface[ P_INDEX+1])
                            -vesselP.R_distal*U(0) )/vesselP.rho/gravity/Lr;    
            // dF(7)/dU(7)
            Jac(7,7) = - (vesselD3.getDPressureDA(U(7), vesselD3.A0Interface[D3_INDEX], vesselD3.betaInterface[D3_INDEX])
                            +vesselD3.R_proximal*U(3))/vesselD3.rho/gravity/Lr;            
            return 0;
        }
    };

    My_Func func(vesselP,vesselD1,vesselD2,vesselD3, P_WM2, D1_W01, D2_W01, D3_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update trifurcation value
    vesselP.QMStar  = U(0)*U(4);
    vesselD1.Q0Star = U(1)*U(5);
    vesselD2.Q0Star = U(2)*U(6);
    vesselD3.Q0Star = U(3)*U(7);

    vesselP.AMStar  = U(4);
    vesselD1.A0Star = U(5);
    vesselD2.A0Star = U(6);
    vesselD3.A0Star = U(7);

    return;
}

void solveMerge(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int P1_INDEX = vesselP1.M-1;
    int P2_INDEX = vesselP2.M-1;
    int  D_INDEX = 0;


    SmallVector U(6);

    // u1 u2 u3 A1 A2 A3
    U(0) = vesselP1.cellQr_hat[P1_INDEX]/vesselP1.cellAr_hat[P1_INDEX];
    U(1) = vesselP2.cellQr_hat[P2_INDEX]/vesselP2.cellAr_hat[P2_INDEX];
    U(2) =  vesselD.cellQl_hat[ D_INDEX]/ vesselD.cellAl_hat[ D_INDEX];
    U(3) = vesselP1.cellAr_hat[P1_INDEX];
    U(4) = vesselP2.cellAr_hat[P2_INDEX];
    U(5) =  vesselD.cellAl_hat[ D_INDEX];

    double P1_WM2 = vesselP1.cellQr_hat[P1_INDEX]/vesselP1.cellAr_hat[P1_INDEX]
                  + vesselP1.characteristic(vesselP1.cellAr_hat[P1_INDEX], P1_INDEX+1);
    double P2_WM2 = vesselP2.cellQr_hat[P2_INDEX]/vesselP2.cellAr_hat[P2_INDEX]
                + vesselP2.characteristic(vesselP2.cellAr_hat[P2_INDEX], P2_INDEX+1);
    double D_W01 = vesselD.cellQl_hat[ D_INDEX]/ vesselD.cellAl_hat[ D_INDEX]
                - vesselD.characteristic(vesselD.cellAl_hat[D_INDEX], D_INDEX);

    struct My_Func {
        Artery &vesselP1;
        Artery &vesselP2;
        Artery &vesselD;
        double P1_WM2, P2_WM2, D_W01;
        My_Func(Artery &P1, Artery &P2, Artery &D,
                double _P1_WM2, double _P2_WM2, double _D_W01)
        : 
        vesselP1(P1), vesselP2(P2), vesselD(D),
        P1_WM2(_P1_WM2), P2_WM2(_P2_WM2), D_W01(_D_W01)
        {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int P1_INDEX = vesselP1.M-1;
            int P2_INDEX = vesselP2.M-1;
            int  D_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            F(0) = U(0)+vesselP1.characteristic(U(3), P1_INDEX+1)
                    -P1_WM2;    // parent1 W2
            F(1) = U(1)+vesselP2.characteristic(U(4), P2_INDEX+1)
                    -P2_WM2;    // parent2 W2
            F(2) = U(2)-vesselD.characteristic(U(5), D_INDEX)
                    - D_W01;    // daughter W1
            F(3) = U(0)*U(3)+U(1)*U(4)-U(2)*U(5);    // flow rate is same

            double totalPressureD = (vesselD.getPressure(U(5),
                                                        vesselD.A0Interface[D_INDEX],
                                                        vesselD.betaInterface[D_INDEX],
                                                        vesselD.boundaryOffset(D_INDEX),
                                                    vesselD.Pdiastole)
                                   +0.5*vesselD.rho*std::pow(U(2),2) )/vesselD.rho/gravity/Lr;
            F(4) =-totalPressureD
                  +( vesselP1.getPressure(U(3),
                                vesselP1.A0Interface[P1_INDEX+1],
                                vesselP1.betaInterface[P1_INDEX+1],
                                vesselP1.boundaryOffset(P1_INDEX),
                            vesselP1.Pdiastole)
                    +0.5*vesselP1.rho*std::pow(U(0),2) ) /vesselP1.rho/gravity/Lr;    // total pressure is same, P_p1 = P_d
            F(5) =-totalPressureD
                  +( vesselP2.getPressure(U(4),
                                  vesselP2.A0Interface[P2_INDEX+1],
                                  vesselP2.betaInterface[P2_INDEX+1],
                                  vesselP2.boundaryOffset(P2_INDEX),
                                vesselP2.Pdiastole)
                    +0.5*vesselP2.rho*std::pow(U(1),2) ) /vesselP2.rho/gravity/Lr;    // total pressure is same, P_p2 = P_d
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int P1_INDEX = vesselP1.M-1;
            int P2_INDEX = vesselP2.M-1;
            int  D_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            Jac(0,0) = 1.;      // dF(0)/dU(0)
            // dF(0)/dU(3)
            Jac(0,3) =+vesselP1.characteristicDerivative(U(3), P1_INDEX+1);

            Jac(1,1) = 1.;      // dF(1)/dU(1)
            // dF(1)/dU(4)
            Jac(1,4) =+vesselP2.characteristicDerivative(U(4), P2_INDEX+1);

            Jac(2,2) = 1.;      // dF(2)/dU(2)
            // dF(2)/dU(5)
            Jac(2,5) =-vesselD.characteristicDerivative(U(5), D_INDEX);


            Jac(3,0) =  U(3);                               // dF(3)/dU(0)
            Jac(3,1) =  U(4);                               // dF(3)/dU(1)
            Jac(3,2) = -U(5);                               // dF(3)/dU(2)
            Jac(3,3) =  U(0);                               // dF(3)/dU(3)
            Jac(3,4) =  U(1);                               // dF(3)/dU(4)
            Jac(3,5) = -U(2);                               // dF(3)/dU(5)


            // 0.5*rho*(Q/A)^2+P(A) 
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(4,0) =   U(0)/gravity/Lr;           // dF(4)/dU(0)
            Jac(4,2) = - U(2)/gravity/Lr;           // dF(4)/dU(2)
            // dF(4)/dU(3)
            Jac(4,3) = + vesselP1.getDPressureDA(U(3), vesselP1.A0Interface[P1_INDEX+1], vesselP1.betaInterface[P1_INDEX+1])
                                        /vesselP1.rho/gravity/Lr;
            // dF(4)/dU(5)
            Jac(4,5) = - vesselD.getDPressureDA(U(5), vesselD.A0Interface[ D_INDEX], vesselD.betaInterface[ D_INDEX])
                                        /vesselD.rho/gravity/Lr;

            Jac(5,1) =   U(1)/gravity/Lr;           // dF(5)/dU(1)
            Jac(5,2) = - U(2)/gravity/Lr;           // dF(5)/dU(2)
            // dF(5)/dU(4)
            Jac(5,4) = + vesselP2.getDPressureDA(U(4), vesselP2.A0Interface[P2_INDEX+1], vesselP2.betaInterface[P2_INDEX+1])
                                        /vesselP2.rho/gravity/Lr;
            // dF(5)/dU(5)
            Jac(5,5) = - vesselD.getDPressureDA(U(5), vesselD.A0Interface[ D_INDEX], vesselD.betaInterface[ D_INDEX])
                                        /vesselD.rho/gravity/Lr;
            return 0;
        }
    };

    My_Func func(vesselP1,vesselP2,vesselD, P1_WM2, P2_WM2, D_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update merge value
    vesselP1.QMStar = U(0)*U(3);
    vesselP2.QMStar = U(1)*U(4);
    vesselD.Q0Star  = U(2)*U(5);

    vesselP1.AMStar = U(3);
    vesselP2.AMStar = U(4);
    vesselD.A0Star  = U(5);

    #ifdef USE_TRANSPORT
    if(vesselD.Q0Star<0){// D flow into node
        vesselD.Psi0Star = vesselD.cellPsil_hat[1];
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar < 0) ){// P1 flow out of node, P2 flow out of node
            vesselP1.PsiMStar = vesselD.Psi0Star;
            vesselP2.PsiMStar = vesselD.Psi0Star;
        }
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar >= 0) ){// P1 flow out of node, P2 flow into node
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            double Q_abs = std::abs(vesselD.Q0Star)+std::abs(vesselP2.QMStar);
            vesselP1.PsiMStar = ( std::abs(vesselD.Q0Star)*vesselD.Psi0Star
                                + std::abs(vesselP2.QMStar)*vesselP2.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar < 0) ){// P1 flow into node, P2 flow out of node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            double Q_abs = std::abs(vesselD.Q0Star)+std::abs(vesselP1.QMStar);
            vesselP2.PsiMStar = ( std::abs(vesselD.Q0Star)*vesselD.Psi0Star
                                + std::abs(vesselP1.QMStar)*vesselP1.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        // (vesselD.Q0Star<0) && (vesselP1.QMStar >= 0) && (vesselP2.QMStar >= 0) 
        // D flow into node, P1 flow into node, P2 flow into node, impossible!

    }else{// vesselD.Q0Star>=0 // D flow out of node
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar >= 0) ){// P1 flow into node, P2 flow into node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            double Q_abs = std::abs(vesselP1.QMStar)+std::abs(vesselP2.QMStar);
            vesselD.Psi0Star = ( std::abs(vesselP1.QMStar)*vesselP1.PsiMStar
                               + std::abs(vesselP2.QMStar)*vesselP2.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar < 0) ){// P1 flow into node, P2 flow out of node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            vesselP2.PsiMStar = vesselP1.PsiMStar;
            vesselD.Psi0Star = vesselP1.PsiMStar;
        }
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar >= 0) ){// P1 flow out of node, P2 flow into node
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            vesselP1.PsiMStar = vesselP2.PsiMStar;
            vesselD.Psi0Star = vesselP2.PsiMStar;
        }
        // (vesselD.Q0Star>=0) && (vesselP1.QMStar < 0) && (vesselP2.QMStar < 0) 
        // D flow out of node, P1 flow out of node, P2 flow out of node, impossible!
    }
    #endif

    return;

}

void solveMerge_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex)
{

    bool ok = false;
    size_t j=0;

    int P1_INDEX = vesselP1.M-1;
    int P2_INDEX = vesselP2.M-1;
    int  D_INDEX = 0;


    SmallVector U(6);

    // u1 u2 u3 A1 A2 A3
    U(0) = vesselP1.cellQr_hat[P1_INDEX]/vesselP1.cellAr_hat[P1_INDEX];
    U(1) = vesselP2.cellQr_hat[P2_INDEX]/vesselP2.cellAr_hat[P2_INDEX];
    U(2) =  vesselD.cellQl_hat[ D_INDEX]/ vesselD.cellAl_hat[ D_INDEX];
    U(3) = vesselP1.cellAr_hat[P1_INDEX];
    U(4) = vesselP2.cellAr_hat[P2_INDEX];
    U(5) =  vesselD.cellAl_hat[ D_INDEX];

    double P1_WM2 = vesselP1.cellQr_hat[P1_INDEX]/vesselP1.cellAr_hat[P1_INDEX]
                  + vesselP1.characteristic(vesselP1.cellAr_hat[P1_INDEX], P1_INDEX+1);
    double P2_WM2 = vesselP2.cellQr_hat[P2_INDEX]/vesselP2.cellAr_hat[P2_INDEX]
                + vesselP2.characteristic(vesselP2.cellAr_hat[P2_INDEX], P2_INDEX+1);
    double D_W01 = vesselD.cellQl_hat[ D_INDEX]/ vesselD.cellAl_hat[ D_INDEX]
                - vesselD.characteristic(vesselD.cellAl_hat[D_INDEX], D_INDEX);

    struct My_Func {
        Artery &vesselP1;
        Artery &vesselP2;
        Artery &vesselD;
        double P1_WM2, P2_WM2, D_W01;
        My_Func(Artery &P1, Artery &P2, Artery &D,
                double _P1_WM2, double _P2_WM2, double _D_W01)
        : 
        vesselP1(P1), vesselP2(P2), vesselD(D),
        P1_WM2(_P1_WM2), P2_WM2(_P2_WM2), D_W01(_D_W01)
        {}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int P1_INDEX = vesselP1.M-1;
            int P2_INDEX = vesselP2.M-1;
            int  D_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            F(0) = U(0)+vesselP1.characteristic(U(3), P1_INDEX+1)
                    -P1_WM2;    // parent1 W2
            F(1) = U(1)+vesselP2.characteristic(U(4), P2_INDEX+1)
                    -P2_WM2;    // parent2 W2
            F(2) = U(2)-vesselD.characteristic(U(5), D_INDEX)
                    - D_W01;    // daughter W1
            F(3) = U(0)*U(3)+U(1)*U(4)-U(2)*U(5);    // flow rate is same

            double totalPressureD = (vesselD.getPressure(U(5),
                                                        vesselD.A0Interface[D_INDEX],
                                                        vesselD.betaInterface[D_INDEX],
                                                        vesselD.boundaryOffset(D_INDEX),
                                                    vesselD.Pdiastole)
                                    +vesselD.R_proximal*U(2)*U(5)
                                   +0.5*vesselD.rho*std::pow(U(2),2))/vesselD.rho/gravity/Lr;
            F(4) =-totalPressureD
                  +( vesselP1.getPressure(U(3),
                                vesselP1.A0Interface[P1_INDEX+1],
                                vesselP1.betaInterface[P1_INDEX+1],
                                vesselP1.boundaryOffset(P1_INDEX),
                                vesselP1.Pdiastole)
                                -vesselP1.R_distal*U(0)*U(3)
                    +0.5*vesselP1.rho*std::pow(U(0),2) ) /vesselP1.rho/gravity/Lr;    // total pressure is same, P_p1 = P_d
            F(5) =-totalPressureD
                  +( vesselP2.getPressure(U(4),
                                  vesselP2.A0Interface[P2_INDEX+1],
                                  vesselP2.betaInterface[P2_INDEX+1],
                                  vesselP2.boundaryOffset(P2_INDEX),
                                vesselP2.Pdiastole)
                                  -vesselP2.R_distal*U(1)*U(4)
                    +0.5*vesselP2.rho*std::pow(U(1),2) ) /vesselP2.rho/gravity/Lr;    // total pressure is same, P_p2 = P_d
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int P1_INDEX = vesselP1.M-1;
            int P2_INDEX = vesselP2.M-1;
            int  D_INDEX = 0;

            // u1 u2 u3 A1 A2 A3
            Jac(0,0) = 1.;      // dF(0)/dU(0)
            // dF(0)/dU(3)
            Jac(0,3) =+vesselP1.characteristicDerivative(U(3), P1_INDEX+1);

            Jac(1,1) = 1.;      // dF(1)/dU(1)
            // dF(1)/dU(4)
            Jac(1,4) =+vesselP2.characteristicDerivative(U(4), P2_INDEX+1);

            Jac(2,2) = 1.;      // dF(2)/dU(2)
            // dF(2)/dU(5)
            Jac(2,5) =-vesselD.characteristicDerivative(U(5), D_INDEX);


            Jac(3,0) =  U(3);                               // dF(3)/dU(0)
            Jac(3,1) =  U(4);                               // dF(3)/dU(1)
            Jac(3,2) = -U(5);                               // dF(3)/dU(2)
            Jac(3,3) =  U(0);                               // dF(3)/dU(3)
            Jac(3,4) =  U(1);                               // dF(3)/dU(4)
            Jac(3,5) = -U(2);                               // dF(3)/dU(5)


            // 0.5*rho*(Q/A)^2+P(A) 
            // dF(4)/dU(0)= rho*Q/(A)^2 dF(4)/dU(3)= -rho*(Q)^2/(A)^3+0.5*rho/sqrt(A)
            Jac(4,0) =   (vesselP1.rho*U(0) - vesselP1.R_distal *U(3))/vesselP1.rho/gravity/Lr;           // dF(4)/dU(0)
            Jac(4,2) = - ( vesselD.rho*U(2) + vesselD.R_proximal*U(5))/ vesselD.rho/gravity/Lr;           // dF(4)/dU(2)
            // dF(4)/dU(3)
            Jac(4,3) = + (vesselP1.getDPressureDA(U(3), vesselP1.A0Interface[P1_INDEX+1], vesselP1.betaInterface[P1_INDEX+1])
                            - vesselP1.R_distal *U(0) )/vesselP1.rho/gravity/Lr;
            // dF(4)/dU(5)
            Jac(4,5) = - (vesselD.getDPressureDA(U(5), vesselD.A0Interface[ D_INDEX], vesselD.betaInterface[ D_INDEX])
                            + vesselD.R_proximal*U(2) ) /vesselD.rho/gravity/Lr;

            Jac(5,1) =   (vesselP2.rho*U(1) - vesselP2.R_distal *U(4))/vesselP2.rho/gravity/Lr;           // dF(5)/dU(1)
            Jac(5,2) = - (vesselD.rho*U(2)+vesselD.R_proximal*U(5))/vesselD.rho/gravity/Lr;           // dF(5)/dU(2)
            // dF(5)/dU(4)
            Jac(5,4) = + (vesselP2.getDPressureDA(U(4), vesselP2.A0Interface[P2_INDEX+1], vesselP2.betaInterface[P2_INDEX+1])
                            - vesselP2.R_distal *U(1) )/vesselP2.rho/gravity/Lr;
            // dF(5)/dU(5)
            Jac(5,5) = - ( vesselD.getDPressureDA(U(5), vesselD.A0Interface[ D_INDEX], vesselD.betaInterface[ D_INDEX])
                            + vesselD.R_proximal*U(2) )/vesselD.rho/gravity/Lr;
            return 0;
        }
    };

    My_Func func(vesselP1,vesselP2,vesselD, P1_WM2, P2_WM2, D_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// update merge value
    vesselP1.QMStar = U(0)*U(3);
    vesselP2.QMStar = U(1)*U(4);
    vesselD.Q0Star  = U(2)*U(5);

    vesselP1.AMStar = U(3);
    vesselP2.AMStar = U(4);
    vesselD.A0Star  = U(5);

    #ifdef USE_TRANSPORT
    if(vesselD.Q0Star<0){// D flow into node
        vesselD.Psi0Star = vesselD.cellPsil_hat[1];
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar < 0) ){// P1 flow out of node, P2 flow out of node
            vesselP1.PsiMStar = vesselD.Psi0Star;
            vesselP2.PsiMStar = vesselD.Psi0Star;
        }
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar >= 0) ){// P1 flow out of node, P2 flow into node
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            double Q_abs = std::abs(vesselD.Q0Star)+std::abs(vesselP2.QMStar);
            vesselP1.PsiMStar = ( std::abs(vesselD.Q0Star)*vesselD.Psi0Star
                                + std::abs(vesselP2.QMStar)*vesselP2.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar < 0) ){// P1 flow into node, P2 flow out of node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            double Q_abs = std::abs(vesselD.Q0Star)+std::abs(vesselP1.QMStar);
            vesselP2.PsiMStar = ( std::abs(vesselD.Q0Star)*vesselD.Psi0Star
                                + std::abs(vesselP1.QMStar)*vesselP1.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        // (vesselD.Q0Star<0) && (vesselP1.QMStar >= 0) && (vesselP2.QMStar >= 0) 
        // D flow into node, P1 flow into node, P2 flow into node, impossible!

    }else{// vesselD.Q0Star>=0 // D flow out of node
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar >= 0) ){// P1 flow into node, P2 flow into node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            double Q_abs = std::abs(vesselP1.QMStar)+std::abs(vesselP2.QMStar);
            vesselD.Psi0Star = ( std::abs(vesselP1.QMStar)*vesselP1.PsiMStar
                               + std::abs(vesselP2.QMStar)*vesselP2.PsiMStar )/(std::abs(Q_abs)+1e-20);
        }
        if ( (vesselP1.QMStar >= 0) && (vesselP2.QMStar < 0) ){// P1 flow into node, P2 flow out of node
            vesselP1.PsiMStar = vesselP1.cellPsir_hat[P1_INDEX-1];
            vesselP2.PsiMStar = vesselP1.PsiMStar;
            vesselD.Psi0Star = vesselP1.PsiMStar;
        }
        if ( (vesselP1.QMStar < 0) && (vesselP2.QMStar >= 0) ){// P1 flow out of node, P2 flow into node
            vesselP2.PsiMStar = vesselP2.cellPsir_hat[P2_INDEX-1];
            vesselP1.PsiMStar = vesselP2.PsiMStar;
            vesselD.Psi0Star = vesselP2.PsiMStar;
        }
        // (vesselD.Q0Star>=0) && (vesselP1.QMStar < 0) && (vesselP2.QMStar < 0) 
        // D flow out of node, P1 flow out of node, P2 flow out of node, impossible!
    }
    #endif

    return;

}

void solveConjunction(Artery &vesselP, Artery &vesselD, double dt, int nodeIndex)
{


    bool ok = false;
    size_t j=0;

    SmallVector U(4);

    int P_INDEX = vesselP.M-1;
    int D_INDEX = 0;

    // u1 u2 A1 A2
    U(0) = vesselP.cellQr_hat[P_INDEX]/vesselP.cellAr_hat[P_INDEX];
    U(1) = vesselD.cellQl_hat[D_INDEX]/vesselD.cellAl_hat[D_INDEX];
    U(2) = vesselP.cellAr_hat[P_INDEX];
    U(3) = vesselD.cellAl_hat[D_INDEX];

    double P_WM2 = vesselP.cellQr_hat[P_INDEX]/vesselP.cellAr_hat[P_INDEX]
                    + vesselP.characteristic(vesselP.cellAr_hat[P_INDEX], P_INDEX+1) ;
    double D_W01 = vesselD.cellQl_hat[D_INDEX]/vesselD.cellAl_hat[D_INDEX]
                    - vesselD.characteristic(vesselD.cellAl_hat[D_INDEX], D_INDEX);

struct My_Func {
    Artery &vesselP;
    Artery &vesselD;
    double P_WM2, D_W01;
        My_Func(Artery &P,Artery &D,
                double _P_WM2, double _D_W01)
        : 
        vesselP(P), vesselD(D) ,
        P_WM2(_P_WM2), D_W01(_D_W01){}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;
          
            // u1 u2 A1 A2
            F(0) = U(0)+vesselP.characteristic(U(2), P_INDEX+1)
                        -P_WM2;    // parent W2

            F(1) = U(1)-vesselD.characteristic(U(3), D_INDEX)
                        -D_W01;    // daughter W11

            F(2) = U(0)*U(2)-U(1)*U(3);    // flow rate is same

            F(3) = ( vesselP.getPressure(U(2),
                                        vesselP.A0Interface[P_INDEX+1],
                                        vesselP.betaInterface[P_INDEX+1],
                                        vesselP.boundaryOffset(P_INDEX),
                                vesselP.Pdiastole)
                          +0.5*vesselP.rho*std::pow(U(0),2) )
                        /vesselP.rho/gravity/Lr
                  - ( vesselD.getPressure(U(3),
                                  vesselD.A0Interface[D_INDEX],
                                  vesselD.betaInterface[D_INDEX],
                                  vesselD.boundaryOffset(D_INDEX),
                                vesselD.Pdiastole)
                     +0.5*vesselD.rho*std::pow(U(1),2) )
                        /vesselD.rho/gravity/Lr;    // total pressure is same, P_p = P_d
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;

            // u1 u2 A1 A2
            Jac(0,0) = 1.;      // dF(0)/dU(0)
            // dF(0)/dU(2)
            Jac(0,2) = vesselP.characteristicDerivative(U(2), P_INDEX+1);

            Jac(1,1) = 1.;      // dF(1)/dU(1)
            // dF(1)/dU(3)
            Jac(1,3) =-vesselD.characteristicDerivative(U(3), D_INDEX);

            Jac(2,0) =  U(2);                               // dF(2)/dU(0)
            Jac(2,1) = -U(3);                               // dF(2)/dU(1)
            Jac(2,2) =  U(0);                               // dF(2)/dU(2)
            Jac(2,3) = -U(1);                               // dF(2)/dU(3)

            // dF(3)/dU(0)
            Jac(3,0) =   U(0)/gravity/Lr;
            // dF(3)/dU(1)               
            Jac(3,1) = - U(1)/gravity/Lr;
            // dF(3)/dU(2)            
            Jac(3,2) = + ( vesselP.getDPressureDA(U(2), vesselP.A0Interface[P_INDEX+1], vesselP.betaInterface[P_INDEX+1])
                         )/vesselP.rho/gravity/Lr; 
            // dF(3)/dU(3)
            Jac(3,3) = - ( vesselD.getDPressureDA(U(3), vesselD.A0Interface[D_INDEX], vesselD.betaInterface[D_INDEX])
                         )/vesselD.rho/gravity/Lr;            
            return 0;
        }
    };

    My_Func func(vesselP, vesselD, P_WM2, D_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// // update conjunction value
    vesselP.QMStar = U(0)*U(2);
    vesselD.Q0Star = U(1)*U(3);
    vesselP.AMStar = U(2);
    vesselD.A0Star = U(3);

    #ifdef USE_TRANSPORT
    if(vesselP.QMStar>0){
        vesselP.PsiMStar = vesselP.cellPsir_hat[P_INDEX-1];
        vesselD.Psi0Star = vesselP.PsiMStar;
    }else{
        vesselD.Psi0Star = vesselD.cellPsil_hat[1];
        vesselP.PsiMStar = vesselD.Psi0Star;
    }
    #endif

    return;
}

void solveConjunction_Resistance(Artery &vesselP, Artery &vesselD, double dt, int nodeIndex)
{


    bool ok = false;
    size_t j=0;

    SmallVector U(4);

    int P_INDEX = vesselP.M-1;
    int D_INDEX = 0;

    // u1 u2 A1 A2
    U(0) = vesselP.cellQr_hat[P_INDEX]/vesselP.cellAr_hat[P_INDEX];
    U(1) = vesselD.cellQl_hat[D_INDEX]/vesselD.cellAl_hat[D_INDEX];
    U(2) = vesselP.cellAr_hat[P_INDEX];
    U(3) = vesselD.cellAl_hat[D_INDEX];

    double P_WM2 = vesselP.cellQr_hat[P_INDEX]/vesselP.cellAr_hat[P_INDEX]
                    + vesselP.characteristic(vesselP.cellAr_hat[P_INDEX], P_INDEX+1) ;
    double D_W01 = vesselD.cellQl_hat[D_INDEX]/vesselD.cellAl_hat[D_INDEX]
                    - vesselD.characteristic(vesselD.cellAl_hat[D_INDEX], D_INDEX);

struct My_Func {
    Artery &vesselP;
    Artery &vesselD;
    double P_WM2, D_W01;
        My_Func(Artery &P,Artery &D,
                double _P_WM2, double _D_W01)
        : 
        vesselP(P), vesselD(D) ,
        P_WM2(_P_WM2), D_W01(_D_W01){}
        int operator()(const SmallVector &U, SmallVector &F) const {
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;
          
            // u1 u2 A1 A2
            F(0) = U(0)+vesselP.characteristic(U(2), P_INDEX+1)
                        -P_WM2;    // parent W2

            F(1) = U(1)-vesselD.characteristic(U(3), D_INDEX)
                        -D_W01;    // daughter W11

            F(2) = U(0)*U(2)-U(1)*U(3);    // flow rate is same

            F(3) = ( vesselP.getPressure(U(2),
                                        vesselP.A0Interface[P_INDEX+1],
                                        vesselP.betaInterface[P_INDEX+1],
                                        vesselP.boundaryOffset(P_INDEX),
                                vesselP.Pdiastole)
                          +0.5*vesselP.rho*std::pow(U(0),2) 
                          - vesselP.R_distal*U(0)*U(2) 
                        ) /vesselP.rho/gravity/Lr
                  - ( vesselD.getPressure(U(3),
                                  vesselD.A0Interface[D_INDEX],
                                  vesselD.betaInterface[D_INDEX],
                                  vesselD.boundaryOffset(D_INDEX),
                                vesselD.Pdiastole)
                     +0.5*vesselD.rho*std::pow(U(1),2) 
                     + vesselD.R_proximal*U(1)*U(3) 
                    ) /vesselD.rho/gravity/Lr;    // total pressure is same, P_p = P_d
            return 0;
        }

        int df(const SmallVector &U, SmallMatrix &Jac) {
            Jac.setZero();
            int P_INDEX = vesselP.M-1;
            int D_INDEX = 0;

            // u1 u2 A1 A2
            Jac(0,0) = 1.;      // dF(0)/dU(0)
            // dF(0)/dU(2)
            Jac(0,2) = vesselP.characteristicDerivative(U(2), P_INDEX+1);

            Jac(1,1) = 1.;      // dF(1)/dU(1)
            // dF(1)/dU(3)
            Jac(1,3) =-vesselD.characteristicDerivative(U(3), D_INDEX);

            Jac(2,0) =  U(2);                               // dF(2)/dU(0)
            Jac(2,1) = -U(3);                               // dF(2)/dU(1)
            Jac(2,2) =  U(0);                               // dF(2)/dU(2)
            Jac(2,3) = -U(1);                               // dF(2)/dU(3)

            // dF(3)/dU(0)
            Jac(3,0) =   ( vesselP.rho*U(0) - vesselP.R_distal  *U(2) ) /vesselP.rho/gravity/Lr;
            // dF(3)/dU(1)               
            Jac(3,1) = - ( vesselD.rho*U(1) + vesselD.R_proximal*U(3) ) /vesselD.rho/gravity/Lr;
            // dF(3)/dU(2)            
            Jac(3,2) = + ( vesselP.getDPressureDA(U(2), vesselP.A0Interface[P_INDEX+1], vesselP.betaInterface[P_INDEX+1])
                         - vesselP.R_distal  *U(0) )/vesselP.rho/gravity/Lr; 
            // dF(3)/dU(3)
            Jac(3,3) = - ( vesselD.getDPressureDA(U(3), vesselD.A0Interface[D_INDEX], vesselD.betaInterface[D_INDEX])
                         + vesselD.R_proximal*U(1) )/vesselD.rho/gravity/Lr;            
            return 0;
        }
    };

    My_Func func(vesselP, vesselD, P_WM2, D_W01);
    const int status = solve(func,U,maxIter,initial_step_bound);
    requireRoot(nodeIndex,status,U);


// // update conjunction value
    vesselP.QMStar = U(0)*U(2);
    vesselD.Q0Star = U(1)*U(3);
    vesselP.AMStar = U(2);
    vesselD.A0Star = U(3);

    #ifdef USE_TRANSPORT
    if(vesselP.QMStar>0){
        vesselP.PsiMStar = vesselP.cellPsir_hat[P_INDEX-1];
        vesselD.Psi0Star = vesselP.PsiMStar;
    }else{
        vesselD.Psi0Star = vesselD.cellPsil_hat[1];
        vesselP.PsiMStar = vesselD.Psi0Star;
    }
    #endif

    return;
}
// end total pressure

namespace {
void checkFaceState(const Artery& v, int face, double a, double q, int node) {
    if (std::isfinite(a) && a > 0. && std::isfinite(q)) {
        const double c = a*v.characteristicDerivative(a, face);
        if (std::isfinite(c) && std::abs(q/a) < c) return;
    }
    throw std::runtime_error(v.name + ": expected a positive subcritical state at node " +
                             std::to_string(node));
}

double inverseCharacteristic(Artery& v, int face, double value, int node) {
    if (v.isVein())
        return vein::areaFromInvariant(value, v.A0Interface[face], v.betaInterface[face], v.rho);
    if (v.womersley) return v.areaFromProfileInvariant(value, face);
    const double c = .25*value+v.c0Interface[face];
    if (!(c > 0.) || !std::isfinite(c))
        throw std::runtime_error(v.name + ": invalid characteristic at node " + std::to_string(node));
    return v.getAfromC(c, v.A0Interface[face], v.betaInterface[face], v.rho);
}

void inletCommand(Artery& v, eon::cardio1d::Control control, double value, int node) try {
    const auto state = eon::cardio1d::solvePort(eon::cardio1d::End::inlet, control, value,
        v.cellAl_hat[0], v.cellQl_hat[0], v.rho,
        [&](double a) { return v.characteristic(a, 0); },
        [&](double a) { return v.getWaveSpeed(a, v.A0Interface[0], v.betaInterface[0], v.rho); },
        [&](double a) { return v.getPressure(a, v.A0Interface[0], v.betaInterface[0],
                                            v.boundaryOffset(0), v.Pdiastole); },
        [&](double p) { return v.getAfromP(p, v.A0Interface[0], v.betaInterface[0],
                                          v.boundaryOffset(0), v.Pdiastole); },
        v.endVariance(0));
    v.A0Star = state.area;
    v.Q0Star = -state.outflow;
} catch (const std::exception& e) {
    throw std::runtime_error(v.name + " inlet at node " + std::to_string(node) + ": " + e.what());
}
} // namespace

void solveInletQ(Artery& v, double q, double, double, int node) {
    // The port library uses outward flow. The inlet file uses axial flow.
    inletCommand(v, eon::cardio1d::Control::outflow, -q, node);
}

void solveInletP(Artery& v, double p, double, double, int node) {
    inletCommand(v, eon::cardio1d::Control::pressure, p, node);
}

void solveInletU(Artery& v, double u, double, double, int node) {
    checkFaceState(v, 0, v.cellAl_hat[0], v.cellQl_hat[0], node);
    const double w = v.cellQl_hat[0]/v.cellAl_hat[0]-v.characteristic(v.cellAl_hat[0], 0);
    const double a = inverseCharacteristic(v, 0, u-w, node);
    checkFaceState(v, 0, a, a*u, node);
    v.A0Star = a;
    v.Q0Star = a*u;
}

void solveInletA(Artery& v, double a, double, double, int node) {
    checkFaceState(v, 0, v.cellAl_hat[0], v.cellQl_hat[0], node);
    requireArea(node, true, a);
    const double w = v.cellQl_hat[0]/v.cellAl_hat[0]-v.characteristic(v.cellAl_hat[0], 0);
    const double q = a*(w+v.characteristic(a, 0));
    checkFaceState(v, 0, a, q, node);
    v.A0Star = a;
    v.Q0Star = q;
}

namespace {
eon::cardio1d::PortSample outletState(Artery& v, double intercept, double impedance) {
    const int m = v.M;
    return eon::cardio1d::solveImpedancePort(eon::cardio1d::End::outlet, intercept, impedance,
        v.cellAr_hat[m-1], v.cellQr_hat[m-1], v.rho,
        [&](double a) { return v.characteristic(a, m); },
        [&](double a) { return v.getWaveSpeed(a, v.A0Interface[m], v.betaInterface[m], v.rho); },
        [&](double a) { return v.getPressure(a, v.A0Interface[m], v.betaInterface[m],
                                             v.boundaryOffset(m-1), v.Pdiastole); },
        v.endVariance(m));
}

void publishOutlet(Artery& v, const eon::cardio1d::PortSample& state) {
    v.AMStar = state.area;
    v.QMStar = state.outflow;
#ifdef USE_TRANSPORT
    v.PsiMStar = v.cellPsir_hat[v.M-2];
#endif
}
} // namespace

void solveOutletWK3(Artery& v, double dt, int nodeIndex) try {
    using namespace eon::cardio1d;
    const TerminalLoad load{v.R1, v.R2, v.Cc, v.Pout};
    load.validate();
    if (!(dt > 0.) || !std::isfinite(dt) || !(v.Cc > 0.) || !std::isfinite(v.Pc))
        throw std::invalid_argument("invalid WK3 step or capacitor state");
    const bool mean = v.wk3Integration == Artery::WK3Integration::exponentialMean;
    // For held Q the mean pressure is affine in Q. Solve it together with
    // the outgoing characteristic before committing either the face or Pc.
    const auto affine = mean ? trialLoad(load, v.Pc, 0., dt)
                             : LoadTrial{v.Pc, v.Pc, 0., 0., v.R1};
    const auto state = outletState(v, affine.pressure, affine.dPressureDFlow);
    double next;
    if (mean) {
        const auto trial = trialLoad(load, v.Pc, state.outflow, dt);
        const double volume = dt*state.outflow;
        const double scale = std::abs(volume)+std::abs(trial.distalVolume)+std::abs(trial.storageChange);
        if (!std::isfinite(volume) ||
            std::abs(volume-trial.distalVolume-trial.storageChange) > 1.e-20+1.e-12*scale ||
            std::abs(state.pressure-trial.pressure) > 2.e-8+2.e-13*std::max(
                std::abs(state.pressure), std::abs(affine.pressure)))
            throw std::runtime_error("WK3 mean pressure or volume did not close");
        next = trial.nextPc;
    } else {
        // Linearize at fixed incident invariant. dQ/dPc = -1/(R1 - dP/dQ).
        // Forward Euler loses local damping when the relaxation number reaches 2.
        const double relaxation = dt/v.Cc*(1./v.R2 + 1./(v.R1-state.dPressureDOutflow));
        if (!std::isfinite(relaxation) || relaxation >= 2.)
            throw std::runtime_error("unstable explicit WK3 step, reduce dt or set wk3_integration to exponential_mean");
        next = v.Pc + dt/v.Cc*(state.outflow - (v.Pc-v.Pout)/v.R2);
    }
    if (!std::isfinite(next)) throw std::runtime_error("nonfinite WK3 pressure");
    publishOutlet(v, state);
    v.Pc = next;
} catch (const std::exception& e) {
    throw std::runtime_error(v.name + " WK3 outlet at node " + std::to_string(nodeIndex) + ": " + e.what());
}

// W1 = u+I(A), W2 = u-I(A) and Rt = -W2/W1.
void solveOutletReflection(Artery& v, double, int node) {
    const int m = v.M;
    const double a = v.cellAr_hat[m-1], q = v.cellQr_hat[m-1];
    checkFaceState(v, m, a, q, node);
    const double w = q/a + v.characteristic(a, m);
    const double u = .5*w*(1.-v.RT);
    const double area = inverseCharacteristic(v, m, w-u, node);
    checkFaceState(v, m, area, area*u, node);
    v.AMStar = area;
    v.QMStar = area*u;
#ifdef USE_TRANSPORT
    v.PsiMStar = v.cellPsir_hat[m-2];
#endif
}

void solveOutletResistance(Artery& v, double, int nodeIndex) try {
    if (!(v.R_TOT > 0.)) throw std::invalid_argument("expected positive resistance");
    publishOutlet(v, outletState(v, v.Pout, v.R_TOT));
} catch (const std::exception& e) {
    throw std::runtime_error(v.name + " resistance outlet at node " + std::to_string(nodeIndex) + ": " + e.what());
}

void solveOutletSST(Artery& v, const TimeInfo& clock, int nodeIndex) try {
    const int n = clock.tmstps;
    if (!v.tree || n < 1 || !clock.step || !(clock.dt > 0.) ||
        !std::isfinite(clock.dt) || !(clock.Period > 0.) || !std::isfinite(clock.Period) ||
        std::abs(clock.dt*n - clock.Period) > 1.e-12*clock.Period ||
        v.tree->yy.size() != static_cast<std::size_t>(n) ||
        v.tree->pL.size() != static_cast<std::size_t>(n))
        throw std::invalid_argument("inconsistent structured-tree history or fixed period grid");
    const auto& y = v.tree->yy;
    auto& p = v.tree->pL;
    if (clock.step != v.tree->completed+1)
        throw std::runtime_error("nonconsecutive structured-tree time step");
    auto* tail = v.tree->tail.get();
    const int slot = clock.stSlot();
    const int last = tail ? std::min(clock.stHistory(),tail->firstLag-1) : clock.stHistory();
    const int split = std::min(last, slot);

    // Periodic admittance counterpart of Olufsen et al. (2000), Eq. B5.
    // Before t=0 use zero excess pressure. Retain all known lags even
    // on the first cycle. Split the circular sum into contiguous ranges.
    double history = tail ? tail->current() : 0.;
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd reduction(+:history)
#endif
    for (int m = 1; m <= split; ++m)
        history += p[slot-m]*y[m];
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd reduction(+:history)
#endif
    for (int m = slot+1; m <= last; ++m)
        history += p[n-m+slot]*y[m];

    const double pScale = 1.e4/(v.rho*v.g_cgs*v.Lr_cgs);
    const double flowScale = 1.e-6*v.q_cgs*(clock.dt*v.q_cgs/v.Lr3_cgs)*v.tree->admittanceGain;
    const double base = v.Pext[v.M-1] + v.Pdiastole + v.Pout;
    const double z = 1./(flowScale*y[0]*pScale);
    if (!(z > 0.) || !std::isfinite(z) || !std::isfinite(history))
        throw std::runtime_error("invalid instantaneous admittance or pressure history");
    const double intercept = base - z*flowScale*history;
    const auto state = outletState(v, intercept, z);
    const double next = (state.pressure-base)*pScale;
    const double q = flowScale*(y[0]*next + history);
    const double scale = std::max({std::abs(base), std::abs(intercept),
                                   std::abs(state.pressure), std::abs(z*state.outflow)});
    if (!std::isfinite(next) || !std::isfinite(q) ||
        std::abs(q-state.outflow) > (2.e-8+2.e-13*scale)/z + 1.e-19)
        throw std::runtime_error("admittance convolution did not close");
    publishOutlet(v, state);
    p[slot] = next;
    v.tree->completed = clock.step;
    if (tail) tail->commit(p,slot,clock.step);
} catch (const std::exception& e) {
    throw std::runtime_error(v.name + " structured-tree outlet at node " +
                             std::to_string(nodeIndex) + ": " + e.what());
}

