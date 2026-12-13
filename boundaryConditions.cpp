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



#include<boundaryConditions.h>


namespace {
// Eigen holds its functor by reference. Only the adapter and scratch buffers
// persist between calls. The current vessel references live for one solve.
template<class Equations>
int solveJunction(Equations& equations, Eigen::VectorXd& u) {
    struct Adapter {
        Equations* current = nullptr;
        int operator()(const Eigen::VectorXd& x, Eigen::VectorXd& f) const {
            return (*current)(x, f);
        }
        int df(const Eigen::VectorXd& x, Eigen::MatrixXd& jac) const {
            return current->df(x, jac);
        }
    };
    thread_local Adapter adapter;
    thread_local Eigen::HybridNonLinearSolver<Adapter> solver(adapter);
    adapter.current = &equations;
    struct Reset {
        Adapter& adapter;
        ~Reset() { adapter.current = nullptr; }
    } reset{adapter};
    solver.parameters.xtol = NREPS;
    solver.parameters.maxfev = maxIter;
    solver.parameters.factor = initial_step_bound;
    return solver.solve(u);
}
} // namespace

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


    thread_local Eigen::VectorXd U(6);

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

struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    double P_WM2, D1_W01, D2_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2,
                double _P_WM2, double _D1_W01, double _D2_W01) :
            Functor<double> (6,6) ,
            vesselP(P), vesselD1(D1), vesselD2(D2) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01)
            {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                        vesselP.Pext[P_INDEX],
                                                        vesselP.Pdiastole)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(4) = totalPressureP
                  -( vesselD1.getPressure( U(4),
                                           vesselD1.A0Interface[D1_INDEX],
                                           vesselD1.betaInterface[D1_INDEX],
                                           vesselD1.Pext[D1_INDEX],
                                           vesselD1.Pdiastole)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(5) = totalPressureP
                  -( vesselD2.getPressure( U(5),
                                           vesselD2.A0Interface[D2_INDEX],
                                           vesselD2.betaInterface[D2_INDEX],
                                           vesselD2.Pext[D2_INDEX],
                                           vesselD2.Pdiastole)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            // std::cout << F << std::endl;
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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

    // eigen API
    My_Func func(vesselP,vesselD1,vesselD2, P_WM2, D1_W01, D2_W01);
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the bifurcation node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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


    thread_local Eigen::VectorXd U(6);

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

struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    double P_WM2, D1_W01, D2_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2,
                double _P_WM2, double _D1_W01, double _D2_W01) :
            Functor<double> (6,6) ,
            vesselP(P), vesselD1(D1), vesselD2(D2) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01)
            {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                        vesselP.Pext[P_INDEX],
                                                    vesselP.Pdiastole)
                                   + 0.5*vesselP.rho*std::pow(U(0),2) 
                                   - vesselP.R_distal*U(0)*U(3);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(4) = totalPressureP
                  -( vesselD1.getPressure( U(4),
                                           vesselD1.A0Interface[D1_INDEX],
                                           vesselD1.betaInterface[D1_INDEX],
                                           vesselD1.Pext[D1_INDEX],
                                        vesselD1.Pdiastole)
                     +vesselD1.R_proximal*U(1)*U(4) 
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(5) = totalPressureP
                  -( vesselD2.getPressure( U(5),
                                           vesselD2.A0Interface[D2_INDEX],
                                           vesselD2.betaInterface[D2_INDEX],
                                           vesselD2.Pext[D2_INDEX],
                                        vesselD2.Pdiastole)
                    +vesselD2.R_proximal*U(2)*U(5) 
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2

            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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

    // eigen API
    My_Func func(vesselP,vesselD1,vesselD2, P_WM2, D1_W01, D2_W01);
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the bifurcation with resistance node: " << nodeIndex 
                  << ", status: " << status <<std::endl;
    }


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

    thread_local Eigen::VectorXd U(8);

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


struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    Artery &vesselD3;
    double P_WM2, D1_W01, D2_W01, D3_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2, Artery &D3,
                double _P_WM2, double _D1_W01, double _D2_W01, double _D3_W01) :
            Functor<double> (8,8) ,
            vesselP(P), vesselD1(D1), vesselD2(D2) , vesselD3(D3) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01), D3_W01(_D3_W01)
            {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                vesselP.Pext[P_INDEX],
                                            vesselP.Pdiastole)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(5) = totalPressureP
                  -( vesselD1.getPressure(U(5),
                                  vesselD1.A0Interface[D1_INDEX],
                                  vesselD1.betaInterface[D1_INDEX],
                                  vesselD1.Pext[D1_INDEX],
                                vesselD1.Pdiastole)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(6) = totalPressureP
                  -( vesselD2.getPressure(U(6),
                                  vesselD2.A0Interface[D2_INDEX],
                                  vesselD2.betaInterface[D2_INDEX],
                                  vesselD2.Pext[D2_INDEX],
                                vesselD2.Pdiastole)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            F(7) = totalPressureP
                  -( vesselD3.getPressure(U(7),
                                  vesselD3.A0Interface[D3_INDEX],
                                  vesselD3.betaInterface[D3_INDEX],
                                  vesselD3.Pext[D3_INDEX],
                                vesselD3.Pdiastole)
                    +0.5*vesselD3.rho*std::pow(U(3),2) ) /vesselD3.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the trifurcation node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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

    thread_local Eigen::VectorXd U(8);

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


struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD1;
    Artery &vesselD2;
    Artery &vesselD3;
    double P_WM2, D1_W01, D2_W01, D3_W01;
        My_Func(Artery &P, Artery &D1, Artery &D2, Artery &D3,
                double _P_WM2, double _D1_W01, double _D2_W01, double _D3_W01) :
            Functor<double> (8,8) ,
            vesselP(P), vesselD1(D1), vesselD2(D2) , vesselD3(D3) ,
            P_WM2(_P_WM2), D1_W01(_D1_W01), D2_W01(_D2_W01), D3_W01(_D3_W01)
            {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                vesselP.Pext[P_INDEX],
                                            vesselP.Pdiastole)
                                                -vesselP.R_distal*U(0)*U(4)
                                   +0.5*vesselP.rho*std::pow(U(0),2);

            totalPressureP = totalPressureP/vesselP.rho/gravity/Lr;
            F(5) = totalPressureP
                  -( vesselD1.getPressure(U(5),
                                  vesselD1.A0Interface[D1_INDEX],
                                  vesselD1.betaInterface[D1_INDEX],
                                  vesselD1.Pext[D1_INDEX],
                                vesselD1.Pdiastole)
                                  +vesselD1.R_proximal*U(1)*U(5)
                    +0.5*vesselD1.rho*std::pow(U(1),2) ) /vesselD1.rho/gravity/Lr;    // total pressure is same, P_p = P_d1
            F(6) = totalPressureP
                  -( vesselD2.getPressure(U(6),
                                  vesselD2.A0Interface[D2_INDEX],
                                  vesselD2.betaInterface[D2_INDEX],
                                  vesselD2.Pext[D2_INDEX],
                                vesselD2.Pdiastole)
                                  +vesselD2.R_proximal*U(2)*U(6)
                    +0.5*vesselD2.rho*std::pow(U(2),2) ) /vesselD2.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            F(7) = totalPressureP
                  -( vesselD3.getPressure(U(7),
                                  vesselD3.A0Interface[D3_INDEX],
                                  vesselD3.betaInterface[D3_INDEX],
                                  vesselD3.Pext[D3_INDEX],
                                vesselD3.Pdiastole)
                                  +vesselD3.R_proximal*U(3)*U(7)
                    +0.5*vesselD3.rho*std::pow(U(3),2) ) /vesselD3.rho/gravity/Lr;    // total pressure is same, P_p = P_d2
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the trifurcation with resistance node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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


    thread_local Eigen::VectorXd U(6);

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

    struct My_Func : Functor<double> {
        Artery &vesselP1;
        Artery &vesselP2;
        Artery &vesselD;
        double P1_WM2, P2_WM2, D_W01;
        My_Func(Artery &P1, Artery &P2, Artery &D,
                double _P1_WM2, double _P2_WM2, double _D_W01)
        : Functor<double> (6,6),
        vesselP1(P1), vesselP2(P2), vesselD(D),
        P1_WM2(_P1_WM2), P2_WM2(_P2_WM2), D_W01(_D_W01)
        {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                        vesselD.Pext[D_INDEX],
                                                    vesselD.Pdiastole)
                                   +0.5*vesselD.rho*std::pow(U(2),2) )/vesselD.rho/gravity/Lr;
            F(4) =-totalPressureD
                  +( vesselP1.getPressure(U(3),
                                vesselP1.A0Interface[P1_INDEX+1],
                                vesselP1.betaInterface[P1_INDEX+1],
                                vesselP1.Pext[P1_INDEX],
                            vesselP1.Pdiastole)
                    +0.5*vesselP1.rho*std::pow(U(0),2) ) /vesselP1.rho/gravity/Lr;    // total pressure is same, P_p1 = P_d
            F(5) =-totalPressureD
                  +( vesselP2.getPressure(U(4),
                                  vesselP2.A0Interface[P2_INDEX+1],
                                  vesselP2.betaInterface[P2_INDEX+1],
                                  vesselP2.Pext[P2_INDEX],
                                vesselP2.Pdiastole)
                    +0.5*vesselP2.rho*std::pow(U(1),2) ) /vesselP2.rho/gravity/Lr;    // total pressure is same, P_p2 = P_d
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the merge node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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


    thread_local Eigen::VectorXd U(6);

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

    struct My_Func : Functor<double> {
        Artery &vesselP1;
        Artery &vesselP2;
        Artery &vesselD;
        double P1_WM2, P2_WM2, D_W01;
        My_Func(Artery &P1, Artery &P2, Artery &D,
                double _P1_WM2, double _P2_WM2, double _D_W01)
        : Functor<double> (6,6),
        vesselP1(P1), vesselP2(P2), vesselD(D),
        P1_WM2(_P1_WM2), P2_WM2(_P2_WM2), D_W01(_D_W01)
        {}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                                        vesselD.Pext[D_INDEX],
                                                    vesselD.Pdiastole)
                                    +vesselD.R_proximal*U(2)*U(5)
                                   +0.5*vesselD.rho*std::pow(U(2),2))/vesselD.rho/gravity/Lr;
            F(4) =-totalPressureD
                  +( vesselP1.getPressure(U(3),
                                vesselP1.A0Interface[P1_INDEX+1],
                                vesselP1.betaInterface[P1_INDEX+1],
                                vesselP1.Pext[P1_INDEX],
                                vesselP1.Pdiastole)
                                -vesselP1.R_distal*U(0)*U(3)
                    +0.5*vesselP1.rho*std::pow(U(0),2) ) /vesselP1.rho/gravity/Lr;    // total pressure is same, P_p1 = P_d
            F(5) =-totalPressureD
                  +( vesselP2.getPressure(U(4),
                                  vesselP2.A0Interface[P2_INDEX+1],
                                  vesselP2.betaInterface[P2_INDEX+1],
                                  vesselP2.Pext[P2_INDEX],
                                vesselP2.Pdiastole)
                                  -vesselP2.R_distal*U(1)*U(4)
                    +0.5*vesselP2.rho*std::pow(U(1),2) ) /vesselP2.rho/gravity/Lr;    // total pressure is same, P_p2 = P_d
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the merge with reisistance node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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

    thread_local Eigen::VectorXd U(4);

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

struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD;
    double P_WM2, D_W01;
        My_Func(Artery &P,Artery &D,
                double _P_WM2, double _D_W01)
        : Functor<double> (4,4),
        vesselP(P), vesselD(D) ,
        P_WM2(_P_WM2), D_W01(_D_W01){}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                        vesselP.Pext[P_INDEX],
                                vesselP.Pdiastole)
                          +0.5*vesselP.rho*std::pow(U(0),2) )
                        /vesselP.rho/gravity/Lr
                  - ( vesselD.getPressure(U(3),
                                  vesselD.A0Interface[D_INDEX],
                                  vesselD.betaInterface[D_INDEX],
                                  vesselD.Pext[D_INDEX],
                                vesselD.Pdiastole)
                     +0.5*vesselD.rho*std::pow(U(1),2) )
                        /vesselD.rho/gravity/Lr;    // total pressure is same, P_p = P_d
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the conjunction node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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

    thread_local Eigen::VectorXd U(4);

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

struct My_Func : Functor<double> {
    Artery &vesselP;
    Artery &vesselD;
    double P_WM2, D_W01;
        My_Func(Artery &P,Artery &D,
                double _P_WM2, double _D_W01)
        : Functor<double> (4,4),
        vesselP(P), vesselD(D) ,
        P_WM2(_P_WM2), D_W01(_D_W01){}
        int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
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
                                        vesselP.Pext[P_INDEX],
                                vesselP.Pdiastole)
                          +0.5*vesselP.rho*std::pow(U(0),2) 
                          - vesselP.R_distal*U(0)*U(2) 
                        ) /vesselP.rho/gravity/Lr
                  - ( vesselD.getPressure(U(3),
                                  vesselD.A0Interface[D_INDEX],
                                  vesselD.betaInterface[D_INDEX],
                                  vesselD.Pext[D_INDEX],
                                vesselD.Pdiastole)
                     +0.5*vesselD.rho*std::pow(U(1),2) 
                     + vesselD.R_proximal*U(1)*U(3) 
                    ) /vesselD.rho/gravity/Lr;    // total pressure is same, P_p = P_d
            return 0;
        }

        int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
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
    const int status = solveJunction(func, U);
    if (status!=1) {
        std::cerr << "Root not found in the conjunction with resistance node: " << nodeIndex
                  << ", status: " << status <<std::endl;
    }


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

// nonlinear solver by myself
void solveInletQ(Artery &vessel, double Qnew, double dt, double currentTime, int nodeIndex)
{
    // u-I(A)
    double W11 = vessel.cellQl_hat[0]/vessel.cellAl_hat[0]
               - vessel.characteristic(vessel.cellAl_hat[0], 0);

    vessel.Q0Star = Qnew;

    int jok=0;bool ok = false;
    double As, f, df, dX;
    double normf, normdX;
    // initial guess A
    As = vessel.cellAl_hat[0];

    while(jok<maxIterWK3 && ok==false){
        f = Qnew/As-vessel.characteristic(As, 0) - W11;
        df = - Qnew/As/As
             - vessel.characteristicDerivative(As, 0);
        normf = std::fabs(f);
        if( normf < NREPSWK3 ) {ok = true; continue;}
        dX = -f/df;
        normdX = std::fabs(dX);
        if( normdX < NREPSWK3 ) {ok = true;continue;}
        As = As+dX;
        jok++;
    }
    if(jok>=maxIterWK3){
        std::cerr << "inlet Q node: " << nodeIndex
                  << " reach max iteration step,"
                  << " norm of residual: " << normf
                  << ", norm of dX: " << normdX << std::endl;
    }
    vessel.A0Star = As;
}
//
// // nonlinear solver by eigen
// void solveInletQ(Artery &vessel, double Qnew, double dt, double currentTime, int nodeIndex)
// {
//     // u-I(A)
//     double W11 = vessel.cellQl_hat[0]/vessel.cellAl_hat[0]
//                - 4*( vessel.getWaveSpeed( vessel.cellAl_hat[0],
//                                           vessel.A0Interface[0],
//                                           vessel.betaInterface[0],
//                                           vessel.rho)
//                    - vessel.c0Interface[0] );
//
//     Eigen::VectorXd U(1);
//     U(0) = vessel.cellAl_hat[0];
//
//     struct My_Func : Functor<double> {
//         Artery &vessel;
//         double W11; double Qnew;
//         My_Func(Artery &_vessel,
//                 double _W11, double _Qnew)
//         : Functor<double> (1,1),
//         vessel(_vessel), W11(_W11), Qnew(_Qnew) {}
//         int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
//
//             F(0) = Qnew/U(0)-4*( vessel.getWaveSpeed( U(0),
//                                                          vessel.A0Interface[0],
//                                                          vessel.betaInterface[0],
//                                                          vessel.rho)
//                                     - vessel.c0Interface[0] ) - W11;
//
//             return 0;
//         }
//
//         int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
//             Jac(0,0) = - Qnew/U(0)/U(0)
//                          - 4*vessel.getDcDA(U(0), vessel.A0Interface[0], vessel.betaInterface[0], vessel.rho);
//             return 0;
//         }
//     };
//
//     My_Func func(vessel, W11, Qnew);
//     Eigen::HybridNonLinearSolver<My_Func> solver(func);
//     solver.parameters.xtol = NREPSWK3;
//     solver.parameters.maxfev = maxIterWK3;
//     solver.parameters.factor = initial_step_bound;
//     int status = solver.solve(U);
//     if (status!=1) {
//         std::cerr << "Root not found in the conjunction node: " << nodeIndex
//                   << ", status: " << status <<std::endl;
//     }
//     vessel.A0Star = U(0);
//     vessel.Q0Star = Qnew;
// }




void solveInletU(Artery &vessel, double Unew, double dt, double currentTime, int nodeIndex)
{


    double W11 = vessel.cellQl_hat[0]/vessel.cellAl_hat[0]
               - vessel.characteristic(vessel.cellAl_hat[0], 0);

    if (vessel.isVein()) {
        vessel.A0Star = vein::areaFromInvariant(Unew-W11, vessel.A0Interface[0],
                                               vessel.betaInterface[0], vessel.rho);
        vessel.Q0Star = Unew*vessel.A0Star;
        return;
    }
    double CStar = 0.25*(Unew-W11)+vessel.c0Interface[0];
    // c to A
    double As = vessel.getAfromC(CStar, vessel.A0Interface[0], vessel.betaInterface[0], vessel.rho);
    // double As = 4*std::pow(CStar,4.)*std::pow(vessel.rho,2.)
    //             / std::pow(vessel.betaInterface[0],2.);

    vessel.A0Star = As;
    vessel.Q0Star = Unew*As;

}

void solveInletA(Artery &vessel, double Anew, double dt, double currentTime, int nodeIndex)
{
    double W11 = vessel.cellQl_hat[0]/vessel.cellAl_hat[0]
               - vessel.characteristic(vessel.cellAl_hat[0], 0);

    double Unew = W11+vessel.characteristic(Anew, 0);
    vessel.A0Star = Anew;
    vessel.Q0Star = Unew*Anew;
}

void solveInletP(Artery &vessel, double Pnew, double dt, double currentTime, int nodeIndex)
{

    double W11 = vessel.cellQl_hat[0] / vessel.cellAl_hat[0]
               - vessel.characteristic(vessel.cellAl_hat[0], 0);
    // get Area from pressure, depend on P-A releation
    double Anew = vessel.getAfromP( Pnew, 
                                    vessel.A0Interface[0], 
                                    vessel.betaInterface[0], 
                                    vessel.Pext[0],
                                    vessel.Pdiastole);

    double Unew = W11+vessel.characteristic(Anew, 0);
    vessel.A0Star = Anew;
    vessel.Q0Star = Unew*Anew;
}


// nonlinear solver by myself
void solveOutletWK3(Artery &vessel, double dt, int nodeIndex){

    bool ok = false;
    int jok=0;
    double As, f, df, dX;
    double normf, normdX = 0.0;
    int M = vessel.M;

    // u+I(A)
    double W2M = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1]
                + vessel.characteristic(vessel.cellAr_hat[M-1], M);
    // initial guess A
    As = vessel.cellAr_hat[M-1];

    // Eq. (12): f is a pressure in Pa. A small area correction alone does
    // not bound the pressure error, especially in a stiff terminal vessel.
    const double tolerancePa = 1.e-6 + 1.e-10 * std::max(1.0, std::abs(vessel.Pc));
    // solve A by newton-iteration
    // Q*R1=P-Pc, Q=u*A, u=W2M-I(A)
    while( jok<maxIterWK3 && ok==false ){
        f = As*vessel.R1*( W2M-vessel.characteristic(As, M) )
            -vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)
            +vessel.Pc;
        // DfDA
       //  df = vessel.R1*(W2M-5*vessel.getWaveSpeed(As, vessel.betaInterface[M], vessel.rho)) - vessel.getDPressureDA( As, vessel.betaInterface[M] );
        df =  vessel.R1*( W2M-vessel.characteristic(As, M) )
            - vessel.R1*As*vessel.characteristicDerivative(As, M)
            - vessel.getDPressureDA( As, vessel.A0Interface[M], vessel.betaInterface[M] );
        normf = std::fabs(f);
        if (normf <= tolerancePa) {
            ok = true;
            break;
        }
        if (!std::isfinite(f) || !std::isfinite(df) || df == 0.0) {
            jok = maxIterWK3;
            break;
        }
        dX = -f / df;
        normdX = std::abs(dX);
        const double next = As + dX;
        if (!std::isfinite(next) || next <= 0.0 || next == As) {
            jok = maxIterWK3;
            break;
        }
        As = next;
        jok++;
    }
    if(jok>=maxIterWK3){
        std::cerr << "outlet wk3 node: " << nodeIndex
                  << " reach max iteration step,"
                  << " norm of residual: " << normf
                  << ", norm of dX: " << normdX << std::endl;
    }
    double QStar = ( vessel.getPressure( As,
                                         vessel.A0Interface[M],
                                         vessel.betaInterface[M],
                                         vessel.Pext[M-1], vessel.Pdiastole)
                   - vessel.Pc ) / vessel.R1;

    vessel.AMStar = As;
    vessel.QMStar = QStar;

    vessel.Pc +=  dt / vessel.Cc * (QStar
                                    - (vessel.Pc - vessel.Pout) / vessel.R2);

    #ifdef USE_TRANSPORT
        vessel.PsiMStar = vessel.cellPsir_hat[M-2];
    #endif
}

// // nonlinear solver by eigen
// void solveOutletWK3(Artery &vessel, double dt, int nodeIndex){
//
//     int M = vessel.M;
//
//     // u+I(A)
//     double W2M = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1]
//                 + 4*( vessel.getWaveSpeed( vessel.cellAr_hat[M-1],
//                                            vessel.A0Interface[M],
//                                            vessel.betaInterface[M],
//                                            vessel.rho)
//                     - vessel.c0Interface[M] );
//     // initial guess A
//
//     Eigen::VectorXd U(1);
//     U(0) = vessel.cellAr_hat[M-1];
//
//     struct My_Func : Functor<double> {
//         Artery &vessel;
//         double W2M; double Qnew;
//         My_Func(Artery &_vessel,
//                 double _W2M)
//         : Functor<double> (1,1),
//         vessel(_vessel), W2M(_W2M){}
//         int operator()(const Eigen::VectorXd &U, Eigen::VectorXd &F) const {
//             int M = vessel.M;
//             F(0) = U(0)*vessel.R1*( W2M-4*( vessel.getWaveSpeed(U(0), vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho)
//                                               -vessel.c0Interface[M] ) )
//                         -vessel.getPressure(U(0),vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext, vessel.Pdiastole)
//                         +vessel.Pc;
//
//             return 0;
//         }
//
//         int df(const Eigen::VectorXd &U, Eigen::MatrixXd &Jac) {
//             int M = vessel.M;
//             Jac(0,0) = vessel.R1*(W2M-4*vessel.getWaveSpeed(U(0), vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho))
//             - vessel.R1*U(0)*4*vessel.getDcDA(U(0), vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho)
//             - vessel.getDPressureDA( U(0), vessel.A0Interface[M], vessel.betaInterface[M] );
//             return 0;
//         }
//     };
//
//     My_Func func(vessel, W2M);
//     Eigen::HybridNonLinearSolver<My_Func> solver(func);
//     solver.parameters.xtol = NREPSWK3;
//     solver.parameters.maxfev = maxIterWK3;
//     solver.parameters.factor = initial_step_bound;
//     int status = solver.solve(U);
//     if (status!=1) {
//         std::cerr << "Root not found in the conjunction node: " << nodeIndex
//                   << ", status: " << status <<std::endl;
//     }
//
//     // solve A by newton-iteration
//     // Q*R1=P-Pc, Q=u*A, u=W2M-I(A)
//     double QStar = ( vessel.getPressure( U(0),
//                                          vessel.A0Interface[M],
//                                          vessel.betaInterface[M],
//                                          vessel.Pext, vessel.Pdiastole)
//                    - vessel.Pc ) / vessel.R1;
//
//     vessel.AMStar = U(0);
//     vessel.QMStar = QStar;
//
//     vessel.Pc +=  dt / vessel.Cc * (QStar
//                                     - (vessel.Pc - vessel.Pout) / vessel.R2);
//
//     #ifdef USE_TRANSPORT
//         vessel.PsiMStar = vessel.cellPsir_hat[M-2];
//     #endif
// }


// W1 = u+I(A), W2 = u-I(A)
// Rt = -W2/W1, u=(W1+W2)/2
// so u* = W1*(1-Rt)/2
void solveOutletReflection(Artery &vessel, double dt, int nodeIndex)
{

    int M = vessel.M;

    double Ur = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1];
    const double W2M = Ur + vessel.characteristic(vessel.cellAr_hat[M-1], M);
    const double UStar = W2M*(1-vessel.RT)/2;
    double AStar;
    if (vessel.isVein()) {
        AStar = vein::areaFromInvariant(W2M-UStar, vessel.A0Interface[M],
                                         vessel.betaInterface[M], vessel.rho);
    } else {
        const double Cr = vessel.getWaveSpeed(vessel.cellAr_hat[M-1], vessel.A0Interface[M],
                                               vessel.betaInterface[M], vessel.rho);
        const double CStar = 0.25*(Ur-UStar)+Cr;
        AStar = vessel.getAfromC(CStar, vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho);
    }
    vessel.AMStar = AStar;
    vessel.QMStar = AStar*UStar;

    #ifdef USE_TRANSPORT
        vessel.PsiMStar = vessel.cellPsir_hat[M-2];
    #endif

}
// void solveOutletReflection(Artery &vessel, double dt, int nodeIndex)
// {
//
//     int M = vessel.M;
//
//     double Ur = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1];
//     double Cr = vessel.getWaveSpeed(vessel.cellAr_hat[M-1], vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho);
//     double UStar = ( 0.5*Ur+2*(Cr-vessel.c0Interface[M]) )*(1-vessel.RT);
//     double CStar = 0.25*(Ur-UStar)+Cr;
//
//     double AStar = vessel.getAfromC(CStar, vessel.A0Interface[M], vessel.betaInterface[M], vessel.rho);
//     // double AStar = 4*std::pow(CStar,4.)*std::pow(vessel.rho,2.)
//     //             / std::pow(vessel.betaInterface[M],2.);
//     vessel.AMStar = AStar;
//     vessel.QMStar = AStar*UStar;
//
// #ifdef USE_TRANSPORT
//     vessel.PsiMStar = vessel.cellPsir_hat[M-2];
// #endif
//
// }

void solveOutletResistance(Artery &vessel, double dt, int nodeIndex)
{
    bool ok = false;
    int jok=0;
    double As, f, df, dX;
    double normf, normdX;
    int M = vessel.M;

    double W2M = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1]
                + vessel.characteristic(vessel.cellAr_hat[M-1], M);
    As = vessel.cellAr_hat[M-1];
    while(jok<maxIterWK3 && ok==false){
        f = ( vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)-vessel.Pout )/vessel.R_TOT/As
            +vessel.characteristic(As, M)
                                -W2M;

        df = vessel.getDPressureDA( As, vessel.A0Interface[M], vessel.betaInterface[M] )/vessel.R_TOT/As
            -( vessel.getPressure(As, vessel.A0Interface[M], vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)-vessel.Pout )/ vessel.R_TOT/As/As
            +vessel.characteristicDerivative(As, M);
        
        normf = std::fabs(f);
        if( normf < NREPSWK3 ) {ok = true; continue;}
        dX = -f/df;
        normdX = std::fabs(dX);
        if( normdX < NREPSWK3 ) {ok = true;continue;}
        As = As+dX;
        jok++;
    }
    if(jok>=maxIterWK3){
        std::cerr << "outlet resistance node: " << nodeIndex
                  << " reach max iteration step,"
                  << " norm of residual: " << normf
                  << ", norm of dX: " << normdX << std::endl;
    }

    vessel.AMStar = As;
    vessel.QMStar = (vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)-vessel.Pout)/vessel.R_TOT;

    #ifdef USE_TRANSPORT
        vessel.PsiMStar = vessel.cellPsir_hat[M-2];
    #endif

}




void solveOutletSST(Artery &vessel, const TimeInfo &timeInfo, int nodeIndex) {

    /*
    *       Period = Tper*q/Lr3,           // The dimension-less period.
       tau    = 0.08*q/Lr3,           // End of pulse, dimension-less.
       k      = Period/tmstps = dt*q/Lr3
     **/
    // double unitConvert = vessel.q_cgs*1e-2/vessel.rho/vessel.g_cgs/vessel.Lr_cgs;
    const auto& yy = vessel.tree->yy;
    auto& pL = vessel.tree->pL;
    const double dt = timeInfo.dt;
    const int tmstps = timeInfo.tmstps;
    double k = dt*vessel.q_cgs/vessel.Lr3_cgs;
    double P_SI = 1e4/vessel.rho/vessel.g_cgs/vessel.Lr_cgs;

    double As, f, df, dX;
    double normf, normdX;
    int M = vessel.M;
    bool ok = false;
    int jok=0;
    const int qLnb_1 = timeInfo.stSlot();
    double pterms = 0.0;


    if (timeInfo.step > static_cast<std::uint64_t>(tmstps))
    {
        const int split = qLnb_1;

        // First contiguous segment.
    #if defined(_OPENMP)
    #pragma omp simd reduction(+:pterms)
    #endif
        for (int m = 1; m <= split; ++m)
        {
            pterms += pL[split - m]
                    * yy[m];
        }

        // Second contiguous segment.
    #if defined(_OPENMP)
    #pragma omp simd reduction(+:pterms)
    #endif
        for (int m = split + 1; m < tmstps; ++m)
        {
            pterms += pL[tmstps - m + split]
                    * yy[m];
        }

        pterms *= k;
    }




    double W2M = vessel.cellQr_hat[M-1]/vessel.cellAr_hat[M-1]
                + vessel.characteristic(vessel.cellAr_hat[M-1], M);


    As = vessel.cellAr_hat[M-1];

    // check -vessel.Pext-vessel.Pdiastole 20250922
    while(jok<maxIterWK3 && ok==false){
        f = ( k*yy[0]*( (vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)
                                -vessel.Pext[M-1]-vessel.Pdiastole
                                -vessel.Pout)*P_SI )
                +pterms )*vessel.q_cgs*1e-6/As
            +vessel.characteristic(As, M) - W2M;

        df =// check !!!!!
            k*yy[0]*vessel.getDPressureDA( As, vessel.A0Interface[M], vessel.betaInterface[M] )*P_SI*vessel.q_cgs*1e-6/As
        -( k*yy[0]*(( vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)
                            -vessel.Pext[M-1]-vessel.Pdiastole
                            -vessel.Pout)*P_SI )
                +pterms )*vessel.q_cgs*1e-6/As/As
            +vessel.characteristicDerivative(As, M);
            
        normf = std::fabs(f);
        if( normf < NREPSWK3 ) {ok = true; continue;}
        dX = -f/df;
        normdX = std::fabs(dX);
        if( normdX < NREPSWK3 ) {ok = true;continue;}
        As = As+dX;
        jok++;
    }
    if(jok>=maxIterWK3){
        std::cerr << "outlet st node: " << nodeIndex
                  << " reach max iteration step,"
                  << " norm of residual: " << normf
                  << ", norm of dX: " << normdX << std::endl;
    }
    // pL is non-dimensional
    pL[qLnb_1] = (vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)
                        -vessel.Pext[M-1]-vessel.Pdiastole
                        -vessel.Pout)*P_SI;
    double QStar = ( k*yy[0]*(vessel.getPressure(As,vessel.A0Interface[M],vessel.betaInterface[M],vessel.Pext[M-1], vessel.Pdiastole)
                                    -vessel.Pext[M-1]-vessel.Pdiastole
                                    -vessel.Pout)*P_SI
                +pterms )*vessel.q_cgs*1e-6;


    vessel.AMStar = As;
    vessel.QMStar = QStar;

    #ifdef USE_TRANSPORT
        vessel.PsiMStar = vessel.cellPsir_hat[M-2];
    #endif

}

