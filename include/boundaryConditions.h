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
//     header for solving boundary conditions.
//     
//----------------------------------------------------------------------

#pragma once
#include <Artery.h>
#include <solverParameters.h>



void solveBif(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex);
void solveTrif(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex);
void solveMerge(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex);
void solveConjunction(Artery &vesselP, Artery &vesselD, double dt, int nodeIndex);
// void solveTwoToTwo(Artery &vesselP1, Artery &vesselP2, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex); // not implemented
// void solve2to3(Artery &vesselP1, Artery &vesselP2, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex); // not implemented
// void solve3to1(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex); // not implemented
// void solve3to2(Artery &vesselP1, Artery &vesselP2, Artery &vesselP3, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex); // not implemented
void solveBif_Resistance(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex);
void solveTrif_Resistance(Artery &vesselP, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex);
void solveMerge_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex);
void solveConjunction_Resistance(Artery &vesselP, Artery &vesselD, double dt, int nodeIndex);
// void solveTwoToTwo_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex); // not implemented
// void solve2to3_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselD1, Artery &vesselD2, Artery &vesselD3, double dt, int nodeIndex); // not implemented
// void solve3to1_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselD, double dt, int nodeIndex); // not implemented
// void solve3to2_Resistance(Artery &vesselP1, Artery &vesselP2, Artery &vesselP3, Artery &vesselD1, Artery &vesselD2, double dt, int nodeIndex); // not implemented
void solveInletQ(Artery &vessel, double Qnew, double dt, double currentTime, int nodeIndex);
void solveInletP(Artery &vessel, double Pnew, double dt, double currentTime, int nodeIndex);
void solveInletA(Artery &vessel, double Anew, double dt, double currentTime, int nodeIndex);
void solveInletU(Artery &vessel, double Unew, double dt, double currentTime, int nodeIndex);
void solveOutletWK3(Artery &vessel, double dt, int nodeIndex);
void solveOutletSST(Artery &vessel, const TimeInfo &timeInfo, int nodeIndex);
void solveOutletReflection(Artery &vessel, double dt, int nodeIndex);
void solveOutletResistance(Artery &vessel, double dt, int nodeIndex);