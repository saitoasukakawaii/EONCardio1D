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
//     Options control some thing.
//     
//--------------------------------------------------------------------


#pragma once

#include <cstdint>

struct PressurizationOptions
{
    double Tpstart;
    double Tpend;
    double pRate;
};

struct Options
{
    bool Pressurization;
    bool useSST;
    bool fixDt;
    bool parameterModel;
    bool tuneWK;
};

struct TimeInfo
{
    double Period;
    double CFL;
    int tmstps;
    double dt;
    std::uint64_t step = 0;  // current step, starting at 1
    // One stored pressure per completed step. Until the first beat is
    // populated, only the already computed lags belong to the history.
    int stHistory() const {
        if (step <= 1 || tmstps <= 1) return 0;
        return step >= static_cast<std::uint64_t>(tmstps)
               ? tmstps - 1 : static_cast<int>(step - 1);
    }
    int stSlot() const {
        return static_cast<int>((step % tmstps + 1) % tmstps);
    }
    double tstart;            // Starting time.
    double FinalTime;       // Final end-time during a simulation.
    int outputNstep;
    int cycles;         // max cycle
    int cycle;          // completed cycles
    int outputCycles;
};

const int MaxABCoef = 5;
const double adamsBashforth[MaxABCoef][MaxABCoef] = {
    {1.0,    0.0, 0.0, 0.0, 0.0},
    {1.5,   -0.5, 0.0, 0.0, 0.0},
    {23./12., -4./3., 5./12., 0.0, 0.0},
    {55./24., -59./24., 37./24., -9./24., 0.0},
    {1901./720., -2774./720., 2616./720., -1274./720., 251./720.}
};
