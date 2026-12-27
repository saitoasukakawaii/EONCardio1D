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
//     0D heart model.
//     
//----------------------------------------------------------------------

#ifndef _HEARTMODEL_H
#define _HEARTMODEL_H

#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <functional>
#include <unordered_map>
#include <yaml-cpp/yaml.h>
#include "HeartCoefficients.h"

class Heart {

public:
    Heart(const YAML::Node &config, double Period);
    Heart() = default;
    ~Heart();
    double Q0,P0;   // flow rate and pressure at inlet of ascending aorta

    double Tvcp;         // durations of left ventricular contraction
    double Tvrp;
    double Tvcpvrp;
    double tau_au;
    double Tper;    // period of heart beat

    double p_lv_current, p_lv_pre;
    double p_lv_avg;
    int counter;

    std::string dirName;

    enum { numSol = 5};
    double dydt[numSol];
    double kRK4[numSol];
    double yRK4[numSol];
    void solveRungeKutta(double t, double k);
    void dydt_heart(double t);
    void initialOutput();
    double elastance_lv_liang2009(double t);
    double elastance_lv_liang2014(double t);
    double densityCGS() const { return rho; }
    bool usesLiang2014() const { return elastance_lv == &Heart::elastance_lv_liang2014; }

    std::ofstream outfile;


    void printHeart (double newtime)
    {
        outfile << newtime << " "
                << yRK4[0] << " "
                << yRK4[1] << " "
                << yRK4[2] << " "
                << yRK4[3] << " "
                << yRK4[4] << " "
                << p_lv_current << "\n";
    }
private:
    // std::function<double(double)> elastance_lv;
    using ElastanceFunction = double (Heart::*)(double);
    ElastanceFunction elastance_lv;
    double rho;
};










#endif
