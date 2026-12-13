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


//heart parameters
const double p_la = 12*1333.2;      // pressure of left atrium
const double v_lv0= 10.0;           // zero pressure volume of left ventricle 

const double Kslv = 0.0005;                  // Source resistance coefficient, due to viscoelasty, unit s/mL
const double Aeff_av_max = 5.1;              // cm^2
const double Aeff_va_max = 5.0;              // cm^2
const double l_av = 2.0;                     // cm
const double l_va = 1.0;                     // cm
const double K_vac = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
const double K_vao = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
const double K_avc = 53.3/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
const double K_avo = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
const double EA = 2.75*1333.2;  				// g cm^{-4} s^{-2}
const double EB = 0.10*1333.2;  				// g cm^{-4} s^{-2}


// runge-kutta
const int rk4N = 5;
const double rk4a[rk4N] = { 0.0,
        -567301805773.0/1357537059087.0,
        -2404267990393.0/2016746695238.0,
        -3550918686646.0/2091501179385.0,
        -1275806237668.0/842570457699.0};
const double rk4b[rk4N] = { 1432997174477.0/9575080441755.0,
         5161836677717.0/13612068292357.0,
         1720146321549.0/2090206949498.0,
         3134564353537.0/4481467310338.0,
         2277821191437.0/14882151754819.0};
const double rk4c[rk4N] = { 0.0,
         1432997174477.0/9575080441755.0,
         2526269341429.0/6820363962896.0,
         2006345519317.0/3224310063776.0,
         2802321613138.0/2924317926251.0};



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