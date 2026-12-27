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
#pragma once

//heart parameters
inline constexpr double p_la = 12*1333.2;      // pressure of left atrium
inline constexpr double v_lv0= 10.0;           // zero pressure volume of left ventricle

inline constexpr double Kslv = 0.0005;                  // Source resistance coefficient, due to viscoelasty, unit s/mL
inline constexpr double Aeff_av_max = 5.1;              // cm^2
inline constexpr double Aeff_va_max = 5.0;              // cm^2
inline constexpr double l_av = 2.0;                     // cm
inline constexpr double l_va = 1.0;                     // cm
inline constexpr double K_vac = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
inline constexpr double K_vao = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
inline constexpr double K_avc = 53.3/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
inline constexpr double K_avo = 26.7/1333.2;            // mmHg^{-1} s^{-1} to g^{-1} cm s
inline constexpr double EA = 2.75*1333.2;  				// g cm^{-4} s^{-2}
inline constexpr double EB = 0.10*1333.2;  				// g cm^{-4} s^{-2}


// runge-kutta
inline constexpr int rk4N = 5;
inline constexpr double rk4a[rk4N] = { 0.0,
        -567301805773.0/1357537059087.0,
        -2404267990393.0/2016746695238.0,
        -3550918686646.0/2091501179385.0,
        -1275806237668.0/842570457699.0};
inline constexpr double rk4b[rk4N] = { 1432997174477.0/9575080441755.0,
         5161836677717.0/13612068292357.0,
         1720146321549.0/2090206949498.0,
         3134564353537.0/4481467310338.0,
         2277821191437.0/14882151754819.0};
inline constexpr double rk4c[rk4N] = { 0.0,
         1432997174477.0/9575080441755.0,
         2526269341429.0/6820363962896.0,
         2006345519317.0/3224310063776.0,
         2802321613138.0/2924317926251.0};
