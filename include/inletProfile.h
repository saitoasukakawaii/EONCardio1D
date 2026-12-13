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
//     some inlet profile functions.
//     not used now.
//     
//----------------------------------------------------------------------

#pragma once
#include <cmath>
#include <main.h>

inline double chi_use_Morbiducci2012(double t, double Period){

    double time = std::fmod(t,Period);
    const double a0 =97.82;
    const double a1 =135.2;
    const double a10 = -2.809;
    const double a11 = 0.7477;
    const double a12 = 0.4354;
    const double a13 = 0.1348;
    const double a14 = 0.1855;
    const double a15 = -0.05758;
    const double a16 = -0.03257;
    const double a17 = -0.4119;
    const double a18 = -0.04942;
    const double a19 = -0.0207;
    const double a2 =106.4;
    const double a20 = -0.2192;
    const double a21 = -0.07887;
    const double a22 = -0.283;
    const double a23 = 0.1113;
    const double a24 = 0.009637;
    const double a25 = -0.1232;
    const double a26 = -0.1171;
    const double a27 = -0.1216;
    const double a28 = -0.006952;
    const double a29 = -0.005801;
    const double a3 = 11.3;
    const double a30 = 0.0001021;
    const double a31 = -0.1661;
    const double a32 = 0.09009;
    const double a33 = 0.1762;
    const double a34 = 0.2783; 
    const double a35 = 0.1055;
    const double a36 = 0.09545;
    const double a37 = -0.03295;
    const double a38 = -0.3211;
    const double a39 = -0.1957;
    const double a4 = -28.97;
    const double a5 = -12.76;
    const double a6 = -19.89;
    const double a7 = -14.41;
    const double a8 = -4.065;
    const double a9 = -3.918;
    const double b1 =68.69;
    const double b10 =4.877;
    const double b11 =3.157;
    const double b12 = 0.7027;
    const double b13 = 0.5498;
    const double b14 = 0.3003;
    const double b15 = -0.104;
    const double b16 = -0.1121;
    const double b17 = 0.3671;
    const double b18 = 0.04505;
    const double b19 = 0.2087;
    const double b2 = -49.05;
    const double b20 = 0.08425;
    const double b21 = 0.1154;
    const double b22 = -0.0322;
    const double b23 = -0.04298;
    const double b24 = 0.09854;
    const double b25 = -0.06798;
    const double b26 = 0.09485;
    const double b27 = -0.1353;
    const double b28 = -0.08905;
    const double b29 = 0.2987;
    const double b3 = -83.64;
    const double b30 = 0.08238;
    const double b31 = -0.0124;
    const double b32 = 0.2527;
    const double b33 = -0.09997;
    const double b34 = -0.1687;
    const double b35 = -0.2186;
    const double b36 = -0.2488;
    const double b37 = -0.3845;
    const double b38 = -0.09122;
    const double b4 =-29.3;
    const double b5 = -13.07;
    const double b6 = -10.91;
    const double b7 =4.647;
    const double b8 =5.744;
    const double b9 =2.425;
    double    qnew = a0+a1*sin(2*M_PI*1*time/Period)+b1*cos(2*M_PI*1*time/Period)+a2*sin(2*M_PI*2*time/Period) 
                    +b2*cos(2*M_PI*2*time/Period)+a3*sin(2*M_PI*3*time/Period)+b3*cos(2*M_PI*3*time/Period) 
                    +a4*sin(2*M_PI*4*time/Period)+b4*cos(2*M_PI*4*time/Period)+a5*sin(2*M_PI*5*time/Period) 
                    +b5*cos(2*M_PI*5*time/Period)+a6*sin(2*M_PI*6*time/Period)+b6*cos(2*M_PI*6*time/Period) 
                    +a7*sin(2*M_PI*7*time/Period)+b7*cos(2*M_PI*7*time/Period)+a8*sin(2*M_PI*8*time/Period) 
                    +b8*cos(2*M_PI*8*time/Period)+a9*sin(2*M_PI*9*time/Period)+b9*cos(2*M_PI*9*time/Period) 
                    +a10*sin(2*M_PI*10*time/Period)+b10*cos(2*M_PI*10*time/Period)+a11*sin(2*M_PI*11*time/Period) 
                    +b11*cos(2*M_PI*11*time/Period)+a12*sin(2*M_PI*12*time/Period)+b12*cos(2*M_PI*12*time/Period) 
                    +a13*sin(2*M_PI*13*time/Period)+b13*cos(2*M_PI*13*time/Period)+a14*sin(2*M_PI*14*time/Period) 
                    +b14*cos(2*M_PI*14*time/Period)+a15*sin(2*M_PI*15*time/Period)+b15*cos(2*M_PI*15*time/Period) 
                    +a16*sin(2*M_PI*16*time/Period)+b16*cos(2*M_PI*16*time/Period)+a17*sin(2*M_PI*17*time/Period) 
                    +b17*cos(2*M_PI*17*time/Period)+a18*sin(2*M_PI*18*time/Period)+b18*cos(2*M_PI*18*time/Period) 
                    +a19*sin(2*M_PI*19*time/Period)+b19*cos(2*M_PI*19*time/Period)+a20*sin(2*M_PI*20*time/Period) 
                    +b20*cos(2*M_PI*20*time/Period)+a21*sin(2*M_PI*21*time/Period)+b21*cos(2*M_PI*21*time/Period) 
                    +a22*sin(2*M_PI*22*time/Period)+b22*cos(2*M_PI*22*time/Period)+a23*sin(2*M_PI*23*time/Period) 
                    +b23*cos(2*M_PI*23*time/Period)+a24*sin(2*M_PI*24*time/Period)+b24*cos(2*M_PI*24*time/Period) 
                    +a25*sin(2*M_PI*25*time/Period)+b25*cos(2*M_PI*25*time/Period)+a26*sin(2*M_PI*26*time/Period) 
                    +b26*cos(2*M_PI*26*time/Period)+a27*sin(2*M_PI*27*time/Period)+b27*cos(2*M_PI*27*time/Period) 
                    +a28*sin(2*M_PI*28*time/Period)+b28*cos(2*M_PI*28*time/Period)+a29*sin(2*M_PI*29*time/Period) 
                    +b29*cos(2*M_PI*29*time/Period)+a30*sin(2*M_PI*30*time/Period)+b30*cos(2*M_PI*30*time/Period) 
                    +a31*sin(2*M_PI*31*time/Period)+b31*cos(2*M_PI*31*time/Period)+a32*sin(2*M_PI*32*time/Period) 
                    +b32*cos(2*M_PI*32*time/Period)+a33*sin(2*M_PI*33*time/Period)+b33*cos(2*M_PI*33*time/Period) 
                    +a34*sin(2*M_PI*34*time/Period)+b34*cos(2*M_PI*34*time/Period)+a35*sin(2*M_PI*35*time/Period) 
                    +b35*cos(2*M_PI*35*time/Period)+a36*sin(2*M_PI*36*time/Period)+b36*cos(2*M_PI*36*time/Period) 
                    +a37*sin(2*M_PI*37*time/Period)+b37*cos(2*M_PI*37*time/Period)+a38*sin(2*M_PI*38*time/Period) 
                    +b38*cos(2*M_PI*38*time/Period)+a39*sin(2*M_PI*39*time/Period);

    return qnew*1e-6;    // unit of qnew is mL/s, multiply by 1e-6 to m^3/s, return value of unit is m^3/s
}

inline double FlowRateJcjSinglePeak(double x, double Period)
{
        const double q0=0.0;
		const double qmax=500;
		const double a=2.0/3.0;
        double fi, qnew;
        double t;
        t = std::fmod(x, Period);

        if(t<=a){
            fi=3*M_PI*t-1.4142;
            qnew=q0+qmax*(0.251+0.290*(cos(fi)+0.97*cos(2*fi)+0.47*cos(3*fi)+0.14*cos(4*fi)));
        }else{
            fi=3*M_PI*a-1.4142;
            qnew=q0+qmax*(0.251+0.290*(cos(fi)+0.97*cos(2*fi)+0.47*cos(3*fi)+0.14*cos(4*fi)));
        }

        if(t>0.3)
        {
            qnew = -0.0995668201965449;
        }
    return qnew*1e-6;    // unit of qnew is mL/s, multiply by 1e-6 to m^3/s, return value of unit is m^3/s

}

inline double FlowRateJcj(double x, double Period)
{
        const double q0=0.0;
		const double qmax=500;
		const double a=2.0/3.0;
        double fi, qnew;
        double t;
        t = std::fmod(x, Period);

        if(t<=a){
            fi=3*M_PI*t-1.4142;
            qnew=q0+qmax*(0.251+0.290*(cos(fi)+0.97*cos(2*fi)+0.47*cos(3*fi)+0.14*cos(4*fi)));
        }else{
            fi=3*M_PI*a-1.4142;
            qnew=q0+qmax*(0.251+0.290*(cos(fi)+0.97*cos(2*fi)+0.47*cos(3*fi)+0.14*cos(4*fi)));
        }

    return qnew*1e-6;    // unit of qnew is mL/s, multiply by 1e-6 to m^3/s, return value of unit is m^3/s

}



inline double FlowRateBlanco2015Adan56(double t, double Period)
{

        double qnew;
        double x;
        x = std::fmod(t, Period);

const double a0 =       112.6;
const double a1 =       179.2;
const double a10 =      -7.706;
const double a11 =     -0.7911;
const double a12 =       1.117;
const double a13 =      -5.794;
const double a14 =       2.605;
const double a15 =      -3.894;
const double a16 =       1.899;
const double a17 =      -1.581;
const double a18 =      -1.023;
const double a19 =       1.735;
const double a2 =         121;
const double a20 =      -2.061;
const double a21 =       3.262;
const double a22 =     -0.9017;
const double a23 =       1.514;
const double a24 =      0.8869;
const double a25 =      -1.088;
const double a26 =       1.226;
const double a27 =      -1.396;
const double a28 =       0.698;
const double a29 =     -0.9621;
const double a3 =       7.185;
const double a30 =     -0.6069;
const double a31 =    -0.05637;
const double a32 =      0.0598;
const double a33 =      0.9098;
const double a34 =     -0.1686;
const double a35 =      0.3222;
const double a36 =     -0.2575;
const double a37 =     0.04724;
const double a38 =      0.6209;
const double a39 =    -0.00763;
const double a4 =       10.28;
const double a40 =      0.2423;
const double a41 =      0.2312;
const double a42 =      0.6808;
const double a43 =      0.7657;
const double a5 =       -23.7;
const double a6 =      -17.69;
const double a7 =      -5.581;
const double a8 =      -18.53;
const double a9 =      0.8519;
const double b1 =       97.62;
const double b10 =      -2.619;
const double b11 =        7.92;
const double b12 =      -4.214;
const double b13 =       3.378;
const double b14 =       0.939;
const double b15 =     0.07527;
const double b16 =       3.337;
const double b17 =      -2.057;
const double b18 =       4.198;
const double b19 =      -1.017;
const double b2 =      -78.52;
const double b20 =       2.171;
const double b21 =       1.123;
const double b22 =      -1.008;
const double b23 =       2.085;
const double b24 =       -2.37;
const double b25 =      0.7737;
const double b26 =     -0.7906;
const double b27 =     -0.3706;
const double b28 =      0.5165;
const double b29 =     -0.5114;
const double b3 =      -64.07;
const double b30 =       1.359;
const double b31 =    0.006992;
const double b32 =      0.6968;
const double b33 =      0.1514;
const double b34 =      0.2295;
const double b35 =      0.3843;
const double b36 =     -0.6113;
const double b37 =      0.2253;
const double b38 =     0.06079;
const double b39 =      0.5331;
const double b4 =      -37.68;
const double b40 =      0.4759;
const double b41 =    -0.06841;
const double b42 =     0.07133;
const double b43 =     -0.3361;
const double b5 =      -38.99;
const double b6 =        1.68;
const double b7 =      -12.11;
const double b8 =       2.525;
const double b9 =       4.873;

if (x<0.0195){
    qnew = 1.e-10;
}else if(x>0.59)
{
    qnew = 1.e-10;
}else {
qnew = a0+a1*sin(2*M_PI*1*x/Period)+b1*cos(2*M_PI*1*x/Period)+a2*sin(2*M_PI*2*x/Period)+b2*cos(2*M_PI*2*x/Period) 
                    +a3*sin(2*M_PI*3*x/Period)+b3*cos(2*M_PI*3*x/Period)+a4*sin(2*M_PI*4*x/Period) 
                    +b4*cos(2*M_PI*4*x/Period)+a5*sin(2*M_PI*5*x/Period)+b5*cos(2*M_PI*5*x/Period) 
                    +a6*sin(2*M_PI*6*x/Period)+b6*cos(2*M_PI*6*x/Period)+a7*sin(2*M_PI*7*x/Period) 
                    +b7*cos(2*M_PI*7*x/Period)+a8*sin(2*M_PI*8*x/Period)+b8*cos(2*M_PI*8*x/Period) 
                    +a9*sin(2*M_PI*9*x/Period)+b9*cos(2*M_PI*9*x/Period)+a10*sin(2*M_PI*10*x/Period) 
                    +b10*cos(2*M_PI*10*x/Period)+a11*sin(2*M_PI*11*x/Period)+b11*cos(2*M_PI*11*x/Period)  
                    +a12*sin(2*M_PI*12*x/Period)+b12*cos(2*M_PI*12*x/Period)+a13*sin(2*M_PI*13*x/Period) 
                    +b13*cos(2*M_PI*13*x/Period)+a14*sin(2*M_PI*14*x/Period)+b14*cos(2*M_PI*14*x/Period) 
                    +a15*sin(2*M_PI*15*x/Period)+b15*cos(2*M_PI*15*x/Period)+a16*sin(2*M_PI*16*x/Period) 
                    +b16*cos(2*M_PI*16*x/Period)+a17*sin(2*M_PI*17*x/Period)+b17*cos(2*M_PI*17*x/Period) 
                    +a18*sin(2*M_PI*18*x/Period)+b18*cos(2*M_PI*18*x/Period)+a19*sin(2*M_PI*19*x/Period)  
                    +b19*cos(2*M_PI*19*x/Period)+a20*sin(2*M_PI*20*x/Period)+b20*cos(2*M_PI*20*x/Period) 
                    +a21*sin(2*M_PI*21*x/Period)+b21*cos(2*M_PI*21*x/Period)+a22*sin(2*M_PI*22*x/Period) 
                    +b22*cos(2*M_PI*22*x/Period)+a23*sin(2*M_PI*23*x/Period)+b23*cos(2*M_PI*23*x/Period)  
                    +a24*sin(2*M_PI*24*x/Period)+b24*cos(2*M_PI*24*x/Period)+a25*sin(2*M_PI*25*x/Period) 
                    +b25*cos(2*M_PI*25*x/Period)+a26*sin(2*M_PI*26*x/Period)+b26*cos(2*M_PI*26*x/Period) 
                    +a27*sin(2*M_PI*27*x/Period)+b27*cos(2*M_PI*27*x/Period)+a28*sin(2*M_PI*28*x/Period) 
                    +b28*cos(2*M_PI*28*x/Period)+a29*sin(2*M_PI*29*x/Period)+b29*cos(2*M_PI*29*x/Period) 
                    +a30*sin(2*M_PI*30*x/Period)+b30*cos(2*M_PI*30*x/Period)+a31*sin(2*M_PI*31*x/Period) 
                    +b31*cos(2*M_PI*31*x/Period)+a32*sin(2*M_PI*32*x/Period)+b32*cos(2*M_PI*32*x/Period) 
                    +a33*sin(2*M_PI*33*x/Period)+b33*cos(2*M_PI*33*x/Period)+a34*sin(2*M_PI*34*x/Period) 
                    +b34*cos(2*M_PI*34*x/Period)+a35*sin(2*M_PI*35*x/Period)+b35*cos(2*M_PI*35*x/Period) 
                    +a36*sin(2*M_PI*36*x/Period)+b36*cos(2*M_PI*36*x/Period)+a37*sin(2*M_PI*37*x/Period) 
                    +b37*cos(2*M_PI*37*x/Period)+a38*sin(2*M_PI*38*x/Period)+b38*cos(2*M_PI*38*x/Period) 
                    +a39*sin(2*M_PI*39*x/Period)+b39*cos(2*M_PI*39*x/Period)+a40*sin(2*M_PI*40*x/Period) 
                    +b40*cos(2*M_PI*40*x/Period)+a41*sin(2*M_PI*41*x/Period)+b41*cos(2*M_PI*41*x/Period) 
                    +a42*sin(2*M_PI*42*x/Period)+b42*cos(2*M_PI*42*x/Period)+a43*sin(2*M_PI*43*x/Period) 
                    +b43*cos(2*M_PI*43*x/Period);
    
}

return qnew*1e-6;    // unit of qnew is mL/s, multiply by 1e-6 to m^3/s, return value of unit is m^3/s

}







// this profile period is 1.1s
inline double FlowRateBoileau2015CCA(double t, double Period){
    double qnew;
    double x;
    x = std::fmod(t, Period);

    const double a0 = 6.5000e-06;
    const double a1 = 3.2931e-06;
    const double a10 =   3.7672e-08;
    const double a11  =  1.2579e-08;
    const double a12  =  -1.9090e-09;
    const double a13  =  -2.5003e-09;
    const double a14  =  4.2491e-09;
    const double a15  =  8.4610e-09;
    const double a16  =  7.0235e-09;
    const double a17  =  3.0110e-09;
    const double a18  =  -5.1566e-10;
    const double a19  =  -2.5762e-09;
    const double a2   =  7.3356e-07;
    const double a20  =  -2.2903e-09;
    const double a21  =  9.9896e-10;
    const double a22  =  5.1155e-09;
    const double a23  =  5.5673e-09;
    const double a24 =   7.0431e-10;
    const double a25  =  -5.0865e-09;
    const double a26  =  -5.5696e-09;
    const double a27  =  1.7937e-20;
    const double a28  =  -7.7424e-21;
    const double a29  =  6.2800e-21;
    const double a3   =  -8.5346e-07;
    const double a30  =  3.9837e-21;
    const double a31  =  -1.1223e-20 ;
    const double a32  =  -2.1771e-21 ;
    const double  a33 =   8.0418e-21;
    const double a34  =  -7.2924e-21 ;
    const double a35  =  -1.2150e-20 ;
    const double a36  =  1.3897e-21 ;
    const double a37  =  4.6388e-21;
    const double a38  =  3.4808e-21;
    const double a39  =  4.1161e-21 ;
    const double a4   =  -6.4699e-07;
    const double a40  =  6.7233e-21 ;
    const double a41  =  -3.9969e-21;
    const double a42  =  -2.1131e-20;
    const double a43   = -3.2690e-21;
    const double a44  =  -1.5170e-21;
    const double a45  =  6.1476e-21;
    const double a5  =   -3.2661e-07;
    const double a6   =  -1.8677e-07;
    const double a7   =  7.6963e-08;
    const double a8   =  6.8572e-08;
    const double a9   =  1.8692e-07;
    const double b1   =  -7.8963e-08;
    const double b10  =  8.5278e-09;
    const double b11  =  -1.2739e-09;
    const double b12  =  3.7919e-09;
    const double b13  =  1.2534e-08;
    const double b14  =  1.4182e-08;
    const double b15  =  8.8572e-09;
    const double b16  =  3.0324e-09;
    const double b17  =  5.9471e-10;
    const double b18   = 1.1135e-09;
    const double b19  =  3.3904e-09;
    const double b2   =  -1.7810e-06;
    const double b20 =   6.5920e-09;
    const double b21  =  8.5067e-09;
    const double b22   = 6.3935e-09;
    const double b23  =  9.9141e-10;
    const double b24   = -2.5400e-09;
    const double b25  =  5.6239e-11;
    const double b26  =  6.5303e-09;
    const double b27  =  -7.6266e-22;
    const double b28  =  8.8078e-21 ;
    const double b29  =  1.8132e-21;
    const double b3   =  -1.1373e-06 ;
    const double b30  =  -7.6961e-21 ;
    const double b31 =   -1.1107e-20;
    const double b32  =  8.0468e-21 ;
    const double b33  =  7.5174e-21 ;
    const double  b34 =   -3.5536e-21 ;
    const double b35 =   8.6159e-21  ;
    const double b36  =  -5.4495e-21  ;
    const double b37  =  6.1641e-21 ;
    const double b38 =   4.1425e-21 ;
    const double b39  =  -7.1998e-21 ;
    const double b4  =   1.5914e-07 ;
    const double b40  =  3.3947e-21;
    const double b41  =  -1.2520e-20 ;
    const double b42  =  -1.0290e-21 ;
    const double b43 =   0       ;
    const double b44  =  -7.6829e-21 ;
    const double b45   = 4.2683e-21 ;
    const double b5   =  9.2049e-08 ;
    const double b6   =  3.2994e-07 ;
    const double b7   =  2.1032e-07  ;
    const double b8   =  1.3420e-07;
    const double b9  =   1.2633e-08;

    


    qnew = a0+a1*sin(2*M_PI*1*x/Period)+b1*cos(2*M_PI*1*x/Period)+a2*sin(2*M_PI*2*x/Period)+b2*cos(2*M_PI*2*x/Period)
             +a3*sin(2*M_PI*3*x/Period)+b3*cos(2*M_PI*3*x/Period)+a4*sin(2*M_PI*4*x/Period)+b4*cos(2*M_PI*4*x/Period)
    +a5*sin(2*M_PI*5*x/Period)+b5*cos(2*M_PI*5*x/Period)+a6*sin(2*M_PI*6*x/Period)+b6*cos(2*M_PI*6*x/Period)
    +a7*sin(2*M_PI*7*x/Period)+b7*cos(2*M_PI*7*x/Period)+a8*sin(2*M_PI*8*x/Period)+b8*cos(2*M_PI*8*x/Period)
    +a9*sin(2*M_PI*9*x/Period)+b9*cos(2*M_PI*9*x/Period)+a10*sin(2*M_PI*10*x/Period)+b10*cos(2*M_PI*10*x/Period)
    +a11*sin(2*M_PI*11*x/Period)+b11*cos(2*M_PI*11*x/Period)+a12*sin(2*M_PI*12*x/Period)+b12*cos(2*M_PI*12*x/Period)
    +a13*sin(2*M_PI*13*x/Period)+b13*cos(2*M_PI*13*x/Period)+a14*sin(2*M_PI*14*x/Period)+b14*cos(2*M_PI*14*x/Period)
    +a15*sin(2*M_PI*15*x/Period)+b15*cos(2*M_PI*15*x/Period)+a16*sin(2*M_PI*16*x/Period)+b16*cos(2*M_PI*16*x/Period)
    +a17*sin(2*M_PI*17*x/Period)+b17*cos(2*M_PI*17*x/Period)+a18*sin(2*M_PI*18*x/Period)+b18*cos(2*M_PI*18*x/Period)
    +a19*sin(2*M_PI*19*x/Period)+b19*cos(2*M_PI*19*x/Period)+a20*sin(2*M_PI*20*x/Period)+b20*cos(2*M_PI*20*x/Period)
    +a21*sin(2*M_PI*21*x/Period)+b21*cos(2*M_PI*21*x/Period)+a22*sin(2*M_PI*22*x/Period)+b22*cos(2*M_PI*22*x/Period)
    +a23*sin(2*M_PI*23*x/Period)+b23*cos(2*M_PI*23*x/Period)+a24*sin(2*M_PI*24*x/Period)+b24*cos(2*M_PI*24*x/Period)
    +a25*sin(2*M_PI*25*x/Period)+b25*cos(2*M_PI*25*x/Period)+a26*sin(2*M_PI*26*x/Period)+b26*cos(2*M_PI*26*x/Period)
    +a27*sin(2*M_PI*27*x/Period)+b27*cos(2*M_PI*27*x/Period)+a28*sin(2*M_PI*28*x/Period)+b28*cos(2*M_PI*28*x/Period)
    +a29*sin(2*M_PI*29*x/Period)+b29*cos(2*M_PI*29*x/Period)+a30*sin(2*M_PI*30*x/Period)+b30*cos(2*M_PI*30*x/Period)
    +a31*sin(2*M_PI*31*x/Period)+b31*cos(2*M_PI*31*x/Period)+a32*sin(2*M_PI*32*x/Period)+b32*cos(2*M_PI*32*x/Period)
    +a33*sin(2*M_PI*33*x/Period)+b33*cos(2*M_PI*33*x/Period)+a34*sin(2*M_PI*34*x/Period)+b34*cos(2*M_PI*34*x/Period)
    +a35*sin(2*M_PI*35*x/Period)+b35*cos(2*M_PI*35*x/Period)+a36*sin(2*M_PI*36*x/Period)+b36*cos(2*M_PI*36*x/Period)
    +a37*sin(2*M_PI*37*x/Period)+b37*cos(2*M_PI*37*x/Period)+a38*sin(2*M_PI*38*x/Period)+b38*cos(2*M_PI*38*x/Period)
    +a39*sin(2*M_PI*39*x/Period)+b39*cos(2*M_PI*39*x/Period)+a40*sin(2*M_PI*40*x/Period)+b40*cos(2*M_PI*40*x/Period)
    +a41*sin(2*M_PI*41*x/Period)+b41*cos(2*M_PI*41*x/Period)+a42*sin(2*M_PI*42*x/Period)+b42*cos(2*M_PI*42*x/Period)
    +a43*sin(2*M_PI*43*x/Period)+b43*cos(2*M_PI*43*x/Period)+a44*sin(2*M_PI*44*x/Period)+b44*cos(2*M_PI*44*x/Period)
    +a45*sin(2*M_PI*45*x/Period)+b45*cos(2*M_PI*45*x/Period);

return qnew; // unit is m^3/s do not need unit change

}




inline double FlowRateBoileau2015ibif(double t, double Period){
    double qnew;
    double x;
    x = std::fmod(t, Period);

const double a0 = 7.9853e-06;
const double a1 =  2.5467e-05;
const double a10  = -7.2565e-08;
const double a11 = -1.1679e-07;
const double a12 = 4.2854e-07;
const double a13 = 7.3485e-08;
const double a14 = -4.0568e-08;
const double a15 = -3.9862e-08;
const double a16 = -1.2655e-08;
const double a17 =  -4.2582e-08;
const double a18 =  1.7198e-07;
const double a19 = 3.7202e-08;
const double a2  = 9.8555e-06;
const double a20 =  1.5105e-08;
const double a21 = -8.3691e-09;
const double a22 =  -3.4133e-08;
const double a23 = 1.0588e-22;
const double a24 = -2.1441e-20;
const double a25 = 4.7646e-21;
const double a26 = 2.6682e-20;
const double a27 = 2.4273e-20;
const double a28 = -9.0063e-21;
const double a29 = -1.0588e-20;
const double a3 =  -1.7483e-05;
const double a30 =  1.9555e-21;
const double a31 =  1.5214e-20;
const double a32 = 4.7116e-21;
const double a33 = 2.0144e-20;
const double a34 = -2.7039e-20;
const double a35 = -9.6151e-21;
const double a36 = 2.2764e-21;
const double a37 = 8.7714e-21;
const double a38 = -3.1499e-21;
const double a39 = -1.1871e-20;
const double a4  = -3.1989e-06;
const double a40 =  9.6482e-21;
const double a41 = 6.4379e-21;
const double a42 = -3.9506e-21;
const double a43 = 1.3480e-20;
const double a44 =  2.8493e-20;
const double a45 = -9.7409e-21;
const double a46 =  -2.5358e-20;
const double a5 =  -1.9223e-07;
const double a6 =  7.3697e-07;
const double a7 =  1.2067e-06;
const double a8  = -3.7293e-07;
const double a9  = -3.1756e-07;
const double b1  = 7.7381e-06;
const double b10 = 4.4598e-07;
const double b11 = 5.5365e-07;
const double b12 = 2.4819e-07;
const double b13 = -1.0783e-07;
const double b14 = 6.4158e-09;
const double b15 = 2.3851e-07;
const double b16 =  6.4996e-08;
const double b17 = 1.4915e-07;
const double b18 = 1.3958e-07;
const double b19 = -5.6468e-08;
const double b2  = -2.1461e-05;
const double b20 = 1.0869e-07;
const double b21 = 2.4150e-08;
const double b22 = -8.0928e-09;
const double b23 = -3.6833e-20;
const double b24 = 1.5663e-20;
const double b25 = 2.2966e-20;
const double b26 = -1.5965e-21;
const double b27 = -2.7132e-20;
const double b28 = -3.4146e-21;
const double b29 = -8.8674e-21;
const double b3 =  -7.4813e-06;
const double b30 = 1.2917e-20;
const double b31 = 4.2352e-21;
const double b32 = 6.4123e-21;
const double b33 = -1.6815e-20;
const double b34 = -1.8635e-20;
const double b35 = 2.0196e-20;
const double b36 = 1.1423e-21;
const double b37 = 5.2708e-21;
const double b38 = -1.3873e-20;
const double b39 = -4.5396e-21;
const double b4 =  7.9720e-06;
const double b40 =  8.7350e-21;
const double b41 =  -8.0998e-21;
const double b42 = 3.5436e-21;
const double b43 = 1.3341e-20;
const double b44 = -1.4540e-20;
const double b45 =  -1.8317e-20;
const double b46 =  -8.0600e-21;
const double b5 =  2.4284e-06;
const double b6 =  1.2956e-06;
const double b7 =  -6.2312e-07;
const double b8  = -5.0815e-07;
const double b9 =  3.2354e-07;


qnew = a0+a1*sin(2*M_PI*1*x/Period)+b1*cos(2*M_PI*1*x/Period)+a2*sin(2*M_PI*2*x/Period)+b2*cos(2*M_PI*2*x/Period)
    +a3*sin(2*M_PI*3*x/Period)+b3*cos(2*M_PI*3*x/Period)+a4*sin(2*M_PI*4*x/Period)+b4*cos(2*M_PI*4*x/Period)
    +a5*sin(2*M_PI*5*x/Period)+b5*cos(2*M_PI*5*x/Period)+a6*sin(2*M_PI*6*x/Period)+b6*cos(2*M_PI*6*x/Period)
    +a7*sin(2*M_PI*7*x/Period)+b7*cos(2*M_PI*7*x/Period)+a8*sin(2*M_PI*8*x/Period)+b8*cos(2*M_PI*8*x/Period)
    +a9*sin(2*M_PI*9*x/Period)+b9*cos(2*M_PI*9*x/Period)+a10*sin(2*M_PI*10*x/Period)+b10*cos(2*M_PI*10*x/Period)
    +a11*sin(2*M_PI*11*x/Period)+b11*cos(2*M_PI*11*x/Period)+a12*sin(2*M_PI*12*x/Period)+b12*cos(2*M_PI*12*x/Period)
    +a13*sin(2*M_PI*13*x/Period)+b13*cos(2*M_PI*13*x/Period)+a14*sin(2*M_PI*14*x/Period)+b14*cos(2*M_PI*14*x/Period)
    +a15*sin(2*M_PI*15*x/Period)+b15*cos(2*M_PI*15*x/Period)+a16*sin(2*M_PI*16*x/Period)+b16*cos(2*M_PI*16*x/Period)
    +a17*sin(2*M_PI*17*x/Period)+b17*cos(2*M_PI*17*x/Period)+a18*sin(2*M_PI*18*x/Period)+b18*cos(2*M_PI*18*x/Period)
    +a19*sin(2*M_PI*19*x/Period)+b19*cos(2*M_PI*19*x/Period)+a20*sin(2*M_PI*20*x/Period)+b20*cos(2*M_PI*20*x/Period)
    +a21*sin(2*M_PI*21*x/Period)+b21*cos(2*M_PI*21*x/Period)+a22*sin(2*M_PI*22*x/Period)+b22*cos(2*M_PI*22*x/Period)
    +a23*sin(2*M_PI*23*x/Period)+b23*cos(2*M_PI*23*x/Period)+a24*sin(2*M_PI*24*x/Period)+b24*cos(2*M_PI*24*x/Period)
    +a25*sin(2*M_PI*25*x/Period)+b25*cos(2*M_PI*25*x/Period)+a26*sin(2*M_PI*26*x/Period)+b26*cos(2*M_PI*26*x/Period)
    +a27*sin(2*M_PI*27*x/Period)+b27*cos(2*M_PI*27*x/Period)+a28*sin(2*M_PI*28*x/Period)+b28*cos(2*M_PI*28*x/Period)
    +a29*sin(2*M_PI*29*x/Period)+b29*cos(2*M_PI*29*x/Period)+a30*sin(2*M_PI*30*x/Period)+b30*cos(2*M_PI*30*x/Period)
    +a31*sin(2*M_PI*31*x/Period)+b31*cos(2*M_PI*31*x/Period)+a32*sin(2*M_PI*32*x/Period)+b32*cos(2*M_PI*32*x/Period)
    +a33*sin(2*M_PI*33*x/Period)+b33*cos(2*M_PI*33*x/Period)+a34*sin(2*M_PI*34*x/Period)+b34*cos(2*M_PI*34*x/Period)
    +a35*sin(2*M_PI*35*x/Period)+b35*cos(2*M_PI*35*x/Period)+a36*sin(2*M_PI*36*x/Period)+b36*cos(2*M_PI*36*x/Period)
    +a37*sin(2*M_PI*37*x/Period)+b37*cos(2*M_PI*37*x/Period)+a38*sin(2*M_PI*38*x/Period)+b38*cos(2*M_PI*38*x/Period)
    +a39*sin(2*M_PI*39*x/Period)+b39*cos(2*M_PI*39*x/Period)+a40*sin(2*M_PI*40*x/Period)+b40*cos(2*M_PI*40*x/Period)
    +a41*sin(2*M_PI*41*x/Period)+b41*cos(2*M_PI*41*x/Period)+a42*sin(2*M_PI*42*x/Period)+b42*cos(2*M_PI*42*x/Period)
    +a43*sin(2*M_PI*43*x/Period)+b43*cos(2*M_PI*43*x/Period)+a44*sin(2*M_PI*44*x/Period)+b44*cos(2*M_PI*44*x/Period)
    +a45*sin(2*M_PI*45*x/Period)+b45*cos(2*M_PI*45*x/Period)+a46*sin(2*M_PI*46*x/Period)+b46*cos(2*M_PI*46*x/Period);

return qnew;        // unit is m^3/s do not need unit change

}



inline double FlowRatealastruey2007(double t, double Period){
    double time = std::fmod(t,Period);
    double qnew;
const double	a0     	=	9.5705E-05	;
const double	a1     	=	1.4152E-04	;
const double	a10    	=	4.0994E-08	;
const double	a11    	=	-1.5912E-06	;
const double	a12    	=	1.7959E-06	;
const double	a13    	=	8.9244E-07	;
const double	a14    	=	-1.2472E-06	;
const double	a15    	=	5.1274E-07	;
const double	a16    	=	1.0483E-06	;
const double	a17    	=	-7.0718E-07	;
const double	a18    	=	-8.5539E-08	;
const double	a19    	=	1.0128E-06	;
const double	a2     	=	1.2542E-04	;
const double	a20    	=	-2.3202E-07	;
const double	a21    	=	-5.1583E-07	;
const double	a22    	=	7.1752E-07	;
const double	a23    	=	2.2334E-07	;
const double	a24    	=	-6.5372E-07	;
const double	a25    	=	2.5763E-07	;
const double	a26    	=	5.5922E-07	;
const double	a27    	=	-3.9385E-07	;
const double	a28    	=	-1.0816E-07	;
const double	a29    	=	6.1431E-07	;
const double	a3     	=	2.4035E-05	;
const double	a30    	=	-5.7126E-08	;
const double	a31    	=	-3.5686E-07	;
const double	a32    	=	4.7799E-07	;
const double	a33    	=	3.7507E-07	;
const double	a34    	=	-3.5088E-07	;
const double	a35    	=	6.2551E-08	;
const double	a36    	=	5.2723E-07	;
const double	a37    	=	-2.7941E-09	;
const double	a38    	=	-1.453E-07	;
const double	a39    	=	3.0653E-07	;
const double	a4     	=	-1.5882E-05	;
const double	a40    	=	1.6286E-07	;
const double	a41    	=	-9.9148E-08	;
const double	a42    	=	1.6915E-07	;
const double	a43    	=	1.8182E-07	;
const double	a44    	=	-8.1726E-09	;
const double	a45    	=	2.5672E-07	;
const double	a46    	=	2.9748E-07	;
const double	a47    	=	-4.5757E-08	;
const double	a5     	=	4.2434E-06	;
const double	a6     	=	9.0412E-06	;
const double	a7     	=	-3.0624E-06	;
const double	a8     	=	-1.2994E-06	;
const double	a9     	=	4.0939E-06	;
const double	b1     	=	1.0298E-04	;
const double	b10    	=	-5.9199E-06	;
const double	b11    	=	-1.5264E-06	;
const double	b12    	=	-9.7795E-07	;
const double	b13    	=	-3.4983E-06	;
const double	b14    	=	-1.7677E-06	;
const double	b15    	=	-2.4552E-07	;
const double	b16    	=	-1.9345E-06	;
const double	b17    	=	-1.6878E-06	;
const double	b18    	=	-9.7177E-08	;
const double	b19    	=	-1.0113E-06	;
const double	b2     	=	-4.0495E-05	;
const double	b20    	=	-1.624E-06	;
const double	b21    	=	-2.4721E-07	;
const double	b22    	=	-3.1333E-07	;
const double	b23    	=	-1.3429E-06	;
const double	b24    	=	-5.3467E-07	;
const double	b25    	=	1.1886E-07	;
const double	b26    	=	-8.1142E-07	;
const double	b27    	=	-7.6663E-07	;
const double	b28    	=	1.3533E-07	;
const double	b29    	=	-3.421E-07	;
const double	b3     	=	-7.2961E-05	;
const double	b30    	=	-8.3788E-07	;
const double	b31    	=	-2.9462E-08	;
const double	b32    	=	8.0312E-08	;
const double	b33    	=	-7.1094E-07	;
const double	b34    	=	-4.1847E-07	;
const double	b35    	=	2.0404E-07	;
const double	b36    	=	-2.8083E-07	;
const double	b37    	=	-5.7306E-07	;
const double	b38    	=	-4.8602E-08	;
const double	b39    	=	-4.7697E-08	;
const double	b4     	=	-2.2327E-05	;
const double	b40    	=	-3.9933E-07	;
const double	b41    	=	-1.5167E-07	;
const double	b42    	=	8.721E-09	;
const double	b43    	=	-2.2253E-07	;
const double	b44    	=	-7.1462E-08	;
const double	b45    	=	7.0522E-08	;
const double	b46    	=	-2.444E-07	;
const double	b47    	=	-1.2678E-07	;
const double	b5     	=	-1.0337E-07	;
const double	b6     	=	-1.2187E-05	;
const double	b7     	=	-1.0611E-05	;
const double	b8     	=	-8.5879E-07	;
const double	b9     	=	-3.2865E-06	;

if(time<0.32){
    qnew = a0+a1*sin(2*M_PI*1*time/Period)+b1*cos(2*M_PI*1*time/Period)+a2*sin(2*M_PI*2*time/Period)+b2*cos(2*M_PI*2*time/Period)
    +a3*sin(2*M_PI*3*time/Period)+b3*cos(2*M_PI*3*time/Period)+a4*sin(2*M_PI*4*time/Period)+b4*cos(2*M_PI*4*time/Period)
    +a5*sin(2*M_PI*5*time/Period)+b5*cos(2*M_PI*5*time/Period)+a6*sin(2*M_PI*6*time/Period)+b6*cos(2*M_PI*6*time/Period)
    +a7*sin(2*M_PI*7*time/Period)+b7*cos(2*M_PI*7*time/Period)+a8*sin(2*M_PI*8*time/Period)+b8*cos(2*M_PI*8*time/Period)
    +a9*sin(2*M_PI*9*time/Period)+b9*cos(2*M_PI*9*time/Period)+a10*sin(2*M_PI*10*time/Period)+b10*cos(2*M_PI*10*time/Period)
    +a11*sin(2*M_PI*11*time/Period)+b11*cos(2*M_PI*11*time/Period)+a12*sin(2*M_PI*12*time/Period)+b12*cos(2*M_PI*12*time/Period)
    +a13*sin(2*M_PI*13*time/Period)+b13*cos(2*M_PI*13*time/Period)+a14*sin(2*M_PI*14*time/Period)+b14*cos(2*M_PI*14*time/Period)
    +a15*sin(2*M_PI*15*time/Period)+b15*cos(2*M_PI*15*time/Period)+a16*sin(2*M_PI*16*time/Period)+b16*cos(2*M_PI*16*time/Period)
    +a17*sin(2*M_PI*17*time/Period)+b17*cos(2*M_PI*17*time/Period)+a18*sin(2*M_PI*18*time/Period)+b18*cos(2*M_PI*18*time/Period)
    +a19*sin(2*M_PI*19*time/Period)+b19*cos(2*M_PI*19*time/Period)+a20*sin(2*M_PI*20*time/Period)+b20*cos(2*M_PI*20*time/Period)
    +a21*sin(2*M_PI*21*time/Period)+b21*cos(2*M_PI*21*time/Period)+a22*sin(2*M_PI*22*time/Period)+b22*cos(2*M_PI*22*time/Period)
    +a23*sin(2*M_PI*23*time/Period)+b23*cos(2*M_PI*23*time/Period)+a24*sin(2*M_PI*24*time/Period)+b24*cos(2*M_PI*24*time/Period)
    +a25*sin(2*M_PI*25*time/Period)+b25*cos(2*M_PI*25*time/Period)+a26*sin(2*M_PI*26*time/Period)+b26*cos(2*M_PI*26*time/Period)
    +a27*sin(2*M_PI*27*time/Period)+b27*cos(2*M_PI*27*time/Period)+a28*sin(2*M_PI*28*time/Period)+b28*cos(2*M_PI*28*time/Period)
    +a29*sin(2*M_PI*29*time/Period)+b29*cos(2*M_PI*29*time/Period)+a30*sin(2*M_PI*30*time/Period)+b30*cos(2*M_PI*30*time/Period)
    +a31*sin(2*M_PI*31*time/Period)+b31*cos(2*M_PI*31*time/Period)+a32*sin(2*M_PI*32*time/Period)+b32*cos(2*M_PI*32*time/Period)
    +a33*sin(2*M_PI*33*time/Period)+b33*cos(2*M_PI*33*time/Period)+a34*sin(2*M_PI*34*time/Period)+b34*cos(2*M_PI*34*time/Period)
    +a35*sin(2*M_PI*35*time/Period)+b35*cos(2*M_PI*35*time/Period)+a36*sin(2*M_PI*36*time/Period)+b36*cos(2*M_PI*36*time/Period)
    +a37*sin(2*M_PI*37*time/Period)+b37*cos(2*M_PI*37*time/Period)+a38*sin(2*M_PI*38*time/Period)+b38*cos(2*M_PI*38*time/Period)
    +a39*sin(2*M_PI*39*time/Period)+b39*cos(2*M_PI*39*time/Period)+a40*sin(2*M_PI*40*time/Period)+b40*cos(2*M_PI*40*time/Period)
    +a41*sin(2*M_PI*41*time/Period)+b41*cos(2*M_PI*41*time/Period)+a42*sin(2*M_PI*42*time/Period)+b42*cos(2*M_PI*42*time/Period)
    +a43*sin(2*M_PI*43*time/Period)+b43*cos(2*M_PI*43*time/Period)+a44*sin(2*M_PI*44*time/Period)+b44*cos(2*M_PI*44*time/Period)
    +a45*sin(2*M_PI*45*time/Period)+b45*cos(2*M_PI*45*time/Period)+a46*sin(2*M_PI*46*time/Period)+b46*cos(2*M_PI*46*time/Period)
    +a47*sin(2*M_PI*47*time/Period)+b47*cos(2*M_PI*47*time/Period);
}else{ 
    qnew = 1e-10;
}
    return qnew;
}




inline double FlowRateAdan56(double t, double Period){


    double time = std::fmod(t,Period);
    double qnew;

    const double a0 =       112.6;
const double a1 =       179.2;
const double a10 =      -7.706;
const double a11 =     -0.7911;
const double a12 =       1.117;
const double a13 =      -5.794;
const double a14 =       2.605;
const double a15 =      -3.894;
const double a16 =       1.899;
const double a17 =      -1.581;
const double a18 =      -1.023;
const double a19 =       1.735;
const double a2 =         121;
const double a20 =      -2.061;
const double a21 =       3.262;
const double a22 =     -0.9017;
const double a23 =       1.514;
const double a24 =      0.8869;
const double a25 =      -1.088;
const double a26 =       1.226;
const double a27 =      -1.396;
const double a28 =       0.698;
const double a29 =     -0.9621;
const double a3 =       7.185;
const double a30 =     -0.6069;
const double a31 =    -0.05637;
const double a32 =      0.0598;
const double a33 =      0.9098;
const double a34 =     -0.1686;
const double a35 =      0.3222;
const double a36 =     -0.2575;
const double a37 =     0.04724;
const double a38 =      0.6209;
const double a39 =    -0.00763;
const double a4 =       10.28;
const double a40 =      0.2423;
const double a41 =      0.2312;
const double a42 =      0.6808;
const double a43 =      0.7657;
const double a5 =       -23.7;
const double a6 =      -17.69;
const double a7 =      -5.581;
const double a8 =      -18.53;
const double a9 =      0.8519;
const double b1 =       97.62;
const double b10 =      -2.619;
const double b11 =        7.92;
const double b12 =      -4.214;
const double b13 =       3.378;
const double b14 =       0.939;
const double b15 =     0.07527;
const double b16 =       3.337;
const double b17 =      -2.057;
const double b18 =       4.198;
const double b19 =      -1.017;
const double b2 =      -78.52;
const double b20 =       2.171;
const double b21 =       1.123;
const double b22 =      -1.008;
const double b23 =       2.085;
const double b24 =       -2.37;
const double b25 =      0.7737;
const double b26 =     -0.7906;
const double b27 =     -0.3706;
const double b28 =      0.5165;
const double b29 =     -0.5114;
const double b3 =      -64.07;
const double b30 =       1.359;
const double b31 =    0.006992;
const double b32 =      0.6968;
const double b33 =      0.1514;
const double b34 =      0.2295;
const double b35 =      0.3843;
const double b36 =     -0.6113;
const double b37 =      0.2253;
const double b38 =     0.06079;
const double b39 =      0.5331;
const double b4 =      -37.68;
const double b40 =      0.4759;
const double b41 =    -0.06841;
const double b42 =     0.07133;
const double b43 =     -0.3361;
const double b5 =      -38.99;
const double b6 =        1.68;
const double b7 =      -12.11;
const double b8 =       2.525;
const double b9 =       4.873;



if (time<0.0195){
    qnew = 1.e-10;
    return qnew;
}
else if(time>0.59){
    qnew = 1.e-10;
    return qnew;
}else{
    qnew = a0+a1*sin(2*M_PI*1*time/Period)+b1*cos(2*M_PI*1*time/Period)+a2*sin(2*M_PI*2*time/Period)+b2*cos(2*M_PI*2*time/Period)
    +a3*sin(2*M_PI*3*time/Period)+b3*cos(2*M_PI*3*time/Period)+a4*sin(2*M_PI*4*time/Period)+b4*cos(2*M_PI*4*time/Period)
    +a5*sin(2*M_PI*5*time/Period)+b5*cos(2*M_PI*5*time/Period)+a6*sin(2*M_PI*6*time/Period)+b6*cos(2*M_PI*6*time/Period)
    +a7*sin(2*M_PI*7*time/Period)+b7*cos(2*M_PI*7*time/Period)+a8*sin(2*M_PI*8*time/Period)+b8*cos(2*M_PI*8*time/Period)
    +a9*sin(2*M_PI*9*time/Period)+b9*cos(2*M_PI*9*time/Period)+a10*sin(2*M_PI*10*time/Period)+b10*cos(2*M_PI*10*time/Period)
    +a11*sin(2*M_PI*11*time/Period)+b11*cos(2*M_PI*11*time/Period)+a12*sin(2*M_PI*12*time/Period)+b12*cos(2*M_PI*12*time/Period)
    +a13*sin(2*M_PI*13*time/Period)+b13*cos(2*M_PI*13*time/Period)+a14*sin(2*M_PI*14*time/Period)+b14*cos(2*M_PI*14*time/Period)
    +a15*sin(2*M_PI*15*time/Period)+b15*cos(2*M_PI*15*time/Period)+a16*sin(2*M_PI*16*time/Period)+b16*cos(2*M_PI*16*time/Period)
    +a17*sin(2*M_PI*17*time/Period)+b17*cos(2*M_PI*17*time/Period)+a18*sin(2*M_PI*18*time/Period)+b18*cos(2*M_PI*18*time/Period)
    +a19*sin(2*M_PI*19*time/Period)+b19*cos(2*M_PI*19*time/Period)+a20*sin(2*M_PI*20*time/Period)+b20*cos(2*M_PI*20*time/Period)
    +a21*sin(2*M_PI*21*time/Period)+b21*cos(2*M_PI*21*time/Period)+a22*sin(2*M_PI*22*time/Period)+b22*cos(2*M_PI*22*time/Period)
    +a23*sin(2*M_PI*23*time/Period)+b23*cos(2*M_PI*23*time/Period)+a24*sin(2*M_PI*24*time/Period)+b24*cos(2*M_PI*24*time/Period)
    +a25*sin(2*M_PI*25*time/Period)+b25*cos(2*M_PI*25*time/Period)+a26*sin(2*M_PI*26*time/Period)+b26*cos(2*M_PI*26*time/Period)
    +a27*sin(2*M_PI*27*time/Period)+b27*cos(2*M_PI*27*time/Period)+a28*sin(2*M_PI*28*time/Period)+b28*cos(2*M_PI*28*time/Period)
    +a29*sin(2*M_PI*29*time/Period)+b29*cos(2*M_PI*29*time/Period)+a30*sin(2*M_PI*30*time/Period)+b30*cos(2*M_PI*30*time/Period)
    +a31*sin(2*M_PI*31*time/Period)+b31*cos(2*M_PI*31*time/Period)+a32*sin(2*M_PI*32*time/Period)+b32*cos(2*M_PI*32*time/Period)
    +a33*sin(2*M_PI*33*time/Period)+b33*cos(2*M_PI*33*time/Period)+a34*sin(2*M_PI*34*time/Period)+b34*cos(2*M_PI*34*time/Period)
    +a35*sin(2*M_PI*35*time/Period)+b35*cos(2*M_PI*35*time/Period)+a36*sin(2*M_PI*36*time/Period)+b36*cos(2*M_PI*36*time/Period)
    +a37*sin(2*M_PI*37*time/Period)+b37*cos(2*M_PI*37*time/Period)+a38*sin(2*M_PI*38*time/Period)+b38*cos(2*M_PI*38*time/Period)
    +a39*sin(2*M_PI*39*time/Period)+b39*cos(2*M_PI*39*time/Period)+a40*sin(2*M_PI*40*time/Period)+b40*cos(2*M_PI*40*time/Period)
    +a41*sin(2*M_PI*41*time/Period)+b41*cos(2*M_PI*41*time/Period)+a42*sin(2*M_PI*42*time/Period)+b42*cos(2*M_PI*42*time/Period)
    +a43*sin(2*M_PI*43*time/Period)+b43*cos(2*M_PI*43*time/Period);
    return qnew*1e-6;       // unit to m^3/s
} 


}


// SuppMaterial_1DBenchmark_Boileau_etal 2015
double BoileauBifFlowRate(double t, double Period){
    double time = std::fmod(t,Period);
    double inflow=10e5*(7.9853e-06+2.6617e-05*sin(2*M_PI*time/Period+0.29498)+2.3616e-05*sin(4*M_PI*time/Period-1.1403)-1.9016e-05*sin(6*M_PI*time/Period+0.40435)-8.5899e-06*sin(8*M_PI*time/Period-1.1892)-2.436e-06*sin(10*M_PI*time/Period-1.4918)+1.4905e-06*sin(12*M_PI*time/Period+1.0536)+1.3581e-06*sin(14*M_PI*time/Period-0.47666)-6.3031e-07*sin(16*M_PI*time/Period+0.93768)-4.5335e-07*sin(18*M_PI*time/Period-0.79472)-4.5184e-07*sin(20*M_PI*time/Period-1.4095)-5.6583e-07*sin(22*M_PI*time/Period-1.3629)+4.9522e-07*sin(24*M_PI*time/Period+0.52495)+1.3049e-07*sin(26*M_PI*time/Period-0.97261)-4.1072e-08*sin(28*M_PI*time/Period-0.15685)-2.4182e-07*sin(30*M_PI*time/Period-1.4052)-6.6217e-08*sin(32*M_PI*time/Period-1.3785)-1.5511e-07*sin(34*M_PI*time/Period-1.2927)+2.2149e-07*sin(36*M_PI*time/Period+0.68178)+6.7621e-08*sin(38*M_PI*time/Period-0.98825)+1.0973e-07*sin(40*M_PI*time/Period+1.4327)-2.5559e-08*sin(42*M_PI*time/Period-1.2372)-3.5079e-08*sin(44*M_PI*time/Period+0.2328));
    return inflow*1e-6;  // mL/s to m^3/s;
}