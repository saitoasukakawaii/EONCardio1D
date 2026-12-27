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
//     slope limiter functions.
//     
//----------------------------------------------------------------------

#pragma once
#include "DeviceMath.h"
#include <cmath>
#include <climits>
#include <algorithm>

// Symmetric monotonized-central increment (same units as the input differences).
EON1D_HD inline double mcIncrement(double left,double right) {
#ifdef __CUDA_ARCH__
    if(left>0.&&right>0.)return fmin(2.*left,fmin(0.5*(left+right),2.*right));
    if(left<0.&&right<0.)return fmax(2.*left,fmax(0.5*(left+right),2.*right));
#else
    if(left>0.&&right>0.)return std::min({2.*left,0.5*(left+right),2.*right});
    if(left<0.&&right<0.)return std::max({2.*left,0.5*(left+right),2.*right});
#endif
    return 0.;
}

enum class LIMITERS{
    SUPERBEE,
    MINMOD,
    VANLEER,
    VANALBADA
};

// with \kappa and \xi, this is slope limiter, ref. Toro. Riemann solver
// const double kappaMUSCL = 1./3.;
inline constexpr double kappaMUSCL = 1.0 / 3.0;

inline double xi_L(double r)
{
	return 2.0 * r / (1 - kappaMUSCL + (1 + kappaMUSCL) * r);
}

EON1D_HD inline double xi_R(double r)
{
	return 2.0 / (1 - kappaMUSCL + (1 + kappaMUSCL) * r);
}

EON1D_HD inline double superbee(double r)
{
	if(r <= 0)
		return 0;
	else if(r <= 0.5)
		return 2 * r;
	else if(r <= 1)
		return 1;
	else
	{
		const double ret = 2.0 < r ? 2.0 : r;
		const double limit = xi_R(r);
		return limit < ret ? limit : ret;
	}	
}
inline double minmod(double r)
{
	if(r <= 0)
		return 0;
	else if(r <= 1)
		return r;
	else
		return std::min(1.0, xi_R(r));
}

inline double vanLeer(double r){
	if(r <= 0)
		return 0;
	else
		return std::min(2*r/(1+r), xi_R(r));

}

inline double vanAlbada(double r)
{
	if(r <= 0)
		return 0;
	else
		return std::min((1+r)*r/(1+r*r), xi_R(r));
}


// without \xi, can be use as flux limiter
// inline double superbee(double r)
// {
// 	if(r <= 0)
// 		return 0;
// 	else if(r <= 0.5)
// 		return 2 * r;
// 	else if(r <= 1)
// 		return 1;
// 	else if(r<=2)
//         return r;
//     else
//         return 2.0;
// }
// inline double minmod(double r)
// {
// 	if(r <= 0)
// 		return 0;
// 	else if(r <= 1)
// 		return r;
// 	else
// 		return 1.0;
// }

// inline double vanLeer(double r){
// 	if(r <= 0)
// 		return 0;
// 	else
// 		return 2*r/(1+r);

// }

// inline double vanAlbada(double r)
// {
// 	if(r <= 0)
// 		return 0;
// 	else
// 		return (1+r)*r/(1+r*r);
// }
