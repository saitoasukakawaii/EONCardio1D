#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>

namespace eon::cardio1d {
// All flows point out of a vessel and into the internal junction. Head uses
// the original solver's total-pressure law divided by rho (m^2/s^2).
struct JunctionFace {
    double area, outflow, waveSpeed, characteristic, interiorCharacteristic, head;
};
struct JunctionTolerance {
    double relative=1e-7, flowAbsolute=1e-12, characteristicAbsolute=1e-7, headAbsolute=1e-6;
};
struct JunctionResidual { double mass, characteristic, head; };
inline JunctionResidual auditJunction(std::span<const JunctionFace> faces,JunctionTolerance tol={}) {
    if(faces.size()<2 || !std::isfinite(tol.relative) || tol.relative<0 ||
       !std::isfinite(tol.flowAbsolute) || tol.flowAbsolute<=0 ||
       !std::isfinite(tol.characteristicAbsolute) || tol.characteristicAbsolute<=0 ||
       !std::isfinite(tol.headAbsolute) || tol.headAbsolute<=0)
        throw std::invalid_argument("invalid junction audit controls");
    double mass=0, flowScale=0, characteristicError=0, headScale=0;
    double headMin=std::numeric_limits<double>::infinity(),headMax=-headMin;
    for(const auto& f:faces) {
        if(!std::isfinite(f.area) || f.area<=0 || !std::isfinite(f.outflow) ||
           !std::isfinite(f.waveSpeed) || f.waveSpeed<=0 || std::abs(f.outflow/f.area)>=f.waveSpeed ||
           !std::isfinite(f.characteristic) || !std::isfinite(f.interiorCharacteristic) || !std::isfinite(f.head))
            throw std::runtime_error("invalid or supercritical internal junction face");
        mass+=f.outflow;flowScale+=std::abs(f.outflow);
        const double error=std::abs(f.characteristic-f.interiorCharacteristic);
        const double scale=std::max({f.waveSpeed,std::abs(f.characteristic),std::abs(f.interiorCharacteristic)});
        if(error>tol.characteristicAbsolute+tol.relative*scale)
            throw std::runtime_error("internal junction characteristic residual");
        characteristicError=std::max(characteristicError,error);
        headMin=std::min(headMin,f.head);headMax=std::max(headMax,f.head);
        headScale=std::max(headScale,std::abs(f.head));
    }
    const double headError=headMax-headMin;
    if(!std::isfinite(mass) || !std::isfinite(flowScale) || !std::isfinite(headError) ||
       std::abs(mass)>tol.flowAbsolute+tol.relative*flowScale || headError>tol.headAbsolute+tol.relative*headScale)
        throw std::runtime_error("internal junction mass or total-head residual");
    return {mass,characteristicError,headError};
}
} // namespace eon::cardio1d
