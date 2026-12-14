// LITVAL-09: production RCR integrator versus continuous complex impedance.
// Isolated terminal test; full nonlinear distributed test is separate.
#include <eoncardio1d/TerminalLoad.hpp>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace eon::cardio1d;
int main(int argc,char** argv) try {
    if(argc!=2) throw std::invalid_argument("usage: literature-terminal-frequency output.csv");
    std::ofstream out(argv[1]); if(!out) throw std::runtime_error("cannot open CSV");
    out<<std::setprecision(17)<<"frequency_hz,steps_per_cycle,t_mid,dt,q,p_mean,pc_before,pc_after,distal_volume,storage_change\n";
    const TerminalLoad load{2e8,1.8e9,2e-10,10000.};
    constexpr double amp=1e-6;
    for(double f:{.5,2.,10.}) for(int n:{32,64,128}) {
        const double h=1./(f*n),omega=2*std::numbers::pi*f;
        // Periodic initial state for exactly piecewise-held midpoint flow.
        // Compute using a whole cycle recurrence from zero perturbation, then
        // solve the affine cycle fixed point; no startup or phase fitting.
        double pc=load.reservoir;
        for(int k=0;k<n;++k)
            pc=trialLoad(load,pc,amp*std::cos(omega*(k+.5)*h),h).nextPc;
        pc=load.reservoir+(pc-load.reservoir)/(-std::expm1(-1./(f*load.rd*load.compliance)));
        const double start=pc;
        long double net=0,distal=0;
        for(int k=0;k<n;++k) {
            const double t=(k+.5)*h,q=amp*std::cos(omega*t);
            const auto a=trialLoad(load,pc,q,h);
            if(std::abs(a.distalVolume+a.storageChange-h*q)>1e-18)
                throw std::runtime_error("terminal mass ledger");
            out<<f<<','<<n<<','<<t<<','<<h<<','<<q<<','<<a.pressure<<','<<pc<<','<<a.nextPc<<','<<a.distalVolume<<','<<a.storageChange<<'\n';
            pc=a.nextPc;net+=h*q;distal+=a.distalVolume;
        }
        if(std::abs(pc-start)>1e-8||std::abs(net-distal)>1e-18)
            throw std::runtime_error("terminal cycle closure");
    }
    out.close();if(!out)throw std::runtime_error("CSV write failure");return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
