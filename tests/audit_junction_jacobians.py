#!/usr/bin/env python3
"""Compile the actual local residual/Jacobian functors from the checkout.

Only Artery/NetNode storage is replaced by a deterministic fixture. The
constitutive methods, venous header, constants, and all equation bodies are
read from production sources. This tests local derivatives, not network time
integration or physical validation of a stenosis model against experiments.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

CASES = {
    'solveConjunction': (1, 2), 'solveConjunction_Resistance': (1, 2),
    'solveBif': (1, 3), 'solveBif_Resistance': (1, 3),
    'solveTrif': (1, 4), 'solveTrif_Resistance': (1, 4),
    'solveMerge': (2, 3), 'solveMerge_Resistance': (2, 3),
    'solveStenosis': (1, 2),
}
METHODS = ('endVariance', 'characteristic', 'characteristicDerivative', 'getWaveSpeed',
           'arterialWaveSpeed', 'getDcDA', 'getPressure', 'getDPressureDA')


def exactly_one(pattern, source, label):
    matches = list(re.finditer(pattern, source, re.M | re.S))
    if len(matches) != 1:
        raise ValueError(f'{label}: expected one source match, got {len(matches)}')
    return matches[0].group(0)


def functor(source, name):
    start = exactly_one(r'^void ' + name + r'\(', source, name)
    offset = source.index(start)
    end = re.search(r'^void \w+\(', source[offset + len(start):], re.M)
    segment = source[offset:] if end is None else source[offset:offset + len(start) + end.start()]
    block = exactly_one(r'^[ \t]*struct My_Func \{.*?^[ \t]*\};[ \t]*$(?=\s*(?://[^\n]*\n\s*)?My_Func func\()',
                        segment, name + ' functor')
    return re.sub(r'\bMy_Func\b', 'Eq_' + name, block)


def method(source, name):
    return exactly_one(r'^([ \t]*)(?:static )?double ' + name +
                       r'\([^\n]*\)(?: const)?[ \t]*\{.*?^\1\}', source, name)


PREAMBLE = r'''
#include <array>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include "eoncardio1d/JunctionRoot.hpp"
#include "VeinLaw.h"
#include "eoncardio1d/CuffLaw.hpp"
#include "eoncardio1d/WomersleyMomentum.hpp"
using namespace eon::cardio1d::junction;
using std::sqrt;
'''
FIXTURE = r'''
struct Artery {
    int M=2;
    std::optional<eon::cardio1d::womersley::Profile> womersley;
    eon::cardio1d::CuffLaw cuff{{0.03,0.06,0.9}};
    bool compressed=false;
    bool isCuff() const { return compressed; }
    bool venous=false;
    bool isVein() const { return venous; }
    double rho=1060., Pdiastole=8000., R_distal=0., R_proximal=0.;
    std::array<double,3> A0Interface{}, betaInterface{}, c0Interface{}, Pext{};
    double boundaryOffset(int i) const { return Pext[i]; }
'''
CHECK = r'''
struct NetNode { double coef1=2e7, coef2=8e12, coef3=1e5, Qold=-1.2e-6; };
void configure(Artery& v,int i,bool venous){
    v.venous=venous; v.rho=1020.+17*i; v.Pdiastole=6000.+400*i;
    v.R_distal=1.3e7*(i+1); v.R_proximal=2.1e7*(i+1);
    for(int f=0;f<3;++f){
        v.A0Interface[f]=1e-4/(i+1)*(1.+.13*f);
        v.betaInterface[f]=(venous?35.:4e4)*(1.+.17*i+.09*f);
        v.Pext[f]=100.+40*i+19*f;
        v.c0Interface[f]=v.getWaveSpeed(v.A0Interface[f],v.A0Interface[f],v.betaInterface[f],v.rho);
    }
}
template<class Eq> double derivative(Eq& eq,const SmallVector& x,const char* name,int mask,int state,bool flow){
    const auto n=x.size(); SmallMatrix jac(n), numerical(n); SmallVector scale(n), f(n);
    if(eq(x,f)!=0||!f.finite()||eq.df(x,jac)!=0||!jac.finite())throw std::runtime_error("nonfinite source equations");
    for(std::size_t j=0;j<n;++j){
        scale(j)=j>=n/2?x(j):(flow?1e-5:1.);
        auto diff=[&](double h){
            SmallVector p=x,m=x,fp(n),fm(n); p(j)+=h*scale(j);m(j)-=h*scale(j);
            if(!p.admissible()||!m.admissible()||eq(p,fp)!=0||eq(m,fm)!=0||!fp.finite()||!fm.finite())
                throw std::runtime_error("invalid central difference sample");
            for(std::size_t i=0;i<n;++i)fp(i)=(fp(i)-fm(i))/(2*h);
            return fp;
        };
        // Two step sizes remove the O(h) term at Q=0 for Q*abs(Q).
        const auto a=diff(2e-5),b=diff(1e-5);
        for(std::size_t i=0;i<n;++i)numerical(i,j)=2*b(i)-a(i);
    }
    double worst=0.;
    for(std::size_t i=0;i<n;++i){
        double row=1e-30;
        for(std::size_t j=0;j<n;++j)row=std::max(row,std::abs(numerical(i,j)));
        for(std::size_t j=0;j<n;++j){
            const double analytic=jac(i,j)*scale(j), fd=numerical(i,j);
            const double error=std::abs(analytic-fd)/row;
            if(!std::isfinite(error)||error>3e-7){
                std::cerr<<name<<" mask="<<mask<<" state="<<state<<" row="<<i<<" col="<<j
                         <<" analytic="<<analytic<<" finite_difference="<<fd<<" row_scaled_error="<<error<<'\n';
                throw std::runtime_error("source Jacobian mismatch");
            }
            worst=std::max(worst,error);
        }
    }
    return worst;
}
// Independent dimensional pressure-drop check; do not call the production
// pressure law, Jacobian, or a helper that computes the stenosis loss.
template<class Eq> void stenosisPhysics(Eq& eq,const SmallVector& x,const Artery& p,const Artery& d,NetNode& node,double dt){
    auto head=[](const Artery& v,int face,int cell,double q,double a){
        return (v.Pext[cell]+v.Pdiastole+v.betaInterface[face]*(std::sqrt(a/v.A0Interface[face])-1.))/v.rho
             + .5*(q/a)*(q/a);
    };
    for(double quadratic:{0.,8e12}){
        node.coef2=quadratic;
        const double q=x(0),loss=node.coef1*q+quadratic*q*std::abs(q)+node.coef3*(q-node.Qold)/dt;
        const double expected=(head(p,2,1,q,x(2))-head(d,0,0,x(1),x(3))-loss/d.rho)/gravity/Lr;
        SmallVector f(4);if(eq(x,f)!=0||!f.finite()||std::abs(f(3)-expected)>2e-12*std::max(1.,std::abs(expected)))
            throw std::runtime_error("stenosis pressure drop does not use the configured quadratic coefficient");
    }
}
'''


def generate(root, names):
    h = (root/'include/Artery.h').read_text()
    constants = (root/'include/solverParameters.h').read_text()
    source = {False: (root/'boundaryConditions.cpp').read_text(),
              True: (root/'ArteryNode.cpp').read_text()}
    parts = [PREAMBLE]
    for c in ('gravity', 'Lr'):
        parts.append(exactly_one(r'^const double '+c+r'\s*=\s*[^;\n]+;', constants, c))
    parts.extend([FIXTURE, *(method(h, name) for name in METHODS), '};', CHECK])
    for name in names:
        parts.append(functor(source[name == 'solveStenosis'], name))
    parts.append('int main() try {\nstd::cout<<std::setprecision(12);\nint total=0;')
    for name in names:
        parents, count = CASES[name]
        stenosis = name == 'solveStenosis'
        mask = '{0}' if stenosis else f'{{0,{(1<<count)-1}, {(sum(1<<i for i in range(0,count,2)))}}}'
        # After the venous mask, test a cuffed parent and an all-arterial
        # Womersley junction with distinct frozen variances at the faces.
        if not stenosis:
            mask = mask[:-1] + f',{1 << count},{2 << count}}}'
        args = ','.join(f'v[{i}]' for i in range(count))
        if stenosis:
            args += ',node'
        args += ',' + ','.join(str(.3+.17*i) for i in range(count))
        if stenosis:
            args += ',dt'
        parts.append(f'''{{
    double worst=0.;int cases=0;
    for(int mask:{mask}) for(int state=0;state<4;++state){{
        std::array<Artery,{count}> v;
        SmallVector x({2*count});
        for(int i=0;i<{count};++i){{
            v[i].compressed = i == 0 && (mask & (1 << {count}));
            if(mask & (2 << {count})){{
                auto& profile=v[i].womersley.emplace(v[i].M);
                profile.left.front()=.01*(i+1);
                profile.right.back()=.04*(i+1);
            }}
            configure(v[i],i,(mask>>i)&1);
            const int face=i<{parents}?2:0;
            x(i+{count})=v[i].A0Interface[face]*(.68+.16*((state+i)%4));
            const double sign=state==0?1.:state==1?-1.:state==2?(i%2?-1.:1.):0.;
            x(i)=sign*({"4e-6" if stenosis else ".17"})*(1.+.25*i);
        }}
        {"NetNode node;constexpr double dt=.0017;" if stenosis else ""}
        Eq_{name} eq({args});
        worst=std::max(worst,derivative(eq,x,"{name}",mask,state,{str(stenosis).lower()}));
        {"stenosisPhysics(eq,x,v[0],v[1],node,dt);" if stenosis else ""}
        ++cases;
    }}
    total+=cases;std::cout<<"{name} cases="<<cases<<" max_row_scaled_error="<<worst<<'\\n';
}}''')
    parts.append('std::cout<<"total cases="<<total<<\'\\n\';return 0;}catch(const std::exception& e){std::cerr<<e.what()<<\'\\n\';return 1;}')
    return '\n'.join(parts)+'\n'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--case', choices=CASES, action='append')
    args = p.parse_args()
    names = args.case or list(CASES)
    with tempfile.TemporaryDirectory(prefix='junction-jacobian-') as tmp:
        cpp = Path(tmp)/'audit.cpp'
        cpp.write_text(generate(args.root, names))
        exe = Path(tmp)/'audit'
        subprocess.run([os.environ.get('CXX','g++'), '-std=c++20', '-O2', '-fno-fast-math',
                        '-ffp-contract=off', '-Wall', '-Wextra', '-Wpedantic',
                        '-I'+str(args.root/'include'), str(cpp), '-o', str(exe)], check=True)
        subprocess.run([str(exe)], check=True)


if __name__ == '__main__':
    main()
