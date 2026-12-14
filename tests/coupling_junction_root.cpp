#include "eoncardio1d/JunctionRoot.hpp"
#include <iostream>
using namespace eon::cardio1d::junction;
void require(bool ok,const char* reason){if(!ok)throw std::runtime_error(reason);}

// Manufactured characteristic, mass and head equations on 2/3/4 links.
// Independently specified exact solution and analytic derivatives. Test
// different area scales and nonzero forward/reverse velocity.
struct Star {
    SmallVector ref,exact;
    explicit Star(std::size_t n):ref(n),exact(n) {
        const auto m=n/2;
        for(std::size_t i=0;i<m;++i) {
            ref(i+m)=std::pow(10.,-4.-i);
            exact(i+m)=ref(i+m)*(1.03+.02*i);
            exact(i)=i==0?.15:-.035*double(i);
        }
    }
    double sign(std::size_t i) const{return i==0?1.:-1.;}
    double c(std::size_t i) const{return 2.+double(i);}
    double head(const SmallVector& u,std::size_t i) const {
        const auto m=u.size()/2;
        return .5*u(i)*u(i)+c(i)*c(i)*std::log(u(i+m)/ref(i+m));
    }
    int operator()(const SmallVector& u,SmallVector& f) const {
        const auto m=u.size()/2;
        f(m)=0.;
        for(std::size_t i=0;i<m;++i) {
            f(i)=u(i)-exact(i)+sign(i)*c(i)*std::log(u(i+m)/exact(i+m));
            f(m)+=sign(i)*(u(i)*u(i+m)-exact(i)*exact(i+m));
            if(i)f(m+i)=head(u,0)-head(u,i)-head(exact,0)+head(exact,i);
        }
        return 0;
    }
    int df(const SmallVector& u,SmallMatrix& j) const {
        const auto m=u.size()/2;j.setZero();
        for(std::size_t i=0;i<m;++i) {
            j(i,i)=1.;j(i,i+m)=sign(i)*c(i)/u(i+m);
            j(m,i)=sign(i)*u(i+m);j(m,i+m)=sign(i)*u(i);
            if(i) {
                j(m+i,0)=u(0);j(m+i,i)=-u(i);
                j(m+i,m)=c(0)*c(0)/u(m);
                j(m+i,m+i)=-c(i)*c(i)/u(m+i);
            }
        }
        return 0;
    }
};
void manufactured(std::size_t n){
    Star eq(n);SmallVector x=eq.exact;
    const auto m=n/2;
    for(std::size_t i=0;i<m;++i){
        x(i)+=.04*(i+1);
        x(i+m)*=(i%2?.67:1.45);
    }
    const auto start=x;
    require(solve(eq,x,1)==2,"evaluation limit");
    for(std::size_t i=0;i<n;++i)require(x(i)==start(i),"failed solve changed input");
    require(solve(eq,x)==1&&x.admissible(),"native nonlinear solve");
    for(std::size_t i=0;i<m;++i){
        require(std::abs(x(i)-eq.exact(i))<1e-10,"manufactured velocity");
        require(std::abs(x(i+m)/eq.exact(i+m)-1.)<1e-10,"manufactured area");
    }
    SmallVector residual(n);eq(x,residual);
    require(std::abs(residual(m))<1e-16,"independent mass residual");
    x(m)=0.;require(solve(eq,x)==0&&x(m)==0.,"nonpositive area rejected");
    x=eq.exact;require(solve(eq,x,1)==1,"already converged state");
}

struct Singular {
    int operator()(const SmallVector&,SmallVector& f) const {
        for(std::size_t i=0;i<4;++i)f(i)=1.;
        return 0;
    }
    int df(const SmallVector&,SmallMatrix& j) const {j.setZero();return 0;}
};
// The undamped Newton area increment is -A*log(A/A_exact), hence an
// initial ratio of ten necessarily proposes a negative area. The equations
// independently record any inadmissible call, even if the solver catches it.
struct LogArea {
    int calls=0;
    bool badTrial=false;
    int operator()(const SmallVector& u,SmallVector& f) {
        ++calls;
        if(!u.admissible()){badTrial=true;return -1;}
        f(0)=u(0)-.15;f(1)=u(1)+.05;
        f(2)=std::log(u(2)/1e-4);f(3)=std::log(u(3)/2e-6);
        return 0;
    }
    int df(const SmallVector& u,SmallMatrix& j) const {
        j.setZero();j(0,0)=j(1,1)=1.;j(2,2)=1./u(2);j(3,3)=1./u(3);
        return 0;
    }
};
void positivityBacktracking(){
    LogArea eq;SmallVector x(4);x(2)=1e-3;x(3)=2e-5;
    require(solve(eq,x)==1,"positive-area backtracking converges");
    require(eq.calls>2&&!eq.badTrial,"no nonpositive trial reaches residual");
    require(std::abs(x(0)-.15)<1e-12&&std::abs(x(1)+.05)<1e-12,"backtracking velocity");
    require(std::abs(x(2)/1e-4-1.)<1e-12&&std::abs(x(3)/2e-6-1.)<1e-12,"backtracking area");
}

struct RejectedTrial {
    enum class Mode {exception, status, nonfinite, initialResidual, initialJacobian};
    Mode mode;
    int calls=0;
    int operator()(const SmallVector&,SmallVector& f) {
        ++calls;
        for(std::size_t i=0;i<4;++i)f(i)=1.;
        if(mode==Mode::initialResidual)f(0)=std::numeric_limits<double>::quiet_NaN();
        if(calls>1){
            if(mode==Mode::exception)throw std::runtime_error("manufactured domain rejection");
            if(mode==Mode::status)return -1;
            if(mode==Mode::nonfinite)f(2)=std::numeric_limits<double>::infinity();
        }
        return 0;
    }
    int df(const SmallVector&,SmallMatrix& j) const {
        j.setZero();for(std::size_t i=0;i<4;++i)j(i,i)=1.;
        if(mode==Mode::initialJacobian)j(0,0)=std::numeric_limits<double>::infinity();
        return 0;
    }
};
void unchanged(const SmallVector& x,const SmallVector& original){
    for(std::size_t i=0;i<x.size();++i)require(x(i)==original(i),"rejected solve published state");
}
void rejectionBudget(){
    using Mode=RejectedTrial::Mode;
    SmallVector x(4);x(0)=.1;x(1)=-.2;x(2)=1.;x(3)=2.;const auto original=x;
    for(auto mode:{Mode::exception,Mode::status,Mode::nonfinite}){
        RejectedTrial eq{mode};
        require(solve(eq,x,4)==2&&eq.calls==4,"failed trials consume exactly the residual budget");
        unchanged(x,original);
    }
    for(auto mode:{Mode::initialResidual,Mode::initialJacobian}){
        RejectedTrial eq{mode};
        require(solve(eq,x)==0&&eq.calls==1,"nonfinite initial residual/Jacobian rejected");
        unchanged(x,original);
    }
    LogArea eq;
    const double nan=std::numeric_limits<double>::quiet_NaN();
    require(solve(eq,x,0)==0&&solve(eq,x,100,nan)==0&&solve(eq,x,100,20.,0.)==0,"invalid controls rejected");
    require(eq.calls==0,"invalid controls must not evaluate residual");
    unchanged(x,original);
    positivityBacktracking(); // A failed call must not poison the next solve.
}

// Row pivoting with a zero leading diagonal and 24 decades of row scaling.
// Build b=A*x_exact independently, then verify both solution and residual.
void scaledPivoting(){
    SmallMatrix A(4);SmallVector exact(4),b(4),x(4);
    const double rows[4][4]={{0.,2.,0.,0.},{3.,1.,0.,0.},{0.,0.,2.,-1.},{0.,0.,1.,3.}};
    const double scale[4]={1e-12,1e12,1e-6,1e6};
    exact(0)=.5;exact(1)=-.25;exact(2)=2.;exact(3)=.125;
    for(std::size_t i=0;i<4;++i)for(std::size_t j=0;j<4;++j){
        A(i,j)=rows[i][j]*scale[i];b(i)+=A(i,j)*exact(j);
    }
    require(detail::linear(A,b,x),"scaled pivot solve");
    for(std::size_t i=0;i<4;++i){
        require(std::abs(x(i)-exact(i))<1e-12,"scaled pivot solution");
        double r=-b(i)/scale[i];for(std::size_t j=0;j<4;++j)r+=rows[i][j]*x(j);
        require(std::abs(r)<1e-12,"independent scaled linear residual");
    }
}

int main()try{
    manufactured(4);manufactured(6);manufactured(8);
    positivityBacktracking();rejectionBudget();scaledPivoting();
    Singular eq;SmallVector x(4);x(2)=1.;x(3)=1.;
    require(solve(eq,x)==4&&x(2)==1.,"singular system rejected");
    std::cout<<"native fixed-capacity junction roots passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
