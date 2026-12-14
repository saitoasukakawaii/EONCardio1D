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
int main()try{
    manufactured(4);manufactured(6);manufactured(8);
    Singular eq;SmallVector x(4);x(2)=1.;x(3)=1.;
    require(solve(eq,x)==4&&x(2)==1.,"singular system rejected");
    std::cout<<"native fixed-capacity junction roots passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
