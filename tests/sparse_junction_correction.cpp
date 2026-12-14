#include "eoncardio1d/SparseJunctionCorrection.hpp"
#include "eoncardio1d/JunctionCorrection.hpp"
#include <iomanip>
#include <iostream>
#include <memory>
using namespace eon::cardio1d;
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void reject(F f){bool yes=false;try{f();}catch(const std::exception&){yes=true;}require(yes,"bad sparse input accepted");}
Vec product(std::size_t n,const std::vector<SchurEntry>& entries,const Vec& x){
    std::vector<long double> y(n);for(auto e:entries)y[e.row]+=static_cast<long double>(e.value)*x[e.column];
    return Vec(y.begin(),y.end());
}
double error(const Vec& a,const Vec& b){require(a.size()==b.size(),"size mismatch");double e=0.;
    for(std::size_t i=0;i<a.size();++i)e=std::max(e,std::abs(a[i]-b[i])/std::max({1e-10,std::abs(a[i]),std::abs(b[i])}));
    return e;
}
int main()try{
    std::size_t luCases=0,correctionCases=0,maxRows=0,maxFill=0;double worst=0.,denseError=0.,residual=0.;
    // Reversed equation rows force row pivoting; independently assemble RHS.
    for(std::size_t n:{1u,2u,9u,64u,257u,1024u})for(int seed=0;seed<4;++seed){
        std::vector<SchurEntry> a;
        for(std::size_t k=0;k<n;++k){const auto i=n-1-k;const double s=std::pow(10.,-8.+16.*i/std::max(1.,double(n-1)));
            a.push_back({i,k,s*(3.+.1*seed)});
            if(k)a.push_back({i,k-1,-.2*s});
            if(k+1<n)a.push_back({i,k+1,.3*s});
            if(k+3<n)a.push_back({i,k+3,.1*s});
        }
        const SparseEndpointLU lu(n,a),ordered(n,a,SparseEndpointLU::defaultMaxEntries,true);
        maxFill=std::max(maxFill,lu.factorEntries());
        for(int q=0;q<3;++q){Vec x(n);for(std::size_t j=0;j<n;++j)x[j]=.7+.3*std::sin(.17*j+q);
            const auto b=product(n,a,x),y=lu.solve(b);worst=std::max(worst,error(x,y));
            residual=std::max(residual,error(b,product(n,a,y)));require(y==lu.solve(b),"sparse LU replay changed");
            const auto reordered=ordered.solve(b);
            worst=std::max(worst,error(x,reordered));residual=std::max(residual,error(b,product(n,a,reordered)));
            require(reordered==ordered.solve(b),"ordered sparse LU replay changed");++luCases;}
    }
    // Disconnected graph, explicit zero, negative diagonal and row swaps.
    // Scramble triplet order; both structural permutations must be stable.
    std::vector<SchurEntry> disconnected{{0,1,2.},{1,0,3.},{1,1,.25},{2,2,-4.},
        {3,4,5.},{4,3,6.},{4,4,.1},{0,4,0.}};
    const Vec known{.2,-.3,.4,-.5,.6},disconnectedRhs=product(5,disconnected,known);
    for(bool reorder:{false,true}){
        const SparseEndpointLU f(5,disconnected,SparseEndpointLU::defaultMaxEntries,reorder);
        std::reverse(disconnected.begin(),disconnected.end());
        const SparseEndpointLU reversed(5,disconnected,SparseEndpointLU::defaultMaxEntries,reorder);
        const auto y=f.solve(disconnectedRhs);
        require(error(y,known)<1e-12&&error(product(5,disconnected,y),disconnectedRhs)<1e-12,
            "packed disconnected solve accuracy");
        require(y==reversed.solve(disconnectedRhs)&&f.factorEntries()==reversed.factorEntries(),
            "packed factor depends on triplet order");
        reject([&]{f.solve(Vec{1.});});
        reject([&]{f.solve(Vec{1.,2.,3.,4.,std::numeric_limits<double>::quiet_NaN()});});
    }
    for(std::size_t vessels:{1u,2u,8u,65u,130u,513u})for(int topology=0;topology<2;++topology){
        constexpr std::size_t m=4;const auto n=vessels*m;
        std::vector<EndpointPartition> parts;std::vector<SchurEntry> t,e;
        std::vector<CachedDenseLU> factors;factors.reserve(vessels);
        for(std::size_t k=0;k<vessels;++k){parts.push_back({m*k,m});Mat a(m,Vec(m));
            for(std::size_t i=0;i<m;++i)for(std::size_t j=0;j<m;++j){a[i][j]=i==j?3.:.1*std::sin(i+2*j+.1*k);t.push_back({k*m+i,k*m+j,a[i][j]});}
            factors.emplace_back(a);
        }
        for(std::size_t k=1;k<vessels;++k){const auto parent=topology==0?k-1:(k-1)/2;
            e.push_back({k*m,parent*m+2,.4});e.push_back({k*m+1,parent*m+3,-.25});
            e.push_back({parent*m+2,k*m,-.3});e.push_back({parent*m+3,k*m+1,.2});}
        // Two children share the same parent rows but distinct columns.
        std::reverse(e.begin(),e.end());auto full=t;full.insert(full.end(),e.begin(),e.end());
        auto localCount=std::make_shared<std::size_t>(0),globalCount=std::make_shared<std::size_t>(0);
        auto local=[&](std::size_t k,const Vec& r){++*localCount;return factors.at(k).solve(r);};
        auto global=[&](const Vec& r){++*globalCount;Vec y(n);for(std::size_t k=0;k<vessels;++k){
            const auto z=factors[k].solve(Vec(r.begin()+k*m,r.begin()+(k+1)*m));std::copy(z.begin(),z.end(),y.begin()+k*m);}return y;};
        const FrozenSparseJunctionCorrection sparse(n,global,local,parts,e);
        const auto stats=sparse.stats();maxRows=std::max(maxRows,stats.rows);maxFill=std::max(maxFill,stats.factorEntries);
        require(*globalCount==0&&*localCount==stats.rows&&stats.localSolves==stats.rows,"nonlocal setup or solve count");
        std::cerr << "vessels="<<vessels<<" topology="<<topology<<" rows="<<stats.rows<<" fill="<<stats.factorEntries<<"\n";
        require(stats.factorEntries<=40*std::max(std::size_t{1},stats.rows),"unexpected fill in manufactured sparse tree");
        if(vessels>=130)require(stats.rows>256,"large test failed to exceed dense row limit");
        std::optional<FrozenJunctionCorrection> dense;
        if(stats.rows<=256)dense.emplace(n,global,e);
        const auto before=*globalCount;
        for(int q=0;q<3;++q){Vec x(n);for(std::size_t j=0;j<n;++j)x[j]=.8+.3*std::cos(.21*j+q);
            const auto b=product(n,full,x),y=sparse.apply(b);worst=std::max(worst,error(x,y));
            residual=std::max(residual,error(b,product(n,full,y)));require(y==sparse.apply(b),"sparse PC replay changed");
            if(dense)denseError=std::max(denseError,error(y,dense->apply(b)));
            ++correctionCases;
        }
        const auto per=stats.rows?2u:1u;require(*globalCount==before+per*(dense?9u:6u),"global solve count");
    }
    // Real vessel factor restriction: heterogeneous sizes and physical flow
    // scalings, including one-cell vessels. Compare against global apply.
    const CellResidualLayout layout({{"a",1,.01},{"b",5,.02},{"c",3,.03}});
    std::vector<FrozenVesselCell> cells;
    for(std::size_t j=0;j<layout.size()/2;++j)cells.push_back({3e-5*(1.+.1*j),.02*j,4.+.2*j,-.0003});
    const auto base=makeVesselBlockTridiagonal(layout,cells,.003);
    Vec rhs(layout.size());for(std::size_t j=0;j<rhs.size();++j)rhs[j]=1e-5*std::cos(.23*j);
    const auto global=base.apply(rhs);std::size_t localChecks=0;
    for(std::size_t v=0;v<layout.blocks().size();++v){
        const auto& b=layout.blocks()[v];const auto range=std::span<const double>(rhs).subspan(b.areaOffset,2*b.cells);
        const auto local=base.applyVessel(v,range);
        require(std::equal(local.begin(),local.end(),global.begin()+b.areaOffset),"local vessel differs from global restriction");++localChecks;
    }
    const std::vector<SchurEntry> cross{{0,3,.1},{3,0,-.2},{12,8,.3},{8,12,-.1}};
    const auto owned=makeSparseJunctionCorrection(base,cross);
    const FrozenJunctionCorrection ref(layout.size(),[base](const Vec& r){return base.apply(r);},cross);
    require(error(owned.apply(rhs),ref.apply(rhs))<1e-12,"owned vessel sparse inverse mismatch");
    reject([&]{base.applyVessel(3,Vec{});});
    reject([&]{base.applyVessel(0,Vec{1.});});
    reject([&]{base.applyVessel(0,Vec{1.,std::numeric_limits<double>::quiet_NaN()});});
    reject([]{SparseEndpointLU f(0,{});});
    reject([]{SparseEndpointLU f(2,{{0,0,1.},{1,0,2.}});});
    reject([]{SparseEndpointLU f(1,{{0,0,1.},{0,0,2.}});});
    reject([]{SparseEndpointLU f(1,{{1,0,1.}});});
    reject([]{SparseEndpointLU f(1,{{0,0,std::numeric_limits<double>::infinity()}});});
    reject([]{SparseEndpointLU f(3,{{0,0,1.},{0,2,1.},{1,0,1.},{1,1,1.},{2,1,1.},{2,2,2.}},6);});
    const auto identity=[](const Vec& r){return r;};const auto local=[](std::size_t,const Vec& r){return r;};
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,local,{{0,1}},{});});
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,local,{{0,1},{0,1}},{});});
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,local,{{0,2}},{{0,2,1.}});});
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,local,{{0,2}},{{0,1,1.},{0,1,0.}});});
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,local,{{0,2}},{{0,0,-1.}});});
    reject([&]{FrozenSparseJunctionCorrection p(2,identity,[](std::size_t,const Vec&){return Vec{};},{{0,2}},{{0,1,1.}});});
    require(luCases==72&&correctionCases==36&&worst<1e-10&&residual<1e-10&&denseError<1e-10,"sparse accuracy or coverage");
    std::cout<<std::setprecision(12)<<"sparse LU cases="<<luCases<<" correction cases="<<correctionCases<<" rejected=15 local_checks="<<localChecks<<" max_rows="<<maxRows
        <<" max_factor_entries="<<maxFill<<" max_solution_error="<<worst<<" max_residual_error="<<residual<<" max_dense_difference="<<denseError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
