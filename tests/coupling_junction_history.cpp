#include "eoncardio1d/JunctionHistory.hpp"
#include <bit>
#include <cstdint>
#include <iostream>
#include <locale>
#include <sstream>
using namespace eon::cardio1d;

struct NodeBase { enum Kind { NONE, STENOSIS, COUPLED }; };
struct Node:NodeBase { Kind boundaryType;double Qold; };
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
std::vector<Node> fixture(){
    const double nan=std::numeric_limits<double>::quiet_NaN();
    return {{{},Node::NONE,nan},{{},Node::STENOSIS,-1.2345678901234567e-6},
            {{},Node::COUPLED,nan},{{},Node::STENOSIS,3.141592653589793e-8},
            {{},Node::STENOSIS,-0.}};
}
std::string encode(const JunctionHistory& history){
    std::ostringstream out;out.imbue(std::locale::classic());history.write(out);return out.str();
}
JunctionHistory decode(const std::string& bytes,const JunctionHistory& layout){
    std::istringstream in(bytes);in.imbue(std::locale::classic());
    auto h=JunctionHistory::read(in,layout);in>>std::ws;
    if(!in.eof())throw std::invalid_argument("trailing checkpoint data");
    return h;
}
bool exact(double a,double b){return std::bit_cast<std::uint64_t>(a)==std::bit_cast<std::uint64_t>(b);}
void check(const JunctionHistory& h,const std::vector<Node>& nodes){
    for(const auto& e:h.entries())require(exact(e.flow,nodes.at(e.node-1).Qold),"history bitwise mismatch");
    require(std::isnan(nodes.at(0).Qold)&&std::isnan(nodes.at(2).Qold),"stateless node changed");
}
int main()try{
    auto nodes=fixture();const auto initial=JunctionHistory::capture(nodes);
    require(initial.entries().size()==3&&initial.entries()[0].node==2&&initial.entries()[1].node==4&&initial.entries()[2].node==5,"history topology");
    require(initial.checkpointVersion()==2,"stateful checkpoint version");
    // Pending trial changes all history entries, then rollback restores bits.
    nodes[1].Qold=8e-6;nodes[3].Qold=-3e-6;nodes[4].Qold=1e-9;
    require(initial.restore(nodes),"rollback failed");check(initial,nodes);
    // Commit is the current live state; capture a new independent snapshot.
    nodes[1].Qold=2e-6;nodes[3].Qold=-7e-7;
    const auto accepted=JunctionHistory::capture(nodes);
    auto clone=fixture();require(accepted.restore(clone),"clone restore failed");check(accepted,clone);
    clone[1].Qold=99.;check(accepted,nodes);
    const auto payload=encode(accepted);
    auto restart=fixture();auto restored=decode(payload,JunctionHistory::capture(restart));
    require(restored.restore(restart),"restart restore failed");check(accepted,restart);
    require(encode(restored)==payload&&std::signbit(restart[4].Qold),"exact restart serialization");
    auto wrong=nodes;wrong[4].boundaryType=Node::NONE;wrong[1].Qold=42.;
    require(!initial.restore(wrong)&&wrong[1].Qold==42.,"layout mismatch partially restored");
    wrong=nodes;wrong[0].boundaryType=Node::STENOSIS;wrong[0].Qold=0.;
    require(!accepted.restore(wrong)&&wrong[0].Qold==0.,"extra stateful node accepted");
    const std::vector<std::string> corrupt={"", "BAD 3 2 1 4 2 5 3", "STENOSIS 2 2 1 4 2", "STENOSIS 999999999999 2 1",
        "STENOSIS 3 4 1 2 2 5 3", "STENOSIS 3 2 1 2 2 5 3", "STENOSIS 3 2 1 4 2 5", "STENOSIS 3 2 nan 4 2 5 3",
        "STENOSIS 3 2 inf 4 2 5 3", "STENOSIS 3 2 1e999 4 2 5 3",payload+"junk"};
    for(const auto& bytes:corrupt){
        bool failed=false;try{(void)decode(bytes,accepted);}catch(const std::invalid_argument&){failed=true;}
        require(failed,"corrupt checkpoint accepted");check(accepted,nodes);
    }
    auto bad=nodes;bad[1].Qold=std::numeric_limits<double>::infinity();bool failed=false;
    try{(void)JunctionHistory::capture(bad);}catch(const std::runtime_error&){failed=true;}
    require(failed,"nonfinite live history captured");
    std::vector<Node> plain={{{},Node::NONE,std::numeric_limits<double>::quiet_NaN()}};
    auto v1=JunctionHistory::capture(plain);
    require(v1.empty()&&v1.checkpointVersion()==1&&encode(v1).empty()&&v1.restore(plain),"stateless checkpoint compatibility");
    require(!accepted.restore(plain)&&!v1.restore(nodes),"cross-version layout accepted");
    std::cout<<"junction history: rollback, clone isolation, exact restart, 11 malformed sections, v1 compatibility passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
