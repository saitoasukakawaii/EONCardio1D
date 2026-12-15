// Time-domain Mynard & Smolich experiment. cgs with pressure in mmHg.
// Staggered volumes and flows. Linearly implicit pressure and flux solve.
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <numeric>
#include <utility>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
using namespace std;
using Vec=vector<double>;
using Four=array<double,4>;
constexpr double conv=1333.22368,rho=1.06,pi=numbers::pi;
void require(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
struct Edge{
    int a,b,kind,ab,ba;
    double r=0,pref=0;
    int layer=0,part=0;
    double q=0,g=0,source=0,velocityTerm=0,integral=0;
};
// Eliminate a fixed network in minimum degree order. The two directions
// of each coupling differ in the chamber rows (source resistance).
struct Factor{
    struct Neighbor{int j,ij,ji;};
    struct Pivot{int i;vector<Neighbor> next;vector<int> targets;};
    vector<Pivot> plan;
    Vec x;
    array<int,4> cross;
    Factor(int n,vector<Edge>& e):x(n){
        vector<set<int>> adj(n);
        map<pair<int,int>,int> slots;
        auto index=[&](int i,int j){
            if(i==j)return i;
            auto [it,inserted]=slots.emplace(pair{i,j},int(x.size()));
            if(inserted)x.push_back(0.);
            return it->second;
        };
        for(auto& f:e){
            adj[f.a].insert(f.b);adj[f.b].insert(f.a);
            f.ab=index(f.a,f.b);f.ba=index(f.b,f.a);
        }
        for(int i=0;i<4;i++){adj[i].insert(i^1);cross[i]=index(i,i^1);}
        set<pair<int,int>> degree;
        for(int i=0;i<n;i++)degree.emplace(adj[i].size(),i);
        while(!degree.empty()){
            int i=degree.begin()->second;degree.erase(degree.begin());
            Pivot p{i,{},{}};
            for(int j:adj[i]){
                p.next.push_back({j,index(i,j),index(j,i)});
                degree.erase({int(adj[j].size()),j});
                adj[j].erase(i);
                for(int k:adj[i]){
                    if(k!=j)adj[j].insert(k);
                    p.targets.push_back(index(j,k));
                }
                degree.emplace(adj[j].size(),j);
            }
            plan.push_back(std::move(p));
        }
    }
    void solve(Vec& rhs){
        for(auto& p:plan){
            const int i=p.i;
            if(!(x[i]>0.))throw runtime_error("singular pressure pivot");
            double inv=1./x[i];int slot=0;
            for(auto j:p.next){
                double m=x[j.ji]*inv;
                rhs[j.j]-=m*rhs[i];
                for(auto k:p.next)x[p.targets[slot++]]-=m*x[k.ij];
            }
        }
        for(auto it=plan.rbegin();it!=plan.rend();++it){
            double v=rhs[it->i];
            for(auto j:it->next)v-=x[j.ij]*rhs[j.j];
            rhs[it->i]=v/x[it->i];
        }
    }
};
struct Cell{int id;double dx,A0,copies,c0,p0,eta,exponent;};
struct Layer{int a,b,region;double depth,v1,v2,weight,im=0;};
struct Site{string label;int node,left,right,copies,cells;};
struct Heart{
    // RA, LA, LV, RV. Outflow of a ventricle is measured at its tract inlet.
    Four initial{67,71,136,172},rest{7,3,10,40},ks{.0005,.00025,.0005,.001};
    Four z{},E{},sept{},scale{};
    double pc=0;
    bool textOrder=false;
    array<int,4> valve{},exit{};
    static double shape(double t,bool atrial){
        double u=pow(t/(atrial?.042:.215),atrial?1.99:1.32);
        double v=pow(t/(atrial?.138:.362),atrial?11.2:21.9);
        return u/((1+u)*(1+v));
    }
    Heart(){
        Four lo{.045,.09,.07,.035},hi{.09,.13,2.8,.45};
        for(int j=0;j<4;j++){
            double peak=0;
            for(int k=0;k<8000;++k)peak=max(peak,shape(.0001*k,j<2));
            scale[j]=(hi[j]-lo[j])/peak;
        }
    }
    void update(double t,const Vec& volume,const vector<Edge>& links){
        Four fw{.045,.09,.07,.035};
        pc=.5*exp((accumulate(volume.begin(),volume.begin()+4,0.)+222.-641.)/40.);
        for(int j=0;j<4;j++){
            double phase=t-(j<2?.65:0.);
            phase-=.8*floor(phase/.8);
            fw[j]+=scale[j]*shape(phase,j<2);
        }
        for(int j=0;j<4;j++){
            sept[j]=(fw[j]+fw[j^1])*(j<2?2.:6.);
            E[j]=fw[j]*sept[j]/(fw[j]+sept[j]);
            if(j<2){
                // Table 4 assigns 0.033 to RA and 0.050 to LA.
                // The prose describes the opposite ordering.
                double piston=((j==0)!=textOrder)?.033:.050;
                E[j]-=piston*links[exit[3-j]].q/conv;
            }
            if(!(E[j]>0))throw runtime_error("nonpositive chamber elastance");
        }
    }
    double external(const Layer& l,const Vec& p,const Vec& v)const{
        int k=l.region==1?3:2;
        double outer=l.region==2?p[3]:pc;
        return outer+l.depth*(p[k]-outer)+8.2*p[k]/(v[k]-rest[k]);
    }
    void advanceGates(double h,const Vec& p,vector<Edge>& edges){
        const Four area{6,5.1,4.9,5.7},length{2,2,1,1.5};
        for(int j=0;j<4;j++){
            auto& f=edges[valve[j]];
            double dp=(p[f.a]-p[f.b])*conv;
            double k=dp>0?(j==0?.03:.02):(j<2?.04:.02);
            z[j]+=((dp>0?1.:0.)-z[j])*(-expm1(-k*h*abs(dp)));
            double a=z[j]*area[j];
            f.g=f.source=0;
            if(a>1.e-8){
                double m=rho*length[j]/(a*h*conv);
                double r=rho*abs(f.q)/(2*a*a*conv);
                f.g=1/(m+r);f.source=f.g*m*f.q;
            }
        }
    }
};
}
int main(int argc,char** argv) try{
    if(argc!=7&&argc!=8)throw invalid_argument("network.dat NEW_DIR beats steps_per_beat pzf_mmHg compression_scale [table|text]");
    const int beats=stoi(argv[3]),steps=stoi(argv[4]);
    const double h=.8/steps,pzf=stod(argv[5]),compression=stod(argv[6]);
    require(beats>=1&&beats<=200&&steps>=800&&steps<=32000&&steps%800==0&&
            abs(pzf)<20&&compression>=0&&compression<=2,"controls");
    ifstream in(argv[1]);in.exceptions(ios::failbit|ios::badbit);
    int n,m,nc,nl,ns;in>>n>>m>>nc>>nl>>ns;
    require(nc>=396&&nc<20000&&n==nc+552&&m==nc+718&&nl==24&&ns==396,"dimensions");
    Vec p(n),cap(n),vol(n),base(n),head(n),L(n),R(n),rhs(n),flow(n);
    vector<Edge> edges(m);
    vector<Cell> cells(nc);
    vector<Layer> layers(nl);
    vector<Site> sites(ns);
    Heart heart;
    if(argc==8){
        string mode=argv[7];
        require(mode=="text"||mode=="table","piston mode");
        heart.textOrder=mode=="text";
    }
    for(int j=0;j<n;j++){
        in>>p[j]>>cap[j];vol[j]=p[j]*cap[j];base[j]=p[j];
        require(cap[j]>=0&&isfinite(vol[j]),"pressure data");
    }
    auto valid=[&](int i){return i>=0&&i<n;};
    for(auto& f:edges){
        in>>f.a>>f.b>>f.kind;
        require(valid(f.a)&&valid(f.b)&&f.a!=f.b&&f.kind>=0&&f.kind<=4,"edge");
        if(f.kind>=1&&f.kind<=3){in>>f.r;require(f.r>0,"resistance");}
        if(f.kind==2){in>>f.pref;require(f.pref>pzf,"zero flow pressure");}
        if(f.kind==3){in>>f.layer>>f.part;require(f.layer>=0&&f.layer<nl&&f.part>=0&&f.part<3,"layer");}
        if(f.kind==4)in>>f.part;
    }
    set<int> cellIds;
    for(auto& c:cells){
        in>>c.id>>c.dx>>c.A0>>c.copies>>c.c0>>c.p0>>c.eta;
        require(valid(c.id)&&c.id>=4&&cellIds.insert(c.id).second&&c.dx>0&&c.A0>0&&c.copies>=1&&c.c0>0&&c.p0>0&&c.eta>0,"geometry");
        vol[c.id]=c.A0*c.dx*c.copies;
        c.exponent=rho*c.c0*c.c0/(conv*(c.p0+10.));
    }
    for(auto& l:layers){
        in>>l.a>>l.b>>l.region>>l.depth>>l.v1>>l.v2>>l.weight;
        require(valid(l.a)&&valid(l.b)&&l.region>=0&&l.region<3&&l.v1>0&&l.v2>0,"myocardium");
        vol[l.a]=l.v1;vol[l.b]=l.v2;
    }
    set<int> covered;
    set<string> unique;
    for(auto& s:sites){
        in>>s.label>>s.node>>s.left>>s.right>>s.copies>>s.cells;
        require(valid(s.node)&&s.left>=0&&s.left<m&&s.right==s.left+1&&s.cells>0&&
                s.cells<=nc&&s.cells%2==1&&s.copies>=1&&unique.insert(s.label).second,"site");
        int half=s.cells/2;
        require(s.left>=half&&s.right+half<m,"site indices");
        for(int k=-half;k<=half;k++){
            int node=s.node+k;
            require(cellIds.contains(node)&&covered.insert(node).second&&
                    edges[s.left+k].b==node&&edges[s.right+k].a==node,"site mapping");
        }
    }
    for(auto& j:heart.valve){in>>j;require(j>=0&&j<m&&edges[j].kind==4,"valve");}
    require(covered==cellIds,"missing sites");
    for(int i=0;i<4;i++)require(edges[heart.valve[i]].part==i,"valve order");
    heart.exit=heart.valve;
    for(int j=0;j<m;j++)if(edges[j].a==2||edges[j].a==3)heart.exit[edges[j].a]=j;
    for(int i=0;i<4;i++){
        require(edges[heart.exit[i]].a==i,"chamber direction");
        vol[i]=heart.initial[i];
    }
    heart.update(0,vol,edges);
    for(int it=0;it<24;it++)for(int i=0;i<4;i++)
        p[i]=heart.pc+heart.E[i]*(vol[i]-heart.rest[i]+p[i^1]/heart.sept[i]);
    for(int i=2;i<4;i++){
        auto& f=edges[heart.valve[i]];
        p[f.a]=p[i];p[f.b]=i==2?80:11;
    }
    for(auto& l:layers)l.im=compression*heart.external(l,p,vol);
    vector<int> left(n,-1),right(n,-1);
    for(int i=0;i<m;i++)if(edges[i].kind==0){
        left[edges[i].b]=i;right[edges[i].a]=i;
    }
    for(auto& c:cells)require(left[c.id]>=0&&right[c.id]>=0,"cell edges");
    Factor mat(n,edges);
    filesystem::path root(argv[2]);
    require(filesystem::create_directory(root),"output exists");
    ofstream wave(root/"signals.csv"),check(root/"cycles.csv"),layersOut(root/"myocardium.csv");
    for(auto f:{&wave,&check,&layersOut}){
        f->exceptions(ios::failbit|ios::badbit);*f<<setprecision(14);
    }
    wave<<"t,RA,LA,LV,RV,Vra,Vla,Vlv,Vrv,Qtv,Qmv,Qav,Qpv,Ztv,Zmv,Zav,Zpv,Ppc";
    for(auto& s:sites)wave<<",P_"<<s.label<<",Q_"<<s.label;
    wave<<'\n';
    layersOut<<"t";
    for(int i=0;i<nl;i++)layersOut<<",Pim"<<i<<",V1_"<<i<<",V2_"<<i<<",R1_"<<i<<",Rm_"<<i<<",R2_"<<i;
    layersOut<<'\n';
    check<<"beat,peak_change_max_pct,worst,SVav,SVpv,Qav_peak,LV_min,LV_max,RV_min,RV_max,mass_max_ml,junction_max_ml_s,min_V_over_V0\n";
    const double total=accumulate(vol.begin(),vol.end(),0.);
    double drift=0,err=0,minfrac=1;
    Vec prev(ns),peak(ns),maxAll(ns),prevAll(ns),staticP(n),oldVol(n);
    double defect=0.,minarea=1.;
    ofstream gates(root/"convergence.csv"),ledger(root/"ledger.csv");
    for(auto f:{&gates,&ledger}){
        f->exceptions(ios::badbit|ios::failbit);
        *f<<setprecision(16);
    }
    gates<<"beat,mid_max_pct,segment_max_pct,mid_worst,segment_worst,min_A_over_A0,max_storage_defect_ml,max_abs_mass_error_ml\n";
    ledger<<"key,first,last,V_start_ml,V_end_ml,Qin_integral_ml,Qout_integral_ml,peak_mid,peak_segment,prev_mid,prev_segment\n";
    vector<array<double,3>> factors(nl);
    for(int beat=1;beat<=beats;beat++){
        double av=0,pv=0,peakq=0,minlv=1e5,maxlv=0,minrv=1e5,maxrv=0;
        fill(peak.begin(),peak.end(),-1.e10);
        fill(maxAll.begin(),maxAll.end(),-1.e10);
        if(beat==beats){
            oldVol=vol;
            for(auto& f:edges)f.integral=0;
        }
        for(int it=1;it<=steps;it++){
            double t=((beat-1)*steps+it)*h;
            heart.update((it%steps)*h,vol,edges);
            heart.advanceGates(h,p,edges);
            auto& x=mat.x;
            fill(x.begin(),x.end(),0.);
            for(int i=4;i<n;i++){x[i]=cap[i]/h;rhs[i]=x[i]*p[i];}
            for(auto& c:cells){
                const int i=c.id;
                double v=vol[i],a=v/(c.dx*c.copies);
                if(!(a>0))throw runtime_error("nonpositive area at "+to_string(t)+" cell "+to_string(i)+" pressure "+to_string(p[i]));
                // T3/T4 tangent at the last accepted area. Total pressure
                // includes a lagged velocity head for convective acceleration.
                minarea=min(minarea,a/c.A0);
                double elastic=(c.p0+10)*pow(a/c.A0,c.exponent);
                double stiff=c.exponent*elastic+c.eta/(conv*h*sqrt(a));
                x[i]=v/(h*stiff);rhs[i]=x[i]*(elastic-10+head[i]);
                staticP[i]=elastic-10;
                L[i]=rho*c.dx/(2*conv*h*a*c.copies);
                R[i]=22*pi*.035*c.dx/(2*conv*a*a*c.copies);
            }
            for(int j=0;j<nl;j++){
                auto& l=layers[j];
                double im=compression*heart.external(l,p,vol);
                for(int i:{l.a,l.b})rhs[i]+=x[i]*(im-l.im);
                l.im=im;
                double a=vol[l.a]/l.v1,b=vol[l.b]/l.v2;
                minfrac=min({minfrac,a,b});
                if(!(a>0&&b>0))throw runtime_error("intramyocardial volume at "+to_string(t));
                factors[j]={1/(a*a),.75/(a*a)+.25/(b*b),1/(b*b)};
            }
            Four multiplier;
            for(int i=0;i<4;i++){
                double u=vol[i]-heart.rest[i];
                x[i]=1/(h*heart.E[i]);
                x[mat.cross[i]]=-1/(h*heart.sept[i]);
                rhs[i]=x[i]*heart.pc+u/h;
                multiplier[i]=1+u*heart.ks[i]/h;
            }
            for(auto& f:edges){
                int a=f.a,b=f.b;
                if(f.kind==0){
                    double inertia=L[a]+L[b];
                    f.g=1./(inertia+R[a]+R[b]);
                    // T2 advances velocity. The previous term uses the
                    // previous face area even when the lumen has changed.
                    f.source=f.g*f.velocityTerm;
                    f.velocityTerm=inertia;
                }else if(f.kind!=4){
                    f.g=1/f.r;
                    if(f.kind==2)f.g*=max(0.,p[a]-pzf)/(f.pref-pzf);
                    if(f.kind==3)f.g/=factors[f.layer][f.part];
                }
                double w=a<4?multiplier[a]:1.;
                x[a]+=w*f.g;x[f.ab]-=w*f.g;rhs[a]-=w*f.source;
                x[b]+=f.g;x[f.ba]-=f.g;rhs[b]+=f.source;
            }
            mat.solve(rhs);p.swap(rhs);
            fill(flow.begin(),flow.end(),0.);
            for(auto& f:edges){
                f.q=f.g*(p[f.a]-p[f.b])+f.source;
                if(f.kind==0)f.velocityTerm*=f.q;
                if(beat==beats)f.integral+=f.q*h;
                flow[f.a]-=f.q;flow[f.b]+=f.q;
            }
            for(auto& c:cells){
                const int i=c.id;
                double old=vol[i],a=old/(c.dx*c.copies);
                double stiffness=c.exponent*(staticP[i]+10)+c.eta/(conv*h*sqrt(a));
                defect=max(defect,abs((p[i]-head[i]-staticP[i])*old/stiffness-h*flow[i]));
                staticP[i]=p[i]-head[i];
            }
            double sum=0;
            for(int i=0;i<n;i++){
                if(i<4||cap[i]>0||L[i]>0)vol[i]+=h*flow[i];
                else err=max(err,abs(flow[i]));
                sum+=vol[i];
            }
            if(!isfinite(sum)||min(vol[0],vol[1])<=0||min(vol[2]-10.,vol[3]-40.)<=0)
                throw runtime_error("invalid circulation at "+to_string(t));
            drift=max(drift,abs(sum-total));
            for(int j=0;j<ns;j++){
                auto& s=sites[j];int i=s.node;
                peak[j]=max(peak[j],staticP[i]);
                for(int k=i-s.cells/2;k<=i+s.cells/2;++k)
                    maxAll[j]=max(maxAll[j],staticP[k]);
            }
            for(auto& c:cells){
                int i=c.id;
                double q=.5*(edges[left[i]].q+edges[right[i]].q);
                if(!(vol[i]>0))throw runtime_error("invalid area");
                double u=q*c.dx/vol[i];
                head[i]=.5*rho*u*u/conv;
            }
            double q=edges[heart.valve[2]].q;
            av+=h*q;pv+=h*edges[heart.valve[3]].q;peakq=max(peakq,q);
            minlv=min(minlv,vol[2]);maxlv=max(maxlv,vol[2]);
            minrv=min(minrv,vol[3]);maxrv=max(maxrv,vol[3]);
            if(beat>beats-2&&it%(steps/800)==0){
                wave<<t;
                for(int i=0;i<4;i++)wave<<','<<p[i];
                for(int i=0;i<4;i++)wave<<','<<vol[i];
                for(auto j:heart.valve)wave<<','<<edges[j].q;
                for(auto z:heart.z)wave<<','<<z;
                wave<<','<<heart.pc;
                for(auto& s:sites)wave<<','<<staticP[s.node]<<','<<.5*(edges[s.left].q+edges[s.right].q);
                wave<<'\n';
                layersOut<<t;
                for(int j=0;j<nl;j++){
                    auto& l=layers[j];layersOut<<','<<l.im<<','<<vol[l.a]<<','<<vol[l.b];
                    for(double f:factors[j])layersOut<<','<<f;
                }
                layersOut<<'\n';
            }
        }
        double diff=0;int worst=0;
        if(beat>1)for(int j=0;j<ns;j++){
            double v=100*abs(peak[j]-prev[j])/max(abs(prev[j]),1e-9);
            if(v>diff){diff=v;worst=j;}
        }
        check<<beat<<','<<(beat>1?diff:-1.)<<','<<sites[worst].label<<','<<av<<','<<pv<<','<<peakq<<','<<minlv<<','<<maxlv<<','<<minrv<<','<<maxrv<<','<<drift<<','<<err<<','<<minfrac<<endl;
        double peakdiff=0;int peakworst=0;
        for(int j=0;j<ns;j++){
            if(beat>1){
                double v=100*abs(maxAll[j]-prevAll[j])/max(abs(prevAll[j]),1e-9);
                if(v>peakdiff){peakdiff=v;peakworst=j;}
            }
            if(beat==beats){
                auto& s=sites[j];int i=s.node-s.cells/2;
                int a=s.left-s.cells/2,b=s.right+s.cells/2;
                ledger<<s.label<<','<<a<<','<<b<<','<<accumulate(oldVol.begin()+i,oldVol.begin()+i+s.cells,0.)
                    <<','<<accumulate(vol.begin()+i,vol.begin()+i+s.cells,0.)<<','<<edges[a].integral<<','<<edges[b].integral
                    <<','<<peak[j]<<','<<maxAll[j]<<','<<prev[j]<<','<<prevAll[j]<<'\n';
            }
        }
        gates<<beat<<','<<(beat>1?diff:-1)<<','<<(beat>1?peakdiff:-1)<<','<<sites[worst].label<<','<<sites[peakworst].label
            <<','<<minarea<<','<<defect<<','<<drift<<endl;
        prev=peak;prevAll=maxAll;
        if(beat==beats){
            ofstream peaks(root/"peaks.csv");
            peaks.exceptions(ios::failbit|ios::badbit);
            peaks<<setprecision(15)<<"key,peak_mmHg\n";
            for(int i=0;i<ns;i++)peaks<<sites[i].label<<','<<peak[i]<<'\n';
        }
    }
    wave.close();check.close();layersOut.close();
    gates.close();ledger.close();
    ofstream transfers(root/"transfers.csv"),storage(root/"storage.csv");
    transfers.exceptions(ios::badbit|ios::failbit);
    storage.exceptions(ios::badbit|ios::failbit);
    transfers<<setprecision(17)<<"id,a,b,kind,integral_ml\n";
    storage<<setprecision(17)<<"id,initial_ml,final_ml\n";
    for(int j=0;j<m;j++)transfers<<j<<','<<edges[j].a<<','<<edges[j].b<<','<<edges[j].kind<<','<<edges[j].integral<<'\n';
    for(int i=0;i<n;i++)storage<<i<<','<<oldVol[i]<<','<<vol[i]<<'\n';
    transfers.close();storage.close();
    require(drift<1.e-6&&err<1.e-6&&defect<1.e-8,"conservation");
    return 0;
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
