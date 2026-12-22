// Numeric kernel for the Python CLI. One input row per batch, one output row
// per paired policy. CSV headers and run manifests are written by the CLI.
#include "model.hpp"
#include <iomanip>
#include <iostream>
#include <sstream>

using namespace mender;
const vector<Policy> policies = {
    {"bare",0,false},{"random",0,false},{"strata",0,true},
    {"hedge",.375,false},{"focus",.75,false},{"focus_strata",.75,true}
};

static void trace_layout(const Policy& pol, const State& s){
    std::cout<<"{\"type\":\"layout\",\"policy\":\""<<pol.name<<"\",\"centres\":[";
    for(size_t k=0;k<s.centres.size();k++) {
        if(k) std::cout<<',';
        std::cout<<'['<<s.centres[k].x<<','<<s.centres[k].y<<']';
    }
    std::cout<<"]}\n";
}
static void trace_step(int t,const Policy& pol,const State& s,bool leak) {
    std::cout<<"{\"type\":\"step\",\"t\":"<<t<<",\"policy\":\""<<pol.name
             <<"\",\"crossing\":"<<leak<<",\"spent\":"<<s.used
             <<",\"erased\":"<<s.erased<<",\"overlap\":"<<s.overlap<<",\"bits\":\"";
    // Top-to-bottom row-major damaged cells. Low bit in each hexadecimal digit first.
    for(size_t j=0;j<s.grid.open.size();j+=4) {
        int v=0;
        for(size_t b=0;b<4 && j+b<s.grid.open.size();b++) v|=s.grid.open[j+b]<<b;
        std::cout<<"0123456789abcdef"[v];
    }
    std::cout<<"\"}\n";
}
static void simulate(const Params& p,const std::string& name,uint64_t seed,bool trace) {
    auto scratches=loading(p,seed);
    vector<State> states;
    states.reserve(policies.size());
    for(auto& pol:policies) {
        states.emplace_back(p,placement(p,seed,pol));
        if(trace) trace_layout(pol,states.back());
    }
    vector<int> cells;
    for(int t=1;t<=p.horizon;t++) {
        const auto& scratch=scratches[t-1];
        raster(p,scratch,cells);
        if(trace) std::cout<<"{\"type\":\"scratch\",\"t\":"<<t<<",\"x\":"
                    <<scratch.centre.x<<",\"y\":"<<scratch.centre.y
                    <<",\"ux\":"<<scratch.ux<<",\"uy\":"<<scratch.uy<<"}\n";
        for(size_t i=0;i<states.size();i++) {
            // Every repaired grid is a subset of the bare grid. No crossing is
            // possible until the bare policy crosses. Audit mode bypasses this.
            bool possible=trace || i==0 || states[0].first<=t;
            bool leak=states[i].step(p,scratch,cells,t,possible,trace);
            if(trace) trace_step(t,policies[i],states[i],leak);
        }
    }
    if(trace) return;
    for(size_t i=0;i<states.size();i++) {
        const State& s=states[i];
        if(s.first<states[0].first || s.used>p.budget || s.erased>s.nominal-s.overlap)
            throw std::logic_error("state invariant failed");
        std::cout<<name<<','<<seed<<','<<policies[i].name<<','<<s.first<<','
                 <<s.grid.damaged<<','<<s.used<<','<<s.used_half<<','
                 <<s.erased<<','<<s.nominal<<','<<s.overlap<<'\n';
    }
}
int main(int argc,char** argv) {
    bool trace=argc==2 && std::string(argv[1])=="--trace";
    if(argc!=1 && !trace) return 2;
    std::ios_base::sync_with_stdio(false);
    std::cout<<std::setprecision(17);
    std::string line;
    while(std::getline(std::cin,line)) {
        if(line.empty()) continue;
        std::istringstream row(line);
        Params p; uint64_t start; int count; std::string name,extra;
        if(!(row>>name>>start>>count>>p.n>>p.horizon>>p.budget>>p.neighbours>>p.lag
              >>p.length>>p.halfwidth>>p.radius>>p.band>>p.bias>>p.shift>>p.switch_after)
           || row>>extra || p.n<8 || p.n>512 || p.budget<0 || p.budget>5000
           || p.horizon<2 || p.horizon>2000 || count<1 || count>1000000
           || (trace && count!=1) || !(p.neighbours==4 || p.neighbours==8)
           || (p.lag!=0 && p.lag!=1) || p.length<=0 || p.halfwidth<=0
           || p.length+2*p.halfwidth>=1 || p.radius<0 || p.radius>=.5
           || p.band<=0 || p.band>=2 || p.bias<0 || p.bias>1
           || p.shift<0 || p.shift>1 || p.switch_after<0 || p.switch_after>=p.horizon){
            std::cerr<<"invalid parameter row\n"; return 2;
        }
        for(int i=0;i<count;i++) simulate(p,name,start+i,trace);
    }
    return 0;
}
