#include "../mender/model.hpp"
#include <cassert>
#include <iostream>

using namespace mender;

int main() {
    Params p;
    p.n=8; p.horizon=4;
    Grid grid(8);
    assert(!grid.crossing(4));
    // A path that is connected only when the horizontal cut wraps.
    for(int y=0;y<8;y++) grid.open[y*16+(y<4 ? 15 : 0)]=1;
    assert(!grid.crossing(4) && grid.crossing(8));
    grid.open[4*16+15]=1;
    assert(grid.crossing(4));
    grid.open[6*16]=0;
    assert(!grid.crossing(4) && !grid.crossing(8));
    Grid diagonal(8);
    for(int i=0;i<8;i++) diagonal.open[i*17]=1;
    assert(diagonal.crossing(8) && !diagonal.crossing(4));
    Grid separated(8);
    separated.open[0]=separated.open[7*16]=1;
    assert(!separated.crossing(8));
    // Horizontal periodicity is present in both loading and response.
    Scratch scratch{{.001,.49},1,0,.21,.08};
    assert(touches({1.99,.49},scratch));
    assert(!touches({1,.49},scratch));
    vector<int> cells;
    raster(p,scratch,cells);
    assert(std::find(cells.begin(),cells.end(),3*16+15)!=cells.end());
    auto sorted=cells;
    std::sort(sorted.begin(),sorted.end());
    assert(std::adjacent_find(sorted.begin(),sorted.end())==sorted.end());
    p.radius=.16;
    State single(p,{{.001,.49}});
    single.step(p,scratch,cells,1,true);
    auto residual=single.grid.damaged;
    assert(single.used==1 && residual<int(cells.size()));
    single.step(p,scratch,cells,2,true);
    assert(single.used==1 && single.grid.damaged==int(cells.size()));
    State many(p,{{.001,.49},{1.999,.49},{.08,.49}});
    State reversed(p,{{.08,.49},{1.999,.49},{.001,.49}});
    many.step(p,scratch,cells,1,true); reversed.step(p,scratch,cells,1,true);
    assert(many.used==3 && many.overlap>0 && many.grid.open==reversed.grid.open);
    assert(many.erased==reversed.erased && many.overlap==reversed.overlap);
    // Readout timing can change the first event, even with identical residual grids.
    auto late=p; late.lag=1;
    State after(p,{{.0625,.4375}}),before(late,{{.0625,.4375}});
    vector<int> bridge;
    for(int i=0;i<8;i++) if(i!=3) bridge.push_back(i*16);
    after.grid.add(bridge);before.grid.add(bridge);
    after.step(p,scratch,cells,1,true);before.step(late,scratch,cells,1,true);
    assert(after.first==p.horizon+1 && before.first==1);
    assert(after.grid.open==before.grid.open);
    assert(wrap(-.5)==1.5 && dx(1.75)==-.25);
    assert(place_x(.5,.75,.5)==1 && place_x(.25,0,.5)==.5);
    auto no_stock=p;
    no_stock.budget=0;
    for(const auto& policy:vector<Policy>{{"random",0,false},{"strata",0,true},
                                        {"hedge",.375,false},{"focus",.75,false}}){
        auto empty=placement(no_stock,51,policy);
        assert(empty.empty());
        State inert(no_stock,empty);
        inert.step(no_stock,scratch,cells,1,true);
        assert(inert.grid.damaged==int(cells.size()) && inert.used==0);
    }
    p.n=32;p.horizon=36;
    for(uint64_t seed=1;seed<=40;seed++){
        auto series=loading(p,seed);
        auto other=p;other.shift=1;
        auto moved=loading(other,seed);
        State bare(p,{}), b2(other,{});
        auto zero=p;zero.radius=0;
        State no_patch(zero,placement(p,seed,{"random",0,false}));
        auto points=placement(p,seed,{"focus",.75,false});
        assert(int(points.size())==p.budget);
        State active(p,points);
        std::reverse(points.begin(),points.end());
        State reverse(p,points);
        for(int t=1;t<=p.horizon;t++) {
            auto s=series[t-1];
            raster(p,s,cells);
            bare.step(p,s,cells,t,true);
            no_patch.step(zero,s,cells,t,true);
            active.step(p,s,cells,t,true);
            reverse.step(p,s,cells,t,true);
            assert(no_patch.grid.open==bare.grid.open && no_patch.first==bare.first);
            assert(active.grid.open==reverse.grid.open && active.used==reverse.used);
            assert(active.erased==reverse.erased && active.overlap==reverse.overlap);
            assert(active.first>=bare.first && active.grid.damaged<=bare.grid.damaged);
            raster(other,moved[t-1],cells);
            b2.step(other,moved[t-1],cells,t,true);
            assert(bare.first==b2.first && bare.grid.damaged==b2.grid.damaged);
            for(size_t i=0;i<bare.grid.open.size();i++)
                assert(!active.grid.open[i] || bare.grid.open[i]);
        }
    }
    std::cout<<"Kernel invariants passed for hand cases and 1,440 matched steps.\n";
}
