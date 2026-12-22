// Project Mender. Dimensions are fractions of band height, never physical units.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace mender {
using std::vector;
constexpr double pi = 3.14159265358979323846;
struct Params {
    int n=64, horizon=50, budget=128, neighbours=4, lag=0;
    double length=.46, halfwidth=.028, radius=.095, band=.50;
    double bias=.75, shift=0;
    int switch_after=0;
};
struct Point { double x, y; };
struct Scratch { Point centre; double ux, uy, half, radius; };

// Coordinates x in [0,2), y in [0,1]. The marked corner is x=1.
// The cut at x=0 is arbitrary. Only the exposed and inner rims are open.
inline double wrap(double x) { return x - 2*std::floor(x/2); }
inline double dx(double x) { return x - 2*std::floor((x+1)/2); }
inline bool touches(Point a, const Scratch& s) {
    double x=dx(a.x-s.centre.x), y=a.y-s.centre.y;
    double z=std::clamp(x*s.ux+y*s.uy,-s.half,s.half);
    x-=z*s.ux; y-=z*s.uy;
    return x*x+y*y <= s.radius*s.radius;
}
// Use high 53 bits directly to avoid library-specific distribution algorithms.
struct Uniform {
    std::mt19937_64 rng;
    explicit Uniform(uint64_t seed):rng(seed){}
    double operator()() { return double(rng()>>11)*0x1.0p-53; }
};
inline vector<Scratch> loading(const Params& p, uint64_t seed) {
    Uniform draw(seed*2);
    vector<Scratch> out;
    for(int t=1;t<=p.horizon;t++) {
        const bool hot=draw()<p.bias;
        const double u=draw(), y=draw(), angle=pi*draw();
        const double x=hot ? 1+(u-.5)*p.band : 2*u;
        const double offset=t>p.switch_after ? p.shift:0;
        out.push_back({{wrap(x+offset),y},std::cos(angle),std::sin(angle),
                       p.length*.5,p.halfwidth});
    }
    return out;
}
// Quantile function for a mixture of a uniform perimeter and its marked band.
// Layout transformation is independent of the realized damage sequence.
inline double place_x(double u, double q, double band) {
    if(q==0) return 2*u;
    double left=1-band*.5, tail=left*(1-q)*.5;
    if(u<tail) return 2*u/(1-q);
    if(u>=1-tail) return 2-2*(1-u)/(1-q);
    return left+band*(u-tail)/(1-2*tail);
}
struct Policy { std::string name; double q; bool jitter; };
inline vector<Point> placement(const Params& p, uint64_t seed, const Policy& policy) {
    if(policy.name=="bare" || p.budget==0) return {};
    Uniform draw(seed*2+1);
    int rows=std::max(1,int(std::sqrt(p.budget*.5)));
    while(p.budget%rows) --rows;
    const int cols=p.budget/rows;
    vector<Point> reservoirs;
    for(int i=0;i<p.budget;i++) {
        double u=draw(), y=draw();
        if(policy.jitter) {
            u=(i%cols+u)/cols;
            y=(i/cols+y)/rows;
        }
        reservoirs.push_back({place_x(u,policy.q,p.band),y});
    }
    return reservoirs;
}
// Enumerate only cell centres in the bounding box. A scratch or patch is narrower
// than one circumference, so a cell cannot be visited twice in the same footprint.
inline void raster(const Params& p, const Scratch& s, vector<int>& cells) {
    cells.clear();
    if(s.radius==0) return;
    const int n=p.n, w=2*n;
    const double ex=std::abs(s.ux)*s.half+s.radius;
    const double ey=std::abs(s.uy)*s.half+s.radius;
    const int lo=int(std::ceil((s.centre.x-ex)*n-.5));
    const int hi=int(std::floor((s.centre.x+ex)*n-.5));
    const int top=std::max(0,int(std::ceil((s.centre.y-ey)*n-.5)));
    const int bottom=std::min(n-1,int(std::floor((s.centre.y+ey)*n-.5)));
    for(int y=top;y<=bottom;y++) for(int x=lo;x<=hi;x++) {
        Point c{(x+.5)/n,(y+.5)/n};
        if(touches(c,s)) cells.push_back(y*w+(x+w)%w);
    }
}
struct Grid {
    int n, w;
    vector<unsigned char> open;
    vector<int> seen, queue;
    int epoch=0, damaged=0;
    explicit Grid(int h):n(h),w(2*h),open(w*h),seen(w*h) {queue.reserve(w*n);}
    void add(const vector<int>& cells) {
        for(int i:cells) { damaged+=!open[i]; open[i]=1; }
    }
    // Flood from the entire exposed rim. Horizontal rows wrap, vertical rows do not.
    bool crossing(int neighbours) {
        ++epoch; queue.clear();
        auto visit=[&](int i){
            if(open[i] && seen[i]!=epoch){seen[i]=epoch;queue.push_back(i);}
        };
        for(int i=0;i<w;i++) visit(i);
        for(size_t k=0;k<queue.size();k++){
            int i=queue[k];
            if(i>=(n-1)*w) return true;
            int x=i%w, l=x==0?i+w-1:i-1, r=x==w-1?i-w+1:i+1;
            visit(l);visit(r);visit(i+w);
            if(i>=w) visit(i-w);
            if(neighbours==8){
                visit(l+w);visit(r+w);
                if(i>=w){visit(l-w);visit(r-w);}
            }
        }
        return false;
    }
};
struct State {
    Grid grid;
    vector<Point> centres;
    vector<unsigned char> spent;
    vector<int> footprints, triggers, stamp;
    int first, used=0, used_half=0;
    int64_t erased=0, nominal=0, overlap=0;
    State(const Params& p, vector<Point> pts):grid(p.n),centres(std::move(pts)),
        spent(centres.size()),stamp(grid.open.size()),first(p.horizon+1) {}
    void activate(const Params& p,const Scratch& scratch,int t) {
        triggers.clear();
        for(size_t j=0;j<centres.size();j++) {
            if(!spent[j] && touches(centres[j],scratch)) {
                spent[j]=1; ++used; triggers.push_back(int(j));
            }
        }
        if(t==p.horizon/2) used_half=used;
        // Clearing a union is independent of the order of the triggered disks.
        for(int j:triggers){
            raster(p,{centres[j],1,0,0,p.radius},footprints);
            nominal+=int64_t(footprints.size());
            for(int i:footprints){
                if(stamp[i]==t) ++overlap;
                stamp[i]=t;
                if(grid.open[i]){++erased;--grid.damaged;grid.open[i]=0;}
            }
        }
    }
    // lag=1 means the reading is taken before the current repair. The repair
    // completes between readings. The final area is always recorded after repair.
    bool step(const Params& p,const Scratch& scratch,const vector<int>& cells,
              int t,bool possible,bool audit=false){
        grid.add(cells);
        if(!p.lag) activate(p,scratch,t);
        bool leak=possible && (audit || first>p.horizon) && grid.crossing(p.neighbours);
        if(leak) first=std::min(first,t);
        if(p.lag) activate(p,scratch,t);
        return leak;
    }
};
} // namespace mender
