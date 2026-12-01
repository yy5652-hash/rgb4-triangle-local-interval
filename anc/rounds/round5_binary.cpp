// Exact product-cover checker. Input is a finite list of candidate slopes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using I = int64_t;
using A = std::array<I,4>;
using Slope = std::array<I,5>;
constexpr I N=100000;
struct Interval { I lo,hi; };
using Box = std::array<Interval,5>; // p, a, b, x11, y11
I rlo,rhi,g,h;
std::vector<Slope> slopes;
I accepted=0, empty=0, nodes=0;
std::vector<int> used;

I ceildiv(I x,I y) { return (x+y-1)/y; }

// Feasible probability vectors with high/low marginal intervals and bounded overlap.
// At fixed overlap c, clip a rectangle by H+L<=N+c.
std::vector<A> vertices(Interval high,Interval low,Interval overlap,bool high_first) {
    std::vector<A> out;
    high.hi=std::min(high.hi,N);
    if(high.lo>high.hi || low.lo>low.hi) return out;
    std::vector<I> cuts{overlap.lo,overlap.hi,low.lo,low.hi,high.lo,high.hi};
    for(I u:{high.lo,high.hi}) for(I v:{low.lo,low.hi}) cuts.push_back(u+v-N);
    for(I c:cuts) {
        if(c<overlap.lo || c>overlap.hi) continue;
        I u0=std::max(c,high.lo),u1=high.hi,v0=std::max(c,low.lo),v1=low.hi;
        if(u0>u1 || v0>v1) continue;
        auto add=[&](I u,I v) {
            if(u<u0 || u>u1 || v<v0 || v>v1 || u+v>N+c) return;
            A x{N-u-v+c,v-c,u-c,c};
            if(!high_first) std::swap(x[1],x[2]);
            out.push_back(x);
        };
        for(I u:{u0,u1}) { for(I v:{v0,v1}) add(u,v); add(u,N+c-u); }
        for(I v:{v0,v1}) add(N+c-v,v);
    }
    std::sort(out.begin(),out.end());
    out.erase(std::unique(out.begin(),out.end()),out.end());
    return out;
}

using Matrix=std::array<A,4>;
Matrix costs(const Slope &d,I p) {
    Matrix m{};
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
        I cost[2]={0,d[4]*N};
        for(int bit=0;bit<=1;bit++) {
            int pair=2*((i>>bit)&1)+((j>>bit)&1);
            int required_w=(pair==1 || pair==2);
            cost[required_w]+=d[pair]*(bit==1?p:N-p);
        }
        m[i][j]=std::min(cost[0],cost[1]);
    }
    return m;
}
I target(const Slope &d) {
    return (h*d[0]+g*(d[1]+d[2]+d[3])+d[4]*(d[4]>=0?rhi:rlo))*N*N;
}
bool separates(const Slope &d, Interval p, const std::vector<A> &xx,const std::vector<A> &yy) {
    for(I v:{p.lo,p.hi}) {
        auto m=costs(d,v);
        for(const auto &x:xx) {
            A row{};
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) row[j]+=x[i]*m[i][j];
            for(const auto &y:yy) {
                I val=0;
                for(int j=0;j<4;j++) val+=row[j]*y[j];
                if(val<=target(d)) return false;
            }
        }
    }
    return true;
}
bool cover(Box box,int depth) {
    ++nodes;
    auto [p,a,b,c,d]=box;
    auto x=vertices({rlo+a.lo*(N-p.hi)/p.hi, rhi+ceildiv(a.hi*(N-p.lo),p.lo)},
                    {std::max(I(0),rlo-a.hi),rhi-a.lo},c,true);
    auto y=vertices({rlo+b.lo*p.lo/(N-p.lo),rhi+ceildiv(b.hi*p.hi,N-p.hi)},
                    {std::max(I(0),rlo-b.hi),rhi-b.lo},d,false);
    if(x.empty() || y.empty()) { ++empty; return true; }
    A xsum{},ysum{};
    for(auto z:x) for(int j=0;j<4;j++) xsum[j]+=z[j];
    for(auto z:y) for(int j=0;j<4;j++) ysum[j]+=z[j];
    std::vector<std::pair<double,int>> order;
    // This score orders proposals only. The separate() test uses integers.
    for(int k=0;k<(int)slopes.size();k++) {
        auto m=costs(slopes[k],(p.lo+p.hi)/2);
        double val=0;
        for(int i=0;i<4;i++) for(int j=0;j<4;j++)
            val+=double(xsum[i])*double(ysum[j])*double(m[i][j]);
        val/=double(x.size()*y.size());
        order.emplace_back(val-double(target(slopes[k])),k);
    }
    std::sort(order.rbegin(),order.rend());
    for(auto [score,k]:order) {
        if(separates(slopes[k],p,x,y)) { ++accepted; ++used[k]; return true; }
        if(score<0) break; // Skipping slopes can only force subdivision.
    }
    // Widths roughly scale the variation of each response type.
    const double factors[5]={1.2,1.5,1.3,1,1};
    int axis=0;
    for(int i=1;i<5;i++)
        if((box[i].hi-box[i].lo)*factors[i]>(box[axis].hi-box[axis].lo)*factors[axis]) axis=i;
    auto v=box[axis]; I mid=(v.lo+v.hi)/2;
    if(mid<=v.lo || depth>=75 || nodes>2000000) {
        std::cerr<<"Unresolved"; for(auto z:box) std::cerr<<" ["<<z.lo<<","<<z.hi<<"]";
        std::cerr<<" nodes="<<nodes<<"\n"; return false;
    }
    box[axis].hi=mid;
    if(!cover(box,depth+1)) return false;
    box[axis]={mid,v.hi};
    return cover(box,depth+1);
}
int main() {
    // Interval data are verified in the driver. The root includes all negative
    // covariance factorizations surviving the moment and probability bounds.
    I pmin,amin;
    if(!(std::cin>>rlo>>rhi>>g>>h>>pmin>>amin) || rlo<=0 || rlo>rhi ||
       rhi>N/2 || g<0 || h<0 || g>N || h>N || pmin<=0 || pmin>N/2 ||
       amin<0 || amin>rhi) return 2;
    Slope s{};
    while(std::cin>>s[0]>>s[1]>>s[2]>>s[3]>>s[4]) {
        for(int i=0;i<5;i++) if(s[i]<-50 || s[i]>50 || (i<4 && s[i]<0)) return 2;
        slopes.push_back(s);
    }
    if(slopes.empty()) return 2;
    used.resize(slopes.size());
    Box root{{{pmin,N/2},{amin,rhi},{amin,rhi},{0,rhi-amin},{0,rhi-amin}}};
    if(!cover(root,0)) return 1;
    std::cout<<"PASS separated="<<accepted<<" empty="<<empty<<" nodes="<<nodes<<"\n";
    for(int i=0;i<(int)used.size();i++) if(used[i]) {
        std::cout<<"used "<<used[i];
        for(auto v:slopes[i]) std::cout<<" "<<v;
        std::cout<<"\n";
    }
}
