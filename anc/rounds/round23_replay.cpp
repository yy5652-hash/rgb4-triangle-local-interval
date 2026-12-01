// Independent upper-rounded blossom enumeration. Build with -DTYPES=4 or 5.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>
using Int=std::int64_t;
constexpr int N=TYPES, K=N*(N+1)*(N+2)/6, maps=1<<(N*N);
constexpr Int scale=6LL*(1LL<<43);
struct Feature { Int mean, two, extra; };
struct Score { Int mean,two,extra,rhs; };
using Controls=std::array<Feature,K>;
using Position=std::array<std::array<double,N>,N>;
using Word=std::array<int,3>;
std::vector<Score> scores;
std::array<Word,K> words;
int ids[N][N][N];
struct Change { int n=0, refs[8]; };
Change update[N][N][K];
std::uint64_t leaves=0; int maxdepth=0;

void init() {
    int k=0;
    for(int a=0;a<N;++a) for(int b=0;b<=a;++b) for(int c=0;c<=b;++c) {
        Word w={c,b,a};
        words[k]=w;
        do {ids[w[0]][w[1]][w[2]]=k;} while(std::next_permutation(w.begin(),w.end()));
        ++k;
    }
    for(int keep=0;keep<N;++keep) for(int replace=0;replace<N;++replace) for(int z=0;z<K;++z) {
        auto w=words[z]; auto& change=update[replace][keep][z];
        int offsets[3], n=0;
        for(int j=0;j<3;++j) if(w[j]==replace) offsets[n++]=j;
        change.n=1<<n;
        for(int mask=0;mask<change.n;++mask) {
            auto v=w;
            for(int j=0;j<n;++j) if(mask & (1<<j)) v[offsets[j]]=keep;
            change.refs[mask]=ids[v[0]][v[1]][v[2]];
        }
    }
}

Controls initial(int g) {
    auto arc=[&](int i,int j){return (g>>(N*i+j))%2;};
    Controls x;
    for(int i=0;i<K;++i) {
        auto [u,v,w]=words[i];
        int f=arc(u,v)+arc(v,w)+arc(w,u), b=arc(v,u)+arc(w,v)+arc(u,w);
        x[i]={(scale/6)*(f+b), (scale/6)*((f==2)+(b==2)),
              (scale/2)*(std::max(f-1,0)+std::max(b-1,0))};
    }
    return x;
}

void walk(const Controls& x,const Position& pos,int depth) {
    for(const auto& s:scores) {
        auto limit=s.rhs+depth*(std::max<Int>(0,s.mean)+s.two+s.extra);
        bool cut=true;
        for(auto& f:x) if(s.mean*f.mean+s.two*f.two+s.extra*f.extra<=limit) {cut=false;break;}
        if(cut) {++leaves;maxdepth=std::max(maxdepth,depth);return;}
    }
    if(depth>110) {std::cerr<<"independent cover incomplete\n";std::exit(2);}
    int a=-1,b=-1; double maxdist=-1;
    for(int u=N-1;u>=0;--u) for(int v=u-1;v>=0;--v) {
        double d=0;
        for(int j=0;j<N;++j) {double e=pos[u][j]-pos[v][j];d+=e*e;}
        if(d>maxdist) {maxdist=d;a=u;b=v;}
    }
    for(int side=0;side<2;++side) {
        auto child=pos;
        for(int j=0;j<N;++j) child[a][j]=(pos[a][j]+pos[b][j])/2;
        Controls next;
        for(int z=0;z<K;++z) {
            const auto& move=update[a][b][z];
            if(move.n==1) {next[z]=x[z];continue;}
            Feature sums{move.n-1,move.n-1,move.n-1};
            for(int k=0;k<move.n;++k) {
                auto& f=x[move.refs[k]];
                sums.mean+=f.mean;sums.two+=f.two;sums.extra+=f.extra;
            }
            next[z]={sums.mean/move.n,sums.two/move.n,sums.extra/move.n};
        }
        walk(next,child,depth+1);std::swap(a,b);
    }
}

int main() {
    Score row; while(std::cin>>row.mean>>row.two>>row.extra>>row.rhs) scores.push_back(row);
    if(scores.empty()) return 1;
    init();
    Position base{}; for(int i=0;i<N;++i) base[i][i]=1;
    std::vector<bool> unseen(maps,true);
    int reps=0,covered=0;
    for(int g=maps-1;g>=0;--g) if(unseen[g]) {
        std::array<int,N> p{}; for(int i=0;i<N;++i)p[i]=i;
        do {
            int h=0,ht=0;
            for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
                int ij=(g>>(N*p[i]+p[j]))%2;
                h|=ij<<(N*i+j);ht|=ij<<(N*j+i);
            }
            for(int mask:{h,ht}) if(unseen[mask]) {unseen[mask]=false;++covered;}
        } while(std::next_permutation(p.begin(),p.end()));
        walk(initial(g),base,0);++reps;
    }
    if(covered!=maps) return 2;
    std::cout<<"independent orbits "<<reps<<" labelled "<<covered<<" leaves "<<leaves
             <<" max_depth "<<maxdepth<<'\n';
}
