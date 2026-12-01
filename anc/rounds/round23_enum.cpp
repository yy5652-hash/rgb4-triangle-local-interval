// Exhaust all bounded-type cyclic tables. Subdivision certificates contain only splits and score indices.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using I = int64_t;
#ifndef TYPES
#define TYPES 4
#endif
constexpr int n=TYPES, terms=n*(n+1)*(n+2)/6, graph_count=1<<(n*n);
static_assert(n==4 || n==5);
constexpr I scale = 180000000000000LL;
using Triple = std::array<int,3>;
using Value = std::array<I,3>;
using Net = std::array<Value,terms>;
using Vertices = std::array<std::array<double,n>,n>;
struct Row { I a,b,c,bound; };
struct Blend { int count, index[4], weight[4]; };
std::vector<Row> rows;
std::vector<Triple> words;
int index_of[n][n][n], max_depth=0;
Blend blends[n][n][terms];
uint64_t leaves=0, nodes=0;
bool emit=false;

void prepare() {
    for (int i=0; i<n; ++i) for (int j=i; j<n; ++j) for (int k=j; k<n; ++k) {
        index_of[i][j][k]=words.size(); words.push_back({i,j,k});
    }
    for (int a=0;a<n;++a) for (int b=0;b<n;++b) for (int z=0;z<terms;++z) {
        auto& rule=blends[a][b][z];
        int count=std::count(words[z].begin(),words[z].end(),a);
        rule.count=count;
        int binomial=1;
        for (int h=0;h<=count;++h) {
            auto w=words[z]; int left=h;
            for(auto& entry:w) if(entry==a && left>0) {entry=b; --left;}
            std::sort(w.begin(),w.end());
            rule.index[h]=index_of[w[0]][w[1]][w[2]]; rule.weight[h]=binomial;
            binomial=binomial*(count-h)/(h+1);
        }
    }
}

Net root(int graph) {
    Net v{};
    for (int z=0;z<terms;++z) {
        Triple perm={0,1,2};
        do {
            int sum=0;
            for(int h=0;h<3;++h)
                sum+=(graph>>(n*words[z][perm[h]]+words[z][perm[(h+1)%3]]))&1;
            v[z][0]+=sum*(scale/18); v[z][1]+=(sum==2)*(scale/18);
            v[z][2]+=std::max(0,sum-1)*(scale/6);
        } while(std::next_permutation(perm.begin(),perm.end()));
    }
    return v;
}

Net split(const Net& old,int a,int b) {
    Net next;
    for(int z=0;z<terms;++z) {
        const auto& rule=blends[a][b][z];
        for(int h=0;h<3;++h) {
            I total=0;
            for(int t=0;t<=rule.count;++t) total+=old[rule.index[t]][h]*rule.weight[t];
            next[z][h]=total>>rule.count;
        }
    }
    return next;
}

void prove(const Net& v,const Vertices& points,int depth,int graph) {
    ++nodes;
    for(size_t t=0;t<rows.size();++t) {
        const auto& [a,b,c,bound]=rows[t];
        // Entries were rounded down. After 'depth' splits each true entry is
        // between its stored value and that value + depth, in fixed-point units.
        I threshold=bound+std::max<I>(0,-a)*depth;
        bool ok=true;
        for(const auto& val:v) {
            if(a*val[0]+b*val[1]+c*val[2]<=threshold) {ok=false; break;}
        }
        if(ok) {
            ++leaves; max_depth=std::max(max_depth,depth);
            if(emit) std::cout<<'L'<<t<<'\n';
            return;
        }
    }
    if(depth>=115) {
        std::cerr<<"unresolved graph "<<graph<<" depth "<<depth<<" simplex";
        for(auto& p:points) {std::cerr<<" [";for(double x:p) std::cerr<<x<<' ';std::cerr<<']';}
        std::cerr<<'\n'; std::exit(2);
    }
    int a=0,b=1; double largest=-1;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
        double dist=0;
        for(int k=0;k<n;++k) {auto d=points[i][k]-points[j][k];dist+=d*d;}
        if(dist>largest) {largest=dist;a=i;b=j;}
    }
    if(emit) std::cout<<'S'<<a<<b<<'\n';
    auto first=points,second=points;
    for(int k=0;k<n;++k) first[a][k]=second[b][k]=(points[a][k]+points[b][k])*0.5;
    prove(split(v,a,b),first,depth+1,graph); prove(split(v,b,a),second,depth+1,graph);
}

int main(int argc,char** argv) {
    emit=argc>1 && std::string(argv[1])=="--stream";
    std::ios::sync_with_stdio(false);
    Row row;
    while(std::cin>>row.a>>row.b>>row.c>>row.bound) rows.push_back(row);
    if(rows.empty()) return 1;
    prepare();
    std::vector<bool> seen(graph_count);
    Vertices unit{};
    for(int i=0;i<n;++i) unit[i][i]=1;
    int graphs=0;
    for(int graph=0;graph<graph_count;++graph) if(!seen[graph]) {
        std::array<int,n> p; for(int i=0;i<n;++i) p[i]=i;
        do {
            int direct=0, reverse=0;
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) if(graph & (1<<(n*i+j))) {
                direct|=1<<(n*p[i]+p[j]); reverse|=1<<(n*p[j]+p[i]);
            }
            seen[direct]=seen[reverse]=true;
        } while(std::next_permutation(p.begin(),p.end()));
        if(emit) std::cout<<'G'<<graph<<'\n';
        prove(root(graph),unit,0,graph); ++graphs;
    }
    std::cerr<<"graphs "<<graphs<<" labelled "<<graph_count<<" nodes "<<nodes<<" leaves "<<leaves
             <<" max_depth "<<max_depth<<'\n';
}
