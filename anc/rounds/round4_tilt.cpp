// Enumerate all binary triangle anchors. Floating arithmetic proposes slopes only.
// Run through round4_certificate.py for exact algebraic endpoint validation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
using I=int64_t;
using Wide=__int128_t;
using Mass=array<I,3>;
using Triangle=array<Mass,3>;
using Plane=array<I,3>;
using Vec=array<double,3>;
constexpr I G=1<<18, Q=G*G, P=8192, D=10000000, B=64*P;
struct End { I r,t; };
struct Point { I u,v,w,c; };
struct Cut { Vec a; double b; };
struct Counts { I leaves=0,extra_leaves=0,proposals=0; };
double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}

// Find the least-norm feasible point of a small polyhedron on an affine flat.
// All failures, singularities and tolerances here merely suppress a candidate.
bool project(const vector<Cut>& cuts,int n,Vec base,array<Vec,3> normals,int dim,Vec& p){
    p=base;
    for(int i=0;i<n;i++){
        auto [a,b]=cuts[i];
        if(dot(a,p)<=b+1e-12) continue;
        if(dim==3) return false;
        Vec v=a;
        for(int j=0;j<dim;j++){
            double z=dot(v,normals[j]);
            for(int m=0;m<3;m++) v[m]-=z*normals[j][m];
        }
        double d=dot(v,v);
        if(d<1e-20) return false;
        Vec next=base;
        for(int m=0;m<3;m++){
            next[m]+=(b-dot(a,base))*v[m]/d;
            normals[dim][m]=v[m]/sqrt(d);
        }
        if(!project(cuts,i,next,normals,dim+1,p)) return false;
    }
    return true;
}
bool quantize(Vec p,Plane& slope){
    for(int j=0;j<3;j++){
        if(!isfinite(p[j]) || abs(p[j])>64) return false;
        slope[j]=llround(P*p[j]);
        if(slope[j]<-B || slope[j]>B) return false;
    }
    return true;
}
struct Checker{
    int k,triple_weight,mask;
    array<End,2> ends;
    vector<Plane> cache;
    Counts count;
    mt19937 rng{123};
    bool valid(const vector<Point>& data,Plane p){
        for(I v:p) if(v < -B || v > B) throw runtime_error("slope range");
        I total=p[0]+p[1]+p[2],slack=numeric_limits<I>::max();
        for(auto a:data)
            slack=min(slack,P*a.c-p[0]*a.u-p[1]*a.v-p[2]*a.w);
        for(auto e:ends)
            if(Wide(D)*slack+Wide(Q)*(Wide(e.r)*total-Wide(P)*e.t)<=0) return false;
        return true;
    }
    bool propose(const vector<Point>& data,Plane& out){
        Vec p{};
        vector<Cut> cuts;
        for(int it=0;it<55;it++){
            if(it && quantize(p,out) && valid(data,out)) return true;
            // Add the most violated constraint of the finite corner relaxation.
            double sum=p[0]+p[1]+p[2], value=1e100;
            End e=ends[0];
            if(ends[1].r*sum-ends[1].t < e.r*sum-e.t) e=ends[1];
            Point worst{};
            for(auto a:data){
                double v=a.c-p[0]*a.u-p[1]*a.v-p[2]*a.w;
                if(v<value){value=v;worst=a;}
            }
            double r=double(e.r)/D, t=double(e.t)/D;
            cuts.push_back({{worst.u/double(Q)-r,worst.v/double(Q)-r,
                             worst.w/double(Q)-r},worst.c/double(Q)-t-0.00015});
            shuffle(cuts.begin(),cuts.end(),rng);
            if(!project(cuts,int(cuts.size()),{},{},0,p)) return false;
        }
        return false;
    }
    void cell(Triangle x,Triangle y,int depth){
        I wmin=Q,wmax=0;
        array<array<I,9>,9> joint{};
        array<I,9> ww{};
        for(int i=0;i<3;i++) for(int j=0;j<3;j++){
            int s=3*i+j;
            for(int a=0;a<3;a++) for(int b=0;b<3;b++){
                I h=x[i][a]*y[j][b];
                joint[s][3*a+b]=h;
                if(mask & (1<<(3*a+b))) ww[s]+=h;
            }
            wmin=min(wmin,ww[s]); wmax=max(wmax,ww[s]);
        }
        if(Wide(D)*wmax<Wide(Q)*ends[0].r || Wide(D)*wmin>Wide(Q)*ends[1].r){
            count.leaves++;return;
        }
        vector<Point> data;
        data.reserve(576);
        for(int i=0;i<3;i++) for(int j=0;j<3;j++){
            Mass a=x[i], b=y[j];
            auto h=joint[3*i+j];
            I u[8]{},v[8]{},uw[8]{},vw[8]{};
            for(int s=0;s<8;s++) for(int a0=0;a0<3;a0++) if(s&(1<<a0)){
                u[s]+=a[a0];v[s]+=b[a0];
                for(int b0=0;b0<3;b0++){
                    if(mask&(1<<(3*a0+b0))) uw[s]+=h[3*a0+b0];
                    if(mask&(1<<(3*b0+a0))) vw[s]+=h[3*b0+a0];
                }
            }
            for(int s=0;s<8;s++) for(int t=0;t<8;t++){
                I triple=0;
                for(int a0=0;a0<3;a0++) if(s&(1<<a0))
                    for(int b0=0;b0<3;b0++) if((t&(1<<b0))&&(mask&(1<<(3*a0+b0))))
                        triple+=h[3*a0+b0];
                I majority=u[s]*v[t]+uw[s]+vw[t]-2*triple;
                data.push_back({u[s]*G,v[t]*G,ww[3*i+j],k*majority+triple_weight*triple});
            }
        }
        for(auto p:cache) if(valid(data,p)){ count.leaves++;return; }
        Plane found;
        count.proposals++;
        if(propose(data,found)){
            cache.insert(cache.begin(),found);
            if(cache.size()>16) cache.pop_back();
            count.leaves++;return;
        }
        // A singleton face is encoded by three equal vertices, a segment by
        // two equal vertices. Split the larger diameter to avoid repeated faces.
        auto width=[](Triangle t){
            I w=0;
            for(int j=0;j<3;j++) for(int m=0;m<3;m++)
                w=max<I>(w,abs(t[j][m]-t[(j+1)%3][m]));
            return w;
        };
        bool split_y=width(y)>width(x);
        auto tri=split_y?y:x;
        if(depth>=36 || width(tri)<=1) throw runtime_error("unresolved cell for anchor "+to_string(mask));
        Triangle mid{};
        for(int j=0;j<3;j++) for(int m=0;m<3;m++){
            I s=tri[j][m]+tri[(j+1)%3][m];
            if(s%2) throw runtime_error("nonintegral midpoint");
            mid[j][m]=s/2;
        }
        if(tri[1]==tri[2]){
            auto middle=mid[0];
            for(auto child : {Triangle{tri[0],middle,middle}, Triangle{tri[1],middle,middle}}){
                if(split_y) cell(x,child,depth+1); else cell(child,y,depth+1);
            }
            count.extra_leaves++;
            return;
        }
        count.extra_leaves+=3;
        for(int j=0;j<4;j++){
            Triangle child= j==3 ? mid : Triangle{tri[j],mid[j],mid[(j+2)%3]};
            if(split_y) cell(x,child,depth+1); else cell(child,y,depth+1);
        }
    }
};
int main(int argc,char** argv){
    if(argc!=7 && argc!=8) return 2;
    int k=stoi(argv[1]), weight=stoi(argv[2]);
    array<End,2> ends={End{stoll(argv[3]),stoll(argv[4])},End{stoll(argv[5]),stoll(argv[6])}};
    if(weight<0 || weight>1 || k<1 || k>32 || ends[0].r>ends[1].r) return 2;
    for(auto e:ends) if(e.r<0||e.r>D||e.t<0||e.t>33*D) return 2;
    static_assert(Wide(Q)*(3*B+33*P)<numeric_limits<I>::max());
    Triangle root={Mass{G,0,0},Mass{0,G,0},Mass{0,0,G}};
    array<bool,512> seen{};
    int orbits=0,covered=0;
    I leaves=0, proposals=0;
    for(int mask=0;mask<512;mask++) if(!seen[mask]){
        orbits++;
        array<int,3> p={0,1,2};
        do{
            array<int,3> q={0,1,2};
            do{
                int m=0,t=0;
                for(int i=0;i<3;i++) for(int j=0;j<3;j++) if(mask&(1<<(3*p[i]+q[j]))){
                    m|=1<<(3*i+j); t|=1<<(3*j+i);
                }
                seen[m]=seen[t]=true;
            }while(next_permutation(q.begin(),q.end()));
        }while(next_permutation(p.begin(),p.end()));
        if(argc==8 && mask!=stoi(argv[7])) continue;
        auto face=[&](bool transpose){
            vector<int> signatures;
            Triangle f{};
            for(int i=0;i<3;i++){
                int v=0;
                for(int j=0;j<3;j++) v|=((mask>>(transpose?3*j+i:3*i+j))&1)<<j;
                if(find(signatures.begin(),signatures.end(),v)==signatures.end()){
                    f[signatures.size()]=root[i];
                    signatures.push_back(v);
                }
            }
            for(int j=int(signatures.size());j<3;j++) f[j]=f[j-1];
            return f;
        };
        Checker c{k,weight,mask,ends}; c.cell(face(false),face(true),0);
        if(c.count.leaves!=1+c.count.extra_leaves) return 3;
        leaves+=c.count.leaves; proposals+=c.count.proposals; covered++;
        cout<<"anchor "<<mask<<" leaves "<<c.count.leaves<<" proposals "<<c.count.proposals<<endl;
    }
    if(orbits!=26 || count(seen.begin(),seen.end(),true)!=512 ||
       covered!=(argc==8?1:26)) return 4;
    cout<<"PASS "<<covered<<" anchors "<<leaves<<" leaves "<<proposals<<" proposals"<<endl;
}
