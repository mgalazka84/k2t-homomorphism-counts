// Independent finite check. C++17. No function of the original checker is used.
// A graph on n <= 6 is represented by the bits of a lower triangular matrix.
#include <cstdint>
#include <vector>
#include <iostream>
#include <string>
#include <algorithm>
#include <numeric>
#include <stdexcept>
using namespace std;
using B=uint64_t;
using Count=uint64_t;
int pop(B x){return __builtin_popcountll(x);}
int low(B x){return __builtin_ctzll(x);}
void check(bool ok,string why){if(!ok)throw runtime_error(why);}
int ix(int a,int b){if(a<b) swap(a,b);return a*(a-1)/2+b;}
int ed(int a,int b){return 1<<ix(a,b);}
struct G{
    int n,mask; vector<B> adj;
    G(int k,int m):n(k),mask(m),adj(n,0){
        for(int i=0;i<n;i++)for(int j=0;j<i;j++) if(m&ed(i,j)){
            adj[i]|=B(1)<<j;adj[j]|=B(1)<<i;
        }
    }
    int remap(const vector<int>& p)const{
        int r=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++) if((mask&ed(i,j))&&p[i]!=p[j]&&p[i]>=0&&p[j]>=0)
            r|=ed(p[i],p[j]);
        return r;
    }
    // delete vertex v or contract v into u, then relabel
    int drop(int v,int u=-1)const{
        vector<int> p(n); for(int i=0;i<n;i++)p[i]=i-(i>v);
        p[v]=u<0?-1:p[u];return remap(p);
    }
    bool connected()const{
        if(n==0)return false;
        B seen=1,front=1;
        while(front){int v=low(front);front&=front-1;front|=adj[v]&~seen;seen|=adj[v];}
        return pop(seen)==n;
    }
};
const int N=6;
vector<vector<G>> reps(N+1);
vector<vector<int>> orbit(N+1);
void prepare(){
    const int ref[]={1,1,2,4,11,34,156};
    for(int n=0;n<=N;n++){
        int M=1<<(n*(n-1)/2);
        orbit[n].assign(M,-1);
        vector<int> p(n);iota(p.begin(),p.end(),0);
        for(int m=0;m<M;m++)if(orbit[n][m]<0){
            G x(n,m);int id=int(reps[n].size());
            do{orbit[n][x.remap(p)]=id;}while(next_permutation(p.begin(),p.end()));
            reps[n].push_back(x);
        }
        check(int(reps[n].size())==ref[n],"orbits");
    }
}
using Target=vector<B>;
Target states(const G& h,int r,int twist,bool old=false){
    // A local vector is encoded by a subset of neighbours of the label.
    vector<pair<int,B>> V;
    for(int i=0;i<h.n;i++)for(B m=0;m<(B(1)<<h.n);m++)
        if((m&~h.adj[i])==0 && (pop(m)%2)==(r==i?twist:0))V.emplace_back(i,m);
    check(V.size()<64,"target too large");
    Target T(V.size(),0);
    for(int i=0;i<int(V.size());i++)for(int j=0;j<int(V.size());j++){
        auto [a,u]=V[i];auto [b,v]=V[j];
        bool linked=a==b ? (old || u==v) :
            !(h.adj[a]&(B(1)<<b)) || (((u>>b)&1)==((v>>a)&1));
        if(linked)T[i]|=B(1)<<j;
    }
    return T;
}
Target disjoint(Target a,const Target& b){
    check(a.size()+b.size()<64,"large union");
    size_t k=a.size();for(auto row:b)a.push_back(row<<k);return a;
}
Target product(const Target& a,int q){
    int n=int(a.size())*q;check(n<64,"large product");Target p(n,0);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        if(i%q!=j%q && ((a[i/q]>>(j/q))&1))p[i]|=B(1)<<j;
    return p;
}
// Direct count into a FULL target by recursive choices and intersection of
// neighbour lists. No zeta transform, matrix over F2 or decomposition of X.
Count hom(const G& x,const Target& T){
    int a[N]={},order[N]={},before[N]={};bool tail[N]={};
    int seen=0;
    for(int k=0;k<x.n;k++){
        int idx=-1,best=-1;
        for(int v=0;v<x.n;v++)if(!(seen&(1<<v))){
            int score=10*pop(x.adj[v]&seen)+pop(x.adj[v]);
            if(score>best){best=score;idx=v;}
        }
        order[k]=idx;before[k]=x.adj[idx]&seen;seen|=1<<idx;
        tail[k]=!(x.adj[idx]&~B(seen));
    }
    auto go=[&](auto&& rec,int k)->Count{
        if(k==x.n)return 1;
        B choices=(B(1)<<T.size())-1;
        for(int m=before[k];m;m&=m-1)choices&=T[a[low(m)]];
        if(!choices)return 0;
        // If no future neighbour remains, every choice has the same count.
        if(tail[k])return pop(choices)*rec(rec,k+1);
        Count sum=0;
        for(;choices;choices&=choices-1){a[order[k]]=low(choices);sum+=rec(rec,k+1);}
        return sum;
    };return go(go,0);
}
// Pure definition: find an oddomorphism from the whole graph x to h.
bool odd(const G& x,const G& h){
    if(x.n<h.n||pop(x.mask)<pop(h.mask))return false;
    vector<int> f(x.n,0);
    auto go=[&](auto&& rec,int k,int seen)->bool{
        if(h.n-pop(seen)>x.n-k)return false;
        if(k<x.n){
            for(int z=0;z<h.n;z++){
                bool ok=true;
                for(int j=0;j<k;j++)if((x.adj[k]&(1<<j))&&!(h.adj[z]&(1<<f[j]))){ok=false;break;}
                if(ok){f[k]=z;if(rec(rec,k+1,seen|(1<<z)))return true;}
            }return false;
        }
        int parity=0;
        for(int v=0;v<x.n;v++){
            B pattern=0;
            for(B m=x.adj[v];m;m&=m-1)pattern^=B(1)<<f[low(m)];
            if(pattern==h.adj[f[v]])parity^=1<<f[v];
            else if(pattern!=0)return false;
        }
        return parity==(1<<h.n)-1;
    };return go(go,0,0);
}
using Table=vector<vector<int>>;
// Minimum number of edge contractions leading to a minor satisfying goal.
// One step deletes a vertex, deletes an edge, or contracts an edge.
// The canonical representative after an edge deletion has smaller mask.
const int INF=99;
template<class F>Table minors(F goal){
    Table d(N+1);
    for(int n=0;n<=N;n++)for(auto& x:reps[n]){
        int r=goal(x)?0:INF;
        for(int i=0;i<n;i++){
            r=min(r,d[n-1].at(orbit[n-1][x.drop(i)]));
            for(int j=0;j<i;j++)if(x.mask&ed(i,j)){
                r=min(r,d[n].at(orbit[n][x.mask^ed(i,j)]));
                r=min(r,1+d[n-1].at(orbit[n-1][x.drop(i,j)]));
            }
        }
        d[n].push_back(r);
    }
    return d;
}
void test4(const G& h,const string& label){
    auto oracle=minors([&](const G& x){return odd(x,h);});
    auto ordinary=minors([&](const G& x){return x.n==h.n && orbit[h.n][h.mask]==orbit[h.n][x.mask];});
    int count=0,hits=0,needs=0,maximum=0,mismatch=0;
    for(int n=0;n<=N;n++)for(auto& x:reps[n]){
        int i=orbit[n][x.mask],p=oracle[n][i];
        hits+=(p<INF);needs+=(p>0&&p<INF);
        if(p<INF)maximum=max(maximum,p);
        mismatch+=((ordinary[n][i]<INF)!=(p<INF));
        Count u=hom(x,states(h,0,0));
        for(int r=0;r<h.n;r++){
            Count v=hom(x,states(h,r,1));count++;
            check(v>0 && u>=v && ((u>v)==(p<INF)),label+" Thm4 mask "+to_string(x.mask));
        }
    }
    cout<<label<<" "<<h.n<<" "<<count<<" "<<hits<<" "<<needs<<" "<<maximum<<" "<<mismatch<<"\n";
}
bool linear(const G& x){
    int parent[N];iota(parent,parent+x.n,0);
    auto root=[&](int v){while(v!=parent[v])v=parent[v];return v;};
    for(int i=0;i<x.n;i++){
        if(pop(x.adj[i])>2)return false;
        for(int j=0;j<i;j++)if(x.mask&ed(i,j)){
            int a=root(i),b=root(j);
            if(a==b)return false;
            parent[a]=b;
        }
    }
    return true;
}
void test6(const Target& a,const Target& b,bool lf){
    int yes=0,no=0,zero=0;
    for(int n=0;n<=N;n++)for(auto& x:reps[n]){
        auto u=hom(x,a),v=hom(x,b);
        bool inside=lf?linear(x):!x.mask;
        check(u>=v && ((u==v&&v>0)==inside),"Thm6");
        if(u==0)zero++;else if(u==v)yes++;else no++;
    }
    cout<<(lf?"linear_forests":"edgeless")<<" target_order="<<a.size()<<" accepted="<<yes
        <<" strict="<<no<<" double_zero="<<zero<<"\n";
}
int main(){
    prepare();cout<<"Thm4: H labels roots_x_inputs strict_X requires_contraction_X max_min_contractions ordinary_minor_disagreements_X\n";
    int tot=0,bases=0;
    for(int n=2;n<=4;n++)for(auto& h:reps[n])if(h.connected()){
        test4(h,"n"+to_string(n)+"_mask"+to_string(h.mask));bases++;tot+=n;
    }
    for(int t:{3,4}){
        int m=0;for(int i=2;i<2+t;i++)m|=ed(0,i)|ed(1,i);
        test4(G(t+2,m),"K2,"+to_string(t));bases++;tot+=t+2;
    }
    int m=0;for(int i=3;i<6;i++)for(int j=0;j<3;j++)m|=ed(i,j);
    test4(G(6,m),"K3,3");test4(G(5,1023),"K5");bases+=2;tot+=11;
    cout<<"bases="<<bases<<" roots="<<tot<<" total="<<tot*209<<"\n";
    G tri(3,7),claw(4,ed(0,1)|ed(0,2)|ed(0,3)),cycle(4,ed(0,1)|ed(1,2)|ed(2,3)|ed(3,0)),e(2,1);
    auto full=[&](int b){return disjoint(product(states(tri,0,b),2),product(states(claw,0,b),2));};
    test6(full(0),full(1),true);test6(product(states(e,0,0),1),product(states(e,0,1),1),false);
    for(bool old:{false,true}){
        cout<<"H=K3 X=C4 complete_fibre="<<old;
        for(int b:{0,1})cout<<" hom"<<b<<"="<<hom(cycle,states(tri,0,b,old));
        cout<<"\n";
    }
    cout<<"OK\n";
}
