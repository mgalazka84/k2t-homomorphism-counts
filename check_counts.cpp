// Exhaustive comparisons on all simple labelled graphs with 0..6 vertices.
// Build: c++ -std=c++17 -O3 check_counts.cpp -o check_counts
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>
using namespace std;
using Count = int64_t;
using Matrix = vector<vector<int>>;

Matrix base(int t, int twist) {
    // Labels 0 and 1 are poles. Each other label is one spoke.
    vector<pair<int,int>> state;
    for (int i=0; i<2; ++i) for (int bits=0; bits<(1<<t); ++bits)
        if (__builtin_parity((unsigned)bits)==(i==0 ? twist : 0))
            state.emplace_back(i,bits);
    for (int j=0;j<t;++j) for (int b=0;b<=1;++b) state.emplace_back(j+2,b);
    int n=state.size();
    Matrix M(n,vector<int>(n,1));
    for (int i=0;i<n;++i) for (int j=i;j<n;++j) {
        auto [r,x]=state[i]; auto [s,y]=state[j];
        if (r==s) M[i][j]=M[j][i]=(x==y);
        else if (r<2 && s>=2) M[i][j]=M[j][i]=(((x>>(s-2))&1)==y);
    }
    return M;
}
Matrix clique(int k) {
    Matrix M(k,vector<int>(k,1));
    for (int i=0;i<k;++i) M[i][i]=0;
    return M;
}
int bit(int i,int j) {
    if (i>j) swap(i,j);
    return 1<<((j*(j-1))/2+i);
}
// For every function [n] -> V(M) record the mask of edges it can preserve.
// A superset sum turns this histogram into all hom counts simultaneously.
vector<Count> counts(int n, const Matrix& M) {
    int N=1<<(n*(n-1)/2);
    vector<Count> a(N);
    vector<int> f(n);
    auto visit=[&](auto&& rec,int i,int mask)->void{
        if (i>=n) {++a[mask];return;}
        for (int v=0;v<(int)M.size();++v) {
            f[i]=v; int b=mask;
            for (int j=0;j<i;++j) b|=M[v][f[j]]*bit(j,i);
            rec(rec,i+1,b);
        }
    };
    visit(visit,0,0);
    for (int b=1;b<N;b*=2) for (int m=0;m<N;++m)
        if (!(m&b)) a[m]+=a[m|b];
    return a;
}
// Independent minor oracle. With <=6 vertices a K2,3 or K2,4 model
// uses at most one contraction. All other operations are deletions.
bool contains(int n,int mask,int t){
    if (n<t+2) return false;
    int adj[6]={};
    for(int i=0;i<n;++i) for(int j=0;j<i;++j)
        if(mask&bit(i,j)) {adj[i]|=1<<j;adj[j]|=1<<i;}
    auto sub=[&](const int *rows, int skip){
        for(int i=0;i<n;++i) for(int j=0;j<i;++j)
            if(i!=skip && j!=skip && __builtin_popcount((unsigned)(rows[i]&rows[j]))>=t)
                return true;
        return false;
    };
    if(sub(adj,-1))return true;
    if(n==t+2)return false;
    if(n!=t+3)throw logic_error("outside oracle range");
    for(int i=0;i<n;++i) for(int j=0;j<i;++j) if(mask&bit(i,j)){
        int c[6]={};
        c[j]=(adj[i]|adj[j])&~((1<<i)|(1<<j));
        for(int k=0;k<n;++k) if(k!=i && k!=j){
            c[k]=adj[k]&~(1<<i);
            if(c[j]&(1<<k)) c[k]|=1<<j;
        }
        if(sub(c,i))return true;
    }
    return false;
}
int main(){
    cout<<"t n graphs minor_free minor_present above_color_bound\n";
    for(int t : {3,4}) for(int n=0;n<=6;++n) {
        auto a=counts(n,base(t,0)), b=counts(n,base(t,1)), p=counts(n,clique(t+1));
        int hit=0, high=0;
        for(int m=0;m<(int)a.size();++m) {
            bool h=contains(n,m,t); hit+=h; high+=(p[m]==0);
            // Product counts are exact (all values fit in signed 64 bits).
            Count u=a[m]*p[m],v=b[m]*p[m];
            if(a[m]<=0 || a[m]<b[m] || (a[m]>b[m])!=h ||
               ((u==v && u>0) != !h) || ((u>v)!=(h && p[m]>0))) {
                cerr<<"Mismatch t="<<t<<" n="<<n<<" mask="<<m<<"\n";
                return 1;
            }
        }
        cout<<t<<" "<<n<<" "<<a.size()<<" "<<a.size()-hit<<" "<<hit<<" "<<high<<endl;
    }
    for (int t : {3,4,5,6,7,8}) {
        // Direct common-neighbour formula for hom(K_{2,t},U_i).
        auto hom=[&](int twist) {
            auto M=base(t,twist);
            __int128 s=0;
            for (auto& x : M) for(auto& y : M) {
                int c=0;
                for (int j=0;j<(int)x.size();++j) c+=x[j]*y[j];
                __int128 v=1;
                for(int i=0;i<t;++i)v*=c;
                s+=v;
            }
            return s;
        };
        // Use 128-bit total for large t to prevent overflow.
        auto gap=hom(0)-hom(1);
        Count expected=1LL<<t;
        for(int i=2;i<=t;++i)expected*=i;
        if(gap!=expected) throw logic_error("gap");
        cout<<"t="<<t<<" gap on K2,t before colour product = "<<(long long)gap<<"\n";
    }
}
