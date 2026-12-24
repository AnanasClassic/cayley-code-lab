#include "allocation.hpp"
#include <tuple>
namespace probe {
using namespace ac;
struct WItem{int h,l,s,q;I cost;};
void test(int n,int k,int w,I upper,int b,int a=1){
    int Q=w*b+1,N=n*b;
    vector<vector<WItem>> opt(Q+1,vector<WItem>(b*k+1,WItem{0,0,0,0,inf}));
    vector<vector<I>> bin(k+1,vector<I>(k+1));
    for(int i=0;i<=k;i++){
        bin[i][0]=1;
        for(int j=1;j<=i;j++)bin[i][j]=min(inf,bin[i-1][j-1]+bin[i-1][j]);
    }
    for(int h=0;h<=k;h++)for(int l=max(0,k-h-60);l<=k-h;l++){
        I free=I(1)<<(k-l-h);if(free>upper)continue;
        int s=b*h+a*l;
        I cost=free-1;
        for(int q=1;q<=min(Q,s)&&cost<upper;q++){
            if(q>1){
                int j=0;
                for(;j<=min(h,(q-1)/b);j++){
                    if((q-1-b*j)%a)continue;
                    int t=(q-1-b*j)/a;
                    if(t>l)continue;
                    I v=clamp_cost(Wide(bin[h][j])*bin[l][t]);
                    cost=clamp_cost(cost+Wide(v)*free);
                    if(cost>=upper)break;
                }
            }
            if(opt[q][s].cost>cost)opt[q][s]={h,l,s,q,cost};
        }
    }
    vector<WItem> types;vector<I> last(b*k+1,inf);
    for(int q=Q;q>=1;q--){
        I m=upper;
        for(int i=1;i<=k*b;i++){
            WItem u=opt[q][i];
            m=min(m,last[i]);
            if(u.cost<m){types.push_back(u);last[i]=m=u.cost;}
        }
    }
    vector<vector<I>>dp(Q+1,vector<I>(N+1,inf));
    vector<vector<int>>ix(Q+1,vector<int>(N+1));
    fill(dp[0].begin(),dp[0].end(),0);
    for(int z=1;z<=Q;z++)for(int j=0;j<int(types.size());j++){
        auto u=types[j];
        int prev=max(0,z-u.q);if(prev==0&&u.q>z+b)continue;
        for(int m=u.s;m<=N;m++){
            I v=dp[prev][m-u.s]+u.cost;
            if(v<dp[z][m]){dp[z][m]=v;ix[z][m]=j;}
        }
    }
    cout<<n<<" "<<k<<" "<<w<<" "<<upper<<" "<<min(upper,dp[Q][N]);
    if(dp[Q][N]<upper){
        int total=0,lmax=0,sl=0;
        for(int z=Q,m=N;z>0;){
            auto u=types[ix[z][m]];
            total+=u.h;lmax=max(lmax,u.l);sl+=u.l;
            cout<<" "<<u.h<<","<<u.l<<","<<u.q;
            z-=u.q;m-=u.s;
        }
        cout<<" "<<n-total-lmax<<","<<(n-total)*(b/a)-sl;
    }
    cout<<"\n";
}
}
int main(int argc,char**argv){
    int n,k,w;int64_t ub;
    int b=argc>1?atoi(argv[1]):2;
    int a=argc>2?atoi(argv[2]):1;
    while(cin>>n>>k>>w>>ub)probe::test(n,k,w,ub,b,a);
}
