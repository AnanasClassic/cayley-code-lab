#include "allocation.hpp"
using namespace ac;
struct Group{
    int n,k,w,B;I bound;
    Alloc a;
    struct Step{int z,q,b; I cost;};
    Group(int n,int k,int w,int B,I bound):n(n),k(k),w(w),B(B),bound(bound),a(n,k,w){}
    void run(){
        int Q=B*w+1,N=B*n;
        vector<Item> options;
        for(int s=k;s>0;s--)
          for(int q=1;q<=min(s,Q)&&a.C[s][q]<bound;q++)options.push_back({s,q,a.C[s][q]});
        vector<vector<I>>dp(Q+1,vector<I>(N+1,inf));
        vector<vector<I>>best(w+2,vector<I>(n+1,inf));
        vector<vector<int>>ix(w+2,vector<int>(n+1));
        fill(dp[0].begin(),dp[0].end(),0);
        // Iterate sizes in ascending order to enforce max(s_i) <= block length.
        for(int s=1;s<=k;s++){
            for(int q=1;q<=min(s,Q)&&a.C[s][q]<bound;q++){
                I c=a.C[s][q];
                for(int t=q;t<=Q;t++){
                    const I* src=dp[t-q].data();I*dst=dp[t].data();
                    for(int z=s+t-q;z<=N;z++)dst[z]=min(dst[z],src[z-s]+c);
                }
            }
            int ub=s==k?n:s;
            for(int l=s;l<=ub;l++)for(int j=1;j<=w+1;j++)for(int b=1;b<=B;b++){
                I c=dp[(j-1)*b+1][b*l];
                if(c<best[j][l]){ix[j][l]=b;best[j][l]=c;}
            }
        }
        I pure=best[w+1][n];
        for(int j=1;j<=w+1;j++){
            for(int l=j;l<=n;l++){
                for(int q=1;q<=j/2;q++)for(int z=q;z<=l-j+q;z++){
                    I v=best[q][z]+best[j-q][l-z];
                    if(v<best[j][l]){best[j][l]=v;ix[j][l]=-((q<<16)+z);}
                }
            }
        }
        cout<<n<<" "<<k<<" "<<w<<" "<<bound<<" "<<min(bound,pure)<<" "<<min(bound,best[w+1][n]);
        if(best[w+1][n]<bound)trace(ix,n,w+1);
        cout<<endl;
    }
    void trace(vector<vector<int>>&ix,int l,int t){
        int i=ix[t][l];
        if(i>0){cout<<" "<<l<<","<<t<<","<<i;return;}
        int z=(-i)&65535,q=(-i)>>16;
        trace(ix,z,q);trace(ix,l-z,t-q);
    }
};
int main(int argc,char**argv){
    int n,k,w;I ub;int b=argc>1?atoi(argv[1]):7;
    while(cin>>n>>k>>w>>ub)Group(n,k,w,b,ub).run();
}
