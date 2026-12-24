#include "allocation.hpp"
using namespace ac;
struct Mode {
    int b=0,m=0,c=0;I cost=inf;
};
struct P {
    int n,k,w,B;I bound;Alloc a;
    P(int n,int k,int w,int B,I bound):n(n),k(k),w(w),B(B),bound(bound),a(n,k,w){}
    void run(){
        int Q=B*w+1,N=B*n;
        vector<vector<I>>dp(Q+1,vector<I>(N+1,inf));
        fill(dp[0].begin(),dp[0].end(),0);
        for(int s=k;s>0;s--){
            for(int q=1;q<=min(s,Q)&&a.C[s][q]<bound;q++){
                I c=a.C[s][q];
                for(int t=q;t<=Q;t++){
                    const I* src=dp[t-q].data();I*dst=dp[t].data();
                    for(int z=s+t-q;z<=N;z++)dst[z]=min(dst[z],src[z-s]+c);
                }
            }
        }
        Mode top,one;
        for(int b=1;b<=B;b++)for(int e=1;e<=b;e++){
            int cap=b*n-e*(k+1);
            if(cap<0)break;
            for(int h=e;h<=min(k*e/2,b*w/2+e);h++){
                int x=h/e,y=h%e;
                if(2*(x+(y>0))>k+1)break;
                I ev=clamp_cost(Wide(e-y)*a.C[k][2*x-1]+Wide(y)*a.C[k][min(k+1,2*x+1)]);
                I c=dp[max(0,b*w+1-2*h)][cap]+ev;
                if(e==1&&c<one.cost)one={b,e,h,c};
                if(c<top.cost)top={b,e,h,c};
            }
        }
        cout<<n<<" "<<k<<" "<<w<<" "<<bound<<" "<<min(bound,one.cost)<<" "<<min(bound,top.cost)<<" "<<top.b<<" "<<top.m<<" "<<top.c<<endl;
    }
};
int main(int argc,char**argv){
    int n,k,w;I ub;int b=argc>1?atoi(argv[1]):7;
    while(cin>>n>>k>>w>>ub)P(n,k,w,b,ub).run();
}
