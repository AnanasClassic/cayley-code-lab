// Search for a failure of a derivative implication, keeping a above its nominal mean.
// Any output must be independently re-enumerated before use.
#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <map>
#include <array>
#include <set>
#include <numeric>
using namespace std;
using U=uint32_t;
int pc(U v){return __builtin_popcount(v);}
struct Small{
    int n,m,J,L,d,r;U all;
    U H[32]{},V[32]{},b[32]{},inc[32][32]{};
    unsigned hits[32][32]{},sums[32][32]{};
    long long total=0,sum=0;
    vector<U> words;
    bool setup(int a,int g,int l,mt19937& rng,int s){
        n=a;J=g;L=l;m=a*g/l;
        all=(1u<<n)-1;
        if(s==1){
            if(n%L)return false;
            for(int j=0;j<J;j++){
                int order[32];iota(order,order+n,0);shuffle(order,order+n,rng);
                for(int i=0;i<n;i++)H[j*(n/L)+i/L]|=1u<<order[i];
            }
        }else{
            for(int i=0;i<m;i++)for(int j=0;j<L;j++)H[i]|=1u<<((i*L+j)%n);
            for(int t=0;t<60*n;t++){
                int i=rng()%m,j=rng()%m;if(i==j)continue;
                U A=H[i]&~H[j],B=H[j]&~H[i];if(!A||!B)continue;
                auto pick=[&](U x){int k=rng()%pc(x);while(k--)x&=x-1;return x&-x;};
                U z=pick(A)|pick(B);H[i]^=z;H[j]^=z;
            }
        }
        for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(H[j]>>i&1)V[i]|=1u<<j;
        set<U> seen;
        for(int i=0;i<n;i++){
            if(!seen.insert(V[i]).second)return false;
            U x=V[i];
            for(int j=0;j<i;j++)inc[i][j]=pc(V[i]&V[j]);
            while(x){
                int y=__builtin_ctz(x);
                if(!b[y]){b[y]=x;break;}x^=b[y];
            }
        }
        r=0;for(U x:b)if(x)r++;
        if(r>=n-1)return false;
        fill(b,b+32,0);
        // Systematic nullspace.
        U rows[32];copy(H,H+m,rows);vector<U> piv,free;
        for(int i=0;i<n;i++){
            int t=piv.size(),j=t;
            while(j<m&&!(rows[j]>>i&1))j++;
            if(j==m){free.push_back(i);continue;}
            swap(rows[t],rows[j]);piv.push_back(i);
            for(int l=0;l<m;l++)if(l!=t&&(rows[l]>>i&1))rows[l]^=rows[t];
        }
        vector<U> gen;
        for(int i:free){
            U x=1u<<i;
            for(int t=0;t<r;t++)if(rows[t]>>i&1)x|=1u<<piv[t];
            gen.push_back(x);
        }
        d=n+1;U v=0;
        for(int i=1;i<(1<<(n-r));i++){
            v^=gen[__builtin_ctz(i)];int w=pc(v);
            if(w<d){words.clear();d=w;}
            if(w==d)words.push_back(v);
        }
        return words.size()<=32;
    }
    int phi(U x){
        int q=0;
        for(int i=0;i<m;i++){int u=pc(H[i]&x);q+=u*(u-1)/2;}
        return q;
    }
    void dfs(int p,int left,U subset,int cost){
        if(!left){
            total++;sum+=cost;
            for(int j=0;j<int(words.size());j++){
                int e=pc(words[j]&subset);
                ++hits[j][e];sums[j][e]+=cost;
            }
            return;
        }
        for(int i=p;i<=n-left;i++){
            U x=V[i];
            while(x){
                int t=__builtin_ctz(x);
                if(b[t]){x^=b[t];continue;}
                b[t]=x;int l=0;
                for(U y=subset;y;y&=y-1)l+=inc[i][__builtin_ctz(y)];
                dfs(i+1,left-1,subset|(1u<<i),cost+l);
                b[t]=0;break;
            }
        }
    }
    bool search(int pmin,bool high){
        vector<pair<int,int>> interesting;
        for(int i=0;i<int(words.size());i++)for(int p=pmin;p<=min(4,d-1);p++){
            int a=d-p;if(a*n<=r*d||a>r||r-a>n-d)continue;
            double m=double(a)*(a-1)/d/(d-1)-2.*a*(r-a)/d/(n-d)+double(r-a)*(r-a-1)/(n-d)/(n-d-1);
            double f=phi(words[i])-double(d)*(d-1)*J*(L-1)/(2*(n-1));
            if(m>1e-8&&f>1e-8)interesting.emplace_back(i,a);
        }
        if(interesting.empty())return false;
        dfs(0,r,0,0);
        for(auto [i,a]:interesting)if(hits[i][a]&&double(sums[i][a])/hits[i][a]+(high?.07:.00001)<double(sum)/total){
            int four=0;
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)four+=inc[i][j]*(inc[i][j]-1)/2;
            cout<<n<<" "<<J<<" "<<L<<" "<<r<<" "<<d<<" "<<d-a<<" "<<four<<" "<<words[i]<<" "<<words.size()<<" "<<total<<" "<<sum<<" "<<hits[i][a]<<" "<<sums[i][a];
            for(int i=0;i<m;i++)cout<<" "<<H[i];
            cout<<endl;return true;
        }
        return false;
    }
};
int main(int argc,char**argv){
    mt19937 rng(3472231);
    int target=argc>1?atoi(argv[1]):1,high=argc>2?atoi(argv[2]):0;
    for(int n=8;n<=24;n++)for(int j=2;j<=6;j++)for(int l=3;l<=min(n-1,9);l++){
        if(n*j%l || n*j/l>30)continue;
        int valid=0;
        for(int i=0;i<500;i++){
            Small a;
            if(!a.setup(n,j,l,rng,i%2))continue;
            valid++;
            if(a.search(target,high))break;
            if(valid>(n<=18?120:n<=20?30:8))break;
        }
    }
}
