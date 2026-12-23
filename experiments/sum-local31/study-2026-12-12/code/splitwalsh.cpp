// Independent verification using the Walsh transform of the column histogram.
// Input: number of inner blocks, dimension, then each column of the extra B
// coordinates represented by B small nonnegative integers (one per inner block).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <limits>
using namespace std;
struct Best {
    int w=1000000000,s=1000000000;
    int64_t total=0,mult=0;
    inline void push(int cost,int active){
        ++total;
        if(cost<w){w=cost;mult=0;}
        mult+=cost==w;
        s=min(s,active);
    }
    void print(){cout<<" "<<total<<" "<<s<<" "<<w<<" "<<mult;}
};
void test(int B,int p){
    if(B>128||B<2||p<3||p>12)throw runtime_error("invalid input size");
    const int d=p-1,Q=1<<d;
    vector<vector<int>> columns(B,vector<int>(B));
    for(auto&c:columns)for(auto&j:c)if(!(cin>>j)||j<0||j>=Q)throw runtime_error("wrong matrix");
    vector<int16_t> H(Q*Q);
    vector<int> character(Q,1);
    for(int u=1;u<Q;u++)character[u]=character[u>>1]*(1-2*(u&1));
    Best total[3];
    for(int i=0;i<B;i++)for(int j=0;j<=i;j++){
        bool single=(j==i);int m=single?Q:Q*Q;
        fill(H.begin(),H.begin()+m,int16_t(0));
        for(auto&c:columns)++H[c[i]+(single?0:Q*c[j])];
        for(int step=1;step<m;step*=2)for(int start=0;start<m;start+=2*step){
            int16_t* a=H.data()+start;int16_t* b=a+step;
            for(int t=0;t<step;t++){
                const int u=a[t],v=b[t];a[t]=u+v;b[t]=u-v;
            }
        }
        if(H[0]!=B)throw runtime_error("normalization");
        if(single){
            for(int x=1;x<Q;x++){
                int sign=character[x&columns[i][i]];
                int w=Q/2+B-H[x]+(x&1)*sign;
                int a=1+(B-1-H[x]+sign)/2;
                total[1].push(w,a);
                if(__builtin_popcount(unsigned(x))==1)total[0].push(w,a);
            }
        }else{
            for(int y=1;y<Q;y++){
                const int A=character[y&columns[i][j]],D=character[y&columns[j][j]];
                for(int x=1;x<Q;x++){
                    int U=A*character[x&columns[i][i]],V=D*character[x&columns[j][i]];
                    int h=H[x+y*Q];
                    int w=Q+B-h+(x&1)*U+(y&1)*V;
                    int a=2+(B-2-h+U+V)/2;
                    total[2].push(w,a);
                }
            }
        }
    }
    cout<<p<<" "<<B;
    for(auto&t:total)t.print();
    cout<<endl;
}
int main(){int B,p;while(cin>>B>>p)test(B,p);}
