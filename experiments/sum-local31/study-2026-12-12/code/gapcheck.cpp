// Deliberately separate proof and multiplicity computation, for l=3,4.
// Input: n, block length, upper bound and the first row of each circulant.
// A block is rooted immediately after a largest gap between successive ones.
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <set>
#include <algorithm>
#include <stdexcept>
using namespace std;
using Z=uint64_t;
struct Triple{
    Z a=0,b=0,c=0;
    Triple operator^(const Triple&y)const{return {a^y.a,b^y.b,c^y.c};}
};
int m,n,W,L,pivot,t,g,stop;
Z maskm;
Z rotate1(Z x){return ((x<<1)&maskm)|(x>>(m-1));}
int weight(Z x){return __builtin_popcountll(x);}
Triple table[64];
set<Z> low;
uint64_t work=0,hits=0;
struct Tail{vector<Z> a,b,c,word;};
Tail tail[64];
void found(Z msg,Triple p,int w){
    if(w<W){cerr<<"unexpected smaller word "<<w<<"\n";exit(3);}
    if(weight(msg)!=t)throw logic_error("pivot");
    Z base=pivot==0?msg:p.a,u=base;
    for(int j=1;j<m;j++){u=rotate1(u);base=min(base,u);}
    low.insert(base);hits++;
}
template<bool Three>void test(Z msg,Triple p,const Tail&z){
    size_t r=z.a.size();work+=r;
    for(size_t j=0;j<r;j++){
        int w=t+weight(p.a^z.a[j])+weight(p.b^z.b[j]);
        if(Three)w+=weight(p.c^z.c[j]);
        if(w<=W)found(msg|z.word[j],{p.a^z.a[j],p.b^z.b[j],p.c^z.c[j]},w);
    }
}
template<bool Pre>void enumgap(int q,int i,Z msg,Triple p,int id){
    if(Pre&&q==0){
        if(stop-i>g+1)throw logic_error("uncovered final gap");
        auto&dest=tail[id];
        dest.a.push_back(p.a);dest.b.push_back(p.b);dest.c.push_back(p.c);dest.word.push_back(msg);return;
    }
    if(!Pre&&q<=3){
        if(L==3)test<false>(msg,p,tail[i]);else test<true>(msg,p,tail[i]);
        return;
    }
    int first=max(i+1,stop-q*(g+1)),last=min(i+1+g,stop-q);
    for(int j=first;j<=last;j++)enumgap<Pre>(q-1,j,msg|(Z(1)<<j),p^table[j],id);
}
int main(){
    if(!(cin>>n>>m>>W)||m<2||m>=64||n%m||W<2||W>n)return 1;
    L=n/m;if(L!=3&&L!=4)return 2;
    Z v[4][64]{};maskm=(Z(1)<<m)-1;
    for(int a=0;a<L;a++){
        cin>>v[a][0];if(!cin||!v[a][0]||v[a][0]>maskm)throw logic_error("input");
        for(int i=1;i<m;i++)v[a][i]=rotate1(v[a][i-1]);
    }
    if(v[0][0]!=1)throw logic_error("first identity block");
    for(pivot=0;pivot<L;pivot++){
        // Gauss-Jordan on rows, separate from the column method.
        Z M[64][4]{};
        for(int i=0;i<m;i++)for(int a=0;a<L;a++)M[i][a]=v[a][i];
        for(int i=0;i<m;i++){
            int h=i;while(h<m&&!((M[h][pivot]>>i)&1))h++;
            if(h==m)throw logic_error("rank");
            for(int a=0;a<L;a++)swap(M[h][a],M[i][a]);
            for(int j=0;j<m;j++)if(i!=j&&((M[j][pivot]>>i)&1))
                for(int a=0;a<L;a++)M[j][a]^=M[i][a];
        }
        for(int i=0;i<m;i++){
            if(M[i][pivot]!=(Z(1)<<i))throw logic_error("elimination");
            Z blocks[3]{};int h=0;
            for(int a=0;a<L;a++)if(a!=pivot)blocks[h++]=M[i][a];
            table[i]={blocks[0],blocks[1],blocks[2]};
        }
        for(t=1;t<=W/L;t++){
            auto prev=work;
            if(t==1){
                auto p=table[0];int w=1+weight(p.a)+weight(p.b)+weight(p.c);
                if(w<=W)found(1,p,w);
                work++;
            }else for(g=(m-1)/t;g<=m-t;g++){
                stop=m-g-1;
                int q=min(3,t-2);
                for(int i=max(0,stop-(g+1)*(q+1));i<=stop-1-q;i++){
                    tail[i]=Tail{};
                    enumgap<true>(q,i,0,{},i);
                }
                enumgap<false>(t-2,0,1|(Z(1)<<stop),table[0]^table[stop],-1);
            }
            cout<<"L "<<pivot<<" "<<t<<" "<<work-prev<<"\n";
        }
    }
    for(Z word:low)cout<<"M "<<word<<"\n";
    cout<<"TOTAL "<<work<<" "<<low.size()<<" "<<hits<<"\n";
}
