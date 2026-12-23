// Finite enumeration certificate for a subcode with B message blocks.
// Input for one case: p B and the (p-1)*B binary rows of the B-bit map.
// Each row has two unsigned decimal limbs, low limb first.
#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <algorithm>
using namespace std;
using U=uint64_t;
struct Word{
    U a=0,b=0;
    Word operator^(Word v)const{return {a^v.a,b^v.b};}
    int weight()const{return __builtin_popcountll(a)+__builtin_popcountll(b);}
    int touch(Word v)const{return __builtin_popcountll(a|v.a)+__builtin_popcountll(b|v.b);}
    int excess(Word v)const{return 2*weight()+v.weight()-2*__builtin_popcountll(a&v.a)-2*__builtin_popcountll(b&v.b);}
};
struct Record{
    int weight=1000000000,min_support=1000000000,x=0,y=0;
    long long total=0,multiplicity=0;
    inline void put(int w,int s,int i,int j=0){
        total++;min_support=min(min_support,s);
        if(w==weight)multiplicity++;
        if(w<weight){weight=w;multiplicity=1;x=i;y=j;}
    }
    void show() const{
        cout<<total<<" "<<min_support<<" "<<weight<<" "<<multiplicity<<" "<<x<<" "<<y<<" ";
    }
};
void calculate(int p,int B){
    if(B>128||B<2||p<3||p>12)throw logic_error("unsupported parameters");
    const int d=p-1,q=1<<d,m=q/2;
    vector<Word> v(B*q),e(B);
    Record basis,single,pair;
    for(int i=0;i<B;i++){
        e[i]=i<64?Word{U(1)<<i,0}:Word{0,U(1)<<(i-64)};
        Word *z=&v[i*q];
        for(int j=0;j<d;j++){
            Word x;
            if(!(cin>>x.a>>x.b))throw logic_error("incomplete row");
            if((B<64&&(x.a>>B))||(B<=64&&x.b)||(B>64&&B<128&&(x.b>>(B-64))))throw logic_error("excess bit");
            for(int t=0;t<(1<<j);t++)z[t+(1<<j)]=x^z[t];
        }
        for(int a=1;a<q;a++){
            int cost=m+z[a].excess((a&1)?e[i]:Word{});
            int touched=z[a].touch(e[i]);
            single.put(cost,touched,i*q+a);
            if(!(a&(a-1)))basis.put(cost,touched,i*q+a);
        }
    }
    for(int i=0;i<B;i++)for(int j=0;j<i;j++){
        Word both=e[i]^e[j];
        const Word* x=&v[i*q];const Word* y=&v[j*q];
        for(int a=1;a<q;a++){
            Word low=(a&1)?e[i]:Word{};
            Word high=low^e[j];
            for(int b=1;b<q;b++){
                Word z=x[a]^y[b];
                pair.put(2*m+z.excess((b&1)?high:low),z.touch(both),i*q+a,j*q+b);
            }
        }
    }
    cout<<p<<" "<<B<<" ";basis.show();single.show();pair.show();cout<<'\n';
}
int main(){
    int p,B;while(cin>>p>>B)calculate(p,B);
}
