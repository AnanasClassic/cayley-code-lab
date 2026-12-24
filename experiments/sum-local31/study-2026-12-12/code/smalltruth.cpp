// An independent message enumeration. Columns visited from the right by default.
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
#include <fstream>
using namespace std;
using U=uint64_t;
struct A{
  array<U,4> v{};
  int bit(int c)const{return int(v[c/64]>>(c%64)&1);}
  void set(int c){v[c/64]|=U(1)<<(c%64);}
  void add(const A& u){for(int j=0;j<4;++j)v[j]^=u.v[j];}
};
void check(bool x){if(!x)throw runtime_error("independent input validation");}
template<int D>
void scan(vector<A> G,int n){
    U stop=U(1)<<G.size();
    int d=n+1;U hits=0;A x,best;
    vector<U> counts(n+1);counts[0]=1;
    // Reflected Gray code starts with zero. Its ith step flips the bit v2(i).
    for(U i=1;i<stop;++i){
        auto &r=G[__builtin_ctzll(i)];
        int w=0;
        for(int j=0;j<D;++j){
            x.v[j]^=r.v[j];w+=__builtin_popcountll(x.v[j]);
        }
        ++counts[w];
        if(w<d){d=w;hits=1;best=x;}else if(w==d)++hits;
    }
    check(0<d&&counts[0]==1&&counts[d]==hits);
    cout<<n<<" "<<G.size()<<" "<<stop-1<<" "<<d<<" "<<hits;
    for(int j=0;j<n;++j)if(best.bit(j))cout<<" "<<j+1;
    cout<<"\n";
    for(int j=0;j<=n;++j)if(counts[j])cout<<j<<" "<<counts[j]<<"\n";
}
int main(int argc,char **argv){
  check(argc==2||argc==3);
  ifstream f(argv[1]);string t;
  vector<A> H;int n=0;
  while(f>>t){
    if(!n)n=int(t.size());
    check(n<=256&&n==int(t.size()));
    A q;
    for(int j=0;j<n;++j){
       check(t[j]=='0'||t[j]=='1');if(t[j]=='1')q.set(j);
    }
    H.push_back(q);
  }
  check(!H.empty());int r=0;
  vector<int> p,a;
  for(int j=0;j<n;++j){
     int c=(argc==2)?n-j-1:j;int i=r;
     while(i<int(H.size())&&!H[i].bit(c))++i;
     if(i==int(H.size())){a.push_back(c);continue;}
     swap(H[r],H[i]);
     for(i=0;i<int(H.size());++i)if(i!=r&&H[i].bit(c))H[i].add(H[r]);
     ++r;p.push_back(c);
  }
  check(r>0&&n-r>0&&n-r<=31);
  vector<A> G;
  for(int c:a){A v;v.set(c);for(int j=0;j<r;++j)if(H[j].bit(c))v.set(p[j]);G.push_back(v);}
  switch((n+63)/64){
    case 1: scan<1>(G,n);break;case 2:scan<2>(G,n);break;
    case 3: scan<3>(G,n);break;case 4:scan<4>(G,n);break;
  }
}
