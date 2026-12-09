#define main solver_main
#include "solver.cpp"
#undef main
#include <cassert>
int value(B x,int begin){
 int v=wt(x&maskP);
 for(int j=begin;j<k;j++)v=min(v,1+value(x^G[j],j+1));
 return v;
}
int main(){
 rng.seed(751);endTime=limit=1e6;
 cout.setstate(ios::failbit);
 for(int t=0;t<45;t++){
  n=5+t%6;H.clear();syndrome.clear();particular.reset();
  for(int j=0;j<3;j++)H.emplace_back(rng()&((1<<n)-1));
  if(t%3==0)H.push_back(H[0]);
  if(t%5==0)for(auto &h:H)h.reset(0);
  if(t%7==0)for(auto &h:H)h[1]=h[2];
  fresh();exchange();
  int truth=n+1;
  for(int i=1;i<(1<<n);i++)if(valid(B(i)))truth=min(truth,wt(B(i)));
  int d=n+1;for(int j=0;j<k;j++)d=min(d,1+value(G[j],j+1));assert(d==truth);
  for(int p=1;p<=min(6,k);p++){
   int ref=n+1;
   for(int i=1;i<(1<<k);i++)if(wt(B(i))==p||wt(B(i))==1){
    B x;for(int j=0;j<k;j++)if(i>>j&1)x^=G[j];ref=min(ref,wt(x));
   }
   for(string m:{"full","safe","inter"}){
    best=999;search(Config(m+":"+to_string(p)+":"+(m=="safe"?"3":"0")));
    assert(best==ref&&valid(bestword));
   }
  }
  for(int j=0;j<8;j++){
   B error(j);syndrome.clear();for(auto h:H)syndrome+=char('0'+wt(error&h)%2);
   fresh();exchange();assert(valid(offset));
   int ref=n+1;for(int i=0;i<(1<<n);i++)if(valid(B(i)))ref=min(ref,wt(B(i)));
   assert(value(offset,0)==ref);
   best=999;beam("hand",32);assert(valid(bestword)&&best>=ref);
  }
 }
 cerr<<"PASS 45 random binary codes, exhaustive minima, 360 syndrome queries, rank deficiencies, zero/duplicate columns, safe pruning and Bellman recursion\n";
}
