// Count distinct multiplier classes at fixed (n,k); no distances are read.
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
using W = array<unsigned long long,5>;
struct sub {int i,d,t;};
static bool nonzero(const W&w,int l,int d){while(d>0){int k=l>>6,s=l&63,q=min(d,64-s);if((w[k]>>s)&(~0ULL>>(64-q)))return true;l+=q;d-=q;}return false;}
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);int n,m,t,r,rows;
 while(cin>>n>>m>>t>>r>>rows){assert(n<320&&m>0&&n%m==0&&t==n/m&&rows>0);int p=0;vector<sub>parts(r);for(auto&f:parts){cin>>f.d;f.i=p;f.t=t;p+=t*f.d;}assert(p==n);
 int P;cin>>P;vector<vector<unsigned>> perms(P,vector<unsigned>(r));for(auto&pm:perms)for(auto&x:pm){cin>>x;assert((int)x<r);}int u=(n+7)/8;vector<array<W,256>>tab(u);for(int b=0;b<u;b++)for(int x=0;x<8;x++){W v{};if(b*8+x<n)for(auto&a:v)cin>>a;for(int z=0;z<(1<<x);z++)for(int w=0;w<5;w++)tab[b][z+(1<<x)][w]=v[w]^tab[b][z][w];}
 assert(cin);char dummy;cin.get(dummy);assert(dummy=='\n');vector<unsigned char>g(u+2);unordered_set<string>members;int last=0,z=0,c=0;long cnt=0,all=0;
 auto report=[&](){if(z)cout<<n<<","<<last<<","<<z<<","<<members.size()<<","<<cnt<<"\n";};
 for(int l=0;l<rows;l++){
  cin.read((char*)g.data(),u+2);assert(cin);int k=g[u]+256*g[u+1];assert(k>=last&&k>0&&k<n);if(k!=last){report();members.clear();z=cnt=0;last=k;}
  W w{};for(int b=0;b<u;b++){auto&v=tab[b][g[b]];for(int j=0;j<5;j++)w[j]^=v[j];}
  string sig(r,' ');int deg=0;for(int j=0;j<r;j++){auto &a=parts[j];int e=0;while(e<t&&!nonzero(w,a.i+a.d*e,a.d))++e;assert(e<256);sig[j]=(char)e;deg+=e*a.d;}
  assert(deg==n-k);
  int ix=0;for(int a=1;a<P;a++)for(int j=0;j<r;j++){int x=(unsigned char)sig[perms[a][j]],y=(unsigned char)sig[perms[ix][j]];if(x!=y){if(x<y)ix=a;break;}}
  string key(r,' ');for(int j=0;j<r;j++)key[j]=sig[perms[ix][j]];
  if(!members.insert(key).second)cnt++;z++;
 }
 report();cout.flush();
 }return 0;
}
