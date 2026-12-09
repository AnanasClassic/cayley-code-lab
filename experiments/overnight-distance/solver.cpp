#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
#include "model.hpp"
using B=bitset<512>;
using Clock=chrono::steady_clock;
auto startTime=Clock::now();
double now(){return chrono::duration<double>(Clock::now()-startTime).count();}
mt19937_64 rng;
double unit(){return generate_canonical<double,53>(rng);}
int wt(const B& x){return int(x.count());}
int n,r,k,best=999;
vector<B> H,G;
vector<int> piv,freecol;
B maskP,bestword,particular,offset;
string syndrome;
long screened=0,passed=0;
long bases=0,checked=0,joined=0,pruned=0,blocks=0,expanded=0;
double endTime,limit;
string prefix;
bool valid(B x){if(x.none()&&syndrome.empty())return false;
 for(int i=0;i<int(H.size());i++)if(wt(x&H[i])%2!=(syndrome.empty()?0:syndrome[i]-'0'))return false;return true;}
void consider(const B& x){
 ++checked;int w=wt(x);
 if((!w&&syndrome.empty())||w>=best)return;
 if(!valid(x))throw runtime_error("invalid word");
 double t=now();if(t>endTime)return;
 best=w;bestword=x;
 cout<<"W "<<t<<" "<<w;for(int i=0;i<n;i++)if(x[i])cout<<" "<<i+1;cout<<endl;
}
void readH(string path){
 ifstream f(path);string s;
 while(f>>s){
  if(s.size()>512||(!H.empty()&&int(s.size())!=n)||s.find_first_not_of("01")!=string::npos)throw runtime_error("bad H");
  n=s.size();reverse(s.begin(),s.end());H.emplace_back(s);
 }
 if(!n)throw runtime_error("empty H");
}
void alignOffset(){
 offset=particular;
 if(!syndrome.empty())for(int i=0;i<k;i++)if(offset[freecol[i]])offset^=G[i];
}
void fresh(){
 vector<B> h=H;string rhs=syndrome;vector<int> order(n);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
 piv.clear();freecol.clear();maskP.reset();r=0;
 for(int j:order){
  int i=r;while(i<int(h.size())&&!h[i][j])i++;
  if(i==int(h.size())){freecol.push_back(j);continue;}
  swap(h[i],h[r]);if(!rhs.empty())swap(rhs[i],rhs[r]);
  for(int a=0;a<int(h.size());a++)if(a!=r&&h[a][j]){
   h[a]^=h[r];if(!rhs.empty()&&rhs[r]=='1')rhs[a]=rhs[a]=='0'?'1':'0';
  }
  piv.push_back(j);maskP.set(j);r++;
 }
 G.clear();k=freecol.size();if(!k)throw runtime_error("zero code");
 for(int j:freecol){B x;x.set(j);for(int i=0;i<r;i++)if(h[i][j])x.set(piv[i]);G.push_back(x);}
 if(!rhs.empty()){
  particular.reset();for(int i=0;i<r;i++)if(rhs[i]=='1')particular.set(piv[i]);
  if(!valid(particular))throw runtime_error("unreachable syndrome");
 }
 alignOffset();++bases;
}
void exchange(){
 if(!r||bases%512==0){fresh();return;}
 for(int c=0;c<12;c++){
  int i=rng()%k,j=rng()%r;
  for(int z=0;z<r&&!G[i][piv[j]];z++)j=(j+1)%r;
  if(!G[i][piv[j]])continue;
  for(int z=0;z<k;z++)if(z!=i&&G[z][piv[j]])G[z]^=G[i];
  maskP.flip(piv[j]);maskP.flip(freecol[i]);swap(piv[j],freecol[i]);
 }
 alignOffset();++bases;
}
struct Config{
 string mode="full";int p=2,l=0,q=1,keep=100;
 explicit Config(string s){replace(s.begin(),s.end(),':',' ');istringstream f(s);f>>mode>>p>>l>>q>>keep;}
};
struct Part{B x;array<int,3> ids{};int size=0;};
using List=vector<Part>;
List halves(const vector<int>& ids,int p){
 List a;Part t;
 auto rec=[&](auto&& self,int start,int d)->void{
  if(d==p){t.size=p;a.push_back(t);return;}
  for(int i=start;i<=int(ids.size())-p+d&&a.size()<350000;i++){
   t.ids[d]=ids[i];t.x^=G[ids[i]];self(self,i+1,d+1);t.x^=G[ids[i]];
  }
 };rec(rec,0,0);return a;
}
B projection(int l){B m;auto a=piv;shuffle(a.begin(),a.end(),rng);for(int i=0;i<min(l,r);i++)m.set(a[i]);return m;}
vector<int> rankCols(vector<int> ids,const Config& c){
 if(c.mode!="random"){
  vector<double> scores(k);int left=c.p/2;
  for(int z=0;z<c.q&&now()<limit;z++){
   shuffle(ids.begin(),ids.end(),rng);
   int mid=clamp(k/2,left,k-(c.p-left));
   auto a=halves(vector<int>(ids.begin(),ids.begin()+mid),left);
   auto b=halves(vector<int>(ids.begin()+mid,ids.end()),c.p-left);
   B m=projection(c.l);unordered_map<B,int> ca,cb;
   for(auto &x:a)ca[x.x&m]++;
   for(auto &x:b)cb[x.x&m]++;
   auto vote=[&](List& v,auto& cnt){
    for(auto &x:v){double w=cnt[x.x&m];for(int j=0;j<x.size;j++)scores[x.ids[j]]+=w/max(1.,double(a.size())*b.size());}
   };vote(a,cb);vote(b,ca);
  }
  stable_sort(ids.begin(),ids.end(),[&](int i,int j){return scores[i]>scores[j];});
 }
 ids.resize(max(c.p,(k*c.keep+99)/100));return ids;
}
void search(const Config& c){
 for(auto &x:G)consider(x);
 if(c.p<=1||c.p>k)return;
 vector<int> ids(k);iota(ids.begin(),ids.end(),0);shuffle(ids.begin(),ids.end(),rng);
 if(c.mode=="vote"||c.mode=="random")ids=rankCols(ids,c);
 if(c.p==2&&c.mode!="inter"&&c.mode!="union"&&c.mode!="stern"){
  for(int i=0;i<int(ids.size());i++)for(int j=0;j<i;j++)consider(G[ids[i]]^G[ids[j]]);
  return;
 }
 vector<int> rank(k);for(int i=0;i<int(ids.size());i++)rank[ids[i]]=i;
 int d=c.p/2;
 bool split=c.mode=="stern";int m=k/2;
 auto a=halves(split?vector<int>(ids.begin(),ids.begin()+m):ids,d);
 auto b=halves(split?vector<int>(ids.begin()+m,ids.end()):ids,c.p-d);
 B mask;
 if(c.mode=="inter"||split){
  // Independent masks may overlap. Union control uses exactly the realised width.
  for(int z=0;z<c.q;z++)mask|=projection(c.l);
 }
 if(c.mode=="union"){
  B sampled;for(int z=0;z<c.q;z++)sampled|=projection(c.l);
  mask=projection(wt(sampled));
 }
 screened+=long(a.size())*long(b.size());
 unordered_map<B,vector<int>> buckets;
 for(int j=0;j<int(b.size());j++)buckets[b[j].x&mask].push_back(j);
 vector<B> groups;
 if(c.mode=="safe")for(int i=0;i<r;i+=max(1,c.l)){
  B v;for(int j=i;j<min(i+max(1,c.l),r);j++)v.set(piv[j]);groups.push_back(v);
 }
 long work=0;
 for(auto &x:a){
  auto it=buckets.find(x.x&mask);if(it==buckets.end())continue;
  passed+=it->second.size();
  for(int j:it->second){
   if((++work&1023)==0&&now()>=limit)return;
   auto &y=b[j];B v=x.x^y.x;
   if(!split){
    // Unique ordered decomposition, also excludes repeated free coordinates.
    int mx=-1,mn=k;
    for(int i=0;i<x.size;i++)mx=max(mx,rank[x.ids[i]]);
    for(int i=0;i<y.size;i++)mn=min(mn,rank[y.ids[i]]);
    if(mx>=mn)continue;
   }
   ++joined;
   if(!groups.empty()){int lb=c.p;for(auto &g:groups)lb+=(v&g).any();if(lb>=best){++pruned;continue;}}
   consider(v);
  }
 }
}
Learner learner;
X features(B x){
 int depth=wt(x&~maskP),s=wt(x&maskP),cnt=0,mn=r,mx=0,better=0;
 double sum=0,sq=0,close=0,ov=0;
 for(int i=0;i<k;i++)if(!x[freecol[i]]){
  int w=wt((x^G[i])&maskP);cnt++;sum+=w;sq+=w*w;
  mn=min(mn,w);mx=max(mx,w);better+=w+1<s;close+=w<=s+2;ov+=wt(x&G[i]);
 }
 float R=max(1,r),C=max(1,cnt),mu=sum/C;
 return {s/R,float(depth)/k,cnt/float(k),mn/R,mx/R,mu/R,float(sqrt(max(0.,sq/C-mu*mu)))/R,better/C,float(close/C),float(ov/C/R),float(best)/n,float(s+depth-best)/n};
}
float cost(const Net& model,B x,const X& f){
 float stop=wt(x&maskP);
 if(!f[2]||!stop)return stop;
 return stop-clamp(model.eval(f)*max(1,r),0.f,stop-1);
}
void beam(string policy,int width){
 vector<B> layer(1,offset);if(!syndrome.empty())consider(offset);
 bool train=policy=="td";
 for(int depth=0;depth<min(k,8)&&now()<limit;depth++){
  vector<pair<float,B>> next;unordered_set<B> seen;
  for(auto x:layer){
   if(now()>=limit)return;
   ++expanded;float stop=wt(x&maskP),target=stop;
   for(int i=0;i<k;i++)if(!x[freecol[i]]){
    B y=x^G[i];consider(y);float v=wt(y&maskP);
    if(train||policy=="frozen"){
     X f=features(y);
     if(train)target=min(target,1+cost(learner.target,y,f));
     v=cost(learner.net,y,f);
    }
    if(policy=="shuffle")v=unit();
    if(seen.insert(y).second)next.push_back({v,y});
   }
   if(train&&(depth||!syndrome.empty()))learner.add(features(x),(stop-target)/max(1,r),rng);
  }
  shuffle(next.begin(),next.end(),rng);
  int take=min(width,int(next.size())),elite=min(take,width==1?1:24);
  partial_sort(next.begin(),next.begin()+elite,next.end(),[](auto& a,auto& b){return a.first<b.first;});
  shuffle(next.begin()+elite,next.end(),rng);
  layer.clear();for(int i=0;i<take;i++)layer.push_back(next[i].second);
 }
}
struct Arm{double q=0,sum=0;int count=0;};
map<int,vector<Arm>> Q;
vector<Arm> global;
vector<string> arms;
double passRate=0;
int state(double age,double speed){
 return (now()/endTime>.5)+2*(age>1)+4*(age>10)+8*(best*5/n)+128*(speed>1000)+256*(passRate>.01);
}
int choose(string mode,int s){
 int N=arms.size();auto &a=Q[s];a.resize(N);
 if(mode=="uniform"||unit()<.1)return rng()%N;
 int choice=0;double score=-1e30;
 for(int i=0;i<N;i++){
  auto &g=global[i];double v=mode=="ucb"?(g.count?g.sum/g.count+sqrt(2*log(2+blocks)/g.count):1e5):
   (a[i].count?a[i].q:1.+(g.count?g.sum/g.count:0));
  v+=unit()*1e-6;if(v>score){score=v;choice=i;}
 }return choice;
}
void checkpoint(){
 string tmp=prefix+".tmp";ofstream f(tmp);
 f<<"time "<<now()<<" best "<<best<<" updates "<<learner.updates<<" blocks "<<blocks<<"\n";
 for(auto &s:Q)for(int i=0;i<int(s.second.size());i++)f<<"Q "<<s.first<<" "<<arms[i]<<" "<<s.second[i].q<<" "<<s.second[i].count<<"\n";
 if(learner.updates){f.precision(9);f<<"weights";for(float x:learner.net.w)f<<" "<<x;f<<"\n";}
 f.close();if(!f||rename(tmp.c_str(),prefix.c_str()))throw runtime_error("checkpoint");
 cout<<"M "<<now()<<" "<<best<<" "<<bases<<" "<<checked<<" "<<joined<<" "<<pruned<<" "<<expanded<<" "<<screened<<" "<<passed<<" "<<learner.updates<<" "<<blocks<<endl;
}
int main(int argc,char** argv){
 if(argc<6)return 2;
 if(getenv("NIGHT_CLOCK"))startTime=Clock::time_point(chrono::duration_cast<Clock::duration>(chrono::duration<double>(stod(getenv("NIGHT_CLOCK")))));
 rng.seed(stoull(argv[2]));endTime=stod(argv[3]);string method=argv[4];prefix=argv[5];
 cout.precision(12);readH(argv[1]);
 if(getenv("SYNDROME")){
  syndrome=getenv("SYNDROME");
  if(syndrome.size()!=H.size()||syndrome.find_first_not_of("01")!=string::npos||
     !(method=="td"||method=="hand"||method=="greedy"||method=="shuffle"))return 5;
 }
 fresh();if(!syndrome.empty())consider(offset);for(auto x:G)consider(x^offset);
 bool adaptive=method=="q"||method=="joint"||method=="uniform"||method=="ucb"||method=="joint_uniform";
 bool guided=method=="joint"||method=="joint_uniform";
 if(method=="td"||method=="greedy"||guided||method=="frozen")learner.init(rng);
 for(int i=6;i<argc;i++){arms.push_back(argv[i]);arms.push_back(string("restart/")+argv[i]);}
 if(adaptive&&arms.empty())return 3;
 global.resize(arms.size());double last=now(),speed=0,nextSave=.9;
 while(now()<endTime&&best>(syndrome.empty()?1:0)){
  double begin=now(),until=min(endTime,begin+.1);int before=best,s=state(begin-last,speed);
  long prev=checked,oldScreen=screened,oldPass=passed;
  int action=adaptive?choose(method=="joint_uniform"?"uniform":method,s):0;
  string op=adaptive?arms[action]:method;
  if(op.find("restart/")==0){fresh();op=op.substr(8);}
  Config cfg(op);limit=guided?min(until,begin+.05):until;
  do{
   if(op=="td"||op=="frozen"||op=="shuffle"||op=="hand"||op=="greedy")beam(op=="greedy"?"td":op,op=="greedy"?1:32);
   else search(cfg);
   if(adaptive&&arms[action].find("restart/")==0)fresh();else exchange();
  }while(now()<limit&&best>(syndrome.empty()?1:0));
  if(guided){limit=until;while(now()<limit){beam("td",32);exchange();}}
  passRate=double(passed-oldPass)/max(1L,screened-oldScreen);
  ++blocks;if(best<before)last=now();speed=(checked-prev)/max(1e-6,now()-begin);
  if(adaptive){
   int ns=state(now()-last,speed);auto &a=Q[s][action];double reward=before-best,future=0;
   if(now()<endTime)for(auto &u:Q[ns])future=max(future,u.q);
   a.q+=.2*(reward+.95*future-a.q);a.count++;a.sum+=reward;
   global[action].count++;global[action].sum+=reward;
   cout<<"A "<<now()<<" "<<s<<" "<<arms[action]<<" "<<reward<<" "<<a.q<<"\n";
  }
  if(now()>=nextSave){
   checkpoint();
   if(adaptive||learner.updates){
    ifstream in(prefix);ofstream copy(prefix+"."+to_string(int(nextSave*10)));copy<<in.rdbuf();
   }
   nextSave=now()+min(15.,max(1.,now()));
  }
 }
 checkpoint();if(best==999)return 4;return 0;
}
