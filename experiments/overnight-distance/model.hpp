// Cost-to-go is the cost of stopping less the predicted saving.
// Small CPU MLP, trained from scratch in each solver invocation.
constexpr int F=12,W=64,P=(F+1)*W+(W+1)*W+W+1;
using X=array<float,F>;
using Params=array<float,P>;
struct Net {
 Params w{};
 float eval(const X& x,Params* grad=nullptr,float label=0) const {
  float a[W],b[W];int z=0;
  for(float &v:a){v=w[z++];for(float u:x)v+=w[z++]*u;v=max(0.f,v);}
  for(float &v:b){v=w[z++];for(float u:a)v+=w[z++]*u;v=max(0.f,v);}
  float y=w[z++];for(float v:b)y+=w[z++]*v;
  if(grad){
   auto &g=*grad;float d=clamp(y-label,-1.f,1.f),da[W]={};
   g[P-W-1]+=d;
   for(int i=0;i<W;i++){
    g[P-W+i]+=d*b[i];float db=b[i]>0?d*w[P-W+i]:0;
    int j=(F+1)*W+(W+1)*i;g[j]+=db;
    for(int k=0;k<W;k++){g[j+1+k]+=db*a[k];da[k]+=db*w[j+1+k];}
   }
   for(int i=0;i<W;i++)if(a[i]>0){
    int j=i*(F+1);g[j]+=da[i];
    for(int k=0;k<F;k++)g[j+1+k]+=da[i]*x[k];
   }
  }
  return y;
 }
};
struct Learner {
 Net net,target; Params m{},v{};long updates=0,seen=0;
 vector<pair<X,float>> replay;
 void init(mt19937_64& rng){
  normal_distribution<float> d(0,.14);
  for(auto &x:net.w)x=d(rng);
  target=net;
 }
 void add(X x,float y,mt19937_64& rng){
  if(replay.size()<8192)replay.push_back({x,y});
  else replay[seen%8192]={x,y};
  if(++seen%32 || replay.size()<128)return;
  Params g{};
  for(int j=0;j<128;j++){auto &s=replay[rng()%replay.size()];net.eval(s.first,&g,s.second);}
  ++updates;float rate=.001*sqrt(1-pow(.999,updates))/(1-pow(.9,updates));
  for(int j=0;j<P;j++){
   float h=g[j]/128;m[j]=.9*m[j]+.1*h;v[j]=.999*v[j]+.001*h*h;
   net.w[j]-=rate*m[j]/(sqrt(v[j])+1e-8);
  }
  if(updates%16==0)target=net;
 }
};
