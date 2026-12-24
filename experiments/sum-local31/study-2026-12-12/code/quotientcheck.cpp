#include "quotient.hpp"
#include <set>
using namespace coverage;
using Tuple=array<U,16>;
static Tuple pack(const Bits&x){Tuple t;copy(x.w,x.w+16,t.begin());return t;}
long long enabled=0,tests=0,chains=0,drops=0,extended=0,independent=0;
mt19937_64 rnd(15398872);
void trial(int n,vector<Bits> g,bool all){
    int r=g.size();Uniform u(n,r);
    vector<Bits> v(1);
    for(auto b:g){
        int l=v.size();
        for(int y=0;y<l;y++){auto x=v[y];x.add(b);v.push_back(x);}
    }
    for(int part=0;part<(all?(1<<n):6);part++){
        Bits mask;vector<int> pos;
        int goal=all?0:part==0?n:int(rnd()%(n+1));
        if(all){for(int i=0;i<n;i++)if(part&(1<<i)){pos.push_back(i);mask.flip(i);}}
        else while(int(pos.size())<goal){int i=rnd()%n;if(!mask.at(i)){mask.flip(i);pos.push_back(i);}}
        shuffle(pos.begin(),pos.end(),rnd);
        for(int a=0;a<=4;a++){
            int cap=(part+a)%3==0?n:1+int(rnd()%n);
            vector<Bits> prior,obs;
            Filtration f(n);
            for(int j=1;j<int(v.size());j++){
                Bits &x=v[j];int y=0;
                for(int l=0;l<(n+63)/64;l++)y+=pop(mask.w[l]&x.w[l]);
                if(x.wt()<=cap){
                    if(!((y?3:0)&rnd())&&f.put(x,x.wt()))prior.push_back(x);
                    if(y<=a)obs.push_back(x);
                }
            }
            // Independent enumeration of the whole prior span. Use an arbitrary
            // filtration of part of the observed short words.
            vector<Bits> known(1);
            set<Tuple> inside={pack(known[0])};
            for(auto&b:prior){
                if(inside.count(pack(b)))continue;
                int l=known.size();
                for(int j=0;j<l;j++){
                    Bits x=known[j];x.add(b);inside.insert(pack(x));known.push_back(x);
                }
            }
            bool allowed=f.count>0;
            for(auto&x:v){
                bool kernel=true;
                for(int i:pos)if(x.at(i)){kernel=false;break;}
                if(kernel&&!inside.count(pack(x)))allowed=false;
            }
            for(int mode=0;mode<=2;mode++){
                u.policy=mode;u.prior=&f;
                vector<Tuple> original,found;
                for(auto&x:obs)if(!mode||!allowed||!inside.count(pack(x)))original.push_back(pack(x));
                auto q=u.scan(g,pos,a,cap,[&](const Bits&x,int wt){
                    if(wt!=x.wt())throw runtime_error("weight");
                    found.push_back(pack(x));
                });
                sort(original.begin(),original.end());sort(found.begin(),found.end());
                if(q.enabled!=(mode&&allowed)||!q.complete||original!=found||
                    int(original.size())!=q.hits)throw runtime_error("quotient mismatch");
                ++tests;enabled+=q.enabled;chains+=q.chains;drops+=q.skip;extended+=q.checks>63;
                if(q.enabled&&f.count<r)++independent;
            }
        }
    }
}
int main(){
    int n,r;
    while(cin>>n>>r){
        vector<Bits> g(r);
        for(auto&b:g)cin>>b.w[0];
        if(!cin)throw runtime_error("reference inputs");
        trial(n,g,true);
    }
    cout<<"tiny "<<tests<<" enabled "<<enabled<<" homogeneous "<<chains<<" known "<<drops<<"\n";
    for(int z:{19,57,63,64,65,112,127,128,129,150,255,256,257,391,511,512,513,701,884,1023,1024})for(int rep=0;rep<5;rep++){
        int k=3+rnd()%9;vector<Bits> g(k);
        for(int j=0;j<k;j++){
            g[j].flip(j);int t=1+rnd()%90;
            for(int i=k;i<z;i++)if(rnd()%t==0)g[j].flip(i);
        }
        trial(z,g,false);
    }
    // A known tail of dimension > 21 is never enumerated. Unknown tails
    // are incomplete and may not advance an independent risk bound.
    for(int t=22;t<=72;t++){
        int n=t+5;Uniform u(n,t);Filtration f(n);vector<Bits> g(t);u.prior=&f;u.policy=2;
        for(int i=0;i<t;i++)g[i].flip(i);
        for(int step=0;step<2;step++){
            auto q=u.scan(g,{t,t+1,t+2,t+3,t+4},4,4,[](auto&,int){throw runtime_error("oversize tail");});
            if(q.complete!=bool(step))throw runtime_error("unreported completion");
            for(auto&v:g)f.put(v,1);
        }
    }
    cout<<"total "<<tests<<" enabled "<<enabled<<" proper "<<independent<<" homogeneous "<<chains<<" known "<<drops<<" extended "<<extended<<" tail tests 102\n";
}
