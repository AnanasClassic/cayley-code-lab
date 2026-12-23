#include "uniform.hpp"
#include <set>
#include <sstream>
using namespace coverage;
using Tuple=array<U,16>;
static Tuple pack(const Bits&x){Tuple t;copy(x.w,x.w+16,t.begin());return t;}
int total=0;long long tests=0,words=0,spans=0;
mt19937_64 rnd(9881038);
void verify_filter(vector<Bits> input,int n){
    Filtration w(n);
    for(auto &x:input)w.put(x,x.wt());
    vector<Bits> ps(n);vector<int> dims(n+1);set<Tuple> selected;
    stable_sort(input.begin(),input.end(),[](auto&x,auto&y){return x.wt()<y.wt();});
    for(auto x:input){
        auto y=x;
        for(int i=0;i<n;i++)if(y.at(i)){
            if(!ps[i].at(i)){
                selected.insert(pack(x));ps[i]=y;dims[x.wt()]++;break;
            }
            y.add(ps[i]);
        }
    }
    for(auto&x:w.ordered())if(selected.erase(pack(x))!=1)throw runtime_error("dependent basis");
    if(!selected.empty())throw runtime_error("basis incomplete");
    int q=0;
    for(int t=1;t<=n;t++){
        dims[t]+=dims[t-1];q+=dims[t];
        if(dims[t]!=w.dim(t))throw runtime_error("rank profile");
    }
    if(w.integral(n)!=q)throw runtime_error("rank sum");
    ++spans;
}
void trial(int n,vector<Bits> g,bool all){
    int r=g.size();Uniform u(n,r);
    vector<Bits> v(1);
    for(auto b:g){
        int l=v.size();
        for(int y=0;y<l;y++){auto x=v[y];x.add(b);v.push_back(x);}
    }
    vector<Bits> words0(v.begin()+1,v.end());
    shuffle(words0.begin(),words0.end(),rnd);
    verify_filter(words0,n);
    shuffle(g.begin(),g.end(),rnd);
    for(int part=0;part<(all?(1<<n):8);part++){
        Bits mask;vector<int> pos;
        int goal=all?0:rnd()%min(n+1,60);
        if(all){for(int i=0;i<n;i++)if(part&(1<<i)){pos.push_back(i);mask.flip(i);}}
        else while(int(pos.size())<goal){int i=rnd()%n;if(!mask.at(i)){mask.flip(i);pos.push_back(i);}}
        shuffle(pos.begin(),pos.end(),rnd);
        for(int a=0;a<=4;a++){
            int cap=(part+a)%3==0?n:1+int(rnd()%n);
            vector<Tuple> original,found;vector<Bits> row;
            for(int j=1;j<int(v.size());j++){
                Bits &x=v[j];int y=0;
                for(int l=0;l<(n+63)/64;l++)y+=pop(mask.w[l]&x.w[l]);
                if(y<=a&&x.wt()<=cap)original.push_back(pack(x));
            }
            auto q=u.scan(g,pos,a,cap,[&](const Bits&x,int wt){
                if(wt!=x.wt())throw runtime_error("weight");
                found.push_back(pack(x));row.push_back(x);
            });
            sort(original.begin(),original.end());sort(found.begin(),found.end());
            if(!q.complete||original!=found||int(original.size())!=q.hits)
                throw runtime_error("projection mismatch");
            if(!all||a==4)verify_filter(row,n);
            ++tests;words+=found.size();
        }
    }
    ++total;
}
int main(){
    int n,r;
    while(cin>>n>>r){
        vector<Bits> g(r);
        for(auto&b:g)cin>>b.w[0];
        if(!cin)throw runtime_error("reference inputs");
        trial(n,g,true);
    }
    cout<<"spaces "<<total<<" tests "<<tests<<" words "<<words<<" profiles "<<spans<<"\n";
    for(int z:{19,57,63,64,65,112,127,128,129,150,255,256,257,391,511,512,513,701,884,1023,1024})for(int rep=0;rep<12;rep++){
        int k=3+rnd()%10;vector<Bits> g(k);
        for(int j=0;j<k;j++){
            g[j].flip(j);int t=1+rnd()%20;
            for(int i=k;i<z;i++)if(rnd()%t==0)g[j].flip(i);
        }
        trial(z,g,false);
    }
    for(int i=0;i<2000;i++){
        int d=3+rnd()%40;vector<Bits> a(2*d);
        for(auto&x:a){do{x.w[0]=rnd()&((U(1)<<d)-1);}while(!x.w[0]);}
        verify_filter(a,d);
    }
    cout<<"total "<<total<<" tests "<<tests<<" words "<<words<<" profiles "<<spans<<"\n";
}
