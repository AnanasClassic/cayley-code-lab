#pragma once
#include "cover_core.hpp"
#include <queue>
#include <unordered_map>
namespace layers {
using namespace ac;
struct Region {
    vector<int> t,u;  // systematic coordinates T and (if used) a dual support U containing T
};
struct Cell {
    Region region;
    int q=0,mult=1;
    I cost=0;
    int gain()const{return q+int(!region.u.empty()&&(q&1));}
    int size()const{return int(region.t.size());}
    const vector<int>&support()const{return region.u.empty()?region.t:region.u;}
};
struct Certificate {
    vector<Cell> cells;
    int b=0;
    I cost=inf;
    string name;
    void validate(Packing&mat,const Alloc &a,int W)const{
        vector<int>d(mat.n);int demand=0;Wide sum=0;
        for(auto&v:cells){
            if(v.size()!=mat.basis(v.region.t).rank||v.q<1||v.q>v.size()+1||v.mult<1)throw logic_error("cell rank");
            if(v.cost!=(name=="bz"?a.C[mat.k][v.q+mat.k-v.size()]:a.C[v.size()][v.q]))throw logic_error("cell cost");
            if(!v.region.u.empty()){
                Vec x=0;set<int> u;
                for(int j:v.region.u){
                    if(!u.insert(j).second)throw logic_error("repeated coordinate");
                    x^=mat.g.at(j);
                }
                if(x)throw logic_error("not a dual word");
                for(int j:v.region.t)if(!u.count(j))throw logic_error("not contained");
            }
            demand+=v.gain()*v.mult;sum+=v.cost;
            for(int j:v.support())if((d.at(j)+=v.mult)>b)throw logic_error("cell load");
        }
        bool complete=cells.size()==1&&cells[0].size()==mat.k&&cells[0].q==mat.k+1;
        if(b<1||sum!=cost||(!complete&&demand<=b*W))throw logic_error("invalid cover");
    }
    void plain(const Design&d,string method){
        b=d.best.b;cost=d.best.cost;name=method;
        cells.clear();
        for(size_t j=0;j<d.sets.size();j++){
            auto u=d.best.items[j];
            cells.push_back({{d.sets[j],{}},u.q,1,u.cost});
        }
    }
    void print(int W)const{
        cout<<"P "<<W<<" "<<cost<<" "<<b;
        for(auto&v:cells)cout<<":"<<v.size()<<","<<v.q;
        cout<<"\n";
        for(auto&v:cells){
            cout<<"T";for(int t:v.region.t)cout<<" "<<t+1;
            cout<<"\nA "<<v.mult;
            for(int u:v.region.u)cout<<" "<<u+1;
            cout<<"\n";
        }
    }
};
using Word=array<U,4>;
inline Word add(Word a,const Word&b){
    for(int j=0;j<4;j++)a[j]^=b[j];
    return a;
}
inline void toggle(Word&a,int i){a[i>>6]^=U(1)<<(i&63);}
inline bool has(const Word&a,int i){return (a[i>>6]>>(i&63))&1;}
inline int countbits(const Word&a){return pop(a[0])+pop(a[1])+pop(a[2])+pop(a[3]);}
struct Library {
    int n,k,r;
    Packing &mat;
    mt19937_64 rnd;
    vector<vector<Region>> types;
    int tried=0,pool=0;
    map<pair<int,int>,vector<Region>> bytype;
    Word rows[256]{};
    int piv[256]{},freecol[256]{};
    set<Word> seen;
    function<void()> watchdog;
    Library(Packing &p,const Code&src,U seed,function<void()>tick):
            n(p.n),k(p.k),r(n-k),mat(p),rnd(seed^0x379ba1125ULL),watchdog(tick){
        for(int i=0;i<r;i++){piv[i]=src.p[i];toggle(rows[i],piv[i]);}
        for(int i=0;i<k;i++){
            freecol[i]=src.f[i];
            for(int j=0;j<r;j++)if(src.a[i].at(j))toggle(rows[j],freecol[i]);
        }
    }
    int uniform(int v){return int((Wide(rnd()>>1)*v)>>63);}
    bool take(const Word&x){
        int w=countbits(x);++tried;
        if(w<max(2,k-4)||w>k+5)return false;
        int need=min(k,w-1);
        auto src=bytype.find({w,need});
        if(src!=bytype.end()&&src->second.size()>=24)return false;
        if(!seen.insert(x).second)return false;
        Basis a;Region cell;Vec v=0;
        for(int b=0;b<4;b++){
            U z=x[b];
            while(z){
                int j=64*b+__builtin_ctzll(z);z&=z-1;
                cell.u.push_back(j);v^=mat.g[j];
                if(a.insert(mat.g[j]))cell.t.push_back(j);
            }
        }
        if(v)throw logic_error("invalid parity identity");
        if(a.rank<max(1,k-6)||a.rank<need-2)return false;
        auto&list=bytype[{w,a.rank}];
        if(list.size()<24){list.push_back(move(cell));pool++;}
        return true;
    }
    void change(){
        for(int t=0;t<24;t++){
            int u=uniform(r),v=uniform(k);int col=freecol[v];
            if(!has(rows[u],col))continue;
            for(int j=0;j<r;j++)if(j!=u&&has(rows[j],col))rows[j]=add(rows[j],rows[u]);
            swap(freecol[v],piv[u]);break;
        }
    }
    void generate(int limit){
        if(!r||!k)return;
        // A random subset of order k/2 of the r pivot coordinates places
        // the expected total near k+1 on dense codes. At high rate sample
        // near the full subset and vary the systematic basis too.
        int order[256];iota(order,order+r,0);
        auto enough=[&](){auto p=bytype.find({k+1,k});return p!=bytype.end()&&p->second.size()>=20;};
        int rounds=0;
        while(tried<limit&&!enough()){
            if((rounds++&3)==0)watchdog();
            int h=k/2+1;
            if(h>=r-2 && r>=4){
                Word x{};for(int u=0;u<r;u++)x=add(x,rows[u]);
                take(x);
                for(int i=0;i<r;i++){
                    Word y=add(x,rows[i]);take(y);
                    for(int j=0;j<i;j++)take(add(y,rows[j]));
                }
                for(int t=0;t<max(2,r/5);t++)change();
            }else{
                h=clamp(h+uniform(5)-2,1,r);
                Word x{};
                for(int i=0;i<h;i++){
                    swap(order[i],order[i+uniform(r-i)]);
                    x=add(x,rows[order[i]]);
                }
                take(x);
                if(h<r)for(int j=0;j<64;j++){
                    int a=uniform(h),b=h+uniform(r-h);
                    x=add(add(x,rows[order[a]]),rows[order[b]]);
                    swap(order[a],order[b]);take(x);
                }
                change();
            }
            if(r<=10&&tried>=2*(1<<r))break;
        }
        // Keep a few good (support size, rank) types. Greedy order favours
        // even coverage, to leave room for the remaining ordinary sets.
        vector<tuple<int,int,int>> preferred;
        for(auto &entry:bytype){
            auto [w,s]=entry.first;
            if(!entry.second.empty())preferred.emplace_back(3*(k-s)+w-k-1,w,s);
        }
        sort(preferred.begin(),preferred.end());
        for(auto [score,w,s]:preferred){
            if(types.size()>=4)break;
            auto v=move(bytype[{w,s}]);
            int freq[256]{};
            for(int j=0;j<int(v.size());j++){
                int best=j,small=1000000;
                for(int i=j;i<int(v.size());i++){
                    int energy=0;
                    for(int t:v[i].u)energy+=freq[t]*freq[t]+freq[t];
                    if(energy<small)small=energy,best=i;
                }
                swap(v[j],v[best]);
                for(int t:v[j].u)freq[t]++;
            }
            types.push_back(move(v));
        }
    }
    void ordinary(int width){
        if(width<=0||width>k)return;
        vector<Region> a;
        for(int j=0;j<8;j++){
            Region v;
            for(int i=0;i<width;i++)v.t.push_back(freecol[i]);
            a.push_back(move(v));
            for(int t=0;t<6;t++)change();
            shuffle(freecol,freecol+k,rnd);
        }
        types.push_back(move(a));
    }
};
struct TailPlan{
    int a,lo,extra,base_low,left_low,base_high,left_high;
    I cost=inf;
    void append(Plan&p,const Alloc&c)const{
        for(int j=0;j<a;j++){
            int s=j<extra?base_high+(j<left_high):base_low+(j-extra<left_low);
            int q=lo+(j<extra);
            p.items.push_back({s,q,c.C[s][q]});
        }
    }
};
struct Candidate {
    int type,b,e,d,h;
    TailPlan tail;
    I cost;
    bool operator<(const Candidate&x)const{
        return tie(cost,b,e,type,d,h)<tie(x.cost,x.b,x.e,x.type,x.d,x.h);
    }
};
struct Synthesis {
    Library &lib;
    Global &a;
    int k,n,W;
    Certificate&best;
    vector<Candidate> pending;
    int proposals=0,packs=0;
    explicit Synthesis(Library&l,Global&g,Certificate &c):lib(l),a(g),k(g.k),n(g.n),W(g.W),best(c){}
    // Search near-balanced plain depths on the residual slots. Given a depth,
    // a size reduction s->s-1 costs 2^(k-s) binom(s-1,q-1). This supplies
    // an inexpensive rule for assigning the missing slots to individual lists.
    TailPlan tail(int q,int z,int m,int maxsize){
        if(q<=0)return {0,0,0,0,0,0,0,0};
        TailPlan p{};
        if(m<=0||m>q||z<q)return p;
        int lo=q/m,hi=(q+m-1)/m,r=q%m;
        if(hi>maxsize||maxsize<1)return p;
        int need=max(0,m*maxsize-z);
        if(need>60*m)return p;
        int lcount=m-r,hcount=r;
        int left=0,right=0;
        I cost=clamp_cost(Wide(lcount)*a.C[maxsize][lo]+Wide(hcount)*a.C[maxsize][hi]);
        auto price=[&](int s,int t)->I{
            if(s<=t||s<2)return inf;
            return a.C[s-1][t]-a.C[s][t];
        };
        while(need>0&&cost<best.cost){
            int ls=maxsize-left/lcount,hs=r?maxsize-right/r:0;
            I u=price(ls,lo),v=price(hs,hi);
            if(min(u,v)>=inf)return p;
            if(u<=v){
                int step=min(need,lcount);left+=step;cost=clamp_cost(cost+Wide(u)*step);need-=step;
            }else{
                int step=min(need,hcount);right+=step;cost=clamp_cost(cost+Wide(v)*step);need-=step;
            }
        }
        if(cost>=best.cost||need>0)return p;
        int bl=maxsize-(left+lcount-1)/lcount,bh=r?maxsize-(right+r-1)/r:0;
        return {m,lo,r,bl,(lcount-left%lcount)%lcount,bh,r?(r-right%r)%r:0,cost};
    }
    void propose(int type,int b,int e,int d){
        auto &v=lib.types[type];
        int s=v[0].t.size(),m=v[0].u.empty()?s:int(v[0].u.size());
        bool even=!v[0].u.empty();
        int mul=even?2:1;
        int freq[256]{};
        for(int i=0;i<e;i++){
            for(int j:(even?v[i].u:v[i].t))freq[j]+=d;
        }
        int width=0,slots=0,layers[33]{};
        for(int j=0;j<n;j++){
            if(freq[j]>b)return;
            int rem=b-freq[j];
            width+=rem>0;slots+=rem;layers[rem]++;
        }
        if(slots!=b*n-d*e*m)throw logic_error("weighted volume");
        width=min(k,width);
        int target=b*W+1,umin=mul*e*d;
        int cap=min((target+mul*d-1)/(mul*d)+1,e*((s+mul-1)/mul));
        int maxa=width?min(max(0,target-umin),min(64,slots/width+3)):0;
        int use[65]{};
        for(int cnt=1;cnt<=maxa;cnt++)for(int j=1;j<=b;j++)use[cnt]+=min(j,cnt)*layers[j];
        int begin=e;
        if(width==0)begin=max(e,(target+mul*d-1)/(mul*d));
        for(int h=begin;h<=cap;h++){
            int q=h/e,y=h%e;
            int lo=mul*q-(mul-1),hi=lo+(y?mul:0);
            if(hi>s)break;
            I cost=clamp_cost(Wide(e-y)*a.C[s][lo]+Wide(y)*a.C[s][hi]);
            if(cost>=best.cost)break;
            int remain=target-mul*d*h;
            if(remain<=0){
                pending.push_back({type,b,e,d,h,tail(0,0,0,0),cost});break;
            }
            if(width==0)continue;
            TailPlan win{};
            int amax=min(maxa,remain);
            for(int cnt=max(1,amin(remain,width,slots,amax));cnt<=amax;cnt++){
                if(use[cnt]<remain)continue;
                auto p=tail(remain,use[cnt],cnt,width);
                if(p.cost<win.cost)win=p;
            }
            if(cost+win.cost<best.cost)pending.push_back({type,b,e,d,h,win,cost+win.cost});
        }
    }
    static int amin(int q,int w,int z,int top){return max((q+w-1)/w,min(top,z/w-2));}
    bool construct(const Candidate&x,int retry){
        auto&v=lib.types[x.type];
        int mult=v[0].u.empty()?1:2;
        Certificate c;c.b=x.b;c.cost=x.cost;
        c.name=mult==2?(x.d==1?"parity":"scaled-parity"):"partition";
        int room[256];fill(room,room+n,x.b);
        for(int j=0;j<x.e;j++){
            auto&reg=v[(j+retry)%v.size()];
            int q=mult*(x.h/x.e+(j<x.h%x.e))-(mult-1);
            c.cells.push_back({reg,q,x.d,a.C[reg.t.size()][q]});
            for(int u:c.cells.back().support())if((room[u]-=x.d)<0)return false;
        }
        if(x.tail.a){
            Plan plain{1,{},x.tail.cost};x.tail.append(plain,a);
            vector<Vec> g2;vector<int> original;
            Basis spans;
            int levels=min(x.b,x.tail.a);
            for(int l=levels;l>0;l--)for(int u=0;u<n;u++)if(room[u]>=l){
                original.push_back(u);g2.push_back(lib.mat.g[u]);
                if(l==min(room[u],levels))spans.insert(lib.mat.g[u]);
            }
            if(!spans.rank)return false;
            for(auto t:plain.items)if(t.s>spans.rank)return false;
            Packing p(move(g2),spans.rank);Sets out;
            sort(plain.items.begin(),plain.items.end(),[](auto u,auto v){return u.s>v.s;});
            if(!p.pack(plain,out))return false;
            for(size_t i=0;i<out.size();i++){
                auto u=plain.items[i];
                for(int&j:out[i])j=original[j];
                c.cells.push_back({{out[i],{}},u.q,1,u.cost});
            }
        }
        c.validate(lib.mat,a,W);best=move(c);return true;
    }
    void solve(int B,string method){
        if(B<1||B>16)throw runtime_error("layer range");
        int parity=int(lib.types.size());
        if(method=="partition"||method=="combined"){
            for(int s=k;s>=max(k-3,1);s--)lib.ordinary(s);
        }
        for(int type=0;type<int(lib.types.size());type++){
            lib.watchdog();
            bool even=type<parity;
            for(int b=1;b<=B;b++){
                if(!even){
                    if(b>1)propose(type,b,1,b);
                    continue;
                }
                int maxe=method=="parity1"?1:min(b,int(lib.types[type].size()));
                for(int e=1;e<=maxe;e++){
                    propose(type,b,e,1);
                    if(method=="combined")for(int d=2;d*e<=b;d++)propose(type,b,e,d);
                }
            }
        }
        proposals=pending.size();
        sort(pending.begin(),pending.end());
        for(auto &x:pending){
            if(packs>=60)break;
            for(int j=0;j<min(3,int(lib.types[x.type].size()));j++){
                ++packs;lib.watchdog();
                if(construct(x,j))return;
            }
        }
    }
};
} // namespace layers
