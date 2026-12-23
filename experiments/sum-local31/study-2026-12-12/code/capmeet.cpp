// Generated with tiergen.py. One decision threshold at a time.
// Shared list for products of even constraints and free coordinates.
// Input is a compressed binary linear image with a sequence of disjoint profiles.
// Each pattern appears at most once. An incumbent is verified outside the kernel too.
#include <cstdint>
#include <array>
#include <string>
#include <vector>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <chrono>
#include <limits>
#include <cmath>
using namespace std;
using U=uint64_t;
using I=uint32_t;
using Timer=chrono::steady_clock;
const U inf=U(1)<<60;
static void check(bool b,const char *why){
    if (!b)throw runtime_error(why);
}
static U add(U x,U y){return min(x+y,inf);}
static U mul(U x,U y){return U(min<__uint128_t>(__uint128_t(x)*y,inf));}
static U mix(U x){
    x^=x>>30;x*=0xbf58476d1ce4e5b9ull;
    x^=x>>27;x*=0x94d049bb133111ebull;
    return x^(x>>31);
}
template<int R> struct Key{
    array<U,R> x{};
    bool operator==(const Key&q)const{return x==q.x;}
    Key operator^(const Key&q)const{
        Key t;for(int i=0;i<R;i++)t.x[i]=x[i]^q.x[i];
        return t;
    }
    U hash()const{
        U v=x[0];for(int i=1;i<R;i++)v=(v*0x9e3779b97f4a7c15ull)^x[i];
        return mix(v);
    }
};
template<int R> struct Slots{
    using K=Key<R>;
    struct Cell{
        K key;
        I pos=0; // 1-based position. Zero means vacant.
        unsigned char wt=0;
    };
    vector<Cell> h;
    size_t mask=0,size=0;I power=0,maximum=0;
    U probes=0,rehashes=0;
    void init(I p){
        // Keep the new and old table below the caller's independent memory limit.
        power=p;h.assign(size_t(1)<<p,{});mask=h.size()-1;
    }
    Cell& slot(const K&key){
        size_t i=key.hash()&mask;
        for(;;){
            probes++;
            if(!h[i].pos||h[i].key==key)return h[i];
            i=(i+1)&mask;
        }
    }
    bool insert(Cell&c,const K&key,I pos,int cost){
        if(!c.pos&&size*10>=h.size()*7){
            if(power>=maximum)return false;
            vector<Cell> old;h.swap(old);init(power+1);
            for(const Cell&r:old)if(r.pos){slot(r.key)=r;rehashes++;}
            slot(key)={key,pos,static_cast<unsigned char>(cost)};
            size++;return true;
        }
        size+=!c.pos;c={key,pos,static_cast<unsigned char>(cost)};
        return true;
    }
};
struct Plan{
    vector<int> demand;
    int lower=0,price=0;
    U num=0;
};
template<int R> struct SetType{
    using K=Key<R>;
    struct Term{K key;I flags;};
    int step=0;
    vector<vector<int>> groups;
    vector<vector<vector<Term>>> options;
    vector<vector<U>> ways;
    vector<size_t> first;
    vector<K> atoms;
    void prepare(int highest,const vector<K>&Z){
        size_t m=groups.size();
        ways.assign(m+1,vector<U>(highest+1,0));ways[m][0]=1;
        options.resize(m);first.resize(m+1);
        for(size_t i=0;i<m;i++){
            int n=int(groups[i].size());
            int a=min(highest,n/step);
            auto&q=options[i];q.resize(a+1);
            for(I bits=1;bits<(1u<<n);bits++){
                int t=__builtin_popcount(bits);
                if(t%step||t/step>a)continue;
                K val;
                for(I rem=bits;rem;rem&=rem-1)val=val^Z[groups[i][__builtin_ctz(rem)]];
                q[t/step].push_back({val,bits});
            }
            first[i]=atoms.size();
            if(a>0)for(auto&term:q[1])atoms.push_back(term.key);
        }
        first[m]=atoms.size();
        for(size_t i=m;i-->0;){
            auto&x=ways[i];auto&y=ways[i+1];x=y;
            for(size_t d=1;d<options[i].size();d++)
                for(int j=int(d);j<=highest;j++)x[j]=add(x[j],mul(y[j-d],options[i][d].size()));
        }
    }
    void decode(int cost,U index,vector<int>&support)const{
        check(index<ways[0][cost],"unrank index");
        for(size_t i=0;i<groups.size()&&cost;i++){
            int last=min(cost,int(options[i].size())-1);
            for(int d=1;d<=last;d++){
                U factor=ways[i+1][cost-d];
                U total=mul(factor,options[i][d].size());
                if(index>=total){index-=total;continue;}
                const auto&v=options[i][d][index/factor];
                for(I b=v.flags;b;b&=b-1)support.push_back(groups[i][__builtin_ctz(b)]);
                index%=factor;cost-=d;break;
            }
        }
        check(cost==0 && index==0,"unrank residue");
    }
};
template<int R>struct Core{
    using K=Key<R>;
    vector<K> Z;
    vector<SetType<R>> types;
    vector<Plan> plans;
    vector<U> begins;
    vector<int> future;
    Slots<R> table;
    vector<int> answer;
    int n=0,r=0,T=0,D=0,initial=0,best=0,lower=1,price=0,nextcost=0,complete=0;
    U visits=0,limit=0,collisions=0;
    Timer::time_point start=Timer::now();
    string why="stages";
    double deadline=0.;
    const Plan *current=nullptr;
    double elapsed()const{return chrono::duration<double>(Timer::now()-start).count();}
    void read(int length,int rank){
        n=length;r=rank;
        int blocks=0,power=0;
        cin>>T>>D>>initial>>limit>>power>>deadline>>blocks;
        check(cin.good()&&n>=1&&n<=200000&&r>=0&&r<=R*64&&T>=1&&T<=12&&D>=1&&D<=50&&
            initial>=1&&initial<=n&&limit<(1ull<<32)&&power>=8&&power<=25&&deadline>=0&&blocks>=1&&blocks<=50000,
            "dimensions");
        if(limit==0)limit=inf;
        best=initial;
        table.maximum=I(power);table.init(min(10,power));
        Z.resize(n);
        for(auto&z:Z)for(int j=0;j<(r+63)/64;j++)cin>>z.x[j];
        types.resize(T);vector<int> seen(n);
        for(auto&t:types){
            int m=0;cin>>t.step>>m;
            check((t.step==1||t.step==2)&&m>=0&&m<=n,"item class");
            t.groups.resize(m);
            for(auto&b:t.groups){
                int len=0;cin>>len;
                check((t.step==1&&len==1)||(t.step==2&&len>=2&&len<=14),"local size");
                b.resize(len);
                for(auto&j:b){
                    cin>>j;
                    check(0<=j&&j<n&&!seen[j]++,"partition");
                }
            }
        }
        check(count(seen.begin(),seen.end(),1)==n,"unassigned coordinate");
        plans.resize(blocks);
        vector<int> cap(T);int l=1;
        for(auto&p:plans){
            cin>>p.lower>>p.num;
            p.demand.resize(T);
            for(int j=0;j<T;j++){
                cin>>p.demand[j];
                check(0<=p.demand[j]&&p.demand[j]<=D,"profile demand");
                p.price+=types[j].step*p.demand[j];
                cap[j]=max(cap[j],p.demand[j]);
            }
            check(bool(cin)&&p.lower>=l&&p.lower<=D+1&&p.num>0&&p.price<=D,"profile");
            l=p.lower;
        }
        for(int j=0;j<T;j++)types[j].prepare(cap[j],Z);
        U total=0;
        for(const auto&p:plans){
            U w=1;
            for(int j=0;j<T;j++)w=mul(w,types[j].ways[0][p.demand[j]]);
            check(w==p.num,"profile volume");
            begins.push_back(total);total=add(total,w);
        }
        future.resize(blocks);
        for(int i=blocks-1;i>=0;i--)
            future[i]=min(i+1<blocks?future[i+1]:D+1,plans[i].price);
    }
    vector<int> decode(U no)const{
        size_t j=upper_bound(begins.begin(),begins.end(),no)-begins.begin()-1;
        auto&x=plans[j];U id=no-begins[j];
        vector<int> support;
        for(int i=T-1;i>=0;i--){
            int z=x.demand[i];U v=types[i].ways[0][z];
            if(z)types[i].decode(z,id%v,support);
            id/=v;
        }
        check(!id&&int(support.size())==x.price,"decode");
        return support;
    }
    void update(U id1,U id2,K z){
        vector<int> q(n);
        for(U id:{id1,id2}){
            K u;
            for(int i:decode(id)){q[i]^=1;u=u^Z[i];}
            check(u==z,"wrong label");
        }
        vector<int> S;
        for(int i=0;i<n;i++)if(q[i])S.push_back(i+1);
        check(int(S.size())<best&&int(S.size())>=lower,"collision");
        best=int(S.size());answer=S;
        cout<<"W "<<visits<<" "<<elapsed()<<" "<<best;
        for(int i:S)cout<<" "<<i;
        cout<<'\n';
    }
    U storage=0,from=0,until=0,touched=0,emitted=0,skip=0;
    int passes=0;
    inline bool consume(K z){
        if(visits==until && 2*price!=D && price==plans[0].price){why="range";return true;}
        U no=visits++;emitted++;
        if(skip){--skip;--emitted;return false;}
        if(deadline && !(touched&4095) && elapsed()>=deadline){why="time";return true;}
        if(touched>=limit){why="record";return true;}
        ++touched;
        auto&q=table.slot(z);
        if(q.pos){
            ++collisions;
            if(q.wt+price<best){
                update(from+q.pos-1,no,z);
                why="hit";return true;
            }
        }
        // Exactly the first range in this pass is ever inserted.
        if(no<until && !q.pos){
            check(no>=from && no-from<(1ull<<30),"window id");
            if(!table.insert(q,z,I(no-from+1),price))throw runtime_error("planned capacity");
        }
        return false;
    }

    inline bool fastforward(int idx,int start,int d){
        if(!skip)return false;
        U ways=types[idx].ways[start][d];
        for(int i=idx+1;i<T;i++)ways=mul(ways,types[i].ways[0][current->demand[i]]);
        if(ways>skip)return false;
        visits+=ways;skip-=ways;return true;
    }
    inline bool section(int idx,K z){
        while(idx<T&&!current->demand[idx])idx++;
        if(idx==T)return consume(z);
        return recurse(idx,0,current->demand[idx],z);
    }
    bool recurse(int idx,int start,int d,K z){
        const auto&t=types[idx];
        if(skip&&fastforward(idx,start,d))return false;
        if(d==1){
            auto&v=t.atoms;
            for(size_t j=t.first[start];j<v.size();j++)if(section(idx+1,z^v[j]))return true;
            return false;
        }
        for(size_t i=start;i<t.groups.size();i++){
            if(!t.ways[i][d])break;
            const auto&opts=t.options[i];
            int last=min(d,int(opts.size())-1);
            for(int a=1;a<=last;a++)if(t.ways[i+1][d-a]){
                for(const auto&v:opts[a]){
                    bool quit=a==d?section(idx+1,z^v.key):recurse(idx,int(i+1),d-a,z^v.key);
                    if(quit)return true;
                }
            }
        }
        return false;
    }
    void run(){
        check(best==D+1,"use a decision threshold");
        U total=0;storage=0;
        int costA=plans[0].price;int costB=D-costA;
        bool switchSide=false;
        for(auto&p:plans){
            check(p.price==costA||p.price==costB,"non-complementary weights");
            if(p.price==costA){
                check(!switchSide,"disordered plan");
                storage=add(storage,p.num);
            }else switchSide=true;
            total=add(total,p.num);
        }
        check(storage>0&&total<inf,"too many patterns");
        check(switchSide||costA==costB,"no probes");
        U capacity=((1ull<<table.maximum)*7)/10-1;
        size_t peak=0;U probes=0,rehash=0;
        bool stop=false;
        for(from=0;from<storage;from=until){
            passes++;until=min(storage,from+capacity);
            if(passes>1){
                peak=max(peak,table.size);probes+=table.probes;rehash+=table.rehashes;
                auto p=table.maximum;table=Slots<R>{};table.maximum=p;table.init(min(10u,p));
            }
            visits=from;skip=0;
            for(size_t i=0;i<plans.size();i++){
                auto&p=plans[i];
                auto startAt=begins[i];
                if(startAt+p.num<=from)continue;
                if(costA!=costB&&p.price==costA&&startAt>=until)continue;
                if(startAt+p.num<=visits)continue;
                current=&p;price=p.price;
                visits=startAt;skip=(startAt<from?from-startAt:0);
                if(section(0,K{})){
                    if(why=="range"){why="stages";continue;}
                    stop=true;break;
                }
                check(visits==startAt+p.num,"wrong volume");
            }
            if(stop)break;
            check(visits==total,"incomplete partition");
        }
        if(!stop)why="excluded";
        peak=max(peak,table.size);probes+=table.probes;rehash+=table.rehashes;
        cout<<"P "<<touched<<" "<<emitted<<" "<<passes<<" "<<peak<<" "<<collisions<<" "<<probes<<" "<<rehash
         <<" "<<total<<" "<<storage<<" "<<elapsed()<<" "<<why<<'\n';
    }

};
template<int R> void solve(int n,int r){
    Core<R> s;
    s.read(n,r);
    s.run();
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(12);
    try{
        int n=0,r=0;
        if(!(cin>>n>>r))throw runtime_error("missing dimensions");
        if(r<=64)solve<1>(n,r);
        else if(r<=128)solve<2>(n,r);
        else if(r<=256)solve<4>(n,r);
        else if(r<=512)solve<8>(n,r);
        else solve<16>(n,r);
    }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
