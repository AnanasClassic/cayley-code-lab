// Generated with cutgen.py. Rolling nearest crossing between two closed families.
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
#include <map>
#include <numeric>
// side 0 is the prefix scanned backwards, side 1 the suffix scanned forwards.
// Each record fixes its nonzero end group. All other nonzero groups are whole.
struct Row {
    int index=0, bits=0, tail=0;
    U start=0;
};
struct List {
    vector<Row> rows;
    U count=0;
    void append(Row r,U v){
        if(!v)return;
        r.start=count;count=add(count,v);
        rows.push_back(r);
    }
};
static U part(U a,U b,U cap){return add(a,mul((a+cap-1)/cap,b));}
static U pairprice(U a,U b,U cap){return min(part(a,b,cap),part(b,a,cap));}
// Run-length description of a Ferrers diagram. A run contains records of
// the same neighborhood. No expansion into individual vertices or batches.
using Big=__uint128_t;
struct Ferrers {
    struct Run{U start,degree;Big cost;};
    vector<Run> runs;
    U n=0,base=0,C=0;
    Big price=0,area=0;
    void append(U count,U degree){
        check(C&&count>0&&degree>0&&count<inf&&degree<inf,"Ferrers run");
        U i=(n+C-1)/C;n+=count;U j=(n+C-1)/C;
        area+=Big(count)*degree;
        check(n<inf,"list too large");
        if(j>i){
            if(!runs.empty())check(runs.back().degree>=degree,"degree order");
            runs.push_back({i,degree,price});
            price+=Big(j-i)*degree;
        }
    }
    pair<U,Big> cell(U i)const{
        check(i*C<n,"grid index");
        auto it=upper_bound(runs.begin(),runs.end(),i,[](U ix,const Run&r){return ix<r.start;});
        check(it!=runs.begin(),"grid run");
        const auto&r=*--it;
        return {r.degree,r.cost+Big(i-r.start+1)*r.degree-runs.front().degree};
    }
};
struct Peel {
    Ferrers F[2];
    int j=0,first=0;
    U price=0,count[2]{};
    void design(bool mixed){
        Big best=~Big(0);
        check(F[0].n&&F[1].n&&F[0].C==F[1].C&&F[0].area==F[1].area,"diagram");
        for(int s=0;s<2;s++){
            const Ferrers&X=F[s];const Ferrers&Y=F[1-s];
            check(X.runs.front().degree==Y.n,"diagram transposition");
            for(const auto&r:X.runs){
                U i=r.start;if(!mixed&&i)break;
                auto [d,x]=X.cell(i);
                U b=(d-1)/X.C;
                auto [e,y]=Y.cell(b);
                check(e>i*X.C,"empty cut");
                Big v=Big(X.n)+Y.n+x+y-Big(i)*b*X.C;
                if(v<best){best=v;first=s;count[0]=i;count[1]=b;}
            }
        }
        check(best<inf,"schedule too large");price=U(best);
    }
};

template<int R>struct Core{
    using K=Key<R>;
    struct Atom {K z;int bits;};
    using Alphabet=vector<vector<Atom>>;
    struct Side{
        int groups,degree;
        vector<vector<U>> ways;
        vector<Alphabet> symbols;
        vector<vector<int>> columns;
        vector<K> single;
        vector<int> first;
        vector<List> layers;
        void init(vector<vector<int>> A,const vector<K>&X,int d){
            groups=int(A.size());degree=d;columns=move(A);layers.resize(d+1);
            first.resize(groups+1);
            ways.assign(groups+1,vector<U>(d+1));ways[groups][0]=1;
            symbols.resize(groups);
            for(int i=0;i<groups;i++){
                first[i]=int(single.size());
                int g=int(columns[i].size());
                auto&w=symbols[i];w.resize(min(g,d)+1);
                for(int m=1;m<(1<<g);m++){
                    int k=__builtin_popcount(m);
                    if(k>d||(g!=1&&k%2))continue;
                    K z{};
                    for(int t=m;t;t&=t-1)z=z^X[columns[i][__builtin_ctz(t)]];
                    w[k].push_back({z,m});
                    if(g==1)single.push_back(z);
                }
            }
            first[groups]=int(single.size());
            for(int i=groups;i-->0;){
                auto&v=ways[i];auto&u=ways[i+1];v=u;
                for(int c=1;c<int(symbols[i].size());c++)if(!symbols[i][c].empty())
                    for(int j=c;j<=d;j++)v[j]=add(v[j],mul(u[j-c],symbols[i][c].size()));
            }
        }
        void decode(int d,U idx,vector<int>&ans)const{
            auto&r=layers[d].rows;
            check(idx<layers[d].count,"decoder range");
            auto it=upper_bound(r.begin(),r.end(),idx,[](U x,const Row&t){return x<t.start;});
            check(it!=r.begin(),"no record");
            auto&e=*--it;idx-=e.start;
            auto append=[&](int i,int m){
                for(;m;m&=m-1)ans.push_back(columns[i][__builtin_ctz(m)]);
            };
            append(e.index,e.bits);
            d=e.tail;
            for(int i=e.index+1;d&&i<groups;i++){
                int mc=min(d,int(symbols[i].size())-1);
                for(int c=1;c<=mc;c++){
                    U t=ways[i+1][d-c];
                    U size=mul(t,symbols[i][c].size());
                    if(idx>=size){idx-=size;continue;}
                    append(i,symbols[i][c][idx/t].bits);
                    idx%=t;d-=c;break;
                }
            }
            check(!idx&&!d,"decoder tail");
        }
    };
    int n=0,r=0,G=0,D=0,kind=0,power=0;
    double seconds=0;
    vector<K>Z;
    vector<vector<int>> blocks;
    Side side[2];
    Timer::time_point origin=Timer::now();
    double elapsed()const{return chrono::duration<double>(Timer::now()-origin).count();}
    U cap=0;
    void read(int length,int rank){
        n=length;r=rank;
        cin>>G>>D>>kind>>power>>seconds;
        check(cin.good()&&1<=n&&n<=200000&&0<=r&&r<=64*R&&G>=1&&G<=n&&D>=1&&D<=32&&
              kind>=0&&kind<=19&&power>=8&&power<=25&&seconds>=0,"header");
        engine=kind/5;kind%=5;
        cap=(1ull<<power)*7/10-1;Z.resize(n);
        for(auto&z:Z)for(int j=0;j<(r+63)/64;j++)cin>>z.x[j];
        blocks.resize(G);vector<bool>seen(n);
        for(auto&u:blocks){
            int m=0;cin>>m;check(m>=1&&m<=14,"group length");u.resize(m);
            for(int&j:u){
                cin>>j;check(bool(cin)&&j>=0&&j<n&&!seen[j],"group coordinates");seen[j]=true;
            }
        }
        check(count(seen.begin(),seen.end(),true)==n,"coverage");
        side[1].init(blocks,Z,D);auto rev=blocks;reverse(rev.begin(),rev.end());side[0].init(move(rev),Z,D);
        check(side[0].ways[0]==side[1].ways[0],"fwd reverse volume");
    }
    struct Entry {Row row;int w;U size;};
    struct State {
        U size[2]{};
        vector<Entry> rows[2];
        int pick=0;
    };
    using States=map<int,State>;
    struct Design {
        vector<State> tokens;
        vector<U> L,B;
        U volume=0;
        int kind=0;
    };
    vector<int> how;
    vector<Peel> peel;
    int engine=0;
    struct End {int coord;U cnt;Row row;};
    using Edges=array<vector<End>,2>;
    void chains(){
        vector<int> base(G+1);
        for(int i=0;i<G;i++)base[i+1]=base[i]+blocks[i].size();
        check(base.back()==n,"positions");
        // New lists are concatenations of independent components, grouped by the
        // location of a parity check with odd intersection, then by the boundary.
        U upper=expected;Big pairs=0;expected=0;library=0;
        for(int j=0;j<=D;j++){
            map<int,Edges> data;
            for(int s=0;s<=1;s++){
                List&L=side[s].layers[s?D-j:j];
                auto&V=L.rows;
                for(size_t a=0;a<V.size();a++){
                    Row r=V[a];U cnt=(a+1<V.size()?V[a+1].start:L.count)-r.start;
                    int id=0,t=s?n:-1;
                    if(r.index<G){
                        int g=s?r.index:G-1-r.index;
                        auto sz=blocks[g].size();
                        if(sz>1 && __builtin_popcount(r.bits)%2)id=g+1;
                        check(r.bits,"empty endpoint");
                        int mask=how[g]==2?(1<<sz)-1:r.bits;
                        t=base[g]+(s?__builtin_ctz(mask):31-__builtin_clz(mask));
                    }
                    data[id][s].push_back({t,cnt,r});
                }
                L=List{};
            }
            for(auto&kv:data){
                auto&v=kv.second;
                if(v[0].empty()||v[1].empty())continue;
                for(int s=0;s<=1;s++)stable_sort(v[s].begin(),v[s].end(),
                    [s](const End&a,const End&b){return s?a.coord>b.coord:a.coord<b.coord;});
                if(v[0].front().coord>=v[1].front().coord)continue;
                Peel H;H.j=j;
                for(int s=0;s<=1;s++){
                    auto&r=v[s];auto&o=v[1-s];
                    int b=o.size();U degree=0;
                    for(const auto&m:o)degree=add(degree,m.cnt);
                    check(degree<inf,"too many records");
                    List&L=side[s].layers[s?D-j:j];
                    Ferrers&f=H.F[s];f.C=cap;f.base=L.count;
                    for(auto&m:r){
                        while(b&&(s?m.coord<=o[b-1].coord:m.coord>=o[b-1].coord)){
                            --b;degree-=o[b].cnt;
                        }
                        if(!degree)break;
                        f.append(m.cnt,degree);L.append(m.row,m.cnt);
                    }
                    check(f.n&&f.n==L.count-f.base&&L.count<inf,"bad Ferrers order");
                }
                pairs+=H.F[0].area;
                H.design(engine>=2);
                expected=add(expected,H.price);library=add(library,add(H.F[0].n,H.F[1].n));
                peel.push_back(move(H));
            }
        }
        check(expected<inf&&expected<=upper,"large schedule");
        check((!side[0].ways[0][D])==peel.empty(),"no crossing");
        check(pairs>=side[0].ways[0][D],"incomplete diagram");
        if(kind<4&&side[0].ways[0][D]<inf)check(pairs==side[0].ways[0][D],"repetition");
        stable_sort(peel.begin(),peel.end(),[this](const Peel&a,const Peel&b){
            if(engine==3){
                long double u=static_cast<long double>(a.F[0].area)/a.price;
                long double v=static_cast<long double>(b.F[0].area)/b.price;
                if(u!=v)return u>v;
            }
            return a.price<b.price;
        });
    }
    void visit(int source,int j,U l,U h,U a,U b){
        check(l<h&&h-l<=cap&&a<b,"bad comparison window");
        s=source;w=s?D-j:j;t=D-w;from=l;
        table=Slots<R>{};table.maximum=I(power);table.init(min(10,power));
        ++passes;building=true;scan(s,w,l,h);
        if(!stop){building=false;scan(1-s,t,a,b);}
        peak=max(peak,U(table.size));probes+=table.probes;rehashes+=table.rehashes;
    }
    void process(Peel&H){
        int a=H.first,b=1-a;const auto&X=H.F[a];const auto&Y=H.F[b];
        U i=H.count[0],j=H.count[1];
        U before=touched;
        for(U z=0;z<i&&!stop;z++)
            visit(a,H.j,X.base+z*cap,X.base+(z+1)*cap,Y.base,Y.base+X.cell(z).first);
        if(stop)return;
        U top=X.cell(i).first;
        check(j*cap<top&&top-j*cap<=cap,"last block");
        for(U k=0;k<=j&&!stop;k++)
            visit(b,H.j,Y.base+k*cap,Y.base+min(top,(k+1)*cap),X.base+i*cap,X.base+Y.cell(k).first);
        check(stop||touched-before==H.price,"bad peeling price");
    }


    int uses[3]{};
    // A state records the identity of the common token and the occupied
    // weight strictly before it. Every prefix combines with every suffix.
    Design states(int block,int how){
        int g=int(blocks[block].size());
        States M;
        for(int s=0;s<2;s++){
            int i=s?block:G-1-block;
            auto&ways=side[s].ways[i+1];
            for(int m=1;m<(1<<g);m++){
                int c=__builtin_popcount(m);
                if(c>D||(g>1&&how!=0&&c%2))continue;
                int token=1,cost=1;
                if(g>1&&how==0){
                    int j=s?__builtin_ctz(m):31-__builtin_clz(m);
                    token=2*j+(s?c%2:(c-1)%2);
                }else if(g>1&&how==1){
                    int j=s?__builtin_ctz(m):31-__builtin_clz(m);
                    int v=m^(1<<j);
                    int h=s?__builtin_ctz(v):31-__builtin_clz(v);
                    token=(1<<j)|(1<<h);cost=2;
                }else if(g>1&&how==2){
                    token=m;cost=c;
                }
                for(int w=c;w<=D;w++)if(ways[w-c]){
                    int u=s?D-w:w-cost;
                    State&q=M[(token<<6)+u];
                    q.size[s]=add(q.size[s],ways[w-c]);
                    q.rows[s].push_back({{i,m,w-c},w,ways[w-c]});
                }
            }
        }
        Design out;out.kind=how;out.L.resize(D+1);out.B.resize(D+1);
        for(auto&kv:M){
            State&v=kv.second;
            if(!v.size[0]||!v.size[1])continue;
            int x=v.rows[0][0].w,y=D-v.rows[1][0].w;
            int k=(v.size[0]>v.size[1])||(v.size[0]==v.size[1]&&x==D&&y>0);
            v.pick=k;
            U&a=k?out.B[y]:out.L[x];
            a=add(a,v.size[k]);
            out.volume=add(out.volume,v.size[k]);
            out.tokens.push_back(move(v));
        }
        return out;
    }
    struct Cut {int index,first;U price;};
    vector<Cut> tasks;
    U expected=0,library=0;
    void plan(){
        vector<Design> all;
        vector<U>A(D+1),B(D+1);
        for(int i=0;i<G;i++){
            int t=kind<=2?kind:0;
            Design best=states(i,t);
            if(kind>=3&&blocks[i].size()>1)for(int how=1;how<3;how++){
                Design a=states(i,how);
                if(a.volume<best.volume)best=move(a);
            }
            for(int j=0;j<=D;j++){A[j]=add(A[j],best.L[j]);B[j]=add(B[j],best.B[j]);}
            how.push_back(best.kind);uses[best.kind]++;all.push_back(move(best));
        }
        A[0]=B[D]=1;
        auto charge=[&](int j){return pairprice(A[j],B[j],cap);};
        // An arbitrary binary orientation still crosses. Closure is needed
        // only for the volume lower bound. Keep changes strictly improving.
        if(kind==4){
            for(auto&x:A)check(x<inf,"volume");
            for(auto&x:B)check(x<inf,"volume");
            for(int k=0;k<8;k++){
                bool improved=false;
                for(auto&b:all)for(auto&v:b.tokens){
                    int x=v.rows[0][0].w,y=D-v.rows[1][0].w;
                    if(v.pick ? v.size[0]>=inf-A[x] : v.size[1]>=inf-B[y])continue;
                    U before=add(charge(x),charge(y));
                    if(v.pick){A[x]+=v.size[0];B[y]-=v.size[1];}
                    else {A[x]-=v.size[0];B[y]+=v.size[1];}
                    U after=add(charge(x),charge(y));
                    if(after<before){v.pick=1-v.pick;improved=true;}
                    else if(v.pick){A[x]-=v.size[0];B[y]+=v.size[1];}
                    else {A[x]+=v.size[0];B[y]-=v.size[1];}
                }
                if(!improved)break;
            }
        }
        side[0].layers[0].append({G,0,0},1);
        side[1].layers[0].append({G,0,0},1);
        for(auto&b:all)for(auto&v:b.tokens){
            int s=v.pick;
            for(auto&e:v.rows[s])side[s].layers[e.w].append(e.row,e.size);
        }
        for(int j=0;j<=D;j++){
            U v=A[j],w=B[j];
            if(!v||!w)continue;
            check(max(v,w)<inf&&v==side[0].layers[j].count&&w==side[1].layers[D-j].count,"total size");
            U a=part(v,w,cap),b=part(w,v,cap);
            int k=a>b||(a==b&&v>w);
            tasks.push_back({j,k,min(a,b)});
            expected=add(expected,min(a,b));library=add(library,add(v,w));
        }
        sort(tasks.begin(),tasks.end(),[&](const Cut&a,const Cut&b){
            return a.price!=b.price?a.price<b.price:a.index<b.index;
        });
        check((!side[0].ways[0][D])==tasks.empty(),"no crossing");
    }
    Slots<R> table;
    U from=0,until=0,offset=0,touched=0,collisions=0,passes=0,probes=0,rehashes=0,peak=0;
    bool building=false,stop=false;
    int w=0,t=0,s=0;
    vector<int> witness;
    bool hit(U stored,U streamed,K label){
        vector<int> a,b;
        side[s].decode(w,stored,a);
        side[building?s:1-s].decode(building?w:t,streamed,b);
        check(a.size()==size_t(w)&&b.size()==size_t(building?w:t),"record length");
        K y{};
        vector<bool> seen(n);
        for(int i:a){y=y^Z[i];seen[i]=!seen[i];}
        check(y==label,"first image");y=K{};
        for(int i:b){y=y^Z[i];seen[i]=!seen[i];}
        check(y==label,"second image");
        for(int i=0;i<n;i++)if(seen[i])witness.push_back(i+1);
        if(witness.empty())return false;
        check(int(witness.size())<=D,"cost of sum");stop=true;return true;
    }
    inline bool consume(K z){
        if(offset==until)return true;
        if(seconds&&!(touched&4095)&&elapsed()>=seconds){stop=true;return true;}
        U j=offset++;touched++;
        auto&q=table.slot(z);
        if(q.pos){
            ++collisions;
            if((!building||2*w<=D)&&hit(from+q.pos-1,j,z))return true;
        }else if(building){
            check(j>=from&&j-from<cap,"offset");
            check(table.insert(q,z,I(j-from+1),w),"storage");
        }
        return false;
    }
    bool enumerate(const Side&data,int start,int d,K z,U&skip){
        if(d==0){
            if(skip){--skip;return false;}
            return consume(z);
        }
        if(skip&&skip>=data.ways[start][d]){skip-=data.ways[start][d];return false;}
        if(d==1){
            auto&v=data.single;
            for(int j=data.first[start];j<int(v.size());j++){
                if(skip){--skip;continue;}
                if(consume(z^v[j]))return true;
            }
            return false;
        }
        for(int i=start;i<G;i++){
            if(!data.ways[i][d])break;
            int top=min(int(data.symbols[i].size())-1,d);
            for(int c=1;c<=top;c++)if(data.ways[i+1][d-c]){
                for(const auto&m:data.symbols[i][c])
                    if(enumerate(data,i+1,d-c,z^m.z,skip))return true;
            }
        }
        return false;
    }
    void scan(int j,int d,U a,U b){
        auto&list=side[j].layers[d];
        auto&v=list.rows;
        auto it=upper_bound(v.begin(),v.end(),a,[](U x,const Row&u){return x<u.start;});
        check(it!=v.begin(),"empty schedule");--it;
        U skip=a-it->start;offset=a;until=b;
        for(;it!=v.end()&&offset<b;it++){
            auto&e=*it;K z{};
            for(int m=e.bits;m;m&=m-1)z=z^Z[side[j].columns[e.index][__builtin_ctz(m)]];
            if(enumerate(side[j],e.index+1,e.tail,z,skip))break;
        }
        check(stop||offset==b,"incomplete scan");
    }
    void run(){
        plan();
        if(engine)chains();
        double planning=elapsed();
        if(engine){for(auto&task:peel){process(task);if(stop)break;}}
        else for(auto&u:tasks){
            s=u.first;w=s?D-u.index:u.index;t=D-w;
            U v=side[s].layers[w].count,q=side[1-s].layers[t].count;
            for(from=0;!stop&&from<v;from+=cap){
                table=Slots<R>{};table.maximum=I(power);table.init(min(10,power));
                U end=min(from+cap,v);
                ++passes;building=true;scan(s,w,from,end);
                if(!stop){building=false;scan(1-s,t,0,q);}
                peak=max(peak,U(table.size));probes+=table.probes;rehashes+=table.rehashes;
            }
            if(stop)break;
        }
        if(!stop)check(touched==expected,"incorrect price");
        cout<<"P "<<touched<<" "<<library<<" "<<passes<<" "<<peak<<" "<<collisions<<" "<<probes<<" "<<rehashes
            <<" "<<expected<<" "<<side[0].ways[0][D]<<" "<<planning<<" "<<elapsed()<<" "
            <<(witness.empty()?(stop?"time":"excluded"):"hit");
        for(int j:uses)cout<<" "<<j;
        cout<<'\n';
        if(!witness.empty()){
            cout<<"W "<<witness.size();
            for(int j:witness)cout<<" "<<j;
            cout<<'\n';
        }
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
