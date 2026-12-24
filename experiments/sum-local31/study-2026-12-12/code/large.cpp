// Exact minimum distance and A_d for three layers of monomial circulants.
// Edge numbers are original H columns. All paths represent actual graph edges.
// The fingerprint table keeps every entry and only retrieves candidates.
// Correctness does not depend on collision resistance.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <numeric>
using namespace std;
using U=uint64_t;
#include <bitset>
using Mask=bitset<256>;
using Word=vector<int>;
using Clock=chrono::steady_clock;
static auto origin=Clock::now();
static double sec(){return chrono::duration<double>(Clock::now()-origin).count();}
inline int wt(const Mask& s){return int(s.count());}
inline int first(const Mask& s){for(int i=0;i<256;i++)if(s.test(i))return i;throw logic_error("no colour");}
inline U mix(U x){
    x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;
    return x^(x>>31);
}
// The linear sketch is only a superset query; reconstruct from the full
// path(s) and verify all rows. Exact bitsets are used for all pruning.
static U keys[256];
static U compress(const Mask& m){
    U a=0;
    for(int i=0;i<256;i++)if(m.test(i))a^=keys[i];
    return a;
}
inline U tag(U a,int v){
#ifdef CONSTANT_KEY
    return 0;
#endif
    return mix(a^((U(v)+1)*0xd6e8feb86659fd93ull));
}
inline U tag(const Mask& m){return tag(compress(m),0);}
struct Bucket{
    // One word for the path and upper part of its key. Low address bits
    // are implicit. Collisions form chains and every match is reconstructed.
    static constexpr int cb=36;
    static constexpr U mask=(U(1)<<cb)-1;
    vector<int> head;
    vector<U> data,filter;
    vector<int> next;
    size_t bits=0;
    void reserve(size_t n){
        size_t m=8;while(m<n)m<<=1;
        if(m>size_t(1)<<31)throw runtime_error("table too large");
        head.assign(m,-1);data.clear();data.reserve(n);next.clear();next.reserve(n);
        size_t h=1;
        while(h*64<8*n && h<(1u<<17))h*=2;
        filter.assign(h,0);bits=h*64-1;
    }
    void add(U h,U code){
        if(code>mask)throw overflow_error("path storage");
        size_t i=(h>>26)&bits;
        filter[i>>6]|=U(1)<<(i&63);
        auto &q=head[h&(head.size()-1)];
        if(data.size()>=2147483646u)throw overflow_error("path count limit");
        data.push_back((h&~mask)|code);next.push_back(q);q=int(data.size())-1;
    }
    template<class F> void get(U h,const F& f)const{
        size_t i=(h>>26)&bits;
        if(!((filter[i>>6]>>(i&63))&1))return;
        for(int p=head[h&(head.size()-1)];p!=-1;p=next[p])
            if(!((h^data[p])&~mask))f(data[p]&mask);
    }
};

struct Exact{
    static constexpr int LIM=24,MAXZ=255,MAXL=8;
    int z=0,m=0,n=0,limit=24,layer[3]={0,1,2};
    struct Edge{int dst,color,id;};
    Edge adj[2*MAXZ][MAXL]{};
    int a0[MAXL]{},c0[MAXL]{},label[MAXL*MAXZ]{};
    Mask all=0;
    vector<string> h;
    long long one_paths=0,join_paths=0,probes=0,cand=0,packs=0;
    double witness_time=-1;
    bool stop=false,finished=false;
    set<Word> words;
    int d=0;
    struct Piece{Mask syn; Word es;};
    vector<Piece> root[LIM/2+1],trans[LIM/2+1];
    bool generated[LIM/2+1]{},smallbuilt[LIM/2+1]{};
    unique_ptr<Bucket> db[LIM/2+1],small_db[LIM/2+1];
    Word pack;
    bool taken[MAXL*MAXZ]{},used[2*MAXZ]{};
    string perm;
    Exact(const string& path,string order,int cap,bool at_first):limit(cap),stop(at_first),perm(order){
        ifstream f(path);string s;
        while(f>>s)h.push_back(s);
        if(h.empty()||h.size()%3||limit<2||limit>LIM||limit%2)throw runtime_error("need 3Z rows and an even cutoff 2..24");
        z=h.size()/3;n=h[0].size();m=n/z;
        if(n%z||m<2||m>MAXL||z>MAXZ)throw runtime_error("require 2..8 blocks and 1..255 rows per layer");
        for(auto& row:h)if(int(row.size())!=n||row.find_first_not_of("01")!=string::npos)throw runtime_error("bad H");
        s=order;sort(s.begin(),s.end());if(s!="012")throw runtime_error("layer order must permute 012");
        for(int i=0;i<3;i++)layer[i]=order[i]-'0';
        for(int i=0;i<z;i++){all.set(i);keys[i]=mix(i+90187);}
        for(int b=0;b<m;b++){
            int t[3]{};
            for(int q=0;q<3;q++){
                int x=-1;
                for(int j=0;j<z;j++)if(h[layer[q]*z+j][b*z]=='1'){
                    if(x>=0)throw runtime_error("non-monomial block");
                    x=j;
                }
                if(x<0)throw runtime_error("zero block");
                for(int k=0;k<z;k++)for(int j=0;j<z;j++){
                    if((h[layer[q]*z+j][b*z+k]=='1')!=(j==(x+k)%z))
                        throw runtime_error("not a circulant permutation");
                }
                t[q]=x;
            }
            a0[b]=t[0];c0[b]=t[2];
            for(int u=0;u<z;u++){
                int a=(t[0]+u)%z,e=z+(t[1]+u)%z,c=(t[2]+u)%z,id=b*z+u;
                adj[a][b]={e,c,id};adj[e][b]={a,c,id};label[id]=c;
            }
        }
        cout<<"I "<<n<<" "<<z<<" "<<m<<" "<<order<<" "<<limit<<"\n";
    }
    Mask rot(Mask s,int t)const{
        if(!t)return s;
        return ((s<<t)|(s>>(z-t)))&all;
    }
    int shift(int id,int t)const{return (id/z)*z+((id%z+t)%z);}
    Word rotate_word(const Word& a,int t)const{
        Word ans;ans.reserve(a.size());for(int id:a)ans.push_back(shift(id,t));
        sort(ans.begin(),ans.end());return ans;
    }
    Word norm(const Word& a)const{
        int b=*min_element(a.begin(),a.end())/z;Word ans;
        for(int id:a)if(id/z==b){
            Word x=rotate_word(a,(z-id%z)%z);
            if(ans.empty()||x<ans)ans=std::move(x);
        }
        return ans;
    }
    void accept(Word y){
        cand++;
        if(int(y.size())!=d)throw logic_error("length mismatch");
        sort(y.begin(),y.end());
        if(adjacent_find(y.begin(),y.end())!=y.end())return;
        for(auto& row:h){int s=0;for(int e:y)s^=row[e]-'0';if(s)return;}
        if(witness_time<0)witness_time=sec();
        words.insert(norm(y));
        if(stop)finished=true;
    }
    // Paths start at vertex A_0. A block label and current vertex determine the edge.
    template<class F>
    inline void paths(int v,int depth,int len,int lo,int start,int end,U code,U s,const F& emit){
        used[v]=true;
        int b0=depth?lo:start,b1=depth?m:end;
        for(int b=b0;b<b1;b++){
            const Edge &e=adj[v][b];
            if(used[e.dst])continue;
            U x=code|(U(b)<<(3*depth));U t=s^keys[e.color];
            if(depth+1==len)emit(x,t,e.dst);
            else paths(e.dst,depth+1,len,lo,start,end,x,t,emit);
            if(finished)break;
        }
        used[v]=false;
    }
    void unpack(U code,int len,int offset,Word& y)const{
        int v=0;
        for(int l=0;l<len;l++){
            Edge e=adj[v][code&7];code>>=3;
            y.push_back(shift(e.id,offset));v=e.dst;
        }
    }
    static size_t power(int b,int l){size_t v=1;while(l--)v*=b;return v;}
    // For one cycle, move an edge of the least occupied block type to A_0.
    void single(){
        int hlen=d/2;
        for(int b=0;b<m-1&&!finished;b++){
            Bucket hash;hash.reserve(power(m-b-1,hlen-1));
            paths(0,0,hlen,b,b,b+1,0,0,[&](U x,U t,int v){one_paths++;hash.add(tag(t,v),x);});
            if(hash.data.empty())continue;
            paths(0,0,hlen,b,b+1,m,0,0,[&](U x,U t,int v){
                one_paths++;probes++;
                hash.get(tag(t,v),[&](U u){
                    Word y;y.reserve(d);unpack(x,hlen,0,y);unpack(u,hlen,0,y);accept(std::move(y));
                });
            });
        }
    }
    // Simple cycles of a given short length, up to simultaneous translation.
    void cycles(int len){
        if(generated[len])return;
        generated[len]=true;
        set<Word> reps;
        Word a;
        auto dfs=[&](auto&& self,int v,int depth,int lo)->void{
            used[v]=true;
            for(int b=lo;b<m;b++){
                Edge e=adj[v][b];
                if(depth+1==len){
                    if(e.dst==0 && e.id!=a.front()){
                        a.push_back(e.id);reps.insert(norm(a));a.pop_back();
                    }
                }else if(!used[e.dst]){
                    a.push_back(e.id);self(self,e.dst,depth+1,depth?lo:b);a.pop_back();
                }
            }
            used[v]=false;
        };
        dfs(dfs,0,0,0);
        for(auto& y:reps){
            Mask s=0;for(int id:y)s^=Mask(1)<<label[id];
            root[len].push_back({s,y});
        }
        cout<<"C "<<len<<" "<<root[len].size()<<endl;
    }
    void expand(int len){
        cycles(len);
        if(smallbuilt[len])return;
        smallbuilt[len]=true;
        auto& a=trans[len];
        a.reserve(root[len].size()*z);
        for(auto &c:root[len]){
            for(int t=0;t<z;t++){
                Word b=rotate_word(c.es,t);
                if(t&&b==c.es)break;
                a.push_back({rot(c.syn,t),std::move(b)});
            }
        }
        small_db[len].reset(new Bucket);small_db[len]->reserve(a.size());
        for(size_t i=0;i<a.size();i++)small_db[len]->add(tag(a[i].syn),i);
    }
    void complete(int rest,Mask s){
        if(rest<=10){
            expand(rest);
            probes++;
            small_db[rest]->get(tag(s),[&](U i){
                Word y=pack;
                const auto& a=trans[rest][i].es;y.insert(y.end(),a.begin(),a.end());accept(std::move(y));
            });
            return;
        }
        // Every remaining solution touches each odd colour. Orient a required
        // edge as the first edge, then translate its A endpoint to zero.
        // Let the indexed arm be longer. It is shared by many complements.
        // An even circumference means both arms still end on the same side.
        int maxarm=m<=5?10:9;
        int hlen=min(rest-1,max(rest/2,min(maxarm,d/2-1))),c=first(s);
        int lookup=rest-hlen;
        if(!db[hlen]){
            db[hlen].reset(new Bucket);
            db[hlen]->reserve(m*power(m-1,hlen-1));
            paths(0,0,hlen,0,0,m,0,0,[&](U x,U t,int v){join_paths++;db[hlen]->add(tag(t,v),x);});
        }
        for(int b=0;b<m&&!finished;b++){
            int offset=(a0[b]+c+z-c0[b])%z;
            if(taken[shift(adj[0][b].id,offset)])continue;
            U goal=compress(rot(s,(z-offset)%z));
            paths(0,0,lookup,0,b,b+1,0,0,[&](U x,U t,int v){
                join_paths++;probes++;
                db[hlen]->get(tag(t^goal,v),[&](U u){
                    Word y=pack;y.reserve(d);unpack(x,lookup,offset,y);unpack(u,hlen,offset,y);
                    accept(std::move(y));
                });
            });
        }
    }
    // Select all but the longest cycle in nondescending order of length.
    // A nonempty proper zero-colour prefix is itself a shorter word, already
    // ruled out by the exhaustive lower layers.
    void multi(int rest,int lo,Mask s,int prev){
        if(!pack.empty()){
            packs++;
            if(s.none() || wt(s)>rest)return;
            complete(rest,s);
        }
        for(int len=lo;2*len<=rest&&!finished;len+=2){
            cycles(len);
            if(root[len].empty())continue;
            bool first_piece=pack.empty();
            if(!first_piece)expand(len);
            const auto &cs=first_piece?root[len]:trans[len];
            int begin=(len==lo&&prev>=0)?prev+1:0;
            for(int i=begin;i<int(cs.size())&&!finished;i++){
                auto& p=cs[i];
                auto t=s^p.syn;
                if(wt(t)>rest-len)continue;
                bool ok=true;
                for(int id:p.es)if(taken[id]){ok=false;break;}
                if(!ok)continue;
                for(int id:p.es){taken[id]=true;pack.push_back(id);}
                multi(rest-len,len,t,first_piece?-1:i);
                for(int id:p.es){taken[id]=false;pack.pop_back();}
            }
        }
    }
    void solve(){
        for(d=2;d<=limit;d+=2){
            auto begin=sec();one_paths=join_paths=probes=cand=packs=0;
            single();
            size_t single_orbits=words.size();
            if(!finished)multi(d,2,0,-1);
            cout<<"D "<<d<<" "<<one_paths<<" "<<join_paths<<" "<<packs<<" "<<probes<<" "<<cand<<" "<<single_orbits<<" "<<words.size()<<" "<<sec()-begin<<endl;
            if(!words.empty()){
                long long total=0;
                for(auto& y:words){
                    int period=1;while(period<z&&rotate_word(y,period)!=y)period++;
                    total+=period;cout<<"W "<<period;
                    for(int e:y)cout<<" "<<e+1;
                    cout<<"\n";
                }
                cout<<(stop?"MIN ":"ALL ")<<d<<" "<<words.size()<<" "<<total<<" "<<witness_time<<" "<<sec()<<"\n";
                return;
            }
        }
        cout<<"LOWER "<<limit+2<<" "<<sec()<<"\n";
    }
};
int main(int argc,char** argv){
    try{
        if(argc<2)throw runtime_error("cycles H.txt [layer order] [even cutoff] [first]");
        cout<<setprecision(10);
        Exact e(argv[1],argc>2?argv[2]:"012",argc>3?stoi(argv[3]):24,argc>4&&string(argv[4])=="first");
        e.solve();
    }catch(const exception& e){cerr<<e.what()<<"\n";return 2;}
}
