// Exhaustive low-weight search for arbitrary sparse binary H, optional cyclic action.
// Intersections of active checks are typed by column. All branching is over
// originals, so duplicates in a row space never introduce false witnesses.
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
using Word=vector<int>;
using Clock=chrono::steady_clock;
static auto origin=Clock::now();
static double elapsed(){return chrono::duration<double>(Clock::now()-origin).count();}
inline int pc(U u){return __builtin_popcountll(u);}
inline int id(U u){return __builtin_ctzll(u);}
inline U low(U u){return u&-u;}
struct Enum {
    static constexpr int N=3072,M=2400,D=32,L=48,W=64;
    int m=0,n=0,z=1,cap=0,mode=0,sort_rule=0,node_maxdegree=0;
    int best=0;
    long long nodes=0,prunes=0,tested=0,hits=0;
    bool check=false,only=false,finished=false;
    vector<string> h;
    struct Row {int size=0;int v[L]{};} row[M];
    struct Col {int size=0;int r[D]{};U alt[D]{};} col[N];
    struct Mark {U bits=0;U free=~U(0);} mark[N];
    int degree[M]{},pos[64]{},path[W+1]{},block[N]{};
    U active[M]{},live=0;
    set<Word> words;
    double limit=0;
    Enum(const string& filename,int period,int bound,int rule,int order):z(period),cap(bound),mode(rule),sort_rule(order){
        ifstream f(filename);string a;
        while(f>>a)h.push_back(a);
        if(h.empty()||h.size()>M||h[0].size()>N||cap<=0||cap>W||mode<0||mode>5||order<0||order>4)throw runtime_error("shape or option");
        n=h[0].size();m=h.size();
        if(!n||z<1||n%z)throw runtime_error("period must divide n");
        check=getenv("VALIDATE")!=nullptr;
        for(int i=0;i<m;i++){
            const auto& s=h[i];
            if(int(s.size())!=n||s.find_first_not_of("01")!=string::npos)throw runtime_error("invalid H");
            for(int j=0;j<n;j++)if(s[j]=='1'){
                auto& b=row[i];auto& u=col[j];
                if(b.size>=L||u.size>=D)throw runtime_error("sparse solver row/column degree exceeded");
                b.v[b.size++]=j;u.r[u.size++]=i;
            }
            degree[i]=row[i].size;
        }
        if(z>1){
            multiset<string> a(h.begin(),h.end()),b;
            for(const auto& row:h){
                string t(n,'0');for(int j=0;j<n;j++)t[shift(j,1)]=row[j];b.insert(t);
            }
            if(a!=b)throw runtime_error("row set does not have requested symmetry");
        }
        // alt bit i,j: a different column touches both checks after v is removed.
        for(int v=0;v<n;v++){
            auto& e=col[v];
            for(int s=0;s<e.size;s++)for(int t=0;t<s;t++){
                auto& a=row[e.r[s]];auto& b=row[e.r[t]];
                for(int l=0;l<a.size;l++)if(a.v[l]!=v && binary_search(b.v,b.v+b.size,a.v[l])){
                    e.alt[s]|=U(1)<<t;e.alt[t]|=U(1)<<s;break;
                }
            }
        }
        iota(block,block+n/z,0);
        // Bucket order changes only the chosen representative of a word orbit.
        auto metric=[&](int v){
            int d=col[v].size,q=0;
            for(int i=0;i<d;i++)q+=10000/row[col[v].r[i]].size;
            switch(sort_rule){
                case 1:return d;case 2:return -d;
                case 3:return q;case 4:return -q;
                default:return 0;
            }
        };
        stable_sort(block,block+n/z,[&](int a,int b){return metric(a*z)>metric(b*z);});
        best=cap+1;
    }
    int shift(int v,int d)const{return v-v%z+(v%z+d)%z;}
    Word rotate_word(const Word& a,int d)const{
        Word b;for(int u:a)b.push_back(shift(u,d));sort(b.begin(),b.end());return b;
    }
    void accept(int t){
        Word w(path,path+t);sort(w.begin(),w.end());
        if(t<=0||t>best||adjacent_find(w.begin(),w.end())!=w.end())throw logic_error("non-simple support");
        for(const auto& a:h){int u=0;for(int i:w)u^=a[i]-'0';if(u)throw logic_error("bad support");}
        if(t<best){best=t;words.clear();}
        Word a=w;
        for(int v:w)if(v/z==w[0]/z)a=min(a,rotate_word(w,(z-v%z)%z));
        ++hits;words.insert(a);if(only)finished=true;
    }
    inline void ban(int v){
        mark[v]={0,0};
        const auto& e=col[v];
        for(int i=0;i<e.size;i++)--degree[e.r[i]];
    }
    inline void restore(int v){
        U b=0;
        const auto& e=col[v];
        for(int i=0;i<e.size;i++){int c=e.r[i];degree[c]++;b|=active[c];}
        mark[v]={b,~U(0)};
    }
    inline void toggle(int c,U bit){
        active[c]^=bit;
        const auto& a=row[c];
        for(int i=0;i<a.size;i++){auto& b=mark[a.v[i]];b.bits^=bit&b.free;}
    }
    inline U adj(int c)const{
        const auto& a=row[c];U u=0;
        for(int i=0;i<a.size;i++)u|=mark[a.v[i]].bits;
        return u;
    }
    inline void add(int v,U* bits){
        const auto& e=col[v];
        for(int i=0;i<e.size;i++){
            int c=e.r[i];bits[i]=active[c];
            if(bits[i]){toggle(c,bits[i]);live^=bits[i];}
        }
        for(int i=0;i<e.size;i++)if(!bits[i]){
            int c=e.r[i];U x=~live;
            if(!x)throw overflow_error("more than 64 live checks, certificate not issued");
            U bit=low(x);bits[i]=bit;pos[id(bit)]=c;toggle(c,bit);live|=bit;
        }
    }
    inline void undo(int v,const U* bits){
        const auto& e=col[v];
        // Restore bits removed by this column only after deleting the new ones.
        U newly=0;
        for(int i=0;i<e.size;i++){
            int c=e.r[i];if(active[c]){toggle(c,bits[i]);live^=bits[i];newly|=U(1)<<i;}
        }
        for(int i=0;i<e.size;i++)if(!(newly>>i&1)){
            int c=e.r[i];pos[id(bits[i])]=c;toggle(c,bits[i]);live|=bits[i];
        }
    }
    void validate(int t)const{
        U b=0;
        for(int i=0;i<m;i++){
            int q=0,r=0;
            for(int j=0;j<t;j++)q^=h[i][path[j]]-'0';
            for(int j=0;j<row[i].size;j++)r+=mark[row[i].v[j]].free!=0;
            if(q!=int(active[i]!=0)||r!=degree[i])throw logic_error("check status");
            if(active[i]){if((b&active[i])||pos[id(active[i])]!=i)throw logic_error("live bit");b|=active[i];}
        }
        if(b!=live)throw logic_error("live set");
        for(int j=0;j<n;j++){
            U x=0;for(int i=0;i<col[j].size;i++)x|=active[col[j].r[i]];
            if(mark[j].bits!=(x&mark[j].free))throw logic_error("incident set");
        }
    }
    // A lower bound in the child. Keep packed checks not toggled by v. Add
    // new odd checks only if no remaining variable can pair them with the pack.
    inline bool viable(int v,U packed,int slack)const{
        const U meet=mark[v].bits&packed;
        int need=!meet;
        if(need>slack)return false;
        U rem=packed^meet;
        auto& e=col[v];
        if(need+e.size<=slack)return true;
        U occupied=0;
        for(int j=0;j<e.size;j++){
            const int c=e.r[j];
            if(active[c]||(occupied>>j&1))continue;
            if(degree[c]<=1)return false;
            if(adj(c)&rem)continue;
            if(++need>slack)return false;
            occupied|=e.alt[j];
        }
        return true;
    }
    inline int choose(int b,U& packed,int& slack){
        U g[64],isolated=0,leaf=0;
        int which=-1,score=100000;
        for(U x=live;x;x&=x-1){
            int t=id(x),c=pos[t];U a=adj(c);if(!a)return -1;
            g[t]=a;
            int k=pc(a)-1;
            if(k==0)isolated|=low(x);
            else if(k==1)leaf|=low(x);
            int q=degree[c]*16-k;
            if(mode==1 || mode==3)q=degree[c]-k;
            if(mode==4)q=degree[c]*4-k;
            if(mode==5)q=degree[c]*8+k;
            if(q<score){score=q;which=c;}
        }
        packed=isolated;U rest=live^isolated;
        U y=leaf;
        while(y){U a=g[id(y)];packed|=low(y);y&=~a;rest&=~a;}
        while(rest){
            int j=-1,d=100;
            for(U x=rest;x;x&=x-1){
                int t=id(x),k=pc(g[t]&rest);if(k<d){j=t;d=k;if(d<=2)break;}
            }
            rest&=~g[j];packed|=U(1)<<j;
        }
        slack=b-pc(packed);if(slack<0)return -1;
        if((mode>=2 && slack==0)||(mode>=4&&slack==1)){
            int cost=degree[which]*64;
            for(U x=(slack?live:live^packed);x;x&=x-1){
                int c=pos[id(x)],u=0;
                for(int j=0;j<row[c].size;j++){
                    int v=row[c].v[j];if(!mark[v].free)continue;
                    if(viable(v,packed,slack))u++;
                    if(64*u-degree[c]>=cost)break;
                }
                if(u==0)return -1;
                if(u*64-degree[c]<cost){cost=u*64-degree[c];which=c;}
            }
        }
        return which;
    }
    void search(int t){
        nodes++;
        if(limit>0 && !(nodes&16383) && elapsed()>limit)throw runtime_error("search incomplete, time limit");
        if(check)validate(t);
        if(!live){accept(t);return;}
        int remaining=min(best,cap)-t;
        if(remaining<=0 || pc(live)>remaining*node_maxdegree)return;
        U packed;int slack=0;
        int c=choose(remaining,packed,slack);
        if(c<0){prunes++;return;}
        int removed[L],num=0;
        const auto& a=row[c];
        for(int i=0;i<a.size&&!finished;i++){
            int v=a.v[i];
            if(!mark[v].free)continue;
            tested++;
            // The chosen variable covers c. Even if its branch is ruled out,
            // it is absent from every later branch in this sibling list.
            int after=pc(live)+col[v].size-2*pc(mark[v].bits);
            bool go=after<=(min(best,cap)-t-1)*node_maxdegree;
            if(go&&mode>=2&&slack<=3)go=viable(v,packed,slack);
            ban(v);removed[num++]=v;
            if(go){
                U bits[D];path[t]=v;add(v,bits);search(t+1);undo(v,bits);
            }
        }
        for(int i=0;i<num;i++)restore(removed[i]);
    }
    void solve(){
        vector<int> mx(n/z+1,0);
        for(int i=n/z-1;i>=0;i--){
            mx[i]=mx[i+1];for(int j=0;j<z;j++)mx[i]=max(mx[i],col[block[i]*z+j].size);
        }
        for(int i=0;i<n/z&&!finished;i++){
            int v=block[i]*z;node_maxdegree=mx[i];
            path[0]=v;ban(v);U bits[D];add(v,bits);search(1);undo(v,bits);
            for(int j=1;j<z;j++)ban(v+j);
        }
        long long count=0;
        for(auto& word:words){
            int p=1;while(p<z && rotate_word(word,p)!=word)p++;
            count+=p;cout<<"W "<<p;for(int v:word)cout<<" "<<v+1;cout<<"\n";
        }
        cout<<(words.empty()?"LOWER":finished?"WITNESS":"EXACT")<<" "<<best<<" "<<count<<" "<<words.size()<<" "<<nodes<<" "<<tested<<" "<<prunes<<" "<<hits<<" "<<elapsed()<<endl;
    }
};
int main(int argc,char** argv){
    try{
        if(argc<4)throw runtime_error("irrexact H period cap [mode=4] [order=1] [seconds=0] [stop-after-one=0]");
        cout<<setprecision(11);
        unique_ptr<Enum> e(new Enum(argv[1],stoi(argv[2]),stoi(argv[3]),argc>4?stoi(argv[4]):4,argc>5?stoi(argv[5]):1));
        if(argc>6)e->limit=stod(argv[6]);
        if(argc>7)e->only=stoi(argv[7])!=0;
        e->solve();
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
