// Exact bounded-weight search over regular monomial QC matrices.
// The classical zero-syndrome problem has no coset or logical quotient.
// A projected conflict graph is updated with reversible masks.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
using U=uint64_t;
inline int pc(U x){return __builtin_popcountll(x);}
inline int id(U x){return __builtin_ctzll(x);}
inline U low(U x){return x&-x;}
inline U mix64(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;return x^(x>>31);}
using Clock=chrono::steady_clock;
const auto starttime=Clock::now();
inline double elapsed(){return chrono::duration<double>(Clock::now()-starttime).count();}
struct Search{
    static constexpr int N=1024,M=512;
    int n,m,z,J,L,cap,rule=0,split=7,shard=0,shards=1,root=0;
    int bw=0;
    double limit=0;
    struct Variable{U mask,allow;};
    struct Ports{unsigned short val[8];};
    Variable var[N+1]{};
    unsigned short neighbors[N][4]{};
    Ports hp[M]{};
    U active[M]{},live=0;
    unsigned short row[64]{};
    int left[M]{},used[48]{};
    int64_t counts[48]{},cut[48]{},forced[48]{},ns[48]{};
    long long nodes=0,front=0,tasks=0,hits=0;
    U signature=0;
    vector<string> h;
    bool found=false,debug=getenv("VALIDATE")!=nullptr;
    explicit Search(string file,int dim,int bound):J(dim),cap(bound){
        ifstream f(file);string x;while(f>>x)h.push_back(x);
        if(h.empty() || (J!=3&&J!=4)||h.size()%J||h.size()>M||cap<1||cap>40)throw runtime_error("invalid dimensions or cutoff");
        m=h.size();z=m/J;n=h[0].size();L=n/z;
        if(n>N || n%z || L<2 || L>8)throw runtime_error("invalid blocks");
        for(auto& u:h)if(int(u.size())!=n||u.find_first_not_of("01")!=string::npos)throw runtime_error("bad input");
        for(int i=0;i<m;i++)for(auto& u:hp[i].val)u=N;
        for(int b=0;b<L;b++)for(int l=0;l<J;l++){
            int t=-1;
            for(int i=0;i<z;i++)if(h[z*l+i][z*b]=='1'){
                if(t>=0)throw runtime_error("bad block");
                t=i;
            }
            if(t<0)throw runtime_error("zero block");
            for(int j=0;j<z;j++){
                int v=b*z+j,c=l*z+(j+t)%z;neighbors[v][l]=c;hp[c].val[b]=v;
                for(int i=0;i<z;i++)if((h[l*z+i][v]=='1')!=(i==(j+t)%z))throw runtime_error("non-circulant");
            }
        }
        if(rule==17||rule>=18){
            for(int v=0;v<n;v++)for(int u=0;u<v;u++){
                int c=0;
                for(int l=0;l<J;l++)c+=neighbors[v][l]==neighbors[u][l];
                if(c>=2)throw runtime_error("4-cycle unsupported by this rule");
            }
        }
        for(int i=0;i<m;i++)left[i]=L;
        for(int i=0;i<n;i++)var[i].allow=~U(0);
    }
    template<int D> inline U forbid(int v){
        U t=var[v].mask;
        var[v]={0,0};
        for(int i=0;i<D;i++)--left[neighbors[v][i]];
        return t;
    }
    template<int D> inline void renew(int v,U x){
        var[v]={x,~U(0)};for(int i=0;i<D;i++)++left[neighbors[v][i]];
    }
    inline void toggle(int c,U bit){
        active[c]^=bit;
        const auto &h0=hp[c];
        for(int b=0;b<8;b++){auto& v=var[h0.val[b]];v.mask^=v.allow&bit;}
    }
    inline U adj(int c)const{
        U v=0;
        for(int b=0;b<8;b++)v|=var[hp[c].val[b]].mask;
        return v;
    }
    template<int D> inline void add(int v,U* bits){
        // Never reuse a disappearing bit during a single column addition.
        U extra=~live,to=0;
        for(int l=0;l<D;l++){
            int c=neighbors[v][l];
            U bit=active[c];
            if(!bit){
                if(!extra)throw logic_error("too many odd checks");
                bit=low(extra);extra-=bit;row[id(bit)]=c;
            }
            bits[l]=bit;to|=bit;toggle(c,bit);
        }
        live^=to;
    }
    template<int D> inline void undo(int v,const U* bits){
        for(int l=0;l<D;l++){
            int c=neighbors[v][l];U b=bits[l];
            toggle(c,b);live^=b;if(active[c])row[id(b)]=c;
        }
    }
    void validate(int t)const{
        U a=0;
        for(int c=0;c<m;c++){
            int sy=0,f=0;
            for(int j=0;j<t;j++)sy^=h[c][used[j]]-'0';
            for(int b=0;b<L;b++)f+=var[hp[c].val[b]].allow!=0;
            if(f!=left[c]||bool(active[c])!=bool(sy)||(active[c]&&(row[id(active[c])]!=c||(a&active[c]))))throw logic_error("bad parity");
            a|=active[c];
        }
        if(a!=live)throw logic_error("odd set");
        for(int v=0;v<n;v++){
            U q=0;for(int j=0;j<J;j++)q|=active[neighbors[v][j]];
            if((q&var[v].allow)!=var[v].mask)throw logic_error("bad conflict graph");
        }
    }
    template<int D> inline bool legal(int v,U pack,int slack)const{
        U covered=var[v].mask;
        int needed=(pack&covered)?0:1;
        if(needed>slack)return false;
        U rem=pack & ~covered;
        // The new odd checks with no conflict against remaining packed
        // checks are pairwise disjoint when the input has no 4-cycle.
        for(int l=0;l<D;l++){
            int c=neighbors[v][l];
            if(active[c])continue;
            if(!(adj(c)&rem))if(++needed>slack)return false;
        }
        return true;
    }
    template<int D,int RULE> inline int choose(int rem,int t){
        U graph[64],isolated=0,leaf=0,degree2=0,degree3=0;
        int choice=-1,score=100000;
        for(U a=live;a;a&=a-1){
            int i=id(a);int c=row[i];U q=adj(c);
            if(!q)return -1;
            int k=pc(q)-1;U u=low(a);graph[i]=q;
            isolated|=U(0-(k==0))&u;
            leaf|=U(0-(k==1))&u;
            degree2|=U(0-(k==2))&u;
            degree3|=U(0-(k==3))&u;
            int e=left[c];
            if constexpr(RULE==7)e=e-k;
            else if constexpr(RULE==8)e=e-3*k;
            else if constexpr(RULE==9)e=64*e-k;
            else if constexpr(RULE==10)e=3*e-k;
            else if constexpr(RULE==11)e=2*e-k;
            else if constexpr(RULE==12)e=4*e-k;
            else if constexpr(RULE==13)e=e*16+(k==0?-16:-k);
            else if constexpr(RULE==14)e=e*16+(k==0?16:-k);
            else if constexpr(RULE==15)e=e*16-k+(i%3);
            else e=e*16-k;
            if(e<score){score=e;choice=c;}
        }
        U packed=isolated,rest=live^isolated;
        U x=rest&leaf;
        while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
        if constexpr(RULE==16||RULE==17||RULE==21){
            while(rest){
                int y=-1,k=100;
                for(U q=rest;q;q&=q-1){int i=id(q);int w=pc(graph[i]&rest);if(w<k){k=w;y=i;if(w<=2)break;}}
                rest&=~graph[y];packed|=U(1)<<y;
            }
        }else{
            x=rest&degree2;
            while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
            x=rest&degree3;
            while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
            while(rest){packed|=low(rest);rest&=~graph[id(rest)];}
        }
        int p=pc(packed);
        if(p>rem)return -1;
        if constexpr(RULE==18||RULE==19||RULE==20||RULE==17||RULE==21){
            if(p>=rem-((RULE==18||RULE==17)?0:1)){
                int best=left[choice],cost=999;
                U v0=(RULE==20||RULE==21)?live^packed:live;
                if(!v0)v0=live;
                for(U m0=v0;m0;m0&=m0-1){
                    int w=row[id(m0)],num=0;
                    for(int i=0;i<L;i++){
                        int v=hp[w].val[i];
                        if(!var[v].allow)continue;
                        if(legal<D>(v,packed,rem-p))num++;
                        if(num>best)break;
                    }
                    if(!num)return -1;
                    int a=num*16-left[w];
                    if(a<cost){best=num;cost=a;choice=w;}
                }
            }
        }
        (void)t;
        return choice;
    }

    template<int D,int RULE> void dfs(int t,U key){
        if(t==split && shards>1){
            ++front;
            if(int(key%shards)!=shard)return;
            tasks++;signature^=key;
        }
        ++nodes;counts[t]++;
        if(limit>0 && !(nodes&65535)&&elapsed()>limit)throw runtime_error("time limit");
        if(debug)validate(t);
        if(!live){
            found=true;bw=t;hits++;
            cout<<"W "<<t;
            for(int j=0;j<t;j++)cout<<" "<<(used[j]+1);
            cout<<endl;return;
        }
        int b=cap-t;
        if(b<=0||pc(live)>D*b){cut[t]++;return;}
        int c=choose<D,RULE>(b,t);
        if(c<0){cut[t]++;return;}
        int nopt=0;int opts[8];U save[8];
        if(left[c]==1)++forced[t];
        for(int j=0;j<L;j++){
            int v=hp[c].val[j];
            if(!var[v].allow)continue;
            opts[nopt]=v;save[nopt++]=forbid<D>(v);
            U bits[D];add<D>(v,bits);
            used[t]=v;
            dfs<D,RULE>(t+1,t<split?mix64(key+v+1):0);
            undo<D>(v,bits);
            if(found)break;
        }
        for(int j=0;j<nopt;j++)renew<D>(opts[j],save[j]);
    }
    template<int D,int RULE> void run(int a,int b){
        for(int v=0;v<a*z;v++)forbid<D>(v);
        for(root=a;root<b&&!found;root++){
            int v=root*z;
            U bits[D];used[0]=v;forbid<D>(v);add<D>(v,bits);
            long long t0=nodes;
            dfs<D,RULE>(1,mix64(root+112));
            undo<D>(v,bits);
            for(int t=1;t<z;t++)forbid<D>(v+t);
            cout<<"R "<<root<<" "<<nodes-t0<<" "<<elapsed()<<endl;
        }
    }
    template<int D> void dispatch(int lo,int hi){
        if(hi>L||lo>=hi||lo<0||shards<1||shard<0||shard>=shards||split<2||split>cap+1)throw runtime_error("bad ranges");
        switch(rule){
            case 3:run<D,3>(lo,hi);break;
            case 7:run<D,7>(lo,hi);break;
            case 8:run<D,8>(lo,hi);break;
            case 9:run<D,9>(lo,hi);break;
            case 10:run<D,10>(lo,hi);break;
            case 11:run<D,11>(lo,hi);break;
            case 12:run<D,12>(lo,hi);break;
            case 13:run<D,13>(lo,hi);break;
            case 14:run<D,14>(lo,hi);break;
            case 15:run<D,15>(lo,hi);break;
            case 16:run<D,16>(lo,hi);break;
            case 17:run<D,17>(lo,hi);break;
            case 18:run<D,18>(lo,hi);break;
            case 19:run<D,19>(lo,hi);break;
            case 20:run<D,20>(lo,hi);break;
            case 21:run<D,21>(lo,hi);break;
            default:throw runtime_error("unknown mode");
        }
        cout<<"P";for(int i=1;i<=cap;i++)cout<<" "<<counts[i]<<":"<<cut[i];cout<<"\n";
        cout<<(found?"WORD":"EXCLUDED")<<" "<<cap<<" "<<lo<<" "<<hi<<" "<<rule<<" "<<split<<" "<<shard<<" "<<shards<<" "<<front<<" "<<tasks<<" "<<signature<<" "<<nodes<<" "<<elapsed()<<endl;
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("branch H.txt J W rule [root-lo root-hi depth shard n-shards seconds]");
        cout<<setprecision(10);
        Search s(argv[1],stoi(argv[2]),stoi(argv[3]));s.rule=stoi(argv[4]);
        int lo=argc>5?stoi(argv[5]):0,hi=argc>6?stoi(argv[6]):s.L;
        s.split=argc>7?stoi(argv[7]):min(7,s.cap+1);
        s.shard=argc>8?stoi(argv[8]):0;s.shards=argc>9?stoi(argv[9]):1;
        if(argc>10)s.limit=stod(argv[10]);
        if(s.J==3)s.dispatch<3>(lo,hi);else s.dispatch<4>(lo,hi);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
