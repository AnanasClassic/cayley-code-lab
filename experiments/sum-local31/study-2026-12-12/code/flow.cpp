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
        for(int v=0;v<n;v++)for(int u=0;u<v;u++){
            int c=0;
            for(int l=0;l<J;l++)c+=neighbors[v][l]==neighbors[u][l];
            if(c>=2)throw runtime_error("4-cycle unsupported");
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
    // All uses of price() require no 4-cycle. Along a branch the packed
    // old rows outside column v remain disjoint. A new demand is charged
    // only if no remaining packed row can share an available column with it.
    template<int D> inline bool price(int v,U P,int slack)const{
        U h=var[v].mask;
        int need=(P&h)?0:1;
        if(need>slack)return false;
        U rem=P&~h;
        for(int i=0;i<D;i++){
            int c=neighbors[v][i];
            if(!active[c] && !(adj(c)&rem) && ++need>slack)return false;
        }
        return true;
    }
    template<int D,int RULE> inline int choose(int rem,int t,U& P,int& slack){
        const int strategy=RULE%10;
        U g[64],isolated=0,leaf=0;
        int choice=-1,score=100000;
        for(U a=live;a;a&=a-1){
            int i=id(a);int c=row[i];U q=adj(c);
            if(!q)return -1;
            int k=pc(q)-1;U u=low(a);g[i]=q;
            isolated|=U(0-(k==0))&u;
            leaf|=U(0-(k==1))&u;
            int e=left[c];
            if constexpr(strategy==0)e=e*16-k;
            if constexpr(strategy==1)e=e-k;
            if constexpr(strategy==2)e=e*16-k+(k==0?16:0);
            if constexpr(strategy==3)e=e-3*k;
            if constexpr(strategy==4)e=e*2-3*k;
            if constexpr(strategy==5)e=e-k+(k==0?40:0);
            if constexpr(strategy==6)e=e*5-k*3+(k==0?7:0);
            if constexpr(strategy==7)e=4*e-3*k;
            if constexpr(strategy==8)e=4*e-k+(k==0?8:0);
            if constexpr(strategy==9)e=16*e-4*k+(k<2?24:0);
            if(e<score){score=e;choice=c;}
        }
        U packed=isolated,rest=live^isolated;
        U x=rest&leaf;
        while(x){U q=g[id(x)];packed|=low(x);x&=~q;rest&=~q;}
        while(rest){
            int y=-1,k=100;
            for(U q=rest;q;q&=q-1){int i=id(q);int w=pc(g[i]&rest);if(w<k){k=w;y=i;if(w<=2)break;}}
            rest&=~g[y];packed|=U(1)<<y;
        }
        P=packed;
        slack=rem-pc(packed);
        if(slack<0)return -1;
        constexpr int level=RULE/10;
        if constexpr(level==0 || level==1 || level==5 || level==6){
            if(slack<=(level==0||level==5?0:1)){
                int best=left[choice],cost=999;
                U v0=(level==0||level==5)?live:live^packed;
                if(!v0)v0=live;
                for(U m0=v0;m0;m0&=m0-1){
                    int w=row[id(m0)],num=0;
                    for(int i=0;i<L;i++){
                        int v=hp[w].val[i];
                        if(!var[v].allow)continue;
                        if(price<D>(v,P,slack))num++;
                        if(num>best)break;
                    }
                    if(!num)return -1;
                    int a=num*16-left[w];
                    if(a<cost){best=num;cost=a;choice=w;}
                }
            }
        }
        if constexpr((level>=2 && level<=4) || level>=7){
            if(slack==0){
                U free=live^packed;
                // Each unmarked check must be resolved by a column touching
                // P. Its admissible count equals its degree into P because
                // the graph has no parallel intersections.
                int mx=10;
                for(U a=free;a;a&=a-1){
                    int i=id(a),v=pc(g[i]&P);
                    if(!v)return -1;
                    if(v<mx){mx=v;choice=row[i];if(v==1)break;}
                }
            }
            if constexpr(level==3||level==4||level>=7){
                if(slack==1){
                    U free=live^packed;
                    int cost=999;
                    for(U a=free;a;a&=a-1){
                        int i=id(a),c=row[i];
                        int w=pc(g[i]&P);
                        int e=(level==3)?w*16+left[c]:w*2+left[c]-pc(g[i]);
                        if(e<cost){choice=c;cost=e;}
                    }
                }
            }
        }
        (void)t;
        return choice;
    }

    // Each column has an integral budget SCALE, split into a residual
    // and one signed payment at each incident row. Forbidden coordinates
    // have no cost condition. A dummy port is fixed to zero as well.
    static constexpr int SCALE=128,MAXY=1024,OFF=8192;
    struct Dual {
        short y[M][8];
        int cash[N+1];
        short value[M];
    } store[48]{};
    int startD=5,loops=7,orderD=0,modeD=0,formula=0;
    int64_t effort[48]{},called[48]{},skipped[48]{};
    int expensives=0;
    void config(){
        if(getenv("R1"))startD=atoi(getenv("R1"));
        if(getenv("R2"))loops=atoi(getenv("R2"));
        if(getenv("R3"))orderD=atoi(getenv("R3"));
        if(getenv("R4"))modeD=atoi(getenv("R4"));
        if(getenv("R5"))formula=atoi(getenv("R5"));
        if(startD<1||startD>40||loops<1||loops>96)throw runtime_error("invalid diffusion config");
        for(int t=0;t<48;t++)for(int j=0;j<=N;j++)store[t].cash[j]=SCALE;
    }
    inline int pass(Dual& h0,int c,int coupl){
        auto &v=hp[c].val;
        auto& y=h0.y[c];
        int d[8];
        int a=1<<27,b=1<<27,lo=0,neg=0;
        for(int j=0;j<8;j++){
            const int val=h0.cash[v[j]]+y[j];
            d[j]=val;
            const int u=abs(val);
            neg|=(val<0)<<j;
            b=min(b,max(a,u));
            if(u<a)lo=j;
            a=min(a,u);
        }
        const int mis=(active[c]!=0)^(__builtin_popcount(neg)&1);
        const int mag=min(((b-a)*coupl+128)/256+mis*a,MAXY);
        neg^=(1-mis)<<lo;
        int cost=(1-__builtin_popcount(neg))*mag;
        for(int j=0;j<8;j++){
            int u=(neg&(1<<j))?-mag:mag;
            y[j]=u;
            h0.cash[v[j]]=d[j]-u;
        }
        // N is a dummy port permanently fixed to zero.
        h0.cash[N]=OFF;
        h0.value[c]=cost;return cost;
    }
    int check_dual(const Dual& h0)const{
        int u[N+1]={};int total=0;
        for(int c=0;c<m;c++){
            int even=0,odd=1<<27;
            for(int j=0;j<8;j++){
                int old=even, y=h0.y[c][j];
                even=min(old,odd+y);odd=min(odd,old+y);
            }
            int lo=active[c]?odd:even;
            if(h0.value[c]!=lo)throw logic_error("cost");
            total+=lo;
            for(int j=0;j<L;j++)u[hp[c].val[j]]+=h0.y[c][j];
        }
        for(int v=0;v<n;v++)if(var[v].allow){
            if(u[v]+h0.cash[v]!=SCALE)throw logic_error("variable dual");
            total+=min(0,h0.cash[v]);
        }
        return total;
    }
    inline int bound(int t,int b,int& choice,int& maxcredit){
        Dual& s=store[t];
        const Dual& old=store[t-1];
        memcpy(s.y,old.y,sizeof(s.y[0])*m);
        for(int v=0;v<n;v++)s.cash[v]=var[v].allow?old.cash[v]:OFF;
        s.cash[N]=OFF;
        int best=0;
        int last=0;
        ++called[t];
        int ord[M];
        for(int j=0;j<m;j++)ord[j]=j;
        if(orderD&1){
            int d0=0;
            for(int j=0;j<m;j++)if(active[j])swap(ord[j],ord[d0++]);
        }
        int limit=loops;
        for(int r=0;r<limit;r++){
            effort[t]++;
            int val=0;
            int coupling=128;
            if(formula)coupling=formula;
            if(orderD==0){
                for(int i=0;i<m;i++)val+=pass(s,i,coupling);
            }else{
                int flip=(orderD&2)&&(r%2);
                for(int j=0;j<m;j++)val+=pass(s,ord[flip?m-1-j:j],coupling);
            }
            for(int v=0;v<n;v++)val+=min(0,s.cash[v]);
            if(debug && (nodes<800 || nodes%1024==0) && check_dual(s)!=val)throw logic_error("bad dual estimate");
            if(val>b*SCALE)return 1;
            if(val>best)best=val;
            last=val;
        }
        if(!modeD)return 0;
        int maxscore=-1000000;int slack=SCALE*b-last;
        for(U a=live;a;a&=a-1){
            int c=row[id(a)],surv=0,mn=1000000,hits=0,po=0;
            for(int j=0;j<L;j++){
                int v=hp[c].val[j];if(!var[v].allow)continue;
                int d=s.cash[v];mn=min(mn,d);
                if(d<=slack)surv++;
                hits+=min(256,max(0,d));
                po+=pc(var[v].mask)-1;
            }
            if(!surv)return 1;
            int q=0;
            switch(modeD){
              case 1:q=-surv*64+po*12+min(mn,0);break;
              case 2:q=-surv*128+po*24+hits;break;
              case 3:q=hits+po*128-128*surv;break;
              case 4:q=po*192-384*surv-min(mn,0);break;
              case 5:q=-surv*128+po*24-hits;break;
              case 6:q=-surv*128+po*24-hits+left[c]*128;break;
              default:q=choice==c?1:0;break;
            }
            if(q>maxscore){maxscore=q;choice=c;}
        }
        maxcredit=slack;
        return 0;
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
        U P=0;int slack=0;int c=choose<D,RULE>(b,t,P,slack);
        if(c<0){cut[t]++;return;}
        int credit=1000000000;
        if(t>=startD && bound(t,b,c,credit)){cut[t]++;skipped[t]++;return;}
        int nopt=0;int opts[8];U save[8];
        if(left[c]==1)++forced[t];
        for(int j=0;j<L;j++){
            int v=hp[c].val[j];
            if(!var[v].allow)continue;
            if constexpr(RULE>=20){
                if(slack<=((RULE>=50&&RULE<70)?1:2) && !price<D>(v,P,slack))continue;
            }
            if(store[t].cash[v]>credit)continue;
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
            case 31:run<D,31>(lo,hi);break;
            default:throw runtime_error("unknown mode");
        }
        cout<<"T";for(int j=1;j<=cap;j++)cout<<" "<<called[j]<<":"<<effort[j]<<":"<<skipped[j];cout<<endl;
        cout<<"P";for(int i=1;i<=cap;i++)cout<<" "<<counts[i]<<":"<<cut[i];cout<<"\n";
        cout<<(found?"WORD":"EXCLUDED")<<" "<<cap<<" "<<lo<<" "<<hi<<" "<<rule<<" "<<split<<" "<<shard<<" "<<shards<<" "<<front<<" "<<tasks<<" "<<signature<<" "<<nodes<<" "<<elapsed()<<endl;
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("branch H.txt J W rule [root-lo root-hi depth shard n-shards seconds]");
        cout<<setprecision(10);
        Search s(argv[1],stoi(argv[2]),stoi(argv[3]));s.rule=stoi(argv[4]);s.config();
        int lo=argc>5?stoi(argv[5]):0,hi=argc>6?stoi(argv[6]):s.L;
        s.split=argc>7?stoi(argv[7]):min(7,s.cap+1);
        s.shard=argc>8?stoi(argv[8]):0;s.shards=argc>9?stoi(argv[9]):1;
        if(argc>10)s.limit=stod(argv[10]);
        if(s.J==3)s.dispatch<3>(lo,hi);else s.dispatch<4>(lo,hi);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
