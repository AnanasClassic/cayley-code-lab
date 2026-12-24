// Accelerated *implementations* of random/evolutionary permutation search on binary parity checks.
// Modes fresh and incremental select the same generators. Replaying supplied permutations
// additionally cross-checks both against the reference implementation and returns its row order.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using I=uint16_t;
using VI=vector<I>;
void check(bool value,const char *label){if(!value)throw runtime_error(label);}
double now(){timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1.e-9*t.tv_nsec;}
struct Rnd {
    mt19937_64 g;
    explicit Rnd(U seed):g(seed){}
    U draw(){
        U x=g();
#ifdef CHECK_RAW_DRAWS
        cout<<"D "<<x<<"\n";
#endif
        return x;
    }
    // Uniform below a 32-bit bound. Reject the short tail in the low half.
    unsigned below(unsigned d){
        for(;;){
            uint64_t z=(draw()>>32)*d;
            if(uint32_t(z)>=d||uint32_t(z)>=uint32_t(-d)%d)return z>>32;
        }
    }
    void randomize(VI &v){
        iota(v.begin(),v.end(),0);
        for(int j=(int)v.size()-1;j>0;--j)swap(v[j],v[below(j+1)]);
    }
    double normal(){
        auto sym=[&](){return double(draw()>>11)*0x1p-52-1.;};
        for(;;){double x=sym(),y=sym(),s=x*x+y*y;if(0<s&&s<1)return x*sqrt(-2*log(s)/s);}
    }
};
template<int W> struct Word {
    array<U,W> a{};
    bool test(int i)const{return (a[i>>6]>>(i&63))&1;}
    void set(int i){a[i>>6]|=U(1)<<(i&63);}
    int weight()const{int s=0;for(U x:a)s+=__builtin_popcountll(x);return s;}
    void add(const Word&x){for(int j=0;j<W;++j)a[j]^=x.a[j];}
    template<class F> void each(F f) const{
        for(int w=0;w<W;++w)for(U x=a[w];x;x&=x-1)f((w<<6)+__builtin_ctzll(x));
    }
};
// Each basis row is a whole word of the original kernel, with a unique one
// among the basis columns. row[b] is indexed by id[b], never by the permutation.
template<int W> struct Basis {
    using WordT=Word<W>;
    int n=0,k=0;vector<WordT> row;
    VI id;vector<int> inv;
    void initialize(const vector<string>& H){
        n=int(H[0].size());
        vector<WordT> A(H.size());int r=0;
        for(int i=0;i<int(H.size());++i)for(int j=0;j<n;++j)if(H[i][j]=='1')A[i].set(j);
        vector<int> p;inv.assign(n,-1);
        for(int c=0;c<n;++c){
            int i=r;while(i<int(A.size())&&!A[i].test(c))++i;
            if(i==int(A.size())){inv[c]=int(id.size());id.push_back(c);continue;}
            swap(A[i],A[r]);
            for(i=0;i<int(A.size());++i)if(i!=r&&A[i].test(c))A[i].add(A[r]);
            p.push_back(c);++r;
        }
        k=n-r;check(k>0&&k<n,"need 0 < k < n");row.resize(k);
        for(int i=0;i<k;++i){
            row[i].set(id[i]);
            for(int j=0;j<r;++j)if(A[j].test(id[i]))row[i].set(p[j]);
        }
    }
    void pivot(int b,int e){
        check(inv[e]<0&&row[b].test(e),"invalid exchange");
        const auto src=row[b];
        for(int a=0;a<k;++a)if(row[a].test(e)&&a!=b)row[a].add(src);
        inv[id[b]]=-1;id[b]=I(e);inv[e]=b;
    }
    // Scan the requested order in reverse. Each accepted position is locked.
    int greedy(const VI& p,vector<uint8_t>& fixed){
        fixed.assign(k,0);int num=0,swaps=0;
        for(int z=n-1;z>=0&&num<k;--z){
            int e=p[z],b=inv[e];
            if(b<0){
                for(b=0;b<k;++b)if(!fixed[b]&&row[b].test(e))break;
                if(b==k)continue;
                pivot(b,e);++swaps;
            }
            fixed[b]=1;++num;
        }
        check(num==k,"greedy rank");return swaps;
    }
    // Single-element change of weight in the greedy basis of a binary matroid.
    int reprice(int e,int price,VI& score){
        int b=inv[e];bool up=price>score[e];score[e]=price;
        if(b<0&&up){
            int low=price,drop=-1;
            for(int j=0;j<k;++j)if(row[j].test(e)&&score[id[j]]<low){low=score[id[j]];drop=j;}
            if(drop>=0){pivot(drop,e);return 1;}
        }else if(b>=0&&!up){
            int high=price,add=-1;
            row[b].each([&](int j){if(score[j]>high){high=score[j];add=j;}});
            if(add>=0){pivot(b,add);return 1;}
        }
        return 0;
    }
    int child(const VI& old,const VI& p,VI& score){
        score.resize(n);for(int i=0;i<n;++i)score[old[i]]=2*i;
        int swaps=0;
        for(int i=0;i<n;++i)if(p[i]!=old[i])swaps+=reprice(p[i],2*i+1,score);
        return swaps;
    }
    bool same(const Basis&z) const{
        if(z.k!=k||z.n!=n)return false;
        for(int i=0;i<k;++i){
            int j=z.inv[id[i]];
            if(j<0||row[i].a!=z.row[j].a)return false;
        }
        return true;
    }
    // Return the first minimum by increasing nonpivot coordinate, as in KerZ2.
    array<int,3> fitness()const{
        int least=n+1,which=-1,total=0;
        for(int i=0;i<k;++i){
            int w=row[i].weight();total+=w;
            if(w<least||(w==least&&id[i]<id[which])){least=w;which=i;}
        }
        return {least,total,which};
    }
};
template<int W> struct Individual{
    VI perm;
    Basis<W> G;
    array<int,3> score{};
};
U hashitem(U h,U v){return (h^v)*1099511628211ULL;}
template<int W> struct Engine{
    using Member=Individual<W>;
    int n,k,r;Basis<W> start;
    vector<uint8_t> fixed;VI scores,labels,freepos,pivots,selecta;
    U work=0,changes=0,pivots_done=0,trace=0xcbf29ce484222325ULL,observed=0;
    double initial,limit;
    int best;
    bool audit;
    Engine(const vector<string>& h,double t,double budget,bool checks):initial(t),limit(budget),audit(checks){
        start.initialize(h);n=start.n;k=start.k;r=n-k;
        best=n+1;labels.resize(n);
    }
    void advance(Member&x,const Member*p,bool incremental){
        if(p&&incremental){
            x.G=p->G;
            changes+=x.G.child(p->perm,x.perm,scores);
            if(audit){
                auto fresh=start;fresh.greedy(x.perm,fixed);
                check(x.G.same(fresh),"child and fresh disagree");
            }
        }else{
            x.G=start;pivots_done+=x.G.greedy(x.perm,fixed);
        }
        x.score=x.G.fitness();
#ifdef CHECK_RAW_DRAWS
        cout<<"P "<<x.score[0]<<" "<<x.score[1];
        for(int e:x.perm)cout<<" "<<e;
        cout<<"\n";
#endif
        trace=hashitem(trace,(U(x.score[0])<<42)^(U(x.score[1])<<16)^x.G.id[x.score[2]]);
        ++work;
    }
    void emit(const Member&x){
        int w=x.score[0],j=x.score[2];if(w>=best)return;
        best=w;double t=now()-initial;
        cout<<"W "<<t<<" "<<w;
        x.G.row[j].each([](int a){cout<<" "<<a+1;});
        cout<<"\n"<<"A "<<work<<" "<<changes<<" "<<pivots_done<<" "<<trace<<"\n";
        ++observed;
    }
    void replay(){
        int g;cin>>g;check(bool(cin)&&g>0,"header");
        vector<Member> old,pop;
        for(int j=0;j<g;++j){
            int b;cin>>b;check(bool(cin)&&1<=b&&b<=10000,"batch");pop.resize(b);
            for(auto&x:pop){
                int parent;cin>>parent;check(parent>=-1&&parent<int(old.size()),"replay parent");
                x.perm.resize(n);fixed.assign(n,0);
                for(I &e:x.perm){cin>>e;check(bool(cin)&&e<n&&!fixed[e],"permutation");fixed[e]=1;}
                advance(x,parent>=0?&old[parent]:nullptr,true);
                auto& z=x.G;cout<<"R "<<x.score[0]<<" "<<x.score[1];
                for(int l:x.perm)if(z.inv[l]<0)cout<<" "<<l;
                for(int i:z.inv)if(i>=0)cout<<" "<<z.row[i].weight();
                z.row[x.score[2]].each([](int i){cout<<" "<<i;});
                cout<<"\n";
            }
            old.swap(pop);
        }
    }
    void prepare(const Member&p){
        pivots.clear();freepos.clear();
        for(int e:p.perm)if(p.G.inv[e]<0)pivots.push_back(e);
        for(int e=0;e<n;++e)if(p.G.inv[e]>=0)freepos.push_back(e);
    }
    void mutate(const Member&p,Member&x,Rnd& rng){
        int u=max(1,int(nearbyint(n/50.*(1+.2*rng.normal()))));
        iota(labels.begin(),labels.end(),0);selecta.resize(u);
        for(int j=0;j<u;++j)selecta[j]=pivots[rng.below(r)];
        for(int j=0;j<u;++j)swap(labels[selecta[j]],labels[freepos[rng.below(k)]]);
        for(int i=0;i<n;++i)x.perm[i]=labels[p.perm[i]];
    }
    void solve(string mode,U seed,U maxSteps){
        bool independent=mode=="rnd",quick=mode=="inc"||mode=="test";
        check(independent||quick||mode=="fresh","mode");
        int block=independent?1:100;
        vector<Member> pool(block),parents(10);
        for(auto&v:pool)v.perm.resize(n);
        U epoch=0;
        while(work<maxSteps&&(limit<=0||now()-initial<limit)){
            Rnd rng(seed+1000003*epoch++);
            for(int g=0;g<(independent?10000:100);++g){
                for(int j=0;j<block;++j){
                    if(work>=maxSteps||(limit>0&&now()-initial>=limit))goto finished;
                    auto& x=pool[j];
                    const Member *p=(independent||g==0)?nullptr:&parents[j/10];
                    if(!p)rng.randomize(x.perm);
                    else{if(j%10==0)prepare(*p);mutate(*p,x,rng);}
                    advance(x,p,quick);emit(x);
                    if(work%10000==0)cout<<"C "<<work<<" "<<trace<<" "<<best<<" "<<now()-initial<<"\n";
                }
                if(!independent&&g!=99){
                    array<int,100> ids;iota(ids.begin(),ids.end(),0);
                    stable_sort(ids.begin(),ids.end(),[&](int a,int b){auto&x=pool[a].score;auto&y=pool[b].score;
                        return x[0]<y[0]||(x[0]==y[0]&&x[1]<y[1]);});
                    for(int i=0;i<10;++i)swap(parents[i],pool[ids[i]]);
                    for(int j=0;j<10;++j)pool[ids[j]].perm.resize(n);
                }
            }
        }
        finished:
        cout<<"END "<<work<<" "<<trace<<" "<<changes<<" "<<pivots_done<<" "<<observed<<" "<<now()-initial<<"\n";
    }
};
template<int W>void dispatch(const vector<string>&h,string mode,U seed,U work,double t,double budget){
    Engine<W> a(h,t,budget,mode=="replay"||mode=="test");
    if(mode=="replay")a.replay();
    else a.solve(mode,seed,work);
}
int main(int argc,char **argv){
 try {
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(13);
    if(argc!=7&&argc!=3)throw runtime_error("permevo input mode [seed time start trials]");
    string mode=argv[2];if(argc==3&&mode!="replay")throw runtime_error("missing args");
    double t=argc==7?stod(argv[5]):0;if(!t)t=now();
    ifstream f(argv[1]);vector<string> h;string q;
    while(f>>q){
        check(q.size()<=1024&&(h.empty()||q.size()==h.front().size())&&q.find_first_not_of("01")==string::npos,"check rows");h.push_back(q);
    }
    check(!h.empty(),"empty input");
    U seed=argc==7?stoull(argv[3]):0,work=argc==7?stoull(argv[6]):0;
    double budget=argc==7?stod(argv[4]):0;
    int w=(int(h[0].size())+63)/64;
#define RUN(J) if(w<=J){dispatch<J>(h,mode,seed,work,t,budget);return 0;}
    RUN(1) RUN(2) RUN(3) RUN(4) RUN(5) RUN(6) RUN(7) RUN(8)
    RUN(9) RUN(10) RUN(11) RUN(12) RUN(13) RUN(14) RUN(15) RUN(16)
#undef RUN
    return 3;
 }catch(const exception&e){cerr<<e.what()<<"\n";return 2;}
}
