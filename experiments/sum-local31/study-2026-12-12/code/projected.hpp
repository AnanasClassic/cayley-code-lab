#pragma once
// Exact enumeration in a coordinate projection longer than an information set.
// All projective constraints are derived by Gaussian elimination on G, even
// when the projection is not injective. Enumerate all lifts in that case.
#include "cover_core.hpp"
#include <array>
#include <functional>
#include <memory>
#include <numeric>
namespace proj {
using namespace ac;
constexpr int MAXC=22, MAXTAIL=12, MAXPOS=240;
constexpr int MAXREC=5000000;
inline I choose_sat(int n,int m){
    if(n<0||m<0||m>n)return 0;
    Wide a=1;for(int j=1;j<=min(m,n-m);j++){a=a*(n+1-j)/j;if(a>=inf)return inf;}
    return I(a);
}
struct Point {
    uint32_t key=0;U v[2]{};
};
struct Region {
    int m=0,k=0,n=0,c=0,s=0,tail=0;
    bool even=false;
    vector<int> pos,out;
    Point elt[MAXPOS]{};
    vector<Point> lifts;
    // s = rank(G|U), c = m-s, tail = k-s.
    explicit Region(const vector<Vec>&g,int K,const vector<int>&u):m(u.size()),k(K),n(g.size()),pos(u){
        if(!m||m>MAXPOS||m>n||n>256||k>128||n-m>128)throw runtime_error("projection size");
        int selected[256]{};vector<int>basis,dep;
        Basis a;Vec parity=0;
        for(int i=0;i<m;i++){
            int t=u[i];
            if(t<0||t>=n||selected[t])throw logic_error("projection coordinates");
            selected[t]=1;parity^=g[t];
            if(a.insert(g[t]))basis.push_back(i);else dep.push_back(i);
        }
        even=!parity;s=a.rank;c=m-s;tail=k-s;
        if(tail>MAXTAIL||c>MAXC)throw runtime_error("projection rank limit");
        for(int j=0;j<c;j++){
            uint32_t bit=1u<<j;
            elt[dep[j]].key=bit;Vec b=0;
            if(!a.express(g[u[dep[j]]],b))throw logic_error("dependency");
            while(b){elt[basis[bitof(b)]].key|=bit;b&=b-1;}
        }
        for(int j=0;j<n;j++)if(!selected[j]){out.push_back(j);a.insert(g[j]);}
        if(a.rank!=k)throw logic_error("global rank");
        Point extra[MAXTAIL]{};
        for(int j=0;j<n-m;j++){
            Vec b=0;if(!a.express(g[out[j]],b))throw logic_error("extension");
            while(b){
                int f=bitof(b);b&=b-1;
                auto &rec=f<s?elt[basis[f]]:extra[f-s];
                rec.v[j>>6]|=U(1)<<(j&63);
            }
        }
        lifts.resize(1<<tail);
        for(int j=1;j<(1<<tail);j++)for(int t=0;t<2;t++)lifts[j].v[t]=lifts[j&(j-1)].v[t]^extra[__builtin_ctz(j)].v[t];
    }
};
struct Work {
    I builds=0,probes=0,encounters=0,matches=0,tests=0;
    int peak=0;
    Work&operator+=(const Work&z){
        builds+=z.builds;probes+=z.probes;encounters+=z.encounters;
        matches+=z.matches;tests+=z.tests;peak=max(peak,z.peak);
        return *this;
    }
};
template<int D> struct V {
    U x[D]{};
    uint32_t key=0;
    inline V plus(Point z)const{
        V y;y.key=key^z.key;
        for(int j=0;j<D;j++)y.x[j]=x[j]^z.v[j];
        return y;
    }
};
template<int D> struct Entry{
    U mask,value[D];
};
// Packed indices are in decreasing order, hence the low byte gives the minimum.
inline int top(U z,int p){return int((z>>(8*(p-1)))&255u);}
inline int bot(U z){return int(z&255);}
struct Split {
    int mode=0,p=0,chunk=0; // 0 colex, 1 anchored, 2 sliding bipartition, 3/4 two/three regions
};
// Number the selected positions a_1 < ... < a_t starting at 1.
// The gap y_j=a_j-j is nondecreasing. Each rank j chooses a threshold b_j,
// nonincreasing with j. Thus y_j<b_j holds for exactly an initial segment.
// The split follows its last element. The formula below minimizes the
// combined number of records in prefix-/suffix-closed libraries when
// ratio=100 and representation or memory constraints do not bind.
struct CutPath {
    struct Join {int left,width,start,flip;I size,probes;};
    int b[19]{},first=0,last=0;
    Join joins[18]{};
    bool valid=false;
    static int limit(int width,int p,int maxrecords){
        int low=0,high=width+1;
        while(low+1<high){
            int j=(low+high)/2;
            if(choose_sat(j,p)>maxrecords)high=j;else low=j;
        }
        return low;
    }
    CutPath(int m,int t,int ratio=100,int budget=MAXREC){
        if(t<2||t>16||t>m||ratio<=0||budget>MAXREC||budget<=0)return;
        int M=m-t,h=t/2;
        first=max(1,t-8);last=min(t-1,8);
        if(!M)first=last=h;
        b[first]=M+1;b[last+1]=0;
        for(int j=first+1;j<=last;j++){
            int lo=0,hi=M+1;
            int weight_left=j<=h?ratio:100,weight_right=j>h+1?ratio:100;
            while(lo<hi){
                int y=(lo+hi)/2;
                I A=choose_sat(j+y-1,j-1),B=choose_sat(m-j-y,t-j);
                if(Wide(A)*weight_left<=Wide(B)*weight_right)lo=y+1;
                else hi=y;
            }
            b[j]=clamp(lo,1,M);
        }
        for(int j=first+1;j<=h;j++)b[j]=max(b[j],b[h+1]);
        for(int j=h+2;j<=last;j++)b[j]=min(b[j],b[h+1]);
        // Clip the smaller-rank table on each side to the RAM limit.
        // Each split can still orient its smaller actual list as the table.
        for(int j=first;j<=h;j++){
            int topj=j-1+b[j];
            if(choose_sat(topj,j)>budget){
                if(j==first)return;
                b[j]=limit(topj,j,budget)-j+1;
            }
            if(j>first)b[j]=min(b[j],b[j-1]);
        }
        for(int j=last;j>h;j--){
            int wid=m-j-b[j+1];
            if(choose_sat(wid,t-j)>budget){
                if(j==last)return;
                b[j+1]=m-j-limit(wid,t-j,budget);
            }
            if(j<last)b[j+1]=max(b[j+1],b[j+2]);
        }
        if(h+1<=last){
            if(b[h]<b[h+2])return;
            b[h+1]=clamp(b[h+1],b[h+2],b[h]);
        }
        for(int j=first;j<=last;j++){
            if(b[j]<b[j+1]||b[j]<1||b[j+1]>M)return;
            int w=b[j]+j-1,z=m-j-b[j+1];
            I L=choose_sat(w,j),R=choose_sat(z,t-j);
            if(!L||!R||min(L,R)>budget)return;
            if(L<=R)joins[j]={j,w,m-z,0,L,R};
            else joins[j]={t-j,z,m-w,1,R,L};
        }
        valid=true;
    }
};
template<int D> struct Matcher{
    const Region &u;
    Work work;
    int &best;
    bool all;
    function<void(const Bits&,int)> offer;
    function<void()> watchdog;
    using E=Entry<D>;
    unique_ptr<E[]> entries;
    vector<int> start,cursor;
    int cap=0,counters=0,M=0,coll=0;
    uint32_t mask=0,shift=0;
    U verify_tag=0;
    inline bool same(U id,uint32_t key)const{return !((id^(U(key)<<shift))&verify_tag);}
    Point w[3*MAXPOS]{};
    Matcher(const Region &r,int&b,bool emit,function<void(const Bits&,int)> handler,function<void()> tick):
            u(r),best(b),all(emit),offer(handler),watchdog(tick){
        if(int(r.out.size())>64*D)throw logic_error("complement bits");
        M=1<<(u.c-int(u.even));
        for(int j=0;j<3*u.m;j++){
            w[j]=u.elt[j%u.m];
            uint32_t x=w[j].key&(M-1);
            x^=x>>11;x^=(x<<7)&(M-1);x^=x>>3;
            w[j].key=x;
        }
    }
    inline void charge(int num){
        if((counters+=num)>=65536){counters=0;watchdog();}
    }
    template<class F> void enumerate(const Point*base,int lo,int hi,int p,U id,V<D> val,F&f){
        if(p==1){
            charge(hi-lo);
            for(int j=lo;j<hi;j++)f((id<<8)|U(j),val.plus(base[j]));
        }else if(!p)f(id,val);
        else for(int j=lo+p-1;j<hi;j++)enumerate(base,lo,j,p-1,(id<<8)|U(j),val.plus(base[j]),f);
    }
    void fill_table(const Point*base,int width,int p){
        auto count=choose_sat(width,p);
        if(count>MAXREC||p>8||p<1||width>255)throw runtime_error("split table size");
        if(cap<count){cap=int(count);entries.reset(new E[cap]);}
        work.builds+=count;work.peak=max(work.peak,cap);
        // For small layers size the histogram to the number of records,
        // keeping the remaining tag bits in the unused top bytes of id.
        int widthbits=u.c-int(u.even),bits=widthbits;
        if(p<=7){
            int desired=32-__builtin_clz(max(1,int(count)));
            bits=min(bits,max(widthbits-(64-p*8),desired+1));
        }
        int bins=1<<bits;mask=uint32_t(bins-1);
        shift=64-max(widthbits,1);verify_tag=U((M-1)^mask)<<shift;
        start.assign(bins+1,0);
        auto hist=[&](U,V<D> a){++start[(a.key&mask)+1];};
        enumerate(base,0,width,p,0,{},hist);
        partial_sum(start.begin(),start.end(),start.begin());
        if(start[bins]!=count)throw logic_error("build volume");
        cursor=start;
        auto put=[&](U id,V<D> a){
            auto &dst=entries[cursor[a.key&mask]++];dst.mask=id|((U(a.key)<<shift)&verify_tag);
            for(int j=0;j<D;j++)dst.value[j]=a.x[j];
        };
        enumerate(base,0,width,p,0,{},put);
    }
    void emit(int value,const U* complement,int b1,int num1,U first,int b2,int num2,U second){
        Bits x;
        for(int j=0;j<num1;j++){x.flip(u.pos[b1<0?u.m-1-bot(first):(b1+bot(first))%u.m]);first>>=8;}
        for(int j=0;j<num2;j++){x.flip(u.pos[b2<0?u.m-1-bot(second):(b2+bot(second))%u.m]);second>>=8;}
        for(int j=0;j<int(u.out.size());j++)if((complement[j>>6]>>(j&63))&1)x.flip(u.out[j]);
        if(x.wt()!=value||!value)throw logic_error("complement mismatch");
        offer(x,value);
    }
    inline void match(int t,int b1,int p,U id1,const U*left,int b2,int q,U id2,V<D> right){
        ++work.matches;
        if(__builtin_expect(++coll==32768,0)){watchdog();coll=0;}
        U y[D];int value=t;
        for(int j=0;j<D;j++){y[j]=left[j]^right.x[j];value+=pop(y[j]);}
        if(__builtin_expect(bool(value)&&(all||value<best),0))emit(value,y,b1,p,id1,b2,q,id2);
        work.tests++;
        if(__builtin_expect(bool(u.tail),0)){
            for(int a=1;a<(1<<u.tail);a++){
                U z[D];int wt=t;
                for(int j=0;j<D;j++){z[j]=y[j]^u.lifts[a].v[j];wt+=pop(z[j]);}
                if(all||wt<best)emit(wt,z,b1,p,id1,b2,q,id2);
            }
            work.tests+=int(u.lifts.size())-1;charge(u.lifts.size());
        }
    }
    // A weight-t subset has a unique split into the p smallest and q largest positions.
    void prefix(const Point*base,int t,int p,int width,int shift,int begin_at=-1){
        int q=t-p;
        if(min(p,q)<1||max(p,q)>8)throw runtime_error("colex order");
        if(begin_at<0)begin_at=p;
        fill_table(base,width,p);
        work.probes+=choose_sat(u.m-begin_at,q);
        auto query=[&](U id,V<D> a){
            uint32_t slot=a.key&mask;
            int end=start[slot+1];int low=bot(id);
            for(int j=start[slot];j<end;j++){
                E &x=entries[j];++work.encounters;
                if(top(x.mask,p)>=low)break;
                if(!same(x.mask,a.key))continue;
                match(t,shift,p,x.mask,x.value,shift,q,id,a);
            }
        };
        enumerate(base,begin_at,u.m,q,0,{},query);
    }
    void path(int t,int ratio,int budget){
        CutPath cuts(u.m,t,ratio,budget);
        if(!cuts.valid)throw runtime_error("path exceeds memory limit");
        Point mirror[MAXPOS];
        for(int i=0;i<u.m;i++)mirror[i]=w[u.m-1-i];
        for(int j=cuts.first;j<=cuts.last;j++){
            auto&x=cuts.joins[j];
            prefix(x.flip?mirror:w,t,x.left,x.width,-x.flip,x.start);
        }
    }
    void colex(int t,int p){
        prefix(w,t,p,u.m-(t-p),0);
    }
    // Let d be the weight in a fixed prefix of length l. Split at d>=p.
    // Its complement has at least t-p+1 hits in the suffix, so it admits
    // the same ordered join with reversed coordinates. Optionally extract
    // the middle value d=p-1 and do an ordinary rectangular join instead.
    void faces(int t,int p,int l,bool central){
        int m=u.m,q=t-p+1+int(central);
        if(p<2||p>8||q<2||q>8||l<p||m-l<q||p>t-1||q>t-1){
            colex(t,t/2);return;
        }
        prefix(w,t,p,l,0);
        Point mirror[MAXPOS];
        for(int i=0;i<m;i++)mirror[i]=w[m-1-i];
        prefix(mirror,t,q,m-l,-1);
        if(central){
            fill_table(w,l,p-1);
            work.probes+=choose_sat(m-l,q-1);
            auto query=[&](U id,V<D> a){
                uint32_t slot=a.key&mask;int end=start[slot+1];
                for(int j=start[slot];j<end;j++){
                    E&e=entries[j];++work.encounters;
                    if(!same(e.mask,a.key))continue;
                    match(t,0,p-1,e.mask,e.value,l,q-1,id,a);
                }
            };
            enumerate(w+l,0,m-l,q-1,0,{},query);
        }
    }
    // If a-1 < t*l/m < a, some rotation drops from a to a-1.
    // The disappearing left endpoint is present and the entering point is absent.
    // Process B rotations at a time: one table on their union, followed by
    // two endpoint checks to enforce membership in the individual interval.
    void anchored(int t,int a,int block){
        int m=u.m,b=t-a;
        if(t>=m||min(a,b)<1||max(a,b)>8)throw runtime_error("anchor size");
        int l=(a*m-1)/t,r=m-l-1;
        if((a-1)*m>=t*l||t*l>=a*m||l<a||r<b){
            colex(t,b);return;
        }
        block=clamp(block,1,l);
        for(int x=0;x<m;x+=block){
            int B=min(block,m-x);
            fill_table(w+x+l+1,r+B-1,b);
            for(int j=0;j<B;j++){
                int pos=x+j;
                work.probes+=choose_sat(l-1,a-1);
                auto query=[&](U id,V<D> v){
                    uint32_t slot=v.key&mask;int end=start[slot+1];
                    for(int i=start[slot];i<end;i++){
                        E &e=entries[i];++work.encounters;
                        if(top(e.mask,b)>=r+j)break;
                        if(bot(e.mask)<j||!same(e.mask,v.key))continue;
                        match(t,x+l+1,b,e.mask,e.value,pos,a,id<<8,v);
                    }
                };
                V<D> val;
                enumerate(w+pos,1,l,a-1,0,val.plus(w[pos]),query);
            }
        }
    }
    // Straightforward reference finite implementation of the sliding split.
    // For odd sizes use the floor of its mean intersection with the first window.
    void classic(int t,int requested=0){
        int m=u.m,l=m/2,r=m-l,p=requested?requested:t*l/m,q=t-p;
        if(p<t*l/m||p>(t*l+m-1)/m)throw logic_error("incomplete sliding split");
        if(p<1||q>8||p>8){colex(t,t/2);return;}
        int last=(r==l&&p==q)?l:m;
        for(int i=0;i<last;i++){
            fill_table(w+i,l,p);
            work.probes+=choose_sat(r,q);
            auto query=[&](U id,V<D> a){
                uint32_t slot=a.key&mask;int end=start[slot+1];
                for(int j=start[slot];j<end;j++){
                    E&e=entries[j];++work.encounters;
                    if(same(e.mask,a.key))match(t,i,p,e.mask,e.value,i+l,q,id,a);
                }
            };
            enumerate(w+i+l,0,r,q,0,{},query);
        }
    }
    void run(int t,Split plan){
        if(t<0||t>u.m||t>16)throw runtime_error("projection order");
        if((u.even&&(t&1))||(!all&&t>=best))return;
        if(t<=1){
            U zero[D]{};
            if(!t)match(t,0,0,0,zero,0,0,0,{});
            else for(int j=0;j<u.m;j++){
                V<D> v;v=v.plus(w[j]);if(!v.key)match(1,0,0,0,zero,0,1,j,v);
            }
            return;
        }
        if(plan.mode==5)path(t,plan.p?plan.p:100,plan.chunk?plan.chunk:MAXREC);
        else if(t==u.m)colex(t,t/2);else if(plan.mode==0)colex(t,plan.p?plan.p:t/2);
        else if(plan.mode==1)anchored(t,plan.p?plan.p:(t+1)/2,plan.chunk?plan.chunk:4);
        else if(plan.mode==2)classic(t,plan.p);
        else if(plan.mode==3||plan.mode==4)faces(t,plan.p?plan.p:t/2+1,plan.chunk?plan.chunk:u.m/2,plan.mode==4);
        else throw runtime_error("unknown split");
    }
};
} // namespace proj
