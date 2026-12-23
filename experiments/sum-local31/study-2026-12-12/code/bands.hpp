// An ordered merge for nondecreasing gaps within rank-dependent intervals.
// Bounded projections include whole layers, cyclic prefix quotas and overlap
// constraints derived from layers already exhausted on the same input.
#pragma once
#include "projected.hpp"
namespace proj::band {
struct Bounds {
    int m,t;
    int a[17]{},b[17]{};
    bool valid=true;
    Bounds(int M,int T):m(M),t(T){
        if(t>16||t<0||m>MAXPOS||t>m)throw logic_error("band range");
        for(int j=0;j<t;j++){a[j]=j;b[j]=m-t+j;}
    }
    void atmost(int len,int v){ // the first len bits contain at most v ones
        if(v<0)valid=false;
        else if(v<t)a[v]=max(a[v],len);
    }
    void atleast(int len,int v){
        if(v>t)valid=false;
        else if(v>0)b[v-1]=min(b[v-1],len-1);
    }
    bool normalize(){
        for(int j=1;j<t;j++)a[j]=max(a[j],a[j-1]+1);
        for(int j=t-2;j>=0;j--)b[j]=min(b[j],b[j+1]-1);
        for(int j=0;j<t;j++)if(a[j]>b[j])valid=false;
        return valid;
    }
    Bounds mirror()const{
        Bounds w(m,t);w.valid=valid;
        for(int j=0;j<t;j++){w.a[j]=m-1-b[t-1-j];w.b[j]=m-1-a[t-1-j];}
        return w;
    }
};
// Width=number of records including intermediate ranks. Only active joins
// are charged to the runtime counter. Counts beyond inf saturate for planning.
struct Cut{
    Bounds w;
    struct Term{int j,x,y;I l,r;};
    Term term[16]{};
    int nt=0;
    I pairs=0,L=0,R=0,peak=0;bool ok=true;
    static constexpr int SZ=MAXPOS+3;
    explicit Cut(Bounds v,int rank=0):w(v){
        if(!w.normalize())return;
        int t=w.t;
        if(t<2){pairs=t?w.b[0]-w.a[0]+1:1;return;}
        // f[j][i] and g[j][i] count feasible prefixes and suffixes through i.
        I f[16][SZ],g[16][SZ];
        for(int j=0;j<t;j++){
            I s=j==0;
            int k=j?w.a[j-1]:0;
            for(int i=w.a[j];i<=w.b[j];i++){
                if(j)while(k<i&&k<=w.b[j-1])s=min(inf,s+f[j-1][k++]);
                f[j][i]=s;
            }
        }
        int last[16]{};
        for(int j=t-1;j>=0;j--){
            I s=j==t-1;
            int k=j==t-1?0:w.b[j+1];
            last[j]=w.a[j]-1;
            for(int i=w.b[j];i>=w.a[j];i--){
                if(j+1<t)while(k>i&&k>=w.a[j+1])s=min(inf,s+g[j+1][k--]);
                g[j][i]=s;
                bool left=rank?j<rank:((j==0||j<t-8)||(j+1<t&&j<8&&f[j][i]<=s));
                if(left)last[j]=max(i,last[j]);
            }
        }
        for(int i=w.a[t-1];i<=w.b[t-1];i++)pairs=min(inf,pairs+f[t-1][i]);
        if(last[0]!=w.b[0]||last[t-1]>=w.a[t-1])throw logic_error("bad ends");
        for(int j=0;j<t-1;j++){
            int hi=last[j],lo=last[j+1]+1;
            if(hi<w.a[j]||lo>w.b[j+1])continue;
            // Cut between ranks j and j+1. If all left states of the
            // next rank are absent, lo may exceed hi+1; this is allowed.
            if(lo>hi+2 && hi<w.b[j] && lo>w.a[j+1])throw logic_error("nonmonotone state");
            I x=0,y=0;
            for(int i=w.a[j];i<=hi;i++)x=min(inf,x+f[j][i]);
            for(int i=lo;i<=w.b[j+1];i++)y=min(inf,y+g[j+1][i]);
            if(j+1>8||t-j-1>8||min(x,y)>MAXREC||!x||!y){ok=false;return;}
            term[nt++]={j+1,hi,lo,x,y};
            L+=min(x,y);R=min(inf,R+max(x,y));peak=max(peak,min(x,y));
        }
        if(!nt)throw logic_error("no split");
    }
    double bill(int bits,int tail,int D=1)const{
        if(!ok||bits<0||bits>MAXC||tail>MAXTAIL)return 1e47;
        double rate=(D==2?1.2:1.);
        double work=900.+rate*(4.4+1.75*((1<<tail)-1))*double(pairs)/(1u<<bits);
        for(int h=0;h<nt;h++){
            I l=min(term[h].l,term[h].r),r=max(term[h].l,term[h].r);
            double fill=l<16384?4.7:l<131072?6.:l<500000?10.:14.;
            double probe=l<16384?4.1:l<131072?5.8:l<500000?8.:12.;
            auto bins=min(I(1)<<bits,I(1)<<(65-__builtin_clzll(l)));
            work+=rate*(fill*l+probe*r+.35*bins)+60.;
        }
        return work;
    }
};
template<int D> struct Search{
    using Z=V<D>;
    Matcher<D>& v;
    int m;
    explicit Search(Matcher<D>& a):v(a),m(a.u.m){}
    struct Node{U val[D],id;uint32_t next,key;};
    unique_ptr<Node[]> data;
    vector<uint32_t> head;
    uint32_t size=0,mask=0,cap=0;
    inline void push(U id,Z z){
        uint32_t h=z.key&mask,idx=++size;
        auto& dst=data[idx];
        for(int p=0;p<D;p++)dst.val[p]=z.x[p];
        dst.id=id;dst.key=z.key;dst.next=head[h];head[h]=idx;
    }
    template<class F> void seq(const Point*x,const Bounds&w,int start,int topj,int first,int end,U id,Z val,F&f){
        if(topj<start){f(id,val);return;}
        int from=max(w.a[topj],first+topj-start),to=min(end,w.b[topj]);
        if(topj==start){
            v.charge(max(0,to-from+1));
            for(int i=from;i<=to;i++)f((id<<8)|U(i),val.plus(x[i]));
        }else for(int i=from;i<=to;i++)seq(x,w,start,topj-1,first,i-1,(id<<8)|U(i),val.plus(x[i]),f);
    }
    void merge(const Point*x,const Bounds&w,int p,int hi,int lo,int off,I load,I probes){
        if(load<1||load>MAXREC)throw logic_error("band table");
        int t=w.t,q=t-p;
        if(load>cap){cap=uint32_t(load);data.reset(new Node[cap+1]);}
        size=0;
        int bits=min(v.u.c-int(v.u.even),33-__builtin_clz(unsigned(load)));
        mask=(1u<<bits)-1;head.assign(mask+1,0);
        int e=w.a[p-1];I n=0;
        auto add=[&](U id,Z z){push(id,z);};
        for(int y=lo;y<=w.b[p];y++){
            while(e<=hi&&e<y){
                seq(x,w,0,p-2,0,e-1,e,Z{}.plus(x[e]),add);e++;
            }
            auto query=[&](U id,Z z){
                ++n;
                for(uint32_t ptr=head[z.key&mask];ptr;){
                    Node&r=data[ptr];ptr=r.next;++v.work.encounters;
                    if(r.key!=z.key)continue;
                    v.match(t,off,p,r.id,r.val,off,q,(id<<8)|U(y),z);
                }
            };
            seq(x,w,p+1,t-1,y+1,m-1,0,Z{}.plus(x[y]),query);
        }
        if(size!=load||n!=probes)throw logic_error("band volume");
        v.work.builds+=size;v.work.probes+=probes;v.work.peak=max(v.work.peak,int(load));
    }
    void run(const Cut&c){
        if(!c.ok||c.w.m!=m)throw logic_error("invalid band");
        if(!c.w.valid)return;
        if(!c.w.t){v.run(0,{});return;}
        if(c.w.t==1){
            U zero[D]{};
            for(int i=c.w.a[0];i<=c.w.b[0];i++){
                Z x=Z{}.plus(v.w[i]);
                if(!x.key)v.match(1,0,0,0,zero,0,1,i,x);
            }
            return;
        }
        auto w=c.w.mirror();
        Point opp[MAXPOS];for(int i=0;i<m;i++)opp[i]=v.w[m-i-1];
        for(int i=0;i<c.nt;i++){
            auto a=c.term[i];
            if(a.l<=a.r)merge(v.w,c.w,a.j,a.x,a.y,0,a.l,a.r);
            else merge(opp,w,w.t-a.j,m-1-a.y,m-1-a.x,-1,a.r,a.l);
        }
    }
};
} // namespace proj::band
