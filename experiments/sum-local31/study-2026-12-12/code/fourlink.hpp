// Four-element layer. This header is included after joinimpl.hpp.
#pragma once
namespace proj {
template<int D> struct Four {
    Matcher<D>&v;
    int m;
    explicit Four(Matcher<D>&x):v(x),m(x.u.m) {}
    using Z=V<D>;
    struct Node { U val[D]; uint32_t id,next,key; };
    unique_ptr<Node[]> data;
    vector<uint32_t> head,tail;
    uint32_t size=0,capacity=0,mask=0;
    void reset(int n,bool fifo=false) {
        if(n<1||n>MAXREC)throw logic_error("capacity");
        size=0;capacity=n;
        data.reset(new Node[n+1]);
        v.work.peak=max(v.work.peak,n);
        int bits=min(v.u.c-int(v.u.even),33-__builtin_clz(unsigned(n)));
        mask=(1u<<bits)-1;
        head.assign(mask+1,0);
        if(fifo)tail.assign(mask+1,0);
    }
    template<bool FIFO=false> inline void push(uint32_t id,Z z){
        uint32_t h=z.key&mask,idx=++size;
        auto& dst=data[idx];
        for(int p=0;p<D;p++)dst.val[p]=z.x[p];
        dst.id=id;dst.key=z.key;
        if(FIFO){
            auto& e=tail[h];
            if(e)data[e].next=idx;else head[h]=idx;
            e=idx;dst.next=0;
        }else{dst.next=head[h];head[h]=idx;}
    }
    // A three-coordinate id may need 24 bits. Keep key bits in a
    // separate field for all modes; only 8..22 tag bits are needed.
    template<int P,int Q,bool Sweep> void ordered(Point*x,int width,int start,int flip){
        static_assert(P+Q==4);
        int n=int(choose_sat(width,P));
        reset(n);
        auto add=[&](int last){
            auto ins=[&](U id,Z z){push(uint32_t(id),z);};
            v.enumerate(x,0,last,P-1,last,Z{}.plus(x[last]),ins);
        };
        if(!Sweep)for(int e=width-1;e>=P-1;--e)add(e);
        int upto=P-1;
        for(int lo=start;lo<=m-Q;lo++){
            if(Sweep)while(upto<min(width,lo))add(upto++);
            auto seek=[&](U id,Z z){
                for(uint32_t ptr=head[z.key&mask];ptr;){
                    Node&r=data[ptr];ptr=r.next;++v.work.encounters;
                    if(!Sweep&&top(r.id,P)>=lo)break;
                    if(r.key!=z.key)continue;
                    v.match(4,flip,P,r.id,r.val,flip,Q,(id<<8)+lo,z);
                }
            };
            v.enumerate(x,lo+1,m,Q-1,0,Z{}.plus(x[lo]),seek);
        }
        if(size!=capacity)throw logic_error("ordered count");
        v.work.builds+=size;v.work.probes+=choose_sat(m-start,Q);
    }
    template<bool sweep> void path(bool flexible) {
        if(!flexible){ordered<2,2,sweep>(v.w,m-2,2,0);return;}
        CutPath a(m,4);
        if(!a.valid)throw logic_error("path");
        Point mirror[MAXPOS];
        for(int i=0;i<m;i++)mirror[i]=v.w[m-1-i];
        for(int j=a.first;j<=a.last;j++) {
            auto h=a.joins[j];Point*p=h.flip?mirror:v.w;
            if(h.left==1)ordered<1,3,sweep>(p,h.width,h.start,-h.flip);
            else if(h.left==2)ordered<2,2,sweep>(p,h.width,h.start,-h.flip);
            else if(h.left==3)ordered<3,1,sweep>(p,h.width,h.start,-h.flip);
            else throw logic_error("width");
        }
    }
    void fifo() {
        reset(int(choose_sat(m-2,2)),true);
        for(int j=1;j<m;j++) {
            Z first=Z{}.plus(v.w[j]);
            for(int i=0;i<j;i++) {
                if(j>=m-2&&i<2)continue;
                uint32_t id=(j<<8)+i;
                Z z=first.plus(v.w[i]);
                if(i>=2)for(uint32_t ptr=head[z.key&mask];ptr;){
                    Node&r=data[ptr];ptr=r.next;++v.work.encounters;
                    if(top(r.id,2)>=i)break;
                    if(r.key!=z.key)continue;
                    v.match(4,0,2,r.id,r.val,0,2,id,z);
                }
                if(j<m-2)push<true>(id,z);
            }
        }
        if(size!=capacity)throw logic_error("fifo size");
        v.work.builds+=size;v.work.probes+=size;
    }
    void bucket() {
        // Self join. Build just one sorted sequence, reuse its values on both sides.
        v.fill_table(v.w,m,2);
        for(uint32_t h=0;h<=v.mask;h++) {
            int end=v.start[h+1];
            for(int i=v.start[h]+1;i<end;i++) {
                auto&t=v.entries[i];Z z{};
                for(int l=0;l<D;l++)z.x[l]=t.value[l];
                int x=bot(t.mask);
                for(int j=v.start[h];j<i;j++){
                    ++v.work.encounters;auto&s=v.entries[j];
                    if(top(s.mask,2)>=x)break;
                    if((s.mask^t.mask)&v.verify_tag)continue;
                    v.match(4,0,2,s.mask,s.value,0,2,t.mask,z);
                }
            }
        }
    }
    struct Plan {
        int begin[8]{},width=0;
        uint8_t c[MAXPOS]{};
        // 1 red, 2 blue, 3 both, 0 absent
        static inline int hue(int a,int b){
            if(a==b)return 3;
            if(a>b)swap(a,b);
            if(b<5)return (b-a==1||b-a==4)?1:2;
            if(a<5)return b==5?1:2;
            return 1;
        }
        explicit Plan(int n){
            int r=(n-2)%7,k=(n-2)/7,add=(r>=2);
            width=k+add+1;
            for(int i=0;i<5;i++)begin[i+1]=begin[i]+k+int(i<r-2*add);
            begin[6]=begin[5]+width;begin[7]=begin[6]+width;
            if(begin[7]!=n||width<2)throw logic_error("parts");
            for(int h=0;h<7;h++)
                for(int i=begin[h];i<begin[h+1];i++)c[i]=h;
        }
        inline bool omitted(int i,int j)const{
            // i in U, j in V. Delete the two cyclic diagonals.
            int e=(i+width)-j;return e==0||e==1||e==1-width;
        }
        inline int mark(int i,int j)const{
            if(i>j)swap(i,j);
            int a=c[i],b=c[j];
            if(a==5&&b==6&&omitted(i,j))return 0;
            return hue(a,b);
        }
        // Keep the lexicographically least permissible blue pair.
        inline bool canonical(int a,int b,int x,int y)const{
            if(b<x)return true;
            if(x<a && (mark(x,y)&2) && (mark(a,b)&1))return false;
            if(x<b && (mark(a,x)&2) && (mark(b,y)&1))return false;
            if(y<b && (mark(a,y)&2) && (mark(b,x)&1))return false;
            if(x<a && (mark(b,x)&2) && (mark(a,y)&1))return false;
            if(y<a && (mark(b,y)&2) && (mark(a,x)&1))return false;
            return true;
        }
        int count(int need){
            int z=0;
            for(int a=0;a<7;a++)for(int b=a;b<7;b++)if(hue(a,b)&need){
                int s=begin[a+1]-begin[a],t=begin[b+1]-begin[b];
                z+=a==b?s*(s-1)/2:s*t;
                if(a==5&&b==6)z-=2*width;
            }
            return z;
        }
    };
    template<int Need,class Func>
    void parts(Plan&pl,Func call){
        for(int a=0;a<7;a++)for(int b=a;b<7;b++)if(pl.hue(a,b)&Need) {
            for(int j=pl.begin[b];j<pl.begin[b+1];j++) {
                Z first=Z{}.plus(v.w[j]);int stop=min(j,pl.begin[a+1]);
                if(a==5&&b==6){
                    for(int i=pl.begin[a];i<stop;i++)if(!pl.omitted(i,j))call(i,j,first.plus(v.w[i]));
                }else for(int i=pl.begin[a];i<stop;i++)call(i,j,first.plus(v.w[i]));
            }
        }
    }
    template<bool unique>void seven(){
        Plan a(m);reset(a.count(2));
        parts<2>(a,[&](int x,int y,Z z){push((y<<8)+x,z);});
        if(size!=capacity)throw logic_error("blue count");
        const int probes=a.count(1);
        v.work.builds+=size;v.work.probes+=probes;
        parts<1>(a,[&](int x,int y,Z z){
            for(uint32_t ptr=head[z.key&mask];ptr;){
                ++v.work.encounters;auto&r=data[ptr];ptr=r.next;
                if(r.key!=z.key)continue;
                int b=top(r.id,2),i=bot(r.id);
                if(i==x||i==y||b==x||b==y)continue;
                if(unique&&!a.canonical(i,b,x,y))continue;
                v.match(4,0,2,r.id,r.val,0,2,(y<<8)+x,z);
            }
        });
    }
    void run(int mode){
        if(mode==7)path<false>(false);
        else if(mode==8)path<false>(true);
        else if(mode==9)path<true>(false);
        else if(mode==10)path<true>(true);
        else if(mode==11)fifo();
        else if(mode==12)seven<false>();
        else if(mode==13)seven<true>();
        else if(mode==14)bucket();
        else throw logic_error("four mode");
    }
};
}
