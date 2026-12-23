// Generic incremental matcher for the ordered cut, for independent fixed-rank
// and face controls, and for rotations with and without incremental maintenance.
#pragma once
namespace proj {
template<int D>
struct Sweep {
    using Z=V<D>;
    Matcher<D>& v;
    int m;
    explicit Sweep(Matcher<D>&x):v(x),m(x.u.m) {}
    struct Node { U val[D],id; uint32_t next,key; };
    unique_ptr<Node[]> data;
    vector<uint32_t> head;
    uint32_t size=0,capacity=0,mask=0,allocated=0;
    void reset(I n,I active=-1){
        if(n<1||n>MAXREC)throw logic_error("capacity");
        size=0;capacity=uint32_t(n);
        if(allocated<capacity){allocated=capacity;data.reset(new Node[n+1]);}
        v.work.peak=max(v.work.peak,int(n));
        int bits=min(v.u.c-int(v.u.even),33-__builtin_clz(unsigned(active>0?active:n)));
        mask=(1u<<bits)-1;
        head.assign(mask+1,0);
    }
    inline void push(U id,Z z){
        uint32_t h=z.key&mask,idx=++size;
        auto& dst=data[idx];
        for(int p=0;p<D;p++)dst.val[p]=z.x[p];
        dst.id=id;dst.key=z.key;dst.next=head[h];head[h]=idx;
    }
    void finish(I queries){
        if(size!=capacity)throw logic_error("record count");
        v.work.builds+=size;v.work.probes+=queries;
    }
    template<bool Incremental> void ordered(Point*x,int t,int p,int width,int shift,int start){
        int q=t-p;
        if(p>8||q>8||min(p,q)<1||width>m-q||start<p)throw logic_error("invalid ranks");
        reset(choose_sat(width,p));
        auto add=[&](int last){
            auto ins=[&](U id,Z z){push(id,z);};
            v.enumerate(x,0,last,p-1,last,Z{}.plus(x[last]),ins);
        };
        // For static storage reverse the order of addition so that each
        // bucket is sorted by maximum and can stop at the first invalid index.
        if(!Incremental)for(int e=width-1;e>=p-1;--e)add(e);
        int upto=p-1;
        for(int lo=start;lo<=m-q;lo++){
            if(Incremental)while(upto<min(width,lo))add(upto++);
            auto seek=[&](U id,Z z){
                for(uint32_t ptr=head[z.key&mask];ptr;){
                    Node&r=data[ptr];ptr=r.next;++v.work.encounters;
                    if(!Incremental&&top(r.id,p)>=lo)break;
                    if(r.key!=z.key)continue;
                    v.match(t,shift,p,r.id,r.val,shift,q,(id<<8)+lo,z);
                }
            };
            v.enumerate(x,lo+1,m,q-1,0,Z{}.plus(x[lo]),seek);
        }
        finish(choose_sat(m-start,q));
    }
    void rectangle(int t,int p,int offset,int width){
        int q=t-p;
        reset(choose_sat(width,p));
        auto load=[&](U id,Z z){push(id,z);};
        v.enumerate(v.w+offset,0,width,p,0,{},load);
        auto seek=[&](U id,Z z){
            for(uint32_t ptr=head[z.key&mask];ptr;){
                Node&r=data[ptr];ptr=r.next;++v.work.encounters;
                if(r.key==z.key)v.match(t,offset,p,r.id,r.val,offset+width,q,id,z);
            }
        };
        v.enumerate(v.w+offset+width,0,m-width,q,0,{},seek);
        finish(choose_sat(m-width,q));
    }
    // A window of size length has mean intersection in (p-1,p). At a
    // downward crossing, the departing coordinate is selected, the entering
    // one is absent. The opposite q-tuples form a moving length-r window.
    // Activate a tuple when its maximum arrives. Remove expired postings when
    // their bucket is read. Every discarded node is visited at most once.
    void roll(int t,int p,int length,int block){
        int q=t-p,r=m-length-1;
        if(t*length<=(p-1)*m||t*length>=p*m||length<p||r<q||block<1||block+r>256)throw logic_error("roll window");
        I full=choose_sat(r,q),delta=choose_sat(r-1,q-1);
        for(int first=0;first<m;first+=block){
            int span=min(block,m-first);
            reset(full+(span-1)*delta,full);
            auto add=[&](U id,Z z){push(id,z);};
            auto table=v.w+first+length+1;
            v.enumerate(table,0,r,q,0,{},add);
            for(int offset=0;offset<span;offset++){
                if(offset){
                    int last=r+offset-1;
                    v.enumerate(table,offset,last,q-1,last,Z{}.plus(table[last]),add);
                }
                int i=first+offset;
                auto query=[&](U id,Z z){
                    uint32_t* link=&head[z.key&mask];
                    while(*link){
                        ++v.work.encounters;Node&a=data[*link];
                        if(bot(a.id)<offset){*link=a.next;continue;}
                        if(a.key==z.key)v.match(t,first+length+1,q,a.id,a.val,i,p,id<<8,z);
                        link=&a.next;
                    }
                };
                v.enumerate(v.w+i,1,length,p-1,0,Z{}.plus(v.w[i]),query);
            }
            finish(I(span)*choose_sat(length-1,p-1));
        }
    }
    template<bool Moving>void apply(int t,int mode,int p,int chunk,int length,const int*b){
        if(mode==0){ordered<Moving>(v.w,t,p,m-(t-p),0,p);return;}
        if(mode==2){
            int n=(m==2*length&&t==2*p)?length:m;
            for(int i=0;i<n;i++)rectangle(t,p,i,length);
            return;
        }
        if(mode==1){roll(t,p,length,chunk);return;}
        Point mirror[MAXPOS];
        for(int i=0;i<m;i++)mirror[i]=v.w[m-1-i];
        if(mode==3||mode==4){
            int q=t-p+mode-2;
            if(p<2||p>8||q<2||q>8||chunk<p||m-chunk<q||p>t-1||q>t-1)
                throw logic_error("face parameter");
            ordered<Moving>(v.w,t,p,chunk,0,p);
            ordered<Moving>(mirror,t,q,m-chunk,-1,q);
            if(mode==4)rectangle(t,p-1,0,chunk);
            return;
        }
        if(mode==6){
            if(b[1]!=m-t+1||b[t]!=0)throw logic_error("endpoints");
            for(int j=1;j<t;j++){
                if(b[j]<b[j+1])throw logic_error("monotone cut");
                if(b[j]==0||b[j+1]==m-t+1)continue;
                int left=j+b[j]-1,right=m-j-b[j+1];
                if(choose_sat(left,j)<=choose_sat(right,t-j))
                    ordered<Moving>(v.w,t,j,left,0,m-right);
                else ordered<Moving>(mirror,t,t-j,right,-1,m-left);
            }
            return;
        }
        if(mode!=5)throw logic_error("unknown method");
        CutPath a(m,t,p,chunk);
        if(!a.valid)throw logic_error("path");
        for(int j=a.first;j<=a.last;j++) {
            auto h=a.joins[j];Point*x=h.flip?mirror:v.w;
            ordered<Moving>(x,t,h.left,h.width,-h.flip,h.start);
        }
    }
};
}
