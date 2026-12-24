#pragma once
#include "bands.hpp"
namespace proj::band {
template<int D> struct Sorted{
    using Z=V<D>;
    Matcher<D>&v;
    Search<D> generic;
    int m;
    explicit Sorted(Matcher<D>&a):v(a),generic(a),m(a.u.m){}
    void merge(const Point*x,const Bounds&w,int p,int hi,int lo,int off,I load,I probes){
        if(load<1||load>MAXREC)throw logic_error("histogram volume");
        if(v.cap<load){v.cap=int(load);v.entries.reset(new Entry<D>[v.cap]);}
        int t=w.t,q=t-p;
        int full=v.u.c-int(v.u.even),bits=full;
        if(p<=7)bits=min(bits,max(full-(64-p*8),33-__builtin_clz(unsigned(load))));
        int bins=1<<bits;v.mask=uint32_t(bins-1);
        v.shift=64-max(full,1);v.verify_tag=U((v.M-1)^v.mask)<<v.shift;
        v.start.assign(bins+1,0);
        auto count=[&](U,Z a){v.start[(a.key&v.mask)+1]++;};
        generic.seq(x,w,0,p-1,0,hi,0,{},count);
        partial_sum(v.start.begin(),v.start.end(),v.start.begin());
        if(v.start[bins]!=load)throw logic_error("histogram count");
        v.cursor=v.start;
        auto put=[&](U id,Z z){
            auto& dst=v.entries[v.cursor[z.key&v.mask]++];
            dst.mask=id|((U(z.key)<<v.shift)&v.verify_tag);
            for(int j=0;j<D;j++)dst.value[j]=z.x[j];
        };
        generic.seq(x,w,0,p-1,0,hi,0,{},put);
        I n=0;
        auto query=[&](U id,Z z){
            n++;
            uint32_t slot=z.key&v.mask;
            int end=v.start[slot+1],y=bot(id);
            for(int j=v.start[slot];j<end;j++){
                auto&e=v.entries[j];v.work.encounters++;
                if(top(e.mask,p)>=y)break;
                if(v.same(e.mask,z.key))v.match(t,off,p,e.mask,e.value,off,q,id,z);
            }
        };
        generic.seq(x,w,p,t-1,lo,m-1,0,{},query);
        if(n!=probes)throw logic_error("query count");
        v.work.builds+=load;v.work.probes+=probes;v.work.peak=max(v.work.peak,int(load));
    }
    void run(const Cut&c,int style){
        if(!c.ok||c.w.m!=m)throw logic_error("invalid band");
        if(!c.w.valid)return;
        if(c.w.t<2||style==0){generic.run(c);return;}
        auto w=c.w.mirror();
        Point opp[MAXPOS];for(int i=0;i<m;i++)opp[i]=v.w[m-i-1];
        for(int i=0;i<c.nt;i++){
            auto a=c.term[i];
            bool hist=style==1||(style==2&&min(a.l,a.r)>=32768);
            auto call=[&](const Point*x,const Bounds&b,int p,int hi,int lo,int off,I l,I r){
                if(hist)merge(x,b,p,hi,lo,off,l,r);
                else generic.merge(x,b,p,hi,lo,off,l,r);
            };
            if(a.l<=a.r)call(v.w,c.w,a.j,a.x,a.y,0,a.l,a.r);
            else call(opp,w,w.t-a.j,m-1-a.y,m-1-a.x,-1,a.r,a.l);
        }
    }
};
}
