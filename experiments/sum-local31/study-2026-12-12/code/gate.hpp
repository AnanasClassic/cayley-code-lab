#pragma once
// Affine constraints for a single layer. Lifts are unique. Extra columns
// are used only for matching, never when pricing a plan or reconstructing a word.
namespace gated {
using namespace proj;
struct Row {
    Bits coordinates{};
    int bit=0,kind=0;
};
struct Filter {
    std::vector<Row> rows;
    Basis sys;
    void select(const Frame&frame,const vector<int>&level,int j,int z,int W,
                int lower,bool even,int rule,const vector<Vec>&g,int n,int k){
        rows.clear();
        const auto &u=frame.units[j].reg;
        const int room=min(4,MAXC-u.c+int(u.even));
        if(!rule||room<=0||lower!=W||level[j]<4||u.s!=k||u.tail||frame.special>=10)return;
        sys=Basis{};
        Vec whole=0;
        for(int p:u.pos)whole^=g[p];
        sys.insert(whole);
        auto add=[&](Row r){
            if(int(rows.size())>=room)return;
            Vec x=0;
            for(int p=0;p<n;p++)if(r.coordinates.at(p))x^=g[p];
            // Discard dependent equations even if their right sides clash.
            // This can only enlarge the search.
            if(sys.insert(x))rows.push_back(r);
        };
        if(!even){
            Row total;total.bit=W&1;total.kind=-1;
            for(int p=0;p<n;p++)total.coordinates.flip(p);
            add(total);
        }
        // In the staircase frame only one canonical representative is
        // guaranteed. Individual translated demands cannot be assumed there.
        if(rule<2||frame.special==5||int(rows.size())>=room)return;
        int D=frame.b*W-z*accumulate(level.begin(),level.end(),0);
        if(D<0)throw logic_error("layer after proof");
        vector<int> load(n);
        for(int i=0;i<int(level.size());i++)for(int s=0;s<z;s++){
            const auto&v=frame.units[i].reg;
            Row r;
            for(int p:v.pos){
                int q=p/z*z+(p%z+s)%z;
                ++load[q];r.coordinates.flip(q);
            }
            if(!D){
                r.bit=level[i]&1;r.kind=-2-(i*z+s);
                add(r);
            }
        }
        for(int p=0;p<n&&int(rows.size())<room;p++)if(frame.b-load[p]>D){
            Row r;r.coordinates.flip(p);r.kind=p+1;add(r);
        }
    }
    void log()const{
        if(rows.empty())return;
        cout<<"GA "<<rows.size();
        for(auto&r:rows)cout<<" "<<r.kind<<" "<<r.bit;
        cout<<"\n";
    }
    template<int D>void inject(Matcher<D>&v)const{
        if(rows.empty())return;
        const auto&u=v.u;
        int bits=u.c-int(u.even),a=int(rows.size());
        if(bits+a>MAXC||u.tail||u.s!=u.k)throw logic_error("constraint count");
        uint32_t mask=v.M-1;v.M<<=a;v.width+=a;
        auto mix=[&](uint32_t x){
            x^=x>>11;x^=(x<<7)&(v.M-1);x^=x>>3;
            return x;
        };
        Point out[4]{};
        uint32_t rhs=0;
        for(int i=0;i<a;i++){
            rhs|=uint32_t(rows[i].bit)<<(bits+i);
            for(int j=0;j<int(u.out.size());j++)
                if(rows[i].coordinates.at(u.out[j]))out[i].v[j>>6]|=U(1)<<(j&63);
        }
        v.rhs=mix(rhs);
        for(int j=0;j<u.m;j++){
            uint32_t key=u.elt[j].key&mask;
            for(int i=0;i<a;i++){
                U x=(u.elt[j].v[0]&out[i].v[0])^(u.elt[j].v[1]&out[i].v[1]);
                int bit=int(rows[i].coordinates.at(u.pos[j]))^(pop(x)&1);
                key|=uint32_t(bit)<<(bits+i);
            }
            v.w[j].key=v.w[j+u.m].key=v.w[j+2*u.m].key=mix(key);
        }
    }
};
}
