    packscore::Filter scoremap;
    int basetau=0;
    array<long long,6> usages{};
    U infohash=0xEB13153F4ULL;
    mt19937_64 coins;
    void arrange_signature(vector<int>&direct,const vector<LocalStructure::Basis>&base){
        if(signal<2)return;
        vector<uint8_t> untouched(base.size(),1);
        for(int i=0;i<k;i++)untouched[geo.component[label[f[i]]]]=0;
        array<int,6> volume{};
        for(int i=0;i<int(base.size());i++)if(untouched[i])volume[geo.parts[i].p]+=geo.parts[i].p;
        int d=max_element(volume.begin()+1,volume.end())-volume.begin();
        int tail=volume[d];
        // A sufficiently long run of complete, equal-dimension blocks.
        if(d>1&&tail>=max(24,min(64,active0*2/5))&&active0>=width+24){
            vector<int> early,late;
            vector<uint8_t> added(base.size());
            for(int x:direct){
                int v=geo.component[x];
                if(untouched[v]&&geo.parts[v].p==d){
                    if(!added[v]){
                        for(int j=0;j<d;j++)late.push_back(base[v].positions[j]);
                        added[v]=1;
                    }
                }else early.push_back(x);
            }
            if(int(late.size())!=tail||early.size()+late.size()!=direct.size())throw logic_error("signal grouping");
            early.insert(early.end(),late.begin(),late.end());direct.swap(early);
            scoremap.assign(basetau,width,active0-tail,tail,d,signal==3);
        }else{
            int usable=active0>=width+24?active0:r;
            scoremap.assign(basetau,width,0,usable,1,false);
        }
        signalbits=scoremap.used;signalmask=scoremap.selected;
    }
    void check_signature(){
        if(signal<2||scoremap.step==1||!check)return;
        int end=scoremap.first+(scoremap.stops-1)*scoremap.step+scoremap.used;
        if(end>active0||scoremap.first<width)throw logic_error("window outside live slots");
        for(int j=scoremap.first;j<end;j+=scoremap.step){
            int v=geo.component[label[p[j]]];
            for(int q=0;q<scoremap.step;q++)if(geo.component[label[p[j+q]]]!=v)throw logic_error("lost grouping");
        }
    }
    template<int D,int K,int P>inline void dispatch_score(){
        auto t=signal>=2?scoremap.order:1;
        usages[t]++;
        if(t==1)stream<D,K,P,1>();
        else if(t==2)stream<D,K,P,2>();
        else if(t==3)stream<D,K,P,3>();
        else if(t==4)stream<D,K,P,4>();
        else stream<D,K,P,5>();
    }
