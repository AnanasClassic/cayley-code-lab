struct Bucket{
    // One word for the path and upper part of its key. Low address bits
    // are implicit. Collisions form chains and every match is reconstructed.
    static constexpr int cb=36;
    static constexpr U mask=(U(1)<<cb)-1;
    vector<int> head;
    vector<U> data,filter;
    vector<int> next;
    size_t bits=0;
    void reserve(size_t n){
        size_t m=8;while(m<n)m<<=1;
        if(m>size_t(1)<<29)throw runtime_error("table too large");
        head.assign(m,-1);data.clear();data.reserve(n);next.clear();next.reserve(n);
        size_t h=1;
        while(h*64<8*n && h<(1u<<17))h*=2;
        filter.assign(h,0);bits=h*64-1;
    }
    void add(U h,U code){
        if(code>mask)throw overflow_error("path storage");
        size_t i=(h>>26)&bits;
        filter[i>>6]|=U(1)<<(i&63);
        auto &q=head[h&(head.size()-1)];
        data.push_back((h&~mask)|code);next.push_back(q);q=int(data.size())-1;
    }
    template<class F> void get(U h,const F& f)const{
        size_t i=(h>>26)&bits;
        if(!((filter[i>>6]>>(i&63))&1))return;
        for(int p=head[h&(head.size()-1)];p!=-1;p=next[p])
            if(!((h^data[p])&~mask))f(data[p]&mask);
    }
};
