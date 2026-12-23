    // Each address has its own probe list. Each of P-1 disjoint sets of
    // unit offsets supplies at most one. Optional exact best among all ties.
    int policy=0,bonus=0;
    alignas(64) uint16_t probelist[8192][8]{};
    alignas(64) uint16_t score[8192]{},single[8192]{};
    template<int K,int P>void guides(){
        const int M=B/K,h=width-chunklog;
        if(!policy||M>8192)throw logic_error("guide settings");
        if(policy==1)return;
        if(bonus){
            memset(single,0,M*sizeof(uint16_t));
            for(int j=0;j<L-1;j++)single[(index[j]^index[L-1])>>chunklog]++;
            for(int b=0;b<M;b++)score[b]=min(K,int(curs[b]))+bonus*min(K,int(single[b]));
        }else for(int b=0;b<M;b++)score[b]=min(K,int(curs[b]));
        if(policy==4)for(int b=0;b<M;b++)score[b]=65535-score[b];
        if(h<P)return;
        if(policy==3){
            for(int b=0;b<M;b++){
                int a[16],v[16]{};
                for(int q=0;q<h;q++){
                    int m=b^(1<<q),value=score[m];
                    int p=q;
                    while(p>0&&v[p-1]<value){a[p]=a[p-1];v[p]=v[p-1];p--;}
                    a[p]=m;v[p]=value;
                }
                for(int s=1;s<P;s++)probelist[b][s]=a[s-1]*K;
            }
        }else{
            for(int t=1;t<P;t++){
                int e=1<<(t-1);
                int step=P-1;
                // Pair or small tournament between *disjoint* offset sets.
                if((t-1)+step>=h)break;
                if((t-1)+2*step>=h){
                    int f=e<<step;
                    for(int b=0;b<M;b++)
                        probelist[b][t]=((score[b^f]>score[b^e])?(b^f):(b^e))*K;
                }else if((t-1)+3*step>=h){
                    int f=e<<step,g=f<<step;
                    for(int b=0;b<M;b++){
                        int u=(score[b^f]>score[b^e])?f:e;
                        probelist[b][t]=(b^((score[b^g]>max(score[b^f],score[b^e]))?g:u))*K;
                    }
                }else{
                    alignas(64) uint16_t a[8192];
                    for(int b=0;b<M;b++)a[b]=uint16_t(b^e);
                    for(int q=t-1+step;q<h;q+=step){
                        int g=1<<q;
                        for(int b=0;b<M;b++)if(score[b^g]>score[a[b]])a[b]=uint16_t(b^g);
                    }
                    for(int b=0;b<M;b++)probelist[b][t]=a[b]*K;
                }
            }
        }
        if(check){
            for(int b=0;b<M;b++)for(int j=0;j<P;j++){
                int u=probelist[b][j]/K;
                if(j==0){if(u!=b)throw logic_error("center");continue;}
                for(int e=0;e<j;e++)if(probelist[b][j]==probelist[b][e])throw logic_error("duplicate");
                int d=u^b;
                if(d<=0||d&(d-1))throw logic_error("not nearest");
                if(policy==3){
                    int lo=score[u];
                    for(int q=0;q<h;q++){
                        int f=b^(1<<q);
                        if(score[f]<=lo)continue;
                        int t=1;while(t<P&&probelist[b][t]!=f*K)t++;
                        if(t==P)throw logic_error("missed tie");
                    }
                }else{
                    if(__builtin_ctz(d)%(P-1)!=j-1)throw logic_error("wrong band");
                    for(int q=j-1;q<h;q+=P-1)
                        if(score[u]<score[b^(1<<q)])throw logic_error("band score");
                }
            }
        }
    }
    template<int D,int K,int P,bool A>inline void streamguide(){
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        const __m512i limit64=_mm512_set1_epi64(tau);
#endif
        const unsigned center=~unsigned(K-1);
        for(int i=L+1;i<k;i++){
            const U x=index[i],y=sig[i];
            for(int j=L;j<i;j++){
                const unsigned base=(x^index[j])&center;
                const uint16_t* ptr=probelist[base/K];
                const U value=y^sig[j];
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
                __m512i rhs=_mm512_set1_epi64(value);
                U hits=0;
#pragma GCC unroll 16
                for(int b=0;b<K*P;b+=8){
                    unsigned start=b<K?base:(A?ptr[b/K]:base^offsets[b/K]);
                    __m512i word=_mm512_load_si512(table+start+(b%K));
                    __m512i pc=_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word));
                    hits|=U(_mm512_cmp_epu64_mask(pc,limit64,_MM_CMPINT_LE))<<b;
                }
                while(hits){
                    int t=__builtin_ctzll(hits);hits&=hits-1;
                    unsigned start=A?ptr[t/K]:base^offsets[t/K];
                    joined<D>(start+(t%K),i,j);
                }
#else
                for(int b=0;b<P;b++){
                    unsigned start=A?ptr[b]:base^offsets[b];
                    for(int t=0;t<K;t++)if(__builtin_expect(pop(value^table[start+t])<=tau,0))
                        joined<D>(start+t,i,j);
                }
#endif
            }
        }
    }
    template<int D,int K,int P>void search(){
        static_assert(P>=2&&P<=8&&K>=8);
        for(int b=0;b<B/K;b++)for(int t=0;t<P;t++)probelist[b][t]=(b*K)^offsets[t];
        while((elapsed()<end_time||bases<base_goal||quick<fast_goal||checks<full_goal)
                 &&bases<budget_bases&&best>1){
            advance_b<D>();prepare<K>();
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;
            fill_list<K,false,true>();
            if(check)for(int i=0;i<B;i++)valid+=bool(ids[i]);
            if(policy){
                guides<K,P>();
                streamguide<D,K,P,true>();
            }else streamguide<D,K,P,false>();
            inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);
        }
    }
    template<int D>void dispatch(){
        if(chunklog==3&&way==4)search<D,8,2>();
        else if(chunklog==3&&way==5)search<D,8,4>();
        else if(chunklog==3&&way==6)search<D,8,8>();
        else if(chunklog==4&&way==5)search<D,16,2>();
        else if(chunklog==4&&way==6)search<D,16,4>();
        else throw logic_error("unsupported guide");
    }
