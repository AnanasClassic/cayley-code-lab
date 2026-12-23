    // Equal nonzero generator columns give identical bits of every codeword.
    // Keep one movable coordinate from each class. The objective and H never change.
    int scheme=0,beta=0,live=0,classes=0,heavy=0,zeros=0,rwidth=0,nfixed=0;
    int label[N]{},mult[N+1]{},mobile[N]{};
    bool fixedrow[N]{};
    mt19937_64 setup_rng;
    long long changes=0,proposed=0,excess=0,over=0;
    uint64_t prob[N+1]{};
    void detect(){
        if(!scheme){rwidth=live=r;return;}
        using col=array<U,8>;
        vector<col> g(n,col{});
        for(int i=0;i<k;i++){
            g[f[i]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))g[p[j]][i>>6]|=1ULL<<(i&63);
        }
        vector<int> h(n);iota(h.begin(),h.end(),0);
        sort(h.begin(),h.end(),[&](int i,int j){return g[i]<g[j];});
        int old=-1;
        for(int x:h){
            if(g[x]==col{}){label[x]=0;zeros++;continue;}
            if(old<0||g[old]!=g[x])classes++;
            old=x;label[x]=classes;mult[classes]++;
        }
        for(int z=1;z<=classes;z++)heavy+=mult[z]>=2;
        if(classes<k)throw logic_error("inconsistent classes");
        live=classes-k;rwidth=scheme==4||scheme==6?r:live;
        if(rwidth<width+64)rwidth=r;
        for(int x=1;x<=n;x++)prob[x]=U(ldexp(exp(-.01*beta*x),63));
        setup_rng=windows;setup_rng.discard(123);
    }
    template<int D> inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("illegal move");
        Bits t=a[i];t.flip(j);
        const U bit=U(1)<<(j&63);
        for(int b=0;b<k;b++){
            U q=U(0)-U((a[b].w[j>>6]&bit)!=0);
            for(int l=0;l<D;l++)a[b].w[l]^=t.w[l]&q;
        }
        a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;
    }
    template<int D> void synchronize(){
        int seen[N+1]{};seen[0]=1;
        for(int i=0;i<k;i++){
            if(seen[label[f[i]]])throw logic_error("repeated information bit");
            seen[label[f[i]]]=1;
        }
        int j=0;
        for(int q=0;q<r;q++){
            int t=label[p[q]];if(seen[t])continue;
            seen[t]=1;
            if(q>j){
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(j)){a[i].flip(q);a[i].flip(j);}
                swap(p[j],p[q]);
            }
            j++;
        }
        if(j!=live)throw logic_error("residual size mismatch");
        vector<int> list(k);iota(list.begin(),list.end(),0);
        shuffle(list.begin(),list.end(),setup_rng);
        nfixed=0;fill(fixedrow,fixedrow+k,false);
        int target=min(k-12,(min(k,heavy)*beta+50)/100);
        if(scheme==2||scheme==4||scheme==5){
            vector<int> rows(classes+1,-1),cols(classes+1,-1),ranked;
            for(int i=0;i<k;i++)rows[label[f[i]]]=i;
            for(int i=0;i<live;i++)cols[label[p[i]]]=i;
            for(int g=1;g<=classes;g++)if(mult[g]>=2)ranked.push_back(g);
            shuffle(ranked.begin(),ranked.end(),setup_rng);
            if(scheme!=5)stable_sort(ranked.begin(),ranked.end(),[&](int i,int j){return mult[i]>mult[j];});
            for(int g:ranked){
                if(nfixed>=target)break;
                int t=rows[g];
                if(t<0){
                    int q=cols[g];
                    if(q<0)throw logic_error("missing representative");
                    for(int i:list)if(!fixedrow[i]&&a[i].at(q)){
                        int u=label[f[i]];pivot<D>(i,q);t=i;
                        rows[u]=-1;cols[u]=q;rows[g]=t;cols[g]=-1;
                        break;
                    }
                }
                if(t>=0){fixedrow[t]=true;nfixed++;}
            }
        }
        if(scheme==3){
            for(int i:list)if(nfixed<target){fixedrow[i]=true;nfixed++;}
        }
        int count=0;for(int i=0;i<k;i++)if(!fixedrow[i])mobile[count++]=i;
        if(count!=k-nfixed||count<1)throw logic_error("mobile size");
        iota(samplemap,samplemap+r,0);
        if(scheme==4||scheme==6){
            // Mix all residual positions only for sampling. Updating the basis
            // still uses the first 'live' positions through an external map.
            mt19937_64 randomizer=setup_rng;
            int init[N];iota(init,init+r,0);
            for(int q=r-1;q>0;q--){
                int y=randomizer()%(q+1);
                for(int i=0;i<k;i++)if(a[i].at(q)!=a[i].at(y)){a[i].flip(q);a[i].flip(y);}
                swap(p[q],p[y]);swap(init[q],init[y]);
            }
            for(int q=0;q<r;q++)samplemap[init[q]]=q;
        }
        if(check)validate_basis();
    }
    int samplemap[N]{};
    template<int D> inline void advance_bundle(){
        if(!scheme){advance_b<D>();return;}
        if(!bases||bases%restartEvery==0){
            if(bases)restart();
            synchronize<D>();
        }
        if(bases%restartEvery||!bases){
            if(scheme==7){
                for(int t=0;t<2*steps&&live;t++){
                    int i=moves()%k,j=samplemap[moves()%live];U coin=moves()>>1;proposed++;
                    if(!a[i].at(j))continue;
                    int loss=mult[label[f[i]]]-mult[label[p[j]]];
                    if(loss>0&&coin>=prob[loss])continue;
                    pivot<D>(i,j);changes++;
                }
            }else{
                for(int t=0;t<steps&&live;t++)for(int d=0;d<32;d++){
                    int i=mobile[moves()%(k-nfixed)],j=samplemap[moves()%live];proposed++;
                    if(!a[i].at(j))continue;
                    pivot<D>(i,j);changes++;break;
                }
            }
        }
        if(check){
            bool seen[N+1]{};seen[0]=true;
            for(int i=0;i<k+live;i++){
                int z=label[i<k?f[i]:p[samplemap[i-k]]];
                if(seen[z])throw logic_error("duplicate active column");
                seen[z]=true;
            }
        }
        if(!(bases&63)){
            for(int i=0;i<k;i++){int w=mult[label[f[i]]];excess+=w-1;over+=w>1;}
        }
        ++bases;
    }
    template<int K> inline void sample_active(){
        int off=windows()%max(1,rwidth-width-63);
        for(int i=0;i<k;i++){
            index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width);
        }
        if(check){
            validate_basis();
            for(int i=0;i<k;i++){
                hash(path,f[i]);for(int b=0;b<(r+63)/64;b++)hash(path,a[i].w[b]);
            }
            for(int j=0;j<r;j++)hash(path,p[j]);
        }
    }
