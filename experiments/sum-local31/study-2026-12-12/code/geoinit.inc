    GeoBlocks geo;
    int locmode=0,walkmode=0,active0=0,signal=0,period0=2048,signalbits=64;
    bool analyzed=false;
    U signalmask=~U(0);
    vector<LocalStructure::Slot> buckets;
    vector<int> localwant,whole_groups,bit_groups;
    long long chunk_requested=0,chunk_ok=0,mixed_initial=0,whole_initial=0,marks_total=0,blocksum=0;
    double opt_tau=0.,gtarget=0.,gcost=0.;
    void inspect(const vector<Bits>&links,int depth){
        if(analyzed)return;
        if(!scheme)scheme=50;
        detect();
        vector<LocalStructure::col> gen(classes+1);
        for(int i=0;i<k;i++){
            gen[label[f[i]]][i>>6]|=1ULL<<(i&63);
            for(int j=0;j<r;j++)if(a[i].at(j))gen[label[p[j]]][i>>6]|=1ULL<<(i&63);
        }
        vector<vector<int>> E;
        if(depth>=5)for(auto&c:links)if(c.wt()<=6){
            int v[6],s=0;
            for(int j=0;j<n;j++)if(c.at(j)&&label[j]){
                int t=0;while(t<s&&v[t]!=label[j])t++;
                if(t==s)v[s++]=label[j];
                else v[t]=v[--s];
            }
            if(s>=5)E.emplace_back(v,v+s);
        }
        geo.construct(gen,mult,E,depth);
        if(geo.dims<k||geo.dims>classes)throw logic_error("group rank");
        active0=geo.dims-k;analyzed=true;
        cout<<"F blocks "<<geo.dims<<" "<<active0<<" "<<classes<<" "<<zeros<<" "<<geo.covered<<" "<<geo.triangle<<" "<<geo.quad<<" "<<geo.extra<<" "<<geo.skip<<" "<<geo.bad<<" "<<geo.nontrivial<<" "<<elapsed()<<char(10);
    }
    void configure_projective(){
        locmode=scheme%10;walkmode=scheme/10-2;
        if(walkmode<0||walkmode>4||!analyzed)throw logic_error("block policy");
        rwidth=active0>=64+width?active0:r;
        if(signal==1&&active0<64+width&&active0>=width+8){
            rwidth=active0;signalbits=rwidth-width;
            signalmask=~U(0)>>(64-signalbits);
            tau=clamp(int(round(.5*signalbits-(32.-tau)*sqrt(signalbits/64.))),0,signalbits);
        }
        double tilt=locmode==9?.01*intensity:0.;
        geo.profile(mult,tilt);geo.allocation(k);
        cout<<"F opt "<<geo.real<<" "<<geo.forced<<" "<<geo.splits<<" "<<geo.dpvalue<<" "<<tilt<<" "<<signalbits<<char(10);
        int l=geo.kinds.size();
        buckets.resize(l);localwant.assign(l,0);
        mt19937_64 origin=setup_rng;
        setup_rng.seed(origin()^0x8097D1E251B7BEA9ULL);
        policy_rng.seed(origin()^0xE044A7BB34DA34C1ULL);
        vector<double> bits(l,0);
        if(geo.dims>k){
            mixlaw::Curve law(geo.kinds,k);
            // Same initialization overhead on matched controls.
            auto z=law.solve(locmode==5?.25*intensity:locmode==3||locmode==6?law.r:23.);
            opt_tau=law.E;
            if(locmode==4)z=law.first;
            gcost=z.D;gtarget=z.rate;
            if(locmode==6){
                double prop=min(1.,intensity/100.);
                for(int j=0;j<l;j++)z.b[j]=(1.-prop)*law.first.b[j]+prop*z.b[j];
            }
            for(int j=0;j<l;j++){
                auto&t=geo.kinds[j];
                if(locmode==7)z.b[j]=t.a*(1.-double(k)/geo.dims);
                bits[j]=min(t.a,max(0.,t.a-z.b[j]))*t.p;
            }
        }else for(int j=0;j<l;j++)bits[j]=geo.kinds[j].a*geo.kinds[j].p;
        if(locmode==9){
            fill(bits.begin(),bits.end(),0.);
            for(int i=0;i<int(geo.parts.size());i++)bits[geo.parts[i].type]+=geo.ranks[i];
        }
        // Round by minimizing absolute allocation error, then split count.
        // Ties may differ between equivalent types. Each allocation is
        // feasible on the ambient product before repair on the subcode.
        vector<double> prev(k+1,1.e90),next;
        vector<vector<int>> back;
        prev[0]=0.;
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];buckets[j].p=t.p;
            next.assign(k+1,1.e90);back.emplace_back(k+1,-1);
            for(int u=0;u<=min(k,int(t.p*t.a));u++){
                double v=abs(bits[j]-u)+(u%t.p?1.e-6:0.);
                for(int q=0;q<=k-u;q++)if(prev[q]+v<next[u+q]-1.e-10){
                    next[u+q]=prev[q]+v;back.back()[u+q]=u;
                }
            }
            prev.swap(next);
        }
        int remaining=k;
        for(int j=l-1;j>=0;j--){
            int q=back[j][remaining];
            if(q<0||q>remaining)throw logic_error("allocation rounding");
            localwant[j]=q;remaining-=q;
        }
        if(remaining)throw logic_error("quota total");
        for(int j=0;j<l;j++){
            auto&t=geo.kinds[j];cout<<"F inner "<<t.p<<" "<<t.n<<" "<<geo.per[j].size()<<" "<<localwant[j]<<" "<<bits[j]<<char(10);
        }
    }
