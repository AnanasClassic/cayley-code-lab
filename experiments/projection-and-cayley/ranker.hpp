// A deliberately small linear ranker. Normalize each feature across the current
// basis so its scale is comparable when transferring from k=18 to k=100.
using Features=vector<vector<double>>;
Features features_for(int p,int width,int windows,int upper,bool simple){
    Features f(k,vector<double>(7));
    for(int i=0;i<k;i++){
        f[i][0]=wt(G[i]);
        f[i][1]=n;
        for(int j=0;j<k;j++)if(i!=j)f[i][1]=min(f[i][1],double(wt(G[i]^G[j])));
        f[i][4]=1e20;
    }
    width=min(width,r);
    auto weights=probabilities(r-width,upper-1-p,width);
    for(int q=0;q<windows&&!simple;q++){
        auto rows=piv;
        shuffle(rows.begin(),rows.end(),rng);
        Ids sig(k);
        for(int i=0;i<k;i++)for(int j=0;j<width;j++)sig[i]|=int(G[i][rows[j]])<<j;
        auto all=counts(sig,p,width);
        for(int i=0;i<k;i++){
            auto hist=containing(all,sig[i],p,width);
            double odds=inner_product(hist.begin(),hist.end(),weights.begin(),0.);
            double value=log(max(1e-200,odds));
            f[i][2]+=value/windows;
            f[i][3]+=value*value/windows;
            f[i][4]=min(f[i][4],value);
            f[i][5]+=log1p(hist[0]);
            f[i][6]+=log1p(hist[0]+hist[1]);
        }
    }
    for(auto& row:f)row[3]=sqrt(max(0.,row[3]-row[2]*row[2]));
    for(int j=0;j<7;j++){
        double mean=0,var=0;
        for(auto& row:f)mean+=row[j]/k;
        for(auto& row:f)var+=(row[j]-mean)*(row[j]-mean)/k;
        for(auto& row:f)row[j]=var<1e-12?0.:(row[j]-mean)/sqrt(var);
    }
    return f;
}

Selection learned_selection(string rule,int p,int width,int windows,int upper,int cap){
    static vector<double> coef;
    if(coef.empty()){
        ifstream input("rankers/"+rule+".txt");
        double value;
        while(input>>value)coef.push_back(value);
        if(coef.size()!=7)throw runtime_error("invalid ranker");
    }
    auto f=features_for(p,width,windows,upper,rule.find("basic")==0);
    vector<double> score(k);
    Ids order(k);
    iota(order.begin(),order.end(),0);
    shuffle(order.begin(),order.end(),rng);
    for(int i=0;i<k;i++)score[i]=inner_product(f[i].begin(),f[i].end(),coef.begin(),0.);
    stable_sort(order.begin(),order.end(),[&](int a,int b){return score[a]>score[b];});
    order.resize(min(cap,k));
    return {order,k};
}

void generate(int samples){
    n=48;r=30;k=18;
    piv.resize(r);iota(piv.begin(),piv.end(),0);
    for(int sample=0;sample<samples;sample++){
        rng.seed(9000031ULL+sample);
        G.clear();
        for(int i=0;i<k;i++){
            B x(rng()&((1ULL<<r)-1));
            x.set(r+i);
            G.push_back(x);
        }
        // Union of all optimal supports, separately for every order and globally.
        vector<int> optimum(k+1,n+1),support(k+1);
        B word;
        for(int i=1;i<(1<<k);i++){
            word^=G[__builtin_ctz(i)];
            int mask=i^(i>>1),w=wt(word);
            for(int j:{0,__builtin_popcount(mask)}){
                if(w<optimum[j]){optimum[j]=w;support[j]=0;}
                if(w==optimum[j])support[j]|=mask;
            }
        }
        int upper=min(optimum[1],optimum[2]);
        for(int p=2;p<=6;p++)for(int width:{7,10}){
            auto f=features_for(p,width,4,upper,false);
            for(int i=0;i<k;i++){
                cout<<sample<<" "<<p<<" "<<width<<" "<<((support[0]>>i)&1)<<" "<<((support[p]>>i)&1);
                for(double v:f[i])cout<<" "<<v;
                cout<<"\n";
            }
        }
    }
}
