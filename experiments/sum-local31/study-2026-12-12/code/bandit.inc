    // At most four actions are sampled, without replacement. Only these
    // are evaluated. The baseline uses earlier episodes and no future labels.
    Net rl;
    mt19937_64 policy_rng;
    double baseline=0, rewards=0;
    int episodes=0,updates=0;
    double cdf[49]{};
    int threshold=0;
    static double bin_cdf(int n,int a){
        if(a<0)return 0;
        if(a>=n)return 1;
        double p=ldexp(1.,-n),q=p;
        for(int i=1;i<=a;i++){p*=double(n-i+1)/i;q+=p;}
        return min(1.,q);
    }
    void initialize_tail(){
        int seen=48+width;
        if(c.r<seen)throw runtime_error("overlapping or padded projection");
        int a=0;
        while(bin_cdf(c.r-width,a)<1./(K*B))++a;
        threshold=4+a;
        for(int j=0;j<=48;j++)cdf[j]=bin_cdf(c.r-seen,a-j);
    }
    void reinforce(const Group& g){
        float pred[K],y[K][16],eff[K]{};
        bool live[K];
        for(int j=0;j<K;j++){pred[j]=rl.forward(g.a[j].x,y[j]);live[j]=true;}
        int best=c.n+1;
        for(int step=0;step<4;step++){
            double hi=-1e30,sum=0,p[K]{};
            for(int j=0;j<K;j++)if(live[j])hi=max(hi,double(pred[j]));
            for(int j=0;j<K;j++)if(live[j])sum+=(p[j]=exp(pred[j]-hi));
            double r=generate_canonical<double,53>(policy_rng)*sum;
            int pick=-1;
            for(int j=0;j<K;j++)if(live[j]){
                eff[j]+=p[j]/sum;
                if(pick<0 && (r-=p[j])<0)pick=j;
            }
            if(pick<0){for(int j=K-1;j>=0;j--)if(live[j]){pick=j;break;}}
            live[pick]=false;eff[pick]-=1;
            best=min(best,resolve(g.a[pick]));
        }
        double reward=double(-best);
        if(!episodes)baseline=reward;
        float advantage=(reward-baseline)/sqrt(max(1.,(c.r-width)*.25));
        for(int j=0;j<K;j++)rl.back(g.a[j].x,y[j],advantage*eff[j]);
        baseline+=.04*(reward-baseline);
        rewards+=reward;
        if(!(++episodes%8)){rl.update(.0045f);updates++;}
    }
    void rl_train(){
        auto mc=c.moves,wc=c.windows;
        c.moves.seed(seed^891744);c.windows.seed(seed^3884787);
        c.phase="bandit";c.restart();
        number=0;
        double t=c.elapsed();
        while(number<4096&&!c.timeup()){
            for(int i=0;i<6;i++)c.change();
            batch(false,min(4096,number+8),14);
        }
        cout<<"F rl "<<episodes<<" "<<updates<<" "<<c.elapsed()-t<<" "<<-rewards/max(1,episodes)<<"\n";
        rl.dump("rl");
        c.moves.seed(seed);c.restart();c.windows=wc;
        if(c.moves!=mc)throw logic_error("initial stream mismatch");
    }
