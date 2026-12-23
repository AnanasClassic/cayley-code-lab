    // Each column has an integral budget SCALE, split into a residual
    // and one signed payment at each incident row. Forbidden coordinates
    // have no cost condition. A dummy port is fixed to zero as well.
    static constexpr int SCALE=128,MAXY=1024,OFF=8192;
    struct Dual {
        short y[M][8];
        int cash[N+1];
        short value[M];
    } store[48]{};
    int startD=5,loops=7,orderD=0,modeD=0,formula=0;
    int64_t effort[48]{},called[48]{},skipped[48]{};
    int expensives=0;
    void config(){
        if(getenv("R1"))startD=atoi(getenv("R1"));
        if(getenv("R2"))loops=atoi(getenv("R2"));
        if(getenv("R3"))orderD=atoi(getenv("R3"));
        if(getenv("R4"))modeD=atoi(getenv("R4"));
        if(getenv("R5"))formula=atoi(getenv("R5"));
        if(startD<1||startD>40||loops<1||loops>96)throw runtime_error("invalid diffusion config");
        for(int t=0;t<48;t++)for(int j=0;j<=N;j++)store[t].cash[j]=SCALE;
    }
    inline int pass(Dual& h0,int c,int coupl){
        auto &v=hp[c].val;
        auto& y=h0.y[c];
        int d[8];
        int a=1<<27,b=1<<27,lo=0,neg=0;
        for(int j=0;j<8;j++){
            const int val=h0.cash[v[j]]+y[j];
            d[j]=val;
            const int u=abs(val);
            neg|=(val<0)<<j;
            b=min(b,max(a,u));
            if(u<a)lo=j;
            a=min(a,u);
        }
        const int mis=(active[c]!=0)^(__builtin_popcount(neg)&1);
        const int mag=min(((b-a)*coupl+128)/256+mis*a,MAXY);
        neg^=(1-mis)<<lo;
        int cost=(1-__builtin_popcount(neg))*mag;
        for(int j=0;j<8;j++){
            int u=(neg&(1<<j))?-mag:mag;
            y[j]=u;
            h0.cash[v[j]]=d[j]-u;
        }
        // N is a dummy port permanently fixed to zero.
        h0.cash[N]=OFF;
        h0.value[c]=cost;return cost;
    }
    int check_dual(const Dual& h0)const{
        int u[N+1]={};int total=0;
        for(int c=0;c<m;c++){
            int even=0,odd=1<<27;
            for(int j=0;j<8;j++){
                int old=even, y=h0.y[c][j];
                even=min(old,odd+y);odd=min(odd,old+y);
            }
            int lo=active[c]?odd:even;
            if(h0.value[c]!=lo)throw logic_error("cost");
            total+=lo;
            for(int j=0;j<L;j++)u[hp[c].val[j]]+=h0.y[c][j];
        }
        for(int v=0;v<n;v++)if(var[v].allow){
            if(u[v]+h0.cash[v]!=SCALE)throw logic_error("variable dual");
            total+=min(0,h0.cash[v]);
        }
        return total;
    }
    inline int bound(int t,int b,int& choice,int& maxcredit){
        Dual& s=store[t];
        const Dual& old=store[t-1];
        memcpy(s.y,old.y,sizeof(s.y[0])*m);
        for(int v=0;v<n;v++)s.cash[v]=var[v].allow?old.cash[v]:OFF;
        s.cash[N]=OFF;
        int best=0;
        int last=0;
        ++called[t];
        int ord[M];
        for(int j=0;j<m;j++)ord[j]=j;
        if(orderD&1){
            int d0=0;
            for(int j=0;j<m;j++)if(active[j])swap(ord[j],ord[d0++]);
        }
        int limit=loops;
        for(int r=0;r<limit;r++){
            effort[t]++;
            int val=0;
            int coupling=128;
            if(formula)coupling=formula;
            if(orderD==0){
                for(int i=0;i<m;i++)val+=pass(s,i,coupling);
            }else{
                int flip=(orderD&2)&&(r%2);
                for(int j=0;j<m;j++)val+=pass(s,ord[flip?m-1-j:j],coupling);
            }
            for(int v=0;v<n;v++)val+=min(0,s.cash[v]);
            if(debug && (nodes<800 || nodes%1024==0) && check_dual(s)!=val)throw logic_error("bad dual estimate");
            if(val>b*SCALE)return 1;
            if(val>best)best=val;
            last=val;
        }
        if(!modeD)return 0;
        int maxscore=-1000000;int slack=SCALE*b-last;
        for(U a=live;a;a&=a-1){
            int c=row[id(a)],surv=0,mn=1000000,hits=0,po=0;
            for(int j=0;j<L;j++){
                int v=hp[c].val[j];if(!var[v].allow)continue;
                int d=s.cash[v];mn=min(mn,d);
                if(d<=slack)surv++;
                hits+=min(256,max(0,d));
                po+=pc(var[v].mask)-1;
            }
            if(!surv)return 1;
            int q=0;
            switch(modeD){
              case 1:q=-surv*64+po*12+min(mn,0);break;
              case 2:q=-surv*128+po*24+hits;break;
              case 3:q=hits+po*128-128*surv;break;
              case 4:q=po*192-384*surv-min(mn,0);break;
              case 5:q=-surv*128+po*24-hits;break;
              case 6:q=-surv*128+po*24-hits+left[c]*128;break;
              default:q=choice==c?1:0;break;
            }
            if(q>maxscore){maxscore=q;choice=c;}
        }
        maxcredit=slack;
        return 0;
    }

