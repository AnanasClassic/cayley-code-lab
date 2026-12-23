    // All uses of price() require no 4-cycle. Along a branch the packed
    // old rows outside column v remain disjoint. A new demand is charged
    // only if no remaining packed row can share an available column with it.
    template<int D> inline bool price(int v,U P,int slack)const{
        U h=var[v].mask;
        int need=(P&h)?0:1;
        if(need>slack)return false;
        U rem=P&~h;
        for(int i=0;i<D;i++){
            int c=neighbors[v][i];
            if(!active[c] && !(adj(c)&rem) && ++need>slack)return false;
        }
        return true;
    }
    template<int D,int RULE> inline int choose(int rem,int t,U& P,int& slack){
        const int strategy=RULE%10;
        U g[64],isolated=0,leaf=0;
        int choice=-1,score=100000;
        for(U a=live;a;a&=a-1){
            int i=id(a);int c=row[i];U q=adj(c);
            if(!q)return -1;
            int k=pc(q)-1;U u=low(a);g[i]=q;
            isolated|=U(0-(k==0))&u;
            leaf|=U(0-(k==1))&u;
            int e=left[c];
            if constexpr(strategy==0)e=e*16-k;
            if constexpr(strategy==1)e=e-k;
            if constexpr(strategy==2)e=e*16-k+(k==0?16:0);
            if constexpr(strategy==3)e=e-3*k;
            if constexpr(strategy==4)e=e*2-3*k;
            if constexpr(strategy==5)e=e-k+(k==0?40:0);
            if constexpr(strategy==6)e=e*5-k*3+(k==0?7:0);
            if constexpr(strategy==7)e=4*e-3*k;
            if constexpr(strategy==8)e=4*e-k+(k==0?8:0);
            if constexpr(strategy==9)e=16*e-4*k+(k<2?24:0);
            if(e<score){score=e;choice=c;}
        }
        U packed=isolated,rest=live^isolated;
        U x=rest&leaf;
        while(x){U q=g[id(x)];packed|=low(x);x&=~q;rest&=~q;}
        while(rest){
            int y=-1,k=100;
            for(U q=rest;q;q&=q-1){int i=id(q);int w=pc(g[i]&rest);if(w<k){k=w;y=i;if(w<=2)break;}}
            rest&=~g[y];packed|=U(1)<<y;
        }
        P=packed;
        slack=rem-pc(packed);
        if(slack<0)return -1;
        constexpr int level=RULE/10;
        if constexpr(level==0 || level==1 || level==5 || level==6){
            if(slack<=(level==0||level==5?0:1)){
                int best=left[choice],cost=999;
                U v0=(level==0||level==5)?live:live^packed;
                if(!v0)v0=live;
                for(U m0=v0;m0;m0&=m0-1){
                    int w=row[id(m0)],num=0;
                    for(int i=0;i<L;i++){
                        int v=hp[w].val[i];
                        if(!var[v].allow)continue;
                        if(price<D>(v,P,slack))num++;
                        if(num>best)break;
                    }
                    if(!num)return -1;
                    int a=num*16-left[w];
                    if(a<cost){best=num;cost=a;choice=w;}
                }
            }
        }
        if constexpr(level>=2 && level<=4 || level>=7){
            if(slack==0){
                U free=live^packed;
                // Each unmarked check must be resolved by a column touching
                // P. Its admissible count equals its degree into P because
                // the graph has no parallel intersections.
                int mx=10;
                for(U a=free;a;a&=a-1){
                    int i=id(a),v=pc(g[i]&P);
                    if(!v)return -1;
                    if(v<mx){mx=v;choice=row[i];if(v==1)break;}
                }
            }
            if constexpr(level==3||level==4||level>=7){
                if(slack==1){
                    U free=live^packed;
                    int cost=999;
                    for(U a=free;a;a&=a-1){
                        int i=id(a),c=row[i];
                        int w=pc(g[i]&P);
                        int e=(level==3)?w*16+left[c]:w*2+left[c]-pc(g[i]);
                        if(e<cost){choice=c;cost=e;}
                    }
                }
            }
        }
        (void)t;
        return choice;
    }
