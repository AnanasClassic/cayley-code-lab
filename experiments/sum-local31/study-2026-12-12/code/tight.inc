    template<int D,int RULE> inline bool price(int v,U P,int slack)const{
        U h=var[v].mask;
        int need=(P&h)?0:1;
        if(need>slack)return false;
        U rem=P&~h,oblig=0,all=0;
        int demand=0,dup=0;
        for(int i=0;i<D;i++){
            int c=neighbors[v][i];if(active[c])continue;
            U options=adj(c)&rem;
            ++demand;all|=options;
            if(!options){if(++need>slack)return false;}
            else if(!(options&(options-1))){
                if(oblig&options)++dup;
                oblig|=options;
            }
        }
        // Every newly odd check needs a different further variable.
        // Only slack-(extra cost of v) of them may avoid P altogether.
        if(need+dup>slack || demand>pc(all)+slack-((P&h)?0:1))return false;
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
            if constexpr(strategy==0)e=e-k;
            if constexpr(strategy==1)e=e*16-k+(k==0?16:0);
            if constexpr(strategy==2)e=e*4-k*5;
            if constexpr(strategy==3)e=e-k+(k==0?32:0);
            if constexpr(strategy==4)e=e*4-k*3;
            if constexpr(strategy==5)e=e*5-k*3+(k==0?7:0);
            if constexpr(strategy==6)e=e*8-k*7;
            if constexpr(strategy==7)e=e-k+(k<=1?3:0);
            if constexpr(strategy==8)e=e*4-k*3+(k==0?6:0);
            if constexpr(strategy==9)e=e*4-k+(k==0?5:0);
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
        if(slack==0){
            U free=live^packed;
            int mx=10;
            for(U a=free;a;a&=a-1){
                int i=id(a),v=pc(g[i]&P);
                if(!v)return -1;
                if(v<mx){mx=v;choice=row[i];if(v==1)break;}
            }
        }else if(slack==1 || (slack==2 && (level==2||level==4||level==7))){
            U free=live^packed;
            int cost=999;
            for(U a=free;a;a&=a-1){
                int i=id(a),c=row[i];
                int w=pc(g[i]&P);
                int e=w*16+left[c];
                if constexpr(level==1 || level==2)e=w*2+left[c]-pc(g[i]);
                if constexpr(level==3 || level==4)e=w*8+left[c]*2-pc(g[i]);
                if constexpr(level==5)e=w*16+left[c]*2+pc(g[i]);
                if constexpr(level==6 || level==7)e=w*16+left[c]*2-pc(g[i])*2;
                if constexpr(level==8)e=w*6+left[c]*2+pc(g[i]&leaf);
                if constexpr(level==9)e=w*3+left[c]-2*pc(g[i]&isolated)-pc(g[i]);
                if(e<cost){choice=c;cost=e;}
            }
        }
        (void)t;
        return choice;
    }
