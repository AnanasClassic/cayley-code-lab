    template<int D> inline bool legal(int v,U pack,int slack)const{
        U covered=var[v].mask;
        int needed=(pack&covered)?0:1;
        if(needed>slack)return false;
        U rem=pack & ~covered;
        // The new odd checks with no conflict against remaining packed
        // checks are pairwise disjoint when the input has no 4-cycle.
        for(int l=0;l<D;l++){
            int c=neighbors[v][l];
            if(active[c])continue;
            if(!(adj(c)&rem))if(++needed>slack)return false;
        }
        return true;
    }
    template<int D,int RULE> inline int choose(int rem,int t){
        U graph[64],isolated=0,leaf=0,degree2=0,degree3=0;
        int choice=-1,score=100000;
        for(U a=live;a;a&=a-1){
            int i=id(a);int c=row[i];U q=adj(c);
            if(!q)return -1;
            int k=pc(q)-1;U u=low(a);graph[i]=q;
            isolated|=U(0-(k==0))&u;
            leaf|=U(0-(k==1))&u;
            degree2|=U(0-(k==2))&u;
            degree3|=U(0-(k==3))&u;
            int e=left[c];
            if constexpr(RULE==7)e=e-k;
            else if constexpr(RULE==8)e=e-3*k;
            else if constexpr(RULE==9)e=64*e-k;
            else if constexpr(RULE==10)e=3*e-k;
            else if constexpr(RULE==11)e=2*e-k;
            else if constexpr(RULE==12)e=4*e-k;
            else if constexpr(RULE==13)e=e*16+(k==0?-16:-k);
            else if constexpr(RULE==14)e=e*16+(k==0?16:-k);
            else if constexpr(RULE==15)e=e*16-k+(i%3);
            else e=e*16-k;
            if(e<score){score=e;choice=c;}
        }
        U packed=isolated,rest=live^isolated;
        U x=rest&leaf;
        while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
        if constexpr(RULE==16||RULE==17||RULE==21){
            while(rest){
                int y=-1,k=100;
                for(U q=rest;q;q&=q-1){int i=id(q);int w=pc(graph[i]&rest);if(w<k){k=w;y=i;if(w<=2)break;}}
                rest&=~graph[y];packed|=U(1)<<y;
            }
        }else{
            x=rest&degree2;
            while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
            x=rest&degree3;
            while(x){U q=graph[id(x)];packed|=low(x);x&=~q;rest&=~q;}
            while(rest){packed|=low(rest);rest&=~graph[id(rest)];}
        }
        int p=pc(packed);
        if(p>rem)return -1;
        if constexpr(RULE==18||RULE==19||RULE==20||RULE==17||RULE==21){
            if(p>=rem-((RULE==18||RULE==17)?0:1)){
                int best=left[choice],cost=999;
                U v0=(RULE==20||RULE==21)?live^packed:live;
                if(!v0)v0=live;
                for(U m0=v0;m0;m0&=m0-1){
                    int w=row[id(m0)],num=0;
                    for(int i=0;i<L;i++){
                        int v=hp[w].val[i];
                        if(!var[v].allow)continue;
                        if(legal<D>(v,packed,rem-p))num++;
                        if(num>best)break;
                    }
                    if(!num)return -1;
                    int a=num*16-left[w];
                    if(a<cost){best=num;cost=a;choice=w;}
                }
            }
        }
        (void)t;
        return choice;
    }
