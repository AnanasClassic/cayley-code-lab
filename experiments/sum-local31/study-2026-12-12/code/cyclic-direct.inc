    // Independent information-set control. The first two selected message
    // positions are a contiguous range in a precomputed table. The inner
    // reduction is the same SIMD code as the unconstrained direct solver.
    template<int D> void stair_choose(const System&A,Pairs&P,int limit,int h,int weight,
            Vec msg,State<D>x,const proj::band::Bounds&w,I&used){
        if(h==2){
            int cnt=bin(limit-w.a[0])-bin(w.a[1]-w.a[0]);
            if(cnt<0)throw logic_error("pair interval");
            used+=cnt;
            if((used&131071)<cnt)tick();
            stair_last<D>(A,P,cnt,weight,msg,x);
        }else if(h==1){
            used+=max(0,limit-w.a[0]);
            for(int j=w.a[0];j<limit;j++){
                int wt=weight+x.add(A,j).weight();
                if(wt<best)success(A,msg|unit(j),wt);
            }
        }else for(int j=w.a[h-1];j<limit;j++)
            stair_choose<D>(A,P,j,h-1,weight,msg|unit(j),x.add(A,j),w,used);
    }
    template<int D>proj::Work systematic(const proj::Region&u,const proj::band::Cut&c){
        if(u.m!=k||u.s!=k||u.tail||u.c)throw logic_error("information set required");
        proj::Work z;
        if(!c.w.valid)return z;
        if(!c.w.t){z.matches=z.tests=1;return z;}
        System A;
        for(int i=0;i<k;i++){
            A.coord[i]=u.pos[i];
            for(int v=0;v<D;v++)A.row[v][i]=u.elt[i].v[v];
        }
        for(int i=0;i<r;i++)A.coord[k+i]=u.out[i];
        Pairs P;
        if(c.w.t>=2){
            int ptr=0;
            for(int i=c.w.a[1];i<k;i++)
                for(int j=c.w.a[0];j<i;j++,ptr++){
                    for(int v=0;v<D;v++)P.v[v][ptr]=A.row[v][i]^A.row[v][j];
                    P.first[ptr]=i;P.second[ptr]=j;
                }
        }
        I used=0;stair_choose<D>(A,P,k,c.w.t,c.w.t,0,{},c.w,used);
        if(used!=c.pairs)throw logic_error("systematic staircase count");
        z.matches=z.tests=used;return z;
    }

