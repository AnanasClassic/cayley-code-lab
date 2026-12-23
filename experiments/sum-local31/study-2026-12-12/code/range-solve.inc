    template<bool Reference=false>Choice restricted(int first,int last)const{
        if(t<2||t>16||t>m||m>MAXPOS||mem<1||mem>MAXREC)throw logic_error("planner limits");
        int M=m-t,H=M+1;
        double buf[2][MAXPOS+3],cumulative[2][MAXPOS+3];
        double *dp=buf[0],*nd=buf[1],*n1=cumulative[0],*n2=cumulative[1];
        struct Step{int16_t from,rule;};
        Step back[17][MAXPOS+3];
        fill(dp,dp+H,huge);dp[H]=0.;
        auto sum=[&](int rank,double*data){
            data[0]=0.;
            for(int x=0;x<H;x++)data[x+1]=data[x]+C(rank+x-1,rank-1)*C(m-rank-x,t-rank);
        };
        sum(1,n1);
        for(int j=1;j<t;j++){
            sum(j+1,n2);
            int k=t-j;
            nd[H]=dp[H];back[j][H]={int16_t(H),0};
            fill(nd,nd+H,huge);nd[0]=dp[0];back[j][0]={0,0};
            if(j>=first&&j<=last&&j<=8&&k<=8){
                double L[MAXPOS+3],R[MAXPOS+3];
                for(int x=1;x<=H;x++)L[x]=C(j+x-1,j);
                for(int y=0;y<H;y++)R[y]=C(m-j-y,k);
                auto improve=[&](int y,int from,int rule,double v){
                    if(v<nd[y]){nd[y]=v;back[j][y]={int16_t(from),int16_t(rule)};}
                };
                if constexpr(Reference){
                    for(int x=H;x>=1;x--)if(dp[x]<huge)
                        for(int y=min(x,H-1);y>=0;y--)for(int r=0;r<modes();r++){
                            double a=L[x],b=R[y];if(r&1)swap(a,b);
                            if(a>mem)continue;
                            auto f=line(j,r,cls(a));
                            improve(y,x,r,dp[x]+f.start+f.build*a+f.probe*b+f.pair*(n1[x]-n2[y]));
                        }
                }else{
                    // For a left table only the stored x's class matters.
                    // For a right table each class occupies an interval of y.
                    // The running minimum uses all eligible x >= max(1,y).
                    for(int r=0;r<modes();r++){
                        int from=(r&1)?0:1,until=(r&1)?H:H+1;
                        auto size=[&](int z){return r&1?R[z]:L[z];};
                        int z=from;
                        while(z<until){
                            double initial=size(z);
                            if(initial>mem){if(!(r&1))break;z++;continue;}
                            int e=cls(initial),lo=z++;
                            while(z<until&&size(z)<=mem&&cls(size(z))==e)z++;
                            int hi=z-1;
                            const auto f=line(j,r,e);
                            double wl=(r&1)?f.probe:f.build,wr=(r&1)?f.build:f.probe;
                            int x=(r&1)?H:hi,xmin=(r&1)?1:lo;
                            int ymax=(r&1)?hi:min(hi,H-1),ymin=(r&1)?lo:0;
                            double v=huge;int src=0;
                            for(int y=ymax;y>=ymin;y--){
                                while(x>=max(y,xmin)){
                                    double value=dp[x]+wl*L[x]+f.pair*n1[x];
                                    if(value<v){v=value;src=x;}
                                    x--;
                                }
                                if(src)improve(y,src,r,v+f.start+wr*R[y]-f.pair*n2[y]);
                            }
                        }
                    }
                }
            }
            swap(dp,nd);swap(n1,n2);
        }
        Choice a;a.price=dp[0];
        if(!a.valid())return a;
        a.b[t]=0;
        for(int j=t-1;j>=1;j--){
            Step h=back[j][a.b[j+1]];
            a.rule[j]=h.rule;a.b[j]=h.from;
        }
        if(a.b[1]!=H)throw logic_error("DP reconstruction");
        return a;
    }
