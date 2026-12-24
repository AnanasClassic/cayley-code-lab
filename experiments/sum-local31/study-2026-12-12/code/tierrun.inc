    void run(){
        check(best==D+1,"use a decision threshold");
        U total=0;storage=0;
        int costA=plans[0].price;int costB=D-costA;
        bool switchSide=false;
        for(auto&p:plans){
            check(p.price==costA||p.price==costB,"non-complementary weights");
            if(p.price==costA){
                check(!switchSide,"disordered plan");
                storage=add(storage,p.num);
            }else switchSide=true;
            total=add(total,p.num);
        }
        check(storage>0&&total<inf,"too many patterns");
        check(switchSide||costA==costB,"no probes");
        U capacity=((1ull<<table.maximum)*7)/10-1;
        size_t peak=0;U probes=0,rehash=0;
        bool stop=false;
        for(from=0;from<storage;from=until){
            passes++;until=min(storage,from+capacity);
            if(passes>1){
                peak=max(peak,table.size);probes+=table.probes;rehash+=table.rehashes;
                auto p=table.maximum;table=Slots<R>{};table.maximum=p;table.init(min(10u,p));
            }
            visits=from;skip=0;
            for(size_t i=0;i<plans.size();i++){
                auto&p=plans[i];
                auto startAt=begins[i];
                if(startAt+p.num<=from)continue;
                if(costA!=costB&&p.price==costA&&startAt>=until)continue;
                if(startAt+p.num<=visits)continue;
                current=&p;price=p.price;
                visits=startAt;skip=(startAt<from?from-startAt:0);
                if(section(0,K{})){
                    if(why=="range"){why="stages";continue;}
                    stop=true;break;
                }
                check(visits==startAt+p.num,"wrong volume");
            }
            if(stop)break;
            check(visits==total,"incomplete partition");
        }
        if(!stop)why="excluded";
        peak=max(peak,table.size);probes+=table.probes;rehash+=table.rehashes;
        cout<<"P "<<touched<<" "<<emitted<<" "<<passes<<" "<<peak<<" "<<collisions<<" "<<probes<<" "<<rehash
         <<" "<<total<<" "<<storage<<" "<<elapsed()<<" "<<why<<'\n';
    }

