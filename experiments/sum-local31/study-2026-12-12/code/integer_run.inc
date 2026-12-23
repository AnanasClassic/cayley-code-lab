    void integral(budget::Choice&h){
        auto&frame=h.root;
        frame.print(h.s.W);h.header();stages++;projected++;
        int credit=0;vector<int> level(h.s.a);
        double st=elapsed();filter.rows.clear();
        while(lower<best&&lower<=h.s.W){
            tick();int j=-1,priority=n+2;
            for(int i=0;i<h.s.a;i++){
                if(level[i]>=frame.units[i].credit)continue;
                int q=h.s.target(i);
                int next=(h.s.W*level[i]+q-1)/q;
                if(level[i]==q)next=n+1;
                if(next<priority){priority=next;j=i;}
            }
            if(j<0)break;
            auto&x=frame.units[j].reg;
            int t=level[j];
            bool skip=t>=best;
            proj::Work v;int ab=h.ablate;
            if(!skip){
                proj::band::Cut c(h.s.bound(j,t,ab));
                if(!c.ok&&ab){ab=0;c=proj::band::Cut(h.s.bound(j,t));}
                if(!c.ok)throw logic_error("prefix table capacity");
                v=x.out.size()<=64?restricted<1>(x,c):restricted<2>(x,c);
                cout<<"BH -3 -3 "<<c.pairs<<" 1";
                for(int r=0;r<t;r++)cout<<" "<<c.w.a[r]<<" "<<c.w.b[r];
                cout<<"\n";
            }
            usage+=v;tick();
            int add=1+int(x.even);level[j]+=add;credit+=add;
            int d=h.lower(level);
            if(even&&(d&1))d++;
            lower=max(lower,min(d,best));
            cout<<"Y "<<j<<" "<<t<<" 10 "<<ab+1<<" 0 "<<skip<<" "<<v.builds<<" "<<v.probes
                <<" "<<v.encounters<<" "<<v.matches<<" "<<v.tests<<" "<<v.peak<<" "<<credit<<" "<<lower<<" "<<elapsed()<<"\n";
        }
        kernel_time+=elapsed()-st;
        if(lower<best&&lower<=h.s.W)throw logic_error("integer arc proof incomplete");
    }
