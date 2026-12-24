    void circle(arc::Choice&h){
        auto&frame=h.root;
        frame.print(h.W);h.header();stages++;projected++;
        int credit=0;vector<int> level(h.a);
        double st=elapsed();filter.rows.clear();
        while(lower<best&&lower<=h.W){
            tick();int j=-1,priority=n+2;
            for(int i=0;i<h.a;i++){
                if(level[i]>=frame.units[i].credit)continue;
                int next=h.segs[i].lower(level[i]);
                if(next<priority){priority=next;j=i;}
            }
            if(j<0)break;
            auto&x=frame.units[j].reg;
            auto&arc=h.segs[j];
            int t=level[j];
            bool skip=t>=best;
            proj::Work v;
            if(!skip){
                proj::band::Cut c(arc.bound(t));
                if(!c.ok)throw logic_error("prefix table capacity");
                v=x.out.size()<=64?restricted<1>(x,c):restricted<2>(x,c);
                cout<<"BH -2 -2 "<<c.pairs<<" 1";
                for(int r=0;r<t;r++)cout<<" "<<c.w.a[r]<<" "<<c.w.b[r];
                cout<<"\n";
            }
            usage+=v;tick();
            int add=1+int(x.even);level[j]+=add;credit+=add;
            int d=h.bound(level);
            if(even&&(d&1))d++;
            lower=max(lower,min(d,best));
            cout<<"Y "<<j<<" "<<t<<" 10 "<<arc.rule+1<<" 0 "<<skip<<" "<<v.builds<<" "<<v.probes
                <<" "<<v.encounters<<" "<<v.matches<<" "<<v.tests<<" "<<v.peak<<" "<<credit<<" "<<lower<<" "<<elapsed()<<"\n";
        }
        kernel_time+=elapsed()-st;
        if(lower<best&&lower<=h.W)throw logic_error("circle proof incomplete");
    }
