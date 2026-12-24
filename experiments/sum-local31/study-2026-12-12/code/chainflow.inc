    vector<int> how;
    vector<Peel> peel;
    int engine=0;
    struct End {int coord;U cnt;Row row;};
    using Edges=array<vector<End>,2>;
    void chains(){
        vector<int> base(G+1);
        for(int i=0;i<G;i++)base[i+1]=base[i]+blocks[i].size();
        check(base.back()==n,"positions");
        // New lists are concatenations of independent components, grouped by the
        // location of a parity check with odd intersection, then by the boundary.
        U upper=expected;Big pairs=0;expected=0;library=0;
        for(int j=0;j<=D;j++){
            map<int,Edges> data;
            for(int s=0;s<=1;s++){
                List&L=side[s].layers[s?D-j:j];
                auto&V=L.rows;
                for(size_t a=0;a<V.size();a++){
                    Row r=V[a];U cnt=(a+1<V.size()?V[a+1].start:L.count)-r.start;
                    int id=0,t=s?n:-1;
                    if(r.index<G){
                        int g=s?r.index:G-1-r.index;
                        auto sz=blocks[g].size();
                        if(sz>1 && __builtin_popcount(r.bits)%2)id=g+1;
                        check(r.bits,"empty endpoint");
                        int mask=how[g]==2?(1<<sz)-1:r.bits;
                        t=base[g]+(s?__builtin_ctz(mask):31-__builtin_clz(mask));
                    }
                    data[id][s].push_back({t,cnt,r});
                }
                L=List{};
            }
            for(auto&kv:data){
                auto&v=kv.second;
                if(v[0].empty()||v[1].empty())continue;
                for(int s=0;s<=1;s++)stable_sort(v[s].begin(),v[s].end(),
                    [s](const End&a,const End&b){return s?a.coord>b.coord:a.coord<b.coord;});
                if(v[0].front().coord>=v[1].front().coord)continue;
                Peel H;H.j=j;
                for(int s=0;s<=1;s++){
                    auto&r=v[s];auto&o=v[1-s];
                    int b=o.size();U degree=0;
                    for(const auto&m:o)degree=add(degree,m.cnt);
                    check(degree<inf,"too many records");
                    List&L=side[s].layers[s?D-j:j];
                    Ferrers&f=H.F[s];f.C=cap;f.base=L.count;
                    for(auto&m:r){
                        while(b&&(s?m.coord<=o[b-1].coord:m.coord>=o[b-1].coord)){
                            --b;degree-=o[b].cnt;
                        }
                        if(!degree)break;
                        f.append(m.cnt,degree);L.append(m.row,m.cnt);
                    }
                    check(f.n&&f.n==L.count-f.base&&L.count<inf,"bad Ferrers order");
                }
                pairs+=H.F[0].area;
                H.design(engine>=2);
                expected=add(expected,H.price);library=add(library,add(H.F[0].n,H.F[1].n));
                peel.push_back(move(H));
            }
        }
        check(expected<inf&&expected<=upper,"large schedule");
        check((!side[0].ways[0][D])==peel.empty(),"no crossing");
        check(pairs>=side[0].ways[0][D],"incomplete diagram");
        if(kind<4&&side[0].ways[0][D]<inf)check(pairs==side[0].ways[0][D],"repetition");
        stable_sort(peel.begin(),peel.end(),[this](const Peel&a,const Peel&b){
            if(engine==3){
                long double u=static_cast<long double>(a.F[0].area)/a.price;
                long double v=static_cast<long double>(b.F[0].area)/b.price;
                if(u!=v)return u>v;
            }
            return a.price<b.price;
        });
    }
    void visit(int source,int j,U l,U h,U a,U b){
        check(l<h&&h-l<=cap&&a<b,"bad comparison window");
        s=source;w=s?D-j:j;t=D-w;from=l;
        table=Slots<R>{};table.maximum=I(power);table.init(min(10,power));
        ++passes;building=true;scan(s,w,l,h);
        if(!stop){building=false;scan(1-s,t,a,b);}
        peak=max(peak,U(table.size));probes+=table.probes;rehashes+=table.rehashes;
    }
    void process(Peel&H){
        int a=H.first,b=1-a;const auto&X=H.F[a];const auto&Y=H.F[b];
        U i=H.count[0],j=H.count[1];
        U before=touched;
        for(U z=0;z<i&&!stop;z++)
            visit(a,H.j,X.base+z*cap,X.base+(z+1)*cap,Y.base,Y.base+X.cell(z).first);
        if(stop)return;
        U top=X.cell(i).first;
        check(j*cap<top&&top-j*cap<=cap,"last block");
        for(U k=0;k<=j&&!stop;k++)
            visit(b,H.j,Y.base+k*cap,Y.base+min(top,(k+1)*cap),X.base+i*cap,X.base+Y.cell(k).first);
        check(stop||touched-before==H.price,"bad peeling price");
    }

