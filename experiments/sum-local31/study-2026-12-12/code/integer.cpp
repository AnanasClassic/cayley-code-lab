// Joint depth and window allocation for exact minimum distance. C++17.
// Only a completed layer can raise the lower bound. Partial searches
// retain both the best independently checked word and the previous certificate.
#define DIRECT_LIBRARY
#include "direct.cpp"
#include "gate/roofframe.hpp"
#include "edgeplan.hpp"
#include "orbit.hpp"
#include "gate/cycleplan.hpp"
#include "gate/cyclic-histo.hpp"
#include "gate.hpp"
#include "arc.hpp"
#include "integerarc.hpp"
struct Extended:Direct{
    int par=0;
    gated::Filter filter;
    vector<Vec> original;
    using Direct::Direct;
    proj::Work usage;
    int projected=0;
    int join=-1,calibrated=0,reserve=0,symmetry=0;
    proj::cost::Decision saved;
    int action=0,style=0;
    template<int D> inline void stair_last(const System&A,Pairs&Dp,int cnt,int w,Vec msg,State<D>x){
        int maxpar=best-w-1;
        if(maxpar<0)return;
        int j=0;
#if defined(__AVX512VPOPCNTDQ__) && !defined(SCALAR)
        for(;j+8<=cnt;j+=8){
            __m512i wt=_mm512_setzero_si512();
            for(int f=0;f<D;f++){
                auto u=_mm512_xor_si512(_mm512_set1_epi64(x.v[f]),_mm512_load_si512(Dp.v[f]+j));
                wt=_mm512_add_epi64(wt,_mm512_popcnt_epi64(u));
            }
            unsigned mask=_mm512_cmp_epu64_mask(wt,_mm512_set1_epi64(maxpar),_MM_CMPINT_LE);
            while(mask){
                int h=j+__builtin_ctz(mask);mask&=mask-1;
                int v=w;for(int f=0;f<D;f++)v+=pop(x.v[f]^Dp.v[f][h]);
                if(v<best)success(A,msg|unit(Dp.first[h])|unit(Dp.second[h]),v);
                maxpar=best-w-1;if(maxpar<0)return;
            }
        }
#endif
        for(;j<cnt;j++){
            int v=0;for(int f=0;f<D;f++)v+=pop(x.v[f]^Dp.v[f][j]);
            if(__builtin_expect(v<=maxpar,0)){
                success(A,msg|unit(Dp.first[j])|unit(Dp.second[j]),w+v);
                maxpar=best-w-1;if(maxpar<0)return;
            }
        }
    }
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
        System A{};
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


    int weave=0,ballot=0;
    template<int D> proj::Work restricted(const proj::Region&u,const proj::band::Cut&c){
        proj::Matcher<D>matcher(u,best,false,
            [&](const Bits&x,int wt){announce(wt,x);},[&]{tick();});
        filter.inject(matcher);proj::band::Sorted<D>(matcher).run(c,style);return matcher.work;
    }
    void sample_budget(int rule){
        if(!rule||!precision){upper_probe();return;}
        even=true;
        for(int i=0;i<k;i++)if(!(a[i].wt()&1))even=false;
        lower=1+int(even);estimated=guess();
        Alloc estimator(n,k,max(0,estimated-1));
        I work=min(estimator.full(false,8).cost,estimator.disjoint(true).cost);
        auto rounds=[&](int nrounds){
            if(r<=64)probe<1>(nrounds);
            else if(r<=128)probe<2>(nrounds);
            else if(r<=192)probe<3>(nrounds);
            else probe<4>(nrounds);
        };
        rounds(int(clamp<I>(work/150000,20,rule==1?1600:400)));
        if(rule>=2&&best>estimated&&work>16000000&&elapsed()<.04*limit){
            rounds(int(clamp<I>(work/100000,200,3500)));
            if(rule==3&&best>estimated+1&&work>500000000&&elapsed()<.04*limit)rounds(14000);
        }
        probe_time=elapsed();upper_after_probe=best;
    }
    template<int D>proj::Work part(const proj::Region&u,int i,proj::Split how,int t){
        proj::Matcher<D>matcher(u,best,false,
            [&](const Bits&x,int wt){announce(wt,x);},[&]{tick();});
        action=0;
        if(t<2||join<0){matcher.run(t,how);}
        else{
            action=join;
            // Spend no time optimizing the smallest layers.
            if(t<=4)action=30;
            try{
                saved=proj::cost::choose_plan(u,t,action,D);
            }catch(const logic_error&){
                // If this comparator has no admissible table, allow the full
                // memory-constrained optimizer. Log every such substitution.
                saved=proj::cost::choose_plan(u,t,37,D);action=37;
            }
            if(filter.rows.size()&&saved.manual!=0&&t>4)throw logic_error("unpriced rule");
            filter.inject(matcher);proj::cost::invoke(matcher,t,saved);
        }
        (void)i;
        return matcher.work;
    }
    void evaluate(proj::Frame&frame,proj::Price&price,int W, int kind=0, int z=1){
        if(kind)frame.special+=10*kind;
        frame.print(W);stages++;projected++;
        int b=frame.b,count=int(frame.units.size()),credit=0;
        vector<int> level(count);
        double st=elapsed();
        bool restricted_weight=false;
        while(lower<best){
            tick();
            int j=-1;proj::Quote next;double score=proj::none;
            for(int i=0;i<count;i++){
                auto&u=frame.units[i];auto&x=u.reg;
                if(level[i]>=u.credit)continue;
                auto z=frame.special==5?proj::Quote{1.,{}}:price.layer(x.m,level[i],x.tail,x.even);
                if(z.ns>=proj::none)throw logic_error("infinite contracted price");
                double ratio=z.ns/(1+int(x.even));
                if(ratio<score){score=ratio;j=i;next=z;}
            }
            if(j<0)break;
            auto&x=frame.units[j].reg;
            int t=level[j];
            bool skip=t>=best;
            proj::Work a;
            bool use=false;
            proj::band::Rule limit;
            proj::band::Bounds bounds(x.m,t);
            if(!skip){
                filter.select(frame,level,j,z,W,lower,even,par,original,n,k);
                if(!filter.rows.empty())restricted_weight=true;
                if(frame.special==5){
                    if(ballot!=3&&ballot!=7)bounds=proj::band::prefix(x.m,t,n/z,z,W);
                    use=true;
                }else if(weave&&frame.special<4&&t>=4){
                    limit=proj::band::restrict_layer(frame,j,t,W,level);
                    if(limit.active&&limit.fraction<.84){
                        if(weave==1||weave==3)bounds=limit.bounds(x.m,t);
                        use=true;
                    }else{
                        use=weave>=3;
                        limit={};
                    }
                }
                if(use){
                    proj::band::Cut c(bounds);
                    if(!c.ok&&frame.special==5&&ballot==3){
                        bounds=proj::band::prefix(x.m,t,n/z,z,W);c=proj::band::Cut(bounds);
                    }
                    if(c.ok||(frame.special==5&&ballot>=6)){
                        auto u=proj::band::reorder(x,limit.perm);
                        if(frame.special==5&&ballot>=6)a=x.out.size()<=64?systematic<1>(u,c):systematic<2>(u,c);
                        else a=x.out.size()<=64?restricted<1>(u,c):restricted<2>(u,c);
                        cout<<"BH "<<limit.i<<" "<<limit.j<<" "<<c.pairs<<" "<<limit.fraction;
                        for(int h=0;h<t;h++)cout<<" "<<c.w.a[h]<<" "<<c.w.b[h];
                        cout<<"\n";
                        action=0;next.how={10,frame.special==5?ballot:weave,0};
                    }else use=false;
                }
                if(!use){
                    if(x.out.size()<=64)a=part<1>(x,j,next.how,t);
                    else a=part<2>(x,j,next.how,t);
                }
            }
            usage+=a;tick();
            if(!skip)filter.log();
            int gain=1+int(x.even);
            level[j]+=gain;credit+=gain;
            int d=(credit*z+b-1)/b;
            if(level[j]>x.m)d=n+1;
            if(restricted_weight||frame.special==5||(weave&&frame.special<4))d=min(d,W+1);
            if(even&&(d&1))d++;
            if(kind==2)d=(d>W?W+1+int(even):lower);
            lower=max(lower,min(d,best));
            if(!skip&&action){
                cout<<"D "<<action<<" "<<saved.manual;
                for(int h=1;h<=t;h++)cout<<" "<<saved.cuts.b[h];
                for(int h=1;h<t;h++)cout<<" "<<saved.cuts.rule[h];
                cout<<"\n";
                next.how={9,action,saved.manual};
            }
            cout<<"Y "<<j<<" "<<t<<" "<<next.how.mode<<" "<<next.how.p<<" "<<next.how.chunk<<" "
                <<skip<<" "<<a.builds<<" "<<a.probes<<" "<<a.encounters<<" "<<a.matches<<" "<<a.tests
                <<" "<<a.peak<<" "<<credit<<" "<<lower<<" "<<elapsed()<<"\n";
        }
        kernel_time+=elapsed()-st;
        if(z==1&&lower<best&&lower<=W-int(kind==1))throw logic_error("projection not proved");
    }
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
    void extend(string variant,int B=6){
        if(k>128||n>256)throw runtime_error("extend requires k<=128, n<=256");
        bool timeout=false;
        bool border=variant.rfind("eq",0)==0;
        string mode=variant,variant_arc=variant;
        bool circular=mode.rfind("arc",0)==0;
        bool force=circular&&mode!="arcMix"&&mode!="arcTry"&&mode!="arcHalf"&&mode!="arcBoost";
        bool integer=mode.rfind("int",0)==0;
        bool must=integer&&mode!="intMix"&&mode!="intBoth"&&mode!="intBoost"&&mode!="intNull";
        if(integer&&mode=="intBoth")circular=true;
        if(circular||integer)mode="overFull";
        if(mode=="oldplus"){join=32;calibrated=0;reserve=0;symmetry=0;}
        if(mode=="oldprice"){join=37;calibrated=0;reserve=0;symmetry=0;}
        if(mode=="newprice"){join=37;calibrated=1;reserve=0;symmetry=0;}
        if(mode=="cheap"){join=30;calibrated=1;reserve=0;symmetry=0;}
        if(mode=="adapt"){join=32;calibrated=1;reserve=0;symmetry=0;}
        if(mode=="faces"){join=33;calibrated=1;reserve=0;symmetry=0;}
        if(mode=="linear"){join=31;calibrated=1;reserve=0;symmetry=0;}
        if(mode=="eqadapt"){join=32;calibrated=1;reserve=1;symmetry=0;}
        if(mode=="orbbasic"){join=32;calibrated=1;reserve=0;symmetry=1;}
        if(mode=="orbdual"){join=32;calibrated=1;reserve=0;symmetry=2;}
        if(mode=="orbslack"){join=32;calibrated=1;reserve=0;symmetry=3;}
        if(mode=="orbfull"){join=32;calibrated=1;reserve=1;symmetry=3;}
        if(mode=="orbrequired"){join=32;calibrated=1;reserve=0;symmetry=4;}
        if(mode=="onlyslack"){join=32;calibrated=1;reserve=0;symmetry=5;}
        if(mode=="fastthree"){join=33;calibrated=1;reserve=0;symmetry=3;}
        if(mode=="fasteqthree"){join=33;calibrated=1;reserve=1;symmetry=3;}
        if(mode=="fastdp"){join=37;calibrated=1;reserve=1;symmetry=3;}
        if(mode=="fastone"){join=31;calibrated=1;reserve=1;symmetry=3;}
        bool paired=mode=="pair"||mode=="pairnull"||mode=="pairThree"||mode=="pairEq"||mode=="pairOne"||mode=="pairDP"||mode=="pairEqThree"||mode=="pairEqDP";
        if(paired){
            join=mode=="pairThree"||mode=="pairEqThree"?33:mode=="pairOne"?31:mode=="pairDP"||mode=="pairEqDP"?37:32;
            calibrated=1;reserve=mode.rfind("pairEq",0)==0;symmetry=2;
        }
        if(mode=="overlap"||mode=="overlapraw"||mode=="overlapall"||mode=="bandall"||mode=="concert")
            weave=mode=="overlapraw"?2:mode=="overlapall"?3:mode=="bandall"?4:1;
        if(mode=="cycleonly"||mode=="cycleplain"||mode=="cyclestrict"||mode=="cyclepair"||mode=="concert"||mode=="cycleeven")
            ballot=mode=="cycleonly"?2:mode=="cycleplain"?3:mode=="cyclestrict"?4:mode=="cycleeven"?5:1;
        if(mode=="sysStair")ballot=6;
        if(mode=="sysPlain")ballot=7;
        if(mode=="cycHist"){ballot=2;style=1;}
        if(mode=="cycHybrid"){ballot=2;style=2;}
        if(mode=="prefixMix"){ballot=1;style=2;}
        if(mode=="prefixStrict"){ballot=4;style=2;}
        if(mode=="prefixFree"||mode=="prefixNull"){ballot=1;style=1;}
        if(mode=="prefixBare"){ballot=4;style=1;}
        if(mode=="cycRawHist"){ballot=3;style=1;}
        if(mode=="overHist"){weave=1;style=1;}
        if(mode=="overPrefix"||mode=="overGate"||mode=="overFull"){weave=1;style=1;ballot=1;}
        if(mode=="prefixGate"||mode=="prefixFull"){style=1;ballot=1;}
        if(mode=="cycGate"||mode=="cycFull"){style=1;ballot=2;}
        if(mode=="pairGate"||mode=="pairFull"){paired=true;join=32;calibrated=1;reserve=0;symmetry=2;}
        if(mode=="overGate"||mode=="prefixGate"||mode=="pairGate"||mode=="cycGate")par=1;
        if(mode=="overFull"||mode=="prefixFull"||mode=="pairFull"||mode=="cycFull")par=2;
        if(weave||ballot){
            join=32;calibrated=1;reserve=0;symmetry=2;
            paired=ballot==0||ballot==1;
        }
        if(join>=0){variant="steady";border=reserve;}
        if(border)variant="steady";
        bool uniform=variant=="uniform"||variant=="pb"||variant=="pbstar"||variant=="pathu";
        int how=variant=="pb"?2:variant=="colex"?0:variant=="anchor"?4:3;
        bool extra=variant=="nostair" || variant=="samebases" || variant=="eclassic" || variant=="eoptimal" || variant=="stdcolex" || variant=="refpb" || variant=="singlecut" || variant=="equalcut" || variant=="samemodel";
        bool route=extra||variant=="route"||variant=="quick"||variant=="short"||variant=="steady";
        if(variant=="pathu"||variant=="path"||variant=="pathplain")how=5;
        if(variant=="pbstar")how=7;
        if(variant=="all"||route)how=6;
        if(variant=="pathw")how=8;
        if(variant=="nostair")how=3;
        if(variant=="stdcolex")how=0;
        if(variant=="refpb")how=7;
        if(variant=="singlecut"||variant=="equalcut")how=5;
        if(variant=="equalcut")uniform=true;
        if(calibrated)how=9;
        bool usepar=variant=="expanded"||variant=="auto"||variant=="colex"||variant=="anchor"||route||variant=="path"||variant=="all"||variant=="pathw";
        if(variant=="samemodel"||variant=="equalcut")usepar=false;
        if(!extra&&!usepar&&!uniform&&variant!="plain"&&variant!="pathplain")throw runtime_error("unknown projection method");
        try{
            sample_budget(variant=="short"?1:variant=="quick"?2:(extra||variant=="steady")?3:0);
            Packing mat(generator(),k);
            if(par)original=mat.g;
            int period=symmetry?orbit::detect(mat.g,*this):0;
            int duplicates=0;
            if(route){
                set<ac::Vec> distinct(mat.g.begin(),mat.g.end());
                duplicates=n-int(distinct.size());
            }
            while(lower<best){
                int target=min(best-1,max(lower,estimated+2+2*stages));
                if(even)target-=target&1;
                if(target<lower)throw logic_error("lower parity");
                double start=elapsed();
                Alloc estimator(n,k,target);I estimate=min(estimator.full(false,8).cost,estimator.disjoint(true).cost);
                bool adaptive=variant=="auto"||route;
                bool tiny=k<6||n-k<3||target<=2||n-k>149;
                if(variant=="samebases"||variant=="eclassic"||variant=="eoptimal"){
                    solve(mat,variant=="samebases"?"combined":variant=="eclassic"?"classic":"optimal",target,B);
                    continue;
                }
                if(symmetry<4&&mode!="eqforce"&&duplicates>=max(2,n/20)&&estimate<inf){
                    solve(mat,"optimal",target,B);continue;
                }
                if(tiny||(symmetry<4&&adaptive&&estimate<=600000&&mode!="eqforce")){
                    solve(mat,"classic",target,B);continue;
                }
                proj::Price model(n,k,how);
                int depth=route&&estimate<12000000?3:B;
                proj::Planner producer(mat,model,*this,seed+stages,target,depth,even,[&]{tick();});
                proj::Frame frame;
                orbit::Plan orbitplan;
                // Separate random generator, so failed symmetry probes cannot
                // change which ordinary covers are available as controls.
                if(period){
                    proj::Planner rotated(mat,model,*this,(seed+stages)^0x4ab287cec35ULL,target,depth,even,[&]{tick();});
                    orbitplan=orbit::select(rotated,period,symmetry>=2,symmetry>=3,proj::none,symmetry==5);
                }
                if(paired&&period){
                    // Retain every ordinary plan. Search only for an additional
                    // affine image, using a distinct deterministic random stream.
                    proj::Planner more(mat,model,*this,(seed+stages)^0x3c476c87bc4ULL,target,depth,even,[&]{tick();});
                    auto candidate=orbit::select(more,period,true,true,orbitplan.value,true);
                    cout<<"B "<<target<<" "<<period<<" "<<orbitplan.value<<" "<<candidate.value<<" "<<candidate.S<<" "<<candidate.image.rk<<" "<<candidate.image.patterns<<"\n";
                    if(mode!="pairnull"&&mode!="prefixNull"&&candidate.valid()&&candidate.value<orbitplan.value)orbitplan=std::move(candidate);
                }
                if(!orbitplan.valid()||symmetry<4)frame=producer.obtain(usepar,uniform);
                edge::Contract route2;
                if(border&&(!orbitplan.valid()||frame.cost<2.*orbitplan.value)&&(mode=="eqforce"||mode=="eqtest"||estimate>18000000)){
                    edge::choose(producer,frame,route2,mode,*this,seed+stages);
                }
                bool orbitwins=orbitplan.valid()&&orbitplan.value<frame.cost;
                if(orbitwins)frame=std::move(orbitplan.root);
                proj::band::Stairs path;bool selected=false,force_stairs=false;
                if(period&&ballot){
                    proj::Planner fresh(mat,model,*this,(seed+stages)^0xab32604b67ULL,target,depth,even,[&]{tick();});
                    path=proj::band::staircase(fresh,period,ballot>=6);
                    force_stairs=ballot==2||ballot==3||ballot>=6;
                    if(path.valid()&&(force_stairs||path.value<frame.cost)){
                        frame=std::move(path.root);orbitwins=false;selected=true;
                    }
                    cout<<"BP "<<target<<" "<<path.value<<" "<<selected<<"\n";
                }
                arc::Choice lanes;
                bool ring=false;
                if(circular&&(force||estimate>15000000)){
                    int horizon=variant_arc=="arcShort"?8:variant_arc=="arcWide"?28:15;
                    int rule=variant_arc=="arcPlain"?1:variant_arc=="arcLoose"?2:0;
                    proj::Planner ax(mat,model,*this,(seed+stages)^0xc015669f38a7d654ULL,target,depth,even,[&]{tick();});
                    lanes=arc::build(ax,horizon,rule,variant_arc=="arcFixed");
                    double factor=variant_arc=="arcHalf"?.55:variant_arc=="arcBoost"?1.8:1.;
                    ring=lanes.valid()&&(force||(variant_arc!="arcTry"&&lanes.predicted<factor*frame.cost));
                    cout<<"AP "<<target<<" "<<lanes.predicted<<" "<<frame.cost<<" "<<ring<<" "<<lanes.a<<"\n";
                }
                budget::Choice pieces;
                bool pick=false;
                if(integer&&(must||estimate>15000000)){
                    int horizon=variant_arc=="intWide"?32:variant_arc=="intNarrow"?9:16;
                    int ablate=variant_arc=="intPlain"?1:variant_arc=="intFinal"?2:variant_arc=="intRaw"?3:0;
                    int div=variant_arc=="intLevel"?1:variant_arc=="intFixed"?2:0;
                    proj::Planner ax(mat,model,*this,(seed+stages)^0xc015669f38a7d654ULL,target,depth,even,[&]{tick();});
                    pieces=budget::build(ax,horizon,ablate,variant_arc!="intCheap",div,21);
                    double factor=variant_arc=="intBoost"?1.5:1.;
                    pick=pieces.valid()&&(must||(variant_arc!="intNull"&&pieces.predicted<factor*frame.cost&&(!ring||pieces.predicted<lanes.predicted)));
                    cout<<"AP "<<target<<" "<<pieces.predicted<<" "<<frame.cost<<" "<<pick<<" "<<pieces.s.a<<" "<<pieces.s.rate<<"\n";
                }
                plan_time+=elapsed()-start;tick();
                string fallback="classic";
                if(estimate>20000000)fallback="combined";
                double threshold=estimate*1.1+250000;
#if defined(__AVX512VPOPCNTDQ__)
                threshold=estimate*.40+250000;
#endif
                if(pick&&(must||pieces.predicted<threshold)){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<pieces.predicted<<" proj\n";
                    integral(pieces);
                }else if(ring&&(force||lanes.predicted<threshold)){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<lanes.predicted<<" proj\n";
                    circle(lanes);
                }else if(frame.units.empty()||(adaptive&&!(selected&&force_stairs)&&frame.cost>threshold&&!(mode=="eqforce"&&route2.chosen)&&!(orbitwins&&symmetry>=4))){
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<frame.cost<<" "<<fallback<<"\n";
                    solve(mat,fallback,target,B);
                }else{
                    cout<<"Z "<<variant<<" "<<estimate<<" "<<producer.plans<<" "<<producer.tried<<" "<<frame.cost<<" proj\n";
                    if(selected){
                        path.header();evaluate(frame,model,target,0,period);
                        if(lower<best&&lower<=target)throw logic_error("incomplete prefix proof");
                    }else if(orbitwins){
                        orbitplan.header();evaluate(frame,model,target,0,period);
                        if(orbitplan.S>=0&&lower<best&&lower<=target){
                            auto &im=orbitplan.image;
                            double begun=elapsed();im.run(*this);kernel_time+=elapsed()-begun;tick();
                            lower=min(best,target+1);if(even&&(lower&1))lower++;
                            lower=min(best,lower);
                            cout<<"I "<<im.count<<" "<<im.accepted<<" "<<im.checked<<" "<<lower<<" "<<elapsed()<<"\n";
                        }
                        if(lower<best&&lower<=target)throw logic_error("incomplete orbit proof");
                    }else if(!route2.chosen)evaluate(frame,model,target);
                    else{
                        route2.print(target);
                        evaluate(frame,model,target,1);
                        if(lower<best&&lower<=target){
                            if(!route2.leaf.units.empty()){
                                if(!route2.small)throw logic_error("absent quotient prices");
                                evaluate(route2.leaf,*route2.small,target,2);
                            }else{
                                if(!route2.closed)throw logic_error("open residual");
                                lower=min(best,target+1);if(even&&(lower&1))lower++;
                                lower=min(lower,best);cout<<"K "<<lower<<" "<<elapsed()<<"\n";
                            }
                        }
                    }
                }
            }
        }catch(Done&){lower=best;}
        catch(Timeout&){timeout=lower<best;}
        if(!timeout&&best>n)throw logic_error("missing incumbent");
        cout<<"R "<<(timeout?"timeout":"exact")<<" "<<n<<" "<<k<<" "<<lower<<" "<<(best<=n?best:0)
            <<" "<<even<<" "<<stages<<" "<<bases<<" "<<checks<<" "<<upper_after_probe<<" "<<estimated
            <<" "<<completed+batch<<" "<<charged<<" "<<total_cost<<" "<<probe_time<<" "<<plan_time
            <<" "<<kernel_time<<" "<<elapsed()<<" "<<visits<<"\n";
    }
};
#ifndef EXTEND_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("extend H method seed seconds [origin] [B] [probe]");
        cout<<setprecision(12);
        double start=argc>5&&stod(argv[5])!=0?stod(argv[5]):now();U seed=stoull(argv[3]);
        auto s=make_unique<Extended>(argv[1],seed,start,stod(argv[4]));
        s->seed=seed;if(argc>7)s->precision=stoi(argv[7]);
        int b=argc>6?stoi(argv[6]):6;
        if(b<1||b>16)throw runtime_error("B");
        s->extend(argv[2],b);
    }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
#endif
