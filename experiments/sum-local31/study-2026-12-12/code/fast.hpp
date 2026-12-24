#pragma once
#include "model.hpp"
struct Direct : Code{
    using Code::Code;
    enum Gate{HASH,SIEVE,NET,RAND,CHAIN,LOG};
    alignas(64) U slot[65536],sig[N];
    int head[65536],link[N*N/8+N],ids[N*N/8+N];
    unsigned char accept[25][25]{};
    mt19937_64 null_rng{0};unsigned tickets[N];
    using Net=Policy<5,12>;
    static Net::Vec feature(int u,int v){
        float a=(u-12)*.4f,b=(v-12)*.4f;
        return {a,b,min(a,b),max(a,b),float(abs(a-b))};
    }
    static int idx(U z){return int(z&65535);}
    static int sub1(U z){return pop((z>>16)&0xffffff);}
    static int sub2(U z){return pop(z>>40);}
    static double mass(int t){
        double r=1./(1<<24);for(int i=0;i<t;i++)r*=double(24-i)/(i+1);return r;
    }
    void learn(int width,int threshold,U seed,bool shuffle_labels){
        double mark=elapsed();
        phase="labels";
        const int K=32,blocks=1024;
        vector<Net::Vec> data;vector<int> label;
        auto observe=[&](U x,int w){data.push_back(feature(sub1(x),sub2(x)));label.push_back(w);};
        // Generate the same type of candidates as at test. A separate random walk
        // prevents shifting the random streams of the held-out search.
        auto save_moves=moves,save_windows=windows;
        Bits before[N];copy(a,a+k,before);int cf[N],cp[N];copy(f,f+k,cf);copy(p,p+r,cp);
        moves.seed(seed^31937184);windows.seed(seed^389142615);restart();
        int attempts=0;
        while(int(label.size())<K*blocks&&!timeup()&&attempts++<2000){
            for(int i=0;i<5;i++)change();
            sweep<LOG>(width,threshold,observe,0);
        }
        moves=save_moves;windows=save_windows;
        copy(before,before+k,a);copy(cf,cf+k,f);copy(cp,cp+r,p);
        int ng=int(label.size())/K; if(ng<1||timeup())return;
        double gathered=elapsed();
        Net model(seed^13131);mt19937_64 train(seed^257109);
        if(shuffle_labels)shuffle(label.begin(),label.end(),train);
        for(int it=0;it<240 && !timeup();it++){
            for(int z=0;z<4;z++){
                int pos=K*(train()%ng);
                model.group<K>(data.data()+pos,label.data()+pos,2.0f);
            }
            model.update();
        }
        // Calibrate admission rate against binomial noise; score ties have a
        // deterministic order. No future basis or true matrix answer is used.
        double budget=0,passed=0,overlap=0;
        vector<pair<float,int>> order;
        for(int u=0;u<=24;u++)for(int v=0;v<=24;v++){
            order.push_back({-model.forward(feature(u,v)),u*25+v});
            if(u+v<=threshold)budget+=mass(u)*mass(v);
        }
        sort(order.begin(),order.end());
        for(auto item:order){
            int u=item.second/25,v=item.second%25;
            double m=mass(u)*mass(v);
            if(passed+m/2<=budget){
                accept[u][v]=1;passed+=m;
                if(u+v<=threshold)overlap+=m;
            }
        }
        cout<<"L "<<label.size()<<" "<<gathered-mark<<" "<<elapsed()-gathered<<" "<<budget<<" "<<passed<<" "<<overlap<<"\n";
        model.dump("filter");phase="search";
    }
    template<Gate gate,typename Ob>
    void sweep(int width,int tau,Ob observe,int shift){
        int l=k/2,buckets=1<<width,mask=buckets-1;
        int offset=windows()%max(1,r-63);
        for(int i=0;i<k;i++)sig[i]=a[i].slice(offset);
        if constexpr(gate==RAND)for(int i=l;i<k;i++)tickets[i]=null_rng()&65535;
        if constexpr(gate==CHAIN)fill(head,head+buckets,-1);
        else memset(slot,0,buckets*sizeof(U));
        int pos=0;
        for(int i=1;i<l;i++){
            U x=sig[i];
            for(int j=0;j<i;j++){
                U s=x^sig[j];int key=s&mask;
                if constexpr(gate==CHAIN){
                    link[pos]=head[key];head[key]=pos;ids[pos++]=(i<<8)|j;
                }else slot[key]=(s&~U(65535))|U((i<<8)|j);
            }
        }
        inserts+=bin(l);
        queries+=bin(k-l)*(1+shift);
        for(int rep=0;rep<=shift;rep++){
            int extra=rep?k-rep:-1;
            U z=rep?sig[extra]:0;
            for(int b=l+1;b<k;b++){
                U t=z^sig[b];
                for(int c=l;c<b;c++){
                    U s=t^sig[c];int key=s&mask;
                    if constexpr(gate==CHAIN){
                        for(int ix=head[key];ix!=-1;ix=link[ix]){
                            int id=ids[ix];quad(id>>8,id&255,b,c);
                        }
                    }else{
                        U packed=slot[key];U d=packed^s;
                        if constexpr(gate==SIEVE){if(pop(d>>16)>tau)continue;}
                        if constexpr(gate==NET){if(!accept[sub1(d)][sub2(d)])continue;}
                        if constexpr(gate==RAND){if(int(tickets[b]^tickets[c])>=tau)continue;}
                        int id=idx(packed);
                        if(!id)continue;
                        int i=id>>8,j=id&255;
                        if(!rep){
                            int wt=quad(i,j,b,c);
                            if constexpr(gate==LOG)observe(d,wt);
                        }else if(c!=extra&&b!=extra){
                            int ix[]={i,j,b,c,extra};score<5>(ix);
                        }
                    }
                }
            }
        }
    }
    template<Gate G> void run(int width,int tau,int steps,int shift,long long rounds,int pairsEvery=0){
        auto null=[](U,int){};
        while(!timeup()&&bases<rounds&&best>1){
            next(steps);
            if(pairsEvery && bases%pairsEvery==0)singles_pairs();
            sweep<G>(width,tau,null,shift);
            if(getenv_verify)validate_basis();
        }
    }
    bool getenv_verify=getenv("VALIDATE")!=nullptr;
};
