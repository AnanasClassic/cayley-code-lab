#pragma once
#include "model.hpp"
// Two non-repeating moves on the XOR group. Each move adds two disjoint
// generators. The stop after move 2 pays for the actual residual bits.
struct Branch{
    static constexpr int K=32,B=4,D=12;
    using Net=Policy<D,16>;
    struct Pair{int i,j;};
    struct Action{
        Pair first,second[B];Net::Vec x;float tail;
    };
    struct Group{
        Action a[K];
        int cost[K];
    };
    struct Bucket{int len;Pair a[B];};
    Code &c;U seed;
    Net model,local,permuted;
    int width;
    string mode;
    vector<Bucket> table;
    mt19937_64 nullseed;
    int number=0;
    vector<Group> train;
    long long wins[11]{},top1[11]{},regret[11]{},regret1[11]{},ties[11]{};
    int best_hold[11];
    const char* labels[11]={"random","weight","votes","joint","local","mlp","permuted","soft","oracle","tail","rl"};
    static Net::Vec mask(Net::Vec y){
        for(int i=6;i<D;i++)y[i]=0;
        return y;
    }
    Branch(Code& code,U sd,string method):c(code),seed(sd),model(sd),local(sd),permuted(sd),
        width(clamp(int(floor(log2(max(1,bin(c.k-c.k/2)))))-3,0,min(14,c.r))),
        mode(method),table(1<<width),nullseed(sd^714459),rl(sd^187635),policy_rng(sd^1628){
        fill(best_hold,best_hold+11,999);
    }
#include "bandit.inc"
    void train_model(Net& net,bool drop,bool shuffle_labels){
        mt19937_64 rnd(seed^1211762);
        for(int it=0;it<300&&!c.timeup();it++){
            for(int z=0;z<4;z++){
                const Group& g=train[rnd()%train.size()];
                Net::Vec xx[K];int w[K];
                for(int j=0;j<K;j++){xx[j]=drop?mask(g.a[j].x):g.a[j].x;w[j]=g.cost[j];}
                if(shuffle_labels)shuffle(w,w+K,rnd);
                net.group<K>(xx,w,2.f);
            }
            net.update(.006);
        }
    }
    inline int resolve(const Action& a){
        int w=c.n+1;
        for(auto y:a.second)w=min(w,c.quad(a.first.i,a.first.j,y.i,y.j));
        return w;
    }
    float priority(int rule,const Action& act,int actual){
        const auto& x=act.x;
        switch(rule){
            case 0:return float(nullseed()&0xffffff);
            case 1:return -x[0];
            case 2:return -x[1]-x[2]-x[3];
            case 3:return -x[6];
            case 4:return local.forward(mask(x));
            case 5:return model.forward(x);
            case 6:return permuted.forward(x);
            case 7:return x[11];
            case 9:return act.tail;
            case 10:return rl.forward(x);
            default:return float(-actual);
        }
    }
    void apply(Group& g,int rule,bool eval){
        pair<float,int> y[K];
        for(int j=0;j<K;j++)y[j]={-priority(rule,g.a[j],eval?g.cost[j]:0),j};
        partial_sort(y,y+4,y+K);
        if(!eval){for(int j=0;j<4;j++)resolve(g.a[y[j].second]);return;}
        int opt=*min_element(g.cost,g.cost+K),w=c.n+1;
        int nopt=count(g.cost,g.cost+K,opt);
        for(int j=0;j<4;j++){
            w=min(w,g.cost[y[j].second]);ties[rule]+=g.cost[y[j].second]==opt;
            if(!j){top1[rule]+=w==opt;regret1[rule]+=w-opt;}
        }
        wins[rule]+=w==opt;regret[rule]+=w-opt;best_hold[rule]=min(best_hold[rule],w);
        if(rule==8)c.seen+=nopt;
    }
    void batch(bool learning,int stop,int rule){
        int l=c.k/2,sz=1<<width;
        int ids[N];iota(ids,ids+c.k,0);shuffle(ids,ids+c.k,c.windows);
        U s[N];int off=c.windows()%max(1,c.r-63);
        for(int i=0;i<c.k;i++)s[i]=c.a[i].slice(off);
        for(Bucket& b:table)b.len=0;
        for(int i=l+1;i<c.k;i++)for(int j=l;j<i;j++){
            int u=ids[i],v=ids[j];
            auto& b=table[(s[u]^s[v])&(sz-1)];
            if(b.len<B)b.a[b.len++]={u,v};
        }
        Group g{};int t=0;
        for(int i=1;i<l;i++)for(int j=0;j<i;j++){
            int u=ids[i],v=ids[j];U h=s[u]^s[v];
            auto &b=table[h&(sz-1)];if(b.len!=B)continue;
            Action& a=g.a[t];a.first={u,v};
            Bits residual=c.a[u];residual.add(c.a[v]);
            int low[3]={17,17,17},high[3]={0,0,0},z[B];float smooth=0;
            for(int d=0;d<B;d++){
                Pair q=a.second[d]=b.a[d];
                U h2=(h^s[q.i]^s[q.j])>>16;z[d]=0;
                for(int j2=0;j2<3;j2++){
                    int bit=pop(h2&65535);h2>>=16;
                    low[j2]=min(low[j2],bit);high[j2]=max(high[j2],bit);
                    z[d]+=bit;
                }
            }
            a.tail=cdf[z[0]]+cdf[z[1]]+cdf[z[2]]+cdf[z[3]];
            sort(z,z+B);
            for(int j2=0;j2<B;j2++)smooth+=expf((21-z[j2])*.35f);
            a.x={(2.f*residual.wt()-c.r)/sqrtf(max(c.r,1)),(low[0]-6)*.5f,(low[1]-6)*.5f,(low[2]-6)*.5f,
                 (high[0]+high[1]+high[2]-30)*.25f,(low[0]+low[1]+low[2]-18)*.25f,
                 (z[0]-20)*.3f,(z[1]-23)*.3f,(z[2]-25)*.3f,(z[3]-28)*.3f,(z[1]-z[0]-3)*.4f,logf(smooth)-1.f};
            if(++t==K){
                if(rule==14)reinforce(g);
                else if(learning||rule<0){
                    for(int e=0;e<K;e++)g.cost[e]=resolve(g.a[e]);
                    if(learning)train.push_back(g);
                    else for(int z2=0;z2<11;z2++)apply(g,z2,true);
                }else apply(g,rule,false);
                t=0;number++;if(number>=stop||(number%64==0&&c.timeup()))return;
            }
        }
    }
    void run(){
        if(c.k<18||c.r<64)throw runtime_error("prefix needs k>=18, r>=64");
        int rule=mode=="diag"?-1:mode=="branch"?5:mode=="joint"?3:mode=="vote"?2:mode=="mix"?7:0;
        initialize_tail();
        if(mode=="tail")rule=9;
        if(mode=="rl")rule=10;
        if(rule<0||rule==10)rl_train();
        number=0;
        if(rule==-1||rule==5){
            auto mc=c.moves,wc=c.windows;
            c.moves.seed(seed^61837187);c.windows.seed(seed^3750901);
            c.phase="labels";c.restart();train.reserve(1024);
            double t=c.elapsed();
            while(number<1024&&!c.timeup()){
                for(int i=0;i<6;i++)c.change();
                batch(true,min(1024,number+8),rule);
            }
            if(train.empty())return;
            double m=c.elapsed();
            train_model(model,false,false);
            if(rule<0){train_model(local,true,false);train_model(permuted,false,true);}
            cout<<"F prefix "<<number<<" "<<m-t<<" "<<c.elapsed()-m<<" "<<width<<"\n";
            model.dump("branch");
            if(rule<0){local.dump("local");permuted.dump("perm");}
            // Regenerate the search basis exactly, using the original seed.
            c.moves.seed(seed);c.restart();c.windows=wc;
            if(c.moves!=mc)throw logic_error("initial stream mismatch");
        }
        c.phase=rule<0?"oracle":"search";number=0;
        int stop=rule<0?4096:2000000000;
        while(!c.timeup()&&number<stop){
            c.next(6);batch(false,rule<0?min(stop,number+8):stop,rule);
        }
        cout<<"F search "<<number<<" "<<width<<"\n";
        if(rule<0)for(int r=0;r<11;r++)cout<<"F eval "<<labels[r]<<" "<<number<<" "<<top1[r]<<" "<<wins[r]<<" "<<regret1[r]<<" "<<regret[r]<<" "<<best_hold[r]<<" "<<ties[r]<<" "<<c.seen<<"\n";
    }
};
