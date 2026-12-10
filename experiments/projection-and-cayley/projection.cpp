#define main original_main
#include "../overnight-distance/solver.cpp"
#undef main
#include <cassert>
#include <iomanip>
#include <numeric>
using Count=long long;
using Ids=vector<int>;
using Table=vector<vector<Count>>;

// Count distinct index subsets by cardinality and XOR signature.
Table counts(const Ids& signatures,int p,int width){
    Table all(p+1,vector<Count>(1<<width));
    all[0][0]=1;
    int seen=0;
    for(int h:signatures){
        ++seen;
        for(int j=min(p,seen);j>0;--j)
            for(int x=0;x<(1<<width);++x)
                all[j][x]+=all[j-1][x^h];
    }
    return all;
}

// Removing one particular index of signature h divides the subset polynomial
// by (1 + y X^h), with X^a X^b = X^(a xor b). Repeated signatures are valid.
vector<Count> containing(const Table& all,int h,int p,int width){
    vector<Count> hist(width+1);
    for(int x=0;x<(1<<width);++x){
        Count ways=0;
        for(int j=1;j<=p;++j)
            ways+=(j%2?1:-1)*all[p-j][x^(j%2?h:0)];
        if(ways<0)throw runtime_error("negative count");
        hist[__builtin_popcount(x)]+=ways;
    }
    return hist;
}

vector<double> probabilities(int unseen,int budget,int width){
    vector<double> cdf(unseen+1);
    double mass=ldexp(1.,-unseen);
    for(int i=0;i<=unseen;i++){
        cdf[i]=mass+(i?cdf[i-1]:0.);
        mass*=double(unseen-i)/(i+1);
    }
    vector<double> weights(width+1);
    for(int t=0;t<=width;t++){
        int remaining=budget-t;
        weights[t]=remaining<0?0.:cdf[min(unseen,remaining)];
    }
    return weights;
}

struct Selection{Ids ids;int eligible;};
Selection select_indices(string rule,int p,int width,int windows,int upper,int cap){
    width=min(width,r);
    if(k>200||p<2||p>6||width<1||width>12)throw runtime_error("unsupported grid");
    Ids order(k);
    iota(order.begin(),order.end(),0);
    vector<double> scores(k);
    for(int q=0;q<windows;q++){
        auto rows=piv;
        shuffle(rows.begin(),rows.end(),rng);
        Ids sig(k);
        for(int i=0;i<k;i++)for(int j=0;j<width;j++)sig[i]|=int(G[i][rows[j]])<<j;
        auto all=counts(sig,p,width);
        auto weights=probabilities(r-width,upper-1-p,width);
        map<int,double> cache;
        for(int i=0;i<k;i++){
            int h=sig[i];
            if(!cache.count(h)){
                auto hist=containing(all,h,p,width);
                double value=0;
                for(int t=0;t<=width;t++){
                    if(rule=="hard0"||rule=="hard1"){
                        if(t<=int(rule=="hard1")&&p+t<upper&&hist[t])value=1;
                    }else value+=hist[t]*weights[t];
                }
                // The omitted normalization is identical for all indices.
                cache[h]=value>0?log(value):-numeric_limits<double>::infinity();
            }
            scores[i]+=cache[h];
        }
    }
    shuffle(order.begin(),order.end(),rng);
    Ids selected=order;
    stable_sort(selected.begin(),selected.end(),[&](int a,int b){return scores[a]>scores[b];});
    int eligible=count_if(scores.begin(),scores.end(),[](double x){return isfinite(x);});
    if(rule=="random")selected=order;
    selected.resize(min(cap,eligible));
    return {selected,eligible};
}

struct Span{int best_p=999,best_any=999;bool finished=true;B witness;};
Span enumerate(const Ids& ids,int p,bool submit){
    B word;
    int size=0;
    Span result;
    for(int i=1;i<(1<<ids.size());i++){
        if(submit&&i%256==0&&now()>=endTime){result.finished=false;break;}
        int bit=__builtin_ctz(i);
        word^=G[ids[bit]];
        size+=((i^(i>>1))>>bit&1)?1:-1;
        int w=wt(word);
        if(w<result.best_any){
            result.best_any=w;
            if(submit)consider(word);
        }
        if(size==p&&w<result.best_p&&(!submit||now()<endTime)){
            result.best_p=w;
            result.witness=word;
        }
    }
    return result;
}

void tests(){
    rng.seed(94);
    for(int width:{1,3,7,10,12})for(int p=2;p<=6;p++)for(int trial=0;trial<20;trial++){
        Ids sig(12);
        for(int& h:sig)h=rng()%(1<<width);
        auto table=counts(sig,p,width);
        vector<vector<Count>> expected(12,vector<Count>(width+1));
        for(int mask=1;mask<4096;mask++)if(__builtin_popcount(mask)==p){
            int z=0;
            for(int i=0;i<12;i++)if(mask>>i&1)z^=sig[i];
            for(int i=0;i<12;i++)if(mask>>i&1)expected[i][__builtin_popcount(z)]++;
        }
        for(int i=0;i<12;i++)assert(containing(table,sig[i],p,width)==expected[i]);
    }
    for(int budget=-1;budget<=12;budget++){
        auto prob=probabilities(8,budget,4);
        for(int t=0;t<=4;t++){
            int hits=0;
            for(int x=0;x<256;x++)hits+=__builtin_popcount(x)+t<=budget;
            assert(abs(prob[t]-hits/256.)<1e-14);
        }
    }
    cout<<"histograms and binomial weights passed\n";
}

#ifdef LEARNED_SELECTION
#include "ranker.hpp"
#endif
int main(int argc,char** argv){
#ifdef LEARNED_SELECTION
    if(argc==3&&string(argv[1])=="generate"){generate(stoi(argv[2]));return 0;}
#endif
    if(argc==2&&string(argv[1])=="test"){tests();return 0;}
    if(argc!=9)return 2;
    if(getenv("NIGHT_CLOCK"))startTime=Clock::time_point(chrono::duration_cast<Clock::duration>(chrono::duration<double>(stod(getenv("NIGHT_CLOCK")))));
    readH(argv[1]);
    string rule=argv[2];
    int p=stoi(argv[3]),width=stoi(argv[4]),windows=stoi(argv[5]);
    uint64_t seed=stoull(argv[6]);
    endTime=stod(argv[7]);
    int cap=stoi(argv[8]);
    bool audit=endTime==0;
    if(audit)endTime=1e9;
    if(cap<1||cap>16)throw runtime_error("bad cap");
    cout<<setprecision(12);
    int initial=999,exact_p=999,completed=0;
    B witness;
    long total_kept=0,total_eligible=0;
    while(now()<endTime){
        rng.seed(seed+1000003ULL*bases);
        if(!bases)fresh();else exchange();
        for(auto x:G)consider(x);
        if(bases==1){
            Config pairs("full:2");limit=endTime;
            search(pairs);
            initial=best;
            cout<<"I "<<initial<<" "<<now()<<"\n";
        }
        if(rule=="full"||rule=="stern"){
            limit=endTime;
            search(Config(rule=="full"?"full:"+to_string(p):"stern:4:8"));
            continue;
        }
#ifdef LEARNED_SELECTION
        auto selected=learned_selection(rule,p,width,windows,best,cap);
#else
        auto selected=select_indices(rule,p,width,windows,rule=="fixed"?initial:best,cap);
#endif
        auto result=enumerate(selected.ids,p,true);
        if(result.best_p<exact_p){exact_p=result.best_p;witness=result.witness;}
        if(result.finished){
            completed++;
            total_kept+=selected.ids.size();
            total_eligible+=selected.eligible;
        }
        if(audit){
            if(k>21)throw runtime_error("audit too large");
            Ids all(k);iota(all.begin(),all.end(),0);
            auto truth=enumerate(all,p,false);
            cout<<"A "<<truth.best_any<<" "<<truth.best_p<<" "<<result.best_any<<" "<<result.best_p
                <<" "<<selected.eligible<<" "<<selected.ids.size()<<" "<<k<<"\n";
            break;
        }
    }
    if(exact_p<999){
        if(!valid(witness)||wt(witness)!=exact_p)throw runtime_error("bad order witness");
        cout<<"P "<<exact_p;
        for(int j=0;j<n;j++)if(witness[j])cout<<" "<<j+1;
        cout<<"\n";
    }
    cout<<"D "<<bases<<" "<<completed<<" "<<total_eligible<<" "<<total_kept<<" "<<checked<<"\n";
    return best==999?3:0;
}
