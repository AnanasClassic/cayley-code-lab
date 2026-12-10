#include <iomanip>
#define main original_main
#include "../overnight-distance/solver.cpp"
#undef main
#include <cassert>
#include <filesystem>
#include <functional>
namespace fs=std::filesystem;
using Ids=vector<int>;

// Work on signatures, retaining every original index in a participating bucket.
// Distinct indices may have identical signatures.
B participants(const Ids& signatures,int bits,int order,int tolerance,int upper){
    int size=1<<bits;
    vector<B> bucket(size);
    Ids active;
    for(int i=0;i<int(signatures.size());++i){
        int a=signatures[i];
        if(bucket[a].none()) active.push_back(a);
        bucket[a].set(i);
    }
    B keep;
    for(int z=-1;z<(tolerance?bits:0);++z){
        int delta=z<0?0:1<<z;
        if(order+(z>=0)>=upper)continue;
        for(int a:active){
            if(order==2){
                int b=a^delta;
                if(bucket[b].any() && (a!=b || bucket[a].count()>=2))
                    keep|=bucket[a]|bucket[b];
            }else for(int b:active){
                int c=a^b^delta;
                if(a>b||b>c||bucket[c].none())continue;
                if(bucket[a].count()<1u+(a==b)+(a==c))continue;
                if(b==c&&bucket[b].count()<2)continue;
                keep|=bucket[a]|bucket[b]|bucket[c];
            }
        }
    }
    return keep;
}

B filter_indices(int order,int bits,int projections,int tolerance){
    B keep;
    for(int i=0;i<k;i++)keep.set(i);
    for(int q=0;q<projections;q++){
        auto rows=piv;
        shuffle(rows.begin(),rows.end(),rng);
        Ids sig(k);
        for(int i=0;i<k;i++)
            for(int j=0;j<min(bits,r);j++)
                sig[i]|=int(G[i][rows[j]])<<j;
        keep&=participants(sig,bits,order,tolerance,best);
    }
    return keep;
}

long retained=0,empty_sets=0,complete_spans=0,visited=0;
void span_search(B keep,bool random_control){
    Ids ids(k);
    iota(ids.begin(),ids.end(),0);
    shuffle(ids.begin(),ids.end(),rng);
    if(random_control)ids.resize(keep.count());
    else ids.erase(remove_if(ids.begin(),ids.end(),[&](int i){return !keep[i];}),ids.end());
    int m=ids.size();
    retained+=m;
    empty_sets+=m==0;
    ++visited;
    if(m<=16){
        B word;
        for(int i=1;i<(1<<m);i++){
            if(i%256==0&&now()>=limit)return;
            word^=G[ids[__builtin_ctz(i)]];
            consider(word);
        }
        ++complete_spans;
        return;
    }
    for(int i=0;i<m;i++){
        if(now()>=limit)return;
        for(int j=0;j<i;j++)consider(G[ids[i]]^G[ids[j]]);
    }
    // Every size capable of improving U has positive sampling probability.
    for(int trial=0;trial<1024&&best>3;trial++){
        if(trial%32==0&&now()>=limit)return;
        int count=trial%2?3:3+rng()%(min(m,best-1)-2);
        B word;
        for(int i=0;i<count;i++){
            swap(ids[i],ids[i+rng()%(m-i)]);
            word^=G[ids[i]];
        }
        consider(word);
    }
}

void projections_run(string method,uint64_t seed){
    Config cfg(method);
    while(now()<endTime && best>1){
        rng.seed(seed+1000003ULL*bases);
        if(!bases)fresh();else exchange();
        for(auto x:G)consider(x);
        limit=endTime;
        if(cfg.mode=="idx"||cfg.mode=="rand"){
            auto keep=filter_indices(cfg.p,cfg.l,cfg.q,cfg.keep);
            span_search(keep,cfg.mode=="rand");
        }else if(cfg.mode=="span"){
            B keep;
            for(int i=0;i<k;i++)keep.set(i);
            span_search(keep,false);
        }else search(cfg);
    }
    cout<<"D "<<bases<<" "<<checked<<" "<<visited<<" "<<retained<<" "<<empty_sets<<" "<<complete_spans<<" "<<k<<"\n";
}
struct Frozen {
    int width=0;
    vector<float> weights;
    void load(string file){
        ifstream f(file);
        if(!(f>>width)||(width!=64&&width!=256))throw runtime_error("invalid width");
        weights.resize(width*(F+1)+width*(width+1)+width+1);
        for(float &v:weights)if(!(f>>v)||!isfinite(v))throw runtime_error("invalid weights");
    }
    float predict(const X& x)const{
        if(width==64)return learner.net.eval(x);
        float a[256],b[256];
        auto w=weights.data();
        auto layer=[&](const float* input,int size,float* output){
            for(int i=0;i<width;i++){
                float value=*w++;
                for(int j=0;j<size;j++)value+=input[j]*(*w++);
                output[i]=max(0.f,value);
            }
        };
        layer(x.data(),F,a);
        layer(a,width,b);
        float value=*w++;
        for(int i=0;i<width;i++)value+=b[i]*(*w++);
        return value;
    }
    float score(B y,const X& f)const{
        float t=wt(y&maskP);
        if(!t||!f[2])return t;
        return t-clamp(predict(f)*r,0.f,t-1);
    }
} frozen;

ofstream transitions;
double optimizer_time=0;
void save_model(){
    string path=prefix+"/"+to_string(learner.updates)+".net";
    ofstream out(path+".tmp");
    out<<W<<"\n"<<setprecision(9);
    for(float x:learner.net.w)out<<x<<" ";
    out.close();
    if(!out)throw runtime_error("write model");
    fs::rename(path+".tmp",path);
    cout<<"C "<<learner.updates<<" "<<now()<<" "<<optimizer_time<<" "<<best<<" "<<expanded<<endl;
}

void train_or_evaluate(string mode,uint64_t seed,int steps){
    bool train=mode=="train"||mode=="collect";
    if(train){
        learner.init(rng);
        save_model();
        if(mode=="collect")transitions.open(prefix+"/data.tmp",ios::binary);
    }else if(mode=="net"){
        frozen.load(prefix);
        if(frozen.width==64)copy(frozen.weights.begin(),frozen.weights.end(),learner.net.w.begin());
    }
    // A separate RNG fixes the sequence of bases across policies.
    mt19937_64 basis_rng(seed+777);
    mt19937_64 search_rng(seed+888);
    double eval_budget=endTime;
    endTime=1e10; // record both the timed and the fixed-expansion endpoint
    auto done=[&](){return train?learner.updates>=steps:(now()>=eval_budget&&expanded>=512);};
    while(!done()){
        swap(rng,basis_rng);
        if(!bases)fresh();else exchange();
        swap(rng,basis_rng);
        for(auto x:G)consider(x);
        vector<B> layer(1);
        for(int depth=0;depth<min(k,8)&&!done();depth++){
            vector<pair<float,B>> next;
            unordered_set<B> seen;
            for(B x:layer){
                if(done())break;
                float stop=wt(x&maskP),target=stop;
                vector<X> record;
                bool collect=mode=="collect"&&depth&&learner.seen<65536;
                if(collect){
                    record.resize(k+1);
                    record[0]=features(x);
                    for(int i=1;i<=k;i++)record[i][0]=-1;
                }
                for(int i=0;i<k;i++)if(!x[freecol[i]]){
                    B y=x^G[i];
                    consider(y);
                    float value=wt(y&maskP);
                    if(mode!="hand"){
                        X f=features(y);
                        if(collect)record[i+1]=f;
                        if(train){
                            target=min(target,1+cost(learner.target,y,f));
                            value=cost(learner.net,y,f);
                        }else value=frozen.score(y,f);
                    }
                    if(seen.insert(y).second)next.push_back({value,y});
                }
                ++expanded;
                if(expanded==512)cout<<"E "<<now()<<" "<<best<<endl;
                if(collect)transitions.write(reinterpret_cast<char*>(record.data()),record.size()*sizeof(X));
                if(train&&depth){
                    X f=features(x);
                    double t=now();
                    long old=learner.updates;
                    learner.add(f,(stop-target)/max(1,r),rng);
                    optimizer_time+=now()-t;
                    if(old!=learner.updates){
                        long u=learner.updates;
                        if(u==250||u==2000||u==8000||u==steps)save_model();
                    }
                }
            }
            shuffle(next.begin(),next.end(),search_rng);
            int take=min(32,int(next.size())),elite=min(24,take);
            partial_sort(next.begin(),next.begin()+elite,next.end(),[](auto&a,auto&b){return a.first<b.first;});
            shuffle(next.begin()+elite,next.end(),search_rng);
            layer.clear();
            for(int i=0;i<take;i++)layer.push_back(next[i].second);
        }
    }
    if(mode=="collect"){
        transitions.close();
        if(!transitions)throw runtime_error("write transitions");
        fs::rename(prefix+"/data.tmp",prefix+"/data.bin");
    }
    cout<<"D "<<bases<<" "<<checked<<" "<<expanded<<" "<<learner.updates<<" "<<r<<" "<<k<<endl;
}
void selftest();
#ifndef VALIDATE_EXPORT
int main(int argc,char** argv){
    if(argc==2&&string(argv[1])=="test"){selftest();return 0;}
    if(argc!=7)return 2;
    if(getenv("NIGHT_CLOCK"))startTime=Clock::time_point(chrono::duration_cast<Clock::duration>(chrono::duration<double>(stod(getenv("NIGHT_CLOCK")))));
    readH(argv[1]);
    string mode=argv[2];
    uint64_t seed=stoull(argv[3]);
    rng.seed(seed);
    endTime=stod(argv[4]);
    prefix=argv[5];
    cout.precision(12);
    if(mode=="train"||mode=="collect"||mode=="net"||mode=="hand")
        train_or_evaluate(mode,seed,stoi(argv[6]));
    else projections_run(mode,seed);
    return best==999?4:0;
}
#endif
#include "checks.hpp"
