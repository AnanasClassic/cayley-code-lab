// Beam search on the binary additive syndrome graph. Distinct positions
// can be used once. Any unsatisfied row must be hit by a remaining position.
#include "wide.hpp"
#include <sstream>
#include <memory>
#include <array>
#include "net.inc"
struct PathBeam:Code{
    using Code::Code;
    using MLP=Policy<12,16>;
    struct State{Bits odd,ban,used;};
    struct Pending{float score;int parent,bit,cut;};
    struct Depth{MLP::Vec v;float target;};
    struct Info{MLP::Vec features{};int choice=-1,pack=0,next=0;};
    Bits col[N]{};
    int deg[N]{},m=0,mode=0,width=0,limitDepth=0,noise=0,maxd=1;
    vector<vector<int>> edge;
    mt19937_64 rnd{0},learn{0};
    MLP model{0};
    MLP::Vec center{},inv{};
    MLP::Vec normalize(MLP::Vec v)const{
        for(int i=0;i<12;i++)v[i]=clamp((v[i]-center[i])*inv[i],-5.f,5.f);
        return v;
    }
    long long expanded=0,gen=0,endings=0,maxReached=0;
    template<class F> void visit(const Bits& b,F fn)const{
        for(int i=0;i<16;i++)for(U s=b.w[i];s;s&=s-1)fn(i*64+__builtin_ctzll(s));
    }
    void setup(U seed) {
        rnd.seed(seed^1847946);learn.seed(seed^319712);
        model=MLP(seed^172405);
        m=h.size();if(m>N||!m)throw runtime_error("shape");
        edge.resize(m);
        for(int j=0;j<m;j++)visit(h[j],[&](int i){edge[j].push_back(i);col[i].flip(j);deg[i]++;maxd=max(maxd,deg[i]);});
    }
    void maybe(Bits x){
        int w=x.wt();if(w==0||w>=best)return;
        verify(x,w);double dt=elapsed();if(dt>=limit)return;
        best=w;endings++;
        cout<<"W "<<dt<<" "<<w;visit(x,[](int i){cout<<" "<<i+1;});cout<<"\n";
    }
    int random_odd(const Bits& s,mt19937_64& rr){
        int k=s.wt();if(!k)return -1;
        int target=rr()%k;
        for(int l=0;l<16;l++){
            U u=s.w[l];int cnt=pop(u);
            if(target<cnt){while(target-->0)u&=u-1;return 64*l+__builtin_ctzll(u);}
            target-=cnt;
        }
        throw logic_error("sample");
    }
    Info signature(const Bits& s,const Bits& ban){
        int hits[N]{};int touched[N];int num=0;
        int rows[N];int count=0;
        visit(s,[&](int c){
            rows[count++]=c;
            for(int j:edge[c])if(!ban.at(j)){if(!hits[j])touched[num++]=j;hits[j]++;}
        });
        int maxhit=0,freq=0,f2=0,f3=0,f4=0,next=N;float S2=0,S3=0;
        for(int j=0;j<num;j++){
            int v=touched[j],a=hits[v];maxhit=max(maxhit,a);
            S2+=a*(a-1)/2;S3+=a*(a-1)*(a-2)/6;
            f2+=a>=2;f3+=a>=3;f4+=a>=4;
            next=min(next,count+deg[v]-2*a);
        }
        int marked[N]{};int p=0,score=1000000,chosen=-1,unique=0;
        for(int j=0;j<count;j++){
            int c=rows[j];bool clash=false;
            int k=0,z=0;
            for(int v:edge[c])if(!ban.at(v)){k++;clash|=marked[v];z+=hits[v]-1;}
            if(!k)return {};
            if(!clash){p++;for(int v:edge[c])if(!ban.at(v))marked[v]=1;}
            int q=k*3-z;unique+=(z==0);
            if(q<score){score=q;chosen=c;}
            freq=max(freq,z);
        }
        float scale=1.f/max(8,limitDepth);
        float siz=1.f/max(8,count);
        Info out;out.choice=chosen;out.pack=p;out.next=next;
        out.features={{count*scale,p*scale,next*scale,float(maxhit)/maxd,float(num)/n,
            S2*scale,S3*scale,float(f2)*scale,float(f3)*scale,float(f4)*scale,unique*siz,float(freq)*scale}};
        return out;
    }
    void train(){
        auto t=elapsed();
        vector<Depth> set;
        for(int sample=0;sample<256&&!timeup();sample++){
            Bits s{},u{},blank{};
            for(int q=1;q<=limitDepth;q++){
                int c=random_odd(s,learn);int v=-1;
                if(c>=0){
                    int j=learn()%edge[c].size();
                    for(int i=0;i<int(edge[c].size());i++){
                        int z=edge[c][(j+i)%edge[c].size()];
                        if(!u.at(z)){v=z;break;}
                    }
                }else if(q==1)v=learn()%n;
                if(v<0)break;
                u.flip(v);s.add(col[v]);
                if(!s.wt()){maybe(u);break;}
                auto desc=signature(s,blank);
                set.push_back({desc.features,q*1.f/limitDepth});
            }
            if(set.size()>=8192)break;
        }
        if(set.size()<128||timeup())return;
        
        double built=elapsed();
        unsigned len=set.size()*9/10;
        for(int i=0;i<12;i++){
            double s1=0,s2=0;for(unsigned j=0;j<len;j++){
                double v=set[j].v[i];s1+=v;s2+=v*v;
            }
            center[i]=s1/len;
            inv[i]=1./sqrt(max(1.e-6,s2/len-(s1/len)*(s1/len)));
        }
        for(auto& q:set)q.v=normalize(q.v);
        if(mode==5){
            mt19937_64 perm(617990);
            for(unsigned i=1;i<len;i++)swap(set[perm()%(i+1)].target,set[i].target);
        }
        for(int it=0;it<320&&!timeup();it++){
            for(int j=0;j<64;j++){
                auto& a=set[learn()%len];float y[16];
                float e=model.forward(a.v,y)-a.target;model.back(a.v,y,e/64.f);
            }
            model.update(.004f);
        }
        double sq=0;
        for(unsigned j=len;j<set.size();j++){
            auto& a=set[j];float e=model.forward(a.v)-a.target;sq+=e*e;
        }
        cout<<"F train "<<set.size()<<" "<<built-t<<" "<<elapsed()-built<<" "<<sqrt(sq/(set.size()-len))*limitDepth<<"\n";
        model.dump("path");
    }
    void run(string opts,U seed){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>mode>>width>>limitDepth>>noise;
        if(!opt||mode<0||mode>5||width<1||width>16384||limitDepth<2||limitDepth>100||noise<0)throw runtime_error("mode");
        setup(seed);singles_pairs();
        if(mode>=4)train();
        vector<State> active,next;vector<Pending> items;
        vector<vector<int>> order(width);
        // Same initial systematic word for all beam policies. A fresh anchor
        // does not change it. Candidate improvements are checked on original H.
        while(!timeup()&&best>1){
            int root=rnd()%n;bases++;
            State u{};u.odd=col[root];u.used.flip(root);u.ban.flip(root);
            active.assign(1,u);
            for(int depth=1;depth<min(best-1,limitDepth)&&!active.empty()&&!timeup();depth++){
                maxReached=max(maxReached,(long long)depth);
                items.clear();
                for(int idx=0;idx<int(active.size())&&!timeup();idx++){
                    auto a=active[idx];
                    ++expanded;
                    int c;
                    if(mode==0||mode==1)c=random_odd(a.odd,rnd);
                    else c=signature(a.odd,a.ban).choice;
                    if(c<0)continue;
                    auto& row=order[idx];row=edge[c];shuffle(row.begin(),row.end(),rnd);
                    int mark=-1;
                    for(int v:row){
                        mark++;if(a.ban.at(v))continue;
                        a.ban.flip(v);++gen;
                        Bits z=a.odd;z.add(col[v]);
                        int w=z.wt();
                        if(!w){Bits x=a.used;x.flip(v);maybe(x);continue;}
                        if(depth+1+(w+maxd-1)/maxd>=best)continue;
                        float penalty=mode?float(w):0.f;
                        if(mode>=2){
                            auto hv=signature(z,a.ban);if(hv.choice<0||depth+1+hv.pack>=best)continue;
                            if(mode==2)penalty=hv.pack+.12f*w;
                            else if(mode==3)penalty=hv.next+.25f*w;
                            else penalty=model.forward(normalize(hv.features))*limitDepth;
                        }
                        float delta=((rnd()>>40)*(1.0f/16777216.0f))*(noise*.01f+1.e-4f);
                        items.push_back({penalty+delta,idx,v,mark});
                    }
                }
                if(int(items.size())>width){
                    nth_element(items.begin(),items.begin()+width,items.end(),[](auto& a,auto& b){return a.score<b.score;});
                    items.resize(width);
                }
                next.clear();
                for(auto& child:items){
                    State x=active[child.parent];
                    auto& options=order[child.parent];
                    for(int j=0;j<=child.cut;j++)if(!x.ban.at(options[j]))x.ban.flip(options[j]);
                    x.used.flip(child.bit);x.odd.add(col[child.bit]);
                    next.push_back(x);
                }
                active.swap(next);
            }

        }
        stats();cout<<"F walk "<<expanded<<" "<<gen<<" "<<endings<<" "<<maxReached<<"\n";
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("pathbeam H method seed seconds [origin]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        cout<<setprecision(12);
        unique_ptr<PathBeam> s(new PathBeam(argv[1],seed,origin,limit));s->run(argv[2],seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
