// An independent baseline inspired by error-impulse methods for LDPC codes.
// Perturb the all-zero word, run damped min-sum on H, pivot by reliability,
// enumerate all messages within radius two of the hard free-bit estimate.
// Also checks all messages of weight 1 or 2 around zero in this basis.
#define SOLVER_LIBRARY
#include "wide.cpp"
struct Impulse:Solver{
    using Solver::Solver;
    vector<vector<int>> edges;
    vector<int> variable;
    vector<float> msg,next_msg;
    float prior[N],posterior[N];
    int cycles=8,neg=3,passes=1,qual=0;
    void graph(){
        for(auto &row:h){
            vector<int> e;
            for(int j=0;j<n;j++)if(row.at(j)){e.push_back(variable.size());variable.push_back(j);}
            if(e.size()<2)throw runtime_error("impulse requires at least two columns per row");
            edges.push_back(e);
        }
        msg.resize(variable.size());next_msg.resize(variable.size());
    }
    void bp(int* ids){
        iota(ids,ids+n,0);shuffle(ids,ids+n,moves);
        uniform_real_distribution<float> noise(-.42f,.42f);
        for(int i=0;i<n;i++)prior[i]=1.f+noise(moves);
        for(int j=0;j<neg;j++)prior[ids[j]]=j?(-4.f+noise(moves)):-25.f;
        fill(msg.begin(),msg.end(),0.f);
        copy(prior,prior+n,posterior);
        for(int t=0;t<cycles;t++){
            for(const auto& row:edges){
                float a=1000.f,b=1000.f;int minid=-1;unsigned sign=0;
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];sign^=unsigned(q<0);
                    float v=fabs(q);
                    if(v<a){b=a;a=v;minid=e;}else if(v<b)b=v;
                }
                for(int e:row){
                    float q=posterior[variable[e]]-msg[e];
                    float v=(e==minid?b:a);
                    float s=(sign^unsigned(q<0))?-v:v;
                    next_msg[e]=.25f*msg[e]+.75f*.78f*clamp(s,-8.f,8.f);
                }
            }
            msg.swap(next_msg);
            copy(prior,prior+n,posterior);
            for(size_t e=0;e<variable.size();e++)posterior[variable[e]]+=msg[e];
        }
        sort(ids,ids+n,[&](int a,int b){
            float x=posterior[a],y=posterior[b];
            return qual==1?x<y:fabs(x)<fabs(y);
        });
    }
    void basis_from(const int* ids){
        vector<Bits> rows=h;r=k=0;
        for(int x=0;x<n;x++){
            int c=ids[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
        ++bases;
    }
    void local(){
        bool take[N]{};Bits v;int count=0;
        for(int i=0;i<k;i++)if(posterior[f[i]]<0){take[i]=true;v.add(a[i]);++count;}
        auto visit_trial=[&](Bits z,int w,int i,int j){
            if(w<=0)return;
            int value=w+z.wt();checks++;
            if(value<best){
                int y[N],t=0;
                for(int u=0;u<k;u++)if(take[u]^bool(i==u)^bool(j==u))y[t++]=u;
                if(t!=w)throw logic_error("inconsistent free weight");
                output(z,w,y,value);
            }
        };
        if(!count)return;
        visit_trial(v,count,-1,-1);
        for(int i=0;i<k;i++){
            Bits t=v;t.add(a[i]);int u=count+(take[i]?-1:1);
            visit_trial(t,u,i,-1);
            for(int j=0;j<i;j++){
                Bits y=t;y.add(a[j]);visit_trial(y,u+(take[j]?-1:1),i,j);
            }
        }
    }
    void execute(string opts){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>neg>>cycles>>qual>>passes;
        if(!opt||neg<0||neg>n||cycles<0||qual<0||qual>1||passes<0||r<64)throw runtime_error("impulse i-count-iters-order-sweeps");
        graph();width=0;tau=13;split=50;choose(3);
        singles_pairs();
        int ids[N];
        while(!timeup()&&bases<budget_bases&&best>1){
            bp(ids);basis_from(ids);
            if(check)validate_basis();
            local();singles_pairs();
            if(passes){
                for(int i=1;i<k;i++){
                    int j=windows()%(i+1);swap(a[i],a[j]);swap(f[i],f[j]);
                }
                if(check)validate_basis();
            }
            for(int s=0;s<passes && !timeup();s++)sweep<3>();
        }
        stats();
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("impulse H mode seed seconds [origin]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        cout<<setprecision(12);
        unique_ptr<Impulse> s(new Impulse(argv[1],seed,origin,limit));
        if(argc>=7)s->budget_bases=stoll(argv[6]);
        if(getenv("ROUNDS"))s->budget_bases=stoll(getenv("ROUNDS"));
        s->execute(argv[2]);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
