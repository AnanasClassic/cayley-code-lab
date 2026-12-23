// Use only H to bias a random walk on bases. Uniform exchanges are the b=0 control.
// The diagnostic build reads reference words exclusively to measure free weights.
#define SOLVER_LIBRARY
#include "wide.cpp"
struct Biased: Solver{
    using Solver::Solver;
    struct Edge{unsigned short y[4];};
    Edge nb[1024]{};
    int cnt[512]{},dim=0,degree=0;
    uint32_t prices[9][9]{};
    U cut[32769]{};
    int beta=0,objective=0;
    mt19937_64 rr{0};
    long long attempts=0,accepted=0;
    int refresh=2048;
    void prepare(int b,int opt,U seed){
        if(h.empty()||h.size()>512||r>512)throw runtime_error("large or empty H");
        dim=h.size();degree=h[0].wt();
        if(degree<2||degree>8)throw runtime_error("row degree");
        for(int v=0;v<n;v++){
            int t=0;
            for(int c=0;c<dim;c++){
                if(h[c].wt()!=degree)throw runtime_error("irregular");
                if(h[c].at(v)){
                    if(t==4)throw runtime_error("column weight");
                    nb[v].y[t++]=c;
                }
            }
            if(t!=4)throw runtime_error("needs column weight four");
        }
        beta=b;objective=opt;
        rr.seed(seed^148971);
        auto cost=[&](int i)->int{
            switch(objective){
                case 0:return 32*i*(i-1)/2;
                case 1:return i==1?160:0;
                case 2:return lround(1600*log1p(exp(-0.49*i-0.045*(degree-i))));
                case 3:return -32*i*(i-1)/2;
                case 4:return i==1?128:(i==2?44:0);
                case 5:return i==degree?160:0;
                default:throw runtime_error("bad objective");
            }
        };
        for(int a=1;a<=degree;a++)for(int j=0;j<degree;j++){
            prices[a][j]=uint32_t(cost(a-1)-cost(a)+cost(j+1)-cost(j)+2048);
        }
        for(int v=0;v<=32768;v++)cut[v]=U(4294967296.*exp(-beta*double(v)/3200.));
        reset();
    }
    void reset(){
        fill(cnt,cnt+dim,0);
        for(int j=0;j<r;j++)for(int c:nb[p[j]].y)cnt[c]++;
        for(int c=0;c<dim;c++)if(!cnt[c])throw logic_error("pivot count");
    }
    inline bool promote(int i,int j){
        auto a=nb[p[j]],b=nb[f[i]];
        int change=-8192;
        for(int t=0;t<4;t++){
            int u=a.y[t],v=b.y[t];
            change+=u==v?2048:prices[cnt[u]][cnt[v]];
        }
        if(change<0 && (rr()>>32)>=cut[-change])return false;
        for(int t=0;t<4;t++){cnt[a.y[t]]--;cnt[b.y[t]]++;}
        return true;
    }
    inline void step(){
        if(bases && bases%refresh==0){restart();reset();}
        else for(int flip=0;flip<steps;flip++){
            for(int it=0;it<32;it++){
                int i=moves()%k,j=moves()%r;if(!a[i].at(j))continue;
                attempts++;
                if(beta && !promote(i,j))continue;
                accepted++;
                Bits t=a[i];t.flip(j);
                const U bit=U(1)<<(j&63);
                for(int l=0;l<k;l++){
                    U q=U(0)-U((a[l].w[j>>6]&bit)!=0);
                    for(int z=0;z<8;z++)a[l].w[z]^=t.w[z]&q;
                }
                a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;break;
            }
        }
        bases++;
    }
    void parse_options(string mode,U seed){
        replace(mode.begin(),mode.end(),'-',' ');
        istringstream opt(mode);string s;
        int b=0,o=0;
        opt>>s>>b>>o>>steps>>width>>tau>>split>>refresh;
        if(!opt || b<0||b>200||refresh<=0)throw runtime_error("need method-beta-objective-steps-width-tau-split-refresh");
        // Each column has one nonzero entry in each of four row groups.
        // promote assumes two columns share checks only at equal indices.
        prepare(b,o,seed);
        for(int i=0;i<n;i++)for(int l=0;l<4;l++)if(dim%4||nb[i].y[l]/(dim/4)!=l)throw runtime_error("need four layers");
        choose(s=="ba"?0:s=="bc"?2:3);
    }
    template<int lg> void run_it(){
        singles_pairs();
        while(!timeup() && bases<budget_bases && best>1){
            step();sweep<lg>();
            if(check)check_all();
        }
        stats();cout<<"B "<<attempts<<" "<<accepted<<"\n";
    }
    void check_all(){
        validate_basis();
        if(beta){
            int saved[512];copy(cnt,cnt+dim,saved);
            reset();if(!equal(cnt,cnt+dim,saved))throw logic_error("lost counts");
        }
    }
#ifdef DIAGNOSTIC
    void diagnostic(string path,int bound,int stride){
        ifstream in(path);
        string line;vector<Bits> words;
        while(getline(in,line)){
            istringstream item(line);int v;Bits b;
            while(item>>v){if(v<1||v>n)throw runtime_error("label");b.flip(v-1);}
            verify(b,b.wt());words.push_back(b);
        }
        if(words.empty())throw runtime_error("missing diagnostic labels");
        vector<array<long long,65>> hist(words.size());
        long long degrees[9]{},samples=0;
        for(int z=0;z<bound;z++){
            step();if(z%stride)continue;
            if(!beta)reset();
            if(z%512==0)check_all();
            for(int j=0;j<dim;j++)degrees[cnt[j]]++;
            Bits b;
            for(int i=0;i<k;i++)b.flip(f[i]);
            for(size_t j=0;j<words.size();j++){
                int w=0;
                for(int i=0;i<(n+63)/64;i++)w+=pop(words[j].w[i]&b.w[i]);
                hist[j][min(64,w)]++;
            }
            samples++;
        }
        cout<<"A "<<bases<<" "<<samples<<" "<<attempts<<" "<<accepted<<" "<<elapsed()<<endl;
        cout<<"C";for(int i=0;i<=degree;i++)cout<<" "<<degrees[i];cout<<"\n";
        for(size_t j=0;j<words.size();j++){
            cout<<"H "<<j;for(int i=0;i<=64;i++)cout<<" "<<hist[j][i];cout<<"\n";
        }
    }
#endif
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("bias H method seed seconds [origin]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);string mode=argv[2];
        cout<<setprecision(12);
        unique_ptr<Biased> s(new Biased(argv[1],seed,origin,limit));
        s->parse_options(mode,seed);
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        if(getenv("ROUNDS"))s->budget_bases=stoll(getenv("ROUNDS"));
#ifdef DIAGNOSTIC
        if(argc!=9)throw runtime_error("expected labels, samples, stride");
        s->diagnostic(argv[6],stoi(argv[7]),stoi(argv[8]));
#else
        if(mode.substr(0,2)=="ba")s->run_it<0>();
        else if(mode.substr(0,2)=="bc")s->run_it<2>();
        else if(mode.substr(0,2)=="bd")s->run_it<3>();
        else throw runtime_error("unknown method");
#endif
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
