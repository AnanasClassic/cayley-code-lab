// Binary minimum-weight search using fixed-proposal swaps of pivot sets.
// All potential functions depend only on H and the current set of pivots.
// The order/indices of any known word play no role in this program.
#define SOLVER_LIBRARY
#include "wide.cpp"
struct Tilt:Solver{
    using Solver::Solver;
    static constexpr int Dmax=6,Mmax=2048,Lmax=16,mid=8192;
    int m=0,D=0,power=0,rule=0,reinit=2048;
    int cnt[Mmax]{},len[Mmax]{};
    unsigned short neighbors[N][Dmax]{};
    int change[Mmax][Lmax+1]{};
    uint64_t prob[mid+1]{};
    mt19937_64 selectors{0};
    long long proposals=0,legal=0,passed=0;
    void reset_counts(){
        fill(cnt,cnt+m,0);
        for(int j=0;j<r;j++)for(int l=0;l<D;l++)cnt[neighbors[p[j]][l]]++;
        for(int c=0;c<m;c++)if(!cnt[c]||cnt[c]>len[c])throw logic_error("inconsistent incidence");
    }
    void prepare(int strength,int objective,U seed){
        if(h.empty() || h.size()>Mmax || r>512)throw runtime_error("expect sparse binary H, rank<=512");
        m=h.size();power=strength;rule=objective;
        if(power<0||power>300||rule<0||rule>7)throw runtime_error("invalid potential");
        for(int j=0;j<m;j++){
            len[j]=h[j].wt();
            if(len[j]<2||len[j]>Lmax)throw runtime_error("expected row weights 2..16");
        }
        for(int v=0;v<n;v++){
            int t=0;
            for(int j=0;j<m;j++)if(h[j].at(v)){
                if(t==Dmax)throw runtime_error("column weight exceeds 6");
                neighbors[v][t++]=j;
            }
            if(!v)D=t;
            if(t!=D||D<2)throw runtime_error("regular column weight required");
        }
        // Per-row potential in units of 1/32. Differences are exact integers.
        auto phi=[&](int i,int L)->int{
            switch(rule){
                case 0:return 32*i*(i-1)/2;
                case 1:return i==1?160:0;
                case 2:return lround(1600*log1p(exp(-0.49*i-0.045*(L-i))));
                case 3:return -32*i*(i-1)/2;
                case 4:return i==1?128:(i==2?44:0);
                case 5:return i==L?160:0;
                case 6:return lround(256.*i*(i-1)/2/L);
                default:return lround(32.*i*(i-1)/2-32.*(r/double(n))*L*i);
            }
        };
        for(int c=0;c<m;c++)for(int a=1;a<=len[c];a++)change[c][a]=phi(a,len[c])-phi(a-1,len[c]);
        for(int j=0;j<=mid;j++)prob[j]=U(4294967296.*exp(-power*double(j)/3200.));
        selectors.seed(seed^148971);reset_counts();
    }
    template<int D0> inline bool prefer(int incoming,int outgoing){
        const auto &a=neighbors[outgoing],&b=neighbors[incoming];
        int delta=0;
        // Temporarily delete outgoing. Entries shared by both columns cancel.
        for(int l=0;l<D0;l++){int c=a[l];delta-=change[c][cnt[c]--];}
        for(int l=0;l<D0;l++){int c=b[l];delta+=change[c][++cnt[c]];}
        if(delta<0){
            if(delta < -mid)throw logic_error("price overflow");
            if((selectors()>>32)>=prob[-delta]){
                for(int l=0;l<D0;l++){cnt[a[l]]++;cnt[b[l]]--;}
                return false;
            }
        }
        return true;
    }
    template<int limbs,int degree> inline void step(){
        if(bases && bases%reinit==0){restart();reset_counts();}
        else for(int flip=0;flip<steps;flip++){
            const int i=moves()%k,j=moves()%r;
            proposals++;
            if(!a[i].at(j))continue;
            legal++;
            if(power && !prefer<degree>(f[i],p[j]))continue;
            passed++;
            Bits t=a[i];t.flip(j);
            const U bit=U(1)<<(j&63);
            for(int l=0;l<k;l++){
                U q=U(0)-U((a[l].w[j>>6]&bit)!=0);
                for(int z=0;z<limbs;z++)a[l].w[z]^=t.w[z]&q;
            }
            a[i]=t;a[i].flip(j);swap(f[i],p[j]);swaps++;
        }
        bases++;
    }
    void audit(){
        validate_basis();
        if(power){
            int saved[Mmax];copy(cnt,cnt+m,saved);
            reset_counts();if(!equal(cnt,cnt+m,saved))throw logic_error("lost counts");
        }
    }
    template<int degree,int lg> void go(){
        choose(lg);
        if(width<lg||r<64)throw runtime_error("need 64 projection bits and enough slots");
        singles_pairs();
        while(!timeup() && bases<budget_bases && best>1){
            if(r<=128)step<2,degree>();
            else if(r<=256)step<4,degree>();
            else step<8,degree>();
            if(period&&bases%period==0)singles_pairs();
            sweep<lg>();
            if(check)audit();
        }
        stats();cout<<"B "<<proposals<<" "<<legal<<" "<<passed<<"\n";
    }
    template<int lg> void run_it(){
        if(D==2)go<2,lg>();else if(D==3)go<3,lg>();else if(D==4)go<4,lg>();else if(D==5)go<5,lg>();else go<6,lg>();
    }
    void execute(string opts,U seed){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);
        string name;int b=0,o=0;
        opt>>name>>b>>o>>steps>>width>>tau>>split>>reinit;
        if(!opt||steps<1||reinit<=0)throw runtime_error("need method-strength-objective-proposals-width-tau-split-refresh");
        prepare(b,o,seed);opt>>period;
        if(name=="td")run_it<3>();
        else if(name=="ta")run_it<0>();
        else throw runtime_error("unknown method");
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5)throw runtime_error("tilted H method seed seconds [origin] [rounds]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double limit=stod(argv[4]);
        if(!isfinite(limit)||limit<=0.)throw runtime_error("time must be positive");
        cout<<setprecision(12);
        unique_ptr<Tilt> s(new Tilt(argv[1],seed,origin,limit));
        if(argc>=7)s->budget_bases=stoll(argv[6]);
        if(getenv("ROUNDS"))s->budget_bases=stoll(getenv("ROUNDS"));
        if(getenv("TIES"))s->tie_limit=atoi(getenv("TIES"));
        s->execute(argv[2],seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
