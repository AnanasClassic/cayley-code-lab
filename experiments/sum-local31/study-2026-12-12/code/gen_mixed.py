from pathlib import Path
src=Path('pivotal.cpp').read_text()
body=src[src.index('    inline int draw'):src.index('    template<int D> inline int decrease')]
exchange=src[src.index('    template<int D,int W> inline void exchange'):src.index('    template<int D,int W> inline void elementary')].replace('int D,int W','int W')
projection=src[src.index('    inline void check4'):src.index('    void execute(')]
write=src[src.index('int main('):].replace('pivotal','mixed').replace('Pivotal','Mixed')
p=r'''// Single-pivot kernels on a sparse presentation. Pair energy is in units of one shared check.
// centre=100 removes degree components, tilt adds a column-degree penalty in units of .01.
#define SOLVER_LIBRARY
#include "wide.cpp"
struct Mixed: Solver{
    using Solver::Solver;
    static constexpr int M=2048,Dmax=32,S=64,SZ=4096;
    int nn[N][Dmax]{},d[N]{},m=0,cnt[M]{},field[N]{},inc[M][Dmax+1]{},len[M]{};
    int beta=0,center=0,tilt=0,restartEvery=0,focus=0,potential=0,board=0;
    double probs[SZ+1]{};
    mt19937_64 rr{0};
    long long proposed=0,legal=0,passed=0;
    void update_counts(){
        fill(cnt,cnt+m,0);
        for(int j=0;j<r;j++)for(int l=0;l<d[p[j]];l++)cnt[nn[p[j]][l]]++;
        for(int c=0;c<m;c++)if(cnt[c]==0||cnt[c]>len[c])throw logic_error("pivot counts");
    }
    void graph(U seed){
        if(h.empty()||h.size()>M||r>512||r<64||k<8)throw runtime_error("shape");
        m=h.size();rr.seed(seed^148971);
        double avg=0.;
        for(int j=0;j<m;j++){
            len[j]=h[j].wt();if(len[j]<1||len[j]>Dmax)throw runtime_error("row weights");
            avg+=len[j];
        }
        avg/=m;
        double expected=double(r-1)/(n-2);
        // Rounding is part of the specified discrete energy.
        for(int j=0;j<m;j++){
            double w=(potential==2?(avg-1.)/max(1,len[j]-1):1.);
            auto g=[&](int t){
                const double mu=expected*(len[j]-1)*center/100.;
                double value=w*(.5*t*(t-1)-t*mu);
                if(potential==1)value=40.*log1p(exp(-.45*t));
                if(potential==3)value+=(t==1?1.5:0.);
                if(potential==4)value-=.375*pow(max(0.,t-len[j]*.64),2.);
                if(potential==5)value=0.;
                return int(lround(S*value));
            };
            for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
        }
        for(int i=0;i<n;i++){
            int t=0;
            for(int j=0;j<m;j++)if(h[j].at(i)){
                if(t==Dmax)throw runtime_error("column weight");
                nn[i][t++]=j;
            }
            d[i]=t;field[i]=-int(lround(S*(tilt/100.)*t));
        }
        for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
        update_counts();
    }
    inline double unit(){return double(rr()>>11)*0x1.0p-53;}
''' + body + r'''
    inline int decrease(int v){
        int cost=-field[v];
        for(int u=0;u<d[v];u++){const int j=nn[v][u];cost-=inc[j][cnt[j]--];}
        return cost;
    }
    inline int increase(int v){
        int cost=field[v];
        for(int u=0;u<d[v];u++){const int j=nn[v][u];cost+=inc[j][++cnt[j]];}
        return cost;
    }
''' + exchange + r'''
    template<int W> inline void walk(){
        if(bases && bases%restartEvery==0){
            restart();update_counts();
        }else for(int c=0;c<steps;c++){
            const int i=draw(k),j=draw(r);
            proposed++;
            if(!a[i].at(j))continue;
            legal++;
            int q=decrease(p[j]);q+=increase(f[i]);
            if(q<0 && unit()>=(-q<=SZ?probs[-q]:exp(beta*q/(100.*S)))){
                decrease(f[i]);increase(p[j]);continue;
            }
            exchange<W>(i,j);
        }
        bases++;
    }
''' + projection + r'''
    void execute(string opts,U seed){
        replace(opts.begin(),opts.end(),'-',' ');
        istringstream opt(opts);string name;
        opt>>name>>beta>>center>>tilt>>steps>>focus>>tau>>restartEvery>>potential;
        if(!opt||center<0||center>300||tilt<0||tilt>2000||beta<0||beta>300||steps<1||steps>512||restartEvery<1||potential<0||potential>5)throw runtime_error("bad mode");
        opt>>width>>split;
        if(name=="ma")board=0;else if(name=="md")board=3;else throw runtime_error("name");
        graph(seed);choose(board);singles_pairs();
        while(!timeup()&&bases<budget_bases&&best>1){
            if(r<=128)walk<2>();else if(r<=256)walk<4>();else walk<8>();
            if(focus&8)singles_pairs(false);
            if((focus&16) && bases%8==0)singles_pairs();
            if(board)projection<3>();else projection<0>();
            if(check){
                validate_basis();
                int save[M];
                copy(cnt,cnt+m,save);update_counts();
                if(!equal(cnt,cnt+m,save))throw logic_error("count");
            }
        }
        stats();cout<<"B "<<proposed<<" "<<legal<<" "<<passed<<"\n";
    }
};
#ifndef MIXED_LIBRARY
''' + write + '\n#endif\n'
Path('mixed.cpp').write_text(p)
Path('mixedrun.py').write_text(Path('spnewrun.py').read_text().replace("elif m.startswith('p'):","elif m.startswith('m'):a='build/mixed'\n        elif m.startswith('p'):"))

