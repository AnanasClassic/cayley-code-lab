#pragma once
#include "bigger.hpp"
namespace opposite {
// Preserve enough independent parity positions in the projection. A set of
// linearly independent columns of H can be erased with a unique lift, and
// the number of remaining parity checks is r minus the set size.
struct Protect{
    int view=0,mode=0,remaining=64,batches=4,steps=256,cut=16;
    double end=0;
    int style=0,tilt=0;
    void read(string& desc){
        bool more=desc.rfind("f-",0)==0;
        if(!more&&desc.rfind("e-",0)!=0)return;
        size_t pos=desc.find("-t-");if(pos==string::npos)throw logic_error("no base policy");
        string settings=desc.substr(2,pos-2);desc=desc.substr(pos+1);
        replace(settings.begin(),settings.end(),'-',' ');
        istringstream opt(settings);opt>>view>>mode>>remaining>>batches>>steps>>cut;
        if(more){
            opt>>style>>tilt;tilt-=5;
            if(style<0||style>=16||tilt<-4||tilt>4||(style&1&&(view<1||view==3||remaining<32)))throw logic_error("pair projection");
        }
        if(!opt||view<0||view>4||mode<0||mode>3||remaining<1||remaining>256||
            batches<1||batches>80||steps<0||steps>65536||cut<2||cut>66)throw logic_error("bad local projection");
    }
    static vector<Bits> columns(Code& c){
        vector<Bits> g(c.n);
        for(int i=0;i<c.r;i++)g[c.p[i]].flip(i);
        for(int i=0;i<c.k;i++)g[c.f[i]]=c.a[i];
        return g;
    }
    static Bits erase_system(const vector<Bits>&g,vector<int> list,int rank,int goal,mt19937_64& rnd){
        RowSpan independent(rank);Bits set;
        if(!goal)return set;
        shuffle(list.begin(),list.end(),rnd);
        for(int i:list)if(independent.insert(g[i])){
            set.flip(i);
            if(!--goal)return set;
        }
        throw logic_error("insufficient erasure capacity");
    }
    // A few pivots within the subcode entirely contained in T.
    void inside(Projection& pr,Walk& scan,int rounds,U seed){
        const int d=int(pr.kernel.size());
        if(!d)return;
        auto rows=pr.kernel;
        auto piv=pr.freecols;auto rest=pr.pivots;
        mt19937_64 rnd(seed);
        for(int it=0;it<rounds&&!scan.stopped();it++){
            if(it&&rest.size())for(int rep=0;rep<6;rep++){
                int i=int(rnd()%d),j=int(rnd()%rest.size());
                if(!rows[i].at(rest[j]))continue;
                for(int l=0;l<d;l++)if(l!=i&&rows[l].at(rest[j]))rows[l].add(rows[i]);
                swap(piv[i],rest[j]);
            }
            for(int i=0;i<d;i++){
                scan.record(rows[i],rows[i].wt(),0);
                for(int j=0;j<i;j++){
                    Bits x=rows[i];x.add(rows[j]);scan.record(x,x.wt(),0);
                }
            }
        }
    }
    void before(Code& c,const Frozen& pick,U seed,bool check,double limit){
        if(!mode&&!view)return;
        end=min(limit*.70,c.elapsed()+max(.06,limit*.50));
        auto t=closure(c,pick.columns);
        if(t.wt()!=pick.closure)throw logic_error("mismatch of local closure");
        Projection pr(c,t);
        int b=pr.kernel.size(),h=c.r-pr.s;
        Walk scan(pr);scan.debug=check;scan.logging=true;scan.end=end;
        int radius=-1;
        if(mode){
            if(b<=17){
                radius=(mode>=2&&b<=8&&h>=32)?4:0;
                scan.exact(radius);
            }else if(mode==3)inside(pr,scan,256,seed^423515337ULL);
        }
        cout<<"F zone "<<pr.m<<" "<<pr.s<<" "<<b<<" "<<pr.rank<<" "<<h<<" "<<radius<<" "<<(radius>=0&&scan.complete)
            <<" "<<scan.examined<<" "<<scan.best<<" "<<c.best<<" "<<c.elapsed();
        for(int i=0;i<c.n;i++)if(t.at(i))cout<<" "<<i+1;
        cout<<char(10);
        if(!view||!steps)return;
        int want=min(pr.s,max(0,c.r-remaining));
        vector<int> all(c.n);iota(all.begin(),all.end(),0);
        auto g=columns(c);
        mt19937_64 rnd(seed^8191441976463ULL);
        int visits=0;long long work=0,hits=0,full=0;
        int best=N+1;
        for(int batch=0;batch<batches&&c.elapsed()<end;batch++){
            Bits fixed;
            if(view==3)fixed=t;
            else if(view!=4)fixed=erase_system(g,view==1?pr.inner:all,c.r,want,rnd);
            Projection clip(c,fixed);int r0=c.r-clip.s;
            if(view!=3&&(clip.kernel.size()||clip.rank!=c.k||clip.s!=(view==4?0:want)))throw logic_error("nonunique lift");
            if(view==1)for(int col:clip.inner)if(!t.at(col))throw logic_error("erased outside zone");
            Walk w(clip);w.debug=check;w.logging=true;w.end=end;
            U move=seed^842387425ULL^(U(batch+1)*0x9e3779b97f4a7c15ULL);
            w.style=style;w.tilt=tilt;w.zone=t;
            w.run(steps,12,cut,move);
            auto &a=w.bins;
            cout<<"F pairs "<<batch<<" "<<style<<" "<<tilt<<" "<<a.addr<<" "<<a.span<<" "<<a.threshold<<" "<<a.asked<<" "<<a.pushed<<" "<<a.filled<<" "<<a.miss<<" "<<a.passed<<" "<<a.pattern<<" "<<w.swaps<<char(10);
            visits+=w.passes;work+=w.comparisons;hits+=w.candidates;full+=w.full;best=min(best,w.best);
            cout<<"F clip "<<batch<<" "<<clip.m<<" "<<clip.s<<" "<<clip.rank<<" "<<r0<<" "<<w.passes<<" "<<w.best<<" "<<w.min_out;
            cout<<" "<<hex<<fixed.w[0];for(int j=1;64*j<c.n;j++)cout<<"."<<fixed.w[j];cout<<dec;
            cout<<char(10);
        }
        cout<<"F outer "<<visits<<" "<<work<<" "<<hits<<" "<<full<<" "<<best<<" "<<c.best<<" "<<c.elapsed()<<char(10);
    }
};
}

