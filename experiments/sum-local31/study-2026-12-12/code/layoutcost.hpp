// Plan a complete ordered merge. Estimates affect runtime, never correctness.
#pragma once
#include "sweep.hpp"
#include <tuple>
namespace proj {
namespace cost {
constexpr double huge=1.e60;
struct Comb{
    double a[MAXPOS+1][17]{};
    Comb(){
        for(int i=0;i<=MAXPOS;i++){
            a[i][0]=1;
            for(int j=1;j<=min(16,i);j++)a[i][j]=a[i-1][j-1]+a[i-1][j];
        }
    }
    inline double operator()(int n,int k)const{return a[n][k];}
};
inline const Comb C;
// Express the columns of the punctured generator in a systematic basis.
// Unit columns of the check matrix serve as pivots. Nonzero equal generator
// columns are a single free binary variable with integer multiplicity a.
// A forced-zero position contributes no weight.
struct Population {
    int m,s,natom=0,z=0;
    int multiplicity[MAXPOS]{};
    int leftover=0;
    double layers[17]{};
    explicit Population(const Region&r,int t):m(r.m),s(r.s){
        Vec check[MAXC]{},atom[MAXC]{};
        int copies[MAXPOS]{},len=0,st=0;
        uint32_t used=0;
        for(int j=0;j<m;j++){
            uint32_t x=r.elt[j].key;
            if(x&&!(x&(x-1))&&!(used&x)){used|=x;continue;}
            if(st>=s)throw logic_error("dependent column");
            Vec u=unit(st);copies[st++]=1;
            while(x){check[__builtin_ctz(x)]|=u;x&=x-1;}
        }
        if(st!=s)throw logic_error("missing pivot");
        for(int j=0;j<r.c;j++){
            Vec u=check[j];
            if(!u)z++;
            else if(!(u&(u-1)))copies[bitof(u)]++;
            else{
                int h=0;while(h<len&&atom[h]!=u)h++;
                if(h==len)atom[len++]=u;
                copies[s+h]++;
            }
        }
        natom=s+len;
        int odd=0,covered=z;
        for(int i=0;i<natom;i++){
            int b=copies[i];multiplicity[b]++;odd+=b&1;covered+=b;
        }
        if(covered!=m)throw logic_error("coverage");
        leftover=len-int(r.even&&odd>0);
        if(leftover<0)throw logic_error("parity rank");
        // The global even-weight restriction may already follow from all
        // multiplicities being even. Count it once at most.
        for(int j=0;j<=t;j++)layers[j]=C(multiplicity[1],j);
        for(int b=2;b<=min(m,t);b++)for(int i=0;i<multiplicity[b];i++)
            for(int j=t;j>=b;j--)layers[j]+=layers[j-b];
        for(int j=1;j<=t;j++)layers[j]=r.even&&(j&1)?0.:layers[j]/double(1u<<leftover);
    }
};
struct Tariff { double start,build,probe,pair; };
#include "tariff.inc"
struct Choice {
    int b[18]{};
    int rule[17]{}; // bit 0 mirrors; bit 1 selects histogram
    double price=huge;
    bool valid()const{return price<huge;}
};
inline int scale(double x){return 31-__builtin_clz(unsigned(x));}
// Time for a transition on a finite class h of stored sizes is
//   a_h + b_h L + q_h R + g_h (# compatible pairs).
// The class may distinguish table layout, memory size or orientation.
struct Model{
    int m,t,c,d,tail,kind,mem;
    double rho;
    // kind 0/1 uses record volume / two-pass volume. 2 and 3 allow
    // incremental tables only or both table types at the calibrated price.
    Tariff line(int j,int rule,int e)const{
        if(kind==4&&rule<2)return {huge,0.,0.,0.};
        if(kind<2)return {0.,1.+kind,1.,0.};
        int p=(rule&1)?t-j:j;
        return tariff(c,d,p,t-p,tail,rule>>1,e,rho);
    }
    int classes()const{return kind<2?1:1+scale(mem);}
    int cls(double x)const{return kind<2?0:scale(x);}
    int modes()const{return kind<3?2:4;}
    // Quadratic reference: direct enumeration of all allowed edges.
    // Linear variant: one backwards scan per price class and orientation.
    template<bool Reference=false>Choice solve()const{
        if(t<2||t>16||t>m||m>MAXPOS||mem<1||mem>MAXREC)throw logic_error("planner limits");
        int M=m-t,H=M+1;
        double buf[2][MAXPOS+3],cumulative[2][MAXPOS+3];
        double *dp=buf[0],*nd=buf[1],*n1=cumulative[0],*n2=cumulative[1];
        struct Step{int16_t from,rule;};
        Step back[17][MAXPOS+3];
        fill(dp,dp+H,huge);dp[H]=0.;
        auto sum=[&](int rank,double*data){
            data[0]=0.;
            for(int x=0;x<H;x++)data[x+1]=data[x]+C(rank+x-1,rank-1)*C(m-rank-x,t-rank);
        };
        sum(1,n1);
        for(int j=1;j<t;j++){
            sum(j+1,n2);
            int k=t-j;
            nd[H]=dp[H];back[j][H]={int16_t(H),0};
            fill(nd,nd+H,huge);nd[0]=dp[0];back[j][0]={0,0};
            if(j<=8&&k<=8){
                double L[MAXPOS+3],R[MAXPOS+3];
                for(int x=1;x<=H;x++)L[x]=C(j+x-1,j);
                for(int y=0;y<H;y++)R[y]=C(m-j-y,k);
                auto improve=[&](int y,int from,int rule,double v){
                    if(v<nd[y]){nd[y]=v;back[j][y]={int16_t(from),int16_t(rule)};}
                };
                if constexpr(Reference){
                    for(int x=H;x>=1;x--)if(dp[x]<huge)
                        for(int y=min(x,H-1);y>=0;y--)for(int r=0;r<modes();r++){
                            double a=L[x],b=R[y];if(r&1)swap(a,b);
                            if(a>mem)continue;
                            auto f=line(j,r,cls(a));
                            improve(y,x,r,dp[x]+f.start+f.build*a+f.probe*b+f.pair*(n1[x]-n2[y]));
                        }
                }else{
                    // For a left table only the stored x's class matters.
                    // For a right table each class occupies an interval of y.
                    // The running minimum uses all eligible x >= max(1,y).
                    for(int r=0;r<modes();r++){
                        int from=(r&1)?0:1,until=(r&1)?H:H+1;
                        auto size=[&](int z){return r&1?R[z]:L[z];};
                        int z=from;
                        while(z<until){
                            double initial=size(z);
                            if(initial>mem){if(!(r&1))break;z++;continue;}
                            int e=cls(initial),lo=z++;
                            while(z<until&&size(z)<=mem&&cls(size(z))==e)z++;
                            int hi=z-1;
                            const auto f=line(j,r,e);
                            double wl=(r&1)?f.probe:f.build,wr=(r&1)?f.build:f.probe;
                            int x=(r&1)?H:hi,xmin=(r&1)?1:lo;
                            int ymax=(r&1)?hi:min(hi,H-1),ymin=(r&1)?lo:0;
                            double v=huge;int src=0;
                            for(int y=ymax;y>=ymin;y--){
                                while(x>=max(y,xmin)){
                                    double value=dp[x]+wl*L[x]+f.pair*n1[x];
                                    if(value<v){v=value;src=x;}
                                    x--;
                                }
                                if(src)improve(y,src,r,v+f.start+wr*R[y]-f.pair*n2[y]);
                            }
                        }
                    }
                }
            }
            swap(dp,nd);swap(n1,n2);
        }
        Choice a;a.price=dp[0];
        if(!a.valid())return a;
        a.b[t]=0;
        for(int j=t-1;j>=1;j--){
            Step h=back[j][a.b[j+1]];
            a.rule[j]=h.rule;a.b[j]=h.from;
        }
        if(a.b[1]!=H)throw logic_error("DP reconstruction");
        return a;
    }
};
template<int D>
void apply_plan(Matcher<D>&v,int t,const Choice&a){
    int m=v.u.m;
    if(!a.valid()||a.b[1]!=m-t+1||a.b[t]!=0)throw logic_error("plan endpoints");
    Sweep<D> s(v);
    Point rev[MAXPOS];
    for(int i=0;i<m;i++)rev[i]=v.w[m-1-i];
    for(int j=1;j<t;j++){
        int x=a.b[j],y=a.b[j+1],rule=a.rule[j];
        if(x<y||rule<0||rule>=4)throw logic_error("nonmonotone");
        if(!x||y==m-t+1)continue;
        int p=j,w=j+x-1,l=j+y,flip=rule&1;
        if(flip){p=t-j;w=m-j-y;l=m+1-j-x;}
        if(rule&2)v.prefix(flip?rev:v.w,t,p,w,-flip,l);
        else s.template ordered<true>(flip?rev:v.w,t,p,w,-flip,l);
    }
}
} // namespace cost
} // namespace proj
