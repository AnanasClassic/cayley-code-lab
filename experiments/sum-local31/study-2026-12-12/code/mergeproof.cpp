// Compare every optimisation with direct all-edges DP, including RAM limits,
// disallowed ranks, both orientations and equality of decision costs.
#include "joinimpl.hpp"
#include "pairselect.hpp"
using namespace proj;
using namespace proj::cost;
int main(int argc,char**argv){
    mt19937_64 rnd(191703112);
    int tries=argc>1?stoi(argv[1]):1200,valid=0,no=0;
    double gap=0.;
    for(int q=0;q<tries;q++){
        int m=2+rnd()%145,t=2+rnd()%(min(m,16)-1),c=rnd()%23;
        int cap=rnd()%2?MAXREC:int(1+rnd()%101231);
        int d=rnd()%2+1,tail=rnd()%7;
        for(int kind=0;kind<4;kind++){
            Model md{m,t,c,d,tail,kind,cap,1./(1<<c)};
            auto a=md.solve(),b=md.solve<true>();
            if(a.valid()!=b.valid())throw logic_error("feasibility");
            if(!a.valid()){no++;continue;}
            double error=abs(a.price-b.price)/max(1.,b.price);gap=max(gap,error);
            if(error>1.e-7||a.price<1.){
                cout<<"m t c d kind mem price reference rel "<<m<<" "<<t<<" "<<c<<" "<<d<<" "<<kind<<" "<<cap<<" "<<a.price<<" "<<b.price<<" "<<error<<endl;
                return 1;
            }
            if(t<=10&&m<=114&&kind==3){
                double best=price_shape(md,3).price;
                if(best<a.price*(1.-1.e-7))throw logic_error("subset");
            }
            I count=0;for(int j=1;j<t;j++){
                int x=a.b[j],y=a.b[j+1];
                if(y>x)throw logic_error("monotone");
                if(!x||y==m-t+1)continue;
                double u=C(j+x-1,j),v=C(m-j-y,t-j);if(a.rule[j]&1)swap(u,v);
                if(u>cap||j>8||t-j>8)throw logic_error("illegal memory");
                if(kind<2)count+=I(u)*(1+kind)+I(v);
            }
            if(kind<2&&double(count)!=a.price)throw logic_error("volume");
            valid++;
        }
    }
    cout<<"valid "<<valid<<" infeasible "<<no<<" max_relative_disagreement "<<gap<<"\n";
}
