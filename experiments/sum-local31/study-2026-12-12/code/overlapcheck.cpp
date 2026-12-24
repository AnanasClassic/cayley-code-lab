#include "roofframe.hpp"
#include "bandplan.hpp"
using namespace proj;
int main(){
    std::mt19937_64 g(5251174);
    long long all=0,cases=0,relevant=0,passed=0,double_sided=0,exact=0,empty=0;
    for(int it=0;it<2100;it++){
        int n=12+g()%13,k=6+g()%6;
        vector<Vec> mat(n);
        for(int i=0;i<k;i++)mat[i]=unit(i);
        for(int i=k;i<n;i++)mat[i]=g()&((1u<<k)-1);
        shuffle(mat.begin(),mat.end(),g);
        vector<U> words;
        for(int i=1;i<(1<<k);i++){
            U x=0;
            for(int j=0;j<n;j++)if(pop(i&mat[j])&1)x|=U(1)<<j;
            words.push_back(x);
        }
        vector<int> pos(n);iota(pos.begin(),pos.end(),0);
        for(int rep=0;rep<12;rep++){
            int m=8+g()%min(n-9,9);shuffle(pos.begin(),pos.end(),g);
            vector<int>u(pos.begin(),pos.begin()+m);
            int t=min(m-1,int(3+g()%6));int W=t+g()%(n-m+1);
            Frame frame;vector<U>mask;vector<int>lev;
            auto add=[&](const vector<int>&s,int l){
                U x=0;for(int j:s)x|=U(1)<<j;
                frame.units.push_back({Region(mat,k,s),l+1});
                lev.push_back(l);mask.push_back(x);
            };
            add(u,t);
            int cut=2+g()%(m-3);
            for(int i=0;i<2;i++){
                vector<int>s(pos.begin()+m,pos.end());
                for(int q=0;q<m;q++)if((q<cut)==(i==0))s.push_back(pos[q]);
                int r=min(int(s.size()),W-t+1+int(g()%max(1,t/2)));
                add(s,r);
            }
            if(rep%2){
                for(int i=0;i<2;i++){
                    int l=5+g()%(n-5);
                    shuffle(pos.begin(),pos.end(),g);
                    vector<int>s(pos.begin(),pos.begin()+l);
                    add(s,min(l,W-t+1+int(g()%t)));
                }
            }
            auto rule=band::restrict_layer(frame,0,t,W,lev);
            if(!rule.active)continue;
            cases++;double_sided+=rule.j>=0;
            auto b=rule.bounds(m,t);
            auto z=band::reorder(frame.units[0].reg,rule.perm);
            if(z.even&&(t&1))continue;
            band::Cut c(b);int d=n+1;vector<U> got;
            Matcher<1> v(z,d,true,[&](const Bits&x,int wt){
                if(pop(x.w[0])!=wt||!wt)throw logic_error("weight");
                got.push_back(x.w[0]);
            },[](){});
            band::Search<1>(v).run(c);sort(got.begin(),got.end());
            if(abs(double(c.pairs)/choose_sat(m,t)-rule.fraction)>1.e-9)throw logic_error("volume");
            if(!c.pairs)empty++;
            if(adjacent_find(got.begin(),got.end())!=got.end())throw logic_error("duplicates");
            U A=mask.at(rule.i),B=rule.j<0?0:mask.at(rule.j);
            for(U x:words){
                all++;
                bool can=pop(x&mask[0])==t,live=can&&pop(x)<=W;
                for(int j=1;j<int(mask.size());j++)live&=pop(x&mask[j])>=lev[j];
                bool eligible=can&&pop(x&A&mask[0])>=rule.need&&pop(x&B&mask[0])>=rule.back;
                bool present=binary_search(got.begin(),got.end(),x);
                if(present!=eligible||(live&&!present))throw logic_error("missing or extra word");
                relevant+=live;passed+=present;
            }
            exact++;
        }
    }
    cout<<"layer rules "<<cases<<" two restrictions "<<double_sided<<" tested "<<exact<<" empty "<<empty<<" full words "<<all<<" eligible "<<passed<<" relevant "<<relevant<<"\n";
}
