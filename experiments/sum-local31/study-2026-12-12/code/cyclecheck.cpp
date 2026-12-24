#include "cyclic-histo.hpp"
using namespace proj;
using band::Bounds;
using band::Cut;
int main(){
    std::mt19937_64 g(761772);
    I checked=0,actual=0,seen=0,front=0,pairs=0,empty=0;int skew=0;
    for(int it=0;it<820;it++){
        int n=6+g()%22,k=2+g()%min(n-1,11);
        vector<Vec> mat(n);
        for(int i=0;i<k;i++)mat[i]=unit(i);
        Vec sum=0;
        for(int i=k;i<n;i++)mat[i]=g()&((1u<<k)-1);
        for(auto v:mat)sum^=v;
        if(it%4==0&&k<n)mat[n-1]^=sum;
        shuffle(mat.begin(),mat.end(),g);
        vector<U> words;
        for(int i=1;i<(1<<k);i++){
            U x=0;
            for(int j=0;j<n;j++)if(pop(i&mat[j])&1)x|=U(1)<<j;
            words.push_back(x);
        }
        vector<int> pos(n);iota(pos.begin(),pos.end(),0);
        for(int rep=0;rep<34;rep++){
            int m=2+g()%min(n-1,15);shuffle(pos.begin(),pos.end(),g);
            vector<int>u(pos.begin(),pos.begin()+m);
            Region region(mat,k,u);
            int t=g()%(m+1);
            if(region.even&&(t&1))t--;
            auto b=Bounds(m,t);
            if(rep%4==0){for(int j=0;j<t;j++)b.a[j]=((j+1)*m-1)/(t+1);}
            else if(rep%4==1){
                int j=1+g()%(m-1),lo=g()%(t+1);
                b.atleast(j,lo);b.atmost(j,min(t,lo+int(g()%3)));
            }else if(rep%4==2){
                for(int j=0;j<t;j++){
                    int l=j+g()%(m-t+1),r=j+g()%(m-t+1);b.a[j]=min(l,r);b.b[j]=max(l,r);
                }
            }
            auto originally=b;
            auto fits=[&](U x){
                int q=0;
                for(int j=0;j<m;j++)if(x&(U(1)<<j)){
                    if(q>=t||j<originally.a[q]||j>originally.b[q])return false;
                    q++;
                }
                return q==t;
            };
            I need=0;
            for(int i=0;i<(1<<m);i++)if(pop(i)==t&&fits(i))need++;
            vector<U> expected;
            for(U x:words){
                U bit=0;
                for(int j=0;j<m;j++)if(x>>u[j]&1u)bit|=U(1)<<j;
                if(fits(bit))expected.push_back(x);
            }
            sort(expected.begin(),expected.end());
            seen+=words.size();pairs+=need;
            for(int how=0;how<=1;how++){
                band::Cut c(b);
                if(c.pairs!=need||!c.ok)throw runtime_error("coefficient");
                vector<U> got;
                int d=n+1;
                auto pass=[&](const Bits&x,int wt){
                    if(pop(x.w[0])!=wt||!wt)throw runtime_error("weight");
                    got.push_back(x.w[0]);
                };
                auto test=[&](auto &v){
                    if(c.L!=v.work.builds||c.R!=v.work.probes||c.peak!=v.work.peak)throw runtime_error("counts");
                    if(v.work.tests!=I(got.size())+int(t==0&&c.w.valid))throw runtime_error("lifts");
                };
                if(how){Matcher<1> r(region,d,true,pass,[](){});band::Sorted<1>(r).run(c,1);test(r);}
                else{Matcher<2> r(region,d,true,pass,[](){});band::Sorted<2>(r).run(c,1);test(r);}
                sort(got.begin(),got.end());
                if(got!=expected){cerr<<n<<" "<<k<<" "<<m<<" "<<t<<" "<<need<<" "<<expected.size()<<" "<<got.size()<<"\n";return 2;}
                checked++;actual+=got.size();empty+=(!need);front+=c.L+c.R;
                skew+=region.tail>0;
            }
        }
    }
    cout<<"cases "<<checked<<" lifted "<<actual<<" pairs (once) "<<pairs<<" words tested "<<seen<<" records "<<front<<" empty "<<empty<<" noninjective "<<skew<<"\n";
}

