#define EXTEND_LIBRARY
#include "gated.cpp"
using namespace proj;
int main(){
    std::mt19937_64 g(761772);
    I checked=0,actual=0,seen=0,front=0,pairs=0,empty=0;int skew=0;
    for(int it=0;it<2500;it++){
        int n=(it%4==0?105:21)+g()%15,k=5+g()%8;
        vector<Vec> mat(n);
        for(int i=0;i<k;i++)mat[i]=unit(i);
        Vec sum=0;
        for(int i=k;i<n;i++)mat[i]=g()&((1u<<k)-1);
        for(auto v:mat)sum^=v;
        if(it%5==0)mat[n-1]^=sum;
        shuffle(mat.begin(),mat.end(),g);
        vector<int> pos(n);iota(pos.begin(),pos.end(),0);
        int m=min(n,k+int(g()%9)+1);
        shuffle(pos.begin(),pos.end(),g);
        vector<int>u(pos.begin(),pos.begin()+m);
        proj::Region region(mat,k,u);if(region.tail)continue;
        int t=4+g()%min(m-3,6);
        if(region.even&&(t&1))t--;
        band::Bounds b(m,t);
        if(it%2==0){
            int j=1+g()%(m-1),lo=g()%(t+1);
            b.atleast(j,lo);b.atmost(j,min(t,lo+int(g()%3)));
        }
        gated::Filter gate;
        for(int p=0;p<=it%4;p++){
            gated::Row r;r.bit=int(g()&1);
            for(int j=0;j<n;j++)if(g()&1)r.coordinates.flip(j);
            gate.rows.push_back(r);
        }
        vector<Vec>want,subset;
        for(int i=1;i<(1<<k);i++){
            Bits x;seen++;
            for(int j=0;j<n;j++)if(pop(i&mat[j])&1)x.flip(j);
            int a=0;
            bool fit=true;
            for(int j=0;j<m;j++)if(x.at(u[j])){
                if(a>=t||j<b.a[a]||j>b.b[a])fit=false;
                a++;
            }
            if(a!=t)continue;
            pairs++;
            bool good=true;
            for(auto&r:gate.rows)if(x.odd(r.coordinates)!=r.bit)good=false;
            if(!good)continue;
            Vec y=Vec(x.w[0])+(Vec(x.w[1])<<64);want.push_back(y);
            if(fit)subset.push_back(y);
        }
        sort(want.begin(),want.end());sort(subset.begin(),subset.end());
        for(int how=0;how<=5;how++){
            vector<Vec> got;
            int d=n+1;
            auto pass=[&](const Bits&x,int wt){
                if(x.wt()!=wt||!wt)throw runtime_error("weight");
                got.push_back(Vec(x.w[0])+(Vec(x.w[1])<<64));
            };
            auto test=[&](auto &v){
                gate.inject(v);
                if(how<2)band::Sorted<2>(v).run(band::Cut(b),how);
                else{
                    auto plan=cost::choose_plan(region,t,how==2?30:how==3?32:how==4?35:37,2);
                    if(!plan.manual&&how==5)for(int j=1;j<t;j++)plan.cuts.rule[j]|=2;
                    cost::invoke(v,t,plan);
                }
                if(v.work.tests!=I(got.size()))throw runtime_error("projections");
                front+=v.work.builds+v.work.probes;
            };
            Matcher<2> r(region,d,true,pass,[](){});test(r);
            sort(got.begin(),got.end());
            if(got!=(how<2?subset:want)){cerr<<n<<" "<<k<<" "<<m<<" "<<t<<" "<<how<<" "<<want.size()<<" "<<got.size()<<"\n";return 2;}
            checked++;actual+=got.size();empty+=got.empty();skew+=n>64;
        }
    }
    cout<<"cases "<<checked<<" accepted "<<actual<<" supports "<<pairs<<" words tested "<<seen<<" records "<<front<<" empty "<<empty<<" outside>64 cases "<<skew<<"\n";
}
