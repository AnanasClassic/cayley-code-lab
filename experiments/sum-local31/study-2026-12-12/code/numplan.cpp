#include "allocation.hpp"
using namespace ac;
int main(int argc,char**argv){
    int n,k,w,B=argc>1?atoi(argv[1]):7;
    cout<<"n,k,w,bz,disjoint,uniform,full,b1,best,plan\n";
    while(cin>>n>>k>>w){
        Alloc a(n,k,w);
        auto x=a.disjoint(false),y=a.disjoint(true),u=a.full(true),v=a.full(false);
        auto r=a.optimize(1,1,y.cost+1);
        auto s=a.optimize(B,1,min(y.cost,a.full(false,B).cost)+1);
        cout<<n<<","<<k<<","<<w<<","<<x.cost<<","<<y.cost<<","<<u.cost<<","<<v.cost<<","<<r.cost<<","<<s.cost<<",\""<<s.show()<<"\""<<endl;
    }
}
