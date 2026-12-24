#include <iostream>
#include <iomanip>
#include "mixlaw.hpp"
int main(){
    using namespace std;
    int L;double K,T;
    while(cin>>L>>K>>T){
        vector<mixlaw::Type> A;
        for(int i=0;i<L;i++){
            int p,n;double a;cin>>p>>n>>a;
            vector<int> w((1<<p)-1);
            for(auto&v:w)cin>>v;
            if(!cin)throw runtime_error("truncated law");
            A.emplace_back(p,n,a,w);
        }
        mixlaw::Curve law(A,K);auto q=law.solve(T);
        cout<<setprecision(16)<<law.lambda<<" "<<law.E<<" "<<q.s<<" "<<q.price<<" "<<q.mix<<" "<<q.F<<" "<<q.G<<" "<<q.J<<" "<<q.D;
        for(auto x:q.b)cout<<" "<<x;
        for(auto x:q.u)cout<<" "<<x;
        cout<<"\n";
    }
}
