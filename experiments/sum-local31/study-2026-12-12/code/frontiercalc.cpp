#include "budgetlaw.hpp"
#include <iostream>
#include <iomanip>
int main(){
    using namespace budgetlaw;
    std::cout<<std::setprecision(17);
    int types;double k,tau;
    while(std::cin>>types>>k>>tau){
        vector<Type> C;
        for(int i=0;i<types;i++){
            int p,c;double a;
            if(!(std::cin>>p>>c>>a))return 2;
            C.emplace_back(p,c,a);
        }
        Curve x(C,k);
        Solution v=x.solve(tau);
        std::cout<<x.lambda<<" "<<x.cutoff<<" "<<x.E<<" "<<v.D<<" "<<v.F<<" "<<v.G<<" "<<v.mu<<" "<<v.mix<<" "<<v.s;
        for(double b:v.b)std::cout<<" "<<b;
        for(double a:v.u)std::cout<<" "<<a;
        std::cout<<'\n';
    }
}
