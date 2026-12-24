#include <iostream>
#include <sstream>
#include <fstream>
#include <vector>
#include <chrono>
#include <cstring>
#include <string>
#include <iomanip>
#include "diffusion.hpp"
using namespace std;
using C=chrono::steady_clock;
struct Case{int t,w,p;vector<int>odd,banned;};
int main(int argc,char**argv){
    Diffusion a{};
    ifstream f(argv[1]);string row;
    vector<vector<int>>mat;
    while(f>>row){
        a.n=row.size();
        vector<int>ids;
        for(int i=0;i<a.n;i++)if(row[i]=='1')ids.push_back(i);
        mat.push_back(ids);
    }
    a.m=mat.size();
    ifstream samples(argv[2]);int lim=stoi(argv[3]);
    vector<Case>cases;
    int occur[100]{};
    while(getline(samples,row)){
        if(row[0]!='S')continue;
        int cap,t,o,slack,v;
        istringstream s(row.substr(1));
        s>>cap>>t>>o>>slack;
        if(t<6||t>17||occur[t]++>=lim)continue;
        Case q{};q.t=t;q.w=cap-t;q.p=q.w-slack;
        vector<int>u(a.n,0);
        for(int i=0;i<t;i++){s>>v;u[v]=1;}
        char bar;s>>bar;if(bar!='|')throw invalid_argument("fmt");
        while(s>>v)q.banned.push_back(v);
        for(int c=0;c<a.m;c++){
            int flag=0;for(int j:mat[c])flag^=u[j];
            if(flag)q.odd.push_back(c);
        }
        if(o!=int(q.odd.size()))throw logic_error("check");
        cases.push_back(move(q));
    }
    cout<<fixed<<setprecision(3);
    int loops=stoi(argv[4]);
    for(int k=0;k<4;k++)for(int frac:{0,32,64,96,128,160,192,224,256})for(int damp:{192,256,328})for(int strategy:{0,1,2}){
        if(strategy==1&&frac!=128)continue;
        vector<double>gain(loops,0),prune(loops,0);
        auto start=C::now();
        for(auto&q:cases){
            bool blocked[Diffusion::N]{};
            for(int j:q.banned)blocked[j]=true;
            for(int c=0;c<a.m;c++){
                a.rhs[c]=0;int r=0;
                for(int v:mat[c])a.h[c].v[r++]=blocked[v]?Diffusion::N:v;
                for(;r<8;r++)a.h[c].v[r]=Diffusion::N;
            }
            for(int c:q.odd)a.rhs[c]=1;
            int trace[80]{};
            a.solve(500,loops,frac,damp,strategy,k,trace);
            for(int j=0;j<loops;j++){
                gain[j]+=(trace[j]/double(a.scale)-q.p);
                prune[j]+=(trace[j]>q.w*a.scale);
            }
        }
        double dt=chrono::duration<double>(C::now()-start).count();
        cout<<k<<" "<<frac<<" "<<damp<<" "<<strategy<<" "<<1e6*dt/cases.size()/loops;
        for(int j=0;j<loops;j++)cout<<" "<<gain[j]/cases.size()<<" "<<prune[j]/cases.size();
        cout<<endl;
    }
}
