// Public CPU algorithms in Qubitserf 04b9349 (classical and Z-sector entry points).
#include "distfind/bz.hpp"
#include "distfind/mitm.hpp"
#include "distfind/cc.hpp"
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <exception>
using namespace distfind;
int main(int argc,char **argv){
    try{
        if(argc!=3)return 2;
        std::string mode(argv[1]);std::ifstream s(argv[2]);
        std::vector<std::string> rows;std::string r;
        while(s>>r){
            if((!rows.empty()&&r.size()!=rows[0].size())||r.find_first_not_of("01")!=std::string::npos)return 3;
            rows.push_back(r);
        }
        if(rows.empty()||rows[0].empty())return 4;
        GF2Mat H(rows.size(),rows[0].size());
        for(int i=0;i<H.rows;++i)
            for(int j=0;j<H.cols;++j)H.set(i,j,rows[i][j]=='1');
        BZOptions opt;opt.threads=1;opt.backend="cpu";opt.verbose=true;
        BZResult res;
        if(mode=="cc")res=cc_css_distance(H,GF2Mat(0,H.cols),'Z',opt);
        else if(mode=="bz")res=bz_distance(classical_problem(H),opt);
        else if(mode=="mitm")res=mitm_distance(classical_problem(H),opt);
        else return 5;
        std::cout<<"OUTPUT "<<res.distance<<' '<<res.lower_bound<<' '<<res.proven<<' '<<res.levels<<' '<<res.seconds<<'\n';
        return 0;
    } catch(const std::bad_alloc &e) {
        std::cerr<<"Memory capacity reached\n";return 76;
    } catch(const std::exception &e) {
        std::cerr<<"Exception "<<e.what()<<'\n';return 77;
    }
}
