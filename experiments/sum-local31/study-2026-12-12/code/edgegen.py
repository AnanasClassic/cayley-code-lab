"""Integrate an optional equality-and-contraction certificate with the frozen solver.
The historical executable and its design files are kept unchanged."""
from pathlib import Path
from xmake import replace
OPTIONS='eqtest eqblend eqforce eqzero eqonly eqshallow'.split()
def generate():
    txt=Path('pdesign.hpp').read_text()
    txt=replace(txt,'void check(int n,int W)const','void check(int n,int W,bool edge=false)const')
    txt=replace(txt,'total<=b*W','total<b*W+int(!edge)')
    txt=replace(txt,'bool fast=false;',"""bool fast=false;
    bool edge=false;
    int spare=0;""")
    txt=txt.replace('int need=b*W+1','int need=b*W+int(!edge)')
    assert txt.count('int need=b*W+int(!edge)')==2
    txt=replace(txt,'int remain=b*n;', 'int remain=b*n-spare;')
    txt=replace(txt,'if(eq<2*e', 'if(edge&&(eq+oq!=need||special==2))return;\n        if(eq<2*e')
    txt=replace(txt,'x.check(n,W);','x.check(n,W,edge);')
    Path('edgeframe.hpp').write_text(txt)
    s=Path('xresolve.cpp').read_text()
    s=replace(s,'#include "pdesign.hpp"','#include "edgeframe.hpp"\n#include "edgeplan.hpp"')
    s=replace(s,'if(n-x.m<=64)','if(x.out.size()<=64)')
    s=replace(s,'int W){\n        frame.print(W);','''int W, int kind=0){
        if(kind)frame.special+=10*kind;
        frame.print(W);''')
    s=replace(s,'lower=max(lower,min(d,best));','''if(kind==2)d=(d>W?W+1+int(even):lower);
            lower=max(lower,min(d,best));''')
    s=replace(s,'if(lower<best&&lower<=W)','if(lower<best&&lower<=W-int(kind==1))')
    s=replace(s,'bool timeout=false;', '''bool timeout=false;
        bool border=variant.rfind("eq",0)==0;
        string mode=variant;
        if(border)variant="steady";''')
    s=replace(s,'if(duplicates>=max(2,n/20)&&estimate<inf)','if(mode!="eqforce"&&duplicates>=max(2,n/20)&&estimate<inf)')
    s=replace(s,'(adaptive&&estimate<=600000)','(adaptive&&estimate<=600000&&mode!="eqforce")')
    s=replace(s,'auto frame=producer.obtain(usepar,uniform);','''auto frame=producer.obtain(usepar,uniform);
                edge::Contract route2;
                if(border&&(mode=="eqforce"||mode=="eqtest"||estimate>18000000)){
                    edge::choose(producer,frame,route2,mode,*this,seed+stages);
                }''')
    s=replace(s,'(adaptive&&frame.cost>threshold)','(adaptive&&frame.cost>threshold&&!(mode=="eqforce"&&route2.chosen))')
    s=replace(s,'evaluate(frame,model,target);','''if(!route2.chosen)evaluate(frame,model,target);
                    else{
                        route2.print(target);
                        evaluate(frame,model,target,1);
                        if(lower<best&&lower<=target){
                            if(!route2.leaf.units.empty()){
                                if(!route2.small)throw logic_error("absent quotient prices");
                                evaluate(route2.leaf,*route2.small,target,2);
                            }else{
                                if(!route2.closed)throw logic_error("open residual");
                                lower=min(best,target+1);if(even&&(lower&1))lower++;
                                lower=min(lower,best);cout<<"K "<<lower<<" "<<elapsed()<<"\\n";
                            }
                        }
                    }''')
    Path('edge.cpp').write_text(s)
if __name__=='__main__':generate()
