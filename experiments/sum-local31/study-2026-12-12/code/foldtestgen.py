from pathlib import Path
from xmake import replace as sub
def main():
    s=Path("fold.cpp").read_text().replace('#include "fold.inc"','#include "foldtest.inc"')
    s=sub(s,'        size_t pos=method.find', '''        if(method.rfind("top-",0)==0){toprule=true;method.replace(0,3,"hit");}
        size_t pos=method.find''')
    s=sub(s,'        int s=0;for(int i=1;i<L;i++)','''        if(toprule&&slots!=8)throw logic_error("only K8 top");
        if(budget_bases>0&&slots==8&&tau==18&&!toprule)floor_checks=checks+1000000;
        int s=0;for(int i=1;i<L;i++)''')
    s=sub(s,'bases<budget_bases)&&!timeup()', 'bases<budget_bases||checks<floor_checks)&&!timeup()')
    s=sub(s,'if(bases<budget_bases)throw','if(bases<budget_bases||checks<floor_checks)throw')
    s=sub(s,'        finish();stats();','''        cout<<"F top "<<toprule<<" "<<fallback<<" "<<floor_checks<<" "<<ranktrace<<char(10);
        if(toprule&&checks!=1LL*k*(k+1)/2+queries)throw logic_error("top checks");
        finish();stats();''')
    s=sub(s,'            if(bases==budget_bases){','''            if(bases==budget_bases){
                cout<<"F fallback "<<fallback<<" "<<ranktrace<<char(10);''')
    t=Path("fold.inc").read_text()
    t=sub(t,'int slots=0,observe','''bool toprule=false;long long fallback=0,floor_checks=0;U ranktrace=456789;
int slots=0,observe''')
    t=sub(t,'    int q[16]{};', '    if(observe==1&&toprule)count=8;\n    int q[16]{};')
    t=sub(t,'        if(observe==5)z=~z;','        if(observe==5)z=~z;\n        if(observe==1)z=m;')
    t=sub(t,'template<int D> inline void joined(int addr,int i,int j){\n    int z=ids[addr];if(!z)return;', '''template<int D> inline void account(int z,int i,int j){
    if(!z)throw logic_error("zero id");''')
    t=sub(t,'template<int D,int G>inline void stream(){','''template<int D>inline void joined(int addr,int i,int j){
    int z=ids[addr];if(z)account<D>(z,i,j);
}
template<int D,int G,bool top=false>inline void stream(){''')
    t=sub(t,'    for(int i=L+1;i<k;i++){','''    int id=0,delta=0,M=bin(L);
    if constexpr(top){
        id=extra()%M;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        hash(ranktrace,id);hash(ranktrace,delta);hash(ranktrace,rowid[0]);
    }
    for(int i=L+1;i<k;i++){''')
    # The walk checksum needs its own accumulator, independent of which records pass.
    t=t.replace("hash(ranktrace,id);hash(ranktrace,delta);hash(ranktrace,rowid[0]);","ranktrace=(ranktrace^U(id)) * 1099511628211ULL;ranktrace=(ranktrace^U(delta)) * 1099511628211ULL;ranktrace=(ranktrace^U(rowid[0]))*1099511628211ULL;")
    t=sub(t,'            if constexpr(G==1){','''            if constexpr(top){
                static_assert(G==8);
                unsigned best=~0u;
                for(int h=0;h<8;h++){
                    unsigned pc=pop(z^table[s+h]);
                    unsigned key=((ids[s+h]?pc:128u)<<3)|unsigned(h);
                    best=min(best,key);
                }
                int left=ids[s+(best&7)];
                fallback+=int(!left);
                if(!left)left=pairs[id];
                id+=delta;if(id>=M)id-=M;
                account<D>(left,i,j);
            }else if constexpr(G==1){''')
    t=sub(t,'            if(slots==1)stream<D,1>();','''            if(toprule)stream<D,8,true>();
            else if(slots==1)stream<D,1>();''')
    Path("foldtest.cpp").write_text(s);Path('foldtest.inc').write_text(t)
    sh=Path("fold.sh").read_text().replace(' fold.cpp',' foldtest.cpp').replace(' fold.inc',' foldtest.inc')
    sh=sh.replace('foldrun.py','foldtestrun.py').replace('foldplan.py','foldholdplan.py')
    Path('foldtest.sh').write_text(sh)
if __name__=="__main__":main()
