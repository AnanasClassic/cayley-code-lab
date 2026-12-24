from pathlib import Path
from xmake import replace
def gen():
    s=Path('energetic.cpp').read_text()
    s='#include <numeric>\n'+s
    s=replace(s,'    void runenergy(string method,U seed){',r'''    int kind=0;
    long long ordinary=0,missing=0;
    mt19937_64 extra;
    uint16_t pairs[32768]{};
    U challenge=70253851;
    inline void hash(U x){challenge=(challenge^x)*0x100000001b3ULL;}
    template<bool common>inline void full(){
        int start=windows()%k;
        for(int j=0;j<k;j++){rowid[j]=start;if(++start==k)start=0;}
        int off=offset();
        for(int j=0;j<k;j++){
            U x=a[rowid[j]].slice(off);
            sig[j]=x&mask;
        }
        memset(table,0,B*sizeof(U));
        for(int i=1;i<L;i++)for(int j=0;j<i;j++)
            table[sig[i]^sig[j]]=U((i<<8)|j);
        int M=bin(L),id=extra()%M,delta;
        do{delta=1+int(extra()%(M-1));}while(gcd(delta,M)!=1);
        hash(id);hash(delta);hash(rowid[0]);hash(off);
        for(int j=L+1;j<k;j++){
            U x=sig[j];
            for(int i=L;i<j;i++){
                U entry=table[x^sig[i]];
                const U uniform_pair=pairs[id];
                id+=delta;if(id>=M)id-=M;
                ordinary+=bool(entry);
                missing+=!entry;
                U left=common||!entry?uniform_pair:entry;
                if(check){
                    if(!(0<(left>>8)&&(left>>8)<U(L)&&(left&255)<(left>>8)))throw logic_error("bad pair");
                    if constexpr(common)hash((left<<32)|(U(j)<<16)|i);
                }
                check4(left,j,i);
            }
        }
        inserts+=M;queries+=bin(k-L);quick+=bin(k-L);
    }
    void runenergy(string method,U seed){
        size_t pos=method.find('-');
        string ctl=method.substr(0,pos);
        kind=ctl=="hit"?0:ctl=="all"?1:ctl=="common"?2:-1;
        if(kind<0||pos==string::npos)throw logic_error("mode");
        method="e-"+method.substr(pos+1);
        extra.seed(seed^0xeaa63d2c07bb0939ULL);''')
    s=replace(s,'choose(0);singles_pairs();',r'''choose(0);singles_pairs();
        if(L<4||L>256)throw logic_error("left size");
        int s=0;for(int i=1;i<L;i++)for(int j=0;j<i;j++)pairs[s++]=(i<<8)|j;
        if(s!=bin(L))throw logic_error("pair count");''')
    s=replace(s,'projection<0>();','''if(!kind)projection<0>();
            else if(kind==1)full<false>();
            else full<true>();''')
    s=replace(s,'if(bases==budget_bases){',r'''if(bases==budget_bases){
                if(kind&&(ordinary+missing!=queries||queries+1LL*k*(k+1)/2!=checks))throw logic_error("fixed checks");
                cout<<"F same "<<kind<<" "<<ordinary<<" "<<missing<<" "<<challenge<<"\n";''')
    Path('levelwork.cpp').write_text(s)
if __name__=='__main__':gen()
