from pathlib import Path
from xmake import replace as sub
def extension(s):
    # The filtration moves before the search so that a fixed copy can be
    # reduced into exact quotient labels at the start of each scan.
    a,b=s.split('// Row echelon updates in which')
    s=sub(a,'struct Uniform {','// Row echelon updates in which'+b.rsplit('\n}',1)[0]+'\nstruct Uniform {')+'}\n'
    s=sub(s,'bool complete=true;', '''bool complete=true;
    long long skip=0,chains=0,over=0;
    bool enabled=false;''')
    s=sub(s,'    U mask=0;long long cap=0;', '''    U mask=0;long long cap=0;
    vector<Bits> residues,full;
    vector<unsigned char> pure;
    const Filtration* prior=nullptr;
    int maxTail=0,policy=0;
    bool extended=false;
    static inline U mixer(U x){
        x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
    }
    inline bool same(int i,int j,int a,int b)const{
        for(int t=0;t<(n+63)/64;t++)
            if(residues[lift[i]].w[t]^residues[lift[j]].w[t]^residues[lift[a]].w[t]^residues[lift[b]].w[t])return false;
        return true;
    }
    inline bool skip(int at,int i,int j){
        if(!m.enabled||policy<2||at<0)return false;
        auto&first=links[at];
        if(!pure[first.key&mask]||!same(i,j,first.x,first.y))return false;
        ++m.chains;return true;
    }
    void labels(){
        // All labels belong to C / R. Their zero test is exact. An arbitrary
        // linear fingerprint is only used to choose a candidate bucket.
        m.enabled=false;
        if(!prior||prior->count==0||!policy)return;
        residues=rows;
        for(int i=r-1;i>=0;i--){
            auto&x=residues[i];
            for(int j=0;j<n;j++)if(x.at(j)&&prior->cache[j].weight)x.add(prior->cache[j].v);
            if(i>=m.rank&&x.wt())return;
        }
        m.enabled=true;
    }''')
    s=sub(s,'        Bits q;++m.joined;', '''        if(extended){
            for(int t=0;t<(m.checks+63)/64;t++)if(full[a].w[t]^full[b].w[t]^full[c].w[t]^full[d].w[t]){
                ++m.over;return;
            }
        }
        if(m.enabled&&same(a,b,c,d)){++m.skip;return;}
        Bits q;++m.joined;''')
    s=sub(s,'        int total=1<<m.tail;', '''        if(m.tail>maxTail){m.complete=false;return;}
        int total=1<<m.tail;''')
    s=sub(s,'        links.push_back({u,last[x],i,j});last[x]=int(links.size())-1;', '''        if(m.enabled&&policy>=2&&last[x]!=-1&&pure[x]){
            auto &top=links[last[x]];
            if(!same(i,j,top.x,top.y))pure[x]=0;
        }
        links.push_back({u,last[x],i,j});last[x]=int(links.size())-1;''')
    s=sub(s,'        links.clear();','        links.clear();if(m.enabled&&policy>=2)pure.assign(last.size(),1);')
    s=sub(s,'                U u=key[i];++m.queries;', '                U u=key[i];++m.queries;')
    s=sub(s,'                for(int at=last[u&mask];at>=0&&m.complete;at=links[at].next){\n                    auto&p=links[at];',
          '''                int first=last[u&mask];
                for(int at=skip(first,i,l)?-1:first;at>=0&&m.complete;at=links[at].next){
                    auto&p=links[at];''')
    s=sub(s,'                if(a<3)continue;', '''                if(a<3||skip(last[u&mask],i,j))continue;''')
    s=sub(s,'                    if(!(m.joined&8191)&&now()>=deadline)', '                    if(!((m.joined+m.over+m.skip)&8191)&&now()>=deadline)')
    s=sub(s,'        if(m.tail>tails||m.checks>63||now()>=deadline){','''        maxTail=tails;extended=m.checks>63;
        if(now()>=deadline){''')
    s=sub(s,'        lift[j]=r;key[j]=0;\n        int count=0;', '''        lift[j]=r;key[j]=0;
        labels();
        if(m.tail>tails&&!m.enabled){m.complete=false;return m;}
        if(extended)full.assign(m.size+1,Bits{});
        int count=0;''')
    s=sub(s,'            if(x==r){key[i]=U(1)<<count++;continue;}','''            if(extended){
                if(x==r){
                    key[i]=mixer(count);full[i].flip(count++);
                }else{
                    key[i]=0;
                    for(int k=0;k<m.checks;k++)if(rows[x].at(dependent[k])){
                        key[i]^=mixer(k);full[i].flip(k);
                    }
                }
                continue;
            }
            if(x==r){key[i]=U(1)<<count++;continue;}''')
    return s
def driver(s):
    s=sub(s,'#include "uniform.hpp"','#include "quotient.hpp"')
    s=sub(s,'    Filtration seen(d.n);','''    Filtration seen(d.n);
    int policy=getenv("SKIP_SPAN")?stoi(getenv("SKIP_SPAN")):0;
    if(policy<0||policy>2)throw runtime_error("invalid policy");
    if(policy){search.prior=&seen;search.policy=policy;}''')
    s=sub(s,'            cout<<"B "<<serial','''            cout<<"Z "<<serial<<" "<<int(x.enabled)<<" "<<x.chains<<" "<<x.skip<<" "<<x.over<<" "<<int(x.checks>63)<<char(10);
            cout<<"B "<<serial''')
    return s
if __name__=="__main__":
    Path('quotient.hpp').write_text(extension(Path('uniform.hpp').read_text()))
    Path('separate.cpp').write_text(driver(Path('spectra.cpp').read_text()))
