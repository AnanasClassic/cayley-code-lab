#pragma once
#include "roofprice.hpp"
#include "layers.hpp"
namespace proj{
using layers::Word;
using layers::add;
using layers::toggle;
using layers::has;
using layers::countbits;
struct Want{int m,q,even;};
struct Spec{
    int b=0,a=0,e=0,special=0;
    double cost=none;
    vector<Want> wants;
};
struct Unit{
    Region reg;
    int credit;
};
struct Frame{
    int b=0,e=0,special=0;
    double cost=none;
    vector<Unit> units;
    void print(int W)const{
        cout<<"J "<<W<<" "<<b<<" "<<e<<" "<<special<<" "<<cost<<" "<<units.size()<<"\n";
        for(auto&u:units){
            auto&r=u.reg;
            cout<<"V "<<u.credit<<" "<<r.s<<" "<<r.even<<" "<<r.m;
            for(int j:r.pos)cout<<" "<<j+1;
            cout<<"\n";
        }
    }
    void check(int n,int W,bool edge=false)const{
        vector<int>d(n);int total=0;
        for(auto&u:units){
            for(int j:u.reg.pos)if(++d.at(j)>b)throw logic_error("projection capacity");
            if(u.credit>int(u.reg.pos.size())+1||u.credit<1||u.credit>17+int(u.reg.even))throw logic_error("projection level");
            total+=u.credit;
        }
        if(!b||total<b*W+int(!edge))throw logic_error("projection coverage");
    }
};
struct Planner{
    Packing &mat;
    Price &price;
    int n,k,r,W,B,lo,hi;
    bool code_even,dual_even=true;
    function<void()> tick;
    layers::Library lib;
    mt19937_64 &rng;
    vector<Spec> options;
    map<int,vector<Word>> bank;
    bool failed[257]{};
    int tried=0,plans=0;
    bool fast=false;
    bool edge=false;
    int spare=0;
    struct Move{int step=0;double gain=0;};
    Move moves[2][19][MAXC+1]{};
    bool ready[2][19]{};
    Planner(Packing&p,Price&pr,const Code&src,U seed,int target,int num,bool ev,function<void()>timer):
        mat(p),price(pr),n(p.n),k(p.k),r(n-k),W(target),B(num),
        lo(max({k+1,n-128,3})),hi(min({k+21,n,MAXPOS})),code_even(ev),tick(timer),
        lib(p,src,seed,timer),rng(lib.rnd){
        for(int i=0;i<r;i++)if(countbits(lib.rows[i])&1)dual_even=false;
    }
    int least(int even)const{return lo+int(even&&dual_even&&(lo&1));}
    void prepare(int q,int ev){
        if(ready[ev][q])return;
        ready[ev][q]=true;
        int step=ev&&dual_even?2:1;
        for(int x=least(ev);x<=hi;x+=step){
            for(int y=x+step;y<=hi;y+=step){
                double gain=(price.list(x,q,ev)-price.list(y,q,ev))/(y-x);
                auto&cur=moves[ev][q][x-k];
                if(gain>cur.gain)cur={y-x,gain};
            }
        }
    }
    // Allocate spare positions to the largest predicted reduction per position.
    // The certificate is checked explicitly. The time model is heuristic.
    void propose(int b,int a,int e,int eq,int special){
        int need=b*W+int(!edge),oe=a-e,oq=oe?max(oe,need-eq):0;
        if(!oe&&eq<need)return;
        if(edge&&(eq+oq!=need||special==2))return;
        if(eq<2*e||eq>18*e||oq>17*oe)return;
        if(a*lo>b*n||least(1)*e+least(0)*oe>b*n)return;
        Spec s;s.b=b;s.a=a;s.e=e;s.special=special;
        int remain=b*n-spare;double value=0;
        auto fill=[&](int count,int total,int ev){
            if(!count)return;
            int mean=total/count,more=total%count;
            for(int i=0;i<count;i++){
                int q=(1+ev)*(mean+(i<more)),m=least(ev);prepare(q,ev);
                s.wants.push_back({m,q,ev});remain-=m;
            }
        };
        fill(e,eq/2,1);fill(oe,oq,0);
        if(remain<0)return;
        while(remain>0){
            int best=-1,step=0;double gain=0;
            for(int i=0;i<a;i++){
                auto&w=s.wants[i];
                auto m=moves[w.even][w.q][w.m-k];
                if(m.step<=remain&&m.gain>gain){best=i;step=m.step;gain=m.gain;}
            }
            if(best<0)break;
            remain-=step;s.wants[best].m+=step;
        }
        if(special==1){ // three nonzero linear combinations of two checks
            auto&w=s.wants;
            if((w[0].m+w[1].m+w[2].m)&1){
                int picked=-1;double best=none;
                for(int i=0;i<3;i++){
                    int m=w[i].m+1;
                    if(m>hi)continue;
                    double loss=price.list(m,w[i].q,1)-price.list(m-1,w[i].q,1);
                    if(loss<best){best=loss;picked=i;}
                }
                if(picked<0)return;
                w[picked].m++;
            }
        }
        if(special==2){ // disjoint complementary checks of an even code
            if(!code_even||a!=2||b!=1)return;
            while(remain-->0){
                int m=s.wants[0].m<=s.wants[1].m?0:1;
                if(++s.wants[m].m>hi)return;
            }
            if(dual_even&&(s.wants[0].m&1)){
                s.wants[0].m++;s.wants[1].m--;
                if(s.wants[0].m>hi||s.wants[1].m<lo)return;
            }
        }
        for(auto&w:s.wants)value+=5000.+price.list(w.m,w.q,w.even);
        if(value>=none)return;
        s.cost=value+3000.*e;options.push_back(move(s));plans++;
    }
    void profiles(bool parity){
        if(lo>hi)return;
        for(int b=1;b<=B;b++){
            tick();
            int need=b*W+int(!edge);
            for(int a=b+1;a<=min({28,b*n/lo,need+1});a++){
                if(need>18*a)continue;
                propose(b,a,0,0,0);
                if(!parity)continue;
                // At most b freely chosen parity supports can be superposed.
                for(int e=1;e<=b;e++){
                    int mid=2*((e*need+a)/(2*a));
                    for(int eq=max(2*e,mid-2*e);eq<=min(18*e,mid+2*e);eq+=2){
                        if(eq>=need+2)break;
                        propose(b,a,e,eq,0);
                    }
                }
                if(a==3&&b==2)propose(b,a,3,need+(need&1),1);
                if(a==2&&b==1&&code_even)propose(b,a,2,need+(need&1),2);
            }
        }
        sort(options.begin(),options.end(),[](auto&x,auto&y){return x.cost<y.cost;});
    }
    Word fullmask()const{Word w{};for(int j=0;j<n;j++)toggle(w,j);return w;}
    // A check with approximately the requested weight is sampled in a
    // changing systematic basis of the dual space. Retain all useful sizes.
    bool draw(int m,Word&dest){
        if(!r||m>n||m<lo||(dual_even&&(m&1)))return false;
        int perm[256];iota(perm,perm+r,0);
        int tries=failed[m]?0:(bank[m].empty()?1400:70);
        for(int it=0;it<tries;it++){
            if(!bank[m].empty()&&(bank[m].size()>=12||it>=16))break;
            if((it&127)==0)tick();
            if((it&15)==0)lib.change();
            int order=clamp(m-k/2+lib.uniform(5)-2,1,r);
            if(order>r-2&&r>=3)order=r-lib.uniform(3);
            Word v{};
            for(int i=0;i<order;i++){
                swap(perm[i],perm[i+lib.uniform(r-i)]);
                v=add(v,lib.rows[perm[i]]);
            }
            int size=countbits(v);tried++;
            if(size<lo||size>hi)continue;
            auto&bag=bank[size];
            if(bag.size()<64&&find(bag.begin(),bag.end(),v)==bag.end())bag.push_back(v);
        }
        if(bank[m].empty()){failed[m]=true;return false;}
        dest=bank[m][lib.uniform(bank[m].size())];return true;
    }
    // V has prescribed weight inside and outside U. Pivot first on U^c.
    // For full-rank G|U every exterior pattern can be extended to a check.
    bool partner(const Word&u,int second,int third,Word&v){
        int m=countbits(u),out=(second+third-m)/2;
        if((second+third-m)%2||out<0||out>n-m||second-out<0||second-out>m)return false;
        Word a[256];copy(lib.rows,lib.rows+r,a);
        int d=0;
        for(int j=0;j<n;j++)if(!has(u,j)){
            int row=d;while(row<r&&!has(a[row],j))row++;
            if(row==r)return false;
            swap(a[d],a[row]);
            for(int i=0;i<r;i++)if(i!=d&&has(a[i],j))a[i]=add(a[i],a[d]);
            d++;
        }
        int perm[256];iota(perm,perm+d,0);
        for(int rep=0;rep<96;rep++){
            Word x{};
            for(int i=0;i<out;i++){
                swap(perm[i],perm[i+lib.uniform(d-i)]);
                x=add(x,a[perm[i]]);
            }
            for(int i=d;i<r;i++)if(rng()&1)x=add(x,a[i]);
            tried++;
            if(countbits(x)==second&&countbits(add(u,x))==third){v=x;return true;}
        }
        return false;
    }
    bool install(const Spec&s,Frame&best){
        tick();
        vector<Word> words(s.a);int b=s.b;
        if(s.special==1){
            if(!draw(s.wants[0].m,words[0]))return false;
            if(!partner(words[0],s.wants[1].m,s.wants[2].m,words[1]))return false;
            words[2]=add(words[0],words[1]);
        }else if(s.special==2){
            if(!draw(s.wants[0].m,words[0]))return false;
            words[1]=add(fullmask(),words[0]);
        }else{
            for(int i=0;i<s.e;i++){
                if(!draw(s.wants[i].m,words[i]))return false;
            }
        }
        vector<int> slots(n,b),ids(n);
        iota(ids.begin(),ids.end(),0);
        if(s.special==3){
            shuffle(ids.begin(),ids.end(),rng);
            int j=0;
            for(int i=0;i<s.a;i++)for(int u=0;u<s.wants[i].m;u++)toggle(words[i],ids[j++%n]);
        }
        for(int i=0;i<s.e;i++)for(int j=0;j<n;j++)if(has(words[i],j)&&--slots[j]<0)return false;
        // Largest remaining capacities first, with random ties. This is
        // Havel-Hakimi with upper bounds on the column degrees.
        vector<int> fill;
        if(s.special!=3)for(int i=s.e;i<s.a;i++)fill.push_back(i);
        sort(fill.begin(),fill.end(),[&](int p,int q){return s.wants[p].m>s.wants[q].m;});
        for(int id:fill){
            shuffle(ids.begin(),ids.end(),rng);
            stable_sort(ids.begin(),ids.end(),[&](int x,int y){return slots[x]>slots[y];});
            for(int j=0;j<s.wants[id].m;j++){
                if(--slots[ids[j]]<0)return false;
                toggle(words[id],ids[j]);
            }
        }
        Frame x;x.b=b;x.e=s.e;x.special=s.special;x.cost=0;
        for(int i=0;i<s.a;i++){
            vector<int> subset;
            for(int j=0;j<n;j++)if(has(words[i],j))subset.push_back(j);
            if(int(subset.size())!=s.wants[i].m)throw logic_error("window size");
            shuffle(subset.begin(),subset.end(),rng);
            Basis bs;for(int j:subset)bs.insert(mat.g[j]);
            if(k-bs.rank>MAXTAIL||int(subset.size())-bs.rank>MAXC)return false;
            Region v(mat.g,k,subset);
            if(s.wants[i].even&&!v.even)throw logic_error("check support");
            int q=s.wants[i].q;
            if(v.even&&(q&1))q++;
            if(q>v.m+1)return false;
            x.cost+=price.bill(v,q);
            if(x.cost>=best.cost)return false;
            x.units.push_back({move(v),q});
        }
        x.check(n,W,edge);
        if(x.cost>=best.cost)return false;
        best=move(x);return true;
    }
    void regular(){
        // Uniform cyclic projections. Blocks start at j*m mod n, hence
        // concatenating a of them gives maximum load ceil(a*m/n).
        for(int m=lo;m<=hi;m++)for(int a=2;a<=n;a++){
            int b=(a*m+n-1)/n,q=b*W/a+1;
            if(q>17||q>m)continue;
            double cost=a*(5000.+price.list(m,q,0));
            if(cost>=none)continue;
            Spec s;s.a=a;s.b=b;s.special=3;s.cost=cost;
            s.wants.assign(a,{m,q,0});options.push_back(move(s));plans++;
        }
        sort(options.begin(),options.end(),[](auto&x,auto&y){return x.cost<y.cost;});
    }
    Frame obtain(bool parity,bool uniform=false){
        Frame best;
        if(uniform)regular();else profiles(parity);
        int tests=0;
        for(auto&s:options){
            if(s.cost>=best.cost*1.02||tests>=80)break;
            for(int t=0;t<3;t++){
                tests++;
                if(install(s,best))break;
            }
        }
        return best;
    }
};
} // namespace proj
