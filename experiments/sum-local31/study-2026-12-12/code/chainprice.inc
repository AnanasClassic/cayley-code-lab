// Run-length description of a Ferrers diagram. A run contains records of
// the same neighborhood. No expansion into individual vertices or batches.
using Big=__uint128_t;
struct Ferrers {
    struct Run{U start,degree;Big cost;};
    vector<Run> runs;
    U n=0,base=0,C=0;
    Big price=0,area=0;
    void append(U count,U degree){
        check(C&&count>0&&degree>0&&count<inf&&degree<inf,"Ferrers run");
        U i=(n+C-1)/C;n+=count;U j=(n+C-1)/C;
        area+=Big(count)*degree;
        check(n<inf,"list too large");
        if(j>i){
            if(!runs.empty())check(runs.back().degree>=degree,"degree order");
            runs.push_back({i,degree,price});
            price+=Big(j-i)*degree;
        }
    }
    pair<U,Big> cell(U i)const{
        check(i*C<n,"grid index");
        auto it=upper_bound(runs.begin(),runs.end(),i,[](U ix,const Run&r){return ix<r.start;});
        check(it!=runs.begin(),"grid run");
        const auto&r=*--it;
        return {r.degree,r.cost+Big(i-r.start+1)*r.degree-runs.front().degree};
    }
};
struct Peel {
    Ferrers F[2];
    int j=0,first=0;
    U price=0,count[2]{};
    void design(bool mixed){
        Big best=~Big(0);
        check(F[0].n&&F[1].n&&F[0].C==F[1].C&&F[0].area==F[1].area,"diagram");
        for(int s=0;s<2;s++){
            const Ferrers&X=F[s];const Ferrers&Y=F[1-s];
            check(X.runs.front().degree==Y.n,"diagram transposition");
            for(const auto&r:X.runs){
                U i=r.start;if(!mixed&&i)break;
                auto [d,x]=X.cell(i);
                U b=(d-1)/X.C;
                auto [e,y]=Y.cell(b);
                check(e>i*X.C,"empty cut");
                Big v=Big(X.n)+Y.n+x+y-Big(i)*b*X.C;
                if(v<best){best=v;first=s;count[0]=i;count[1]=b;}
            }
        }
        check(best<inf,"schedule too large");price=U(best);
    }
};
