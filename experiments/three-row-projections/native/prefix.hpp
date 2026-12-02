#pragma once
#include "io.hpp"
#include <fstream>
#include <limits>
#include <cmath>

struct Bounds{
    double lb[K-1][17]{};
    explicit Bounds(const char* path){std::ifstream in(path);for(auto& row:lb)for(double& x:row)if(!(in>>x))throw std::runtime_error("invalid bounds");}
};
struct Root {int j=-1,pw=100,lo=100,second=100;double rank=1.e20;};
using Feat=std::array<double,22>;
struct Cursor {
    std::array<Root,4> roots{};
    int next_root=0,which=0,j=0,groups=0,scored=0,visited=0;
    int least=100,n36=0,n40=0,n44=0;
    void rank_to(const Basis& b,const Model& net,const Bounds& bound,int end,int* checks=nullptr){
        while(next_root<end){
            int i=next_root++;int pw=wt(b.col[i]);if(checks)++*checks;
            if(pw>=35 && pw<=99 && (pw-35)%4==0 && bound.lb[i][(pw-35)/4]>roots.back().rank)continue;
            int lo=100,second=100; if(checks)*checks+=K-1-i;
            for(int k=i+1;k<K;k++){
                int w=wt(b.col[i]^b.col[k]);
                if(w<lo){second=lo;lo=w;}else if(w<second)second=w;
            }
            double rank=net({double(pw),double(lo),double(second),double(K-i-1),1.});
            scored++;
            // i strictly increases, so an exact tie goes to the existing, smaller mask.
            if(rank>=roots.back().rank)continue;
            int q=3;while(q && rank<roots[q-1].rank){roots[q]=roots[q-1];--q;}
            roots[q]={i,pw,lo,second,rank};
        }
        j=roots.front().j+1;
    }
    template<bool observe> Word scan(const Basis& b,int until,int* checks=nullptr){
        while(which<4 && groups<until){
            const int i=roots[which].j;
            for(;j<K && groups<until;++j){
                ++groups;const auto pair=b.col[i]^b.col[j];
                if constexpr(observe)visited+=K-1-j;
                for(int k=j+1;k<K;k++){
                    auto x=pair^b.col[k];int w=wt(x)+3;
                    if(w==target){if(checks)*checks+=k-j;return {x,bit(i)|bit(j)|bit(k)};}
                    if constexpr(observe){least=std::min(least,w);n36+=w<=36;n40+=w<=40;n44+=w<=44;}
                }
                if(checks)*checks+=K-1-j;
            }
            if(j==K){++which;if(which<4)j=roots[which].j+1;}
        }
        return {};
    }
    Feat features()const{
        Feat f{};
        for(int i=0;i<4;i++){f[i]=roots[i].j;f[4+i]=roots[i].rank;f[8+i]=roots[i].lo;}
        f[12]=roots[0].pw;f[13]=roots[1].pw;
        f[14]=roots[3].rank-roots[0].rank;f[15]=scored;f[16]=least;
        f[17]=n36;f[18]=n40;f[19]=n44;f[20]=visited;f[21]=which;
        return f;
    }
};
struct Split {int col,left,right;double thr,val;};
struct Gate {
    int checkpoint=8,limit=128,constant=-1;
    double threshold=0,intercept=0;Feat coef{};std::vector<std::vector<Split>> trees;
    void load(std::istream& f){
        int n;if(!(f>>checkpoint>>limit>>constant>>threshold>>intercept>>n))throw std::runtime_error("invalid gate");
        for(auto& c:coef)f>>c;trees.resize(n);
        for(auto& tree:trees){int count;f>>count;tree.resize(count);for(auto& t:tree)f>>t.col>>t.left>>t.right>>t.thr>>t.val;}
        if(!f)throw std::runtime_error("short gate");
    }
    bool call(const Cursor& cur)const{
        if(constant>=0)return constant;
        auto f=cur.features();double s=intercept;
        for(int i=0;i<22;i++)s+=coef[i]*f[i];
        for(auto& tree:trees){
            int i=0;while(tree[i].col>=0){auto& t=tree[i];i=f[t.col]<=t.thr?t.left:t.right;}
            s+=tree[i].val;
        }
        return s>=threshold;
    }
};
Word probe(Cursor& cur,const Basis& b,const Model& net,const Bounds& bounds,int cp){
    cur.rank_to(b,net,bounds,cp==0?4:99);
    return cp?cur.scan<true>(b,cp):Word{};
}
Word extend(Cursor& cur,const Basis& b,const Model& net,const Bounds& bounds,int limit){
    if(cur.next_root!=99)cur.rank_to(b,net,bounds,99);
    return cur.scan<false>(b,limit);
}
