#pragma once
#include "projected.hpp"
#include "pairselect.hpp"
#include <tuple>
#include <map>
// The model orders equivalent exact operations. Mispricing can cost time,
// but is never used as a correctness argument or a pruning bound.
namespace proj {
constexpr double none=1e45;
struct Quote {double ns=none;Split how{};};
struct Price{
    int n,k;
    int style; // 0 colex only, 1 anchored, 2 reference, 3 complete portfolio, 4 without ordered faces
    double binom[257][18]{};
    Quote table[2][MAXC+1][17];
    double subtotal[2][MAXC+1][19];
    Price(int N,int K,int h):n(N),k(K),style(h){
        for(int i=0;i<=256;i++){
            binom[i][0]=1;
            for(int j=1;j<=min(i,17);j++)binom[i][j]=binom[i-1][j-1]+binom[i-1][j];
        }
        for(auto&y:subtotal)for(auto&c:y){fill(begin(c),end(c),-1.0);c[0]=0;}
    }
    double choose(int a,int b)const{
        if(b>a||a<0||b<0)return 0;
        if(a>256||b>17)throw logic_error("coefficient range");
        return binom[a][b];
    }
    Quote layer(int m,int t,int extra,int even){
        int c=m-k+extra;
        if(c<even||c>MAXC||t>17||t>m||t<0||n-m>128||m>MAXPOS)return {};
        if(even&&(t&1))return {0,{}};
        if(t>16)return {};
        if(t<2)return {t?10.+m*1.5:10.+double(1<<extra)*2.,{}};
        auto &slot=table[even][c][t];
        if(!extra&&slot.ns<none)return slot;
        Quote q;
        double tags=double(1<<(c-even)),words=choose(m,t)/tags;
        double factor=(n-m>64?1.18:1.);
        if(style==9){
            // For global cover construction use the price of a single cheap
            // feasible shape. Expensive alternatives are selected only on use.
            cost::Model md{m,t,c-even,1+(n-m>64),extra,3,MAXREC,1./tags};
            auto shape=cost::price_shape(md,1);
            if(!shape.valid()&&t>=9&&t<=12)shape=md.solve();
            if(shape.valid()){
                q.ns=shape.price;
                q.how={9,0,0};
            }
            if(!extra)slot=q;
            return q;
        }
        auto one=[&](double L,double R,bool ordered=false){
            if(L>MAXREC||L<1)return none;
            // Expected time of one histogram build + scan, excluding matched pairs.
            double bins=min(tags,3.*L);
            double fill=(L<=32768?3.5:(L<=190000?4.7:7.8))+(bins>1000000?5.:bins>65536?1.5:0.);
            double read=(bins>500000?8.:bins>80000?5.7:3.3);
            read+=(ordered?2.3:0.)*(min(1.,L/bins));
            return 65.+factor*(fill*L+R*read)+1.2*bins;
        };
        auto consider=[&](Split how,double fixed,double pairs){
            if(fixed>=none)return;
            double work=fixed+factor*(4.2+1.6*((1<<extra)-1))*pairs;
            if(work<q.ns)q={work,how};
        };
        if(style==0||style==3||style==4||style==6||m==t){
            for(int p=max(1,t-8);p<=min(t-1,8);p++){
                int z=t-p;
                consider({0,p,0},one(choose(m-z,p),choose(m-p,z),true),words);
            }
        }
        if((style==1||style==3||style==4||style==6)&&t<m){
            for(int a=max(1,t/2-1);a<=min(8,(t+1)/2+1);a++){
                int b=t-a;if(b<1||b>8)continue;
                int l=(a*m-1)/t,r=m-l-1;
                if((a-1)*m>=t*l||t*l>=a*m||l<a||r<b)continue;
                double looks=choose(l-1,a-1),truePairs=m*looks*choose(r,b)/tags;
                for(int B:{1,2,4,6,8,12,16,24,32}){
                    if(B>l||B>m)continue;
                    double L=choose(r+B-1,b);
                    double price=one(L,B*looks,true);
                    if(price>=none)continue;
                    double cost=(m/B)*price;
                    if(int z=m%B)cost+=one(choose(r+z-1,b),z*looks,true);
                    cost+=2.8*m*looks*(L-choose(r,b))/tags;
                    consider({1,a,B},cost,truePairs);
                }
            }
        }
        if(style==2||style==7){
            int l=m/2,r=m-l;
            for(int p=t*l/m;p<=(style==7?(t*l+m-1)/m:t*l/m);p++){
                int b=t-p;
                if(min(p,b)>=1&&max(p,b)<=8){
                    int steps=(l==r&&p==b)?l:m;
                    double L=choose(l,p),R=choose(r,b);
                    consider({2,p,0},steps*one(L,R),steps*L*R/tags);
                }
            }
            if(q.ns>=none)consider({0,t/2,0},one(choose(m-t+t/2,t/2),choose(m-t/2,t-t/2),true),words);
        }
        if((style==3||style==6)&&t>=3&&t<m){
            for(int mid=0;mid<2;mid++)for(int p=max(2,(t+1)/2);p<=min({8,t-1,t/2+2});p++){
                int b=t-p+1+mid;
                if(b<2||b>=t||b>8||max(t-p,t-b)>8)continue;
                double rp=choose(m-p,t-p),rb=choose(m-b,t-b);
                if((rp+rb)*3.25>q.ns)continue;
                // Both directions use the same enumeration logic. Only a
                // few breakpoints near equal list sizes can be competitive.
                int lo=p,hi=m-b;
                if(hi<lo)continue;
                while(hi>lo){int x=(hi+lo)/2;if(choose(x,p)<choose(m-x,b))lo=x+1;else hi=x;}
                int candidates[]={lo-2,lo-1,lo,lo+1,lo+2,m/2};
                for(int l:candidates){
                    if(l<p||m-l<b)continue;
                    double val=one(choose(l,p),rp,true)+one(choose(m-l,b),rb,true);
                    if(mid)val+=one(choose(l,p-1),choose(m-l,b-1));
                    consider({3+mid,p,l},val,words);
                }
            }
        }
        if(style==5||style==6||style==8){
            for(int ratio:{100,150,240,73}){
                if(style==5 && ratio!=100)continue;
                CutPath cut(m,t,ratio);
                if(!cut.valid)continue;
                double sum=0;
                for(int j=cut.first;j<=cut.last;j++){
                    auto x=cut.joins[j];sum+=one(x.size,x.probes,true);
                }
                consider({5,ratio,MAXREC},sum,words);
            }
        }
        if(!extra)slot=q;
        return q;
    }
    double list(int m,int credit,int even){
        if(m<k+1||m>min({n,MAXPOS,k+MAXC})||n-m>128||credit<0||credit>17+even||credit>m+1)return none;
        double &v=subtotal[even][m-k][credit];
        if(v<0)v=min(none,list(m,credit-1,even)+layer(m,credit-1,0,even).ns);
        return v;
    }
    double bill(const Region&u,int credit){
        double cost=5000;
        for(int t=0;t<credit;t++)cost+=layer(u.m,t,u.tail,u.even).ns;
        return cost;
    }
};
} // namespace proj
