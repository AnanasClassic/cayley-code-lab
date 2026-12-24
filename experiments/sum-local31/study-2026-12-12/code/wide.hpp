#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <time.h>
using namespace std;
using U=uint64_t;
inline double now(){
    timespec t{}; clock_gettime(CLOCK_MONOTONIC,&t);
    return double(t.tv_sec)+double(t.tv_nsec)*1.e-9;
}
inline int pop(U x){return __builtin_popcountll(x);}
inline int bin(int n){return n*(n-1)/2;}
constexpr int N=1024;
struct Bits{
    U w[16]{};
    bool at(int i)const{return (w[i>>6]>>(i&63))&1;}
    void flip(int i){w[i>>6]^=U(1)<<(i&63);}
    int wt()const{int s=0;for(U u:w)s+=pop(u);return s;}
    U slice(int i)const{
        int b=i>>6,s=i&63;
        return s?((w[b]>>s)|(w[(b+1)&15]<<(64-s))):w[b];
    }
    void add(const Bits& y){for(int i=0;i<16;i++)w[i]^=y.w[i];}
    bool odd(const Bits& y)const{U s=0;for(int i=0;i<16;i++)s^=w[i]&y.w[i];return pop(s)&1;}
};
struct Code{
    int n=0,r=0,k=0,best=0,tie_limit=0;
    vector<Bits> h;
    Bits a[N]; // A indexed by free column, systematic coordinates
    int f[N]{},p[N]{};
    mt19937_64 moves,windows;
    double start,limit;
    long long bases=0,swaps=0,checks=0,queries=0,inserts=0,quick=0,seen=0;
    string phase="search";
    int count1=0,count2=0,count4=0;
    Code(string file,U seed,double t,double budget):moves(seed),windows(0x5168d91276ULL^seed),start(t),limit(budget){
        ifstream input(file);
        string s;
        while(input>>s){
            if(!n)n=s.size();
            if(n>N || n!=int(s.size()) || s.find_first_not_of("01")!=string::npos)throw runtime_error("invalid H");
            Bits b;for(int i=0;i<n;i++)if(s[i]=='1')b.flip(i);
            h.push_back(b);
        }
        if(!n)throw runtime_error("empty matrix");
        best=n+1;restart();
    }
    void restart(){
        int v[N];iota(v,v+n,0);shuffle(v,v+n,moves);
        vector<Bits> rows=h;
        r=k=0;
        for(int x=0;x<n;x++){
            int c=v[x],i=r;
            while(i<int(rows.size())&&!rows[i].at(c))i++;
            if(i==int(rows.size())){f[k++]=c;continue;}
            swap(rows[i],rows[r]);p[r]=c;
            for(int j=0;j<int(rows.size());j++)if(j!=r && rows[j].at(c))rows[j].add(rows[r]);
            r++;
        }
        if(k==0)throw runtime_error("zero code");
        for(int i=0;i<k;i++){
            a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))a[i].flip(j);
        }
    }
    double elapsed()const{return now()-start;}
    bool timeup()const{return elapsed()>=limit;}
    void verify(const Bits& x,int w)const{
        if(!w||x.wt()!=w)throw logic_error("weight error");
        for(auto &b:h)if(b.odd(x))throw logic_error("syndrome error");
    }
    void output(Bits z,int d,const int* ix,int w){
        if(w>=best && w>tie_limit)return;
        Bits x;
        for(int i=0;i<d;i++)x.flip(f[ix[i]]);
        for(int j=0;j<r;j++)if(z.at(j))x.flip(p[j]);
        verify(x,w);
        double t=elapsed();if(t>=limit)return;
        if(w>=best){
            cout<<"Y "<<t<<" "<<w;
            for(int j=0;j<n;j++)if(x.at(j))cout<<" "<<j+1;
            cout<<"\n";return;
        }
        best=w;
        if(d==1)count1++;
        if(d==2)count2++;
        if(d==4)count4++;
        cout<<"W "<<t<<" "<<w;
        for(int j=0;j<n;j++)if(x.at(j))cout<<" "<<j+1;
        cout<<"\nU "<<t<<" "<<w<<" "<<d<<" "<<bases<<" "<<checks<<" "<<phase<<"\n";
    }
    template<int D> inline int score(const int* ix){
        checks++;
        Bits z=a[ix[0]];
        for(int i=1;i<D;i++)z.add(a[ix[i]]);
        int w=D+z.wt();
        if(w<best || w<=tie_limit)output(z,D,ix,w);
        return w;
    }
    inline int quad(int i,int j,int b,int c){
        int ix[]={i,j,b,c};return score<4>(ix);
    }
    void singles_pairs(bool pairs=true){
        for(int i=0;i<k;i++){
            score<1>(&i);
            if(pairs)for(int j=0;j<i;j++){int ix[]={i,j};score<2>(ix);}
        }
    }
    void change(){
        if(!r)return;
        for(int m=0;m<32;m++){
            int i=moves()%k,j=moves()%r;if(!a[i].at(j))continue;
            // Keep the bit at j, which now encodes the old free position.
            Bits t=a[i];t.flip(j);
            for(int b=0;b<k;b++){
                U mask=U(0)-U(b!=i && a[b].at(j));
                for(int l=0;l<16;l++)a[b].w[l]^=t.w[l]&mask;
            }
            swap(f[i],p[j]);swaps++;break;
        }
    }
    void next(int steps){
        if(bases && bases%2048==0)restart();
        else for(int i=0;i<steps;i++)change();
        bases++;
    }
    void validate_basis(){
        for(int i=0;i<k;i++){
            Bits x;x.flip(f[i]);for(int j=0;j<r;j++)if(a[i].at(j))x.flip(p[j]);
            verify(x,1+a[i].wt());
        }
    }
    void stats(){
        cout<<"S "<<bases<<" "<<swaps<<" "<<checks<<" "<<inserts<<" "<<queries<<" "<<quick<<" "<<seen<<" "<<count1<<" "<<count2<<" "<<count4<<" "<<elapsed()<<"\n";
    }
};
