// Recover a small-row regular presentation of the same binary linear code.
// Only low-weight sums of actual row-basis vectors enter the collection.
// Full row-space equality, including rank, is checked before use.
#include "wide.hpp"
#include <memory>
#include <array>
#include <set>
#include <map>
#include <chrono>
#include <cstring>

struct Reveal {
    int rank=0,n=0,m=0,steps=0,order=0,width=0,degree=0;
    int score[N]{},hits[17]{},cap=0;
    using Key=array<U,16>;
    struct Bundle {
        set<Key> keys;
        vector<Bits> rows;
        int col[N]{};
        int maximum=0;
        void add(const Bits& q,int n) {
            Key a;
            copy(q.w,q.w+16,a.begin());
            if(!keys.insert(a).second)return;
            rows.push_back(q);
            for(int i=0;i<n;i++)if(q.at(i))maximum=max(maximum,++col[i]);
        }
    };
    Bundle found[17];
    mt19937_64 rnd;
    vector<Bits> original;
    Reveal(const vector<Bits>& h,int length,U seed):n(length),m(h.size()),rnd(seed),original(h){}
    static int eliminate(vector<Bits>& h,int n,const int *permutation){
        int r=0;
        for(int p=0;p<n;p++){
            int c=permutation?permutation[p]:p;
            int first=r;
            while(first<int(h.size())&&!h[first].at(c))first++;
            if(first==int(h.size()))continue;
            swap(h[first],h[r]);
            const auto v=h[r];
            for(int j=0;j<int(h.size());j++)if(j!=r && h[j].at(c))h[j].add(v);
            r++;
        }
        h.resize(r);return r;
    }
    static bool equal_basis(vector<Bits> h,const vector<Bits>& other,int n){
        if(eliminate(h,n,nullptr)!=int(other.size()))return false;
        for(int j=0;j<int(h.size());j++)
            if(!equal(h[j].w,h[j].w+16,other[j].w))return false;
        return true;
    }
    template<int D> void take(const vector<Bits>& h) {
        for(int i=0;i<rank;i++){
            int k=h[i].wt();
            if(k>=2 && k<=cap)found[k].add(h[i],n);
            for(int j=0;j<i;j++){
                int w=0;
                for(int l=0;l<D;l++)w+=pop(h[i].w[l]^h[j].w[l]);
                if(w>=2&&w<=cap){
                    Bits z=h[i];z.add(h[j]);found[w].add(z,n);
                }
            }
        }
    }
    int select(){
        int cut=0,best=0;
        for(int L=2;L<=cap;L++){
            const auto& g=found[L];
            int a=g.rows.size();
            int J=(L*rank+n-1)/n;
            if(J<2||J>6||J*n%L||J*n/L>2048||g.maximum>J||a>J*n/L)continue;
            if(a==J*n/L){
                if(!all_of(g.col,g.col+n,[J](int w){return w==J;}))continue;
                if(equal_basis(g.rows,original,n)){
                    degree=J;width=L;
                    return -1;
                }
            }else if(a>best && a>=3){best=a;cut=L;}
        }
        return cut;
    }
    bool run(double deadline,int style,int max_rounds=96,int max_weight=16){
        cap=max_weight;
        if(n<32||n>N||!m)return false;
        rank=eliminate(original,n,nullptr);
        if(rank<16||rank>512||rank==n||!rank)return false;
        int target=0;
        int perm[N];iota(perm,perm+n,0);
        for(int j=0;j<max_rounds && now()<deadline;j++){
            shuffle(perm,perm+n,rnd);
            if(style && target && (style==2||j%4!=3)){
                auto &g=found[target];
                for(int i=0;i<n;i++)score[i]=g.col[i];
                stable_sort(perm,perm+n,[this](int a,int b){return score[a]>score[b];});
            }
            vector<Bits> h=original;
            if(eliminate(h,n,perm)!=rank)throw logic_error("inconsistent rank");
            if(n<=256)take<4>(h);else if(n<=512)take<8>(h);
            else if(n<=768)take<12>(h);else take<16>(h);
            ++steps;
            target=select();
            if(target<0)return true;
            if(steps>=3&&!target)return false;
        }
        return false;
    }
};
static void serial(const vector<Bits>& rows,int n,const string& dst){
    ofstream s(dst);if(!s)throw runtime_error("cannot write recovered matrix");
    string row(n,'0');
    for(auto &x:rows){
        for(int i=0;i<n;i++)row[i]='0'+x.at(i);
        s<<row<<"\n";
    }
    if(!s)throw runtime_error("cannot finalize recovered matrix");
}
int main(int argc,char**argv){
    try{
        if(argc<5)throw runtime_error("recover H mode seed seconds [origin [rounds [output.txt]]]");
        double origin=argc>=6?stod(argv[5]):now();U seed=stoull(argv[3]);double budget=stod(argv[4]);
        if(!isfinite(budget)||budget<=0)throw runtime_error("time must be positive");
        string method=argv[2];int style=method.find('0')==1?0:method.find('2')==1?2:1;
        if(method!="r0"&&method!="r1"&&method!="r2")throw runtime_error("expect r0, r1 or r2");
        cout<<setprecision(12);
        unique_ptr<Code> code(new Code(argv[1],seed,origin,budget));
        Reveal rec(code->h,code->n,seed^461927183u);
        int rounds=(argc>=7)?stoi(argv[6]):96;
        if(rounds<1||rounds>100000)throw runtime_error("bad presentation-search budget");
        bool success=rec.run(origin+budget,style,rounds);
        cout<<"F "<<int(success)<<" "<<rec.steps<<" "<<rec.degree<<" "<<rec.width<<" "<<now()-origin<<" "<<rec.rank<<endl;
        if(argc>=8&&success)serial(rec.found[rec.width].rows,rec.n,argv[7]);
        return 0;
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
