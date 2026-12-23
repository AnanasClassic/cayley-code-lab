#include <type_traits>
#include "sum_linear.hpp"
#include <cassert>
struct Audit {
    Linear& l;
    int w,tau,m;
    vector<int> last, touched;
    vector<unsigned char> seen;
    long long count=0;
    Audit(Linear& x,int width,int threshold,int shift)
      :l(x),w(width),tau(threshold),m(x.k/2),last(1<<w),touched(1<<w),seen((shift+1)*bin(l.k-m)) {
        for(int i=1;i<m;i++)for(int j=0;j<i;j++) last[(l.sig[i]^l.sig[j])&((1<<w)-1)]=(i<<13)|j;
    }
    void left(int key,int i,int j){
        assert(i>j && i<m && last.at(key)==((i<<13)|j) && touched.at(key)==0);
        touched[key]=last[key];
    }
    void right(int rep,int b,int c,int key,int id,bool ok){
        if(b<c)swap(b,c);
        assert(c>=m && b<l.k && b!=c);
        size_t idx=rep*bin(l.k-m)+bin(b-m)+c-m;
        assert(!seen.at(idx));seen[idx]=1;
        U sig=l.sig[b]^l.sig[c]^(rep?l.sig[l.k-rep]:0);
        assert(key==int(sig&((1<<w)-1)) && id==last.at(key));
        if(id)sig^=l.sig[id>>13]^l.sig[id&8191];
        assert(ok==(pop(sig>>16)<=tau));
        if(ok && id && (!rep || (c!=l.k-rep && b!=l.k-rep)))count++;
    }
    void finish(){assert(last==touched && find(seen.begin(),seen.end(),0)==seen.end());}
};
struct Listener{
    Audit* a;
    void left(int key,int i,int j){a->left(key,i,j);}
    void right(int rep,int b,int c,int key,int id,bool ok){a->right(rep,b,c,key,id,ok);}
};
int main(int argc,char** argv){
    mt19937_64 rng(1216); int tests=0;
    for(int arg=1;arg<argc;arg++){
        auto p=make_unique<Linear>(argv[arg],123,now(),1e6);
        auto& x=*p;
        for(int w:{0,3,9,12,13,14,16}){
            if(w>x.r)continue;
            for(int split:{-1,0,1,3,6}){
                if(split>w)continue;
                x.prepare(w,split);
                for(int tau:{0,15,48}) {
                    if(x.k>600 && tau==48)continue;
                    for(int i=0;i<x.k;i++)x.sig[i]=tau?rng():U(i%5);
                    x.best=1; x.checks=0;
                    int shift=x.k>600?0:2;
                    Audit a(x,w,tau,shift);
                    x.pass(tau,shift,Listener{&a}); a.finish();
                    assert(x.checks==a.count);tests++;
                }
            }
        }
    }
    cout<<"Verified "<<tests<<" passes against independent pair enumeration\n";
}
