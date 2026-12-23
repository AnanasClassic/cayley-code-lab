// Expose *all* lifts for a small-code oracle. The mock receiver never
// lowers best, so every nonzero lift of every representative is emitted.
#define EXTEND_LIBRARY
#include "roof.cpp"
struct Complete{
    int best=257;
    vector<U> words;
    void tick(){}
    void announce(int wt,const Bits&x){
        if(wt!=x.wt())throw logic_error("test weight");
        words.push_back(x.w[0]);
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 2;
    Cover c(argv[1],2845,now(),70.);
    if(c.n>63)return 3;
    auto g=c.generator();Vec sum=0;for(auto u:g)sum^=u;
    int z,w,num;
    while(cin>>z>>w>>num){
        if(!orbit::automorphism(g,c,z))throw logic_error("not cyclic");
        if(!sum&&(w%2))throw logic_error("odd target weight");
        proj::Frame f;vector<int>d(c.n/z);
        for(int i=0;i<num;i++){
            int q,m;
            cin>>q>>m;vector<int> s(m);for(int&j:s){cin>>j;d[j/z]++;}
            f.units.push_back({proj::Region(g,c.k,s),q});
        }
        f.b=*max_element(d.begin(),d.end());
        orbit::Image a;
        if(!a.construct(g,c.k,f,z,w,!sum)||a.patterns>12000){cout<<"-\n";continue;}
        Complete b;a.run(b);
        cout<<a.gap<<" "<<a.d<<" "<<a.rk<<" "<<a.parity<<" "<<a.patterns<<" "<<a.count
            <<" "<<a.accepted<<" "<<a.checked;
        for(U x:b.words)cout<<" "<<x;
        cout<<"\n";
    }
}
