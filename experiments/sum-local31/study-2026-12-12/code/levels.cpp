// Diagnostic only. Samples exchange edges on binary matroid basis slices.
// S is a supplied verified circuit. No search policy reads this data.
#include "wide.hpp"
#include <memory>
#include <sstream>
#include <utility>
struct Level:Code {
    using Code::Code;
    static constexpr int Jmax=6,Mmax=2048,Dmax=192;
    int c[N][Jmax]{},len[N]{},cnt[Mmax]{};
    unsigned char common[N][N]{};
    bool marked[N]{};
    int a0[N],a1[N],b0[N],b1[N],A=0,B=0,ones=0,phi=0;
    unsigned long long proposals[3]{},accepted[3]{};
    double beta=0,prob[2*Dmax+1];
    static int binom(int n){return n*(n-1)/2;}
    void setup(const string& file,int index,double beta0){
        beta=beta0;
        for(int i=-Dmax;i<=Dmax;i++)prob[Dmax+i]=min(1.,exp(beta*i));
        if(h.size()>Mmax||r>512)throw runtime_error("shape");
        int d=0;
        for(auto& row:h){
            if(row.wt()>16)throw runtime_error("row");
            vector<int> nb;
            for(int j=0;j<n;j++)if(row.at(j)){
                if(len[j]==Jmax)throw runtime_error("degree");
                for(int i:nb)common[i][j]++,common[j][i]++;
                c[j][len[j]++]=d;nb.push_back(j);
            }
            d++;
        }
        ifstream f0(file);string x;
        for(int i=0;i<=index;i++)if(!getline(f0,x))throw runtime_error("index");
        istringstream ix(x);int v;
        Bits supp;
        while(ix>>v){
            --v;if(v<0||v>=n||marked[v])throw runtime_error("support");
            marked[v]=true;ones++;supp.flip(v);
        }
        if(ones<2||ones>k||ones>r+1)throw runtime_error("target dimensions");
        verify(supp,ones);
    }
    int uniform(int m){return uniform_int_distribution<int>(0,m-1)(moves);}
    void slice(int a){
        vector<int>in,out;
        for(int v=0;v<n;v++)(marked[v]?in:out).push_back(v);
        shuffle(in.begin(),in.end(),moves);shuffle(out.begin(),out.end(),moves);
        vector<int>perm(in.begin(),in.begin()+a);
        perm.insert(perm.end(),out.begin(),out.end());
        perm.insert(perm.end(),in.begin()+a,in.end());
        vector<Bits> rows=h;
        int n1=0,r1=0;
        for(int v:perm){
            int i=r1;while(i<int(rows.size())&&!rows[i].at(v))i++;
            if(i==int(rows.size())){f[n1++]=v;continue;}
            swap(rows[i],rows[r1]);p[r1]=v;
            for(int j=0;j<int(rows.size());j++)if(j!=r1&&rows[j].at(v))rows[j].add(rows[r1]);
            r1++;
        }
        if(r1!=r||n1!=k)throw runtime_error("rank");
        A=0;B=0;
        for(int i=0;i<k;i++)if(marked[f[i]])a1[A++]=i;else a0[i-A]=i;
        for(int i=0;i<r;i++)if(marked[p[i]])b1[B++]=i;else b0[i-B]=i;
        if(B!=a||A!=ones-a)throw runtime_error("infeasible cardinality");
        for(int i=0;i<k;i++){
            this->a[i]=Bits{};
            for(int j=0;j<r;j++)if(rows[j].at(f[i]))this->a[i].flip(j);
        }
        fill(cnt,cnt+h.size(),0);
        for(int j=0;j<r;j++)for(int l=0;l<len[p[j]];l++)cnt[c[p[j]][l]]++;
        phi=0;for(int j=0;j<int(h.size());j++)phi+=binom(cnt[j]);
        fill(proposals,proposals+3,0);
        fill(accepted,accepted+3,0);
    }
    inline void pivot(int i,int j){
        if(!a[i].at(j))throw logic_error("pivot");
        Bits u=a[i];u.flip(j);int d=(r+63)/64;
        for(int l=0;l<k;l++){
            U m=U(0)-U(a[l].at(j));
            for(int w=0;w<d;w++)a[l].w[w]^=u.w[w]&m;
        }
        a[i]=u;a[i].flip(j);swap(f[i],p[j]);
    }
    inline int remove(int j){
        int cost=0;
        for(int l=0;l<len[j];l++)cost-=--cnt[c[j][l]];
        return cost;
    }
    inline int insert(int j){
        int cost=0;
        for(int l=0;l<len[j];l++)cost+=cnt[c[j][l]]++;
        return cost;
    }
    inline bool accept(int t){
        if(abs(t)>Dmax)throw logic_error("range");
        return t>=0||generate_canonical<double,53>(moves)<prob[Dmax+t];
    }
    inline void step(){
        int v=uniform(10);
        if(!v)return; // positive holding probability even at beta=0
        int mode=v<=2?0:v<=6?1:2;
        proposals[mode]++;
        if(mode!=1 && (!A||!B))return;
        if(mode!=0 && (k==A||r==B))return;
        int i,j;
        if(!mode||mode==2){i=a1[uniform(A)];j=b1[uniform(B)];}
        else{i=a0[uniform(k-A)];j=b0[uniform(r-B)];}
        if(mode!=2){
            if(!a[i].at(j))return;
            int t=remove(p[j]);t+=insert(f[i]);
            if(accept(t)){accepted[mode]++;phi+=t;pivot(i,j);}
            else {remove(f[i]);insert(p[j]);}
            return;
        }
        int u=a0[uniform(k-A)],v0=b0[uniform(r-B)];
        if((a[i].at(j)&&a[u].at(v0))==(a[u].at(j)&&a[i].at(v0)))return;
        int t=remove(p[j]);t+=remove(p[v0]);t+=insert(f[i]);t+=insert(f[u]);
        if(accept(t)){
            accepted[mode]++;phi+=t;
            if(a[i].at(j)){pivot(i,j);pivot(u,v0);}
            else {
                pivot(i,v0);pivot(u,j);
                // v0,j exchange the roles of the incoming columns. Restore
                // the membership partition of both pivot and free slots.
                swap(f[i],f[u]);swap(a[i],a[u]);
                swap(p[j],p[v0]);
                for(int q=0;q<k;q++)if(a[q].at(j)!=a[q].at(v0)){a[q].flip(j);a[q].flip(v0);}
            }
        }else{remove(f[i]);remove(f[u]);insert(p[j]);insert(p[v0]);}
    }
    void audit(){
        validate_basis();
        vector<int>check(h.size(),0);
        for(int j=0;j<r;j++)for(int l=0;l<len[p[j]];l++)check[c[p[j]][l]]++;
        int val=0;
        for(unsigned j=0;j<h.size();j++){
            if(cnt[j]!=check[j])throw logic_error("incidence");
            val+=binom(check[j]);
        }
        if(phi!=val)throw logic_error("phi");
        for(int j=0;j<A;j++)if(!marked[f[a1[j]]])throw logic_error("free class");
        for(int j=0;j<B;j++)if(!marked[p[b1[j]]])throw logic_error("pivot class");
    }
    inline double edge(int* ii,int A0,int* jj,int B0,const int* count){
        double total=0;
        for(int x=0;x<A0;x++){
            int i=ii[x],v=f[i];auto& u=a[i];
            const int z=count[v];
            for(int y=0;y<B0;y++){
                int j=jj[y],w=p[j];
                if(u.at(j))total+=prob[Dmax+z-count[w]+len[w]-common[v][w]];
            }
        }
        return total;
    }
    void estimate(int burn,int ticks,int thin,int index,U seed){
        for(int A0=0;A0<ones;A0++){
            slice(A0);audit();
            for(int j=0;j<burn;j++)step();
            double up=0,down=0,H=0,H2=0;
            for(int j=0;j<ticks;j++){
                for(int s=0;s<thin;s++)step();
                int q[N];
                for(int v=0;v<n;v++){
                    int sum=0;for(int i=0;i<len[v];i++)sum+=cnt[c[v][i]];q[v]=sum;
                }
                up+=edge(a1,A,b0,r-B,q);
                down+=edge(a0,k-A,b1,B,q);
                H+=phi;H2+=double(phi)*phi;
                if(getenv("VALIDATE"))audit();
            }
            audit();
            if((B==0)!=(down==0)||(A==1)!=(up==0))throw logic_error("endpoints, S may not be a circuit");
            cout<<index<<" "<<seed<<" "<<beta<<" "<<B<<" "<<A<<" "<<up/ticks<<" "<<down/ticks<<" "<<H/ticks<<" "<<sqrt(max(0.,H2/ticks-(H/ticks)*(H/ticks)));
            for(int j=0;j<3;j++)cout<<" "<<proposals[j]<<" "<<accepted[j];
            cout<<" "<<elapsed()<<endl;
        }
    }
};
int main(int argc,char**argv){
    try{
        if(argc!=9)throw runtime_error("levels H targets row beta seed burn ticks interval");
        U seed=stoull(argv[5]);int i=stoi(argv[3]);
        unique_ptr<Level> s(new Level(argv[1],seed,now(),1e5));
        s->setup(argv[2],i,stod(argv[4]));
        cout<<setprecision(14);
        s->estimate(stoi(argv[6]),stoi(argv[7]),stoi(argv[8]),i,seed);
    }catch(const exception& e){cerr<<e.what()<<endl;return 2;}
}
