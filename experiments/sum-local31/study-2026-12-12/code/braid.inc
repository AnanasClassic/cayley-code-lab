// Rows in a pair schedule have a common first endpoint and a range of second endpoints.
// "side" adds edges to the left (1,3) or to the right (2,4). 3,4 concentrate degrees.
// Left and right have distinct zero labels. No pair occurs on both sides.
struct Run{int i,lo,hi,base;};
Run left[N*2],right[N*2];
int nl=0,nq=0,M=0,Q=0,side=0,fraction=0,priority=0,rotate=0,added=0;
long long repeats=0;
void plan(){
    nl=nq=M=Q=added=0;
    int x=L-(pad&1), y=k-L-((pad>>1)&1);
    auto add=[&](bool first,int i,int lo,int hi){
        if(lo>=hi)return;
        if(i<0||i>=k||lo<0||hi>k||(lo<=i&&i<hi)||(first&&(i>255||hi>256)))throw logic_error("pair interval");
        if(first){left[nl++]={i,lo,hi,M-lo+1};M+=hi-lo;}
        else{right[nq++]={i,lo,hi,Q-lo+1};Q+=hi-lo;}
    };
    // Treatment 1 (2) chooses nearly constant left (right) incidence on opposite side.
    // Treatment 3 (4) starves the majority, same number of mixed edges as 1 (2).
    auto mixed=[&](){
        if(!side)return;
        int a=side%2?min(y,256-L):min(x,256),b=side%2?x:y;
        int count=min(a,(a*fraction+50)/100);
        int target=count*b;added=target;
        for(int i=0;i<a&&target;i++){
            int take=side<3?b:target/(a-i);
            if(side%2)add(true,L+i,0,take);
            else add(false,i,L,L+take);
            target-=take;
        }
        if(target)throw logic_error("mix");
    };
    if(priority==0)mixed();
    for(int i=1;i<x;i++)add(true,i,0,i);
    for(int i=L+1;i<L+y;i++)add(false,i,L,i);
    if(priority==1)mixed();
    if(pad&1)add(true,L-1,0,L-1);
    if(pad&2)add(false,k-1,L,k-1);
    if(priority==2)mixed();
    if(M!=bin(L)+(side%2?added:0)||Q!=bin(k-L)+(side%2?0:added))throw logic_error("size");
    if(check){
        vector<int>w(k*k);
        for(auto kind:{0,1})for(int a=0;a<(kind?nq:nl);a++){
            auto z=kind?right[a]:left[a];for(int j=z.lo;j<z.hi;j++){
                if(w[min(z.i,j)*k+max(z.i,j)]++)throw logic_error("duplicate edge");
            }
        }
    }
}
template<int K> inline void pack_list(){
    if(!keep)memset(ids,0,B*sizeof(uint16_t));
    memset(curs,0,B/K*sizeof(uint16_t));
    for(int r0=0;r0<nl;r0++){
        auto [i,lo,hi,_]=left[r0];
        const U x=index[i],y=sig[i];
        for(int j=lo;j<hi;j++){
            unsigned s=x^index[j];int g=s/K;
            int dest=g*K+(curs[g]++&(K-1));
            table[dest]=y^sig[j];ids[dest]=(i<<8)|j;
        }
    }
}
template<int D> inline void joined(int addr,int i,int j,int rank){
    int z=ids[addr];if(!z)return;
    const int l=z>>8,m=z&255;
    if(check){
        if(!(0<=m&&m<l&&l<k&&i>=0&&i<k&&0<=j&&j<k&&j!=i&&rank>=1&&rank<=Q))throw logic_error("address");
        hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
    }
    const int p0=rowid[l],p1=rowid[m],p2=rowid[i],p3=rowid[j];
    // Single shared endpoint can only be an extra vertex on one side and
    // an ordinary vertex on the other. Zero with zero is handled separately.
    int clash=(p0!=k&&p0==p2)||p0==p3||p1==p2||p1==p3;
    int d=4-int(p0==k)-int(p2==k)-2*clash;
    repeats+=clash;
    if(d<=0)throw logic_error("equal records");
    checks++;grades[d]++;
    int w=d;
    for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
    if(w<best||w<=tie_limit){
        int selected[4],h=0;
        for(int e:{p0,p1,p2,p3})if(e!=k){
            int t=0;while(t<h&&selected[t]!=e)t++;
            if(t<h)selected[t]=selected[--h];
            else selected[h++]=e;
        }
        if(h!=d)throw logic_error("wrong information weight");
        Bits z=a[p0];z.add(a[p1]);z.add(a[p2]);z.add(a[p3]);
        output(z,d,selected,w);
        cout<<"F nav "<<bases<<" "<<checks<<" "<<i<<" "<<j<<" "<<((queries+rank)<<way)<<char(10);
    }
}
template<int K> inline void sample_pair(){
    if(!rotate){prepare<K>();return;}
    U t=windows();
    const int off=t%(r-width-63),start=(t>>32)%k;
    for(int i=0;i<k;i++){
        int id=i+start;if(id>=k)id-=k;
        rowid[i]=id;
        index[i]=a[id].slice(off)&mask;sig[i]=a[id].slice(off+width);
    }
    if(pad&1)rowid[L-1]=k;
    if(pad&2)rowid[k-1]=k;
    if(check){
        validate_basis();
        for(int j=0;j<k;j++){
            hash(path,f[j]);for(int w=0;w<(r+63)/64;w++)hash(path,a[j].w[w]);
        }
        for(int j=0;j<r;j++)hash(path,p[j]);
    }
}
