// One factor per pivot position in the Harris product lower bound.
// All continuous calculations are done in setup. Summing the local
// logarithms on an integer grid makes reversal of each move exact.
static constexpr int Hunit=4096, Hstop=10*Hunit;
int nbr[M][Dmax]{},dlog[M][Dmax+1]{},dvalue[M][Dmax+1]{};
int star[N]{},isP[N]{},sat[Hstop+1]{};
bool onStar=false;
int thetaStar=45,tiltStar=0,strength=0;
long long stars=0,n1sum=0,n2sum=0,n3sum=0,Sbase=0;
double truthSum=0;
void reset_star(){
    fill_n(isP,n,0);fill_n(star,n,0);
    for(int j=0;j<r;j++)isP[p[j]]=1;
    Sbase=0;
    for(int j=0;j<m;j++){
        Sbase+=dvalue[j][cnt[j]];
        for(int s=0;s<len[j];s++)star[nbr[j][s]]+=dlog[j][cnt[j]];
    }
    for(int j=0;j<r;j++)Sbase+=sat[min(Hstop,star[p[j]])];
}
void star_config(const string &x){
    string u=x.substr(3);replace(u.begin(),u.end(),'_',' ');
    istringstream v(u);v>>thetaStar>>tiltStar>>strength;
    if(!v||thetaStar<=0||thetaStar>300||tiltStar<0||tiltStar>24||strength>300||strength<0)throw runtime_error("Harris settings");
    int plane=0;
    if(v>>plane)if(plane<0||plane>4||(plane>=2&&!tiltStar))throw runtime_error("invalid plane");
    onStar=(strength!=0&&!plane);
    const double rho=exp(-thetaStar*.01),psi=1.-min(.95,2.*tiltStar/k);
    const double scale=50*S,c=strength/100.,coef=(1-rho)/(1+rho);
    // 0 uses the full column term. 1 uses f>=0. A tangent to
    // f(z)=log(1+c*exp(-z)) at 2,4,6 is valid when all z are finite.
    const double slope=plane<2?0.: -coef/(exp(2.*(plane-1))+coef);
    for(int j=0;j<m;j++){
        int z=0;
        for(int i=0;i<n;i++)if(h[j].at(i))nbr[j][z++]=i;
        if(z!=len[j])throw logic_error("neighbours");
        for(int t=0;t<=len[j];t++){
            double b=pow(rho,t)*pow(psi,len[j]-t);
            double a=t>0?min(1.,b/rho):1.;
            dlog[j][t]=a>.99999?Hstop:int(lround(Hunit*log((1+a)/(1-a))));
            dvalue[j][t]=int(lround(scale*(log1p(b)+c*t*(log1p(a)-log1p(b)))));
            if(t&&plane>=2){
                if(a>=1.)throw logic_error("infinite potential");
                double f=log1p(a)-log1p(b)+slope*(log1p(a)-log1p(-a));
                dvalue[j][t]=int(lround(scale*(log1p(b)+c*t*f)));
            }
            if(t)inc[j][t]=dvalue[j][t]-dvalue[j][t-1];
        }
    }
    for(int i=0;i<=Hstop;i++)sat[i]=int(lround(scale*c*log1p(coef*exp(-i/double(Hunit)))));
    reset_star();
}
inline int swap_star(int oldcol,int newcol){
    int q=sat[min(Hstop,star[newcol])]-sat[min(Hstop,star[oldcol])];
    isP[oldcol]=0;isP[newcol]=1;
    for(int side=0;side<2;side++){
        const int change=side?1:-1;const int v=side?newcol:oldcol;
        for(int s=0;s<d[v];s++){
            int b=nn[v][s];int t=cnt[b];cnt[b]+=change;
            q+=dvalue[b][cnt[b]]-dvalue[b][t];
            int delta=dlog[b][cnt[b]]-dlog[b][t];
            for(int w=0;w<len[b];w++){
                int a=nbr[b][w];int k0=star[a];int k1=k0+delta;star[a]=k1;
                q+=isP[a]*(sat[min(Hstop,k1)]-sat[min(Hstop,k0)]);
            }
        }
    }
    Sbase+=q;
    return q;
}
void audit_star(){
    if(!onStar)return;
    for(int j=0;j<r;j++)if(!isP[p[j]])throw logic_error("missing pivot");
    for(int j=0;j<k;j++)if(isP[f[j]])throw logic_error("extra pivot");
    long long value=0;
    for(int j=0;j<m;j++)value+=dvalue[j][cnt[j]];
    for(int v=0;v<n;v++){
        int z=0;
        for(int u=0;u<d[v];u++)z+=dlog[nn[v][u]][cnt[nn[v][u]]];
        if(z!=star[v])throw logic_error("star sum");
        if(isP[v])value+=sat[min(Hstop,z)];
    }
    if(value!=Sbase)throw logic_error("star energy");
}
void stratify(){
    // Diagnostic sampled every 32 steps, never used for search.
    ++stars;
    for(int j=0;j<m;j++){n1sum+=cnt[j]==1;n2sum+=cnt[j]==2;n3sum+=cnt[j]==3;}
    if(onStar)truthSum+=Sbase;
}

