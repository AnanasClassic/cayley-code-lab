// Policies for basis exchanges. A small table of increments is built once
// from features of H alone. There is no model evaluation in the search loop.
void fit_parameters(){
    string family;int nparam;
    if(!(cin>>family>>nparam)||nparam<0||nparam>96)throw logic_error("policy input");
    double z[96]{};
    for(int i=0;i<nparam;i++)if(!(cin>>z[i])||!isfinite(z[i])||abs(z[i])>50)throw logic_error("policy weights");
    bool pair=family=="P",logit=family=="L",single=family=="S",increment=family=="T",net=family=="N";
    if(!(pair||logit||single||increment||net))throw logic_error("model");
    if(nparam!=(net?42:increment?9:4))throw logic_error("model dimension");
    double ones=accumulate(d,d+n,0),av=ones/m,deg=ones/n,sv=0,sr=0;
    for(int i=0;i<n;i++)sv+=pow(d[i]-deg,2);
    for(int j=0;j<m;j++)sr+=pow(len[j]-av,2);
    double cv=sqrt(sv/n)/deg,cr=sqrt(sr/m)/av,fraction=double(r-1)/(n-2);
    double scale=exp(clamp(.55*z[0],-2.8,2.8)),theta=.45*exp(clamp(.43*z[1],-2.,1.5));
    // Weights at zero reproduce rich (P) and the static log potential (L,T,N).
    beta=pair?75:100;
    for(int i=0;i<n;i++)field[i]=pair?-int(lround(S*scale*(1.5+z[3])*d[i])):0;
    int increments[Dmax+1][Dmax+1]{};bool computed[Dmax+1]{};
    for(int j=0;j<m;j++){
        int ell=len[j];
        if(!computed[ell]){
            computed[ell]=true;
            const double mu=(ell-1)*fraction;
            double learned=0;
            auto value=[&](int t){
                double a=t;
                if(pair)return scale*(.5*a*(a-1)-a*mu+(t==1?1.5+2*z[1]:0.)+.4*z[2]*a*(ell-av));
                if(single)return scale*(4.*(t==1)+2.*z[1]*(t==2)+.45*z[2]*a*(ell-av)+.9*z[3]*a);
                if(logit)return 50.*scale*log1p(exp(-theta*a))+.35*z[2]*(ell-av)*a+1.5*z[3]*a;
                if(t>=2&&increment)
                    learned+=1.35*z[min(6,t-2)]+.45*z[7]*(ell-av)+z[8];
                if(t>=2&&net){
                    // Four hidden tanh units. The scalar output is a correction to
                    // the energy increment, shared over all checks of this length.
                    double features[]={1.,(a-1.-mu)/2.,t==2?1.:0.,.4*(ell-av),
                            deg-4.,4.*(fraction-.5),4.*cv,4.*cr,3.*(double(ell)/av-1.)};
                    double out=.7*z[40]+.3*z[41]*(ell-av);
                    for(int i=0;i<4;i++){
                        double x=0;
                        for(int j1=0;j1<9;j1++)x+=.48*z[10*i+j1]*features[j1];
                        out+=1.65*z[10*i+9]*tanh(x);
                    }
                    learned+=out;
                }
                return 50.*log1p(exp(-.45*a))+learned;
            };
            long prev=lround(S*value(0));
            for(int t=1;t<=ell;t++){
                long cur=lround(S*value(t));long change=cur-prev;prev=cur;
                if(abs(change)>2500000)throw logic_error("increment overflow");
                increments[ell][t]=int(change);
            }
        }
        for(int t=1;t<=ell;t++)inc[j][t]=increments[ell][t];
    }
    for(int i=0;i<=SZ;i++)probs[i]=exp(-beta*i/(100.*S));
}
