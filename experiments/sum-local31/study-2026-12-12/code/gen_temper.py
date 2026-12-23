from pathlib import Path
src=Path('mixed.cpp').read_text()
s=src.replace('r>512','r>1024').replace('else walk<8>();','else if(r<=512)walk<8>();else walk<16>();')
Path('mixbig.cpp').write_text(s)
s=s.replace('Mixed','Temper').replace('MIXED','TEMPER')
s=s.replace('int beta=0,center=0,tilt=0,','int beta=0,center=0,tilt=0,')
start=s.index('        double expected=')
end=s.index('        for(int i=0;i<n;i++){',start)
s=s[:start]+r'''        // A Bernoulli parity likelihood model, tempered by lambda.
        // center = theta*100, tilt = target number of successes on free columns.
        double theta=center/100.;
        const double jbar=avg*m/n;
        double lambda=beta;
        if(!theta){
            // finite-length heuristic: x with binom(n,x) near 2^r, discounted on sparse graphs
            double l=0.;int w=0;
            while(w<n/2 && l<r*log(2.)){
                w++;l+=log((n-w+1.)/w);
            }
            double fraction=clamp((max(0.,w*clamp((jbar-2.)/3.,.3,1.)-tilt))/r,.075,.3);
            theta=-log1p(-2*fraction);
        }
        const double phi=-log1p(-min(.95,2.*tilt/k));
        if(beta==0)lambda=clamp(.8*pow(2*cosh(theta*jbar/2)/theta,2.),12.,70.);
        for(int j=0;j<m;j++){
            auto g=[&](int t){
                const double logq=-theta*t-phi*(len[j]-t);
                double value=lambda*log1p(exp(logq));
                if(potential==1)value+=t==1?1.5:0.;
                if(potential==2)value+=t==1?-1.:0.;
                if(potential==3)value+=(t==1?.5:0.)+.1*t;
                if(potential==4)value+=.6*t;
                if(potential==5)value-=.6*t;
                if(potential==6)value+=.25*t*(t-1)-t*(double(r-1)/(n-2))*(len[j]-1)/2;
                return int(lround(S*value));
            };
            for(int t=1;t<=len[j];t++)inc[j][t]=g(t)-g(t-1);
        }
        beta=100;
''' + s[end:]
s=s.replace('field[i]=-int(lround(S*(tilt/100.)*t));','field[i]=0;')
s=s.replace('potential>5','potential>6').replace('name=="ma"','name=="xa"').replace('name=="md"','name=="xd"')
s=s.replace('mixed H method','temper H method')
Path('temper.cpp').write_text(s)
a=Path("mixedrun.py").read_text().replace("a='build/mixed'","a='build/mixbig'\n        elif m.startswith('x'):a='build/temper'")
Path('temperrun.py').write_text(a)

