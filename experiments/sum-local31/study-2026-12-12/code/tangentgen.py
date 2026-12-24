from pathlib import Path
from xmake import replace as sub
def main():
    core=Path("harris.cpp").read_text().replace('#include "harris.inc"','#include "tangent.inc"')
    data=Path("harris.inc").read_text()
    data=sub(data,'    onStar=(strength!=0);','''    int plane=0;
    if(v>>plane)if(plane<0||plane>4||(plane>=2&&!tiltStar))throw runtime_error("invalid plane");
    onStar=(strength!=0&&!plane);''')
    data=sub(data,'    for(int j=0;j<m;j++){\n        int z=0;', '''    // 0 uses the full column term. 1 uses f>=0. A tangent to
    // f(z)=log(1+c*exp(-z)) at 2,4,6 is valid when all z are finite.
    const double slope=plane<2?0.: -coef/(exp(2.*(plane-1))+coef);
    for(int j=0;j<m;j++){
        int z=0;''')
    data=sub(data,'            if(t)inc[j][t]=dvalue[j][t]-dvalue[j][t-1];','''            if(t&&plane>=2){
                if(a>=1.)throw logic_error("infinite potential");
                double f=log1p(a)-log1p(b)+slope*(log1p(a)-log1p(-a));
                dvalue[j][t]=int(lround(scale*(log1p(b)+c*t*f)));
            }
            if(t)inc[j][t]=dvalue[j][t]-dvalue[j][t-1];''')
    Path('tangent.cpp').write_text(core)
    Path('tangent.inc').write_text(data)
    run=Path("harrisrun.py").read_text()
    run=sub(run,'cases=p.inputs(\'harrisdev\')','cases=p.inputs(label)')
    run=sub(run,'        y=check(trial(70,mode=\'top\'))','''        for plane in range(1,5):
            m=trial(70,68,4,256,135).replace('_70-','_70_'+str(plane)+'-')
            assert check(m)==check(m,'hs_scalar')
        y=check(trial(70,mode='top'))''')
    run=sub(run,'        p.run=lambda','        if b:os.environ["QUOTA_FULL"]="1"\n        p.run=lambda')
    Path('tangentrun.py').write_text(run)
    shell=Path('harris.sh').read_text().replace('harris.cpp','tangent.cpp').replace('harris.inc','tangent.inc').replace('harrisrun.py','tangentrun.py')
    shell=sub(shell,'wait "$ps"','''wait "$ps"
if [ "$1" != "tangentdev" ]; then compile_harris_method -o "$BINDIR"/impulse impulse.cpp;fi''')
    Path('tangent.sh').write_text(shell)
if __name__=="__main__":main()
