from xmake import replace as sub
from pathlib import Path
def main():
    s=Path("blendmeter.cpp").read_text().replace('Blend','Bundle').replace('BLEND_LIBRARY','BUNDLE_LIBRARY')
    s=sub(s,'    int pad=0;',Path('bundle.inc').read_text()+'\n    int pad=0;')
    s=sub(s,'advance_b<D>();prepare<K>();','advance_bundle<D>();sample_active<K>();')
    s=sub(s,'opt>>nm>>pad','opt>>nm>>scheme>>beta>>pad')
    s=sub(s,'nm!="b"','nm!="w"||scheme<0||scheme>7||beta<0||beta>800')
    s=sub(s,'patterns();singles_pairs();','patterns();singles_pairs();detect();')
    s=sub(s,'fast_goal=400000000;', 'fast_goal=100000000;')
    s=sub(s,'full_goal=checks+200000;', 'full_goal=checks+25000;')
    s=sub(s,'        stats();','''        stats();
        cout<<"F label "<<scheme<<" "<<beta<<" "<<classes<<" "<<heavy<<" "<<zeros<<" "<<live<<" "<<rwidth<<" "<<nfixed
            <<" "<<changes<<" "<<proposed<<" "<<excess<<" "<<over<<char(10);''')
    s=sub(s,'        if(check){\n            validate_basis();','''        if(check){
            for(int i=0;i<k;i++)hash(path,f[i]);
            validate_basis();''')
    s=s.replace('int scheme=0,beta=0','int scheme=0,intensity=0').replace('beta','intensity')
    Path("bundle.cpp").write_text(s)
    s=Path("blendmeter.sh").read_text()
    s=sub(s,'compile_distance_method -o "$BINDIR"/neigh neigh.cpp & r=$!','compile_distance_method -o "$BINDIR"/blend blendmeter.cpp & r=$!')
    s=sub(s,'compile_distance_method -o "$BINDIR"/blend blendmeter.cpp & pm=$!','compile_distance_method -o "$BINDIR"/bundle bundle.cpp & pm=$!')
    s=s.replace('b_scalar blendmeter.cpp','w_scalar bundle.cpp').replace('blendrun.py','bundlerun.py').replace('blendplan.py','bundleplan.py bundle.cpp').replace('!= "blenddev"','!= "bundledev"')
    Path("bundle.sh").write_text(s)
if __name__=="__main__":main()
