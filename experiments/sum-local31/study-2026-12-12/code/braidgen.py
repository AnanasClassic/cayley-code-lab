from xmake import replace as sub
from pathlib import Path
def main():
    s=Path("blendmeter.cpp").read_text().replace("Blend","Braid").replace("BLEND_","BRAID_")
    s=s[:s.index('    // A selected half')]+'#include "braid.inc"\n'+s[s.index('    alignas(64) uint32_t offsets'):]
    s=sub(s,'for(int i=L+1;i<k;i++){','''for(int r0=0;r0<nq;r0++){
            auto [i,lo,hi,ordinal]=right[r0];''')
    s=sub(s,'for(int j=L;j<i;j++){','for(int j=lo;j<hi;j++){')
    s=s.replace(',i,j);',',i,j,ordinal+j);')
    s=sub(s,'advance_b<D>();prepare<K>();','advance_b<D>();sample_pair<K>();')
    s=sub(s,'if(fifo)fill_list<K,false,true>();else fill_list<K,false,false>();','pack_list<K>();')
    s=sub(s,'inserts+=bin(L);queries+=bin(k-L);quick+=1LL*K*P*bin(k-L);','inserts+=M;queries+=Q;quick+=1LL*K*P*Q;')
    s=sub(s,'opt>>nm>>pad','opt>>nm>>side>>fraction>>priority>>rotate>>pad')
    s=sub(s,'nm!="b"','nm!="v"||side<0||side>4||fraction<0||fraction>100||(unsigned)priority>2||(unsigned)rotate>1||fifo!=1')
    s=sub(s,'width=clamp(int(round(log2(max(1,bin(min(256,k*split/100)))*ratio/100.))),6,16);','''L=min(256,k*split/100);plan();
        width=clamp(int(round(log2(M*ratio/100.))),max(6,way),16);''')
    s=sub(s,'1LL*k*(k+1)/2+grades[2]','1LL*k*(k+1)/2+grades[1]+grades[2]')
    s=sub(s,'if((pad<3&&grades[2])||(!pad&&grades[3]))','if(!side&&((pad<3&&grades[2])||(!pad&&grades[3])||grades[1]||repeats))')
    s=sub(s,'        stats();','''        stats();
        cout<<"F mix "<<side<<" "<<fraction<<" "<<priority<<" "<<rotate<<" "<<M<<" "<<Q<<" "<<added<<" "<<grades[1]<<" "<<repeats<<char(10);''')
    Path('braid.cpp').write_text(s)
    t=Path('blendmeter.sh').read_text()
    t=t[:t.index('compile_distance_method -o')] + '''compile_distance_method -o "$BINDIR"/blend blendmeter.cpp & r=$!
compile_distance_method -o "$BINDIR"/braid braid.cpp & pm=$!
compile_distance_method -DSCALAR -fno-tree-vectorize -mno-avx512f -mno-avx2 -mpopcnt -o "$BINDIR"/v_scalar braid.cpp
wait "$pm";wait "$r"
sha256sum "$BINDIR"/* lanes.cpp reservoir.cpp temper.cpp wide.cpp wide.hpp neighbase.hpp blendmeter.cpp braid.cpp braid.inc braidgen.py braidrun.py braidplan.py "$1".json results/"$1"/plan.json
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u braidrun.py "$1" replay
if [[ "$1" != "braiddev" ]];then export FLOOR_WORK=1;fi
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u onecore.py braidrun.py "$1"
date -u
'''
    Path("braid.sh").write_text(t)
if __name__=="__main__":main()
