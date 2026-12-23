from geogen import core as base,assemble,Path,sub,replace_region
def make():
    s=base()
    s=sub(s,'struct Bundle: Matched {','#include "packscore.hpp"\nstruct Bundle: Matched {')
    s=sub(s,'    GeoBlocks geo;',Path("geopack.inc").read_text()+'\n    GeoBlocks geo;')
    s=sub(s,'        rwidth=active0>=64+width?active0:r;', '''        basetau=tau;coins=windows;coins.discard(781);
        if(signal>=2 && (walkmode<2||walkmode>3))throw logic_error("packed walk");
        rwidth=active0>=64+width?active0:r;''')
    s=sub(s,'shuffle(direct.begin(),direct.end(),setup_rng);','shuffle(direct.begin(),direct.end(),setup_rng);\n        arrange_signature(direct,base);')
    s=sub(s,'if(mode==3)mode=whole_groups.empty()?1:2;', '''if(mode==3)mode=(whole_groups.empty()&&signal<2)?1:2;''')
    s=sub(s,'int off=windows()%max(1,rwidth-width-signalbits+1);','''U q=windows();
        int off=q%max(1,rwidth-width-signalbits+1);
        if(signal>=2){
            check_signature();
            off=scoremap.first+int(q%scoremap.stops)*scoremap.step-width;
            tau=scoremap.tail.pick(coins());
        }''')
    s=sub(s,'for(int i=0;i<k;i++)hash(path,f[i]);','for(int i=0;i<k;i++){hash(path,f[i]);hash(infohash,f[i]);}')
    s=sub(s,'template<int D,int K,int P>inline void stream()', 'template<int D,int K,int P,int S>inline void stream()')
    s=sub(s,'_mm512_popcnt_epi64(_mm512_xor_si512(rhs,word))','_mm512_popcnt_epi64(scoremap.lanes<S>(_mm512_xor_si512(rhs,word)))')
    s=sub(s,'pop(value^table[start+t])<=tau','pop(scoremap.bits<S>(value^table[start+t]))<=tau')
    s=sub(s,'            stream<D,K,P>();','            dispatch_score<D,K,P>();')
    s=sub(s,'signal<0||signal>1','signal<0||signal>3')
    s=sub(s,'        cout<<"F geo "', '''        cout<<"F packed "<<signal<<" "<<basetau<<" "<<infohash;
        for(auto t:usages)cout<<" "<<t;
        cout<<char(10);
        cout<<"F geo "''')
    return s
if __name__=="__main__":Path("symbol.cpp").write_text(assemble(make()))
