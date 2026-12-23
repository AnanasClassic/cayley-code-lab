"""Generate just the two dense search paths selected by the local31 policy.
The upstream solver and all running jobs stay unmodified."""
from pathlib import Path
import hashlib, sys
here=Path(__file__).resolve().parent
src=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(src).hexdigest()=='442c6415789edcfd460b104538e9854ef76546cd6e958e4f8384ebfe9195fbf9'
g=src.decode()
def section(a,b):
 start=g.index(a)
 return g[start:g.index(b,start)]
def edit(s,a,b,n=1):
 assert s.count(a)==n,(a,s.count(a))
 return s.replace(a,b)
code=section('#include <algorithm>','    void change()')+section('    void validate_basis()', '    inline void advance(){')
code=edit(code,'constexpr int N=1024;', 'constexpr int N=4096, WORDS=N/64;')
code=edit(code,'U w[16]','U w[WORDS]')
code=edit(code,'i<16;i++','i<WORDS;i++',2)
code=edit(code,'(b+1)&15','(b+1)&(WORDS-1)')
code=edit(code,'min(256-(ext?C:0),k)','min(left_cap()-(ext?C:0),k)')
code=edit(code,'#if defined(__AVX512VPOPCNTDQ__)','#if defined(__AVX512VPOPCNTDQ__) || defined(__BMI2__)')
code+="""
    // Preserve the original 256 limit up to 1024. For longer matrices
    // the two sides are balanced and the stored pair has two 16-bit indices.
    int left_cap() const {return n<=1024 ? 256 : k/2;}
    int ratio=100,way=0,restartEvery=2048,softbits=64,actual=64;
    alignas(64) uint32_t ids[TableSize]{},curs[TableSize]{},index[N]{};
    template<int D> inline void advance_b(){
        if(bases && bases%restartEvery==0) restart();
        else for(int t=0;t<steps;t++) exchange<D>();
        ++bases;
    }
};
"""
a=section('struct Matched:Lanes','    template<int D,bool Pack>inline void hit')
a=a.replace('Lanes','Solver').replace('sizeof(uint16_t)','sizeof(uint32_t)')
a=edit(a,'if constexpr(Pack)table[slot]=((y^sig[j])<<16)|U(id);','static_assert(!Pack);')
a=edit(a,'else{table[slot]=y^sig[j];ids[slot]=id;}','table[slot]=y^sig[j];ids[slot]=id;')
a+='};\n'+section('struct Blend: Matched','#ifndef BLEND_LIBRARY')
a+=section('struct Mirror: Blend','    void observe(){')+'};\n'
a+=section('struct Tiles:Mirror','#ifndef TILES_LIBRARY')
a=a.replace('pos[8]{},shift[8]{};U mask[8]{}','pos[WORDS]{},shift[WORDS]{};U mask[WORDS]{}')
a=a.replace('sizeof(uint16_t)','sizeof(uint32_t)')
a=a.replace('min(256,k*split/100)','min(left_cap(),k*split/100)')
for x in ('z','id'):
 a=a.replace(x+'>>8',x+'>>16').replace(x+'&255',x+'&65535')
a=a.replace('i<<8','i<<16').replace('(first+1)<<8','(first+1)<<16')
a=a.replace('k>512||r<80||r>512','k>=N||r<80||r>=N')
# Avoid compiling unused kernels. These sizes are fixed in the frozen recipe.
a=a[:a.index('    template<int D>void dispatch(){')]+"""    template<int D>void dispatch(){
        if(way!=5||chunklog!=5)throw logic_error("unexpected Blend configuration");
        search<D,32,1>();
    }
"""+a[a.index('    void start_search('):]
a=a[:a.index('    // A matched audit')]+a[a.index('    template<int D,int J,int K,int P>void loop()'):]
a=edit(a,'if(use==3||use==4)top<D,J>();else pass<D,J,K,P>();','pass<D,J,K,P>();')
a=a[:a.index('    template<int D,int J>void kernel()')]+"""    template<int D>void dispatch_t(){
        if(way!=4||chunklog!=4||dims!=2||use!=1)throw logic_error("unexpected Tiles configuration");
        loop<D,2,16,1>();
    }
"""+a[a.index('    void run_t('):]
for dispatch,old in (('dispatch','if(r<=128)dispatch<2>();else if(r<=256)dispatch<4>();else if(r<=512)dispatch<8>();else dispatch<16>();'),('dispatch_t','if(r<=128)dispatch_t<2>();else if(r<=256)dispatch_t<4>();else dispatch_t<8>();')):
 a=edit(a,old,'\n        else '.join([f'if(r<={d*64}){dispatch}<{d}>();' for d in [2,4,8,16,24,32,48]]+[dispatch+'<64>();']))
assert all(t not in a for t in ['>>8','&255','<<8','pos[8]','min(256','uint16_t'])
code+=a
code+="""
// The benchmark input is dense by construction. The general-purpose sparse,
// direct-sum and local-check recognizers are not part of this specialization.
int main(int argc,char**argv){
  try{
    if(argc<5||argc>7)throw runtime_error("H local31-dense seed seconds [origin] [passes]");
    const double origin=argc>5 && stod(argv[5])!=0?stod(argv[5]):now();
    const U seed=stoull(argv[3]);const double duration=stod(argv[4]);
    if(!isfinite(duration)||duration<=0||string(argv[2])!="local31-dense")throw runtime_error("invalid mode");
    auto x=make_unique<Tiles>(argv[1],seed,origin,duration);
    if(argc==7){
        x->budget_bases=stoll(argv[6]);
        if(x->budget_bases<1)throw runtime_error("invalid pass count");
    }
    const bool use_tiles=x->n<=1024 ? (x->k<=512 && x->r<=512) : (x->k==x->r);
    const string mode=use_tiles?"j-2-1-2-48-3-0-4-4-19-1-0-100-50-4":"b-3-0-5-5-19-1-1-100-50-4";
    cout<<setprecision(12)<<"F route "<<mode<<" "<<x->n<<" "<<x->k<<" "<<x->r<<endl;
    if(use_tiles)x->run_t(mode);else x->start_search(mode);
    if(x->best>x->n||!x->bases)throw runtime_error("no complete pass");
    if(argc==7&&x->bases!=x->budget_bases)throw runtime_error("incomplete check");
  }catch(const exception&e){cerr<<e.what()<<endl;return 2;}
}
"""
(here/'local31.cpp').write_text('// Dense-only local31, derived from geosearch.cpp by generate.py.\n'+code)
