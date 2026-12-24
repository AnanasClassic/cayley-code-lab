from pathlib import Path
src=Path('bridge.cpp').read_text()
s=src.replace('using Mask=__uint128_t;', '#include <bitset>\nusing Mask=bitset<256>;').replace('MAXZ=127','MAXZ=255').replace('1..127','1..255')
a,b=s.index('inline int wt'),s.index('inline U mix')
s=s[:a]+'''inline int wt(const Mask& s){return int(s.count());}
inline int first(const Mask& s){for(int i=0;i<256;i++)if(s.test(i))return i;throw logic_error("no colour");}
'''+s[b:]
a,b=s.index('inline U tag'),s.index('struct Bucket')
s=s[:a]+'''// The linear sketch is only a superset query; reconstruct from the full
// path(s) and verify all rows. Exact bitsets are used for all pruning.
static U keys[256];
static U compress(const Mask& m){
    U a=0;
    for(int i=0;i<256;i++)if(m.test(i))a^=keys[i];
    return a;
}
inline U tag(U a,int v){
#ifdef CONSTANT_KEY
    return 0;
#endif
    return mix(a^((U(v)+1)*0xd6e8feb86659fd93ull));
}
inline U tag(const Mask& m){return tag(compress(m),0);}
'''+s[b:]
s=s.replace('size_t(1)<<29','size_t(1)<<31')
s=s.replace('        data.push_back(', '        if(data.size()>=2147483646u)throw overflow_error("path count limit");\n        data.push_back(')
s=s.replace('all=(Mask(1)<<z)-1;','for(int i=0;i<z;i++){all.set(i);keys[i]=mix(i+90187);}')
s=s.replace('U code,Mask s,const F& emit','U code,U s,const F& emit').replace('Mask t=s^(Mask(1)<<e.color);','U t=s^keys[e.color];')
s=s.replace('U x,Mask t,int v','U x,U t,int v')
s=s.replace('Mask goal=rot(s,(z-offset)%z);','U goal=compress(rot(s,(z-offset)%z));')
s=s.replace('if(!s ||','if(s.none() ||')
s=s.replace('m<=5?10:(m==6?9:8)','m<=5?10:9')
s=s.replace('cout<<"C "<<len<<" "<<root[len].size()<<"\\n";','cout<<"C "<<len<<" "<<root[len].size()<<endl;')
Path('large.cpp').write_text(s)
