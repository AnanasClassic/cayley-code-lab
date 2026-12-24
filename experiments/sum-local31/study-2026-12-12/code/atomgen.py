from symbolgen import make,sub,Path,assemble,replace_region
def kernel():
    s=make()
    s=sub(s,'    packscore::Filter scoremap;',Path("atoms.inc").read_text()+'\n    packscore::Filter scoremap;')
    s=sub(s,'signal>3)throw logic_error("signal policy");','''signal>3)throw logic_error("signal policy");
                if(opt>>record){
                    if(opt>>scan_order){
                        if(scan_order<0||scan_order>1||(!record&&scan_order))throw logic_error("direction sweep");
                    }
                }''')
    s=sub(s,'geo.profile(mult,tilt);geo.allocation(k);','geo.profile(mult,tilt);geo.allocation(k);init_atoms();')
    s=sub(s,'        singles_pairs(false);obligatory+=k;','''        build_atoms();
        singles_pairs(false);obligatory+=k;''')
    s=sub(s,'                    cost=p0;chunk_ok++;changes+=p0;break;', '''                    if(record)refresh(group_of[rows[0]]);
                    cost=p0;chunk_ok++;changes+=p0;break;''')
    s=sub(s,'template<int K> inline void sample_active(){','''template<int D,int K> inline void sample_active(){''')
    s=sub(s,'        for(int i=0;i<k;i++){\n            index[i]=a[i].slice(off)&mask;sig[i]=a[i].slice(off+width)&signalmask;',
'''        if(record){
            materialize<D>();
            if(scan_order)atom_sweep();
        }
        Bits *view=record?expanded:a;
        for(int i=0;i<k;i++){
            index[i]=view[i].slice(off)&mask;sig[i]=view[i].slice(off+width)&signalmask;''')
    s=sub(s,'advance_bundle<D>();sample_active<K>();','advance_bundle<D>();sample_active<D,K>();')
    s=sub(s,'        checks++;grades[d]++;','''        checks++;grades[d]++;
        if(record){atom_check<D>(p0,p1,p2,p3,i,j);return;}''')
    s=sub(s,'if(checks!=obligatory+1LL','if(checks!=atomic+obligatory+1LL')
    s=sub(s,'        cout<<"F packed "', '''        cout<<"F dirs "<<record<<" "<<scan_order<<" "<<atomic<<" "<<discard<<" "<<dircount<<" "<<dirsum<<" "<<dircost;
        for(int j=1;j<=20;j++)cout<<" "<<arity[j];
        cout<<char(10);
        cout<<"F packed "''')
    return s
if __name__=="__main__":Path("atom.cpp").write_text(assemble(kernel()))
