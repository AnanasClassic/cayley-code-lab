from xmake import replace as sub
from pathlib import Path
def main():
    s=Path("neigh.cpp").read_text().replace('Neighbours','Blend')
    s=sub(s,'int family=0,chunklog=3,scans=1;', '''int family=0,chunklog=3,scans=1;
    int pad=0;
    long long grades[5]{};
    // A selected half can reserve its final row for the identity of XOR.
    // The pair-loop lengths do not change. k denotes a zero row outside G.
    // The information weight of a surviving record is recovered exactly.
    template<int D> inline void joined(int addr,int i,int j){
        int z=ids[addr];if(!z)return;
        if(check){
            if(!(0<=(z&255)&&(z&255)<(z>>8)&&(z>>8)<L&&L<=j&&j<i&&i<k))throw logic_error("address");
            hash(trace,((U(i)<<32)|(U(j)<<16)|U(z))^U(bases));
        }
        int p0=rowid[z>>8],p1=rowid[z&255],p2=rowid[i],p3=rowid[j];
        const int d=4-int(p0==k)-int(p2==k);
        checks++;grades[d]++;
        int w=d;
        for(int b=0;b<D;b++)w+=pop(a[p0].w[b]^a[p1].w[b]^a[p2].w[b]^a[p3].w[b]);
        if(w<best||w<=tie_limit){
            int selected[4],h=0;
            if(p0!=k)selected[h++]=p0;
            selected[h++]=p1;
            if(p2!=k)selected[h++]=p2;
            selected[h++]=p3;
            if(h!=d)throw logic_error("wrong information weight");
            Bits z=a[p0];z.add(a[p1]);z.add(a[p2]);z.add(a[p3]);
            output(z,d,selected,w);
        }
    }''')
    s=s.replace('hit<D,false>(', 'joined<D>(')
    s=sub(s,'advance_b<D>();prepare<K>();','''advance_b<D>();prepare<K>();
            if(pad&1)index[L-1]=sig[L-1]=0;
            if(pad&2)index[k-1]=sig[k-1]=0;''')
    s=sub(s,'if(chunklog==way)groups<D,false>();','''if(chunklog==way){
            if(way==3)search<D,8,1>();
            else if(way==4)search<D,16,1>();
            else if(way==5)search<D,32,1>();
            else if(way==6)search<D,64,1>();
            else throw logic_error("single group size");
        }''')
    s=sub(s,'opt>>nm>>family','opt>>nm>>pad>>family')
    s=sub(s,'nm!="a"','nm!="b"||pad<0||pad>3')
    s=sub(s,'scans=1<<(way-chunklog);','''scans=1<<(way-chunklog);
        if(L<2||k-L<2)throw runtime_error("halves too small");
        a[k]=Bits{};
        if(pad&1)rowid[L-1]=k;
        if(pad&2)rowid[k-1]=k;''')
    s=sub(s,'        stats();','''        if(checks!=1LL*k*(k+1)/2+grades[2]+grades[3]+grades[4])throw logic_error("support counts");
        if((pad<3&&grades[2])||(!pad&&grades[3]))throw logic_error("unexpected grade");
        stats();
        cout<<"F grade "<<pad<<" "<<grades[2]<<" "<<grades[3]<<" "<<grades[4]<<char(10);''')
    s=sub(s,'int main(int argc,char**argv){','#ifndef BLEND_LIBRARY\nint main(int argc,char**argv){')
    s=sub(s,'argc>=6?stod(argv[5]):now()','argc>=6&&stod(argv[5])!=0?stod(argv[5]):now()')
    s=s.rstrip()+'\n#endif\n'
    Path("blend.cpp").write_text(s)
if __name__=="__main__":main()
