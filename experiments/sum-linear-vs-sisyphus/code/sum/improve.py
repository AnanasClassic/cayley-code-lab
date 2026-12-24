from pathlib import Path
p=Path('sum_linear.hpp')
s=p.read_text().replace('8*ceilpow2(k) entries. Prefer 4096','16*ceilpow2(k) entries. Prefer 8192').replace('reaches 512','exceeds 256').replace('min(bits+3,12)','min(bits+4,13)').replace('sig.resize(k); grouped.resize(k); index.resize(k);\n        slot.resize(suffixes); ids.resize(suffixes);','''sig.resize(k); slot.resize(suffixes);
        if (compact()) return;
        grouped.resize(k); index.resize(k); ids.resize(suffixes);''')
s=s.replace('    // Counting sort', '''    bool compact() const { return groups==1 && k<=512; }

    // When a single group fits, the two left indices fit in the unused
    // low 16 bits. The pair i>j cannot encode zero. No sort or id array.
    template<class Inspect>
    void packed_pass(int tau, int shift, Inspect observe) {
        const int m=k/2, mask=suffixes-1;
        fill(slot.begin(),slot.end(),U(0));
        for(int i=1;i<m;i++) for(int j=0;j<i;j++) {
            U s=sig[i]^sig[j];
            slot[s&mask]=(s & ~U(65535)) | U((i<<8)|j);
        }
        if constexpr (!is_same_v<Inspect,NoTrace>) {
            for(int t=0;t<suffixes;t++) if(uint16_t id=slot[t])
                observe.left(t,id>>8,id&255);
        }
        for(int rep=0;rep<=shift;rep++) {
            int extra=rep?k-rep:-1;
            U delta=rep?sig[extra]:0;
            for(int b=m+1;b<k;b++) {
                U x=sig[b]^delta;
                for(int c=m;c<b;c++) {
                    U s=x^sig[c], entry=slot[s&mask];
                    bool ok=pop((entry^s)>>16)<=tau;
                    uint16_t id=entry;
                    if constexpr (!is_same_v<Inspect,NoTrace>)
                        observe.right(rep,b,c,s&mask,((id>>8)<<13)|(id&255),ok);
                    if(!ok || !id) continue;
                    if(!rep) quad(id>>8,id&255,b,c);
                    else if(b!=extra && c!=extra) {
                        int ix[]={id>>8,id&255,b,c,extra}; score<5>(ix);
                    }
                }
            }
        }
        inserts+=bin(m); queries+=bin(k-m)*(1+shift);
    }

    // Counting sort''').replace('        partition_rows();','        if(compact()) return packed_pass(tau,shift,observe);\n        partition_rows();')
p.write_text(s)
