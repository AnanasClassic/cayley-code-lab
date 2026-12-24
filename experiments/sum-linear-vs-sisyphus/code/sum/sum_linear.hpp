#pragma once
#include "sum_core.hpp"

// SUM with a bounded direct table for one group at a time.  No Direct object:
// the two arrays of 65536 entries in Direct must not be part of this solver.
struct Linear : Code {
    using Code::Code;
    struct NoTrace {};
    int groups = 0, suffixes = 0, lowBits = 0, width = -1;
    vector<U> sig, grouped, slot;
    vector<uint16_t> index;
    vector<int> ids, begin, cursor;

    static int ceil_log2(int x) {
        int b=0;
        while ((1<<b)<x) ++b;
        return b;
    }
    void prepare(int b, int requested=-1) {
        if (b<0 || b>16) throw invalid_argument("width");
        width=b;
        // A suffix table of at most 16*ceilpow2(k) entries. Prefer 8192
        // entries once k exceeds 256. Keep at least ceilpow2(k) if B permits.
        int bits=ceil_log2(k);
        int target=max(bits,min(bits+4,13));
        int top=requested<0 ? max(0,b-target) : requested;
        if (top>b || top<0) throw invalid_argument("group bits");
        lowBits=b-top; groups=1<<top; suffixes=1<<lowBits;
        sig.resize(k); slot.resize(suffixes);
        if (compact()) return;
        grouped.resize(k); index.resize(k); ids.resize(suffixes);
        begin.resize(2*groups+1); cursor.resize(groups);
    }
    size_t scratch() const {
        return 8*(sig.capacity()+grouped.capacity()+slot.capacity())+
               2*index.capacity()+sizeof(int)*(ids.capacity()+begin.capacity()+cursor.capacity());
    }
    int group(U value) const { return int(value>>lowBits)&(groups-1); }

    bool compact() const { return groups==1 && k<=512; }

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

    // Counting sort of the vertices in each half, stable within each group.
    void partition_rows() {
        const int m=k/2;
        fill(begin.begin(),begin.end(),0);
        for (int i=0;i<k;++i) ++begin[1+(i<m ? 0:groups)+group(sig[i])];
        for (int h=0;h<2*groups;++h) begin[h+1]+=begin[h];
        for (int side=0;side<2;++side) {
            copy_n(begin.data()+side*groups,groups,cursor.data());
            for (int i=side?m:0, stop=side?k:m;i<stop;++i) {
                int pos=cursor[group(sig[i])]++;
                grouped[pos]=sig[i]; index[pos]=uint16_t(i);
            }
        }
    }

    // Each full key belongs to one group z. Within it, i increases, and
    // cursor[h] is the first unread vertex in group h. Thus the last (i,j)
    // per key is exactly the same one as in the original i-then-j loop.
    template<class Inspect=NoTrace>
    void pass(int tau, int shift, Inspect observe={}) {
        const int m=k/2, mask=suffixes-1;
        if(compact()) return packed_pass(tau,shift,observe);
        partition_rows();
        for (int z=0;z<groups;++z) {
            fill(slot.begin(),slot.end(),U(0)); fill(ids.begin(),ids.end(),0);
            copy_n(begin.data(),groups,cursor.data());
            for (int i=0;i<m;++i) {
                const U x=sig[i];
                const int h=group(x), partner=h^z;
                const int end=cursor[partner];
                ++cursor[h];
                for (int pos=begin[partner];pos<end;++pos) {
                    const U s=x^grouped[pos];
                    const int key=s&mask;
                    slot[key]=s; // the low 16 bits are ignored by the 48-bit test
                    ids[key]=(i<<13)|pos;
                }
            }
            if constexpr (!is_same_v<Inspect, NoTrace>) {
                for (int s=0;s<suffixes;++s) if (ids[s]) {
                    const int id=ids[s];
                    observe.left((z<<lowBits)|s,id>>13,index[id&8191]);
                }
            }
            // Each unordered pair of right groups is visited once. No order
            // dependence here: only the left side performs replacements.
            const int* bounds=begin.data()+groups;
            for (int rep=0;rep<=shift;++rep) {
                int extra=rep?k-rep:-1;
                const U delta=rep?sig[extra]:0;
                const int target=z^group(delta);
                for (int h=0;h<groups;++h) {
                    int partner=h^target;
                    if (partner<h) continue;
                    int from=bounds[partner], until=bounds[partner+1];
                    for (int t=bounds[h];t<bounds[h+1];++t) {
                        const U x=grouped[t]^delta;
                        const int stop=h==partner?t:until;
                        for (int u=from;u<stop;++u) {
                            U s=x^grouped[u];
                            const int key=s&mask;
                            const bool ok=pop((slot[key]^s)>>16)<=tau;
                            if constexpr (!is_same_v<Inspect,NoTrace>) {
                                int id=ids[key];
                                observe.right(rep,index[t],index[u],(z<<lowBits)|key,
                                              id?((id>>13)<<13)|index[id&8191]:0,ok);
                            }
                            if (!ok) continue;
                            const int id=ids[key];
                            if (!id) continue;
                            int i=id>>13,j=index[id&8191],b=index[t],c=index[u];
                            if (!rep) quad(i,j,b,c);
                            else if (b!=extra && c!=extra) {
                                int ix[]={i,j,b,c,extra};
                                score<5>(ix);
                            }
                        }
                    }
                }
            }
        }
        inserts+=bin(m); queries+=bin(k-m)*(1+shift);
    }
    void sweep(int tau,int shift=0) {
        int offset=windows()%max(1,r-63);
        for(int i=0;i<k;i++) sig[i]=a[i].slice(offset);
        pass(tau,shift);
    }
    void run(int tau,int steps,int shift,long long rounds,int period) {
        bool validate=getenv("VALIDATE")!=nullptr;
        while(!timeup() && bases<rounds && best>1) {
            next(steps);
            if(period && bases%period==0) singles_pairs();
            sweep(tau,shift);
            if(validate) validate_basis();
        }
    }
};
