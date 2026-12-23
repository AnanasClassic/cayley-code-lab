"""Add an improvement callback to GUAVA 3.23's standalone MW binary.
Do not affect search, order, popcount or stopping. Only the binary general-code path is used.
"""
from pathlib import Path
import sys
p=Path(sys.argv[1]);txt=p.read_text()
def once(a,b):
    global txt
    assert txt.count(a)==1,(a,txt.count(a))
    txt=txt.replace(a,b)
header='#include "types.h"'
once(header,header+r'''
/* Additional instrumentation: reverse column permutations for each data block. */
#include <time.h>
static int cw_perm[1024],cw_original[1024][1024],cw_length;
static void cw_found(int m, int w, const packed_t *v){
    int support[1024],j,s=0;
    for(j=0;j<cw_length;j++)
        if(v[j>>LOG2] & (ONE << (j & MOD))) support[s++]=cw_original[m][j];
    if (w!=s||s<1) abort();
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    printf("W %.9f %d",t.tv_sec+t.tv_nsec*1.e-9-atof(getenv("STUDY_CLOCK")),w);
    for(j=0;j<s;j++) printf(" %d",support[j]+1);
    putchar(10);fflush(stdout);
}''')
a='for (i=0,pos=0;;i++) {'
once(a,'cw_length=G.cols; if(G.cols>1024) abort(); for(i=0;i<G.cols;i++)cw_perm[i]=i;\n\t'+a)
a='packedG.mat[i] = to_packed_integer_gf2(&G, packedG.nBlocks);'
once(a,a+'\n\t\tmemcpy(cw_original[i],cw_perm,G.cols*sizeof(int));')
a='for (pivot=i,i=0; i<M->cols; ++i) { swap=M->m[r][i]; M->m[r][i]=M->m[c][i]; M->m[c][i]=swap; }'
once(a,a+'\n\t\t\t\tswap=cw_perm[pivot];cw_perm[pivot]=cw_perm[c+start];cw_perm[c+start]=swap;')
a='info.upper_bound = sum;'
txt=txt.replace(a,a+' cw_found(i,sum,packedG.mat[i][j]);',1)
a='info->upper_bound = w;'
assert txt.count(a)==6 and txt.count(a+chr(92))==4
txt=txt.replace(a,a+' cw_found(l,w,c[l]);',2)
p.write_text(txt)
