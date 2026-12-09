from pathlib import Path
p=Path('build/src/util_io.c')
s=p.read_text()
needle='if (weight < p->min_w) p->min_w = weight;'
if 'NIGHT_CLOCK' not in s:
 assert s.count(needle)==1
 s=s.replace('cw_vec_t * codeword_add_maybe(params_t * const p, const int arr[], int weight, int src) {','#include <time.h>\ncw_vec_t * codeword_add_maybe(params_t * const p, const int arr[], int weight, int src) {')
 s=s.replace(needle,r'''if (weight < p->min_w && getenv("NIGHT_CLOCK")) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    printf("W %.9f %d",t.tv_sec+t.tv_nsec*1e-9-atof(getenv("NIGHT_CLOCK")),weight);
    for(int i=0;i<weight;i++) printf(" %d",arr[i]+1);
    puts(""); fflush(stdout);
  }
  '''+needle)
 p.write_text(s)
