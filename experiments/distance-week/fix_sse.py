from pathlib import Path
import sys,shutil
src=Path(sys.argv[1])
dst=Path('sse-fixed')
dst.mkdir(exist_ok=True)
for p in [*src.glob('*.c'),*src.glob('*.h')]:shutil.copy(p,dst/p.name)
p=dst/'computing_kernels_vect.c'
s=p.read_text()
a=s.index('int compute_distance_of_uint32_vector_with_precomputing_vect(')
b=s.index('\n}',a)
s=s[:a]+s[a:b].replace('int dist, i;', 'int dist = 0, i;')+'\n  return dist;'+s[b:]
p.write_text(s)
p=dst/'computing_kernels.c'
s=p.read_text()
a=s.index('#ifdef USE_SSE',s.index('int add_every_row_to_two_int_vectors_and_compute_distance('))
b=s.index('  if ( chunks_128 )',a)
t=s[a:b].replace('int * ptr2;', 'uint32_t * ptr2;')
for i in '12':
 t=t.replace('dist += popcount_vect_SSE( vecAddition'+i,'dist'+i+' += popcount_vect_SSE( vecAddition'+i)
t=t[:t.index('    dist = ( dist1')] + '''    if (dist1 && (!minDist || dist1 < minDist)) minDist = dist1;
    if (dist2 && (!minDist || dist2 < minDist)) minDist = dist2;
  }
'''
s=s[:a]+t+s[b:]
a=s.index('dist += popcount_vect_SSE( vecAdditionVec_128')
b=s.index('  if( chunks_128 )',a)
s=s[:a]+s[a:b].replace('( i == 0 )||( ( dist != 0 )&&( dist < minDist ) )','dist && (!minDist || dist < minDist)')+s[b:]
p.write_text(s)
p=dst/'computing_kernels_vect.c'
s=p.read_text()
a=s.index('int popcount_vect_SSE(')
s=s[:a]+s[a:].replace('_mm_loadu_si128( (__m128i const *)ptr )','_mm_loadu_si128( (__m128i const *)(ptr + j * VECT_SIZE_SSE) )',1)
p.write_text(s)
