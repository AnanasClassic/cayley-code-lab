#pragma once
#include <time.h>
// Serial build only. OpenMP pragmas are ignored by clang without -fopenmp.
static inline int omp_get_thread_num(void){return 0;}
static inline int omp_in_parallel(void){return 0;}
static inline double omp_get_wtime(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
