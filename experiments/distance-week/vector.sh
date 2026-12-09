#!/bin/sh
set -eu
python3 fix_sse.py "$1"
set -- sse-fixed
clang -arch x86_64 -std=gnu11 -O3 -mssse3 -msse4.2 -DUSE_SSE -DUSE_SSSE3 -DUSE_VECTORIZATION -Iserial -I"$1" "$1"/*.c -o bz_sse
