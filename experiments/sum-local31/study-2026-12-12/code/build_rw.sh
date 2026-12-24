#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
cxx=${CXX:-c++}
cc=${CC:-cc}
opt=${STUDY_ARCH:--march=native}
if [ ! -e build/src/util_io.c ]; then
    tar -xf source/dist.tar -C build
    python3 instrument.py rw build/src/util_io.c
fi
root=$PWD
if [ -z "${M4RI_ROOT:-}" ]; then
    if [ ! -f build/lib/lib/libm4ri.a ]; then
        tar -xf source/m4ri.tgz -C build
        (cd build/m4ri-20260122
        ./configure --prefix="$root/build/lib" --disable-shared --disable-openmp --without-png CFLAGS="-O3 $opt"
        make -j2
        make install)
    fi
    M4RI_ROOT=$root/build/lib
fi
make -C build/src -j2 dist_m4ri CC="$cc" OPT="-O3 $opt -I$M4RI_ROOT/include -L$M4RI_ROOT/lib"
cp build/src/dist_m4ri build/rw
