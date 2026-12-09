#!/bin/bash
set -eu
root=$PWD
if [ ! -x "$root/dist_m4ri" ]; then
 echo "7e033ca1fd36be8861e2f67d9d124c398fc0d830209bb0226462485876346404  vendor/m4ri.tgz" | sha256sum -c -
 mkdir -p build
 cd build
 tar xf ../vendor/m4ri.tgz
 tar xf ../vendor/dist.tar
 cd m4ri-20260122
 ./configure --prefix="$root/build/lib" --disable-shared --disable-openmp --without-png CFLAGS="-O3 -march=x86-64-v3"
 make -j2 && make install
 cd ../src
 make -j2 dist_m4ri OPT="-O3 -march=x86-64-v3 -I$root/build/lib/include -L$root/build/lib/lib"
 cp dist_m4ri "$root"
 cd "$root"
fi
g++ -std=c++17 -O3 -march=x86-64-v3 -Wall solver.cpp -o solver
python3 instrument.py
make -C build/src dist_m4ri OPT="-O3 -march=x86-64-v3 -I$root/build/lib/include -L$root/build/lib/lib"
cp build/src/dist_m4ri rw
g++ -std=c++17 -O3 -march=x86-64-v3 diagnosis.cpp -o diagnosis
