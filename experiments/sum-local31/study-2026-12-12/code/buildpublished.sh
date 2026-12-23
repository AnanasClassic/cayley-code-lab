#!/usr/bin/env bash
set -euo pipefail
B="$BINDIR"
S="$PWD"
mkdir -p "$B/objects"
cd "$B/objects"
tar xzf "$S/external-c/published.tar.gz"
"$py" -m zipfile -e "$S/external-c/994.zip" .
"$py" - "$S/external-c/published.manifest" <<'PY'
import os,json,sys,hashlib
for f,x in json.load(open(sys.argv[1])).items():assert hashlib.sha256(open(f,'rb').read()).hexdigest()==x,f
PY
sat(){
    ln -s . cominisatps/minisat
    make -C cominisatps/simp libr -j2 MROOT="$PWD"/cominisatps COPTIMIZE="-std=c++11 -O3 -march=native"
    make -C cashwmaxsatcoreplus MAXPRE= USESCIP= CXX='g++ -DNO_GMP -march=native -include string -include cstdint -include cstring' MINISATP_LDFLAGS='-Wall -L../cominisatps/simp -l_release -lz' r -j2
    cp cashwmaxsatcoreplus/build/release/bin/cashwmaxsatcoreplus "$B"/sat
}
bz(){
   local u="994/Src/src"
   touch "$u"/config.h
   cc -std=gnu11 -O3 -march=native -fopenmp -I"$u" "$u"/*.c -lm -o "$B"/bz
   "$py" fix_sse.py "$u"
   cc -std=gnu11 -O3 -march=native -fopenmp -mssse3 -msse4.2 -DUSE_SSE -DUSE_SSSE3 -DUSE_VECTORIZATION -Isse-fixed sse-fixed/*.c -lm -o "$B"/bzvec
}
mw(){
    cc -std=gnu11 -O3 -march=native ctjhai/*.c -lm -o "$B"/mwor
    "$py" "$S/getmw.py" ctjhai/minimum-weight-gf2.c
    cc -std=gnu11 -O3 -march=native ctjhai/*.c -lm -o "$B"/mw
}
pids=()
for cmd in sat bz mw;do
  (set -e;"$cmd") >"$B/$cmd.log" 2>&1 &
  pids+=($!)
done
rv=0
for pid in "${pids[@]}";do wait "$pid" || rv=1;done
for cmd in sat bz mw;do echo "$cmd";tail -10 "$B/$cmd.log";done
sha256sum "$B"/{sat,bz,bzvec,mw,mwor}
exit "$rv"
