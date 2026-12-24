#!/usr/bin/env bash
set -euo pipefail
source ./qenv.sh
sha256sum --quiet -c docs/PAIRLINUX-source.sha256
sha256sum --quiet -c docs/PAIRLINUX.sha256
src="$PWD/external-c/mathematics"
export CLASSICAL_GAP="$BINDIR/gap-4.16.1/gap"
export PYTHONPATH="$BINDIR/solver:$PYTHONPATH"
g++ -std=c++17 -O3 -march=native -o "$BINDIR/geosearch" geosearch.cpp &
cpp=$!
(
 cd "$BINDIR"
 mkdir solver
 tar xzf "$src/guro140.tgz" -C solver
 tar xzf "$src/gap-4.16.1-core.tar.gz"
 cd gap-4.16.1
 mkdir -p pkg
 for f in packages-required-v4.16.1.tar.gz sonata.tgz guava.tgz;do tar xzf "$src/$f" -C pkg;done
 ./configure --with-gmp=builtin --without-readline > "$BINDIR/configure.log" 2>&1 || { tail -26 "$BINDIR/configure.log";exit 1; }
 make -j6 > "$BINDIR/gap.log" 2>&1 || { tail -26 "$BINDIR/gap.log";exit 1; }
 tail -3 "$BINDIR/gap.log"
 cd pkg/guava-3.23
 ./configure ../.. && make -j3 > "$BINDIR/guava.log" 2>&1 || { tail -12 "$BINDIR/guava.log";exit 1; }
 tail -3 "$BINDIR/guava.log"
)
wait "$cpp"
sha256sum "$BINDIR"/geosearch "$CLASSICAL_GAP" "$BINDIR"/gap-4.16.1/pkg/guava-3.23/lib/codeops.gi
"$py" -u gapopen.py qa
"$py" -u - <<'PY'
import pairedmac as a
gp,env=a.getg();a.warm(gp,env)
H=a.inputs('common48')
for h in sorted(H,key=lambda v:v['n']+v['k'])[-4:]:
    p=a.P('inputs',h['id']+'.txt')
    v=a.grb(gp,env,p,h,1.)
    print(h['id'],v['term'],v['counts']['nvars'])
env.dispose()
PY
srun --kill-on-bad-exit=1 --cpu-bind=threads "$py" -u bindrun.py pairlinux.py "$1"
date -u
